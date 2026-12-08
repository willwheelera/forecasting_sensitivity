"""Direct iid sampling of four error models on the PGLib IEEE 118-bus case: where do the samples fall?

All 99 buses with forecast load > 0 are uncertain: error xi (99,) MW added to the case's Pd (the forecast,
not moved), sd 10% of each bus's forecast load (not scaled). Four error models, each sampled directly
(plain iid, no stratification or importance sampling), N samples each:
  gauss     independent Gaussian, cov D = diag(sd^2)                      (MvGaussian)
  tcopula   Student-t marginals nu = 4 with sd sd_i, Gaussian copula R = I (GaussianCopulaT)
  tellip    elliptical Student-t nu = 4, cov D (same sd per bus)           (MvStudentT)
  equi      Gaussian with equicorrelation 0.5, cov D^1/2 (0.5 I + 0.5 11^T) D^1/2  (MvGaussian)
Model m uses np.random.default_rng(SEED + m) (m = 0..3 in the order above).

Each sample's price region comes from a per-model cache of regions {xi : A xi <= b} (A = G P, b = h - G Pd
for the region G l <= h of lmpsens.dcopf.Network.region, P (118, 99) the bus selection), tested in order
of the number of samples each holds so far (re-sorted after every batch); on a miss, one OPF solve at that
sample adds its region. Regions = OPF solves per model. Regions are identified across models by their LP
basis and the set of buses with load <= 0 (global region id). The Network has load shedding at VOLL 1000 $/MWh and spill at 1000 $/MWh, so
every draw is feasible; draws in regions with shedding or spill are counted, not dropped.

Whitened radius: |L^-1 xi| with L L^T the model's covariance (D for gauss, tcopula, tellip; the equi
covariance for equi). Distances to a region: min over the region of |L^-1 xi| (a QP), in the D metric
(dist_D) and the equi metric (dist_equi).

Writes results/case118_sampling/:
  samples.parquet  one row per (model, sample), see summary.md
  regions.parquet  one row per global region, see summary.md
  region_lmp.npz   lmp (R, 118) $/MWh per global region, bus_ids (118,), seeds
  summary.md

Run:  uv run python experiments/case118_sampling.py [--n 100000] [--batch 2000]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time
from pathlib import Path

import gurobipy as gp
import numpy as np
import pandas as pd
from gurobipy import GRB

from lmpsens.dcopf import _gurobi_env
from lmpsens.distributions import GaussianCopulaT, MvGaussian, MvStudentT
from lmpsens.matpower import PGLIB_TAG, pglib_case

OUT = Path(__file__).resolve().parents[1] / "results" / "case118_sampling"
SEED = 20261112
SD_FRAC = 0.10
NU = 4.0
RHO = 0.5
TOL = 1e-7
MODELS = ("gauss", "tcopula", "tellip", "equi")


def build_models(sd):
    """Error models (name -> distribution) and whitening Cholesky factors (name -> L (k, k))."""
    k = len(sd)
    D = np.diag(sd**2)
    S = np.outer(sd, sd) * (RHO * np.ones((k, k)) + (1 - RHO) * np.eye(k))
    dist = {"gauss": MvGaussian(np.zeros(k), D), "tcopula": GaussianCopulaT(np.zeros(k), D, NU),
            "tellip": MvStudentT(np.zeros(k), D, NU), "equi": MvGaussian(np.zeros(k), S)}
    LD, LS = np.diag(sd), np.linalg.cholesky(S)
    return dist, {"gauss": LD, "tcopula": LD, "tellip": LD, "equi": LS}, LD, LS


class Regions:
    """Global table of price regions, keyed by LP basis, with binding constraints and QP distances.

    Labels (keys), LMPs and info are kept for every region. The polytope A xi <= b (A (rows, k)) and info['label_rows']
    are kept for at most `cap` regions (None: all), evicting the least-used (uses = samples assigned through `hit`;
    ties: oldest) when a new one is stored, plus every region with pin(lmp) True, never evicted. An evicted region's
    A, b are None; a later solve in it stores them again (`restored` True after that add). Walk needs cap None, and so
    do the case118_is readers of table.A / table.b (the scan, find_region, the region_cache.npz export).
    After each add, `slack` = max(A xi - b) of the solved sample in its region's polytope (<= TOL; near 0 on a face)."""

    def __init__(self, net, pd0, P, metrics, cap=None, pin=None):
        self.net, self.pd0, self.P, self.metrics = net, pd0, P, metrics
        self.key, self.A, self.b, self.lmp, self.info = {}, [], [], [], []
        self.cap, self.pin = cap, pin
        self.uses, self.evictable = np.zeros(64, np.int64), np.zeros(64, bool)  # (capacity,), grown by doubling
        self.restored, self.restores, self.evictions, self.slack = False, 0, 0, 0.0

    def set_cap(self, cap, pin=None):
        """Set the cap and pin rule after construction (regions already stored are re-pinned, then evicted to cap)."""
        self.cap, self.pin = cap, pin
        m = len(self.A)
        self.evictable[:m] = [self.A[r] is not None and (pin is None or not pin(np.asarray(self.lmp[r]))) for r in range(m)]
        self._evict(None)

    def hit(self, r, n):
        """Record n samples assigned to region r (LFU counts)."""
        self.uses[r] += n

    def _evict(self, keep):
        """Drop the polytopes of the least-used evictable regions (not `keep`) until at most cap are stored."""
        if self.cap is None:
            return
        m = len(self.A)
        while self.evictable[:m].sum() > self.cap:
            u = np.where(self.evictable[:m], self.uses[:m], np.iinfo(np.int64).max)
            if keep is not None:
                u[keep] = np.iinfo(np.int64).max
            j = int(np.argmin(u))
            self.A[j] = self.b[j] = self.info[j]["label_rows"] = None
            self.evictable[j] = False
            self.evictions += 1

    def add(self, xi):
        """Solve at forecast + P xi; return (global id, solve time in s)."""
        net = self.net
        t0 = time.perf_counter()
        load = self.pd0 + self.P @ xi
        pr = net.region(load)
        dt = time.perf_counter() - t0
        key = (pr.basis, tuple(np.flatnonzero((load <= 0) & (self.pd0 > 0))))  # the region also depends on each load's sign
        self.restored = False
        r = self.key.get(key)
        if r is not None and self.A[r] is not None:
            return r, dt
        x, vb = net._x.X, np.asarray(net._x.VBasis)
        G, N, _, _, L = net._sizes
        A, b = pr.G @ self.P, pr.h - pr.G @ self.pd0
        nz = np.abs(A).max(1) > 1e-12
        if (b[~nz] < -TOL).any():
            raise RuntimeError("empty region")
        A, b = A[nz], b[nz]
        if not (xi @ A.T <= b + TOL).all():
            raise RuntimeError("sample outside the region of its own basis")
        self.slack = float((xi @ A.T - b).max())
        if r is not None:  # evicted polytope: store it again
            self.A[r], self.b[r], self.info[r]["label_rows"] = A, b, [pr.labels[i] for i in np.flatnonzero(nz)]
            self.evictable[r], self.restored = True, True
            self.restores += 1
            self._evict(r)
            return r, dt
        fl = G + 3 * N + np.arange(L)
        lines = np.flatnonzero((vb[fl] != 0) & np.isfinite(net.flow_limit))
        gb = np.flatnonzero((vb[:G] != 0) & (net.gen_pmax > net.gen_pmin))
        info = dict(
            rows=len(b), nonpos=key[1], basis=pr.basis,
            binding_lines=tuple(int(l) for l in lines),
            line_signs=tuple(int(np.sign(x[fl[l]])) for l in lines),
            gens_at_max=tuple(int(g) for g in gb if vb[g] == -2),
            gens_at_min=tuple(int(g) for g in gb if vb[g] == -1),
            shed_mw=float(x[G:G + N].sum()), spill_mw=float(x[G + N:G + 2 * N].sum()),
            label_rows=[pr.labels[i] for i in np.flatnonzero(nz)],
        )
        for name, Lm in self.metrics.items():
            info[f"dist_{name}"] = qp_distance(A @ Lm, b)
        r = len(self.A)
        self.key[key] = r
        self.A.append(A), self.b.append(b), self.lmp.append(pr.lmp), self.info.append(info)
        if r >= len(self.uses):
            self.uses = np.r_[self.uses, np.zeros_like(self.uses)]
            self.evictable = np.r_[self.evictable, np.zeros_like(self.evictable)]
        self.evictable[r] = self.pin is None or not self.pin(np.asarray(pr.lmp))
        self._evict(r)
        return r, dt


def qp_distance(AL, b):
    """min |w| s.t. AL w <= b (w whitened error), via a Gurobi QP; 0 if w = 0 is feasible."""
    if (b >= -TOL).all():
        return 0.0
    m = gp.Model(env=_gurobi_env())
    w = m.addMVar(AL.shape[1], lb=-np.inf)
    m.addConstr(AL @ w <= b)
    m.setObjective(w @ w, GRB.MINIMIZE)
    m.optimize()
    if m.Status != GRB.OPTIMAL:
        raise RuntimeError(f"distance QP: Gurobi status {m.Status}")
    return float(np.sqrt(max(m.ObjVal, 0.0)))


class Cache:
    """One model's region cache: tests its stored regions in order of samples held so far, solves on a miss.
    solve_sample[i]: run-level index (assign's offset + position in the call) of the sample whose look-up made solve i
    (bookkeeping only).

    With a Regions cap: the table's LFU counts are halved when a cache starts (ageing, so earlier runs do not fix the
    kept set); skips = tests skipped because the region's polytope was evicted; resolves = solves in a region this
    cache already held (evicted, stored again), the cap's extra solves (not counted as the method's solves); boundary
    = solves after an evicted-region skip in the same call that found a region new to this cache with the sample
    within BOUNDARY of its face (max(A xi - b) >= -BOUNDARY): such a sample may lie within TOL of an evicted region
    too, which the uncapped cache could have assigned it to instead (upper-bound proxy for the boundary cases)."""

    BOUNDARY = 1e-6

    def __init__(self, table):
        self.table, self.ids, self.counts = table, [], []
        self.t_solve, self.t_lookup, self.tries, self.solve_sample = [], 0.0, 0, []
        self.skips, self.resolves, self.boundary = 0, 0, 0
        if table.cap is not None:
            table.uses //= 2

    def assign(self, x, offset, first):
        """(n,) global region id of samples x (n, k); `first` maps global id -> first sample index (this model)."""
        out = np.full(len(x), -1)
        t0 = time.perf_counter()
        order = np.argsort(-np.asarray(self.counts), kind="stable")
        skipped = False
        for j in order:
            idx = np.flatnonzero(out < 0)
            if len(idx) == 0:
                break
            r = self.ids[j]
            if self.table.A[r] is None:  # polytope evicted (Regions cap): found again by a solve
                self.skips += 1
                skipped = True
                continue
            self.tries += len(idx)
            ok = (x[idx] @ self.table.A[r].T <= self.table.b[r] + TOL).all(1)
            out[idx[ok]] = r
            self.table.hit(r, int(ok.sum()))
        self.t_lookup += time.perf_counter() - t0
        while (out < 0).any():
            i = np.flatnonzero(out < 0)[0]
            r, dt = self.table.add(x[i])
            self.t_solve.append(dt)
            self.solve_sample.append(offset + int(i))
            known = r in self.ids
            if known and not self.table.restored:
                A_, b_ = self.table.A[r], self.table.b[r]; v = x[i] @ A_.T - b_; j = np.argmax(v)
                raise RuntimeError(f"cached region missed its own sample: violation {v[j]:.3g} row {self.table.info[r]['label_rows'][j]}, |xi|max {np.abs(x[i]).max():.1f}")
            if known:
                self.resolves += 1
            else:
                self.ids.append(r), self.counts.append(0)
                self.boundary += int(skipped and self.table.slack >= -self.BOUNDARY)
            first.setdefault(r, offset + i)
            t0 = time.perf_counter()
            idx = np.flatnonzero(out < 0)
            self.tries += len(idx)
            ok = (x[idx] @ self.table.A[r].T <= self.table.b[r] + TOL).all(1)
            out[idx[ok]] = r
            self.table.hit(r, int(ok.sum()))
            self.t_lookup += time.perf_counter() - t0
        pos = {r: j for j, r in enumerate(self.ids)}
        for r, c in zip(*np.unique(out, return_counts=True)):
            self.counts[pos[r]] += int(c)
        return out


class Walk:
    """One run's region look-up by walking the region graph (benchmark: experiments/region_lookup, method C, K = 0).

    Each sample x follows the segment t x, t in [0, 1], from the forecast (xi = 0, region r0) to itself. In region r
    the segment leaves through the row with the smallest step t = b_j / (a_j . x) over rows with a_j . x > 0; the
    sample moves to the neighbour across that row, found among the regions already seen across (r, j) by a polytope
    test at STEP MW (max norm) past the exit point, else by an OPF solve there (Regions.add, which stores a new
    region). It stops in the first region that holds x (the polytope test A x <= b + TOL, as in Cache). Samples are
    grouped by their current region, so one matrix product serves a group. Fallback to a solve at the sample itself:
    an exit point within STEP of the sample, more than MAX_STEPS steps, or a solve past an exit whose region does
    not hold its own solve point. Same interface as Cache: assign, ids (regions holding samples), t_solve,
    t_lookup, solve_sample (per solve, the run-level index offset + position of the sample being looked up; -1 for
    the forecast solve in __init__; bookkeeping only)."""

    STEP, MAX_STEPS = 1e-4, 2000

    def __init__(self, table):
        if table.cap is not None:
            raise ValueError("Walk reads every region's polytope: use Regions(cap=None)")
        self.table, self.adj, self.ids, self.t_solve, self.t_lookup = table, {}, [], [], 0.0
        self.solve_sample = []
        self.r0 = self._solve(np.zeros(table.P.shape[1]), -1)
        self.seen = set()

    def _solve(self, xi, sample):
        r, dt = self.table.add(xi)
        self.t_solve.append(dt)
        self.solve_sample.append(int(sample))
        return r

    def assign(self, x, offset, first):
        """(n,) global region id of samples x (n, k); `first` maps global id -> first sample index (this run)."""
        t0, s0 = time.perf_counter(), sum(self.t_solve)
        tab, n = self.table, len(x)
        cur, res, steps = np.full(n, self.r0), np.full(n, -1), np.zeros(n, int)
        dt = self.STEP / np.maximum(np.abs(x).max(1), 1e-12)
        act = np.arange(n)
        while len(act):
            act = act[np.argsort(cur[act], kind="stable")]
            nxt = []
            for g in np.split(act, np.flatnonzero(np.diff(cur[act])) + 1):
                r = cur[g[0]]
                A, b = tab.A[r], tab.b[r]
                AX = x[g] @ A.T
                ins = (AX <= b + TOL).all(1)
                res[g[ins]] = r
                g, AX = g[~ins], AX[~ins]
                if not len(g):
                    continue
                with np.errstate(divide="ignore", invalid="ignore"):
                    ratio = np.where(AX > 1e-12, b / AX, np.inf)
                j = ratio.argmin(1)
                te = ratio[np.arange(len(g)), j]
                steps[g] += 1
                for jj in np.unique(j):
                    h = g[j == jj]
                    th = te[j == jj] + dt[h]
                    far = (th >= 1) | (steps[h] > self.MAX_STEPS)
                    for i in h[far]:
                        res[i] = self._solve(x[i], offset + i)
                    h, th = h[~far], th[~far]
                    if not len(h):
                        continue
                    Y = th[:, None] * x[h]
                    cand = self.adj.setdefault((int(r), int(jj)), [])
                    left = np.ones(len(h), bool)
                    for c in cand:
                        li = np.flatnonzero(left)
                        ok = (Y[li] @ tab.A[c].T <= tab.b[c] + TOL).all(1)
                        cur[h[li[ok]]] = c
                        left[li[ok]] = False
                        if not left.any():
                            break
                    stuck = np.zeros(len(h), bool)
                    while left.any():
                        li = np.flatnonzero(left)
                        c = self._solve(Y[li[0]], offset + h[li[0]])
                        if c not in cand:
                            cand.append(c)
                        ok = (Y[li] @ tab.A[c].T <= tab.b[c] + TOL).all(1)
                        if not ok[0]:  # the solve point is outside (by > TOL) its own basis's region
                            i = h[li[0]]
                            res[i] = self._solve(x[i], offset + i)
                            stuck[li[0]] = True
                            left[li[0]] = False
                        cur[h[li[ok]]] = c
                        left[li[ok]] = False
                    nxt.append(h[~stuck])
            act = np.concatenate(nxt) if nxt else np.zeros(0, int)
        u, i0 = np.unique(res, return_index=True)
        for r, i in zip(u, i0):
            first.setdefault(int(r), offset + int(i))
            if r not in self.seen:
                self.seen.add(r)
                self.ids.append(int(r))
        self.t_lookup += time.perf_counter() - t0 - (sum(self.t_solve) - s0)
        return res


def solve_log(cache, run):
    """One row per OPF solve of a look-up (Walk or Cache): run, solve (0-based order), sample (run-level index of the
    sample being looked up; -1 for Walk's forecast solve), t_solve (s)."""
    return pd.DataFrame({"run": run, "solve": np.arange(len(cache.t_solve)), "sample": cache.solve_sample,
                         "t_solve": cache.t_solve})


def ptdf(net):
    """(L, N) MW flow per MW injected at each bus, withdrawn at the reference bus (DC, B-theta)."""
    N, L = net.n_bus, len(net.lines)
    C = np.zeros((L, N))
    for l, (i, j) in enumerate(net.lines):
        C[l, i], C[l, j] = 1.0, -1.0
    Bf = C / net.reactance[:, None]
    keep = np.arange(N) != net.ref_bus
    X = np.zeros((N, N))
    X[np.ix_(keep, keep)] = np.linalg.inv((C.T @ Bf)[np.ix_(keep, keep)])
    return Bf @ X


def mass_count(counts, q):
    """Number of largest regions needed to hold fraction q of the samples."""
    c = np.sort(counts)[::-1].cumsum() / counts.sum()
    return int(np.searchsorted(c, q - 1e-12) + 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=100_000)
    ap.add_argument("--batch", type=int, default=2000)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    case, net = pglib_case()
    pd0 = case.pd
    loaded = np.flatnonzero(pd0 > 0)
    k = len(loaded)
    P = np.zeros((net.n_bus, k))
    P[loaded, np.arange(k)] = 1.0
    sd = SD_FRAC * pd0[loaded]
    dist, whiten, LD, LS = build_models(sd)
    table = Regions(net, pd0, P, {"D": LD, "equi": LS})
    r0, _ = table.add(np.zeros(k))  # forecast region = global id 0
    lmp0 = table.lmp[r0]

    rows, stats, firsts, x_check, t_all = [], {}, {}, {}, time.perf_counter()
    for m, name in enumerate(MODELS):
        rng = np.random.default_rng(SEED + m)
        cache, first = Cache(table), {}
        t0 = time.perf_counter()
        t_sample, region, radius, negload = 0.0, [], [], []
        for s in range(0, args.n, args.batch):
            ts = time.perf_counter()
            x = dist[name].sample(min(args.batch, args.n - s), rng)
            t_sample += time.perf_counter() - ts
            region.append(cache.assign(x, s, first))
            if s == 0:
                x_check[name] = (x[-200:], region[0][-200:])
            radius.append(np.linalg.norm(np.linalg.solve(whiten[name], x.T), axis=0))
            negload.append((pd0[loaded] + x < 0).any(1))
        t_total = time.perf_counter() - t0
        stats[name] = dict(solves=len(cache.ids), t_solve=np.array(cache.t_solve), t_lookup=cache.t_lookup,
                           tries=cache.tries / args.n, t_total=t_total, t_sample=t_sample)
        firsts[name] = first
        rows.append(pd.DataFrame({"model": name, "sample": np.arange(args.n), "region": np.concatenate(region),
                                  "radius": np.concatenate(radius), "neg_load": np.concatenate(negload)}))
        print(f"{name}: {len(cache.ids)} regions, {t_total:.1f} s, {cache.tries / args.n:.2f} regions tried/sample",
              flush=True)
    t_all = time.perf_counter() - t_all
    df = pd.concat(rows, ignore_index=True)

    R = len(table.lmp)
    lmp = np.array(table.lmp)
    # check: cached LMPs against direct solves, last 200 samples of each model's first batch
    check = {name: np.abs(np.array([net.solve(pd0 + P @ xi).lmp for xi in xc]) - lmp[rc]).max()
             for name, (xc, rc) in x_check.items()}
    info = table.info
    shed = np.array([i["shed_mw"] > 1e-9 for i in info])
    spill = np.array([i["spill_mw"] > 1e-9 for i in info])
    changed = np.abs(lmp - lmp0).max(1) > 1e-6
    # cache entries with the same basis differ only in which loads are <= 0: same prices, one price region
    basis_id = pd.factorize(pd.Series([i["basis"] for i in info]))[0]
    df["basis_id"] = basis_id[df.region]
    df["shed"], df["spill"], df["lmp_changed"] = shed[df.region], spill[df.region], changed[df.region]

    # buses: min, median, max forecast LMP, and the bus with the largest LMP sd under the Gaussian
    order0 = np.argsort(lmp0, kind="stable")
    g = df.region[df.model == "gauss"].to_numpy()
    sd_bus = lmp[g].std(0)
    pick = [order0[0], order0[len(order0) // 2], order0[-1]]
    vol = int(np.argmax(sd_bus))
    if vol not in pick:
        pick.append(vol)
    bus_ids = case.bus_ids
    for i in pick:
        df[f"lmp_{bus_ids[i]}"] = lmp[df.region, i]
    df.to_parquet(OUT / "samples.parquet", index=False)

    reg = pd.DataFrame({
        "region": np.arange(R), "basis_id": basis_id,
        "rows": [i["rows"] for i in info],
        "binding_lines": [" ".join(f"{'+' if s > 0 else '-'}{l}" for l, s in zip(i["binding_lines"], i["line_signs"]))
                          for i in info],
        "gens_at_max": [" ".join(map(str, i["gens_at_max"])) for i in info],
        "gens_at_min": [" ".join(map(str, i["gens_at_min"])) for i in info],
        "lmp_min": lmp.min(1), "lmp_mean": lmp.mean(1), "lmp_max": lmp.max(1),
        "max_abs_lmp_change": np.abs(lmp - lmp0).max(1),
        "loads_nonpos": [" ".join(str(bus_ids[j]) for j in i["nonpos"]) for i in info],
        "shed_mw": [i["shed_mw"] for i in info], "spill_mw": [i["spill_mw"] for i in info],
        "dist_D": [i["dist_D"] for i in info], "dist_equi": [i["dist_equi"] for i in info],
    })
    for name in MODELS:
        reg[f"first_{name}"] = pd.array([firsts[name].get(r) for r in range(R)], dtype="Int64")
        reg[f"count_{name}"] = np.bincount(df.region[df.model == name], minlength=R)
    reg.to_parquet(OUT / "regions.parquet", index=False)
    np.savez(OUT / "region_lmp.npz", lmp=lmp, bus_ids=bus_ids, seeds=SEED + np.arange(len(MODELS)))

    # ---- summary
    H = ptdf(net)[:, loaded]
    n = args.n

    def se(p):
        return np.sqrt(p * (1 - p) / n)

    tot_sd = {"independent (gauss, tcopula, tellip)": np.sqrt((sd**2).sum()),
              "equi": np.sqrt(sd.sum()**2 * RHO + (1 - RHO) * (sd**2).sum())}
    A0, b0 = table.A[r0], table.b[r0]
    near = {}
    for mname, Lm in (("D", LD), ("equi", LS)):
        d = b0 / np.linalg.norm(A0 @ Lm, axis=1)
        j = np.argsort(d)[:3]
        near[mname] = [(d[i], info[r0]["label_rows"][i]) for i in j]
    Lw = "\n".join
    L = [
        "# Direct sampling of four error models, PGLib IEEE 118-bus\n",
        f"Case: PGLib-OPF {PGLIB_TAG} pglib_opf_case118_ieee.m, linear costs (c1), VOLL and spill cost 1000 $/MWh. "
        f"Forecast = case Pd ({pd0.sum():.0f} MW, not moved). All {k} loaded buses uncertain, sd {SD_FRAC:.0%} of each "
        f"forecast load (MW, not scaled; {sd.min():.1f} to {sd.max():.1f} MW). Total-load sd: "
        + ", ".join(f"{a} {v:.1f} MW" for a, v in tot_sd.items()) + ". "
        f"Models: gauss = independent Gaussian; tcopula = t marginals nu = {NU:g}, Gaussian copula R = I; "
        f"tellip = elliptical t, nu = {NU:g}, cov diag(sd^2); equi = Gaussian, equicorrelation {RHO}. "
        f"{n:,} plain iid samples per model, seeds {', '.join(f'{m} {SEED + i}' for i, m in enumerate(MODELS))} "
        "(np.random.default_rng). Serial timings, one thread.\n",
        "Whitened radius |L^-1 xi| (sqrt(99) = 9.95). Region distances: min over the region of the whitened norm "
        "(QP), metric D = diag(sd^2) for gauss / tcopula / tellip, the equi covariance for equi. "
        "Standard errors (binomial, iid) in brackets.\n",
        f"Forecast region (global id 0): {info[r0]['rows']} basis-derived rows, binding lines "
        f"{reg.binding_lines[r0] or 'none'} (0-based Network line index, sign = flow direction), "
        f"LMP {lmp0.min():.2f} to {lmp0.max():.2f} $/MWh. Nearest facets (sd): "
        + "; ".join(f"metric {mn}: " + ", ".join(f"{d:.2f} ({a} {b} {c})" for d, (a, b, c) in v) for mn, v in near.items())
        + ".\n",
        f"Buses: forecast LMP min {bus_ids[pick[0]]} ({lmp0[pick[0]]:.2f}), median {bus_ids[pick[1]]} "
        f"({lmp0[pick[1]]:.2f}), max {bus_ids[pick[2]]} ({lmp0[pick[2]]:.2f} $/MWh)"
        + (f", most volatile under gauss {bus_ids[vol]} ({lmp0[vol]:.2f})" if len(pick) > 3 else
           f"; most volatile under gauss is bus {bus_ids[vol]}, already listed") + " (MATPOWER numbers).\n",
        "## Regions, discovery and concentration\n",
        "Price region = LP basis. A cache entry (one OPF solve) is a basis plus the set of buses with load <= 0, "
        "since the shed bound max(load, 0) splits a basis's region where a load changes sign; entries of one basis "
        "have the same LMPs. Discovery, masses and counts below are per price region (basis).\n",
        "| model | solves (cache entries) | price regions (bases) | distinct LMP vectors | entries with a load <= 0 | bases found by n = 1e2 / 1e3 / 1e4 / 1e5 | top-1 mass | top-3 mass | regions for 99% | 99.9% | binding lines (distinct) | rank [PTDF rows; 1] |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    vis = {}
    for name in MODELS:
        d = df[df.model == name]
        c = np.bincount(d.basis_id, minlength=basis_id.max() + 1)
        f = d.groupby("basis_id")["sample"].min().to_numpy()
        vis[name] = np.flatnonzero(reg[f"count_{name}"].to_numpy() > 0)
        disc = " / ".join(str(int((f < q).sum())) if q <= n else "-" for q in (100, 1000, 10_000, 100_000))
        cs = np.sort(c)[::-1] / n
        lines = sorted({l for r in vis[name] for l in info[r]["binding_lines"]})
        rank = np.linalg.matrix_rank(np.vstack([H[lines], np.ones(k)])) if lines else 1
        nlmp = len({tuple(np.round(lmp[r], 6)) for r in vis[name]})
        nneg = sum(len(info[r]["nonpos"]) > 0 for r in vis[name])
        L.append(f"| {name} | {stats[name]['solves']} | {(c > 0).sum()} | {nlmp} | {nneg} | {disc} | {cs[0]:.4f} ({se(cs[0]):.4f}) | "
                 f"{cs[:3].sum():.4f} | {mass_count(c, 0.99)} | {mass_count(c, 0.999)} | "
                 f"{len(lines)} ({' '.join(map(str, lines))}) | {rank} |")
    L += ["", "## Radius, price spread, shedding\n",
          "| model | radius median / 99% / max | P(forecast price region) | P(LMP vector changes) | P(shed) | P(spill) | P(some load < 0) | distance of visited price regions: nearest ≠ forecast / farthest (sd) |",
          "|---|---|---|---|---|---|---|---|"]
    for name in MODELS:
        d = df[df.model == name]
        rq = np.quantile(d.radius, [0.5, 0.99])
        p0, pc = (d.basis_id == basis_id[r0]).mean(), d.lmp_changed.mean()
        dd = reg.loc[vis[name]].groupby("basis_id")["dist_D" if name != "equi" else "dist_equi"].min()
        L.append(f"| {name} | {rq[0]:.2f} / {rq[1]:.2f} / {d.radius.max():.2f} | {p0:.4f} ({se(p0):.4f}) | "
                 f"{pc:.4f} ({se(pc):.4f}) | {d.shed.mean():.5f} ({se(d.shed.mean()):.5f}) | {d.spill.mean():.5f} | {d.neg_load.mean():.5f} | "
                 f"{dd[dd > 0].min() if (dd > 0).any() else float('nan'):.2f} / {dd.max():.2f} |")
    L += ["", "## LMP quantiles at chosen buses ($/MWh): 50% / 99% / 99.9%\n",
          "| model | " + " | ".join(f"bus {bus_ids[i]}" for i in pick) + " |",
          "|---|" + "---|" * len(pick)]
    for name in MODELS:
        d = df[df.model == name]
        L.append(f"| {name} | " + " | ".join(
            " / ".join(f"{v:.2f}" for v in np.quantile(d[f'lmp_{bus_ids[i]}'], [0.5, 0.99, 0.999], method='inverted_cdf'))
            + f" (P change {(d[f'lmp_{bus_ids[i]}'] != lmp0[i]).mean():.4f})" for i in pick) + " |")
    L += ["", "## Regions the Gaussian never visits\n",
          "| model | price regions (bases) not visited by gauss | their mass (se) | LMP vectors not seen under gauss | their mass (se) |",
          "|---|---|---|---|---|"]
    gset = set(df.basis_id[df.model == "gauss"])
    gl = {tuple(np.round(lmp[r], 6)) for r in vis["gauss"]}
    newl = np.array([tuple(np.round(lmp[r], 6)) not in gl for r in range(R)])
    for name in MODELS[1:]:
        d = df[df.model == name]
        vb = set(d.basis_id)
        new = vb - gset
        pm = d.basis_id.isin(new).mean()
        pl = newl[d.region].mean()
        nl = len({tuple(np.round(lmp[r], 6)) for r in vis[name] if newl[r]})
        L.append(f"| {name} | {len(new)} of {len(vb)} | {pm:.4f} ({se(pm):.4f}) | {nl} | {pl:.4f} ({se(pl):.4f}) |")
    L += ["", "Check: max |LMP cached - direct solve| over all buses, last 200 samples of each model's first batch: "
          + ", ".join(f"{m} {v:.1e}" for m, v in check.items()) + " $/MWh.",
          "", "## Timing (serial)\n",
          "| model | per region solve (Network.region) | look-up per sample | regions tried per sample (mean) | sampling per sample | total |",
          "|---|---|---|---|---|---|"]
    for name in MODELS:
        s = stats[name]
        L.append(f"| {name} | {1e3 * s['t_solve'].mean():.1f} ms (x {len(s['t_solve'])}) | "
                 f"{1e6 * s['t_lookup'] / n:.1f} µs | {s['tries']:.2f} | {1e6 * s['t_sample'] / n:.1f} µs | "
                 f"{s['t_total']:.1f} s |")
    L += [f"\nAll models: {t_all:.1f} s, {R} cache entries, {basis_id.max() + 1} price regions (bases), over all models. Distance QPs are inside the "
          "region-solve totals' wall clock but not in 'per region solve'.\n",
          "## Files\n",
          "`samples.parquet`: model, sample (index within model), region (global cache-entry id), basis_id (price region), radius (whitened), neg_load "
          "(some bus load < 0), shed, spill (region has shedding / spill at its solve point), lmp_changed (region "
          f"LMP vector differs from the forecast's), lmp_<bus> ($/MWh, MATPOWER bus numbers {', '.join(str(bus_ids[i]) for i in pick)}).\n",
          "`regions.parquet`: region, loads_nonpos (MATPOWER buses with load <= 0; regions are keyed by basis and this set), rows (basis-derived facet rows in xi-space, an upper bound on facets), "
          "binding_lines (0-based Network line indices, +/- flow direction), gens_at_max / gens_at_min (0-based "
          "Network generator indices, excluding pmin = pmax units), lmp_min / lmp_mean / lmp_max over buses, "
          "max_abs_lmp_change vs forecast ($/MWh), shed_mw / spill_mw at the solve point, dist_D / dist_equi "
          "(whitened distance from the forecast, sd), first_<model> (first sample index that found it), "
          "count_<model> (samples in it).\n",
          "`region_lmp.npz`: lmp (R, 118) $/MWh, bus_ids, seeds.\n"]
    (OUT / "summary.md").write_text(Lw(L) + "\n")
    print(Lw(L))


if __name__ == "__main__":
    main()
