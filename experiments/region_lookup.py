"""Benchmark: assigning Monte Carlo samples to cached DC-OPF price regions (118-bus nested runs).

Samples: the first --draws theta draws (R = 1000 errors xi each, MW, k = 99 loaded buses) of
  plain  plain nested Student-t 'all' run, results/case118_nested/allbus_t_B1000 (theta seed 20269100, inner
         samples 20269200; experiments/case118_nested copula_sample)
  is     importance-sampling nested t run, results/case118_is (theta seed 20269100, inner samples 20261610;
         defensive mixture alpha, c, gamma from that run's design.parquet; scan regenerated)
Both are regenerated and their regions checked against the saved runs (LMP vectors, and keys for is).

A region is one LP basis plus the set of loaded buses with load <= 0 (the key, as experiments/case118_sampling
Regions); its polytope A xi <= b is built from the basis (Network.region). Methods, all called once per theta draw
(1000 samples) as in the production runs; every method's assignment is compared with A's, region by key:
  A          case118_sampling.Cache.assign, unchanged (loop over cached regions by running count; region solve on
             a miss, then the remaining misses are tested against the new region)
  loop K     test the top K regions by running count one at a time (A's loop), then
  batch K m  test the top K regions in batches each holding >= m of the estimated mass (stacked rows, one matmul,
             np.maximum.reduceat per region), re-batched every draw; K = all is 'D'
  double C q batches of 1, 2, 4, 8, ... regions (stacked as in batch) over the top regions by running count, up to
             a cap of C regions or estimated mass q, whichever comes first; the searched part is re-ranked every draw
  + region   leftovers as in A (region solve + test of the other leftovers)
  + basis    leftovers solved directly (Network.solve, basis only, ~0.5 ms), region found by key; polytopes are
             built only when a region enters the top K
  + walk     leftovers walk the region graph along the ray from the forecast (xi = 0) to the sample: exit facet =
             smallest step at which a row becomes tight; the neighbour across (region, row) comes from a cached
             adjacency list (checked by a polytope test just past the exit), else from a region solve there
Each configuration runs twice on the same samples: cold (empty cache, as in a real run) and warm (the cache its
cold pass ended with: all regions stored, counts from the cold pass). Serial, one thread.

Facets: for the top --reduce regions (by count, plain cold run of A) the non-redundant rows, exactly (rows hit by
rays from the Chebyshev centre are facets; every other row by an LP: max a_j xi over the other rows, redundant if
<= b_j + 1e-7). Warm runs are repeated with those regions' rows reduced.

Writes results/region_lookup/: timings.parquet (one row per data, config, pass), facets.parquet (per reduced region),
ranks.parquet (per data and region rank: count, first-draw), summary.md.

Run:  uv run python experiments/region_lookup.py --part data --cache DIR      (generate and check samples)
      uv run python experiments/region_lookup.py --part run --data plain --configs A,loop-basis --cache DIR
      uv run python experiments/region_lookup.py --part summary
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import pickle
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.case118_sampling import TOL, Cache, Regions
from lmpsens import copula as cop

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "region_lookup"
R_DRAW = 1000
SEED_THETA = 20269100  # allbus_t_B1000, variant 'all' (v = 0): theta SEED + 100
SEED_PLAIN = 20269200  # allbus_t_B1000, variant 'all': inner samples SEED + 200
SEED_IS = 20261610  # case118_is nested t inner samples (SEED + 10)
STEP = 1e-4  # MW (max norm) past an exit point, to land in the next region
MAX_STEPS = 2000
KS = (0, 5, 10, 20, 50, 100, 200)
MIN_COUNT = 5  # online reduction: a region's share is trusted only from this many samples on


# ---- samples ----------------------------------------------------------------------------------------------------

def plain_samples(n_draws):
    """(n_draws * R, k) errors (MW) of the plain nested t 'all' run, first n_draws theta draws."""
    from experiments import case118_nested as cn
    from experiments.case118_is_prod import family_model
    _, m, rc, groups = family_model("t")
    draws, _ = cn.draw_theta(np.random.default_rng(SEED_THETA), m, rc, groups, n_draws, {})
    rng = np.random.default_rng(SEED_PLAIN)
    k = len(m["sd"])
    return np.vstack([cop.copula_sample(rng.standard_normal((R_DRAW, k)), b, s, m["sd"], Rb, cop.shape_table(nu, g),
                                       *cop.marg(m))[0]
                      for b, s, Rb, nu, g in draws])


def is_samples(n_draws):
    """(n_draws * R, k) errors (MW) of the importance-sampling nested t run (proposal draws), first n_draws draws."""
    from experiments import case118_is as ci
    from experiments import case118_nested as cn
    from experiments.case118_is_prod import family_model
    case, table, _, _ = cn.setup()
    inp, m, rc, groups = family_model("t")
    _, _, modes, _, _ = ci.run_scan(table, m, inp, case)
    comps, members = ci.components(modes)
    best = ci.pick(pd.read_parquet(ROOT / "results" / "case118_is" / "design.parquet"))
    alpha, c, gamma = float(best.alpha), float(best.c), float(best.gamma)
    draws, _ = cn.draw_theta(np.random.default_rng(SEED_THETA), m, rc, groups, n_draws, {})
    rng = np.random.default_rng(SEED_IS)
    k = len(m["sd"])
    xs = []
    for b, s, Rb, nu, g in draws:
        P = ci.comp_probs(modes, members, np.broadcast_to(b, k), np.broadcast_to(s, k), m["sd"], Rb, nu, g)
        xs.append(ci.sample_mixture(rng, R_DRAW, b, s, m["sd"], Rb, nu, g, comps, ci.mixture_pi(P, gamma),
                                    alpha, c)[0])
    return np.vstack(xs), dict(alpha=alpha, c=c, gamma=gamma)


def saved_regions(data, n):
    """Saved per-sample LMP vectors (n, 118) $/MWh, case bus order, and keys (is only; else None)."""
    from lmpsens.matpower import pglib_case
    bus_ids = pglib_case()[0].bus_ids
    if data == "plain":
        d = ROOT / "results" / "case118_nested" / "allbus_t_B1000"
        s = pd.read_parquet(d / "nested_samples.parquet", columns=["variant", "draw", "sample", "region"])
        s = s[(s.variant == "all") & (s.draw < n // R_DRAW)].sort_values(["draw", "sample"])
        rg = pd.read_parquet(d / "regions.parquet").set_index("region")
        return rg[[f"lmp_{b}" for b in bus_ids]].loc[s.region].to_numpy(), None
    d = ROOT / "results" / "case118_is"
    s = pd.read_parquet(d / "samples.parquet", columns=["run", "draw", "sample", "region"])
    s = s[(s.run == "nested t") & (s.draw < n // R_DRAW)].sort_values(["draw", "sample"])
    rg = pd.read_parquet(d / "regions.parquet").set_index("region").loc[s.region]
    keys = [(tuple(int(v) for v in b_.split()), tuple(int(v) for v in p_.split()))
            for b_, p_ in zip(rg.basis, rg.nonpos)]
    return rg[[f"lmp_{b}" for b in bus_ids]].to_numpy(), keys


def load_samples(data, n_draws, cache_dir):
    f = Path(cache_dir) / f"{data}_{n_draws}.npy" if cache_dir else None
    if f is not None and f.exists():
        return np.load(f)
    x = plain_samples(n_draws) if data == "plain" else is_samples(n_draws)[0]
    if f is not None:
        np.save(f, x)
    return x


def network():
    """(net, pd0 (118,), P (118, k)) of the PGLib 118-bus case, all loaded buses uncertain."""
    from lmpsens.matpower import pglib_case
    case, net = pglib_case()
    pd0 = case.pd
    loaded = np.flatnonzero(pd0 > 0)
    P = np.zeros((net.n_bus, len(loaded)))
    P[loaded, np.arange(len(loaded))] = 1.0
    return net, pd0, P


# ---- region store -----------------------------------------------------------------------------------------------

class Table:
    """Regions keyed by (basis, nonpositive loads): LMPs, one point inside, polytope A xi <= b (built lazily).
    rowid[r] maps the rows in use to the full basis-derived rows (for reduced rows)."""

    def __init__(self, net, pd0, P):
        self.net, self.pd0, self.P, self.N = net, pd0, P, net.n_bus
        self.key, self.keys, self.lmp, self.pt = {}, [], [], []
        self.A, self.b, self.rowid = [], [], []
        self.st = dict(n_basis=0, t_basis=0.0, n_region=0, t_region=0.0)

    def __len__(self):
        return len(self.keys)

    def _key(self, load):
        vb = np.asarray(self.net._x.VBasis)
        return tuple(int(v) for v in np.flatnonzero(vb == 0)), tuple(int(v) for v in np.flatnonzero((load <= 0) & (self.pd0 > 0)))

    def _store(self, key, lmp, xi):
        r = len(self.keys)
        self.key[key] = r
        self.keys.append(key), self.lmp.append(lmp), self.pt.append(np.array(xi))
        self.A.append(None), self.b.append(None), self.rowid.append(None)
        return r

    def solve(self, xi):
        """Basis only: OPF at forecast + P xi, region id by key (stored without polytope if new)."""
        t0 = time.perf_counter()
        load = self.pd0 + self.P @ xi
        res = self.net.solve(load)
        key = self._key(load)
        r = self.key.get(key)
        if r is None:
            r = self._store(key, res.lmp, xi)
        self.st["n_basis"] += 1
        self.st["t_basis"] += time.perf_counter() - t0
        return r

    def region(self, xi):
        """OPF and polytope at forecast + P xi (Network.region, as Regions.add); stores or completes the region."""
        t0 = time.perf_counter()
        load = self.pd0 + self.P @ xi
        pr = self.net.region(load)
        key = (tuple(int(v) for v in pr.basis), tuple(int(v) for v in np.flatnonzero((load <= 0) & (self.pd0 > 0))))
        r = self.key.get(key)
        if r is None:
            r = self._store(key, pr.lmp, xi)
        if self.A[r] is None:
            A, b = pr.G @ self.P, pr.h - pr.G @ self.pd0
            nz = np.abs(A).max(1) > 1e-12
            if (b[~nz] < -TOL).any():
                raise RuntimeError("empty region")
            if not (A[nz] @ xi <= b[nz] + TOL).all():
                raise RuntimeError("sample outside the region of its own basis")
            self.A[r], self.b[r], self.rowid[r] = A[nz], b[nz], np.flatnonzero(nz)
        self.st["n_region"] += 1
        self.st["t_region"] += time.perf_counter() - t0
        return r

    def build(self, r):
        """Polytope of stored region r, from a region solve at its stored point."""
        if self.region(self.pt[r]) != r:
            raise RuntimeError("region solve at a stored point returned another basis")


def canonical(net):
    """Key -> key with the flow variables of identical parallel lines (same buses, reactance, limit) mapped to the
    group's first line. Their flows are equal, so when they sit at the limit either one can be the basic variable:
    two bases, one region (same polytope and LMPs)."""
    G, N, _, _, L = net._sizes
    grp = {}
    for l, (i, j) in enumerate(net.lines):
        grp.setdefault((min(i, j), max(i, j), net.reactance[l], net.flow_limit[l]), []).append(l)
    off = G + 3 * N
    rep = {off + l: off + g[0] for g in grp.values() if len(g) > 1 for l in g}
    return lambda key: (tuple(sorted(rep.get(v, v) for v in key[0])), key[1])


def test_in(x, A, b):
    """(n,) x (n, k) in {A x <= b + TOL}."""
    return (x @ A.T <= b + TOL).all(1)


# ---- methods ----------------------------------------------------------------------------------------------------

class Method:
    """head 'loop' | 'batch' over the top K regions by running count (K None = all), or 'double' (batches of 1, 2, 4,
    ... regions over the top regions up to cap K or estimated mass m), then tail 'region' | 'basis' | 'walk' for
    leftovers. assign(x) -> (n,) region ids (Table ids) for one draw."""

    def __init__(self, net, pd0, P, head="loop", K=None, m=None, tail="region"):
        self.tab = Table(net, pd0, P)
        self.head, self.K, self.m, self.tail = head, K, m, tail
        self.counts = np.zeros(0, int)
        self.adj = {}
        self.stacks = {}
        self.st = dict(iters=0, tests=0, row_tests=0, walked=0, walk_steps=0, fallback=0, t_stack=0.0, leftovers=0,
                       t_walk=0.0, t_mm=0.0, t_in=0.0, t_exit=0.0, t_cand=0.0, t_reduce=0.0, n_reduced=0)
        self.reduce_p, self.reduced = None, set()
        self.tests_r = {}  # walk: sample tests per region (walk groups and neighbour checks)  # online facet reduction above estimated probability reduce_p
        self.r0 = self.tab.region(np.zeros(P.shape[1])) if tail == "walk" else None

    def _order(self):
        c = np.zeros(len(self.tab), int)
        c[:len(self.counts)] = self.counts
        o = np.argsort(-c, kind="stable")
        if self.head == "double":  # searched part: top regions up to cap K or estimated mass m, whichever first
            cum = np.cumsum(c[o]) / max(c.sum(), 1)
            n = min(self.K, int(np.searchsorted(cum, self.m - 1e-12)) + 1, len(o)) if c.sum() else 0
            return o[:n], c
        return o if self.K is None else o[:self.K], c

    def _need_poly(self, ids):
        for r in ids:
            if self.tab.A[r] is None:
                self.tab.build(r)

    def _loop(self, x, out, ids):
        st, tab = self.st, self.tab
        for r in ids:
            idx = np.flatnonzero(out < 0)
            if len(idx) == 0:
                break
            st["iters"] += 1
            st["tests"] += len(idx)
            st["row_tests"] += len(idx) * len(tab.b[r])
            out[idx[test_in(x[idx], tab.A[r], tab.b[r])]] = r

    def _batches(self, ids, c):
        """Split ids (ranked) into batches each holding >= m of the estimated mass (the last holds the rest)."""
        cs = np.cumsum(c[ids]) / max(c.sum(), 1)
        out, s = [], 0
        while s < len(ids):
            base = cs[s - 1] if s else 0.0
            e = min(max(int(np.searchsorted(cs, base + self.m - 1e-12)) + 1, s + 1), len(ids))
            out.append(ids[s:e])
            s = e
        return out

    def _stack(self, s_):
        key = tuple(int(r) for r in s_)
        hit = self.stacks.get(key)
        if hit is None:
            t0 = time.perf_counter()
            A = np.vstack([self.tab.A[r] for r in s_])
            b = np.concatenate([self.tab.b[r] for r in s_])
            offs = np.r_[0, np.cumsum([len(self.tab.b[r]) for r in s_])[:-1]]
            hit = (A, b, offs, np.asarray(s_))
            self.st["t_stack"] += time.perf_counter() - t0
        self.used[key] = hit
        return hit

    def _batch(self, x, out, ids, c):
        st = self.st
        self.used = {}
        if self.head == "double":  # batches of 1, 2, 4, 8, ... regions
            e = np.minimum(2 ** np.arange(1, int(np.log2(max(len(ids), 1))) + 2) - 1, len(ids))
            batches = [ids[a:b] for a, b in zip(np.r_[0, e[:-1]], e) if b > a]
        else:
            batches = self._batches(ids, c)
        for bt in batches:
            idx = np.flatnonzero(out < 0)
            if len(idx) == 0:
                break
            # stacks of <= 60,000 rows; samples in blocks so a block's product stays <= 8M entries
            rows = np.array([len(self.tab.b[r]) for r in bt])
            cut = np.flatnonzero(np.diff(np.cumsum(rows) // 60_000)) + 1
            hits = np.full(len(idx), -1)
            for s_ in np.split(bt, cut):
                A, b, offs, rid = self._stack(s_)
                blk = max(1, 8_000_000 // len(b))
                for lo in range(0, len(idx), blk):
                    i = idx[lo:lo + blk]
                    sel = hits[lo:lo + blk] < 0
                    if not sel.any():
                        continue
                    st["iters"] += 1
                    st["tests"] += int(sel.sum()) * len(rid)
                    st["row_tests"] += int(sel.sum()) * len(b)
                    V = x[i[sel]] @ A.T - b
                    ins = np.maximum.reduceat(V, offs, axis=1) <= TOL
                    has = ins.any(1)
                    h = hits[lo:lo + blk]
                    h[np.flatnonzero(sel)[has]] = rid[ins.argmax(1)[has]]
                    hits[lo:lo + blk] = h
            out[idx] = hits
        self.stacks = self.used

    def _tail_region(self, x, out):
        while (out < 0).any():
            i = np.flatnonzero(out < 0)[0]
            r = self.tab.region(x[i])
            idx = np.flatnonzero(out < 0)
            self.st["iters"] += 1
            self.st["tests"] += len(idx)
            self.st["row_tests"] += len(idx) * len(self.tab.b[r])
            ok = test_in(x[idx], self.tab.A[r], self.tab.b[r])
            if not ok[idx == i].all():
                raise RuntimeError("new region misses its own sample")
            out[idx[ok]] = r

    def _tail_basis(self, x, out):
        for i in np.flatnonzero(out < 0):
            out[i] = self.tab.solve(x[i])

    def _tail_walk(self, x, out):
        """Walk along xi(t) = t x_i, t in [0, 1], from the forecast region; grouped by current region."""
        tab, st = self.tab, self.st
        tw0, ts0 = time.perf_counter(), tab.st["t_region"]
        pc = time.perf_counter
        idx = np.flatnonzero(out < 0)
        X = x[idx]
        n = len(idx)
        st["walked"] += n
        cur = np.full(n, self.r0)
        res = np.full(n, -1)
        steps = np.zeros(n, int)
        dt = STEP / np.maximum(np.abs(X).max(1), 1e-12)
        act = np.arange(n)
        while len(act):
            o = np.argsort(cur[act], kind="stable")
            act = act[o]
            cr = cur[act]
            nxt = []
            for g in np.split(act, np.flatnonzero(np.diff(cr)) + 1):
                r = cur[g[0]]
                A, b = tab.A[r], tab.b[r]
                st["iters"] += 1
                st["tests"] += len(g)
                self.tests_r[r] = self.tests_r.get(r, 0) + len(g)
                st["row_tests"] += len(g) * len(b)
                t1 = pc()
                AX = X[g] @ A.T
                t2 = pc()
                ins = (AX <= b + TOL).all(1)
                res[g[ins]] = r
                g, AX = g[~ins], AX[~ins]
                t3 = pc()
                st["t_mm"] += t2 - t1
                st["t_in"] += t3 - t2
                if not len(g):
                    continue
                with np.errstate(divide="ignore", invalid="ignore"):
                    ratio = np.where(AX > 1e-12, b / AX, np.inf)
                j = ratio.argmin(1)
                te = ratio[np.arange(len(g)), j]
                st["t_exit"] += pc() - t3
                steps[g] += 1
                for jj in np.unique(j):
                    sel = j == jj
                    h, th = g[sel], te[sel] + dt[g[sel]]
                    far = (th >= 1) | (steps[h] > MAX_STEPS)
                    for i in h[far]:  # within STEP of the sample, or too many steps: solve at the sample
                        res[i] = tab.region(X[i])
                        st["fallback"] += 1
                    h, th = h[~far], th[~far]
                    if not len(h):
                        continue
                    Y = th[:, None] * X[h]
                    cand = self.adj.setdefault((r, int(tab.rowid[r][jj])), [])
                    left = np.ones(len(h), bool)
                    for c in cand:
                        li = np.flatnonzero(left)
                        st["iters"] += 1
                        st["tests"] += len(li)
                        self.tests_r[c] = self.tests_r.get(c, 0) + len(li)
                        t1 = pc()
                        ok = test_in(Y[li], tab.A[c], tab.b[c])
                        st["t_cand"] += pc() - t1
                        cur[h[li[ok]]] = c
                        left[li[ok]] = False
                        if not left.any():
                            break
                    stuck = np.zeros(len(h), bool)
                    while left.any():
                        li = np.flatnonzero(left)
                        c = tab.region(Y[li[0]])
                        if c not in cand:
                            cand.append(c)
                        ok = test_in(Y[li], tab.A[c], tab.b[c])
                        if not ok[0]:  # solve point outside (by > TOL) the region its basis gives: solve at the sample
                            i = h[li[0]]
                            res[i] = tab.region(X[i])
                            st["fallback"] += 1
                            stuck[li[0]] = True
                            left[li[0]] = False
                        cur[h[li[ok]]] = c
                        left[li[ok]] = False
                    nxt.append(h[~stuck])
            act = np.concatenate(nxt) if nxt else np.zeros(0, int)
        st["walk_steps"] += int(steps.sum())
        st["t_walk"] += pc() - tw0 - (tab.st["t_region"] - ts0)  # region solves excluded
        out[idx] = res

    def assign(self, x):
        out = np.full(len(x), -1)
        ids, c = self._order()
        if len(ids):
            self._need_poly(ids)
            if self.head == "loop":
                self._loop(x, out, ids)
            else:
                self._batch(x, out, ids, c)
        self.st["leftovers"] += int((out < 0).sum())
        if self.tail == "region":
            self._tail_region(x, out)
        elif self.tail == "basis":
            self._tail_basis(x, out)
        else:
            self._tail_walk(x, out)
        counts = np.zeros(len(self.tab), int)
        counts[:len(self.counts)] = self.counts
        np.add.at(counts, out, 1)
        self.counts = counts
        if self.reduce_p is not None:
            self.reduce_above(self.reduce_p, MIN_COUNT)
        return out

    def reduce_above(self, p, min_count=0):
        """Replace by its facets (facet_rows_fast) the rows of every region not yet reduced whose running share of
        the samples is >= p (and count >= min_count). Time in st['t_reduce'] (inside the wall time when online)."""
        c = self.counts
        self.reduce_ids(np.flatnonzero((c >= p * c.sum()) & (c >= min_count)))

    def reduce_ids(self, ids):
        """Replace the rows of regions ids (not yet reduced) by their facets (facet_rows_fast); time in
        st['t_reduce']."""
        t0 = time.perf_counter()
        for r in ids:
            if r in self.reduced or self.tab.A[r] is None:
                continue
            A, b = self.tab.A[r], self.tab.b[r]
            f, _, _ = facet_rows_fast(A, b, np.random.default_rng(int(r)))
            self.tab.A[r], self.tab.b[r], self.tab.rowid[r] = A[f], b[f], self.tab.rowid[r][f]
            self.reduced.add(int(r))
            self.st["n_reduced"] += 1
        self.stacks = {}
        self.st["t_reduce"] += time.perf_counter() - t0

    def keys(self, out):
        return [self.tab.keys[r] for r in out]


class TimedRegions(Regions):
    """case118_sampling.Regions with the whole of add() timed (solve, polytope, checks)."""

    def __init__(self, *a):
        super().__init__(*a)
        self.n_add, self.t_add = 0, 0.0

    def add(self, xi):
        t0 = time.perf_counter()
        out = super().add(xi)
        self.n_add += 1
        self.t_add += time.perf_counter() - t0
        return out


class MethodA:
    """Production Cache.assign; loop iterations reconstructed from its output (Cache is not modified)."""

    def __init__(self, net, pd0, P):
        self.table = TimedRegions(net, pd0, P, {})
        self.cache = Cache(self.table)
        self.st = dict(iters=0, tests=0, row_tests=0, leftovers=0)

    def assign(self, x):
        c = self.cache
        order = np.argsort(-np.asarray(c.counts), kind="stable")
        known = [c.ids[j] for j in order]
        n_known = len(known)
        tries0 = c.tries
        out = c.assign(x, 0, {})
        rank = {r: i for i, r in enumerate(known)}
        rk = np.array([rank.get(r, -1) for r in out])
        new = len(c.ids) - n_known
        self.st["leftovers"] += int((rk < 0).sum())
        self.st["iters"] += (n_known if new else int(rk.max()) + 1) + new
        self.st["tests"] += c.tries - tries0
        return out

    def keys(self, out):
        info = self.table.info
        return [(tuple(int(v) for v in info[r]["basis"]), tuple(int(v) for v in info[r]["nonpos"])) for r in out]


CONFIGS = {
    "A": lambda net, pd0, P, K, m: MethodA(net, pd0, P),
    "loop-region": lambda net, pd0, P, K, m: Method(net, pd0, P, "loop", K, None, "region"),
    "loop-basis": lambda net, pd0, P, K, m: Method(net, pd0, P, "loop", K, None, "basis"),
    "loop-walk": lambda net, pd0, P, K, m: Method(net, pd0, P, "loop", K, None, "walk"),
    "batch-region": lambda net, pd0, P, K, m: Method(net, pd0, P, "batch", K, m, "region"),
    "batch-basis": lambda net, pd0, P, K, m: Method(net, pd0, P, "batch", K, m, "basis"),
    "batch-walk": lambda net, pd0, P, K, m: Method(net, pd0, P, "batch", K, m, "walk"),
    "double-basis": lambda net, pd0, P, K, m: Method(net, pd0, P, "double", K, m, "basis"),
}


# ---- facets -----------------------------------------------------------------------------------------------------

def facet_rows(A, b, rng, n_rays=2000, box=1e5, tol=1e-7):
    """(m,) bool, row j a facet of {A xi <= b} (within |xi_i| <= box MW). Rows first hit by rays from the Chebyshev
    centre are facets; each remaining row j by an LP, max a_j xi s.t. the other rows still kept (row j relaxed by 1),
    redundant iff the max <= b_j + tol, and then dropped before the next LP (sequential, so duplicate rows such as
    the two flow rows of identical parallel lines keep one copy). Returns mask, number of LPs, seconds."""
    import gurobipy as gp
    from gurobipy import GRB

    from lmpsens.dcopf import _gurobi_env
    t0 = time.perf_counter()
    mrow, k = A.shape
    nrm = np.linalg.norm(A, axis=1)
    md = gp.Model(env=_gurobi_env())
    v = md.addMVar(k + 1, lb=np.r_[np.full(k, -box), 0.0], ub=np.r_[np.full(k, box), box])
    cons = md.addMConstr(np.hstack([A, nrm[:, None]]), v, "<=", b)
    md.setObjective(v[k] * 1.0, GRB.MAXIMIZE)
    md.optimize()
    if md.Status != GRB.OPTIMAL or v.X[k] <= 1e-9:
        raise RuntimeError(f"Chebyshev centre: status {md.Status}")
    c0 = v.X[:k].copy()
    facet = np.zeros(mrow, bool)
    D = rng.standard_normal((n_rays, k))
    AD = D @ A.T
    sl = b - A @ c0
    with np.errstate(divide="ignore"):
        ratio = np.where(AD > 1e-12, sl / AD, np.inf)
    o = np.sort(ratio, 1)
    unique = o[:, 1] > o[:, 0] * (1 + 1e-9)  # a tied first hit is a lower-dimensional face, not proof
    hit = ratio.argmin(1)[unique & np.isfinite(o[:, 0])]
    facet[hit] = True
    # LPs for the rest: column k (radius) fixed at 0
    v[k].UB = 0.0
    n_lp = 0
    for j in np.flatnonzero(~facet):
        cons[j].RHS = b[j] + 1.0
        md.setObjective(gp.quicksum([]) + A[j] @ v[:k], GRB.MAXIMIZE)
        md.optimize()
        n_lp += 1
        if md.Status != GRB.OPTIMAL:
            raise RuntimeError(f"redundancy LP: status {md.Status}")
        facet[j] = md.ObjVal > b[j] + tol
        # a redundant row is dropped for good (RHS out of the box): of two duplicate rows exactly one stays
        cons[j].RHS = b[j] if facet[j] else b[j] + 1e9
    return facet, n_lp, time.perf_counter() - t0


def facet_rows_fast(A, b, rng, n_rays=2000, box=1e5, tol=1e-7):
    """facet_rows by Clarkson's scheme: exact duplicate rows (after normalising) are dropped first; rays from the
    Chebyshev centre (random, and along each row normal) find facets; each remaining row j gets an LP over the box
    and the facets found so far only (a superset of the region): max <= b_j + tol proves j redundant, otherwise the
    ray from the centre to the LP optimum leaves the region through a facet, which is added (and j re-tested).
    Returns mask, number of LPs, seconds."""
    import gurobipy as gp
    from gurobipy import GRB

    from lmpsens.dcopf import _gurobi_env
    t0 = time.perf_counter()
    mrow, k = A.shape
    nrm = np.linalg.norm(A, axis=1)
    An, bn = A / nrm[:, None], b / nrm
    _, first = np.unique(np.round(np.column_stack([An, bn]), 9), axis=0, return_index=True)
    alive = np.zeros(mrow, bool)
    alive[first] = True  # one copy of each duplicate row
    md = gp.Model(env=_gurobi_env())
    v = md.addMVar(k + 1, lb=np.r_[np.full(k, -box), 0.0], ub=np.r_[np.full(k, box), box])
    cheb = md.addMConstr(np.hstack([An[alive], np.ones((alive.sum(), 1))]), v, "<=", bn[alive])
    md.setObjective(v[k] * 1.0, GRB.MAXIMIZE)
    md.optimize()
    if md.Status != GRB.OPTIMAL or v.X[k] <= 1e-9:
        raise RuntimeError(f"Chebyshev centre: status {md.Status}")
    c0 = v.X[:k].copy()
    md.remove(cheb)
    v[k].UB = 0.0
    sl = bn - An @ c0  # > 0

    def first_hit(D):
        """Row first hit by rays c0 + t d (rows of D), -1 where tied or none."""
        with np.errstate(divide="ignore"):
            ratio = np.where((D @ An[alive].T) > 1e-12, sl[alive] / (D @ An[alive].T), np.inf)
        o = np.partition(ratio, 1, axis=1)[:, :2] if ratio.shape[1] > 1 else np.c_[ratio, np.full(len(ratio), np.inf)]
        ok = np.isfinite(o[:, 0]) & (np.max(o, 1) > np.min(o, 1) * (1 + 1e-9))
        return np.where(ok, np.flatnonzero(alive)[ratio.argmin(1)], -1)

    facet = np.zeros(mrow, bool)
    h = first_hit(np.vstack([rng.standard_normal((n_rays, k)), An[alive]]))
    facet[h[h >= 0]] = True
    for j in np.flatnonzero(facet):
        md.addConstr(A[j] @ v[:k] <= b[j])
    n_lp = 0
    for j in np.flatnonzero(alive & ~facet):
        while True:
            md.setObjective(A[j] @ v[:k], GRB.MAXIMIZE)
            md.optimize()
            n_lp += 1
            if md.Status != GRB.OPTIMAL:
                raise RuntimeError(f"redundancy LP: status {md.Status}")
            if md.ObjVal <= b[j] + tol:
                break  # redundant
            f = first_hit((v.X[:k] - c0)[None, :])[0]
            if f < 0 or facet[f]:  # tie (lower-dimensional face): fall back to the full-row LP
                facet[j] = facet_rows_single(A, b, alive & (facet | (np.arange(mrow) > j)), j, box, tol)
                if facet[j]:
                    md.addConstr(A[j] @ v[:k] <= b[j])
                break
            facet[f] = True
            md.addConstr(A[f] @ v[:k] <= b[f])
            if f == j:
                break
    return facet, n_lp, time.perf_counter() - t0


def facet_rows_single(A, b, keep, j, box, tol):
    """Row j is a facet of {A[keep] xi <= b[keep]} (one LP, row j relaxed by 1)."""
    import gurobipy as gp
    from gurobipy import GRB

    from lmpsens.dcopf import _gurobi_env
    md = gp.Model(env=_gurobi_env())
    v = md.addMVar(A.shape[1], lb=-box, ub=box)
    kk = keep.copy()
    kk[j] = False
    md.addMConstr(A[kk], v, "<=", b[kk])
    md.addConstr(A[j] @ v <= b[j] + 1.0)
    md.setObjective(A[j] @ v, GRB.MAXIMIZE)
    md.optimize()
    return md.ObjVal > b[j] + tol


def reduce_rows(meth, ids, rng):
    """Replace the rows of regions ids (Method or MethodA) by their facets. Returns per-region rows."""
    rows = []
    for r in ids:
        if isinstance(meth, MethodA):
            A, b = meth.table.A[r], meth.table.b[r]
        else:
            A, b = meth.tab.A[r], meth.tab.b[r]
        if A is None:  # never searched (basis tail), no polytope
            continue
        f, n_lp, dt = facet_rows(A, b, rng)
        rows.append(dict(region_rank=len(rows), rows=len(b), facets=int(f.sum()), lps=n_lp, seconds=dt))
        if isinstance(meth, MethodA):
            meth.table.A[r], meth.table.b[r] = A[f], b[f]
        else:
            meth.tab.A[r], meth.tab.b[r], meth.tab.rowid[r] = A[f], b[f], meth.tab.rowid[r][f]
    if not isinstance(meth, MethodA):
        meth.stacks = {}
    return rows


# ---- runs -------------------------------------------------------------------------------------------------------

def solve_stats(meth):
    if isinstance(meth, MethodA):
        t = meth.table
        return dict(n_region=t.n_add, t_region=t.t_add, n_basis=0, t_basis=0.0)
    s = meth.tab.st
    return dict(n_region=s["n_region"], t_region=s["t_region"], n_basis=s["n_basis"], t_basis=s["t_basis"])


def run_pass(meth, x, ref=None, canon=None, chunk=R_DRAW):
    """Assign all draws of x (one assign call per draw); returns keys and ids per sample, and a record."""
    s0, q0 = dict(meth.st), solve_stats(meth)
    outs, iters = [], []
    t0 = time.perf_counter()
    for lo in range(0, len(x), chunk):
        i0 = meth.st["iters"]
        outs.append(meth.assign(x[lo:lo + chunk]))
        iters.append(meth.st["iters"] - i0)
    wall = time.perf_counter() - t0
    ids = np.concatenate(outs)
    keys = meth.keys(ids)
    q1 = solve_stats(meth)
    rec = {k_: meth.st[k_] - s0[k_] for k_ in meth.st}
    rec.update({k_: q1[k_] - q0[k_] for k_ in q1})
    rec.update(wall=wall, solve=rec["t_region"] + rec["t_basis"], iters_median=float(np.median(iters)),
               regions=len(meth.cache.ids) if isinstance(meth, MethodA) else len(meth.tab))
    rec["lookup"] = wall - rec["solve"]
    if ref is not None:
        rec["mismatch_raw"] = int(sum(a != b for a, b in zip(keys, ref)))
        rec["mismatch"] = int(sum(canon(a) != canon(b) for a, b in zip(keys, ref) if a != b))
    return keys, ids, rec


def run_data(data, configs, x, ref_keys, reduce_n, log):
    net, pd0, P = network()
    canon = canonical(net)
    rows = []
    for cfg in configs:
        name, K, m = cfg
        meth = CONFIGS[name](net, pd0, P, K, m)
        for pas in ("cold", "warm"):
            keys, _, rec = run_pass(meth, x, ref_keys, canon)
            if ref_keys is None:
                ref_keys = keys
                rec["mismatch"] = rec["mismatch_raw"] = 0
            rec.update(data=data, config=name, K=-1 if K is None else K, m=np.nan if m is None else m, cache=pas,
                       rows="full", samples=len(x))
            rows.append(rec)
            log(rec)
        if reduce_n:
            t0 = time.perf_counter()
            top = np.argsort(-(np.asarray(meth.cache.counts) if isinstance(meth, MethodA) else meth.counts),
                             kind="stable")[:reduce_n]
            if isinstance(meth, MethodA):
                top = [meth.cache.ids[j] for j in top]
            frows = reduce_rows(meth, top, np.random.default_rng(1))
            t_red = time.perf_counter() - t0
            keys, _, rec = run_pass(meth, x, ref_keys, canon)
            rec.update(data=data, config=name, K=-1 if K is None else K, m=np.nan if m is None else m, cache="warm",
                       rows=f"facets top {reduce_n}", samples=len(x), t_reduce=t_red)
            rows.append(rec)
            log(rec)
            if name == "A":
                pd.DataFrame(frows).assign(data=data).to_parquet(OUT / f"facets_{data}.parquet", index=False)
    return rows, ref_keys


def parse_configs(s):
    """'A,loop-basis:K=5|10,batch-region:m=0.1' -> [(name, K, m)]; K 'all' = None."""
    out = []
    for item in s.split(","):
        name, *opts = item.split(":")
        Ks, ms = [None], [None]
        for o in opts:
            k_, v_ = o.split("=")
            vals = v_.split("|")
            if k_ == "K":
                Ks = [None if v == "all" else int(v) for v in vals]
            else:
                ms = [float(v) for v in vals]
        out += [(name, K, m) for K in Ks for m in ms]
    return out


def check_samples(data, x, log):
    """Assign with A (cold) and compare LMPs (and keys, is) with the saved run."""
    lmp_s, keys_s = saved_regions(data, len(x))
    net, pd0, P = network()
    meth = MethodA(net, pd0, P)
    keys, ids, rec = run_pass(meth, x)
    lmp = np.array(meth.table.lmp)[ids]
    out = dict(data=data, max_lmp_diff=float(np.abs(lmp - lmp_s).max()), samples=len(x))
    if keys_s is not None:
        out["key_mismatch"] = int(sum(a != b for a, b in zip(keys, keys_s)))
    log(out)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--part", choices=("data", "run", "reduce-p", "call-size", "summary"), required=True)
    ap.add_argument("--sizes", default="25,60,250,1000,2500,10000,40000", help="call-size: samples per lookup call")
    ap.add_argument("--thresholds", default="0.01,0.003,0.001,0.0003",
                    help="reduce-p: region probability thresholds for facet reduction (walk, K = 0)")
    ap.add_argument("--modes", default="online,warm", help="reduce-p: online, warm and/or top (forecast region "
                    "and top 5 by count)")
    ap.add_argument("--data", default="plain,is")
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--configs", default="A")
    ap.add_argument("--reduce", type=int, default=0, help="reduce the rows of the top N regions after the cold pass")
    ap.add_argument("--cache", default=None, help="directory for the regenerated samples (.npy)")
    ap.add_argument("--tag", default="", help="timings_<data><tag>.parquet")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    def log(d):
        print({k_: (round(v, 3) if isinstance(v, float) else v) for k_, v in d.items()}, flush=True)

    if args.part == "data":
        chk = []
        for data in args.data.split(","):
            t0 = time.perf_counter()
            x = load_samples(data, args.draws, args.cache)
            print(f"{data}: {x.shape} in {time.perf_counter() - t0:.1f} s", flush=True)
            chk.append(check_samples(data, x, log))
        pd.DataFrame(chk).to_parquet(OUT / "check.parquet", index=False)
        return
    if args.part == "run":
        for data in args.data.split(","):
            x = load_samples(data, args.draws, args.cache)
            ref = Path(args.cache or OUT) / f"ref_keys_{data}_{args.draws}.pkl"
            ref_keys = pickle.loads(ref.read_bytes()) if ref.exists() else None
            rows, keys = run_data(data, parse_configs(args.configs), x, ref_keys, args.reduce, log)
            if ref_keys is None:
                ref.write_bytes(pickle.dumps(keys))
                ref_keys = keys
            if not (OUT / f"ranks_{data}.parquet").exists():
                region_ranks(ref_keys).to_parquet(OUT / f"ranks_{data}.parquet", index=False)
            f = OUT / f"timings_{data}{args.tag}.parquet"
            new = pd.DataFrame(rows)
            if f.exists():
                new = pd.concat([pd.read_parquet(f), new], ignore_index=True)
            new.to_parquet(f, index=False)
        return
    if args.part == "call-size":
        for data in args.data.split(","):
            x = load_samples(data, args.draws, args.cache)
            ref_keys = pickle.loads((Path(args.cache or OUT) / f"ref_keys_{data}_200.pkl").read_bytes())[:len(x)]
            rows = run_call_size(data, x, ref_keys, [int(v) for v in args.sizes.split(",")], log)
            f = OUT / f"callsize_{data}{args.tag}.parquet"
            new = pd.DataFrame(rows)
            if f.exists():
                new = pd.concat([pd.read_parquet(f), new], ignore_index=True)
            new.to_parquet(f, index=False)
        return
    if args.part == "reduce-p":
        for data in args.data.split(","):
            x = load_samples(data, args.draws, args.cache)
            ref = Path(args.cache or OUT) / f"ref_keys_{data}_200.pkl"
            ref_keys = pickle.loads(ref.read_bytes())[:len(x)]
            thr = sorted((float(t) for t in args.thresholds.split(",")), reverse=True)
            rows = run_reduce_p(data, x, ref_keys, thr, args.modes.split(","), log)
            f = OUT / f"reducep_{data}{args.tag}.parquet"
            new = pd.DataFrame(rows)
            if f.exists():
                new = pd.concat([pd.read_parquet(f), new], ignore_index=True)
            new.to_parquet(f, index=False)
        return
    write_summary()


def run_call_size(data, x, ref_keys, sizes, log, thr=0.01):
    """Walk (K = 0) with the samples (original order) split into look-up calls of each size: empty cache (cold),
    full cache (warm, same samples), then the regions above thr reduced (one-off, not timed in the pass) and a
    second warm pass."""
    net, pd0, P = network()
    canon = canonical(net)
    rows = []
    for size in sizes:
        meth = Method(net, pd0, P, "loop", 0, None, "walk")
        for cache, rows_kind in (("cold", "full"), ("warm", "full"), ("warm", f"facets above {thr:g}")):
            extra = {}
            if rows_kind != "full":
                t0 = time.perf_counter()
                meth.reduce_above(thr)
                extra = dict(t_reduce_oneoff=time.perf_counter() - t0, reduced_total=len(meth.reduced))
            _, _, rec = run_pass(meth, x, ref_keys, canon, chunk=size)
            rec.update(data=data, size=size, calls=-(-len(x) // size), cache=cache, rows=rows_kind,
                       samples=len(x), **extra)
            rows.append(rec)
            log({k_: rec[k_] for k_ in ("data", "size", "cache", "rows", "wall", "lookup", "solve", "iters",
                                        "walk_steps", "walked", "mismatch")})
    return rows


def run_top(data, x, ref_keys, net, pd0, P, canon, log, n_top=5):
    """Walk (K = 0), 1000 samples per call. Warm: cold pass, warm reference pass, then the forecast region (xi = 0)
    reduced and a warm pass, then the rest of the top n_top by count reduced and a warm pass. Cold: the forecast
    region reduced before sampling (time apart), then one pass from an empty cache. Also: whether the top region is
    the forecast region, its share, walk tests of it, and the full / reduced polytope tests of every sample in each
    reduced region."""
    rows = []

    def rec(meth, mode, cache, extra):
        _, _, r_ = run_pass(meth, x, ref_keys, canon)
        r_.update(data=data, mode=mode, threshold=np.nan, cache=cache, samples=len(x), run="top",
                  reduced_total=len(meth.reduced), **extra)
        rows.append(r_)
        log({k_: r_[k_] for k_ in ("data", "mode", "cache", "wall", "lookup", "solve", "reduced_total", "mismatch")
             if k_ in r_} | {k_: v for k_, v in extra.items()})
        return r_

    meth = Method(net, pd0, P, "loop", 0, None, "walk")
    r0 = meth.r0
    rec(meth, "none", "cold", {})
    tests0 = dict(meth.tests_r)
    order = np.argsort(-meth.counts, kind="stable")
    info = dict(forecast_region_rank=int(np.flatnonzero(order == r0)[0]) + 1,
                forecast_share=float(meth.counts[r0] / len(x)), top_share=float(meth.counts[order[0]] / len(x)),
                forecast_tests=int(tests0.get(r0, 0)), walked_cold=int(meth.st["walked"]))
    rec(meth, "none", "warm", info)
    full = {int(r): (meth.tab.A[r], meth.tab.b[r]) for r in order[:n_top]}
    for label, ids in (("forecast", [r0]), (f"top {n_top}", list(order[:n_top]))):
        t0, n0 = time.perf_counter(), len(meth.reduced)
        meth.reduce_ids(ids)
        dt = time.perf_counter() - t0
        diff = sum(int((test_in(x, *full[r]) != test_in(x, meth.tab.A[r], meth.tab.b[r])).sum())
                   for r in meth.reduced if r in full)
        rec(meth, label, "warm", dict(t_reduce_oneoff=dt, n_reduced_step=len(meth.reduced) - n0,
                                      membership_diff=diff,
                                      facets=",".join(f"{len(full[r][1])}->{len(meth.tab.b[r])}" for r in sorted(meth.reduced))))
    meth = Method(net, pd0, P, "loop", 0, None, "walk")
    t0 = time.perf_counter()
    meth.reduce_ids([meth.r0])
    rec(meth, "forecast reduced before sampling", "cold", dict(t_reduce_oneoff=time.perf_counter() - t0))
    return rows


def run_reduce_p(data, x, ref_keys, thresholds, modes, log):
    """Walk (K = 0) with facet reduction of the regions above each probability threshold: online (from empty, a
    region reduced once its running share passes the threshold, cost inside the wall time) and warm (one cold pass
    without reduction, then for each threshold, largest first, the extra regions reduced and a timed warm pass)."""
    net, pd0, P = network()
    canon = canonical(net)
    rows = []

    def rec_of(meth, mode, thr, pas, extra=None):
        _, _, rec = run_pass(meth, x, ref_keys, canon)
        rec.update(data=data, mode=mode, threshold=thr, cache=pas, samples=len(x),
                   reduced_total=len(meth.reduced), **(extra or {}))
        rows.append(rec)
        log({k_: rec[k_] for k_ in ("data", "mode", "threshold", "cache", "wall", "lookup", "solve", "t_reduce",
                                    "n_reduced", "reduced_total", "mismatch", "t_walk", "t_mm", "t_in", "t_exit",
                                    "t_cand")})
    if "top" in modes:
        rows += run_top(data, x, ref_keys, net, pd0, P, canon, log)
    if "online" in modes:
        for thr in thresholds:
            meth = Method(net, pd0, P, "loop", 0, None, "walk")
            meth.reduce_p = thr
            rec_of(meth, "online", thr, "cold")
    if "warm" in modes:
        meth = Method(net, pd0, P, "loop", 0, None, "walk")
        rec_of(meth, "none", 0.0, "cold")
        rec_of(meth, "none", 0.0, "warm")
        for thr in thresholds:
            t0, n0 = time.perf_counter(), meth.st["n_reduced"]
            meth.reduce_above(thr)
            rec_of(meth, "warm", thr, "warm", dict(t_reduce_oneoff=time.perf_counter() - t0,
                                                   n_reduced_step=meth.st["n_reduced"] - n0))
    return rows


def region_ranks(keys):
    """Per region of the reference assignment: count, first sample, draws holding it; ranked by count."""
    ids = pd.factorize(pd.Series([hash(k_) for k_ in keys]))[0]
    draw = np.arange(len(ids)) // R_DRAW
    d = pd.DataFrame({"region": ids, "draw": draw, "sample": np.arange(len(ids))})
    g = d.groupby("region").agg(count=("sample", "size"), first=("sample", "min"), draws=("draw", "nunique"))
    g = g.sort_values(["count", "first"], ascending=[False, True]).reset_index()
    g["rank"] = np.arange(1, len(g) + 1)
    g["p"] = g["count"] / len(ids)
    g["cum"] = g["count"].cumsum() / len(ids)
    return g


def fmt_s(v):
    return f"{v:.2f}" if v < 10 else f"{v:.1f}"


def reducep_section(ranks):
    """Summary section for reducep_<data>.parquet (walk, K = 0, facet reduction above a probability threshold)."""
    fs = sorted(OUT.glob("reducep_*.parquet"))
    if not fs:
        return []
    D = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
    L = ["", "## Walk (K = 0) with facet reduction above a probability threshold\n",
         "Rows of a region are replaced by its facets (facet_rows_fast: duplicate rows dropped, rays from the "
         "Chebyshev centre, then Clarkson LPs over the facets found so far) once its estimated probability (running "
         f"count / samples so far) reaches the threshold. Online: from an empty cache, checked after every draw "
         f"(count >= {MIN_COUNT} as well), reduction time inside the wall time. Warm: one cold pass without "
         "reduction, then, largest threshold first, the extra regions reduced (one-off time, cumulative) and a timed "
         "pass over the same samples. Reference: the unreduced walk ('none'). lookup = wall − solve − in-run "
         "reduction.\n",
         "Walk parts (share of the walk's own time, region solves excluded): matmul = X A^T for the samples in a "
         "region (shared by the containment test and the exit facet); contain = the row comparison; exit = ratio and "
         "argmin over rows; neighbour = polytope tests of the candidate regions just past the exit; other = Python "
         "overhead (grouping by region, loops over exit rows, adjacency look-ups).\n"]
    if "run" not in D:
        D["run"] = None
    D["run"] = D["run"].fillna("thresholds")
    L.append("Saving = lookup of the unreduced warm pass of the same run minus this pass's lookup (s per 200k); "
             "payback = one-off reduction time / saving per sample (samples needed before the reduction pays).\n")
    for d, gall in D.groupby("data", sort=False):
        g = gall[gall["run"] == "thresholds"]
        rk = ranks.get(d)
        above = {t: int((rk.p >= t).sum()) for t in g.threshold.unique() if t > 0} if rk is not None else {}
        L += [f"### {d}\n",
              "Regions above each threshold at the end of the run (A's assignment): "
              + ", ".join(f"{100 * t:g}%: {n}" for t, n in sorted(above.items(), reverse=True)) + ".\n",
              "| mode | threshold | cache | regions reduced | wall (s) | lookup (s) | solve (s) | reduction (s) | "
              "payback (samples) | walk: matmul / contain / exit / neighbour / other | mismatches |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
        ref_w = g[(g["mode"] == "none") & (g.cache == "warm")].lookup
        for r in g.itertuples():
            red = r.t_reduce if r.mode == "online" else (getattr(r, "t_reduce_oneoff", np.nan) if r.mode == "warm" else 0.0)
            red_s = f"{red:.1f}" + (" (one-off, cumulative)" if r.mode == "warm" else "")
            if r.mode == "warm":
                red_s = f"{g[(g['mode'] == 'warm') & (g.threshold >= r.threshold)].t_reduce_oneoff.sum():.1f} (one-off, cumulative)"
            tw = r.t_walk
            parts = [r.t_mm, r.t_in, r.t_exit, r.t_cand]
            sh = " / ".join(f"{100 * v / tw:.0f}%" for v in parts + [tw - sum(parts)])
            thr = "-" if r.mode == "none" else f"{100 * r.threshold:g}%"
            pay = "-"
            if r.mode == "warm" and len(ref_w):
                cum = g[(g["mode"] == "warm") & (g.threshold >= r.threshold)].t_reduce_oneoff.sum()
                sav = ref_w.iloc[0] - r.lookup
                pay = f"{cum / (sav / r.samples):,.0f}" if sav > 0 else "never"
            L.append(f"| {r.mode} | {thr} | {r.cache} | {int(r.reduced_total)} | {fmt_s(r.wall)} | "
                     f"{fmt_s(r.lookup - r.t_reduce)} | {fmt_s(r.solve)} | {red_s} | {pay} | {tw:.2f} s: {sh} | "
                     f"{int(r.mismatch)} |")
        on = g[g["mode"] == "online"]
        if len(on):
            ff = OUT / f"facets_{d}.parquet"
            slow = f", against {pd.read_parquet(ff).seconds.median():.2f} s (median) for one LP per row (facets section)" \
                if ff.exists() else ""
            L.append(f"\nOnline reduction: {on.t_reduce.sum() / max(on.n_reduced.sum(), 1):.2f} s per region "
                     f"(facet_rows_fast){slow}.\n")
        L += top_rows(d, gall[gall["run"] == "top"])
    return L


def top_rows(d, t):
    """Forecast-region and top-5 reduction rows (run 'top') of one data set."""
    if not len(t):
        return []
    w0 = t[(t["mode"] == "none") & (t.cache == "warm")].iloc[0]
    c0 = t[(t["mode"] == "none") & (t.cache == "cold")].iloc[0]
    L = [f"\n#### {d}: forecast region and top 5 regions reduced (separate run, 1000 samples per call)\n",
         f"The forecast region (region of ξ = 0, where every walk starts) is rank {int(w0.forecast_region_rank)} by "
         f"count: {100 * w0.forecast_share:.1f}% of the samples (top region {100 * w0.top_share:.1f}%). The walk "
         f"tests it {int(w0.forecast_tests):,} times in the cold pass ({int(w0.walked_cold):,} samples walked): "
         f"{'once per sample, as the start region, and never again' if int(w0.forecast_tests) == int(w0.walked_cold) else 'including re-entries and neighbour checks'}.\n",
         "| mode | cache | regions reduced (rows → facets) | one-off reduction (s) | wall (s) | lookup (s) | solve (s) | "
         "saving vs none (s) | payback (samples) | samples whose membership in a reduced region changes | mismatches |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in t.itertuples():
        ref = w0 if r.cache == "warm" else c0
        one = getattr(r, "t_reduce_oneoff", np.nan)
        sav = ref.lookup - r.lookup
        reduced = r.mode != "none"
        pay = (f"{one / (sav / r.samples):,.0f}" if sav > 0 else "never") if reduced else "-"
        fac = getattr(r, "facets", None)
        md = getattr(r, "membership_diff", np.nan)
        L.append(f"| {r.mode} | {'empty' if r.cache == 'cold' else 'full'} | {int(r.reduced_total)}"
                 + (f" ({fac})" if isinstance(fac, str) else "") + f" | {one:.2f} | " if reduced else
                 f"| {r.mode} | {'empty' if r.cache == 'cold' else 'full'} | 0 | - | ")
        L[-1] += (f"{fmt_s(r.wall)} | {fmt_s(r.lookup)} | {fmt_s(r.solve)} | "
                  + (f"{sav:.2f}" if reduced else "-") + f" | {pay} | "
                  + (f"{int(md)}" if np.isfinite(md) else "-") + f" | {int(r.mismatch)} |")
    return L


def callsize_section():
    """Summary section for callsize_<data>.parquet (walk, K = 0, samples per look-up call)."""
    fs = sorted(OUT.glob("callsize_*.parquet"))
    if not fs:
        return []
    D = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
    L = ["", "## Walk (K = 0) against samples per look-up call\n",
         "The same 200k samples in their original order, split into consecutive calls of each size (a call may span "
         "several θ draws; regions do not depend on θ). Per size a fresh cache: empty (cold), then the same samples "
         "again with every region stored (full), then with the regions above 1% estimated probability reduced to "
         "their facets (one-off reduction time in brackets, not in the pass). Times in s per 200k samples. "
         "Iterations = Python region-test groups (walk groups and neighbour checks).\n"]
    for d, g in D.groupby("data", sort=False):
        L += [f"### {d}\n",
              "| samples per call | calls | cache | rows | wall | lookup | solve | iterations per call | iterations per sample | mean walk steps | mismatches |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in g.sort_values(["size", "cache", "rows"], ascending=[True, True, False]).itertuples():
            rows = "full" if r.rows == "full" else f"facets > 1% ({int(r.reduced_total)}; {r.t_reduce_oneoff:.1f} s)"
            L.append(f"| {r.size:,} | {r.calls:,} | {'empty' if r.cache == 'cold' else 'full'} | {rows} | "
                     f"{fmt_s(r.wall)} | {fmt_s(r.lookup)} | {fmt_s(r.solve)} | {r.iters / r.calls:.1f} | "
                     f"{r.iters / r.samples:.3f} | {r.walk_steps / r.walked:.2f} | {int(r.mismatch)} |")
    return L


def write_summary():
    """summary.md and timings.parquet from timings_<data>*.parquet, ranks, facets, check."""
    T = pd.concat([pd.read_parquet(f) for f in sorted(OUT.glob("timings_*.parquet"))
                   if f.name != "timings.parquet"], ignore_index=True)
    # the reduction runs repeat their full-row passes first: keep the first run, report the repeat spread
    cols = ["data", "config", "K", "m", "cache", "rows"]
    rep = T[T.duplicated(cols, keep=False)].fillna({"m": -1}).groupby(cols[:3] + ["cache"])["wall"].agg(["min", "max"])
    T = T.drop_duplicates(cols, keep="first").reset_index(drop=True)
    T.to_parquet(OUT / "timings.parquet", index=False)
    chk = pd.read_parquet(OUT / "check.parquet")
    L = ["# Region look-up benchmark, 118-bus nested runs\n",
         "PGLib IEEE 118-bus, k = 99 loaded buses, errors ξ in MW, prices in $/MWh. Samples: first 200 θ draws × "
         f"R = {R_DRAW} of (plain) the plain nested Student-t 'all' run (results/case118_nested/allbus_t_B1000; θ seed "
         f"{SEED_THETA}, inner seed {SEED_PLAIN}) and (is) the importance-sampling nested t run (results/case118_is; θ "
         f"seed {SEED_THETA}, inner seed {SEED_IS}; defensive mixture from that run's design.parquet). Every method "
         "is called once per draw (1000 samples), as in production. Serial, one thread (OMP/OpenBLAS 1, Gurobi "
         "Threads 1), one configuration at a time, nothing else heavy running; i9-13900H (hybrid CPU), WSL2.\n",
         "Check of the regenerated samples (method A, cold) against the saved runs: "
         + "; ".join(f"{r.data}: max |LMP − saved| {r.max_lmp_diff:.1g} $/MWh over {r.samples:,} samples"
                     + (f", region keys differing {int(r.key_mismatch)}" if "key_mismatch" in chk and np.isfinite(r.key_mismatch) else "")
                     for r in chk.itertuples()) + ".\n",
         "Region identity: basis and nonpositive-load key, with the flows of the identical parallel lines (0-based "
         "Network lines 65/66 and 97/98) merged. When such a pair is at its limit either line's flow can be the basic "
         "variable: two keys for one region (same polytope and LMPs), and which one a solve returns depends on the "
         f"warm start. Samples assigned to a different region than A (cold): {int(T.mismatch.sum())} over all runs; "
         f"differing from A only by such a parallel-line swap: {int((T.mismatch_raw - T.mismatch).sum())} "
         "(sample-runs).\n"]
    if len(rep):
        L.append("Repeat timings (same configuration rerun before a facet reduction; wall s, first / repeat): "
                 + "; ".join(f"{k_[0]} {k_[1]} K {k_[2]} {k_[3]} {v['min']:.2f}–{v['max']:.2f}" for k_, v in rep.iterrows())
                 + ".\n")
    ranks = {d: pd.read_parquet(OUT / f"ranks_{d}.parquet") for d in T.data.unique()}
    L += ["## Region concentration\n", "| data | regions | in one sample only | top 10 / 100 / 200 mass | samples outside the top 100 |",
          "|---|---|---|---|---|"]
    for d, g in ranks.items():
        cm = g.cum.to_numpy()
        L.append(f"| {d} | {len(g)} | {(g['count'] == 1).sum()} | {cm[9]:.3f} / {cm[99]:.3f} / {cm[199]:.3f} | "
                 f"{1 - cm[99]:.3f} |")
    # unit costs
    tb = T[T.n_basis > 0]
    t_basis = tb.t_basis.sum() / tb.n_basis.sum()
    tr = T[T.n_region > 0]
    t_region = tr.t_region.sum() / tr.n_region.sum()
    fit = T[T.config.isin(["loop-basis", "loop-region"]) & (T.rows == "full") & (T.cache == "warm")]
    X = np.column_stack([fit.iters, fit.row_tests])
    y = (fit.lookup - 0.0).to_numpy()
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    c_iter, c_row = coef
    L += ["", "## Unit costs\n",
          f"Basis-only OPF solve (Network.solve + VBasis key): {1e3 * t_basis:.2f} ms. Region solve with polytope "
          f"(Network.region, or Regions.add for A): {1e3 * t_region:.2f} ms. Least squares over the warm loop runs "
          f"(lookup = c_iter · iterations + c_row · sample-row tests): c_iter = {1e6 * c_iter:.1f} µs per loop "
          f"iteration, c_row = {1e9 * c_row:.2f} ns per sample-row (≈ {1e6 * c_row * 465:.2f} µs per sample per "
          "465-row region).\n"]

    def label(r):
        if r.config == "A":
            return "A (Cache.assign)"
        h = r.config.split("-")[0]
        if h == "double":
            return f"double cap {int(r.K)}, mass {r.m:g} + {r.config.split('-')[1]}"
        K = "all" if r.K < 0 else str(int(r.K))
        mm = f", m {r.m:g}" if np.isfinite(r.m) else ""
        return f"{h} K {K}{mm} + {r.config.split('-')[1]}"

    for d in T.data.unique():
        L += ["", f"## Timings, {d}\n",
              "lookup = wall − solve time; solve = all OPF time (region solves incl. polytope; basis solves). "
              "iterations = Python region-test iterations (head loop, batch blocks, walk groups, adjacency checks); "
              "median per draw in brackets. walk: samples walked / mean steps.\n",
              "| method | rows | cache | wall (s) | lookup (s) | solve (s) | region solves | basis solves | iterations (median/draw) | leftovers | walk | stack (s) |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in T[T.data == d].itertuples():
            walk = f"{int(r.walked):,} / {r.walk_steps / r.walked:.2f}" if getattr(r, "walked", 0) and r.walked > 0 else "-"
            stk = f"{r.t_stack:.2f}" if np.isfinite(getattr(r, "t_stack", np.nan)) and r.t_stack > 0 else "-"
            rows = r.rows + (f" (reduction {r.t_reduce:.0f} s)" if r.rows != "full" else "")
            L.append(f"| {label(r)} | {rows} | {r.cache} | {fmt_s(r.wall)} | {fmt_s(r.lookup)} | {fmt_s(r.solve)} | "
                     f"{int(r.n_region)} | {int(r.n_basis):,} | {int(r.iters):,} ({r.iters_median:.0f}) | "
                     f"{int(r.leftovers):,} | {walk} | {stk} |")
    # cost model for the loop + basis crossover
    L += ["", "## Crossover and rarity threshold (loop K + basis)\n",
          "Keeping region j at rank K in the searched list costs, per draw, one loop iteration while any sample is "
          "left plus one test per sample still unassigned; dropping it costs one basis solve per sample it holds. "
          "Over N samples in D = N / R draws: keep iff p_j N t_basis > D c_iter + N q_{j−1} c_row rows_j, i.e. "
          "p_j > p* = (c_iter / R + q_{j−1} c_row rows_j) / t_basis, q_{j−1} = mass outside the top j − 1.\n",
          "| data | K* (model: last rank with p_j > p*) | p* at K* | samples per draw at p* | best K measured (cold / warm wall) |",
          "|---|---|---|---|---|"]
    for d, g in ranks.items():
        q = 1 - np.r_[0, g.cum.to_numpy()[:-1]]
        pstar = (c_iter / R_DRAW + q * c_row * 465) / t_basis
        keep = np.flatnonzero(g.p.to_numpy() > pstar)
        Ks = int(keep.max()) + 1 if len(keep) else 0
        b = T[(T.data == d) & (T.config == "loop-basis") & (T.rows == "full")]
        best = {c: int(b[b.cache == c].sort_values("wall").K.iloc[0]) if len(b[b.cache == c]) else -1 for c in ("cold", "warm")}
        L.append(f"| {d} | {Ks} | {pstar[max(Ks - 1, 0)]:.2e} | {pstar[max(Ks - 1, 0)] * R_DRAW:.3f} | "
                 f"{best['cold']} / {best['warm']} |")
    fs = sorted(OUT.glob("facets_*.parquet"))
    if fs:
        F = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
        L += ["", "## Facets (non-redundant rows)\n",
              "Top regions by count after A's cold pass. Rows = basis-derived rows with a nonzero ξ coefficient.\n",
              "| data | regions | rows median (range) | facets median (range) | facets / rows | LPs per region | seconds per region |",
              "|---|---|---|---|---|---|---|"]
        for d, g in F.groupby("data"):
            L.append(f"| {d} | {len(g)} | {g.rows.median():.0f} ({g.rows.min()}–{g.rows.max()}) | "
                     f"{g.facets.median():.0f} ({g.facets.min()}–{g.facets.max()}) | {(g.facets / g.rows).median():.3f} | "
                     f"{g.lps.median():.0f} | {g.seconds.median():.2f} |")
    L += reducep_section(ranks)
    L += callsize_section()
    L += ["", "## Files\n",
          "`timings.parquet`: one row per data, config, K (−1 = all), m, cache (cold / warm), rows (full / facets top N): "
          "wall, lookup, solve (s), n_region / t_region, n_basis / t_basis, iters, iters_median (per draw), tests "
          "(sample-region tests), row_tests, leftovers (samples past the head), walked, walk_steps, fallback, t_stack, "
          "regions (stored), mismatch (samples whose region key differs from A cold), t_reduce. "
          "`ranks_<data>.parquet`: per region of A's assignment, count, first sample, draws, rank, p, cum. "
          "`facets_<data>.parquet`: per reduced region rank, rows, facets, LPs, seconds. `check.parquet`: sample checks. "
          "`reducep_<data>.parquet`: walk (K = 0) with facet reduction above a probability threshold, one row per "
          "pass: mode (online / warm / none), threshold, cache, the timing columns above, t_reduce (in-run), "
          "t_reduce_oneoff (warm), n_reduced, reduced_total, and walk parts t_walk, t_mm, t_in, t_exit, t_cand (s). "
          "`callsize_<data>.parquet`: walk (K = 0) per samples per call (size, calls), cache, rows, the timing "
          "columns above.\n"]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
