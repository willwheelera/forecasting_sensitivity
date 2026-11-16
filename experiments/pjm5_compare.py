"""Boundary flux against cached likelihood-ratio sampling at equal error, solves and time, PJM 5-bus 2-D and 3-D.

Model: Gaussian, independent errors (rho = 0), sd 10% of each uncertain bus load, as in the notes' slide of
samples against facets. Quantities at bus B: dE[LMP_B]/dmu_B ($/MWh per MW), dE[LMP_B]/dlog s ($/MWh),
dP(LMP_B > 100)/dmu_B (per MW); in 2-D also the values E[LMP_B] and P(LMP_B > 100).

(a) Flux truncated to the first K regions. The facet search (lmpsens.regions.explore) is breadth-first from the
    forecast; explore(max_regions=K) stops adding regions after K, so it returns exactly the first K regions
    in discovery order. With K regions every statistic sum_j w_j P(R_j) is approximated by giving the regions
    not yet found the forecast region's value w_0:
        S_K = w_0 + sum_{j<K} sign_j (w_j - w_0) P(R_j),   dS_K/dtheta = -sum_{j<K} sign_j (w_j - w_0) F_j,
    F_j the outward flux of region j (lmpsens.regions.facet_fluxes; bias and log scale), sign_j -1 for the
    intersections of overlapping regions (inclusion-exclusion over the K regions). Time = region search +
    overlaps + facet fluxes (+ 2-D region masses for the values), serial, median of TIME_REPS runs per K.
    Solves = OPF solves of the search. Also, accuracy only, the regions in order of their distance from the
    forecast in sd (pjm5_flux regions.parquet dist_sd), the order a best-first search would give; there is no
    such search, so no time for it.
(b) Likelihood ratio with caching: samples x ~ N(0, diag(sd^2)); each sample's LMP_B from the first cached
    region containing it, else one OPF solve that returns its region (Network.region; the region is cached).
    Solves = distinct regions visited (+ any sample whose returned region does not contain it, solved alone).
    Estimates (lmpsens.estimators.score_function, closed-form Gaussian scores) and their se at n = 2^k;
    time = sampling + locating + solving + scoring, serial.
(c) Equal error: flux, smallest K from which the error stays below the target; likelihood ratio, the n at which
    the se is the target, n = n_max (se(n_max) / target)^2 (extrapolated beyond n_max, as se ~ n^-1/2), its
    time scaled linearly in n and its solves the regions visited by then (a lower bound beyond n_max).
    Equal time: the flux error with the largest K finished within t, the likelihood ratio se at n(t).

Errors are relative to |reference|. References: 2-D exact region integrals, 3-D spherical-radial
(results/pjm5_steps/steps.parquet, bus B, Gaussian rho 0). In 3-D the rays' se (~1e-3 relative) is above
the flux's error, so the flux is compared with its own value from all regions (self-convergence), and that
value with the rays.

Writes results/pjm5_compare/:
  flux.parquet  one row per (dim, order, K, quantity): value, error, solves, seconds (discovery order only)
  lr.parquet    one row per (dim, n, quantity): value, se, error, solves (distinct regions), seconds
  summary.md

Run:  uv run python experiments/pjm5_compare.py [--log2n-max 22] [--dims 2 3]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time

import numpy as np
import pandas as pd

from experiments import pjm5_flux as fx
from experiments import pjm5_models as pm
from experiments.pjm5_models import FORECAST, PRICE_BUS
from lmpsens import regions
from lmpsens.distributions import MvGaussian
from lmpsens.estimators import score_function

OUT = pm.results_dir("pjm5_compare")
SEED = pm.SEED  # 20261029: the 2-D stream is the slide's (rng.normal(size=(n, 2)) * sd)
C_SPIKE = 100.0  # $/MWh
TIME_REPS = 3
N_SLIDE = 671_186  # the slide's sample count (8 regions visited in 2-D)
BATCH = 2**14
TARGETS = (1e-2, 1e-3, 1e-4)
TIMES = (1e-3, 1e-2, 1e-1, 1.0, 10.0)  # s
QUANTS = ["dE/dmu_B", "dE/dlog_s", "dP100/dmu_B", "E", "P100"]

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def references(dim):
    """{quantity: (value, se)} at bus B, Gaussian rho 0, from pjm5_steps."""
    st = pd.read_parquet(pm.results_dir("pjm5_steps") / "steps.parquet")
    st = st[(st.dim == dim) & (st.family == "Gaussian") & (st.rho == 0) & (st.bus == "B")
            & (st.basis != "pct_load")].set_index(["stat", "param"])
    E, P = st.xs("E", level=0), st[st.c == C_SPIKE].xs("P", level=0)
    return {"dE/dmu_B": (E.sensitivity["bias_B"], E.se["bias_B"]), "dE/dlog_s": (E.sensitivity["log_s"], E.se["log_s"]),
            "dP100/dmu_B": (P.sensitivity["bias_B"], P.se["bias_B"]), "E": (E.value["bias_B"], E.value_se["bias_B"]),
            "P100": (P.value["bias_B"], P.value_se["bias_B"])}


def flux_terms(rm, d, std, masses):
    """Per region j in discovery order (overlap terms added to the latest of their regions): (w (J, 2) LMP_B and
    1{LMP_B > c}, F (J, dim + 1) signed bias and log-scale fluxes, m (J,) signed masses or None)."""
    ov = regions.overlaps(rm)
    J, dim = len(rm.regions), len(std)
    ext = regions.RegionMap(rm.regions + [q for *_, q in ov], rm.box, rm.solves)
    sign = np.r_[np.ones(J), [s for s, *_ in ov]]
    owner = np.r_[np.arange(J), [max(idx) for _, idx, _ in ov]].astype(int)
    lam = np.array([r.lmp[PRICE_BUS] for r in ext.regions])
    F = np.zeros((len(ext.regions), dim + 1))
    for t in regions.facet_fluxes(ext, d.logpdf, np.zeros(dim), d.cov):
        F[t["region"]] += np.r_[t["mu"], t["log_scale"]]
    m = None
    if masses:
        m = sign * np.array([regions.region_mass(d.logpdf, r.vertices, np.zeros(dim), d.cov) for r in ext.regions])
    return lam, owner, sign, F, m


def flux_estimates(lam, owner, sign, F, m, K, order=None):
    """{quantity: value} from the regions whose owner is among the first K (of `order`, default discovery)."""
    rank = np.empty(owner.max() + 1, int)
    rank[np.arange(len(rank)) if order is None else order] = np.arange(len(rank))
    keep = rank[owner] < K
    out = {}
    for name, w, col in (("dE/dmu_B", lam, 0), ("dE/dlog_s", lam, -1), ("dP100/dmu_B", (lam > C_SPIKE) * 1.0, 0)):
        out[name] = -np.sum((sign * (w - w[0]) * F[:, col])[keep])
    if m is not None:
        out["E"] = lam[0] + np.sum((m * (lam - lam[0]))[keep])
        p = (lam > C_SPIKE) * 1.0
        out["P100"] = p[0] + np.sum((m * (p - p[0]))[keep])
    return out


def run_flux(net, dim, d, std, Ks):
    """Rows of flux.parquet: discovery order (timed, explore(max_regions=K)) and distance order (accuracy only)."""
    P = fx.setup(dim)[0]
    box = np.array([-fx.BOX_SD * std, fx.BOX_SD * std])
    rows = []
    for K in Ks:
        ts = []
        for _ in range(TIME_REPS):
            t0 = time.perf_counter()
            rm = regions.explore(net, FORECAST, P, box, fx.cross_rule(std, dim), seed=fx.SEED, max_regions=K)
            terms = flux_terms(rm, d, std, masses=dim == 2)
            est = flux_estimates(*terms, K)
            ts.append(time.perf_counter() - t0)
        rows += [dict(dim=dim, order="discovery", K=K, quantity=q, value=v, solves=rm.solves, seconds=np.median(ts))
                 for q, v in est.items()]
    # distance order, from the full map's per-region terms
    full = flux_terms(rm, d, std, masses=dim == 2)
    dist = pd.read_parquet(pm.results_dir("pjm5_flux") / "regions.parquet")
    dist = dist[dist.dim == dim].sort_values("region").dist_sd.to_numpy()
    assert len(dist) == len(rm.regions), "pjm5_flux regions differ from this search"
    order = np.argsort(dist, kind="stable")
    for K in range(1, len(rm.regions) + 1):
        rows += [dict(dim=dim, order="distance", K=K, quantity=q, value=v, solves=K, seconds=np.nan)
                 for q, v in flux_estimates(*full, K, order).items()]
    return pd.DataFrame(rows), len(rm.regions)


class RegionCache:
    """LMP_B of error samples from cached price regions {xi: A xi <= b}; one OPF solve per new region."""

    def __init__(self, net, P):
        self.net, self.P, self.A, self.b, self.lam, self.solves = net, P, [], [], [], 0

    def locate(self, x):
        """(n,) LMP_B, NaN where no cached region contains the sample."""
        out = np.full(len(x), np.nan)
        for A, b, lam in zip(self.A, self.b, self.lam):
            free = np.isnan(out)
            if not free.any():
                break
            idx = np.flatnonzero(free)
            out[idx[(x[idx] @ A.T <= b + 1e-7).all(1)]] = lam
        return out

    def __call__(self, x):
        out = self.locate(x)
        while np.isnan(out).any():
            i = np.flatnonzero(np.isnan(out))[0]
            load = FORECAST + self.P @ x[i]
            pr = self.net.region(load)
            self.solves += 1
            A, b = pr.G @ self.P, pr.h - pr.G @ FORECAST
            if (x[i] @ A.T <= b + 1e-7).all():
                self.A.append(A), self.b.append(b), self.lam.append(pr.lmp[PRICE_BUS])
                miss = np.isnan(out)
                out[miss] = self.locate(x[miss])
            else:  # degenerate basis: solve this sample alone
                out[i] = self.net.solve(load).lmp[PRICE_BUS]
                self.solves += 1
        return out


def run_lr(net, dim, d, std, log2n_max):
    """Rows of lr.parquet at n = 2^k, k = 6 .. log2n_max."""
    P = fx.setup(dim)[0]
    tan = fx.tangents(dim, std, np.r_[np.zeros(dim), 0.0, 0.0])
    tan = [tan[0], tan[dim]]  # bias at B, log s
    rng = np.random.default_rng(SEED if dim == 2 else [SEED, dim])
    cache = RegionCache(net, P)
    n_max = 2**log2n_max
    lam, sc = np.empty(n_max), np.empty((n_max, 2))
    rows, t_run, done = [], 0.0, 0
    checks = set(2**k for k in range(6, log2n_max + 1))
    if dim == 2 and N_SLIDE < n_max:
        checks.add(N_SLIDE)
    while done < n_max:
        m = min(BATCH, n_max - done, min(c for c in checks if c > done) - done)
        t0 = time.perf_counter()
        x = rng.normal(size=(m, dim)) * std
        lam[done:done + m] = cache(x)
        sc[done:done + m] = d.scores(x, tan)[1]
        t_run += time.perf_counter() - t0
        done += m
        if done in checks:
            t0 = time.perf_counter()
            f = np.c_[lam[:done], lam[:done] > C_SPIKE]
            g, se = score_function(f, sc[:done])
            est = {"dE/dmu_B": (g[0, 0], se[0, 0]), "dE/dlog_s": (g[1, 0], se[1, 0]),
                   "dP100/dmu_B": (g[0, 1], se[0, 1]), "E": (f[:, 0].mean(), f[:, 0].std(ddof=1) / np.sqrt(done)),
                   "P100": (f[:, 1].mean(), f[:, 1].std(ddof=1) / np.sqrt(done))}
            sec = t_run + time.perf_counter() - t0
            rows += [dict(dim=dim, n=done, quantity=q, value=v, se=s, solves=cache.solves, seconds=sec)
                     for q, (v, s) in est.items()]
    return pd.DataFrame(rows)


def first_below(err, target):
    """Index of the first entry from which err stays <= target, or None."""
    bad = np.flatnonzero(err > target)
    i = 0 if len(bad) == 0 else bad[-1] + 1
    return i if i < len(err) else None


def summarize(fl, lr, refs, n_regions, wall):
    report("# Boundary flux against cached likelihood-ratio sampling (PJM 5-bus, Gaussian, rho 0, bus B)\n")
    report("Flux: the first K regions of the breadth-first facet search (K = OPF solves), regions not yet found given "
           "the forecast region's price. Likelihood ratio (LR): samples cached by price region, one OPF solve per "
           "distinct region visited. Errors relative to |reference| (2-D exact; 3-D: flux against its all-region "
           "value, LR as its relative se). Times serial, on this machine; flux time includes the region search. "
           f"Seed {SEED}; run took {wall:.0f} s.\n")
    for dim in sorted(fl.dim.unique()):
        f, l = fl[fl.dim == dim], lr[lr.dim == dim]
        qs = [q for q in QUANTS if q in set(f.quantity)]
        fd = f[f.order == "discovery"]
        report(f"## {dim}-D ({n_regions[dim]} regions)\n")
        report("References and the flux with all regions:\n")
        report("| quantity | reference | flux, all regions | (flux − ref) / |ref| | ref se / |ref| |")
        report("|---|---|---|---|---|")
        for q in qs:
            r, rse = refs[dim][q]
            v = fd[(fd.quantity == q)].sort_values("K").value.iloc[-1]
            report(f"| {q} | {r:.6g} | {v:.6g} | {(v - r) / abs(r):.1e} | {rse / abs(r):.1e} |")
        report("")
        nm = l.n.max()
        lm = l[l.n == nm].set_index("quantity")
        report(f"LR at n = {nm:,} samples: {int(lm.solves.iloc[0])} distinct regions (OPF solves), "
               f"{lm.seconds.iloc[0]:.1f} s; regions visited at n = " + ", ".join(
                   f"{n:,}: {s}" for n, s in l.groupby("n").solves.first().items() if n in (2**10, 2**14, 2**18, N_SLIDE, nm))
               + ". Relative se and actual error at n_max: " + "; ".join(
                   f"{q} {lm.se[q] / abs(lm.value[q]):.1e} / {abs(lm.value[q] - refs[dim][q][0]) / abs(refs[dim][q][0]):.1e}"
                   for q in qs) + ".\n")
        report("**Equal error.** Solves and seconds each method needs for a relative error of 1%, 0.1%, 1e-4 "
               "(flux: K from which it stays below; LR: n for that se, `~` = extrapolated past n_max, solves then "
               "at least the regions visited by n_max).\n")
        report("| quantity | target | flux solves | flux s | LR n | LR solves | LR s |")
        report("|---|---|---|---|---|---|---|")
        for q in qs:
            fq = fd[fd.quantity == q].sort_values("K")
            ref = refs[dim][q][0] if dim == 2 else fq.value.iloc[-1]
            err = np.abs(fq.value.to_numpy() - ref) / abs(ref)
            lq = l[l.quantity == q].sort_values("n")
            rel = (lq.se / lq.value.abs()).to_numpy()
            for tgt in TARGETS:
                i = first_below(err, tgt)
                fcell = (f"{fq.solves.iloc[i]} | {fq.seconds.iloc[i]:.3f}" if i is not None else "– | –")
                n_need = nm * (rel[-1] / tgt) ** 2
                ok = np.flatnonzero(rel <= tgt)
                if len(ok):
                    n_need, s_need, t_need, mark = lq.n.iloc[ok[0]], lq.solves.iloc[ok[0]], lq.seconds.iloc[ok[0]], ""
                else:
                    s_need, t_need, mark = f"≥ {lq.solves.iloc[-1]}", lq.seconds.iloc[-1] * n_need / nm, "~"
                report(f"| {q} | {tgt:g} | {fcell} | {mark}{n_need:,.0f} | {s_need} | {mark}{t_need:.3g} |")
        report("")
        report("**Equal time.** Relative error each method reaches within t seconds (flux: largest K finished; LR: "
               "relative se at the n reached, interpolated in log n).\n")
        report("| quantity | " + " | ".join(f"t = {t:g} s: flux / LR" for t in TIMES) + " |")
        report("|---|" + "---|" * len(TIMES))
        for q in qs:
            fq = fd[fd.quantity == q].sort_values("K")
            ref = refs[dim][q][0] if dim == 2 else fq.value.iloc[-1]
            err = np.abs(fq.value.to_numpy() - ref) / abs(ref)
            lq = l[l.quantity == q].sort_values("n")
            rel = (lq.se / lq.value.abs()).to_numpy()
            cells = []
            for t in TIMES:
                ok = np.flatnonzero(fq.seconds.to_numpy() <= t)
                fe = f"{err[ok[-1]]:.1e} (K {fq.K.iloc[ok[-1]]})" if len(ok) else "–"
                tl = lq.seconds.to_numpy()
                if t < tl[0]:
                    le = "–"
                else:  # se ~ n^-1/2 and time ~ n beyond the last check
                    le = f"{np.exp(np.interp(np.log(t), np.log(tl), np.log(rel), right=np.nan)):.1e}" if t <= tl[-1] \
                        else f"~{rel[-1] * np.sqrt(tl[-1] / t):.1e}"
                cells.append(f"{fe} / {le}")
            report(f"| {q} | " + " | ".join(cells) + " |")
        report("")
        fdist = f[f.order == "distance"]
        report("**Flux error against K by order** (discovery = breadth-first search, as timed; distance = nearest "
               "regions first, accuracy only):\n")
        Ks = [k for k in (1, 2, 3, 5, 8, 12, 20, 30, 45, 62, 100, 150, 201) if k <= n_regions[dim]] if dim == 2 else \
            [k for k in sorted(fd.K.unique()) if k in (1, 2, 3, 5, 8, 12) or k > 12]
        report("| quantity | order | " + " | ".join(f"K {k}" for k in Ks) + " |")
        report("|---|---|" + "---|" * len(Ks))
        for q in qs:
            for name, g in (("discovery", fd), ("distance", fdist)):
                gq = g[g.quantity == q].set_index("K").value
                ref = refs[dim][q][0] if dim == 2 else fd[fd.quantity == q].sort_values("K").value.iloc[-1]
                report(f"| {q} | {name} | " + " | ".join(
                    f"{abs(gq[k] - ref) / abs(ref):.0e}" if k in gq.index else "" for k in Ks) + " |")
        report("")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--log2n-max", type=int, default=22, help="largest LR sample size, 2^k")
    ap.add_argument("--dims", type=int, nargs="+", default=[2, 3])
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    net = pm.network()
    fls, lrs, refs, n_reg = [], [], {}, {}
    for dim in args.dims:
        _, std, _ = fx.setup(dim)
        d = MvGaussian(np.zeros(dim), np.diag(std**2))
        refs[dim] = references(dim)
        n_all = len(pd.read_parquet(pm.results_dir("pjm5_flux") / "regions.parquet").query("dim == @dim"))
        Ks = range(1, n_all + 1) if dim == 2 else sorted(set(np.r_[np.arange(1, 13), np.geomspace(12, n_all, 16)
                                                                    .round().astype(int)]))
        f, n_reg[dim] = run_flux(net, dim, d, std, Ks)
        print(f"{dim}-D flux done ({time.perf_counter() - t_all:.0f} s)")
        l = run_lr(net, dim, d, std, args.log2n_max)
        print(f"{dim}-D LR done ({time.perf_counter() - t_all:.0f} s)")
        f["error"] = [abs(v - refs[dim][q][0]) / abs(refs[dim][q][0]) for v, q in zip(f.value, f.quantity)]
        l["error"] = [abs(v - refs[dim][q][0]) / abs(refs[dim][q][0]) for v, q in zip(l.value, l.quantity)]
        fls.append(f), lrs.append(l)
    fl, lr = pd.concat(fls, ignore_index=True), pd.concat(lrs, ignore_index=True)
    fl.to_parquet(OUT / "flux.parquet", index=False)
    lr.to_parquet(OUT / "lr.parquet", index=False)
    summarize(fl, lr, refs, n_reg, time.perf_counter() - t_all)


if __name__ == "__main__":
    main()
