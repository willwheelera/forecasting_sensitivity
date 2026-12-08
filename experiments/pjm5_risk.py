"""Price risk at bus B and its sensitivity to the error model: level probabilities, PJM 5-bus 1-D to 3-D.

LMP_B takes one value per price region, so its distribution is the set of level probabilities
p_v = P(LMP_B = v), and every risk quantity is a functional of them:
  E[LMP_B]         sum_v v p_v
  P(LMP_B > c)     sum_{v > c} p_v                       c in THRESHOLDS ($/MWh)
  E[(LMP_B - c)+]  sum_{v > c} (v - c) p_v               expected excess over c: the value per MWh of
                   selling whenever the price is above c (a call option with strike c)
  CVaR_alpha       conditional value at risk: q + sum_{v > q} (v - q) p_v / (1 - alpha), q the alpha-quantile (Rockafellar-Uryasev);
                   the mean of the worst 1 - alpha of prices, alpha in ALPHAS
Their gradients are the same functionals of dp_v/dtheta (CVaR at q fixed, valid when alpha is not
exactly a cumulative level probability). Quantiles themselves are piecewise constant in theta, so
CVaR stands in for them.

Estimator: latent Burr (experiments/pjm5_sampling.py), lmpsens.regions.ray_samples(by_level=True):
one replicate is one rotated grid of N_DIR[k] directions with N_SR[k] Burr radii per direction, and
gives (p_v, dp_v/dtheta) for every level met. Parameters theta = (bias at each uncertain bus (MW),
log s, rho, nu) as in experiments/pjm5_flux.py, at fixed scale; 1-D has no rho. Models: Gaussian and
t4 (Gaussian copula) at each rho, the elliptical t4 at rho = 0 (1-D: Gaussian and t4).

Saved data can be extended. Block b (BLOCK replicates) of a model draws from
default_rng([SEED, dim, crc32(model), b]), so blocks computed in separate runs are independent and
together equal one longer run. Each run writes its own files under results/pjm5_risk/runs/, and
--blocks N computes only the blocks 0..N-1 not already saved with the current SETTINGS (a change of
estimator, grid or seed starts a separate set; bump VERSION when the estimator code changes). The
summary is rebuilt from every saved block that matches. Thresholds and alphas are applied only in
the summary, so changing them needs no new samples.

Standard errors come from batch means: each block is stored as BLOCK / BATCH means of BATCH replicates,
independent, so any functional of the levels has its standard error from the spread of its batch values.

References (refs.parquet, computed once): 1-D exact, interval integrals between the breakpoints of
LMP_B (lmpsens.exact1d, lmpsens.regions.interval_integral); 2-D exact, region integrals of p [1, score]
(lmpsens.regions.region_moments) over the explored regions; 3-D spherical-radial integrals over the
explored regions with scrambled-Sobol directions (lmpsens.regions.ray_integrals, as pjm5_flux),
se from the scrambles; the forecast's level there as 1 minus the others (as pjm5_flux's lam - lam_0).

Writes results/pjm5_risk/:
  runs/<run>.levels.parquet  one row per (model, block, batch, level): settings, p and dp/d<param>
  runs/<run>.blocks.parquet  one row per (model, block): seconds (in the pool), OPF solves
  refs.parquet               one row per (dim, model, rep, level): reference p and dp/d<param>
  summary.md

Run:  uv run python experiments/pjm5_risk.py [--blocks 16] [--workers N]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # before numpy loads

import argparse
import multiprocessing
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import qmc

from experiments import default_workers
from experiments import pjm5_flux as fx
from experiments import pjm5_sampling as ps
from experiments import pjm5_models as pm
from experiments.pjm5_models import FORECAST, NU, PRICE_BUS
from lmpsens import regions
from lmpsens.exact1d import find_breakpoints

OUT = pm.results_dir("pjm5_risk")
SEED = 202611030
VERSION = 1  # estimator code version: bump when ray_samples or block() changes what a block computes
DIMS = (1, 2, 3)
N_DIR, N_SR = {1: 2, **ps.N_DIR}, {1: 64, **ps.N_SR}
TAIL = ps.LATENT_TAIL  # Burr radius tail; scale sqrt(k)
BLOCK, BATCH = 256, 16  # replicates per block (one pool task), replicates per stored batch mean
N_BLOCKS = 16  # default of --blocks
THRESHOLDS = pm.CASES[pm.CASE]["thresholds"]  # $/MWh, P(LMP_B > c); base case: the jumps at B are to $84 and $120
ALPHAS = (0.9, 0.99)
# further tail indices (t copula, rho = 0): with NU, 4 to 32 in steps of about one octave, roughly even steps in log tail
# prob; kept in the order added, since the 3-D references draw each model's directions in turn from one stream
NU_EXTRA = (8.0, 16.0, 6.0, 32.0)
LEVEL_TOL = 1e-6  # $/MWh: LMPs closer than this are one level
MIN_LEVEL_P = 1e-6  # levels checked one by one against the references: reference p_v at least this
SETTINGS = ["version", "seed", "dim", "family", "rho", "n_dir", "n_rad", "tail", "block_size", "batch_size"]
PARAMS = ["bias_B", "bias_C", "bias_D", "log_s", "rho", "nu"]  # all dims' parameters, in column order

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def model_list(dim):
    """[(label, family, rho, dist, tangents, names)] at theta_0; 1-D: Gaussian and t copulas only, no rho.

    The pjm5_flux models, then the Student-t copula at rho = 0 with each tail index in NU_EXTRA (appended
    last, so the earlier models' reference streams are unchanged)."""
    P, std, _ = fx.setup(dim)
    out = []
    for fam, rho, build, th0, names, _ in fx.models(dim, std):
        tan = fx.tangents(dim, std, th0)
        if dim == 1:
            if rho != 0 or "elliptical" in fam:
                continue
            keep = [j for j, n in enumerate(names) if n != "rho"]
            names, tan = [names[j] for j in keep], [tan[j] for j in keep]
        out.append((f"{fam}, rho {rho:g}", fam, rho, build(th0), tan, names))
        if fam == f"t{NU:g}" and rho == 0:
            t_copula = build, th0, names, tan
    build, th0, names, tan = t_copula
    for nu in NU_EXTRA:
        out.append((f"t{nu:g}, rho 0", f"t{nu:g}", 0.0, build(np.r_[th0[:-1], nu]), tan, names))
    return out


def settings(dim, fam, rho):
    return dict(version=VERSION, seed=SEED, dim=dim, family=fam, rho=rho, n_dir=N_DIR[dim], n_rad=N_SR[dim],
                tail=TAIL, block_size=BLOCK, batch_size=BATCH)


_net, _maps = None, {}  # per worker process: one network, and per dimension one map


def block(dim, m, b):
    """Block b of model m in dim-D: (levels (L,), batch means (BLOCK / BATCH, L, 1+P), seconds, solves)."""
    global _net
    if _net is None:
        _net = pm.network()
    P, _, _ = fx.setup(dim)
    rmap = _maps.setdefault(dim, regions.RayMap(_net, FORECAST, P))
    label, _, _, dist, tan, _ = model_list(dim)[m]
    rng = np.random.default_rng([SEED, dim, zlib.crc32(label.encode()), b])
    g, k = N_DIR[dim], dim
    solves, t0 = rmap.solves, time.perf_counter()
    u = regions.direction_grids(k, g, BLOCK, rng).reshape(-1, k)
    lv, out = regions.ray_samples(rmap, PRICE_BUS, dist, tan, u, N_SR[dim], rng, "latent", TAIL, np.sqrt(k),
                                  by_level=True)
    rep = np.einsum("rgvq,g->rvq", out.reshape(BLOCK, g, len(lv), -1), regions.direction_weights(k, g))
    return lv, rep.reshape(BLOCK // BATCH, BATCH, len(lv), -1).mean(1), time.perf_counter() - t0, rmap.solves - solves


def saved():
    """All saved level rows and block rows (empty frames if none)."""
    lv, bl = sorted((OUT / "runs").glob("*.levels.parquet")), sorted((OUT / "runs").glob("*.blocks.parquet"))
    return (pd.concat([pd.read_parquet(f) for f in lv], ignore_index=True) if lv else pd.DataFrame(),
            pd.concat([pd.read_parquet(f) for f in bl], ignore_index=True) if bl else pd.DataFrame())


def current(df):
    """Rows of df made with the current SETTINGS."""
    if df.empty:
        return df
    want = pd.DataFrame([settings(d, fam, rho) for d in DIMS for _, fam, rho, *_ in model_list(d)])
    return df.merge(want, on=SETTINGS)


def run(n_blocks, workers):
    """Compute blocks 0..n_blocks-1 of every model not yet saved; write them as one run. Returns the count."""
    _, bl = saved()
    have = set() if bl.empty else set(current(bl)[["dim", "family", "rho", "block"]].itertuples(index=False, name=None))
    todo = [(d, m, b) for d in sorted(DIMS, reverse=True) for m, (_, fam, rho, *_) in enumerate(model_list(d))
            for b in range(n_blocks) if (d, fam, rho, b) not in have]
    if not todo:
        return 0
    t0 = time.perf_counter()
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        res = list(ex.map(block, *zip(*todo), chunksize=2))
    print(f"{len(todo)} blocks in {time.perf_counter() - t0:.1f} s on {workers} workers")
    lv_rows, bl_rows, mods = [], [], {d: model_list(d) for d in DIMS}
    for (d, m, b), (lv, bm, sec, solves) in zip(todo, res):
        _, fam, rho, _, _, names = mods[d][m]
        st = settings(d, fam, rho)
        nb, L = bm.shape[:2]
        f = pd.DataFrame(dict(**st, block=b, batch=np.repeat(np.arange(nb), L), level=np.tile(lv, nb),
                              p=bm[..., 0].ravel()))
        for j, n in enumerate(names):
            f["d_" + n] = bm[..., 1 + j].ravel()
        lv_rows.append(f)
        bl_rows.append(dict(**st, block=b, seconds=sec, solves=solves))
    (OUT / "runs").mkdir(parents=True, exist_ok=True)
    name = time.strftime("%Y%m%d-%H%M%S")
    pd.concat(lv_rows, ignore_index=True).to_parquet(OUT / "runs" / f"{name}.levels.parquet", index=False)
    pd.DataFrame(bl_rows).to_parquet(OUT / "runs" / f"{name}.blocks.parquet", index=False)
    return len(todo)


# ------------------------------------------------------------------ references


def refs_1d(net, skip=()):
    P, std, _ = fx.setup(1)
    sd = std[0]
    pc = find_breakpoints(lambda x: net.solve(FORECAST + P[:, 0] * x).lmp[PRICE_BUS], -fx.BOX_SD * sd,
                          fx.BOX_SD * sd, n_grid=4000)
    edges, lev = np.r_[-fx.BOX_SD, pc.breakpoints / sd, fx.BOX_SD], pc.levels.ravel()
    rows = []
    for label, fam, rho, d, tan, names in model_list(1):
        if (1, fam, rho) in skip:
            continue

        def f(w):
            logp, sc = d.scores(sd * w[:, None], tan)
            return np.exp(logp)[:, None] * np.column_stack([np.ones(len(w)), sc]) * sd
        M = np.array([regions.interval_integral(f, lo, hi, n=128) for lo, hi in zip(edges[:-1], edges[1:])])
        rows += [dict(dim=1, family=fam, rho=rho, rep=0, level=v, p=M[j, 0],
                      **{"d_" + n: M[j, 1 + i] for i, n in enumerate(names)}) for j, v in enumerate(lev)]
    return rows


def explore_map(net, dim, forecast=FORECAST):
    """(rm RegionMap, std): price regions of the dim-D error plane explored from `forecast` (5,) MW.

    std is always the base 10% of the base loads, so moving the forecast changes only where the boundaries lie."""
    P, std, _ = fx.setup(dim)
    rm = regions.explore(net, forecast, P, np.array([-fx.BOX_SD * std, fx.BOX_SD * std]), fx.cross_rule(std, dim),
                         seed=fx.SEED)
    return rm, std


def extend_map(rm):
    """(ext RegionMap with the signed pairwise intersections added, sign (J,))."""
    ov = regions.overlaps(rm)
    ext = regions.RegionMap(rm.regions + [q for *_, q in ov], rm.box, rm.solves)
    return ext, np.r_[np.ones(len(rm.regions)), [s for s, *_ in ov]]


def explored(net, dim, forecast=FORECAST):
    """Explored regions and their signed intersections: (ext RegionMap, sign, LMP_B of each, std)."""
    rm, std = explore_map(net, dim, forecast)
    ext, sign = extend_map(rm)
    return ext, sign, np.array([r.lmp[PRICE_BUS] for r in ext.regions]), std


def refs_2d(net, skip=()):
    ext, sign, lam, _ = explored(net, 2)
    rows = []
    for label, fam, rho, d, tan, names in model_list(2):
        if (2, fam, rho) in skip:
            continue
        M = sign[:, None] * np.array([regions.region_moments(d, tan, r.vertices, np.zeros(2), d.cov)
                                      for r in ext.regions])
        rows += [dict(dim=2, family=fam, rho=rho, rep=0, level=v, p=M[j, 0],
                      **{"d_" + n: M[j, 1 + i] for i, n in enumerate(names)}) for j, v in enumerate(lam)]
    return rows


def refs_3d(net, skip=()):
    ext, sign, lam, std = explored(net, 3)
    levels = np.unique(lam)
    rng, rows = np.random.default_rng([SEED, 3]), []
    for label, fam, rho, d, tan, names in model_list(3):
        for rep in range(fx.RAY_REPS):
            z = stats.norm.ppf(qmc.Sobol(3, scramble=True, seed=rng).random_base2(fx.RAY_LOG2N))
            if (3, fam, rho) in skip:  # drawn anyway, so every model's directions match a full run
                continue
            u = z / np.linalg.norm(z, axis=1, keepdims=True)
            r_stop = regions.ray_stop(d, tan, u, fx.REF_TOL, fx.PRICE_SPAN, np.r_[std, np.ones(len(tan) - 3)])
            G = np.array([regions.ray_integrals(ext, sign * (lam == v), d, tan, u, fx.REF_NODES, r_stop).mean(0)
                          for v in levels])
            # the forecast's level as the complement: along one ray the copula's mass is not 1 (only its
            # mean over directions is), so the forecast region's own integral is the noisiest by far
            i0 = np.flatnonzero(levels == lam[0])[0]
            G[i0] = np.r_[1.0, np.zeros(len(tan))] - np.delete(G, i0, 0).sum(0)
            rows += [dict(dim=3, family=fam, rho=rho, rep=rep, level=v, p=g[0],
                          **{"d_" + n: g[1 + i] for i, n in enumerate(names)}) for v, g in zip(levels, G)]
        if (3, fam, rho) not in skip:
            print(f"3-D reference {label} done")
    return rows


def references(refresh=False):
    """Reference level probabilities; only models missing from refs.parquet are computed (all with refresh)."""
    path = OUT / "refs.parquet"
    old = pd.DataFrame() if refresh or not path.exists() else pd.read_parquet(path)
    skip = set() if old.empty else set(old[["dim", "family", "rho"]].itertuples(index=False, name=None))
    if all((d, fam, rho) in skip for d in DIMS for _, fam, rho, *_ in model_list(d)):
        return old
    net = pm.network()
    df = pd.concat([old, pd.DataFrame(refs_1d(net, skip) + refs_2d(net, skip) + refs_3d(net, skip))],
                   ignore_index=True)
    df.to_parquet(path, index=False)
    return df


# ------------------------------------------------------------------ summary


def cluster(values):
    """Sorted distinct levels, LMPs within LEVEL_TOL merged (the lowest of each group kept)."""
    v = np.unique(values)
    return v[np.r_[True, np.diff(v) > LEVEL_TOL]]


def to_array(df, levels, names, unit):
    """(units, L, 1+P): df's p and d_<names> summed per (unit, level), levels merged onto `levels`."""
    j = np.searchsorted(levels, df.level.to_numpy() + LEVEL_TOL, side="right") - 1
    keys, u = np.unique(df[unit].to_numpy(), axis=0, return_inverse=True) if len(unit) > 1 else \
        np.unique(df[unit[0]].to_numpy(), return_inverse=True)
    out = np.zeros((len(keys), len(levels), 1 + len(names)))
    np.add.at(out, (u.ravel(), j), df[["p"] + ["d_" + n for n in names]].to_numpy())
    return out


def functionals(levels, p):
    """[(name, offset, weights (L,))]: each quantity is offset + weights . p, its gradient weights . dp;
    CVaR's quantile q from the level probabilities p (L,)."""
    out = [("E", 0.0, levels)] + [(f"P(>{c:g})", 0.0, (levels > c).astype(float)) for c in THRESHOLDS]
    out += [(f"excess>{c:g}", 0.0, np.maximum(levels - c, 0.0)) for c in THRESHOLDS]
    cum = np.cumsum(p)
    for a in ALPHAS:
        q = levels[min(np.searchsorted(cum, a), len(levels) - 1)]
        out.append((f"CVaR{a:g}", q, np.maximum(levels - q, 0.0) / (1 - a)))
    return out


def evaluate(X, levels, p_for_q):
    """X (units, L, 1+P) -> {quantity: (mean (1+P,), se (1+P,))} over the units (batches or scrambles)."""
    res = {}
    for name, off, w in functionals(levels, p_for_q):
        y = np.einsum("v,nvq->nq", w, X)
        y[:, 0] += off
        se = y.std(0, ddof=1) / np.sqrt(len(y)) if len(y) > 1 else np.zeros(y.shape[1])
        res[name] = (y.mean(0), se)
    return res


def deviation(a, sa, b, sb):
    """(a - b) / combined se, the se floored at 1e-10 max(1, |b|) so values equal to rounding give ~0, not inf."""
    return (a - b) / np.maximum(np.hypot(sa, sb), 1e-10 * np.maximum(1.0, np.abs(b)))


def estimates():
    """{(dim, label): (names, {quantity: (mean (1+P,), se (1+P,))})}: value and derivatives of every
    quantity, from every saved block with the current SETTINGS."""
    lv, out = current(saved()[0]), {}
    for d in DIMS:
        for label, fam, rho, _, _, names in model_list(d):
            ml = lv[(lv.dim == d) & (lv.family == fam) & (lv.rho == rho)]
            if len(ml):
                levels = cluster(ml.level.to_numpy())
                X = to_array(ml, levels, names, ["block", "batch"])
                out[d, label] = names, evaluate(X, levels, X[..., 0].mean(0))
    return out


def fmt(x, se):
    if se <= 1e-10 * max(1.0, abs(x)) or not np.isfinite(se):  # exact, or zero up to rounding
        return f"{x:.4g}"
    d = max(0, 1 - int(np.floor(np.log10(se))))  # two significant digits of se
    return f"{x:.{d}f} ± {se:.{d}f}" if d < 8 else f"{x:.2e} ± {se:.1e}"


def summarize(n_new, wall):
    lv_all, bl_all = saved()
    lv, bl, ref = current(lv_all), current(bl_all), references()
    report("# Price risk at bus B and its sensitivity to the error model (PJM 5-bus)\n")
    report(f"Latent Burr estimator (tail {TAIL:g}, scale sqrt(k)); directions × radii per replicate: "
           + ", ".join(f"{d}-D {N_DIR[d]}×{N_SR[d]}" for d in DIMS) + f". Blocks of {BLOCK} replicates, stored as "
           f"batch means of {BATCH}. This run computed {n_new} new blocks"
           + (f" in {wall:.0f} s" if n_new else "") + f"; saved blocks matching the current settings: "
           f"{len(bl)} ({len(lv_all) - len(lv)} saved level rows from other settings ignored).\n")
    report("## How to read this\n")
    report("- LMP_B takes one value per price region, so its distribution is the level probabilities "
           "p_v = P(LMP_B = v). Every quantity below is computed from them.")
    report("- **E**: E[LMP_B] ($/MWh). **P(>c)**: P(LMP_B > c), c in $/MWh. **CVaRα**: mean of the worst "
           "1 − α of prices ($/MWh) (conditional value at risk). **excess>c**: E[max(LMP_B − c, 0)] ($/MWh), the "
           "average amount by which the price exceeds c, counting 0 when it is below: what selling 1 MWh whenever "
           "the price is above c earns over c. CVaR's derivatives are near 0 whenever its quantile sits inside "
           "a price level with almost nothing above it; the excess has no quantile and no such problem.")
    report("- Columns: the value, then its derivative with respect to each parameter, at fixed scale: "
           "**bias_X** per MW of mean error at bus X; **log_s** per unit log of the common sd multiplier "
           "(= d/ds at s = 1); **rho** per unit of error correlation; **nu** per degree of freedom (t models, "
           "at fixed sd). For P(>c) the derivatives are per MW, per unit log s, and so on, of a probability.")
    report("- ± is one standard error, from the spread of batch means.")
    report("- **Check**: deviation (estimate − reference) / combined se, the largest |dev| over all quantities "
           "and derivatives of the model. References: 1-D and 2-D exact, 3-D spherical-radial (QMC, has its own se). "
           "About 2.5–3.5 is expected as the largest of ~40 standard normals; much more means a bias.\n")

    for d in DIMS:
        sub_l, sub_b, sub_r = lv[lv.dim == d], bl[bl.dim == d], ref[ref.dim == d]
        if sub_l.empty:
            continue
        mods = model_list(d)
        report(f"## {d}-D (uncertain loads at {', '.join(fx.setup(d)[2])})\n")
        report(f"OPF solves: {int(sub_b.solves.sum())} in total over all workers' maps (each worker builds its own); "
               f"blocks per model: {sub_b.groupby(['family', 'rho']).size().min()}.\n")
        names = mods[-1][5] if d == 1 else max((m[5] for m in mods), key=len)
        report("| model | quantity | value | " + " | ".join(names) + " |")
        report("|---" * (3 + len(names)) + "|")
        checks = []
        for label, fam, rho, _, _, mnames in mods:
            ml = sub_l[(sub_l.family == fam) & (sub_l.rho == rho)]
            mr = sub_r[(sub_r.family == fam) & (sub_r.rho == rho)]
            levels = cluster(np.r_[ml.level, mr.level])
            X = to_array(ml, levels, mnames, ["block", "batch"])
            R = to_array(mr, levels, mnames, ["rep"])
            est, rv = evaluate(X, levels, X[..., 0].mean(0)), evaluate(R, levels, R[..., 0].mean(0))
            for q, (m_, s_) in est.items():
                cells = [fmt(m_[0], s_[0])]
                for n in names:
                    cells.append(fmt(m_[1 + mnames.index(n)], s_[1 + mnames.index(n)]) if n in mnames else "")
                report(f"| {label} | {q} | " + " | ".join(cells) + " |")
            dev = {q: deviation(est[q][0], est[q][1], rv[q][0], rv[q][1]) for q in est}
            big = R[..., 0].mean(0) >= MIN_LEVEL_P
            rse = R.std(0, ddof=1) / np.sqrt(len(R)) if len(R) > 1 else 0 * R[0]
            dl = deviation(X.mean(0), X.std(0, ddof=1) / np.sqrt(len(X)), R.mean(0), rse)[big]
            worst = max(dev, key=lambda q: np.abs(dev[q]).max())
            qs = [functionals(levels, P_)[-len(ALPHAS):] for P_ in (X[..., 0].mean(0), R[..., 0].mean(0))]
            checks.append((label, np.abs(dev[worst]).max(), worst, np.abs(dl).max(), big.sum(),
                           all(a[1] == b[1] for a, b in zip(*qs)), {q: rv[q][0][0] for q in est}))
        report("")
        report(f"Check against the references: largest |dev| over the quantities and their derivatives (and at which "
               f"quantity); largest |dev| over the single levels p_v and dp_v/dtheta with reference p_v >= "
               f"{MIN_LEVEL_P:g} (rarer levels are hit too seldom for a standard error); whether the estimate puts "
               "each CVaR's quantile at the reference's level.\n")
        report("| model | max abs dev | at | max abs dev, levels | levels checked | CVaR quantiles agree | ref E | "
               f"ref P(>{max(THRESHOLDS):g}) | ref CVaR0.99 |")
        report("|---|---|---|---|---|---|---|---|---|")
        for label, md, wq, ml_, nl, qa, rv0 in checks:
            report(f"| {label} | {md:.2f} | {wq} | {ml_:.2f} | {nl} | {'yes' if qa else 'no'} | {rv0['E']:.4f} | "
                   f"{rv0[f'P(>{max(THRESHOLDS):g})']:.2e} | {rv0['CVaR0.99']:.3f} |")
        report("")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--blocks", type=int, default=N_BLOCKS, help="blocks 0..N-1 per model (missing ones are computed)")
    ap.add_argument("--workers", type=int, default=default_workers())
    ap.add_argument("--refresh-refs", action="store_true", help="recompute refs.parquet")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    references(args.refresh_refs)
    print(f"references ready ({time.perf_counter() - t0:.0f} s)")
    t0 = time.perf_counter()
    n_new = run(args.blocks, args.workers)
    summarize(n_new, time.perf_counter() - t0)


if __name__ == "__main__":
    main()
