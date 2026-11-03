"""Sensitivity of E[LMP_B] from sampled radii along rotated direction grids, PJM 5-bus 2-D and 3-D.

Each estimator averages replicates; a replicate is one rotated grid of directions (lmpsens.regions)
and gives E and dE/dtheta for every parameter as the (weighted) mean of (lam - lam_0) [1, score] terms:
  iid          GRID[k] independent samples x ~ p (latent w ~ N(0, I)): the likelihood ratio
  latent chi   a rotated grid of N_DIR[k] directions, N_SR[k] radii per direction stratified in chi_k,
               x = from_latent(r u)
  latent Burr  the same with radii from a Burr XII law of tail LATENT_TAIL, weighted chi_k / q
  rays Burr    radii along xi = mu + r L u (the walk's rays), Burr tail RAYS_TAIL, weighted p r^(k-1) / q
  walk         ray_terms' volume form (Gauss-Legendre quadrature between crossings), as pjm5_rays
(lmpsens.regions.ray_samples, ray_terms). A heavy-tailed radius law makes the rare far-out samples
(load shed, price near VOLL, large scores) common enough to be averaged rather than missed. Along
the rays the weight is bounded only if RAYS_TAIL <= nu + 1 - k (the t copula's tails along its
axes); in latent space it is always bounded.

Cost: seconds per replicate, OPF solves excluded (the map is shared by all models and methods, and
is built after the first few blocks), timed serially in the main process on a warm map, one block per
setting and model (per-task times in the process pool are inflated and uneven on this CPU's shared
hyperthreaded and efficiency cores); and evaluations (points where the density and scores are
evaluated). Speed-up over iid: (variance x seconds per replicate) of iid over that of the method,
i.e. how many times faster than iid sampling it reaches a given standard error; above 1 is faster.
Replicates come in blocks of BLOCK; 'spread' is the largest block variance over the median block
variance, about 1.3 for 64 blocks of a light-tailed estimator and far larger when rare samples dominate.

Design sweep: latent Burr over directions per grid and radii per direction (DESIGN), 2-D and 3-D, for
rotated grids (direction_grids, weighted by direction_weights: the 3-D 32-point grid is exact to degree
9) and for stratified directions (stratified_directions: one uniform direction per equal-area stratum).
Tuning sweep: latent Burr over the radius law's scale (multiple of sqrt(k)) and tail, 3-D. Both use a quarter of --blocks per setting and model, against
the comparison's iid.

Parallel as experiments/pjm5_rays.py: tasks are blocks, run on worker processes with one BLAS and
one Gurobi thread each; block b of method j for model m in dimension k draws from
default_rng([SEED, k, m, j, b]), so results do not depend on the number of workers.

Reference values from results/pjm5_flux (2-D exact, 3-D spherical-radial); run it first.

Writes results/pjm5_sampling/:
  blocks.parquet  one row per (study, dim, family, rho, method, scale, tail, n_rad, n_dir, grid, block,
                  quantity):
                  mean and variance of the block's replicates, replicates, seconds (in parallel), solves,
                  evaluations
  timing.parquet  one row per (study, dim, family, rho, method, scale, tail, n_rad, n_dir, grid): serial
                  seconds per replicate
  summary.md

Run:  uv run python experiments/pjm5_sampling.py [--blocks 64] [--workers N]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # before numpy loads; small arrays: one BLAS thread

import argparse
import multiprocessing
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import default_workers
from experiments.pjm5_flux import models, setup, tangents
from experiments.pjm5_models import FORECAST, PRICE_BUS
from experiments.pjm5_rays import GRID, N_RAD, TOL, VOLL, exact_2d, references, w_kind
from lmpsens.dcopf import pjm5bus
from lmpsens.regions import (RayMap, direction_grids, direction_weights, ray_samples, ray_stop, ray_terms,
                             stratified_directions)

OUT = Path(__file__).resolve().parents[1] / "results" / "pjm5_sampling"
SEED = 20261103
DIMS = (2, 3)
BLOCK = 256  # replicates per block (one parallel task)
N_BLOCKS = 64  # blocks per sampling method and model (default of --blocks); the walk gets 1/8
N_DIR, N_SR = {2: 16, 3: 32}, {2: 16, 3: 8}  # sampling methods: directions per grid, radii per direction
LATENT_TAIL, RAYS_TAIL = 3.0, 1.5
# name: (space, tail, scale / sqrt(k), radii per direction, directions per grid, grid kind), radii and
# directions None for N_SR[k] and N_DIR[k], grid 'rotated' (direction_grids) or 'stratified'; None for
# iid and the walk (GRID[k] directions)
METHODS = {"iid": None, "latent chi": ("latent", None, 1.0, None, None, "rotated"),
           "latent Burr": ("latent", LATENT_TAIL, 1.0, None, None, "rotated"),
           "rays Burr": ("rays", RAYS_TAIL, 1.0, None, None, "rotated"), "walk": None}
DESIGN = {2: [(g, nd, nr) for nd in (4, 8, 16, 32) for nr in (4, 8, 16, 32) for g in ("rotated",)]
          + [("stratified", nd, nr) for nd in (8, 16, 32) for nr in (8, 16)],
          3: [("rotated", nd, nr) for nd in (6, 12, 20, 32) for nr in (2, 4, 8, 16)]
          + [("stratified", nd, nr) for nd in (12, 20, 32) for nr in (4, 8)]}
DESIGN = {d: [("latent", LATENT_TAIL, 1.0, nr, nd, g) for g, nd, nr in v] for d, v in DESIGN.items()}
TUNE = [("latent", a, s, None, None, "rotated") for s in (0.6, 1.0, 1.7) for a in (1.5, 3.0, 6.0)]

lines = []


def report(s=""):
    print(s)
    lines.append(s)


class Counted:
    """dist, counting the points passed to scores (the evaluations)."""

    def __init__(self, dist):
        self.dist, self.n = dist, 0

    def __getattr__(self, name):
        return getattr(self.dist, name)

    def scores(self, x, tangents):
        self.n += len(x)
        return self.dist.scores(x, tangents)


_net, _maps = None, {}  # per worker process: one network, and per dimension one map


def block(dim, m, j, b, cfg, n_rep):
    """Block b of method j (cfg = (space, tail, scale factor, radii, directions, grid) or 'iid' / 'walk')
    for model m in dim-D: n_rep replicates. Returns the mean and variance (ddof 1) of the replicates (1+P,),
    seconds without OPF solves, solves and evaluations."""
    global _net
    P, std, _ = setup(dim)
    if _net is None:
        _net = pjm5bus()
    rmap = _maps.setdefault(dim, RayMap(_net, FORECAST, P))
    fam, rho, build, th0, names, _ = models(dim, std)[m]
    dist, tan = Counted(build(th0)), tangents(dim, std, th0)
    rng = np.random.default_rng([SEED, dim, m, j, b])
    k, g = dim, GRID[dim]
    w = np.full(g, 1.0 / g)  # direction weights within a replicate
    solves, solve_s, t0 = rmap.solves, rmap.solve_s, time.perf_counter()
    if cfg == "iid":  # one chi_k radius on each of n_rep * g independent directions: w ~ N(0, I)
        u = rng.standard_normal((n_rep * g, k))
        out = ray_samples(rmap, PRICE_BUS, dist, tan, u / np.linalg.norm(u, axis=1, keepdims=True), 1, rng, tail=None)
    elif cfg == "walk":
        u = direction_grids(k, g, n_rep, rng).reshape(-1, k)
        r_stop = ray_stop(dist, tan, u, TOL, VOLL, np.r_[std, np.ones(len(th0) - dim)])
        out = ray_terms(rmap, PRICE_BUS, dist, tan, u, r_stop, N_RAD)[0]
    else:
        space, tail, s, n_rad, n_dir, grid = cfg
        g, n_rad = n_dir or N_DIR[k], n_rad or N_SR[k]
        if grid == "rotated":
            u, w = direction_grids(k, g, n_rep, rng).reshape(-1, k), direction_weights(k, g)
        else:
            u, w = stratified_directions(k, g, n_rep, rng).reshape(-1, k), np.full(g, 1.0 / g)
        out = ray_samples(rmap, PRICE_BUS, dist, tan, u, n_rad, rng, space, tail, s * np.sqrt(k))
    out = np.einsum("rgq,g->rq", out.reshape(n_rep, g, -1), w)
    sec = time.perf_counter() - t0 - (rmap.solve_s - solve_s)
    return dict(mean=out.mean(0), var=out.var(0, ddof=1), seconds=sec, solves=rmap.solves - solves, evals=dist.n)


def tune_blocks(n_blocks):
    return max(2, n_blocks // 4)


def tasks(n_blocks):
    """[(study, dim, m, j, b, cfg, method name)] for the comparison and the tuning sweep."""
    out = []
    for dim in DIMS:
        for m in range(len(models(dim, setup(dim)[1]))):
            for j, (name, cfg) in enumerate(METHODS.items()):
                nb = max(1, n_blocks // 8) if name == "walk" else n_blocks
                out += [("compare", dim, m, j, b, cfg or name, name) for b in range(nb)]
    nt = tune_blocks(n_blocks)
    for dim in DIMS:
        for m in range(len(models(dim, setup(dim)[1]))):
            for j, cfg in enumerate(DESIGN[dim]):
                out += [("design", dim, m, 200 + j, b, cfg, "latent Burr") for b in range(nt)]
    for m in range(len(models(3, setup(3)[1]))):
        for j, cfg in enumerate(TUNE):
            out += [("tune", 3, m, 100 + j, b, cfg, "latent Burr") for b in range(nt)]
    return out


def run(n_blocks, workers):
    """Tidy frame of all blocks, and the wall time (s)."""
    todo = tasks(n_blocks)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        res = list(ex.map(block, *[[t[i] for t in todo] for i in (1, 2, 3, 4, 5)], [BLOCK] * len(todo), chunksize=4))
    wall = time.perf_counter() - t0
    frames, names = [], {d: models(d, setup(d)[1]) for d in DIMS}
    for (study, dim, m, j, b, cfg, name), r in zip(todo, res):
        fam, rho, _, _, pn, _ = names[dim][m]
        if isinstance(cfg, tuple):
            space, tail, s, n_rad, n_dir, grid = cfg
            n_rad, n_dir = n_rad or N_SR[dim], n_dir or N_DIR[dim]
        else:
            space, tail, s, n_rad, n_dir, grid = name, np.nan, np.nan, 1, GRID[dim], name
        frames.append(pd.DataFrame(dict(study=study, dim=dim, family=fam, rho=rho, method=name, space=space,
                                        tail=np.nan if tail is None else tail, scale=s, n_rad=n_rad,
                                        n_dir=n_dir, grid=grid, block=b,
                                        quantity=["E"] + pn, mean=r["mean"], var=r["var"], n=BLOCK,
                                        seconds=r["seconds"], solves=r["solves"], evals=r["evals"])))
    return pd.concat(frames, ignore_index=True), wall


SETTING = ["study", "dim", "family", "rho", "method", "scale", "tail", "n_rad", "n_dir", "grid"]


def timing(df, n_rep):
    """Seconds per replicate, OPF solves excluded, from one block per (study, dim, model, method setting)
    run serially here after one warm-up block per (dim, model, method) of the comparison."""
    first = df.drop_duplicates(SETTING)
    names = {d: [(f, r) for f, r, *_ in models(d, setup(d)[1])] for d in DIMS}
    cfgs = {name: cfg or name for name, cfg in METHODS.items()}
    rows = []
    for warm in (True, False):
        for r in first.itertuples():
            if warm and r.study != "compare":
                continue
            m = names[r.dim].index((r.family, r.rho))
            if r.study == "compare":
                cfg = cfgs[r.method]
            else:
                cfg = ("latent", r.tail, r.scale, r.n_rad, r.n_dir, r.grid)
            out = block(r.dim, m, 0, 10**6 + len(rows), cfg, n_rep)
            if not warm:
                rows.append({**{c: getattr(r, c) for c in SETTING}, "sec": out["seconds"] / n_rep})
    return pd.DataFrame(rows)


def pooled(df, keys):
    """Per group: estimate, se, variance and seconds per replicate, evaluations per replicate, spread."""
    g = df.groupby(keys, sort=False, dropna=False)
    n = g.n.sum()
    var = g["var"].mean()  # within-block variance of one replicate, pooled (equal block sizes)
    out = pd.DataFrame(dict(value=g["mean"].mean(), var=var, se=np.sqrt(var / n), sec_parallel=g.seconds.sum() / n,
                            evals=g.evals.sum() / n, solves=g.solves.sum(),
                            spread=g["var"].max() / g["var"].median()))
    return out.reset_index()


def speedup(df, base):
    """(n,) (var x sec) of iid at the row's (dim, family, rho, quantity) over the row's own."""
    idx = pd.MultiIndex.from_frame(df[["dim", "family", "rho", "quantity"]])
    return (base["var"] * base.sec).reindex(idx).to_numpy() / (df["var"] * df.sec).to_numpy()


def sweep_table(t, kinds, keys, labels):
    """Report one row per setting (keys): evaluations and microseconds per replicate (median over models),
    speed-up per quantity kind (median over models, lowest model in brackets), largest spread."""
    report("| " + " | ".join(labels) + " | evaluations | us | " + " | ".join(kinds) + " | spread |")
    report("|" + "---|" * (len(labels) + 3 + len(kinds)))
    for key, dc in t.groupby(keys, sort=True):
        per_model = dc.groupby(["family", "rho", "kind"]).speed.median().unstack("kind")
        e = dc[dc.quantity == "E"]
        cells = [f"{per_model[kd].median():.3g} [{per_model[kd].min():.2g}]" if kd in per_model else "-" for kd in kinds]
        report("| " + " | ".join(f"{v:g}" if isinstance(v, float | int) else str(v) for v in key)
               + f" | {e.evals.median():.0f} | {1e6 * e.sec.median():.0f} | "
               + " | ".join(cells) + f" | {dc.spread.max():.1f} |")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--blocks", type=int, default=N_BLOCKS, help="blocks of BLOCK replicates per sampling method")
    ap.add_argument("--workers", type=int, default=default_workers())
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    df, wall = run(args.blocks, args.workers)
    df.to_parquet(OUT / "blocks.parquet", index=False)
    t0 = time.perf_counter()
    tm = timing(df, BLOCK)
    t_serial = time.perf_counter() - t0
    tm.to_parquet(OUT / "timing.parquet", index=False)
    refs, exact_E = references(), exact_2d()

    keys = ["dim", "family", "rho", "method", "quantity"]
    c = pooled(df[df.study == "compare"], keys).merge(
        tm[tm.study == "compare"][["dim", "family", "rho", "method", "sec"]], on=["dim", "family", "rho", "method"])
    base = c[c.method == "iid"].set_index(["dim", "family", "rho", "quantity"])
    c["speed"] = speedup(c, base)

    def ref(r):
        if r.quantity == "E":
            return (exact_E[r.family, r.rho], 0.0) if r.dim == 2 else (np.nan, np.nan)
        return refs[r.dim, r.family, r.rho, r.quantity]

    rv = np.array([ref(r) for r in c.itertuples()])
    c["dev"] = (c.value - rv[:, 0]) / np.hypot(c.se, rv[:, 1])
    c["kind"] = w_kind(c)
    meths = list(METHODS)
    nt = tune_blocks(args.blocks)

    report("# PJM 5-bus: sampled radii along rotated grids against iid sampling and the walk (2-D, 3-D)\n")
    report("## How to read this\n")
    report(f"- A **replicate** is one rotated grid of directions. Sampling methods (latent chi, latent Burr, rays "
           f"Burr): {N_DIR[2]} equispaced directions with {N_SR[2]} radii each in 2-D, the {N_DIR[3]}-point degree-9 grid "
           f"(icosahedron and dodecahedron) with {N_SR[3]} radii each in 3-D, unless stated. The walk: {GRID[2]} directions (2-D) or the "
           f"{GRID[3]}-point icosahedron (3-D). iid: {GRID[2]} (2-D) or {GRID[3]} (3-D) independent samples. Each "
           "replicate gives an estimate of E and of every sensitivity; the final estimate is the mean over replicates.")
    report("- An **evaluation** is one point where the density, the scores and the price are computed; a sampling "
           "replicate has directions x radii of them.")
    report("- **Speed-up over iid** is how many times faster than iid sampling a method reaches the same standard "
           "error: iid's (variance of one replicate x seconds per replicate) divided by the method's. Higher is "
           "faster; 1 is the same as iid; 10 reaches iid's standard error in a tenth of the time. Seconds exclude "
           "OPF solves and are timed serially, one process, on a map that already holds the cells.")
    report("- For the t models iid's own variance comes mostly from a few rare far-out samples (its spread below is "
           "in the hundreds or thousands), so speed-ups over iid there are known only roughly; comparisons between "
           "the other methods on the same model are not affected.")
    report("- **dev** is (estimate - reference) / standard error, the reference exact in 2-D and a spherical-radial "
           "quadrature with its own standard error in 3-D. With honest standard errors the largest |dev| over the "
           "5-7 quantities of a model is mostly below 3.")
    report(f"- **spread** is the largest over the median of the block variances ({args.blocks} blocks of {BLOCK} "
           "replicates): about 1.3 when the variance estimate is reliable, far larger when rare samples dominate it.")
    report("- Units: E in $/MWh; bias sensitivities in $/MWh per MW; log s, rho and nu sensitivities in $/MWh per "
           "unit. Bias rows are the median over the uncertain buses.\n")
    report(f"Settings: Burr tail {LATENT_TAIL:g} in latent space and {RAYS_TAIL:g} along the rays, scale sqrt(k); "
           f"the walk is experiments/pjm5_rays.py's volume form ({N_RAD} nodes per stretch, truncation TOL = {TOL:g}), "
           f"{max(1, args.blocks // 8)} blocks. {args.workers} workers, wall time {wall:.1f} s; serial timing "
           f"{t_serial:.1f} s.\n")

    report("## Cost per replicate\n")
    report("Microseconds per replicate (OPF solves excluded), with evaluations per replicate in brackets; median over "
           "the correlations. OPF solves, summed over each worker's map: "
           + ", ".join(f"{m} {int(c[(c.method == m) & (c.quantity == 'E')].solves.sum())}" for m in meths) + ".\n")
    report("| dim | family | " + " | ".join(meths) + " |")
    report("|---|---|" + "---|" * len(meths))
    e = c[c.quantity == "E"]
    for (dim, fam), ef in e.groupby(["dim", "family"], sort=False):
        cells = [f"{1e6 * ef[ef.method == m].sec.median():.0f} ({ef[ef.method == m].evals.median():.0f})" for m in meths]
        report(f"| {dim}-D | {fam} | " + " | ".join(cells) + " |")

    report("\n## Speed-up over iid\n")
    for dim in DIMS:
        report(f"### {dim}-D\n")
        report("| family | rho | quantity | " + " | ".join(meths[1:]) + " |")
        report("|---|---|---|" + "---|" * (len(meths) - 1))
        d = c[c.dim == dim]
        for (fam, rho, kind), dk in d.groupby(["family", "rho", "kind"], sort=False):
            cells = [f"{dk[dk.method == m].speed.median():.3g}" for m in meths[1:]]
            report(f"| {fam} | {rho:g} | {kind} | " + " | ".join(cells) + " |")
        report()

    report("## Agreement with the reference, and stability\n")
    report("Per model and method: the largest |dev| over the quantities (with E in 2-D), and the largest spread.\n")
    report("| model | family | rho | " + " | ".join(f"{m} dev, spread" for m in meths) + " |")
    report("|---|---|---|" + "---|" * len(meths))
    for (dim, fam, rho), dm in c.groupby(["dim", "family", "rho"], sort=False):
        cells = [f"{dm[dm.method == m].dev.abs().max():.1f}, {dm[dm.method == m].spread.max():.1f}" for m in meths]
        report(f"| {dim}-D | {fam} | {rho:g} | " + " | ".join(cells) + " |")

    report("\n## Estimates\n")
    report("Latent Burr against the reference (2-D exact, 3-D spherical-radial with its se).\n")
    report("| model | family | rho | quantity | latent Burr | reference | dev |")
    report("|---|---|---|---|---|---|---|")
    lb = c[c.method == "latent Burr"].reset_index(drop=True)
    for r, (v, s) in zip(lb.itertuples(), rv[(c.method == "latent Burr").to_numpy()]):
        rtxt = "-" if np.isnan(v) else f"{v:+.5f}" + (f" ± {s:.5f}" if s else "")
        report(f"| {r.dim}-D | {r.family} | {r.rho:g} | {r.quantity} | {r.value:+.5f} ± {r.se:.5f} | {rtxt} | "
               f"{r.dev:+.1f} |")

    tk = ["dim", "family", "rho", "method", "scale", "tail", "n_rad", "n_dir", "grid"]
    sweeps = {}
    for study in ("design", "tune"):
        t = pooled(df[df.study == study], tk + ["quantity"]).merge(tm[tm.study == study][tk + ["sec"]], on=tk)
        t["speed"], t["kind"] = speedup(t, base), w_kind(t)
        sweeps[study] = t
    kinds = list(dict.fromkeys(c.kind))
    report("\n## Directions per grid and radii per direction (latent Burr)\n")
    report(f"{nt} blocks of {BLOCK} replicates per setting and model. Grid 'rotated': one fixed grid under a random "
           "rotation (2-D equispaced angles; 3-D octahedron 6, icosahedron 12, dodecahedron 20, and both of the last "
           "weighted to be exact to degree 9, 32). Grid 'stratified': one independent uniform direction in each of "
           "that many equal-area pieces of the circle or sphere. Evaluations per replicate = directions x radii. "
           "Speed-up over iid: median over the models, with the lowest model in brackets; spread: the largest over "
           "models and quantities.\n")
    for dim in DIMS:
        report(f"### {dim}-D\n")
        sweep_table(sweeps["design"][sweeps["design"].dim == dim], kinds, ["grid", "n_dir", "n_rad"],
                    ["grid", "directions", "radii"])
        report()
    report(f"## Radius law scale and tail (latent Burr, 3-D, {N_DIR[3]} directions, {N_SR[3]} radii)\n")
    sweep_table(sweeps["tune"], kinds, ["scale", "tail"], ["scale / sqrt(k)", "tail"])

    report(f"\nSeed {SEED}; block b of method j for model m in dimension k uses default_rng([{SEED}, k, m, j, b]) "
           "(tuning sweep j = 100 + setting, design sweep j = 200 + setting).")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
