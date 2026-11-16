"""Sensitivity of E[LMP_B] by walking rays from the forecast, PJM 5-bus 2-D and 3-D.

The errors are written xi = r L u (L L^T = cov of the model, u a unit direction). Each ray is
walked outward through the price regions (lmpsens.regions.RayMap): the region at a point is
looked up among those found so far and the OPF is solved only when none contains it, so the map,
shared by all error models, is built only where rays go. Each ray stops at the radius beyond which
it could add at most TOL = EPS / 10 to E or to any sensitivity (lmpsens.regions.ray_stop, with
price differences bounded by PRICE_SPAN), EPS the target standard error, so truncation stays well below it.

Along a ray the price is constant between crossings, so both forms of dE/dtheta are computed
from the same walk (lmpsens.regions.ray_terms):
  volume  sum over segments of (lam - lam_0) int p [1, score] r^(k-1) dr, all parameters
  flux    sum over crossings of (price jump) p (v . n) r^(k-1) / (n . L u), all parameters, with v
          the velocity field of the model's latent map (lmpsens.distributions.velocity)
Directions (lmpsens.regions.direction_grids): N_ROT independent random rotations of a small
equal-weight grid, GRID[2] equispaced angles in 2-D and the GRID[3]-point icosahedron in 3-D.
Each rotated grid's mean is one unbiased sample; estimates are the mean over the N_ROT samples,
with standard error sigma / sqrt(N_ROT) from their standard deviation sigma; (sigma / EPS)^2 is the
number of rotations that would give standard error EPS.

Parallel: each model's rotations are split into batches of BATCH, run in worker processes
(concurrent.futures, one BLAS and one Gurobi thread each). Batch b of model m in dimension k draws
its directions from default_rng([SEED, k, m, b]), so results do not depend on the number of workers.
Each worker keeps its own map, so a region reached by several workers is solved by each.

Convergence: the estimate and its standard error (sigma / sqrt(n), and a bootstrap with N_BOOT
resamples) from the first n rotations, n = 8, 16, ..., N_ROT, against the reference.

Reference values from results/pjm5_flux (run experiments/pjm5_flux.py first): 2-D exact region
integrals; 3-D spherical-radial integration over the explored map.

Parameters and models as in experiments/pjm5_flux.py.

Writes results/pjm5_rays/:
  reps.parquet           one row per (dim, family, rho, rotation, quantity, method): grid mean
  sensitivities.parquet  one row per (dim, family, rho, quantity, method): value, se, n_dirs, and
                         n_rot_eps, the rotations for se EPS (bias per sd of its load)
  convergence.parquet    one row per (dim, family, rho, quantity, method, n): value, se_sigma, se_boot
                         from the first n rotations, and the reference value and se
  models.parquet         one row per (dim, family, rho): solves (summed over batches), crossings per
                         ray, truncation radius quantiles (in sd units of the model), compute seconds
  summary.md

Run:  uv run python experiments/pjm5_rays.py [--n-rot 64] [--workers N]
"""

import argparse
import multiprocessing
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import default_workers
from experiments.pjm5_flux import models, setup, tangents
from experiments import pjm5_models as pm
from experiments.pjm5_models import FORECAST, PRICE_BUS
from lmpsens.estimators import bootstrap_se
from lmpsens.regions import RayMap, direction_grids, ray_stop, ray_terms

OUT = pm.results_dir("pjm5_rays")
REF = pm.results_dir("pjm5_flux")
SEED = 20261102
DIMS = (2, 3)
GRID = {2: 8, 3: 12}  # directions per rotated grid
N_ROT = 64  # rotations per model (default of --n-rot)
BATCH = 16  # rotations per parallel batch
N_BOOT = 1000
EPS = 1e-2  # $/MWh: target standard error of E and of each sensitivity (bias per sd)
TOL = EPS / 10  # $/MWh: bound on what all rays together leave out beyond their stopping radii
N_RAD = 8  # Gauss-Legendre nodes per segment: 3-D grid means within 4e-4 sd of 16 nodes, at half the cost
PRICE_SPAN = 2000.0  # $/MWh: LMPs lie in [-spill cost, VOLL] = [-1000, 1000], so this bounds |lam - lam_0|

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def w_kind(df):
    """Parameter kind per row: 'bias' for any bias_X, else the quantity."""
    return np.where(df.quantity.str.startswith("bias"), "bias", df.quantity)


def exact_2d():
    """{(family, rho): E} from the exact region probabilities of results/pjm5_flux."""
    m = pd.read_parquet(REF / "masses.parquet")  # signed masses, overlaps included
    return {k: (g.prob * g.lmp_B).sum() for k, g in m.groupby(["family", "rho"])}


def references():
    """{(dim, family, rho, param): (value, se)}: 2-D exact, 3-D spherical-radial (results/pjm5_flux)."""
    ref = pd.read_parquet(REF / "sensitivities.parquet")
    ref = ref[((ref.dim == 2) & (ref.method == "exact")) | ((ref.dim == 3) & (ref.method == "rays"))]
    return {(r.dim, r.family, r.rho, r.param): (r.value, r.se) for r in ref.itertuples()}


def convergence(reps, refs, rng, n_rot):
    """Estimate, sigma / sqrt(n) and bootstrap se from the first n grid means, n = 8, 16, ..., n_rot."""
    keys = ["dim", "family", "rho", "quantity", "method"]
    v = reps[reps.quantity != "E"].set_index(keys + ["rotation"]).value.unstack("rotation").sort_index(axis=1)
    ref = np.array([refs[dim, fam, rho, q] for dim, fam, rho, q, _ in v.index])  # (groups, 2): value, se
    V, frames = v.to_numpy(), []
    for n in 8 * 2 ** np.arange(int(np.log2(n_rot / 8)) + 1):
        frames.append(v.index.to_frame(index=False).assign(
            n=n, value=V[:, :n].mean(1), se_sigma=V[:, :n].std(1, ddof=1) / np.sqrt(n),
            se_boot=bootstrap_se(V[:, :n].T, rng, N_BOOT), ref=ref[:, 0], ref_se=ref[:, 1]))
    return pd.concat(frames, ignore_index=True)


_net, _maps = None, {}  # per worker process: one network, and per dimension one map shared by its batches


def batch(dim, m, b, n_rot):
    """Batch b of model m (index into models()) in dim-D: n_rot rotated grids with directions from
    default_rng([SEED, dim, m, b]). Returns the grid means of the volume (n_rot, 1+P) and flux (n_rot, P)
    terms, per-ray crossings and truncation radii (n_rot * GRID[dim],), the solves this batch added to
    its worker's map, the bases in that map, and the batch's wall time (s)."""
    global _net
    t0 = time.perf_counter()
    P, std, _ = setup(dim)
    if _net is None:
        _net = pm.network()
    rmap = _maps.setdefault(dim, RayMap(_net, FORECAST, P))
    fam, rho, build, th0, names, _ = models(dim, std)[m]
    dist, tan = build(th0), tangents(dim, std, th0)
    weights = np.r_[std, np.ones(len(th0) - dim)]  # truncation measured per sd of bias
    before = rmap.solves
    u = direction_grids(dim, GRID[dim], n_rot, np.random.default_rng([SEED, dim, m, b])).reshape(-1, dim)
    r_stops = ray_stop(dist, tan, u, TOL, PRICE_SPAN, weights)
    vol, fl, n_cross = ray_terms(rmap, PRICE_BUS, dist, tan, u, r_stops, N_RAD)
    return dict(vol=vol.reshape(n_rot, GRID[dim], -1).mean(1), fl=fl.reshape(n_rot, GRID[dim], -1).mean(1),
                n_cross=n_cross, r_stops=r_stops, solves=rmap.solves - before,
                bases={c.basis for c in rmap.cells}, seconds=time.perf_counter() - t0)


def run_batches(n_rot, workers):
    """{(dim, m): [batch results in order]} for all models, and the wall time (s)."""
    tasks = [(dim, m, b) for dim in DIMS for m in range(len(models(dim, setup(dim)[1])))
             for b in range(n_rot // BATCH)]
    tasks.sort(key=lambda t: models(t[0], setup(t[0])[1])[t[1]][0] == "Gaussian")  # slow families first
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # small arrays: one BLAS thread per worker
    t0 = time.perf_counter()
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        res = list(ex.map(batch, *zip(*tasks), [BATCH] * len(tasks)))
    out = {}
    for (dim, m, b), r in sorted(zip(tasks, res), key=lambda x: x[0]):
        out.setdefault((dim, m), []).append(r)
    return out, time.perf_counter() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-rot", type=int, default=N_ROT, help=f"rotations per model, a multiple of {BATCH}")
    ap.add_argument("--workers", type=int, default=default_workers())
    args = ap.parse_args()
    n_rot = args.n_rot
    if n_rot % BATCH:
        ap.error(f"--n-rot must be a multiple of {BATCH}")
    OUT.mkdir(parents=True, exist_ok=True)
    results, wall = run_batches(n_rot, args.workers)
    rep_frames, model_rows, bases, weight = [], [], {d: set() for d in DIMS}, {}

    for dim in DIMS:
        P, std, buses = setup(dim)
        weight.update({(dim, f"bias_{n}"): s for n, s in zip(buses, std)})
        for m, (fam, rho, build, th0, names, _) in enumerate(models(dim, std)):
            tag = dict(dim=dim, family=fam, rho=rho)
            rs = results[dim, m]
            vol, fl = np.vstack([r["vol"] for r in rs]), np.vstack([r["fl"] for r in rs])
            n_cross, r_stops = np.concatenate([r["n_cross"] for r in rs]), np.concatenate([r["r_stops"] for r in rs])
            for r in rs:
                bases[dim] |= r["bases"]
            quantity = ["E"] + names + names  # columns of [vol, fl]
            method = ["volume"] * (1 + len(names)) + ["flux"] * len(names)
            rep_frames.append(pd.DataFrame(dict(**tag, rotation=np.repeat(np.arange(n_rot), len(quantity)),
                                                quantity=np.tile(quantity, n_rot), method=np.tile(method, n_rot),
                                                value=np.column_stack([vol, fl]).ravel())))
            model_rows.append(dict(**tag, solves=sum(r["solves"] for r in rs), n_dirs=len(n_cross),
                                   crossings_mean=n_cross.mean(), crossings_max=n_cross.max(),
                                   r_stop_median=np.median(r_stops), r_stop_max=r_stops.max(),
                                   seconds=sum(r["seconds"] for r in rs)))

    reps = pd.concat(rep_frames, ignore_index=True)
    reps.to_parquet(OUT / "reps.parquet", index=False)
    g = reps.groupby(["dim", "family", "rho", "quantity", "method"], sort=False).value
    sens = pd.DataFrame(dict(value=g.mean(), se=g.std(ddof=1) / np.sqrt(n_rot))).reset_index()
    sens["n_dirs"] = sens.dim.map({d: n_rot * m for d, m in GRID.items()})
    w = np.array([weight.get((d, q), 1.0) for d, q in zip(sens.dim, sens.quantity)])
    sens["n_rot_eps"] = np.ceil((sens.se * np.sqrt(n_rot) * w / EPS) ** 2).astype(int)
    sens.to_parquet(OUT / "sensitivities.parquet", index=False)
    mod = pd.DataFrame(model_rows)
    mod.to_parquet(OUT / "models.parquet", index=False)
    conv = convergence(reps, references(), np.random.default_rng(SEED + 1), n_rot)
    conv.to_parquet(OUT / "convergence.parquet", index=False)

    # ---- summary
    ref = pd.read_parquet(REF / "sensitivities.parquet")
    exact_E = exact_2d()
    report("# PJM 5-bus: sensitivity of E[LMP_B] by walking rays from the forecast (2-D, 3-D)\n")
    report("Rays from the forecast in the whitened coordinates of each model; the OPF is solved only when a ray "
           "enters a region not found before, and one map is shared by all models. Each ray stops where it could "
           f"add at most TOL = {TOL:g} $/MWh (a tenth of the target standard error EPS = {EPS:g}) to E or to a "
           f"sensitivity (bias per sd) beyond, with |price difference| <= "
           f"{PRICE_SPAN:g}. Directions: {n_rot} random rotations of {GRID[2]} equispaced angles (2-D) or of the "
           f"{GRID[3]}-point icosahedron (3-D). ± is one standard error, sigma / sqrt({n_rot}) over the rotated "
           "grids. Units: $/MWh per MW (bias), "
           "per unit log s, rho, nu.\n")
    flux_solves = pd.read_parquet(REF / "regions.parquet").groupby("dim").region.nunique()  # one solve per region
    report("## OPF solves and time\n")
    report(f"Batches of {BATCH} rotations on {args.workers} worker processes: wall time {wall:.1f} s, batches "
           f"{mod.seconds.sum():.1f} s in total (including each worker's first solves). Each worker keeps its own "
           "map, so 'solves' (summed over a model's batches) counts a region once per worker that reached it. "
           "Distinct regions over all workers: " + ", ".join(f"{len(bases[d])} ({d}-D)" for d in DIMS)
           + f"; the explored map of results/pjm5_flux used {flux_solves[2]} (2-D) and {flux_solves[3]} (3-D) solves for all models. "
           "Truncation radius in sd of the model (whitened radius).\n")
    report("| model | family | rho | solves | crossings per ray (mean, max) | truncation radius (median, max) | "
           "batch seconds |")
    report("|---|---|---|---|---|---|---|")
    for r in mod.itertuples():
        report(f"| {r.dim}-D | {r.family} | {r.rho:g} | {r.solves} | {r.crossings_mean:.2f}, {r.crossings_max} | "
               f"{r.r_stop_median:.1f}, {r.r_stop_max:.1f} | {r.seconds:.2f} |")

    report("\n## Expected LMP at B\n")
    report("2-D reference: exact region probabilities (results/pjm5_flux/masses.parquet).\n")
    report("| model | family | rho | E[LMP_B] rays | reference |")
    report("|---|---|---|---|---|")
    for r in sens[sens.quantity == "E"].itertuples():
        e = exact_E.get((r.family, r.rho)) if r.dim == 2 else None
        report(f"| {r.dim}-D | {r.family} | {r.rho:g} | {r.value:.5f} ± {r.se:.5f} | "
               f"{'-' if e is None else f'{e:.5f}'} |")

    report("\n## Sensitivities\n")
    report("Reference: 2-D exact (central differences of exact region integrals); 3-D spherical-radial over the "
           "explored map (results/pjm5_flux, its own ± se). 'dev' is (rays - reference) / se, with the se of the "
           "rays and, in 3-D, of the reference combined.\n")
    for dim in DIMS:
        rmeth = "exact" if dim == 2 else "rays"
        report(f"### {dim}-D\n")
        report("| family | rho | param | reference | volume | dev | flux | dev |")
        report("|---|---|---|---|---|---|---|---|")
        d = sens[(sens.dim == dim) & (sens.quantity != "E")]
        for (fam, rho, p), dq in d.groupby(["family", "rho", "quantity"], sort=False):
            m = dq.set_index("method")
            rf = ref[(ref.dim == dim) & (ref.family == fam) & (ref.rho == rho) & (ref.param == p) & (ref.method == rmeth)]
            rv, rse = rf.value.iloc[0], rf.se.iloc[0]
            cells = []
            for meth in ("volume", "flux"):
                v, se = m.value[meth], m.se[meth]
                cells += [f"{v:+.5f} ± {se:.5f}", f"{(v - rv) / np.hypot(se, rse):+.1f}"]
            rtxt = f"{rv:+.5f}" + ("" if dim == 2 else f" ± {rse:.5f}")
            report(f"| {fam} | {rho:g} | {p} | {rtxt} | " + " | ".join(cells) + " |")
        report()

    report("## Convergence with the number of rotations\n")
    report("Estimate ± standard error from the first n rotated grids: sigma / sqrt(n), and in brackets the bootstrap "
           f"se ({N_BOOT} resamples). 'dev' is (estimate - reference) / sigma-se. Selected models and parameters; "
           "all in convergence.parquet.\n")
    sizes = sorted(conv.n.unique())
    report("| model | param | method | reference | " + " | ".join(f"n = {n}" for n in sizes) + " |")
    report("|---|---|---|---|" + "---|" * len(sizes))
    pick = [(2, "Gaussian", 0.0), (2, "t4", 0.0), (3, "Gaussian", 0.0), (3, "t4", 0.0)]
    for dim, fam, rho in pick:
        c = conv[(conv.dim == dim) & (conv.family == fam) & (conv.rho == rho)
                 & conv.quantity.isin(["bias_B", "log_s", "rho", "nu"])]
        for (q, meth), g in c.groupby(["quantity", "method"], sort=False):
            if meth == "flux" and q == "log_s":
                continue  # identical to the volume form ray by ray
            cells = [f"{r.value:+.4f} ± {r.se_sigma:.4f} [{r.se_boot:.4f}], dev {(r.value - r.ref) / r.se_sigma:+.1f}"
                     for r in g.sort_values("n").itertuples()]
            report(f"| {dim}-D {fam} {rho:g} | {q} | {meth} | {g.ref.iloc[0]:+.4f} | " + " | ".join(cells) + " |")

    report("\n## Standard errors: flux against volume\n")
    report("Ratio of standard errors, flux / volume, at the same directions (median and range over models).\n")
    report("| model | param | median | min | max |")
    report("|---|---|---|---|---|")
    w = sens[sens.quantity != "E"].pivot_table(index=["dim", "family", "rho", "quantity"], columns="method",
                                               values="se", sort=False).reset_index()
    w["ratio"] = w.flux / w.volume
    w["kind"] = w_kind(w)
    for (dim, kind), dk in w.groupby(["dim", "kind"], sort=False):
        report(f"| {dim}-D | {kind} | {dk.ratio.median():.2f} | {dk.ratio.min():.2f} | {dk.ratio.max():.2f} |")

    report(f"\n## Rotations for standard error EPS = {EPS:g}\n")
    report("(sigma / EPS)^2, sigma the standard deviation of the grid means (bias per sd of its load); median and "
           "range over models.\n")
    report("| model | param | method | median | min | max |")
    report("|---|---|---|---|---|---|")
    ss = sens[sens.quantity != "E"]
    for (dim, kind, meth), dk in ss.assign(kind=w_kind(ss)).groupby(
            ["dim", "kind", "method"], sort=False):
        report(f"| {dim}-D | {kind} | {meth} | {dk.n_rot_eps.median():.0f} | {dk.n_rot_eps.min()} | {dk.n_rot_eps.max()} |")

    report(f"\nSeed {SEED}; batch b of model m in dimension k uses default_rng([{SEED}, k, m, b]).")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
