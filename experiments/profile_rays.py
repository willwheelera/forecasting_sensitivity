"""Benchmark and profile of the ray method on the PJM 5-bus 3-D case: the full flow in about a second.

One model per family (Gaussian and t4 copula at rho = RHO, t4 elliptical), each run through
direction_grids -> ray_stop -> ray_terms (walk, OPF solves, volume and flux terms) as in
experiments/pjm5_rays.py, in three passes on one shared RayMap:
  cold     empty map, so the OPF solves are included (the start of any run)
  warm     the same map with new directions (the steady state of a long run: few new solves)
  profile  a warm pass under cProfile, written to results/profile_rays/rays.prof
Stage times are wall-clock (perf_counter) from the first two passes, outside the profiler.
The warm cost per ray times the number of rays estimates a long run on one core. BLAS is limited to
one thread, as in the workers of experiments/pjm5_rays.py, whose settings (GRID, TOL, PRICE_SPAN, N_RAD) are used.

View the profile:  uv run --with snakeviz snakeviz results/profile_rays/rays.prof
Sampling profiler, low overhead, no install:  uv run --with pyinstrument pyinstrument experiments/profile_rays.py

Writes results/profile_rays/summary.md and rays.prof.

Run:  uv run python experiments/profile_rays.py [--n-rot 128] [--dim 3]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # before numpy loads, to match the workers

import argparse
import cProfile
import io
import pstats
import time
from pathlib import Path

import numpy as np

from experiments.pjm5_flux import models, setup, tangents
from experiments.pjm5_models import FORECAST, PRICE_BUS
from experiments.pjm5_rays import GRID, N_RAD, PRICE_SPAN, TOL
from experiments import pjm5_models as pm
from lmpsens.regions import RayMap, direction_grids, ray_stop, ray_terms

OUT = Path(__file__).resolve().parents[1] / "results" / "profile_rays"
SEED = 20261102
RHO = 0.5  # for the Gaussian and copula models; the elliptical model has rho = 0 only


def pick(dim, std):
    """One model per family: Gaussian rho RHO, t4 copula rho RHO, t4 elliptical."""
    return [m for m in models(dim, std) if m[1] == RHO or "elliptical" in m[0]]


def run(rmap, dim, std, n_rot, rng):
    """One pass over the picked models; per model the stage times (s), rays, new solves and crossings."""
    rows = []
    for fam, rho, build, th0, names, _ in pick(dim, std):
        dist, tan = build(th0), tangents(dim, std, th0)
        weights = np.r_[std, np.ones(len(th0) - dim)]
        solves, solve_s = rmap.solves, rmap.solve_s
        t0 = time.perf_counter()
        u = direction_grids(dim, GRID[dim], n_rot, rng).reshape(-1, dim)
        t1 = time.perf_counter()
        r_stop = ray_stop(dist, tan, u, TOL, PRICE_SPAN, weights)
        t2 = time.perf_counter()
        _, _, n_cross = ray_terms(rmap, PRICE_BUS, dist, tan, u, r_stop, N_RAD)
        t3 = time.perf_counter()
        rows.append(dict(model=f"{fam} rho {rho:g}", rays=len(u), solves=rmap.solves - solves,
                         solve=rmap.solve_s - solve_s, grids=t1 - t0, stop=t2 - t1, terms=t3 - t2 - (rmap.solve_s - solve_s),
                         total=t3 - t0, crossings=n_cross.mean()))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-rot", type=int, default=128, help="rotated grids per model")
    ap.add_argument("--dim", type=int, default=3, choices=(2, 3))
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    P, std, _ = setup(args.dim)
    rmap = RayMap(pm.network(), FORECAST, P)

    passes = {"cold": run(rmap, args.dim, std, args.n_rot, rng), "warm": run(rmap, args.dim, std, args.n_rot, rng)}
    prof = cProfile.Profile()
    prof.enable()
    run(rmap, args.dim, std, args.n_rot, rng)
    prof.disable()
    prof.dump_stats(OUT / "rays.prof")

    lines = [f"# Ray method benchmark: PJM 5-bus {args.dim}-D, {args.n_rot} rotations x {GRID[args.dim]} directions "
             "per model\n",
             "Wall-clock seconds per stage (perf_counter, no profiler). 'terms' is ray_terms without its OPF solves "
             "(walk, volume and flux terms); 'solve' is the OPF solves. 'us/ray' is total / rays.\n",
             "| pass | model | rays | new solves | crossings per ray | grids | stop | terms | solve | total | us/ray |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, rows in passes.items():
        for r in rows:
            lines.append(f"| {name} | {r['model']} | {r['rays']} | {r['solves']} | {r['crossings']:.2f} | "
                         f"{r['grids']:.3f} | {r['stop']:.3f} | {r['terms']:.3f} | {r['solve']:.3f} | "
                         f"{r['total']:.3f} | {1e6 * r['total'] / r['rays']:.0f} |")
    tot = {k: sum(r["total"] for r in v) for k, v in passes.items()}
    rays = sum(r["rays"] for r in passes["warm"])
    us = 1e6 * tot["warm"] / rays
    n_solves = sum(r["solves"] for r in passes["cold"])
    lines += ["", f"Totals: cold {tot['cold']:.2f} s ({n_solves} solves, "
                  f"{sum(r['solve'] for r in passes['cold']):.2f} s of them), warm {tot['warm']:.2f} s.",
              f"Warm cost {us:.0f} us per ray, averaged over the three models: "
              f"1e5 rays take about {1e5 * us * 1e-6:.0f} s once the map is built.", ""]

    s = io.StringIO()
    pstats.Stats(prof, stream=s).strip_dirs().sort_stats("tottime").print_stats(15)
    top = s.getvalue()
    lines += ["## Profile of a warm pass, top 15 functions by own time\n", "```",
              top[top.index("ncalls"):].rstrip(), "```", "", f"Seed {SEED}."]
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
