"""Smoke test of cached price-region sampling on the PGLib IEEE 118-bus case (start of the k-scaling study).

k = K loads, chosen uniformly at random (seed SEED) among the buses with forecast load > 0, get independent
Gaussian errors with sd SD_FRAC of the bus load (MW); all other loads stay at the forecast (the case's Pd).
N samples; each sample's LMPs come from the first cached price region {xi : A xi <= b} containing it
(A = G P, b = h - G Pd for the region G l <= h of lmpsens.dcopf.Network.region, P (118, k) the bus
selection), else one OPF solve that returns its region, as experiments/pjm5_compare.py does.

Reports regions visited, OPF solves, time per region solve (Network.region: solve + basis), time per plain
warm-started solve for comparison, time per sample of the cache look-up, and the distance in sd from the
forecast to the nearest facet of its region (slack / ||G_i diag(sd)||, Network indices: 0-based gen / flow).
Serial timings.

Writes results/case118_smoke/:
  samples.npz  x (N, k) MW errors, region (N,) index of the cached region holding each sample, buses (k,)
               MATPOWER numbers, lmp (R, 118) $/MWh per cached region, seed
  summary.md

Run:  uv run python experiments/case118_smoke.py [--k 4] [--n 10000]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time
from pathlib import Path

import numpy as np

from lmpsens.matpower import PGLIB_TAG, pglib_case

OUT = Path(__file__).resolve().parents[1] / "results" / "case118_smoke"
SEED = 20261112
SD_FRAC = 0.10
TOL = 1e-7


class RegionCache:
    """Region index of error samples x (n, k) from cached price regions; one Network.region solve per new region."""

    def __init__(self, net, forecast, P):
        self.net, self.forecast, self.P = net, forecast, P
        self.A, self.b, self.lmp, self.solves, self.fallback, self.t_solve = [], [], [], 0, 0, []

    def locate(self, x):
        """(n,) index of the first cached region containing each sample, -1 where none does."""
        out = np.full(len(x), -1)
        for r, (A, b) in enumerate(zip(self.A, self.b)):
            idx = np.flatnonzero(out < 0)
            if len(idx) == 0:
                break
            out[idx[(x[idx] @ A.T <= b + TOL).all(1)]] = r
        return out

    def __call__(self, x):
        out = self.locate(x)
        while (out < 0).any():
            i = np.flatnonzero(out < 0)[0]
            load = self.forecast + self.P @ x[i]
            t0 = time.perf_counter()
            pr = self.net.region(load)
            self.t_solve.append(time.perf_counter() - t0)
            self.solves += 1
            A, b = pr.G @ self.P, pr.h - pr.G @ self.forecast
            if not (x[i] @ A.T <= b + TOL).all():
                raise RuntimeError("sample outside the region of its own basis")
            self.A.append(A), self.b.append(b), self.lmp.append(pr.lmp)
            miss = out < 0
            out[miss] = self.locate(x[miss])
        return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--n", type=int, default=10_000)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    case, net = pglib_case()
    pd0 = case.pd
    rng = np.random.default_rng(SEED)
    loaded = np.flatnonzero(pd0 > 0)
    buses = np.sort(rng.choice(loaded, size=args.k, replace=False))
    P = np.zeros((net.n_bus, args.k))
    P[buses, np.arange(args.k)] = 1.0
    sd = SD_FRAC * pd0[buses]

    t0 = time.perf_counter()
    x = rng.normal(size=(args.n, args.k)) * sd
    cache = RegionCache(net, pd0, P)
    region = cache(x)
    t_total = time.perf_counter() - t0
    t_regions = sum(cache.t_solve)
    t0 = time.perf_counter()
    region_again = cache.locate(x)  # look-up alone, every region cached
    t_lookup = time.perf_counter() - t0
    assert (region_again == region).all()

    # plain warm-started solves of the first 200 samples, for comparison, and their LMPs against the cache
    m = min(200, args.n)
    t0 = time.perf_counter()
    lmp_solve = np.array([net.solve(pd0 + P @ xi).lmp for xi in x[:m]])
    t_plain = (time.perf_counter() - t0) / m
    lmp_cache = np.array(cache.lmp)[region[:m]]
    err = np.abs(lmp_solve - lmp_cache).max()

    # distance (in sd) from the forecast to each facet of its region, for these k loads and for all loaded buses
    pr = net.region(pd0)
    slack = pr.h - pr.G @ pd0
    near = {}
    for name, idx in ((f"these {args.k}", buses), (f"all {len(loaded)}", loaded)):
        nrm = np.linalg.norm(pr.G[:, idx] * (SD_FRAC * pd0[idx]), axis=1)
        d = np.where(nrm > 1e-12, slack / np.where(nrm > 1e-12, nrm, 1.0), np.inf)
        j = np.argmin(d)
        near[name] = (d[j], pr.labels[j])

    lmps = np.array(cache.lmp)
    counts = np.bincount(region, minlength=len(lmps))
    np.savez(OUT / "samples.npz", x=x, region=region, buses=case.bus_ids[buses], lmp=lmps, seed=SEED)
    L = [
        "# Cached price-region sampling, PGLib IEEE 118-bus: smoke test\n",
        f"Case: PGLib-OPF {PGLIB_TAG} pglib_opf_case118_ieee.m, linear costs (c1), forecast = case Pd "
        f"({pd0.sum():.0f} MW). k = {args.k} uncertain loads at buses {', '.join(map(str, case.bus_ids[buses]))} "
        f"(forecast {', '.join(f'{v:.0f}' for v in pd0[buses])} MW), chosen with "
        f"np.random.default_rng({SEED}).choice among the {len(loaded)} buses with load > 0; independent Gaussian "
        f"errors, sd {SD_FRAC:.0%} of each load ({', '.join(f'{v:.1f}' for v in sd)} MW), {args.n:,} samples "
        "from the same generator. Serial timings on this machine.\n",
        "| quantity | value |",
        "|---|---|",
        f"| regions visited = OPF solves | {cache.solves} |",
        f"| samples per region (largest first) | {', '.join(map(str, np.sort(counts)[::-1]))} |",
        f"| time per region solve (Network.region: LP + basis + region rows) | {1e3 * t_regions / cache.solves:.1f} ms |",
        f"| time per plain warm-started solve (Network.solve, {m} samples) | {1e3 * t_plain:.2f} ms |",
        f"| region rows per region (118-D, before projection to k) | {len(cache.b[0])} |",
        f"| time per sample, look-up alone (all regions cached) | {1e6 * t_lookup / args.n:.1f} µs |",
        f"| time per sample, whole run (sampling + look-up + region solves) | {1e6 * t_total / args.n:.1f} µs |",
        f"| max abs LMP difference, cache vs direct solve (first {m} samples, all buses) | {err:.1e} $/MWh |",
        f"| distinct LMP vectors among regions | {len(np.unique(lmps.round(6), axis=0))} |",
        f"| LMP range over regions and buses | {lmps.min():.2f} to {lmps.max():.2f} $/MWh |",
    ] + [f"| nearest facet of the forecast region, {name} loads uncertain (sd 10% each) | {d:.1f} sd "
         f"({kind} {i} {bound}) |" for name, (d, (kind, i, bound)) in near.items()]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
