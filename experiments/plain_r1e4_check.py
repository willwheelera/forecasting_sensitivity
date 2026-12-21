"""Plain inner sampling at large R on chosen theta draws of the texas2k nested run (variant 'all'), to check IS against plain.
Same theta draws as results/texas2k_nested/nested_all_T2 (zone_theta seed [case seed, 11, 4]); errors from a NEW seed
[SEED_INNER, draw] (independent of the R=1000 run's [case seed, 12, 4, i]). Saves per-sample lmp at both test buses ($/MWh) and shed (MW).
Usage: uv run python experiments/plain_r1e4_check.py --draws 33,45 --R 10000 --workers 4 [--tag plain_r1e4_check]"""
import argparse
import time

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from experiments import nested as nest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth

SEED_INNER = 20270207  # recorded seed of the check; draw d uses np.random.default_rng([SEED_INNER, d])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", required=True)
    ap.add_argument("--R", type=int, default=10000)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--tag", default="plain_r1e4_check")
    a = ap.parse_args()
    draws = np.array([int(x) for x in a.draws.split(",")])
    case, spec = "texas2k", gc.CASES["texas2k"]
    seed = spec["seed"]
    out = gc.ROOT / "results" / "texas2k_nested" / a.tag
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = gc.load_network(case)
    m, rc, ks, dirs = nest.band_setup(case, "skewt", c, zone_all)
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", seed)
    pool = opool.make_pool(gc.pool_source(case), a.workers, pilot["lines"])
    delta = pd.read_parquet(gc.ROOT / "results/texas2k_nested/nested_all_T2/delta.parquet")
    groups, vi = nest.nested_groups("all", delta.group.unique()), nest.VARIANT_IDS.index("all")
    th = zth.zone_theta(np.random.default_rng([seed, 11, vi]), m, rc, groups, 100)  # B = 100 as the R=1000 run
    ths = {k: v[draws] if hasattr(v, "shape") and v.shape[:1] == (100,) else v for k, v in th.items()}
    thr = np.quantile(pd.read_parquet(gc.ROOT / "results/texas2k_nested/nested_all_T2/samples.parquet")[["lmp_7293", "lmp_7049"]].to_numpy(), 0.9, axis=0)
    smp, t0 = [], time.perf_counter()
    try:
        # draw i of the subset uses rng [SEED_INNER, i]; i indexes `draws`, so draw d = draws[i]
        nest.nested_inner(pool, m, ths, groups, [SEED_INNER], a.R, thr, m["loaded"], cols, max(a.workers, 1), samples=smp)
    finally:
        if pool is not None:
            pool.terminate()
    d_ = np.concatenate([k[0] for k in smp])
    df = pd.DataFrame(dict(draw=np.repeat(draws[d_], a.R).astype(np.int16), sample=np.tile(np.arange(a.R), len(d_)).astype(np.int32),
                           lmp0=np.concatenate([k[1][..., 0] for k in smp]).ravel(), lmp1=np.concatenate([k[1][..., 1] for k in smp]).ravel(),
                           shed_mw=np.concatenate([k[4] for k in smp]).ravel().astype(np.float32)))
    df["shed"] = df.shed_mw > 0
    df.to_parquet(out / "samples.parquet", index=False)
    print(f"{len(draws)} draws x R {a.R} = {len(df)} solves, {time.perf_counter() - t0:.0f} s, seed {SEED_INNER}, thr {thr}", flush=True)


if __name__ == "__main__":
    main()
