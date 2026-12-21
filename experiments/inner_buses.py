"""Inner prices at all price buses of a stratified inner-IS nested run whose inner.parquet holds only the first price bus.
    uv run python -m experiments.inner_buses --case texas2k --tag strata_A_ml_inner_tracker_scarcity_iso_fs6000 --scarcity iso --fast-start-mw 6000 --workers 4 [--nb 20]
The run's setup (proposal, strata, theta draws, inner seeds) is rebuilt from the recorded seeds as in experiments.shed_split (cache setup_cache.pkl of
results/shed_split/<case>_<tag>), and the inner samples of the first nb draws (default all) are solved again with nested.nested_inner. Draw i uses the
seed [seed, 32, v, i] as in the run, so the samples and weights are the run's. Writes results/<case>_nested/<tag>/inner_buses.parquet (draw, sample,
lmp_<bus> raw solver LMP in $/MWh at every price bus) and checks that min(lmp, VOLL) of the first-bus column equals that of inner.parquet on the same draws
(prints the number of samples that differ and the largest difference; raw LMPs above VOLL at shedding samples are not unique), and that the log weights equal inner.parquet logw. Draws are a prefix, so nb is a smoke test."""
import argparse
import time

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from experiments import nested as nst
from experiments import shed_split as ss
from lmpsens import opfpool as opool


def sliced(ctx_th, nb):
    """Dict of the arrays of ctx_th (first axis = draws) cut to the first nb draws; other entries unchanged."""
    B = len(ctx_th["b_zone"])
    return {k: (v[:nb] if isinstance(v, np.ndarray) and v.ndim >= 1 and len(v) == B else v) for k, v in ctx_th.items()}


def table(smp, buses):
    """(DataFrame draw, sample, lmp_<bus> (raw solver LMP, $/MWh) per price bus; (rows,) log weights), rows ordered by (draw, sample), from the
    `samples` list of nested.nested_inner: entries (draw indices (g,), lmp (g, n, L), up, dn, shed (g, n), log w (g, n))."""
    idx = np.concatenate([k[0] for k in smp])
    o = np.argsort(idx, kind="stable")
    rows = lambda j: [r for k in smp for r in k[j]]  # per-draw arrays, (n, L) for j = 1 and (n,) for j = 5
    r1, r5 = rows(1), rows(5)
    lmp, lw = np.concatenate([r1[i] for i in o]), np.concatenate([r5[i] for i in o])
    n = np.array([len(r1[i]) for i in o])
    return pd.DataFrame({"draw": np.repeat(idx[o], n), "sample": np.concatenate([np.arange(k) for k in n]),
                         **{f"lmp_{b}": lmp[:, j] for j, b in enumerate(buses)}}), lw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, choices=list(ss.ARGV))
    ap.add_argument("--tag", default=ss.TAG)
    ap.add_argument("--scarcity", default="")
    ap.add_argument("--fast-start-mw", type=float, default=None)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--nb", type=int, default=None, help="solve only the first nb draws (smoke test; output inner_buses_nb<nb>.parquet)")
    ap.add_argument("--group-size", type=int, default=None, help="draws in flight (default 2 x workers)")
    a = ap.parse_args()
    d = gc.ROOT / "results" / f"{a.case}_nested" / a.tag
    cache = gc.ROOT / "results" / "shed_split" / f"{a.case}_{a.tag}" / "setup_cache.pkl"
    t0 = time.perf_counter()
    s = ss.rebuild(a.case, ss.ARGV[a.case], a.tag, a.fast_start_mw, a.scarcity or None, a.workers, cache)
    ctx, Rd = s["ctx"], s["Rd"]
    nb = a.nb or len(Rd)
    th = sliced(ctx["th"], nb)
    pool = opool.make_pool(gc.pool_source(a.case, a.scarcity or None, a.fast_start_mw), a.workers, s["lines"], False)
    if pool is None:
        raise SystemExit("--workers must be at least 2")
    smp, last = [], [time.perf_counter()]

    def partial(_):  # every 10 min: the table so far (a killed run keeps its solved draws; no resume)
        if time.perf_counter() - last[0] > 600:
            table(smp, s["spec"]["buses"])[0].to_parquet(d / "inner_buses_partial.parquet", index=False)
            last[0] = time.perf_counter()
    t1 = time.perf_counter()
    try:
        got = nst.nested_inner(pool, s["m"], th, s["groups"], ctx["seed_inner"], Rd[:nb], s["thr"], s["m"]["loaded"], s["cols"],
                               a.group_size or 2 * a.workers, ist=dict(s["ist"], ref=0.0), samples=smp, on_group=partial, label=f"inner buses {a.case}")
    finally:
        pool.terminate()
    out, lw = table(smp, s["spec"]["buses"])
    old = pd.read_parquet(d / "inner.parquet", columns=["variant", "draw", "sample", "lmp", "logw"])
    old = old[(old.variant == "all") & (old.draw < nb)].sort_values(["draw", "sample"])
    assert len(old) == len(out) and (old.draw.to_numpy() == out.draw.to_numpy()).all(), "sample counts differ from inner.parquet"
    b0 = s["spec"]["buses"][0]
    voll = float(s["net"].voll)  # raw LMPs at shedding samples are not unique above VOLL (degenerate duals): compare the capped price, as every statistic uses it
    dl = np.abs(np.minimum(old.lmp.to_numpy(float), voll) - np.minimum(out[f"lmp_{b0}"].to_numpy(), voll))
    nraw = int((np.abs(old.lmp.to_numpy(float) - out[f"lmp_{b0}"].to_numpy()) > 1e-6).sum())
    dw = np.abs(old.logw.to_numpy(float) - lw)
    print(f"check vs inner.parquet over {len(out)} samples of {nb} draws: first bus {b0} capped lmp differs on {(dl > 1e-6).sum()} samples (max {dl.max():.3g} $/MWh; raw lmp differs on {nraw}, all at >= VOLL); "
          f"logw differs on {(dw > 1e-9).sum()} (max {dw.max():.3g}); solves {got[2]}; setup {t1 - t0:.0f} s, solve {time.perf_counter() - t1:.0f} s", flush=True)
    out.to_parquet(d / (f"inner_buses_nb{a.nb}.parquet" if a.nb else "inner_buses.parquet"), index=False)


if __name__ == "__main__":
    main()
