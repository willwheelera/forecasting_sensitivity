"""Throughput of the process pool against the number of workers, on pjm5_sampling's blocks.

One fixed batch of tasks (3-D comparison blocks of pjm5_sampling: every model, iid, latent Burr and
the walk) runs on pools of 1 to os.process_cpu_count() workers. Each worker first builds and warms its
own map (an initial task per worker, held for a moment so that every worker takes one), so the timed
batch measures sampling, not map building. Reports per worker count: wall time, blocks per second,
throughput relative to one worker, and the mean in-task seconds (OPF solves excluded) relative to one
worker, which shows how much each task slows when the cores are shared.

Writes results/pool_throughput/summary.md and runs.parquet (one row per worker count).

Run:  uv run python experiments/pool_throughput.py [--workers 1 2 4 ...] [--blocks 16]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # before numpy loads

import argparse
import multiprocessing
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import pjm5_sampling as ps
from experiments.pjm5_flux import models, setup

OUT = Path(__file__).resolve().parents[1] / "results" / "pool_throughput"
DIM = 3
METHODS = ("iid", "latent Burr", "walk")


def warm(_):
    """Build this worker's map: two full blocks per model and method; then hold, so each worker takes one."""
    for m in range(len(models(DIM, setup(DIM)[1]))):
        for j, name in enumerate(METHODS):
            for b in (10**7, 10**7 + 1):
                ps.block(DIM, m, j, b, ps.METHODS[name] or name, ps.BLOCK)
    time.sleep(1.0)
    return os.getpid()


def batch(n_blocks):
    """[(dim, m, j, b, cfg)]: n_blocks blocks per model and method (the walk n_blocks / 8), the walk's
    first: its blocks take ~20x longer, and queued last they would leave workers idle at the end."""
    out = []
    for j, name in reversed(list(enumerate(METHODS))):
        for m in range(len(models(DIM, setup(DIM)[1]))):
            nb = max(1, n_blocks // 8) if name == "walk" else n_blocks
            out += [(DIM, m, j, b, ps.METHODS[name] or name) for b in range(nb)]
    return out


def run(workers, todo):
    """Wall seconds for the batch on a warmed pool, and the mean in-task seconds (solves excluded)."""
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        pids = set(ex.map(warm, range(workers)))
        t0 = time.perf_counter()
        res = list(ex.map(ps.block, *zip(*todo), [ps.BLOCK] * len(todo), chunksize=1))
        wall = time.perf_counter() - t0
    return wall, np.mean([r["seconds"] for r in res]), sum(r["solves"] for r in res), len(pids)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ncpu = os.process_cpu_count()
    ap.add_argument("--workers", type=int, nargs="+", default=sorted({1, 2, 4, 6, 8, 10, 12, 14, 16, ncpu}))
    ap.add_argument("--blocks", type=int, default=64, help="blocks per model and sampling method")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    todo = batch(args.blocks)
    rows = []
    for w in args.workers:
        wall, task_s, solves, n_warm = run(w, todo)
        rows.append(dict(workers=w, warmed=n_warm, wall=wall, blocks_per_s=len(todo) / wall, task_s=task_s, solves=solves))
        print(rows[-1])
    df = pd.DataFrame(rows)
    one = df.iloc[0]
    df["throughput_rel"] = df.blocks_per_s / one.blocks_per_s
    df["task_rel"] = df.task_s / one.task_s
    df.to_parquet(OUT / "runs.parquet", index=False)

    lines = ["# Process-pool throughput against the number of workers\n",
             f"{len(todo)} blocks of {ps.BLOCK} replicates (3-D, {len(models(DIM, setup(DIM)[1]))} models; "
             f"iid and latent Burr {args.blocks} blocks each, the walk {max(1, args.blocks // 8)}), on pools whose "
             f"workers each first warmed their own map. {ncpu} logical CPUs.\n",
             f"- **Throughput**: blocks per wall-clock second, and relative to {int(one.workers)} worker(s). Ideal "
             "scaling would equal the number of workers.",
             "- **Task time**: mean seconds inside one block (OPF solves excluded), relative to the same with "
             f"{int(one.workers)} worker(s): how much each task slows when cores are shared.",
             "- Solves: OPF solves during the timed batch (cells the warm-up did not find).\n",
             "| workers | wall s | blocks per s | throughput vs 1 | task time vs 1 | solves |",
             "|---|---|---|---|---|---|"]
    for r in df.itertuples():
        lines.append(f"| {r.workers} | {r.wall:.2f} | {r.blocks_per_s:.1f} | {r.throughput_rel:.2f} | {r.task_rel:.2f} | "
                     f"{r.solves} |")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
