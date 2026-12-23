"""Submit jobs to UVM's VACC cluster from the repository root, on the login node:

    uv run python -m experiments.cluster.submit [job ...] [--dry-run]   # jobs as set in JOBS if none given

Edit the settings, then run it.  Each job is one `sbatch` of experiments/cluster/vacc.slurm
(one task on one node, filled by the module's own worker pool).  Jobs:

    test         10 min: gurobipy and Gurobi versions, a tiny LP, then experiments.joint_hours
                 --case texas2k --midday --method is at B 2 with tiny R.  Run this first.
    tx_hourly    Texas hourly battery production run (experiments.joint_hours).
    tx_hourly_resume  the same with --resume (continues draws.parquet on the cluster).
    tx_hourly_winter_resume  the winter job with --resume (continues its draws.parquet on the cluster).
    tx_hourly_winter  the same for Dec-Feb (--season winter); output tag hourly_prod_winter.
    tx_inner     Texas inner prices at every price bus (experiments.inner_buses).

Each job's input files are listed in INPUTS and checked before anything is submitted.
Slurm output goes to results/slurm/<job>-<id>.out.  Setup and rsync commands: README.md.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]

# ----------------------------------------------------------------- settings

JOBS = ["test"]            # any of test, tx_hourly, tx_hourly_resume, tx_inner; start with "test"
DRY_RUN = False            # True prints the sbatch commands instead of submitting
PARTITION = "general"
NODE_CPUS = 40             # cores per node
WALL_CAP_H = 30.0          # partition walltime cap
MEM_BUDGET_GB = 70.0       # of the 80 GB (2 GB per cpu x 40) a node gives
MARGIN = 2.0               # walltime = local estimate scaled to the workers x MARGIN

# Memory measured locally (/usr/bin/time %M, largest single process, B 2, 4 workers, Texas
# hourly path): 1.2 GB.  The job queue records up to 1.8 GB at B 20, so budget 2.5 GB per
# worker and 4 GB for the main process.
HOURLY_WORKER_GB, HOURLY_MAIN_GB = 2.5, 4.0
HOURLY_WORKERS = min(NODE_CPUS - 2, int((MEM_BUDGET_GB - HOURLY_MAIN_GB) // HOURLY_WORKER_GB))
HOURLY_B = 2000                                     # theta draws besides theta0: B + 1 rows
HOURLY_S_PER_DRAW, HOURLY_MARGIN = 34.7, 1.5        # measured on the cluster (26 workers, job 7351028: 19898 s for 573 draws)
HOURLY_OUT_WINTER = "results/joint_hours/texas2k_is_battery_hourly_prod_winter_scarcity_iso_fs12000/draws.parquet"
HOURLY_OUT = "results/joint_hours/texas2k_is_battery_hourly_prod_scarcity_iso_fs6000/draws.parquet"

# inner_buses: about 0.4 GB per worker plus 1.2 GB main (notes/job_queue.md).
INNER_WORKERS = NODE_CPUS - 2
INNER_LOCAL_H, INNER_LOCAL_WORKERS = 14.6, 4

TX_FLAGS = ["--scarcity", "iso", "--fast-start-mw", "6000"]
TX_FLAGS_WINTER = ["--scarcity", "iso", "--fast-start-mw", "12000"]  # winter calibration, notes/job_queue.md
INNER_TAG = "strata_A_ml_inner_tracker_scarcity_iso_fs6000"

# ---------------------------------------------------------------------------

SCRIPT = ROOT / "experiments" / "cluster" / "vacc.slurm"
TX_COMMON = [
    "data/Texas2k_series2025/Texas2k_series25_case1_summerpeak/Texas2k_series25_case1_summerpeak.m",
    "data/Texas2k_series2025/bus_zones.csv",
    "data/ercot_errors_inuse.parquet",
    "data/ERCOT_history/prices_2025.parquet",
    "data/ERCOT_history/wind_solar_cf_julaug2025.parquet",
    "results/ercot_params/variation.parquet",
    "results/ercot_param_table/tracking.parquet",
    "results/ercot_param_table/uncertainty.parquet",
    "results/ercot_bias_tracking/delta.parquet",
    "results/ercot_cross_tracking/corr.parquet",
    "results/tailfront_fits/zone_fits.parquet",
    "results/texas2k_buscorr_frac_s1619/adopted.parquet",
    "results/texas2k_buscorr_frac_s1619/nug_grid.parquet",
    "results/texas2k_buscorr_frac_s1619/nug_range.parquet",
    "results/texas2k_buscorr_frac_s1619/pairs.parquet",
    "results/tracker_range/tx/shifts.parquet",
    "results/tracker_range/tx/shifts_12_15.parquet",
    f"results/texas2k_nested/{INNER_TAG}/samples.parquet",
]
# inner_buses rebuilds its setup from the cache setup_cache.pkl, so it needs no raw error data.
INNER_INPUTS = [p for p in TX_COMMON if not p.startswith(("data/ercot", "data/ERCOT"))] + [
    f"results/texas2k_nested/{INNER_TAG}/delta.parquet",
    f"results/texas2k_nested/{INNER_TAG}/inner.parquet",
    f"results/shed_split/texas2k_{INNER_TAG}/setup_cache.pkl",
]
WINTER_EXTRA = ["results/tailfront_fits/zone_fits_winter.parquet", "data/ERCOT_history/wind_solar_cf_winter2025.parquet"]
INPUTS = {
    "test": TX_COMMON,
    "tx_hourly": TX_COMMON,
    "tx_hourly_resume": TX_COMMON,
    "tx_hourly_winter": TX_COMMON + WINTER_EXTRA,
    "tx_hourly_winter_resume": TX_COMMON + WINTER_EXTRA,
    "tx_inner": INNER_INPUTS,
}


def hours_to_walltime(local_h, local_workers, workers):
    """Slurm walltime 'H:MM:SS': local estimate (h) scaled by local_workers / workers, times MARGIN, capped at WALL_CAP_H."""
    h = min(local_h * local_workers / workers * MARGIN, WALL_CAP_H)
    s = int(round(h * 3600))
    return f"{s // 3600}:{s % 3600 // 60:02d}:{s % 60:02d}"


def hourly_walltime(done, s_per_draw=HOURLY_S_PER_DRAW):
    """Slurm walltime 'H:MM:SS' of tx_hourly with `done` of the HOURLY_B + 1 draws finished: remaining draws x HOURLY_S_PER_DRAW x HOURLY_MARGIN, capped at WALL_CAP_H."""
    h = min((HOURLY_B + 1 - done) * s_per_draw * HOURLY_MARGIN / 3600, WALL_CAP_H)
    s = int(round(h * 3600))
    return f"{s // 3600}:{s % 3600 // 60:02d}:{s % 60:02d}"


def check_inputs(job):
    """Print the size of every input file of `job`; stop with a message naming all missing ones."""
    missing = [p for p in INPUTS[job] if not (ROOT / p).is_file()]
    if missing:
        raise SystemExit(f"{job}: missing input files (rsync them, see experiments/cluster/README.md):\n  " + "\n  ".join(missing))
    mb = sum((ROOT / p).stat().st_size for p in INPUTS[job]) / 1e6
    print(f"{job}: {len(INPUTS[job])} input files present, {mb:.1f} MB")


def sbatch(name, module, case, walltime, cpus, args=()):
    """Submit one job of vacc.slurm and return its id (a placeholder under DRY_RUN)."""
    argv = ["sbatch", "--parsable", f"--job-name={name}", f"--partition={PARTITION}",
            f"--cpus-per-task={cpus}", f"--time={walltime}",
            f"--export=ALL,JOB_MODULE={module},JOB_CASE={case}", str(SCRIPT), *args]
    if DRY_RUN:
        print("  " + " ".join(argv))
        return f"<{name}>"
    job = subprocess.run(argv, cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip().split(";")[0]
    print(f"  {name}: job {job}")
    return job


def submit(job):
    """Check the inputs of `job` and submit it."""
    check_inputs(job)
    if job == "test":
        sbatch("vacc-test", "experiments.cluster.licence_check", "texas2k", "0:10:00", 8,
               ["--method", "is", "--midday", "--B", "2", "--R", "4", "--r-mid", "2", "--alpha", "0.5",
                "--workers", "8", "--seed", "1", "--tag", "cluster_test", *TX_FLAGS])
    elif job in ("tx_hourly", "tx_hourly_resume"):
        resume = job == "tx_hourly_resume"
        done = len(pd.read_parquet(ROOT / HOURLY_OUT)) if resume else 0
        wt = hourly_walltime(done)
        print(f"  {HOURLY_WORKERS} workers, {done} draws done, walltime {wt}")
        sbatch("jh-tx-hourly", "experiments.joint_hours", "texas2k", wt, NODE_CPUS,
               [*TX_FLAGS, "--method", "is", "--midday", "--B", str(HOURLY_B), "--R", "200", "--r-mid", "60", "--alpha", "0.5",
                "--workers", str(HOURLY_WORKERS), "--seed", "20262150", "--tag", "hourly_prod", *(["--resume"] if resume else [])])
    elif job in ("tx_hourly_winter", "tx_hourly_winter_resume"):
        resume = job == "tx_hourly_winter_resume"
        done = len(pd.read_parquet(ROOT / HOURLY_OUT_WINTER)) if resume else 0
        wt = hourly_walltime(done, HOURLY_S_PER_DRAW * 1.37)  # winter fs12000: 10 s vs 7.6 s per draw in the small run
        print(f"  {HOURLY_WORKERS} workers, walltime {wt}")
        sbatch("jh-tx-hourly-winter", "experiments.joint_hours", "texas2k", wt, NODE_CPUS,
               [*TX_FLAGS_WINTER, "--method", "is", "--midday", "--B", str(HOURLY_B), "--R", "200", "--r-mid", "60", "--alpha", "0.5",
                "--workers", str(HOURLY_WORKERS), "--seed", "20262150", "--season", "winter", "--tag", "hourly_prod", *(["--resume"] if resume else [])])
    elif job == "tx_inner":
        wt = hours_to_walltime(INNER_LOCAL_H, INNER_LOCAL_WORKERS, INNER_WORKERS)
        print(f"  {INNER_WORKERS} workers, walltime {wt}")
        sbatch("inner-buses-tx", "experiments.inner_buses", "texas2k", wt, NODE_CPUS,
               ["--tag", INNER_TAG, *TX_FLAGS, "--workers", str(INNER_WORKERS)])
    else:
        raise SystemExit(f"unknown job {job}")


def main():
    (ROOT / "results" / "slurm").mkdir(parents=True, exist_ok=True)
    global DRY_RUN
    DRY_RUN = DRY_RUN or "--dry-run" in sys.argv
    for job in [a for a in sys.argv[1:] if a != "--dry-run"] or JOBS:
        submit(job)


if __name__ == "__main__":
    main()
