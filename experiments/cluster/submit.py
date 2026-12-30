"""Submit jobs to UVM's VACC cluster from the repository root, on the login node:

    uv run python -m experiments.cluster.submit [job ...] [--dry-run]   # jobs as set in JOBS if none given
    uv run python -m experiments.cluster.submit --list-inputs ny_hourly_winterfit tx_hourly_winterfit | rsync -av --files-from=- ./ wwheele1@login.vacc.uvm.edu:forecasting_sensitivity/
        (--list-inputs prints the untracked input files of the jobs, one per line, and submits nothing)

Edit the settings, then run it.  Each job is one `sbatch` of experiments/cluster/vacc.slurm
(one task on one node, filled by the module's own worker pool).  Jobs:

    test         10 min: gurobipy and Gurobi versions, a tiny LP, then experiments.joint_hours
                 --case texas2k --midday --method is at B 2 with tiny R.  Run this first.
    ny_hourly, ny_hourly_winter, tx_hourly, tx_hourly_winter   the four hourly battery production runs
                 (experiments.joint_hours, --cap 1000: every statistic at min(lambda, 1000) and, in _voll columns, at VOLL, from
                 the same solves).  Output tags hourly_cap1000 and hourly_cap1000_winter (winter: --season winter, Dec-Feb).
    ny_hourly_winterfit, tx_hourly_winterfit   the winter runs again with winter-fitted inputs and the winter load level (tag hourly_cap1000_winterfit; the old winter outputs stay)
    <job>_resume the same with --resume (continues draws.parquet on the cluster).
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

JOBS = ["ny_hourly_winterfit", "tx_hourly_winterfit"]  # any of test, tx_inner and the HOURLY jobs with or without _resume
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
CAP = "1000"                                        # --cap of the hourly runs ($/MWh)
NY_LOCAL_S = dict(summer=6485.0, winter=8299.0)     # local runs, 2001 draws, 12 workers (results/joint_hours/log_ny_battery_hourly_prod*.txt)
NY_LOCAL_WORKERS, NY_MARGIN = 12, 2.0               # NY on the cluster not yet measured: scale by workers, margin 2

# inner_buses: about 0.4 GB per worker plus 1.2 GB main (notes/job_queue.md).
INNER_WORKERS = NODE_CPUS - 2
INNER_LOCAL_H, INNER_LOCAL_WORKERS = 14.6, 4

NY_FLAGS = ["--scarcity", "iso"]
TX_FLAGS = ["--scarcity", "iso", "--fast-start-mw", "6000"]
TX_FLAGS_WINTER = ["--scarcity", "iso", "--fast-start-mw", "12000"]  # winter calibration, notes/job_queue.md
FS_WINTERFIT = 10000  # quick-start MW of tx_hourly_winterfit (winter-fitted inputs at the winter load level); see results/fast_start_calibration/summary.md
TX_FLAGS_WINTERFIT = ["--scarcity", "iso", "--fast-start-mw", str(FS_WINTERFIT)]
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
    "results/joint_hours/rho_ercot.parquet",
    f"results/texas2k_nested/{INNER_TAG}/samples.parquet",
]
# inner_buses rebuilds its setup from the cache setup_cache.pkl, so it needs no raw error data.
INNER_INPUTS = [p for p in TX_COMMON if not p.startswith(("data/ercot", "data/ERCOT"))] + [
    f"results/texas2k_nested/{INNER_TAG}/delta.parquet",
    f"results/texas2k_nested/{INNER_TAG}/inner.parquet",
    f"results/shed_split/texas2k_{INNER_TAG}/setup_cache.pkl",
]
# NY inputs: every file the case loads (found by logging the reads of a small joint_hours run, summer and winter).
NY_COMMON = [
    "data/UW_PERFORM_NY/On_Peak_2019_v23/nyiso_on_peak_v23_shunts_as_gen.m",
    "data/UW_PERFORM_NY/bus_zones.csv",
    "data/nyiso_errors.parquet",
    "results/ny_buscorr_frac_s1619/adopted.parquet",
    "results/ny_buscorr_frac_s1619/nug_grid.parquet",
    "results/ny_buscorr_frac_s1619/nug_range.parquet",
    "results/ny_buscorr_frac_s1619/pairs.parquet",
    "results/nyiso_bias_tracking/delta.parquet",
    "results/nyiso_cross_tracking/corr.parquet",
    "results/nyiso_param_table/tracking.parquet",
    "results/nyiso_param_table/uncertainty.parquet",
    "results/nyiso_params/variation.parquet",
    "results/tracker_range/ny/shifts.parquet",
    "results/tracker_range/ny/shifts_12_15.parquet",
    "results/joint_hours/rho_nyiso.parquet",
]
WINTER_EXTRA = ["results/tailfront_fits/zone_fits_winter.parquet", "data/ERCOT_history/wind_solar_cf_winter2025.parquet"]
TX_WINTER = TX_COMMON + WINTER_EXTRA
# Winter-fitted inputs (season-specific fits: tracker centre shifts, bus correlation, lag-1 autocorrelation); the all-year fits stay in the common lists.
BUSCORR_FILES = ("adopted", "nug_grid", "nug_range", "pairs")
WINTERFIT = lambda tag, ds, key: [f"results/{tag}_buscorr_frac_w1619/{f}.parquet" for f in BUSCORR_FILES] + [
    f"results/tracker_range/{key}/shifts_winter.parquet", f"results/tracker_range/{key}/shifts_winter_12_15.parquet", f"results/joint_hours/rho_{ds}_winter.parquet"]
NY_SUMMER = NY_COMMON + ['data/ERCOT_history/prices_2025.parquet', 'results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/samples.parquet', 'results/tailfront_fits/zone_fits.parquet']
NY_WINTER = NY_COMMON + ['results/tailfront_fits/zone_fits_winter.parquet']
SUMMER_FIT = lambda tag, ds, key: [f"results/{tag}_buscorr_frac_s1619/{f}.parquet" for f in BUSCORR_FILES] + [
    f"results/tracker_range/{key}/shifts.parquet", f"results/tracker_range/{key}/shifts_12_15.parquet", f"results/joint_hours/rho_{ds}.parquet"]  # not read in winter
NY_WINTERFIT = [f for f in NY_WINTER if f not in SUMMER_FIT('ny', 'nyiso', 'ny')] + WINTERFIT('ny', 'nyiso', 'ny') + ['data/ERCOT_history/prices_2025.parquet']  # prices: charging_hours
TX_WINTERFIT = [f for f in TX_WINTER if f not in SUMMER_FIT('texas2k', 'ercot', 'tx')] + WINTERFIT('texas2k', 'ercot', 'tx')
HOURLY = {  # job -> (name, case, flags, season, seed, R, r_mid, input files, output dir, seconds per draw at the cluster's workers)
    "ny_hourly": ("jh-ny-hourly", "ny", NY_FLAGS, "summer", "20262100", "300", "100", NY_SUMMER,
                  "results/joint_hours/ny_is_battery_hourly_cap1000_scarcity_iso", NY_LOCAL_S["summer"] / 2001 * NY_LOCAL_WORKERS / HOURLY_WORKERS * NY_MARGIN / HOURLY_MARGIN),
    "ny_hourly_winter": ("jh-ny-hourly-winter", "ny", NY_FLAGS, "winter", "20262100", "300", "100", NY_WINTER,
                         "results/joint_hours/ny_is_battery_hourly_cap1000_winter_scarcity_iso", NY_LOCAL_S["winter"] / 2001 * NY_LOCAL_WORKERS / HOURLY_WORKERS * NY_MARGIN / HOURLY_MARGIN),
    "tx_hourly": ("jh-tx-hourly", "texas2k", TX_FLAGS, "summer", "20262150", "200", "60", TX_COMMON,
                  "results/joint_hours/texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000", HOURLY_S_PER_DRAW),
    "tx_hourly_winter": ("jh-tx-hourly-winter", "texas2k", TX_FLAGS_WINTER, "winter", "20262150", "200", "60", TX_WINTER,
                         "results/joint_hours/texas2k_is_battery_hourly_cap1000_winter_scarcity_iso_fs12000", 80.2),  # winter fs12000 measured on the cluster (cap-1000 run: 81699 s for 1019 draws); the earlier 1.37 x summer guess was 1.7x too fast
    "ny_hourly_winterfit": ("jh-ny-hourly-winterfit", "ny", NY_FLAGS, "winter", "20262100", "300", "100", NY_WINTERFIT,
                            f"results/joint_hours/ny_is_battery_hourly_cap1000_winterfit_winter_scarcity_iso", NY_LOCAL_S["winter"] / 2001 * NY_LOCAL_WORKERS / HOURLY_WORKERS * NY_MARGIN / HOURLY_MARGIN),
    "tx_hourly_winterfit": ("jh-tx-hourly-winterfit", "texas2k", TX_FLAGS_WINTERFIT, "winter", "20262150", "200", "60", TX_WINTERFIT,
                            f"results/joint_hours/texas2k_is_battery_hourly_cap1000_winterfit_winter_scarcity_iso_fs{FS_WINTERFIT}", 80.2),  # per-draw time of tx_hourly_winter; re-measure if the load level changes it
}
INPUTS = {"test": TX_COMMON, "tx_inner": INNER_INPUTS}
for _j, _v in HOURLY.items():
    INPUTS[_j] = INPUTS[_j + "_resume"] = _v[7]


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


def untracked_inputs(jobs):
    """Sorted input paths of `jobs` (union of INPUTS) that git does not track; missing files stop with a message on stderr."""
    paths = sorted({p for job in jobs for p in INPUTS[job]})
    missing = [p for p in paths if not (ROOT / p).is_file()]
    if missing:
        raise SystemExit("missing input files:\n  " + "\n  ".join(missing))
    out = subprocess.run(["git", "ls-files", "-z", "--", *paths], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    return sorted(set(paths) - set(out.split("\0")))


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
    elif job.removesuffix("_resume") in HOURLY:
        name, case, flags, season, seed, R, r_mid, _, out, s_draw = HOURLY[job.removesuffix("_resume")]
        resume = job.endswith("_resume")
        done = len(pd.read_parquet(ROOT / out / "draws.parquet")) if resume else 0
        wt = hourly_walltime(done, s_draw)
        print(f"  {HOURLY_WORKERS} workers, {done} draws done, {s_draw:.1f} s per draw x {HOURLY_MARGIN}, walltime {wt}")
        sbatch(name, "experiments.joint_hours", case, wt, NODE_CPUS,
               [*flags, "--method", "is", "--midday", "--B", str(HOURLY_B), "--R", R, "--r-mid", r_mid, "--alpha", "0.5", "--cap", CAP,
                "--workers", str(HOURLY_WORKERS), "--seed", seed, *(["--season", "winter"] if season == "winter" else []),
                "--tag", "hourly_cap1000_winterfit" if "winterfit" in job else "hourly_cap1000", *(["--resume", "--chunk", "25"] if resume and case == "texas2k" else ["--resume"] if resume else [])])
    elif job == "tx_inner":
        wt = hours_to_walltime(INNER_LOCAL_H, INNER_LOCAL_WORKERS, INNER_WORKERS)
        print(f"  {INNER_WORKERS} workers, walltime {wt}")
        sbatch("inner-buses-tx", "experiments.inner_buses", "texas2k", wt, NODE_CPUS,
               ["--tag", INNER_TAG, *TX_FLAGS, "--workers", str(INNER_WORKERS)])
    else:
        raise SystemExit(f"unknown job {job}")


def main():
    if "--list-inputs" in sys.argv:
        print("\n".join(untracked_inputs([a for a in sys.argv[1:] if a != "--list-inputs"])))
        return
    (ROOT / "results" / "slurm").mkdir(parents=True, exist_ok=True)
    global DRY_RUN
    DRY_RUN = DRY_RUN or "--dry-run" in sys.argv
    for job in [a for a in sys.argv[1:] if a != "--dry-run"] or JOBS:
        submit(job)


if __name__ == "__main__":
    main()
