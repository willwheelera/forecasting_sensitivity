# Running on the UVM VACC cluster

Files: `vacc.slurm` (one job: runs `experiments.<name>` with `--case ny|texas2k`), `submit.py` (settings and `sbatch` calls), `licence_check.py` (test job: Gurobi versions, tiny LP, then `experiments.joint_hours`).
Slurm output goes to `results/slurm/<job>-<id>.out` (`submit.py` creates the folder).

## One-time setup on the login node
```
cd <repo>; git pull
uv sync
```
The test job reports whether the locked gurobipy 13.0.3 runs under the module's 14.0.0 licence. If it fails at the LP, build the overlay on the login node (compute nodes may lack network), then submit with the variable exported:
```
module load gurobi
uv run --with gurobipy==14.0.0 python -c "import gurobipy; print(gurobipy.gurobi.version())"
export JOB_UV_WITH=gurobipy==14.0.0      # in the shell that runs submit.py
```

## Inputs (rsync once, from this machine, in the repo root)
Git-ignored files only; all else comes with `git pull`.
```
rsync -avR \
  data/Texas2k_series2025/Texas2k_series25_case1_summerpeak/Texas2k_series25_case1_summerpeak.m \
  data/Texas2k_series2025/bus_zones.csv \
  data/ercot_errors_inuse.parquet \
  data/ERCOT_history/prices_2025.parquet data/ERCOT_history/wind_solar_cf_julaug2025.parquet \
  results/ercot_params/variation.parquet results/ercot_param_table/tracking.parquet \
  results/ercot_param_table/uncertainty.parquet results/ercot_bias_tracking/delta.parquet \
  results/ercot_cross_tracking/corr.parquet results/tailfront_fits/zone_fits.parquet \
  results/texas2k_buscorr_frac_s1619/{adopted,nug_grid,nug_range,pairs}.parquet \
  results/tracker_range/tx/shifts.parquet results/tracker_range/tx/shifts_12_15.parquet \
  results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/{samples,delta,inner}.parquet \
  results/shed_split/texas2k_strata_A_ml_inner_tracker_scarcity_iso_fs6000/setup_cache.pkl \
  <cluster>:<repo>/
```
Sizes: `.m` 1.1 MB, `bus_zones.csv` 85 KB, `ercot_errors_inuse.parquet` 18.6 MB, `prices_2025.parquet` 5.7 MB, `variation.parquet` 0.5 MB, `samples.parquet` 2.4 MB, `inner.parquet` 24.7 MB (inner buses only), `setup_cache.pkl` 3.6 MB (inner buses only), every other file under 40 KB.
Totals: test and tx_hourly 28 MB (18 and 19 files, no `inner`, `delta`, `pkl`), tx_inner 33 MB.
`submit.py` stops and names any input still missing.

## Submit (from the repo root on the login node; `--dry-run` prints only)
```
uv run python -m experiments.cluster.submit test          # 10 min; read results/slurm/vacc-test-<id>.out first
uv run python -m experiments.cluster.submit                  # default: the four hourly battery runs below, each with --cap 1000 (statistics at min(lambda, 1000) and, in _voll columns, at VOLL)
uv run python -m experiments.cluster.submit tx_hourly     # 26 workers (about 2.5 GB each, 70 GB budget), walltime 28:55 (2001 draws x 34.7 s x 1.5, measured at 26 workers); output tag hourly_cap1000
uv run python -m experiments.cluster.submit tx_hourly_winter         # Dec-Feb, fs 12000; walltime 30:00 cap (2001 draws x 34.7 s x 1.37 x 1.5); tag hourly_cap1000_winter
uv run python -m experiments.cluster.submit ny_hourly     # NY summer: walltime 1:40 (local 6485 s at 12 workers scaled to 26, x 2); NY inputs 44 MB (17 files)
uv run python -m experiments.cluster.submit ny_hourly_winter         # NY Dec-Feb: walltime 2:08 (local 8299 s); 15 files, 37 MB
uv run python -m experiments.cluster.submit <job>_resume  # continues a killed run with --resume (walltime from the draws left)
uv run python -m experiments.cluster.submit tx_inner      # 38 workers (0.4 GB each), walltime 3:04 (14.6 h at 4 workers x 4/38 x 2)
```
Measured locally (Texas, B 2, 4 workers): peak 1.2 GB for the largest process (hourly path and inner_buses). Each job is a full node (40 cpus, 80 GB).

## Bring results back (from this machine)
```
rsync -av <cluster>:<repo>/results/joint_hours/ results/joint_hours/
rsync -av <cluster>:<repo>/results/slurm/ results/slurm/
rsync -av <cluster>:<repo>/results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/inner_buses*.parquet results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/
```
The tx_hourly output is `results/joint_hours/texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000/` (NY: `ny_is_battery_hourly_cap1000[_winter]_scarcity_iso/`; the earlier `hourly_prod` outputs priced at VOLL stay untouched) (`draws.parquet` is saved per draw, so a killed job leaves partial output).
