# Midday (12-15) tracker law and coupling with the 16-19 block

## Run
- `DATASET={nyiso,ercot} uv run python -m experiments.tracker_range shifts --hours 12 15` (ny 57 s, tx 21 s, peak 1.4 GB). Writes `results/tracker_range/{ny,tx}/shifts_12_15.parquet` (columns as `shifts.parquet`: raw and tracked cell fit of summer 12-15, shape parameters log_sd, inv_nu, g); the 16-19 files are untouched.
- `zone_theta.tracker_law(case, zones, cell="12_15")` reads that file. Bias range: the bias tracker of `bias_tracking.py` is a whole-day tracker (daily mean over all hours, target i), so `delta.parquet` is the same for both blocks; no separate midday run exists or is needed.
- Coupling: `experiments/midday_coupling.py` (seed 20261991, 1000 bootstraps over whole days). Per zone and summer day, the block mean of the tracked error (raw ISO error minus causal tracker prediction, MW) of 12-15 and of 16-19; correlation across days. The trailing 7-day mean version averages out daily noise. Data: `results/joint_hours/midday_coupling_{nyiso,ercot}.parquet`.
- The shape shifts are per cell (one number per zone and parameter), not per day, so their coupling across blocks is not measured here.

## Coupling of the tracker errors (correlation across days, 12-15 vs 16-19)
| grid | daily: median over zones (se of median) | range | 7-day mean: median (se) | range |
|---|---|---|---|---|
| NY (11 zones) | 0.80 (0.01) | 0.65 to 0.83 | 0.83 (0.01) | 0.74 to 0.87 |
| TX (8 zones) | 0.78 (0.02) | 0.73 to 0.86 | 0.82 (0.02) | 0.60 to 0.89 |

Per zone se are 0.01 to 0.05 (see parquet).

## Reading
The tracker errors of the two blocks are strongly correlated (about 0.8) on both grids. This is a correlation of the tracked error of the block mean, which also contains the block's own noise (shared between adjacent blocks), so it is not purely the correlation of the bias-parameter errors; the 7-day mean (less noise) is slightly higher. The coupling is near 1 rather than near 0: draw the two blocks' bias errors from a shared latent (correlation about 0.8, or 1 as the conservative end), not independently.
