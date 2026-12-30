# Parameter table: ercot

Errors: raw ISO forecast errors. The sensitivity runs use b = 0 and s = 1 (sd units) as the base and the tracking Deltas as perturbations; the level column is descriptive only: median over the season x 4-h block x zone cells of season-year 2025 (8 zones: COAST, EAST, FWEST, NCENT, NORTH, SCENT, SOUTH, WEST), unless marked.
Units: b in the cell's sd (level) and the hour's sd (Delta); log_s = log(sd / mean load); ell in km; kappa in the fit's units (buscorr).

## (a) Tracking uncertainty

Delta = sd over the test years of (tracker prediction - later fitted value); se from the bootstrap; r = between-zone correlation of the tracking errors. b is applied as Cov(b) = Delta_b^2 C (region total row), so its r is the error correlation C. Shape trackers use target ii, the others target i.

| parameter | level | Delta (se) | r (se) | estimator | target | pick |
|---|---|---|---|---|---|---|
| b, region total (hour's sd units) | -0.044 | 0.299 (0.010) |  | (f) hour c+e 14 | i | ERCOT's pick (ercot_bias_hour/hour_summary.md) |
| b, zones pooled (hour's sd units) | -0.044 | 0.489 (0.022) |  | (f) hour c+e 14 | i | ERCOT's pick (ercot_bias_hour/hour_summary.md) |
| log_s, zones pooled | -2.984 | 0.208 (0.026) | 0.174 (0.091) | block ewma 90 | i | ERCOT's pick (ercot_spread_tracking/hour_summary.md) |
| rho, Fisher z (level as z) | 0.152 | 0.124 (0.007) | 0.015 (0.090) | curve+ewma 90 | i | NYISO's choice |
| rho, correlation units (level as rho) | 0.151 | 0.117 (0.006) | 0.015 (0.090) | curve+ewma 90 | i | NYISO's choice |
| 1/nu, zones pooled | 0.142 | 0.070 (0.008) | -0.105 (0.107) | curve+ewma 365 | ii | NYISO's choice |
| JF g, zones pooled (level: whole record) | -0.034 | 0.038 (0.005) | -0.006 (0.166) | curve | ii | ERCOT's pick (ercot_shape_tracking/summary.md) |
| moment skew | -0.304 | none |  | none |  |  |

### 1/nu: three change sizes in use (not chosen here)

| what | Delta (se) | upper | separable | source |
|---|---|---|---|---|
| tracking error (shape_tracking) | 0.070 (0.008) |  |  | ercot_shape_tracking curve+ewma 365, ii |
| one-year step of inv_nu_k (not a tracking error) | 0.038 (0.016) | 0.057 | no | ercot_params/step_sizes.parquet |
| case118_is_prod.py hardcoded (NYISO) | 0.045 |  |  | case118_is_prod.family_model |

## (b) Estimation uncertainty: bus-correlation model

Adopted model: ns_exp_size on the pooled target (texas2k_buscorr_pooled). kappa 3121, se_jk 1441, se_ls 1006. The jackknife has only Z = 8 replicates (one per zone) and is noisy; se_ls treats the zone pairs as independent, so it understates the error.
Implied vs observed zone rho: 28 pairs, residual rms 0.050.
Note: case118_nested's base model still reads nyiso_distance exponential size1 (kappa 672, ell 326 km); not changed here.

| zone | ell (km) | se_ls (km) |
|---|---|---|
| COAST | 256 | 36.9 |
| EAST | 650 | 229 |
| FWEST | 38.0 | 39.5 |
| NCENT | 304 | 61.8 |
| NORTH | 106 | 51.2 |
| SCENT | 1072 | 232 |
| SOUTH | 374 | 97.4 |
| WEST | 216 | 101 |

## Gaps

- Cells per (season, block): 8-8 zones; 24 of 24 season x block cells present.
- Missing cell values by parameter: none.
- Moment skew has no tracking result; the skew tracker is on the Jones-Faddy g, whose level is the per-zone median of the whole-record skew-t fits (fits_families), not per cell.
- ell has no jackknife se (only se_ls).
- Daily bias and spread trackers (tracked.parquet) give per-zone latest values in the month's trailing-sd units, not per cell.

Production runs (grid_cases.reference_changes, tracker_range, cluster inputs) read uncertainty.parquet, not tracking.parquet: the same Deltas with NY_CHOICE estimators for both grids (the paper states one set of tracker half-lives for NY and TX; bias comes from tracking.parquet).
