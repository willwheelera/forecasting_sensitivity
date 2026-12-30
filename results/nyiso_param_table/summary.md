# Parameter table: nyiso

Errors: raw ISO forecast errors. The sensitivity runs use b = 0 and s = 1 (sd units) as the base and the tracking Deltas as perturbations; the level column is descriptive only: median over the season x 4-h block x zone cells of season-year 2025 (11 zones: CAPITL, CENTRL, DUNWOD, GENESE, HUDVL, LONGIL, MHKVL, MILLWD, NORTH, NYC, WEST), unless marked.
Units: b in the cell's sd (level) and the hour's sd (Delta); log_s = log(sd / mean load); ell in km; kappa in the fit's units (buscorr).

## (a) Tracking uncertainty

Delta = sd over the test years of (tracker prediction - later fitted value); se from the bootstrap; r = between-zone correlation of the tracking errors. b is applied as Cov(b) = Delta_b^2 C (region total row), so its r is the error correlation C. Shape trackers use target ii, the others target i.

| parameter | level | Delta (se) | r (se) | estimator | target | pick |
|---|---|---|---|---|---|---|
| b, region total (hour's sd units) | 0.615 | 0.233 (0.022) |  | (h) hour curve+kernel e30 b=1 | i | NYISO's choice |
| b, zones pooled (hour's sd units) | 0.615 | 0.299 (0.021) |  | (h) hour curve+kernel e30 b=1 | i | NYISO's choice |
| log_s, zones pooled | -3.237 | 0.179 (0.014) | 0.074 (0.110) | block ewma 60 | i | NYISO's choice |
| rho, Fisher z (level as z) | 0.284 | 0.113 (0.009) | 0.291 (0.059) | curve+ewma 90 | i | NYISO's choice |
| rho, correlation units (level as rho) | 0.277 | 0.097 (0.008) | 0.291 (0.059) | curve+ewma 90 | i | NYISO's choice |
| 1/nu, zones pooled | 0.108 | 0.060 (0.008) | 0.291 (0.097) | curve+ewma 365 | ii | NYISO's choice |
| JF g, zones pooled (level: whole record) | 0.008 | 0.024 (0.003) | 0.352 (0.086) | ewma 365 | ii | NYISO's choice |
| moment skew | 0.109 | none |  | none |  |  |

### 1/nu: three change sizes in use (not chosen here)

| what | Delta (se) | upper | separable | source |
|---|---|---|---|---|
| tracking error (shape_tracking) | 0.060 (0.008) |  |  | nyiso_shape_tracking curve+ewma 365, ii |
| one-year step of inv_nu_k (not a tracking error) | 0.017 (0.012) | 0.033 | no | nyiso_params/step_sizes.parquet |
| case118_is_prod.py hardcoded (NYISO) | 0.045 |  |  | case118_is_prod.family_model |

## (b) Estimation uncertainty: bus-correlation model

Adopted model: ns_exp_size on the pooled target (ny_buscorr_pooled). kappa 1265, se_jk 191, se_ls 71.5. The jackknife has only Z = 11 replicates (one per zone) and is noisy; se_ls treats the zone pairs as independent, so it understates the error.
Implied vs observed zone rho: 55 pairs, residual rms 0.034.
Note: case118_nested's base model still reads nyiso_distance exponential size1 (kappa 672, ell 326 km); not changed here.

| zone | ell (km) | se_ls (km) |
|---|---|---|
| CAPITL | 623 | 102 |
| CENTRL | 542 | 113 |
| DUNWOD | 398 | 32.9 |
| GENESE | 552 | 74.6 |
| HUDVL | 489 | 68.7 |
| LONGIL | 453 | 39.9 |
| MHKVL | 479 | 193 |
| MILLWD | 472 | 52.7 |
| NORTH | 1678 | 193 |
| NYC | 261 | 18.3 |
| WEST | 343 | 33.6 |

## Gaps

- Cells per (season, block): 11-11 zones; 24 of 24 season x block cells present.
- Missing cell values by parameter: none.
- Moment skew has no tracking result; the skew tracker is on the Jones-Faddy g, whose level is the per-zone median of the whole-record skew-t fits (fits_families), not per cell.
- ell has no jackknife se (only se_ls).
- Daily bias and spread trackers (tracked.parquet) give per-zone latest values in the month's trailing-sd units, not per cell.

Production runs (grid_cases.reference_changes, tracker_range, cluster inputs) read uncertainty.parquet, not tracking.parquet: the same Deltas with NY_CHOICE estimators for both grids (the paper states one set of tracker half-lives for NY and TX; bias comes from tracking.parquet).

Regenerated 2026-12-30; NY r for 1/nu and g differ from the file used by earlier runs by under 3e-5 (upstream shape_tracking/delta.parquet refreshed).
