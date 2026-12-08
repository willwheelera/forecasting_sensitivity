# Error correlation against distance: ercot zones

Feasibility check (experiments/distance.py). Errors: ercot day-ahead zonal load forecast errors, MW, 2017-09 to 2026-08. Seeds: month bootstrap 20261113, sampling correlations 20261114, year bootstrap 20261115, Mantel permutations 20261116. Replicates: month bootstrap 400, year bootstrap 400, 1-day bootstrap 200 per month-year cell, 9999 permutations. No OPF solves.

## Zone coordinates (approximate)

Each zone is a single point, its load centre (zone_coords in experiments/dataset.py; csv in data/).

| zone | lat | lon |
|---|---|---|
| COAST | 29.745 | -95.454 |
| EAST | 31.744 | -95.583 |
| FWEST | 32.040 | -102.034 |
| NCENT | 32.676 | -97.042 |
| NORTH | 33.794 | -97.613 |
| SCENT | 29.865 | -98.102 |
| SOUTH | 26.930 | -98.129 |
| WEST | 31.230 | -100.061 |

Great-circle distances between the 28 pairs: min 135 km (NCENT|NORTH), median 418 km, max 765 km (NORTH|SOUTH).

## 1. Pair correlation against distance

Kinds: hourly = Pearson correlation of hourly errors over the whole record (se: month bootstrap); within_month = mean over month-year cells of the within-cell correlation rho (se: over years; the within-cell sampling se is smaller still); dep_b, dep_log_s = between-zone correlation of the month-year departures of b and log_s, net of sampling noise (se: year bootstrap; fits weighted by 1/se^2).

| kind | pairs | corr: min / median / max | rms se | Mantel r (corr vs km) | permutation p |
|---|---|---|---|---|---|
| hourly | 28 | -0.18 / 0.12 / 0.34 | 0.026 | -0.40 | 0.0948 |
| within_month | 28 | -0.01 / 0.15 / 0.43 | 0.021 | -0.60 | 0.0032 |
| dep_b | 28 | -0.67 / -0.04 / 0.46 | 0.231 | 0.15 | 0.4103 |
| dep_log_s | 28 | 0.00 / 0.67 / 1.80 | 0.432 | -0.13 | 0.6256 |

within_month within-cell sampling se (rms): 0.0128.

Fits. M1: c(d) = c0 exp(-d/L); M2: c(d) = c0 + c1 exp(-d/L); d in km. se_ols treats the 28 pairs as independent with iid residuals; se_jk is the leave-one-zone-out jackknife (zones share pairs, so this is the one to use); se_boot is sampling noise only (month or year bootstrap, refitted). jk range: the 8 leave-one-zone-out estimates. R^2 = 1 - SS_res / SS_tot (weighted for departures); resid sd = rms residual against rms se, the sampling se of a pair correlation.

| kind | model | param | value | se_ols | se_jk | se_boot | jk range | R^2 | resid sd | rms se |
|---|---|---|---|---|---|---|---|---|---|---|
| hourly | M1 | c0 | 0.337 | 0.14 | 0.26 | 0.032 | 0.216 to 0.512 | 0.16 | 0.116 | 0.026 |
| hourly | M1 | L | 407 | 2.1e+02 | 2.6e+02 | 48 | 282 to 568 | 0.16 | 0.116 | 0.026 |
| hourly | M2 | c0 | 2.03e-13 | 0.29 | 0.067 | 0.0023 | 1.25e-21 to 0.0775 | 0.16 | 0.116 | 0.026 |
| hourly | M2 | c1 | 0.337 | 0.17 | 0.63 | 0.033 | 0.216 to 1 | 0.16 | 0.116 | 0.026 |
| hourly | M2 | L | 407 | 9.2e+02 | 4.1e+02 | 48 | 78.2 to 568 | 0.16 | 0.116 | 0.026 |
| within_month | M1 | c0 | 0.481 | 0.12 | 0.2 | nan | 0.37 to 0.601 | 0.37 | 0.095 | 0.021 |
| within_month | M1 | L | 378 | 1.1e+02 | 1.2e+02 | nan | 304 to 460 | 0.37 | 0.095 | 0.021 |
| within_month | M2 | c0 | 1.06e-14 | 0.21 | 0.038 | nan | 2.01e-16 to 0.0431 | 0.37 | 0.095 | 0.021 |
| within_month | M2 | c1 | 0.481 | 0.13 | 0.2 | nan | 0.37 to 0.601 | 0.37 | 0.095 | 0.021 |
| within_month | M2 | L | 378 | 4.6e+02 | 1.5e+02 | nan | 282 to 460 | 0.37 | 0.095 | 0.021 |
| dep_b | M1 | c0 | -1 | 1.5 | 1.3e-12 | 0.015 | -1 to -1 | 0.17 | 0.253 | 0.231 |
| dep_b | M1 | L | 135 | 1.2e+02 | 63 | 25 | 79.9 to 156 | 0.17 | 0.253 | 0.231 |
| dep_b | M2 | c0 | 5.51e-11 | 0.064 | 0.0046 | 0.0007 | 2.03e-16 to 0.00521 | -0.10 | 0.266 | 0.231 |
| dep_b | M2 | c1 | 0.00698 | 0 | 0.006 | 0.0076 | 0.000468 to 0.00813 | -0.10 | 0.266 | 0.231 |
| dep_b | M2 | L | 3.92 | 0 | 2.3 | 7.6 | 1.22 to 4.25 | -0.10 | 0.266 | 0.231 |
| dep_log_s | M1 | c0 | 0.663 | 0.17 | 0.25 | 0.1 | 0.615 to 0.929 | -0.00 | 0.469 | 0.432 |
| dep_log_s | M1 | L | 1e+05 | 5.7e+06 | 1.1e+05 | 4.6e+04 | 709 to 1e+05 | -0.00 | 0.469 | 0.432 |
| dep_log_s | M2 | c0 | 0.661 | 23 | 0.77 | 0.25 | 8.46e-14 to 0.715 | -0.00 | 0.469 | 0.432 |
| dep_log_s | M2 | c1 | 8.84e-07 | 23 | 0.99 | 0.35 | 9.1e-12 to 0.929 | -0.00 | 0.469 | 0.432 |
| dep_log_s | M2 | L | 4.73e+04 | 8.3e+11 | 1.2e+05 | 4.3e+04 | 209 to 1e+05 | -0.00 | 0.469 | 0.432 |

### Which pairs drive the fit (hourly, M1)

Largest residuals:

| pair | km | corr | fit | residual |
|---|---|---|---|---|
| FWEST|WEST | 207 | -0.18 | 0.20 | -0.39 |
| NCENT|SCENT | 328 | 0.34 | 0.15 | +0.19 |
| NORTH|WEST | 366 | -0.04 | 0.14 | -0.18 |
| COAST|SOUTH | 408 | 0.29 | 0.12 | +0.17 |
| SCENT|SOUTH | 326 | 0.31 | 0.15 | +0.16 |
| EAST|SCENT | 319 | 0.28 | 0.15 | +0.13 |

| refit without | c0 | L (km) | R^2 |
|---|---|---|---|
| nothing | 0.337 | 407 | 0.16 |
| FWEST|WEST | 0.501 | 305 | 0.40 |
| pairs < 60 km | 0.337 | 407 | 0.16 |
| all WEST pairs | 0.512 | 338 | 0.51 |
| all FWEST pairs | 0.436 | 377 | 0.30 |
| all SCENT pairs | 0.277 | 398 | 0.12 |

rms M1 residual of each zone's 7 pairs (hourly): COAST 0.094, EAST 0.087, FWEST 0.156, NCENT 0.088, NORTH 0.081, SCENT 0.119, SOUTH 0.098, WEST 0.169.

## Per-zone bias

Whole record (results/<dataset>_errors stats, day bootstrap se). b = bias / sd (dimensionless); bias % of the zone's mean load.

| zone | b = bias / sd | bias % of load |
|---|---|---|
| COAST | 0.38 ± 0.02 | 1.91 ± 0.07 |
| EAST | -0.61 ± 0.02 | -5.09 ± 0.12 |
| FWEST | -0.03 ± 0.01 | -0.16 ± 0.08 |
| NCENT | -0.04 ± 0.01 | -0.26 ± 0.08 |
| NORTH | -1.37 ± 0.02 | -16.80 ± 0.18 |
| SCENT | -0.19 ± 0.01 | -1.09 ± 0.08 |
| SOUTH | 0.12 ± 0.02 | 0.66 ± 0.08 |
| WEST | -0.68 ± 0.02 | -7.68 ± 0.18 |

Between-zone sd of b: 0.56 (all zones); range -1.37 to 0.38; rms se 0.02. For scale, the year-to-year sd of a zone's monthly b (sigma_yr, departure_corr.parquet) is 0.51 for the median zone, 0.54 rms over zones.
Is b spatially smooth? Mantel r between |b_i - b_j| and distance: -0.00 (p = 0.999, seed 20261117).

## 4. Season-dependent c(d) (within_month correlations)

Is a separate c(d) per season worth it? Data: within-month rho (params.parquet, as kind within_month in section 1), averaged over the months of each meteorological season (DJF, MAM, JJA, SON) and then over the 9 season-years 2017..2025 (labelled as in params: DJF of year y is Dec y, Jan-Feb y+1), per pair: 28 pairs x 4 seasons. Months in the dataset's EXCLUDE windows (ERCOT: Winter Storm Uri, 2021-02) were left out when params were built, so those months are absent and simply missing from their season-year cell. Fit in rho (not Fisher z), unweighted least squares, M1 c(d) = c0 exp(-d/L), d in km. Models: A pooled (one c0, L); B c0 per season, shared L; C (c0, L) per season. No randomness (no seed used).

In-sample fits (se: leave-one-zone-out jackknife; R^2 over all pair-season means pooled, 1 - SS_res / SS_tot about the grand mean; L at bound: 1 if the full-data fit has L at 1 or 1e5 km).

| model | season | c0 | L (km) | L at bound | R^2 |
|---|---|---|---|---|---|
| A | DJF | 0.482 +- 0.198 | 378 +- 116 | 0 | 0.333 |
| A | MAM | 0.482 +- 0.198 | 378 +- 116 | 0 | 0.333 |
| A | JJA | 0.482 +- 0.198 | 378 +- 116 | 0 | 0.333 |
| A | SON | 0.482 +- 0.198 | 378 +- 116 | 0 | 0.333 |
| B | DJF | 0.548 +- 0.211 | 382 +- 120 | 0 | 0.351 |
| B | MAM | 0.476 +- 0.194 | 382 +- 120 | 0 | 0.351 |
| B | JJA | 0.443 +- 0.195 | 382 +- 120 | 0 | 0.351 |
| B | SON | 0.446 +- 0.200 | 382 +- 120 | 0 | 0.351 |
| C | DJF | 0.511 +- 0.213 | 418 +- 142 | 0 | 0.367 |
| C | MAM | 0.407 +- 0.189 | 474 +- 221 | 0 | 0.367 |
| C | JJA | 0.641 +- 0.254 | 258 +- 66 | 0 | 0.367 |
| C | SON | 0.410 +- 0.176 | 426 +- 175 | 0 | 0.367 |

Failed fits (nan) and fits with L at a bound, over the folds: leave-one-year-out 9 folds; leave-one-zone-out 8 fits (these give the jackknife se above); per-pair fits 28. Folds where any model fails are left out of all three models' scores.

| scheme | model | failed | L at bound |
|---|---|---|---|
| year | A | 0 | 0 |
| year | B | 0 | 0 |
| year | C | 0 | 0 |
| zone_loo | A | 0 | 0 |
| zone_loo | B | 0 | 0 |
| zone_loo | C | 0 | 0 |
| zone | A | 0 | 0 |
| zone | B | 0 | 0 |
| zone | C | 0 | 0 |

Out-of-sample prediction of the pair-season cell means; MSE = mean over pairs and seasons of the squared error, units rho^2. Differences are paired over held-out units; se = sd of the paired differences / sqrt(units). '% of reducible' = change / (MSE of the second-named model - floor), negative = improvement.

leave-one-season-year-out (hold out all four seasons of one year; fit on the other years' pair-season means): 9 of 9 years scored. Floor 1 = mean sampling variance of the held-out cell means (within-cell se only). Floor 2 = floor 1 + between-year variance of a cell, max(var over years of the cell - mean sampling variance, 0), averaged over cells: real year-to-year variation of rho that no model of the mean can predict.

| model | MSE | se | MSE - floor 1 (sampling) | MSE - floor 2 (sampling + between-year) |
|---|---|---|---|---|
| A | 0.01984 | 0.00140 | 0.01389 | 0.00881 |
| B | 0.01972 | 0.00132 | 0.01377 | 0.00869 |
| C | 0.01950 | 0.00131 | 0.01354 | 0.00847 |
Floors: floor 1 (sampling) 0.00596; floor 2 (sampling + between-year) 0.01103.

| difference | MSE change | se | % of reducible, floor 1 (sampling) | % of reducible, floor 2 (sampling + between-year) |
|---|---|---|---|---|
| B - A | -0.00012 | 0.00021 | -0.9% | -1.4% |
| C - A | -0.00034 | 0.00028 | -2.5% | -3.9% |
| C - B | -0.00022 | 0.00009 | -1.6% | -2.6% |

leave-one-zone-out, scored per pair: each pair's prediction comes from a fit that drops both its zones (the average of its two leave-one-zone-out predictions if fewer than 8 pairs remain); targets are the all-year pair-season means; floor = their sampling variance; 28 of 28 pairs scored. Pairs share zones, so the se (over pairs) may still be somewhat optimistic.

| model | MSE | se | MSE - floor 1 (sampling) |
|---|---|---|---|
| A | 0.01702 | 0.00478 | 0.01636 |
| B | 0.01692 | 0.00477 | 0.01626 |
| C | 0.01683 | 0.00479 | 0.01617 |
Floors: floor 1 (sampling) 0.00066.

| difference | MSE change | se | % of reducible, floor 1 (sampling) |
|---|---|---|---|
| B - A | -0.00009 | 0.00013 | -0.6% |
| C - A | -0.00018 | 0.00019 | -1.1% |
| C - B | -0.00009 | 0.00013 | -0.5% |

### 4.1 Which seasons can share a curve?

All 15 set partitions of {DJF, MAM, JJA, SON}; the seasons in a group share one (c0, L), fitted to all their pair-season cells (M1, unweighted, as above). One group = model A, four singleton groups = model C. Same two CV schemes. Each distinct group is fitted once per fold and the partitions are assembled from those fits. A fold is dropped from every partition if any partition's fit fails there (counts below), so the unit count can differ from the three-model tables above; on the units both share, A and C reproduce those tables exactly. MSE in rho^2; differences are paired over held-out units, se = sd / sqrt(units); params = 2 x groups. 'Simplest' = fewest groups among partitions whose MSE exceeds the best's by at most 1 paired se (ties: lower MSE). Choosing the best of 15 on the same CV scores inflates the apparent gain over A, so the gain of the chosen partition is optimistic.

The year scheme has only 9 units, so its ses are coarse.

Scheme: leave-one-year-out: 9 of 9 units scored (0 folds dropped because some partition's fit failed there).

| rank | partition | groups | params | MSE | se | vs A (se) | vs best (se) | failed fits | L at bound | selected |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | 6 | 0.01946 | 0.00132 | -0.00039 (0.00027) | +0.00000 (0.00000) | 0 | 0 | best |
| 2 | each (C) | 4 | 8 | 0.01950 | 0.00131 | -0.00034 (0.00028) | +0.00004 (0.00004) | 0 | 0 |  |
| 3 | DJF+MAM \| JJA \| SON | 3 | 6 | 0.01954 | 0.00130 | -0.00030 (0.00024) | +0.00008 (0.00012) | 0 | 0 |  |
| 4 | JJA \| rest | 2 | 4 | 0.01958 | 0.00136 | -0.00026 (0.00016) | +0.00012 (0.00013) | 0 | 0 | simplest within 1 se |
| 5 | JJA+SON \| DJF \| MAM | 3 | 6 | 0.01960 | 0.00132 | -0.00025 (0.00022) | +0.00014 (0.00009) | 0 | 0 |  |
| 6 | DJF+SON \| MAM \| JJA | 3 | 6 | 0.01962 | 0.00139 | -0.00022 (0.00016) | +0.00017 (0.00013) | 0 | 0 |  |
| 7 | DJF+MAM \| JJA+SON | 2 | 4 | 0.01964 | 0.00131 | -0.00021 (0.00018) | +0.00018 (0.00016) | 0 | 0 |  |
| 8 | DJF \| rest | 2 | 4 | 0.01965 | 0.00134 | -0.00019 (0.00018) | +0.00020 (0.00012) | 0 | 0 |  |
| 9 | MAM+JJA \| DJF \| SON | 3 | 6 | 0.01968 | 0.00133 | -0.00017 (0.00019) | +0.00022 (0.00010) | 0 | 0 |  |
| 10 | DJF+JJA \| MAM+SON | 2 | 4 | 0.01975 | 0.00138 | -0.00010 (0.00008) | +0.00029 (0.00020) | 0 | 0 |  |
| 11 | DJF+JJA \| MAM \| SON | 3 | 6 | 0.01979 | 0.00137 | -0.00005 (0.00009) | +0.00034 (0.00020) | 0 | 0 |  |
| 12 | DJF+SON \| MAM+JJA | 2 | 4 | 0.01980 | 0.00142 | -0.00004 (0.00010) | +0.00035 (0.00022) | 0 | 0 |  |
| 13 | SON \| rest | 2 | 4 | 0.01984 | 0.00136 | -0.00000 (0.00007) | +0.00038 (0.00023) | 0 | 0 |  |
| 14 | MAM \| rest | 2 | 4 | 0.01984 | 0.00141 | -0.00000 (0.00004) | +0.00039 (0.00025) | 0 | 0 |  |
| 15 | all (A) | 1 | 2 | 0.01984 | 0.00140 | +0.00000 (0.00000) | +0.00039 (0.00027) | 0 | 0 |  |

Scheme: leave-both-zones-out per pair: 28 of 28 units scored (0 folds dropped because some partition's fit failed there).

| rank | partition | groups | params | MSE | se | vs A (se) | vs best (se) | failed fits | L at bound | selected |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | JJA+SON \| DJF \| MAM | 3 | 6 | 0.01673 | 0.00477 | -0.00029 (0.00015) | +0.00000 (0.00000) | 0 | 0 | best |
| 2 | DJF+MAM \| JJA+SON | 2 | 4 | 0.01673 | 0.00476 | -0.00029 (0.00013) | +0.00000 (0.00007) | 0 | 0 | simplest within 1 se |
| 3 | DJF \| rest | 2 | 4 | 0.01675 | 0.00478 | -0.00027 (0.00012) | +0.00002 (0.00006) | 0 | 0 |  |
| 4 | MAM+SON \| DJF \| JJA | 3 | 6 | 0.01682 | 0.00480 | -0.00020 (0.00019) | +0.00009 (0.00011) | 0 | 0 |  |
| 5 | MAM+JJA \| DJF \| SON | 3 | 6 | 0.01683 | 0.00479 | -0.00019 (0.00012) | +0.00011 (0.00009) | 0 | 0 |  |
| 6 | each (C) | 4 | 8 | 0.01683 | 0.00479 | -0.00018 (0.00019) | +0.00011 (0.00010) | 0 | 0 |  |
| 7 | DJF+MAM \| JJA \| SON | 3 | 6 | 0.01684 | 0.00478 | -0.00018 (0.00017) | +0.00011 (0.00012) | 0 | 0 |  |
| 8 | JJA \| rest | 2 | 4 | 0.01692 | 0.00479 | -0.00010 (0.00015) | +0.00019 (0.00016) | 0 | 0 |  |
| 9 | DJF+SON \| MAM+JJA | 2 | 4 | 0.01698 | 0.00478 | -0.00004 (0.00006) | +0.00025 (0.00016) | 0 | 0 |  |
| 10 | DJF+SON \| MAM \| JJA | 3 | 6 | 0.01698 | 0.00479 | -0.00004 (0.00015) | +0.00025 (0.00015) | 0 | 0 |  |
| 11 | all (A) | 1 | 2 | 0.01702 | 0.00478 | +0.00000 (0.00000) | +0.00029 (0.00015) | 0 | 0 |  |
| 12 | SON \| rest | 2 | 4 | 0.01707 | 0.00479 | +0.00005 (0.00006) | +0.00034 (0.00015) | 0 | 0 |  |
| 13 | MAM \| rest | 2 | 4 | 0.01709 | 0.00479 | +0.00007 (0.00004) | +0.00037 (0.00014) | 0 | 0 |  |
| 14 | DJF+JJA \| MAM+SON | 2 | 4 | 0.01716 | 0.00481 | +0.00015 (0.00010) | +0.00044 (0.00015) | 0 | 0 |  |
| 15 | DJF+JJA \| MAM \| SON | 3 | 6 | 0.01718 | 0.00481 | +0.00016 (0.00010) | +0.00046 (0.00014) | 0 | 0 |  |

Parameters of the simplest-within-1-se partition of each scheme (full-data fit; se: leave-one-zone-out jackknife). The partition was chosen using the same data, so the jackknife se is conditional on that choice and optimistic.

| scheme | group | c0 | L (km) |
|---|---|---|---|
| year: JJA \| rest | DJF+MAM+SON | 0.443 +- 0.188 | 437 +- 154 |
| year: JJA \| rest | JJA | 0.641 +- 0.254 | 258 +- 66 |
| zone: DJF+MAM \| JJA+SON | DJF+MAM | 0.459 +- 0.196 | 442 +- 159 |
| zone: DJF+MAM \| JJA+SON | JJA+SON | 0.513 +- 0.199 | 323 +- 83 |

### 4.2 Month-level scoring incl. warm/cold halves

Warm/cold halves cannot be season partitions, so every grouping is rescored on common targets: cells are pair x calendar month x season-year (rho and sampling variance V = se^2 from params.parquet; 2996 finite cells of 3024; months removed by EXCLUDE are absent, e.g. ERCOT 2021-02). A grouping maps the 12 months to groups sharing one (c0, L), fitted to the group's month cells. The 15 season partitions are the groupings with DJF = Dec-Feb etc.; W1 = Apr-Sep | Oct-Mar (centred on 1 July), W2 = May-Oct | Nov-Apr (centred on 1 August), bracketing 15 April - 15 October. Year scheme: leave-one-season-year-out, targets the held-out year's pair-month cells. Zone scheme: leave-both-zones-out per pair, targets the pair x month means over all years. MSE in rho^2; differences paired over held-out units, se = sd / sqrt(units); 'simplest' as in 4.1. Choosing among 17 on the same scores is optimistic. Scores here are not comparable to 4.1 (different cells), only within this table.

Scheme: leave-one-year-out: 9 of 9 units scored. Floor 1 (sampling) 0.01762; floor 2 (sampling + between-year) 0.02803.

| rank | grouping | groups | MSE | vs best (se) | (vs best)/se | vs A (se) | selected |
|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | 0.03542 | +0.00000 (0.00000) | 0.00 | -0.00039 (0.00027) | best |
| 2 | each (C) | 4 | 0.03546 | +0.00004 (0.00004) | 1.17 | -0.00034 (0.00028) |  |
| 3 | DJF+MAM \| JJA \| SON | 3 | 0.03550 | +0.00008 (0.00012) | 0.66 | -0.00030 (0.00024) |  |
| 4 | JJA \| rest | 2 | 0.03553 | +0.00012 (0.00014) | 0.83 | -0.00027 (0.00016) | simplest within 1 se |
| 5 | JJA+SON \| DJF \| MAM | 3 | 0.03556 | +0.00014 (0.00009) | 1.57 | -0.00024 (0.00023) |  |
| 6 | W1 Apr-Sep \| Oct-Mar | 2 | 0.03557 | +0.00015 (0.00014) | 1.06 | -0.00024 (0.00017) |  |
| 7 | DJF+SON \| MAM \| JJA | 3 | 0.03558 | +0.00016 (0.00013) | 1.22 | -0.00022 (0.00016) |  |
| 8 | DJF+MAM \| JJA+SON | 2 | 0.03560 | +0.00018 (0.00016) | 1.10 | -0.00021 (0.00019) |  |
| 9 | DJF \| rest | 2 | 0.03562 | +0.00020 (0.00012) | 1.69 | -0.00018 (0.00019) |  |
| 10 | MAM+JJA \| DJF \| SON | 3 | 0.03564 | +0.00023 (0.00010) | 2.29 | -0.00016 (0.00020) |  |
| 11 | W2 May-Oct \| Nov-Apr | 2 | 0.03569 | +0.00028 (0.00020) | 1.35 | -0.00011 (0.00012) |  |
| 12 | DJF+JJA \| MAM+SON | 2 | 0.03571 | +0.00029 (0.00021) | 1.38 | -0.00010 (0.00008) |  |
| 13 | DJF+JJA \| MAM \| SON | 3 | 0.03575 | +0.00033 (0.00021) | 1.62 | -0.00005 (0.00010) |  |
| 14 | DJF+SON \| MAM+JJA | 2 | 0.03576 | +0.00035 (0.00022) | 1.55 | -0.00004 (0.00010) |  |
| 15 | MAM \| rest | 2 | 0.03580 | +0.00038 (0.00026) | 1.47 | -0.00000 (0.00004) |  |
| 16 | SON \| rest | 2 | 0.03580 | +0.00038 (0.00024) | 1.60 | -0.00000 (0.00007) |  |
| 17 | all (A) | 1 | 0.03580 | +0.00039 (0.00027) | 1.41 | +0.00000 (0.00000) |  |

Scheme: leave-both-zones-out per pair: 28 of 28 units scored. Floor 1 (sampling) 0.00198.

| rank | grouping | groups | MSE | vs best (se) | (vs best)/se | vs A (se) | selected |
|---|---|---|---|---|---|---|---|
| 1 | JJA+SON \| DJF \| MAM | 3 | 0.01901 | +0.00000 (0.00000) | 0.00 | -0.00031 (0.00016) | best |
| 2 | DJF+MAM \| JJA+SON | 2 | 0.01903 | +0.00002 (0.00007) | 0.25 | -0.00029 (0.00013) | simplest within 1 se |
| 3 | DJF \| rest | 2 | 0.01903 | +0.00002 (0.00006) | 0.33 | -0.00029 (0.00012) |  |
| 4 | W1 Apr-Sep \| Oct-Mar | 2 | 0.01906 | +0.00005 (0.00013) | 0.43 | -0.00025 (0.00012) |  |
| 5 | MAM+SON \| DJF \| JJA | 3 | 0.01910 | +0.00009 (0.00011) | 0.84 | -0.00022 (0.00019) |  |
| 6 | MAM+JJA \| DJF \| SON | 3 | 0.01912 | +0.00011 (0.00009) | 1.23 | -0.00020 (0.00012) |  |
| 7 | each (C) | 4 | 0.01912 | +0.00011 (0.00010) | 1.05 | -0.00020 (0.00020) |  |
| 8 | DJF+MAM \| JJA \| SON | 3 | 0.01914 | +0.00013 (0.00012) | 1.03 | -0.00018 (0.00017) |  |
| 9 | W2 May-Oct \| Nov-Apr | 2 | 0.01921 | +0.00020 (0.00012) | 1.60 | -0.00011 (0.00009) |  |
| 10 | JJA \| rest | 2 | 0.01922 | +0.00022 (0.00016) | 1.36 | -0.00009 (0.00015) |  |
| 11 | DJF+SON \| MAM+JJA | 2 | 0.01928 | +0.00027 (0.00016) | 1.67 | -0.00004 (0.00006) |  |
| 12 | DJF+SON \| MAM \| JJA | 3 | 0.01928 | +0.00027 (0.00016) | 1.72 | -0.00004 (0.00015) |  |
| 13 | all (A) | 1 | 0.01932 | +0.00031 (0.00016) | 1.93 | +0.00000 (0.00000) |  |
| 14 | SON \| rest | 2 | 0.01936 | +0.00035 (0.00016) | 2.27 | +0.00005 (0.00006) |  |
| 15 | MAM \| rest | 2 | 0.01939 | +0.00038 (0.00014) | 2.62 | +0.00007 (0.00004) |  |
| 16 | DJF+JJA \| MAM+SON | 2 | 0.01945 | +0.00044 (0.00016) | 2.82 | +0.00013 (0.00010) |  |
| 17 | DJF+JJA \| MAM \| SON | 3 | 0.01947 | +0.00046 (0.00015) | 3.08 | +0.00015 (0.00010) |  |

### 4.3 Combined score over the year and zone schemes

Both schemes of 4.2 on one scale. s_s = median over the 16 non-A groupings of the paired se of MSE_s(g) - MSE_s(A) in scheme s: s_year = 0.00017, s_zone = 0.00012 (rho^2). C(g) = (1/2) [(MSE_year(g) - MSE_year(A)) / s_year + (MSE_zone(g) - MSE_zone(A)) / s_zone], in units of a typical se; lower is better, A has C = 0. D = C - C(best). se_D = (1/2) [se_year(g, best) / s_year + se_zone(g, best) / s_zone] with the paired se of each scheme's MSE difference to the combined best; this assumes the two schemes' errors are fully correlated (conservative). se_D (indep) = (1/2) sqrt((se_year/s_year)^2 + (se_zone/s_zone)^2) is the value if they were independent (information only). Selected = fewest groups with D <= se_D (ties: lower C). The best of 17 on the same scores is optimistic.

| rank | grouping | groups | C | D | se_D | se_D (indep) | selected |
|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | -2.016 | 0.000 | 0.000 | 0.000 | best |
| 2 | JJA+SON \| DJF \| MAM | 3 | -1.963 | 0.053 | 0.711 | 0.517 |  |
| 3 | each (C) | 4 | -1.815 | 0.201 | 0.217 | 0.154 |  |
| 4 | DJF+MAM \| JJA+SON | 2 | -1.777 | 0.239 | 1.041 | 0.738 | simplest within 1 se_D |
| 5 | W1 Apr-Sep \| Oct-Mar | 2 | -1.721 | 0.295 | 0.927 | 0.659 |  |
| 6 | DJF \| rest | 2 | -1.701 | 0.315 | 0.885 | 0.637 |  |
| 7 | DJF+MAM \| JJA \| SON | 3 | -1.629 | 0.387 | 0.697 | 0.494 |  |
| 8 | MAM+JJA \| DJF \| SON | 3 | -1.284 | 0.732 | 0.725 | 0.522 |  |
| 9 | JJA \| rest | 2 | -1.166 | 0.850 | 0.880 | 0.623 |  |
| 10 | DJF+SON \| MAM \| JJA | 3 | -0.812 | 1.204 | 0.832 | 0.589 |  |
| 11 | W2 May-Oct \| Nov-Apr | 2 | -0.772 | 1.244 | 1.216 | 0.860 |  |
| 12 | DJF+SON \| MAM+JJA | 2 | -0.281 | 1.735 | 1.320 | 0.933 |  |
| 13 | all (A) | 1 | +0.000 | 2.016 | 1.585 | 1.121 |  |
| 14 | SON \| rest | 2 | +0.177 | 2.193 | 1.418 | 1.003 |  |
| 15 | DJF+JJA \| MAM+SON | 2 | +0.243 | 2.259 | 1.212 | 0.857 |  |
| 16 | MAM \| rest | 2 | +0.268 | 2.284 | 1.466 | 1.038 |  |
| 17 | DJF+JJA \| MAM \| SON | 3 | +0.444 | 2.460 | 1.194 | 0.845 |  |

Selected: DJF+MAM | JJA+SON (2 groups, C = -1.777).

This grouping is one of the 4.1 selections; its parameters are in the 4.1 parameter table.

