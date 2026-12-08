# ERCOT out-of-sample test, season-year 2025 (2025-09-01 .. 2026-08-31)

Cells using the most recent earlier year (cell missing from the memory window), summed over targets none and all levels/specs: 0

Predicted from fits up to 2024; seed 20261118, 500 circular 4-day block-bootstrap resamples; 69696 zone-hours, 8 zones pooled. rmse in MW of actual - predicted mean (dominated by large zones); log score is the mean log density per hour (per MW); coverage of the nominal 90% interval. Differences are variant - default, paired se.

| variant | rmse MW (se) | d rmse (se) | log score (se) | d log score (se) | cover 90% (se) | reading |
|---|---|---|---|---|---|---|
| default | 456.505 (22.002) | - | -7.288 (0.040) | - | 0.836 (0.009) | zone-specific, season, 4-hour blocks, last year |
| zones_nyca | 490.963 (20.848) | +34.458 (7.156) | -7.632 (0.037) | -0.344 (0.022) | 0.773 (0.007) | one region-wide parameter set |
| month | 458.869 (21.356) | +2.364 (2.036) | -7.444 (0.051) | -0.156 (0.024) | 0.802 (0.010) | month cells instead of season |
| allhours | 459.440 (22.096) | +2.936 (0.967) | -7.254 (0.034) | +0.034 (0.012) | 0.853 (0.009) | no hour-of-day breakdown |
| mem3 | 453.170 (23.353) | -3.335 (3.746) | -7.294 (0.032) | -0.006 (0.022) | 0.841 (0.008) | mean of last 3 years |
| memall | 460.594 (24.788) | +4.089 (5.402) | -7.365 (0.035) | -0.077 (0.025) | 0.815 (0.007) | mean of all past years |
| tail_ml | 456.505 (22.002) | +0.000 (0.000) | -7.291 (0.040) | -0.003 (0.002) | 0.826 (0.009) | 1/nu by ML instead of kurtosis |
| nobias | 471.994 (23.325) | +15.489 (4.604) | -7.453 (0.044) | -0.165 (0.013) | 0.795 (0.008) | bias 0, sigma from last year (original forecast) |
| oracle | 424.341 (23.113) | -32.164 (4.694) | -6.981 (0.029) | +0.307 (0.023) | 0.899 (0.008) | 2025's own fit (floor) |
| default_step | 456.505 (22.002) | +0.000 (0.000) | -7.254 (0.034) | +0.034 (0.009) | 0.871 (0.008) | default, sd inflated by the b step |
| sameday | 622.560 (24.044) | +166.055 (16.589) | -7.653 (0.053) | -0.365 (0.028) | 0.747 (0.010) | mean = last year's same-day block error |
| intraday | 139.027 (3.317) | -317.478 (19.332) | -6.594 (0.012) | +0.694 (0.043) | 0.996 (0.001) | default_step + r1 x error at t-1 (upper bound) |
| dayahead | 449.005 (21.465) | -7.500 (1.227) | -7.194 (0.032) | +0.094 (0.012) | 0.884 (0.008) | default_step + r_DA x error at hour 23 of D-2 |

## RMSE as % of mean actual load (original = nobias, modified = default)

| | original | modified |
|---|---|---|
| pooled (7173 MW mean per zone-hour) | 6.58% | 6.36% |
| NCENT (15957 MW) | 5.41% | 5.26% |

## Strictly out of sample

- Params: each 2024 cell uses only that cell's days (cell moments; ML 1/nu standardised per cell); harmonics, pooled tail and variation tables are not used.
- Step: year pairs up to 2023->2024 only (mean 6 pairs per cell, per zone x season x 4-h block, median step 0.35 sigma, noise-corrected and clipped at 0). Only the bias step enters the band.
- Same-day variant uses errors dated before 2025-09-01 (a same-day date absent from errors.parquet uses the preceding day).
- Load scale (all variants): L = predicted actual load F / (1 - exp(log_s) b), F the hour's own 2025 day-ahead forecast load (known at issue).
- Hours per RMSE: 69696 zone-hours pooled, 8712 per zone (363 of 365 days present).
- Sign convention: error = actual - forecast; modified forecast = forecast + predicted bias.

## Hour-to-hour error correction

Vintage: errors through the end of D-2 (lead 25 + h hours), the NYISO convention; not checked for ERCOT.

r = correlation of deviations from the (zone, season, 4-h block, season-year) cell mean, season-years 2017-2024; homogeneity chi2 over factor levels (r pooled over the other factors), circular block bootstrap of 4-day blocks stratified by (season, year), 4 factors, seed 20261118; pool a factor if p >= 0.01. Zones share days, so chi2 is rough (as in step_by_period.py).

| factor | r1 range | p (r1) | r_DA range | p (r_DA) |
|---|---|---|---|---|
| year | 0.936-0.960 | 0.0032 | 0.002-0.120 | 0.055 |
| zone | 0.910-0.959 | 5.3e-44 | 0.042-0.231 | 2.9e-14 |
| season | 0.944-0.956 | 0.0014 | 0.046-0.124 | 0.022 |
| block | 0.894-0.971 | 9.5e-155 | 0.035-0.157 | 1.6e-07 |

- r1: pooled over all cells 0.951; factors pooled by the rule: none; values used per kept cell range 0.555 to 0.987 (year not pooled: the 2024 value).
- r_DA: pooled over all cells 0.073; factors pooled by the rule: year, season; values used per kept cell range -0.000 to 0.268 (year not pooled: the 2024 value).

Lag sweep (lags.parquet): lag k is available day-ahead for hour h only if k >= 25 + h, so k <= 24 is an oracle lag (needs errors of D-1 or D) for every hour, 25 <= k <= 47 is available for hours h <= k - 25 only, and k >= 48 is available for all hours.

Per-zone scores: scores.parquet (variant, zone, metric, value, se).
