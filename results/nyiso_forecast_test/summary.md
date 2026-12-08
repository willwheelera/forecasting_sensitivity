# NYISO out-of-sample test, season-year 2025 (2025-03-01 .. 2026-02-28)

Predicted from fits up to 2024; seed 20261118, 500 circular 4-day block-bootstrap resamples; 95832 zone-hours, 11 zones pooled. rmse in MW of actual - predicted mean (dominated by large zones); log score is the mean log density per hour (per MW); coverage of the nominal 90% interval. Differences are variant - default, paired se.

| variant | rmse MW (se) | d rmse (se) | log score (se) | d log score (se) | cover 90% (se) | reading |
|---|---|---|---|---|---|---|
| default | 78.687 (4.123) | - | -5.378 (0.033) | - | 0.861 (0.006) | zone-specific, season, 4-hour blocks, last year |
| zones_nyca | 90.697 (3.779) | +12.010 (1.366) | -5.514 (0.030) | -0.136 (0.011) | 0.825 (0.006) | one region-wide parameter set |
| month | 79.376 (4.295) | +0.689 (0.370) | -5.423 (0.035) | -0.045 (0.009) | 0.842 (0.006) | month cells instead of season |
| allhours | 78.898 (4.126) | +0.211 (0.096) | -5.422 (0.029) | -0.044 (0.006) | 0.872 (0.005) | no hour-of-day breakdown |
| mem3 | 78.741 (4.259) | +0.054 (0.455) | -5.392 (0.034) | -0.014 (0.008) | 0.849 (0.006) | mean of last 3 years |
| memall | 82.129 (4.194) | +3.442 (0.780) | -5.570 (0.033) | -0.192 (0.012) | 0.817 (0.005) | mean of all past years |
| tail_ml | 78.687 (4.123) | +0.000 (0.000) | -5.383 (0.033) | -0.005 (0.001) | 0.856 (0.006) | 1/nu by ML instead of kurtosis |
| nobias | 87.772 (4.044) | +9.085 (1.431) | -5.683 (0.039) | -0.305 (0.028) | 0.772 (0.008) | bias 0, sigma from last year (original forecast) |
| oracle | 75.953 (4.386) | -2.734 (0.677) | -5.223 (0.029) | +0.155 (0.012) | 0.900 (0.005) | 2025's own fit (floor) |
| default_step | 78.687 (4.123) | +0.000 (0.000) | -5.356 (0.031) | +0.022 (0.003) | 0.885 (0.006) | default, sd inflated by the b step |
| sameday | 99.131 (4.739) | +20.444 (2.042) | -5.752 (0.040) | -0.374 (0.025) | 0.756 (0.008) | mean = last year's same-day block error |
| intraday | 28.504 (0.783) | -50.183 (3.616) | -4.840 (0.019) | +0.538 (0.021) | 0.991 (0.001) | default_step + r1 x error at t-1 (upper bound) |
| dayahead | 78.485 (4.070) | -0.202 (0.289) | -5.353 (0.031) | +0.025 (0.004) | 0.886 (0.006) | default_step + r_DA x error at hour 23 of D-2 |

## RMSE as % of mean actual load (original = nobias, modified = default)

| | original | modified |
|---|---|---|
| pooled (1581 MW mean per zone-hour) | 5.55% | 4.98% |
| NYC (5769 MW) | 2.98% | 2.91% |

## Strictly out of sample

- Params: each 2024 cell uses only that cell's days (cell moments; ML 1/nu standardised per cell); harmonics, pooled tail and variation tables are not used.
- Step: year pairs up to 2023->2024 only (mean 19 pairs per cell, per zone x season x 4-h block, median step 0.32 sigma, noise-corrected and clipped at 0). Only the bias step enters the band.
- Same-day variant uses errors dated before 2025-03-01 (a same-day date absent from errors.parquet uses the preceding day).
- Load scale (all variants): L = predicted actual load F / (1 - exp(log_s) b), F the hour's own 2025 day-ahead forecast load (known at issue).
- Hours per RMSE: 95832 zone-hours pooled, 8712 per zone (363 of 365 days present).
- Sign convention: error = actual - forecast; modified forecast = forecast + predicted bias.

## Hour-to-hour error correction

Vintage: errors.parquet holds the NYISO day-ahead forecast issued about 07:30 on D-1 for day D (data_prep/nyiso_download_errors.py), but simulations use only errors through the end of D-2 (hour 23 of D-2 is the newest known), a conservative full-day rule shared with forecast_gas and forecast_lag. Lead of hour h is 25 + h hours.

r = correlation of deviations from the (zone, season, 4-h block, season-year) cell mean, season-years 2005-2024; homogeneity chi2 over factor levels (r pooled over the other factors), circular block bootstrap of 4-day blocks stratified by (season, year), 4 factors, seed 20261118; pool a factor if p >= 0.01. Zones share days, so chi2 is rough (as in step_by_period.py).

| factor | r1 range | p (r1) | r_DA range | p (r_DA) |
|---|---|---|---|---|
| year | 0.920-0.960 | 2.3e-17 | 0.040-0.306 | 0.002 |
| zone | 0.831-0.952 | 0 | 0.099-0.212 | 9.3e-12 |
| season | 0.926-0.951 | 4.8e-31 | 0.102-0.205 | 0.065 |
| block | 0.884-0.964 | 4.8e-244 | 0.103-0.216 | 1.2e-07 |

- r1: pooled over all cells 0.943; factors pooled by the rule: none; values used per kept cell range 0.613 to 0.984 (year not pooled: the 2024 value).
- r_DA: pooled over all cells 0.131; factors pooled by the rule: season; values used per kept cell range -0.161 to 0.317 (year not pooled: the 2024 value).

Lag sweep (lags.parquet): lag k is available day-ahead for hour h only if k >= 25 + h, so k <= 24 is an oracle lag (needs errors of D-1 or D) for every hour, 25 <= k <= 47 is available for hours h <= k - 25 only, and k >= 48 is available for all hours.

Per-zone scores: scores.parquet (variant, zone, metric, value, se).
