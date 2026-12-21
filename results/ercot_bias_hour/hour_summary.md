# Bias tracking by single hour (extension of bias_tracking / bias_hourblock)

Target: day t's error at hour h (local hour beginning), in units of the hour's sd for the calendar month (rms over years of the within-month-year sd of that hour's errors). Lag-2 rolling origin, test years 2020-2025, noise correction per hour (jointly with the source series each estimator draws on), year bootstrap (1000 replicates, seed 20261231; same draws in every hour). Pooled: Delta^2 averaged over the 24 hours (and all zones), then sqrt. Estimators: see the script docstring.

## Delta pooled over the 24 hours (hour-sd units)

| estimator | zones | total | Delta^2 - (c), zones | Delta^2 - (c), total |
|---|---|---|---|---|
| (f) hour c+e 14 | 0.489 ± 0.022 | 0.299 ± 0.010 | -0.0594 ± 0.0239 | -0.0115 ± 0.0130 |
| (f) hour c+e 30 | 0.532 ± 0.041 | 0.295 ± 0.021 | -0.0146 ± 0.0029 | -0.0143 ± 0.0023 |
| (h) hour curve+kernel e30 b=1 | 0.534 ± 0.040 | 0.295 ± 0.021 | -0.0126 ± 0.0035 | -0.0139 ± 0.0024 |
| (h) hour curve+kernel e30 b=2 | 0.543 ± 0.039 | 0.302 ± 0.022 | -0.0034 ± 0.0055 | -0.0098 ± 0.0034 |
| (g) hour curve+block e30 | 0.546 ± 0.037 | 0.304 ± 0.022 | -0.0003 ± 0.0020 | -0.0085 ± 0.0016 |
| (c) block c+e30 | 0.546 ± 0.038 | 0.318 ± 0.020 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 |
| (f) hour c+e 60 | 0.604 ± 0.054 | 0.319 ± 0.035 | +0.0673 ± 0.0242 | +0.0008 ± 0.0092 |
| (f) hour c+e 90 | 0.648 ± 0.059 | 0.335 ± 0.041 | +0.1222 ± 0.0352 | +0.0108 ± 0.0135 |
| (a) day c+e30 | 0.630 ± 0.033 | 0.442 ± 0.021 | +0.0991 ± 0.0082 | +0.0940 ± 0.0125 |

**Recommended: (f) hour c+e 14** (lowest pooled Delta^2, zones + total).

## Delta per hour (zones pooled / total)

| hour | (a) day c+e30 | (c) block c+e30 | (f) hour c+e 14 | (f) hour c+e 30 | (g) hour curve+block e30 |
|---|---|---|---|---|---|
| 0 | 0.640 / 0.331 | 0.611 / 0.352 | 0.507 / 0.280 | 0.569 / 0.285 | 0.589 / 0.289 |
| 1 | 0.658 / 0.452 | 0.555 / 0.326 | 0.502 / 0.302 | 0.557 / 0.325 | 0.558 / 0.325 |
| 2 | 0.700 / 0.569 | 0.533 / 0.362 | 0.503 / 0.319 | 0.548 / 0.347 | 0.541 / 0.349 |
| 3 | 0.738 / 0.632 | 0.545 / 0.397 | 0.498 / 0.322 | 0.539 / 0.355 | 0.537 / 0.361 |
| 4 | 0.754 / 0.694 | 0.584 / 0.424 | 0.513 / 0.323 | 0.561 / 0.358 | 0.571 / 0.409 |
| 5 | 0.752 / 0.705 | 0.569 / 0.374 | 0.512 / 0.322 | 0.566 / 0.354 | 0.575 / 0.372 |
| 6 | 0.736 / 0.677 | 0.579 / 0.367 | 0.515 / 0.343 | 0.579 / 0.378 | 0.583 / 0.363 |
| 7 | 0.698 / 0.614 | 0.577 / 0.349 | 0.500 / 0.327 | 0.563 / 0.349 | 0.570 / 0.325 |
| 8 | 0.610 / 0.482 | 0.634 / 0.423 | 0.485 / 0.312 | 0.531 / 0.318 | 0.601 / 0.360 |
| 9 | 0.721 / 0.586 | 0.587 / 0.427 | 0.520 / 0.344 | 0.576 / 0.377 | 0.601 / 0.428 |
| 10 | 0.683 / 0.473 | 0.559 / 0.351 | 0.512 / 0.327 | 0.561 / 0.331 | 0.569 / 0.346 |
| 11 | 0.568 / 0.318 | 0.534 / 0.294 | 0.496 / 0.300 | 0.518 / 0.252 | 0.549 / 0.275 |
| 12 | 0.550 / 0.290 | 0.523 / 0.250 | 0.475 / 0.301 | 0.499 / 0.234 | 0.501 / 0.228 |
| 13 | 0.574 / 0.320 | 0.516 / 0.212 | 0.481 / 0.296 | 0.517 / 0.234 | 0.520 / 0.213 |
| 14 | 0.574 / 0.371 | 0.497 / 0.255 | 0.473 / 0.293 | 0.505 / 0.255 | 0.504 / 0.257 |
| 15 | 0.582 / 0.364 | 0.526 / 0.271 | 0.470 / 0.281 | 0.511 / 0.254 | 0.527 / 0.270 |
| 16 | 0.594 / 0.330 | 0.518 / 0.262 | 0.458 / 0.270 | 0.504 / 0.246 | 0.529 / 0.256 |
| 17 | 0.572 / 0.278 | 0.491 / 0.247 | 0.454 / 0.272 | 0.493 / 0.244 | 0.493 / 0.246 |
| 18 | 0.539 / 0.226 | 0.478 / 0.242 | 0.452 / 0.274 | 0.481 / 0.239 | 0.476 / 0.231 |
| 19 | 0.560 / 0.197 | 0.535 / 0.265 | 0.466 / 0.267 | 0.500 / 0.230 | 0.535 / 0.234 |
| 20 | 0.591 / 0.195 | 0.544 / 0.212 | 0.489 / 0.261 | 0.536 / 0.229 | 0.547 / 0.204 |
| 21 | 0.556 / 0.183 | 0.523 / 0.208 | 0.477 / 0.260 | 0.524 / 0.228 | 0.527 / 0.211 |
| 22 | 0.532 / 0.230 | 0.515 / 0.261 | 0.470 / 0.275 | 0.504 / 0.253 | 0.519 / 0.266 |
| 23 | 0.535 / 0.280 | 0.541 / 0.320 | 0.486 / 0.288 | 0.519 / 0.281 | 0.549 / 0.322 |

## Converting to MW

Ratios of the month sds (rms over test-year cells): sd_hour / sd_day and sd_block / sd_day, sd_day the whole-day month sd of bias_tracking; zones mean / total. Also sd_day (rms over test-year cells) / whole-record sd of the hourly errors (case118's bus sds come from whole-record zone sds).

| ratio | all hours (rms) | hours 16-19 (rms) |
|---|---|---|
| sd_hour / sd_day | 0.953 / 0.967 | 1.149 / 1.210 |
| sd_block / sd_day | 0.961 / 0.972 | 1.158 / 1.214 |
| sd_day / whole-record sd | 0.793 / 0.909 | same |

**Delta_MW / sd_day** (= sqrt(mean over hours of Delta_h^2 (sd_h/sd_day)^2), month ratios rms) ± se, and Delta_MW / whole-record sd (times sd_day/whole-record):

| estimator | all hours: zones / total | hours 16-19: zones / total | all hours / whole-record sd: zones / total |
|---|---|---|---|
| (f) hour c+e 14 | 0.448 ± 0.018 / 0.283 ± 0.008 | 0.495 ± 0.018 / 0.328 ± 0.008 | 0.359 ± 0.015 / 0.257 ± 0.007 |
| (c) block c+e30 | 0.495 ± 0.034 / 0.288 ± 0.019 | 0.541 ± 0.041 / 0.307 ± 0.021 | 0.397 ± 0.027 / 0.261 ± 0.017 |
| (a) day c+e30 | 0.568 ± 0.032 / 0.383 ± 0.021 | 0.602 ± 0.061 / 0.322 ± 0.033 | 0.455 ± 0.026 / 0.348 ± 0.019 |

For comparison, the whole-day tracker's Delta in sd_day units is 0.200 (zones) / 0.146 (total) for the daily mean (bias_tracking summary.md); the hourly target adds each hour's own departure.

## Synthetic check (known hour shape)

bias_hour.synthetic_hours, 12 realisations (seeds 20261232..): 3 series (pooled over the first 2), beta_h(t) = 0.6 + 0.3 cos(2 pi h/24) + 0.2 sin(2 pi h/24) cos(season) + common slow level (AR(1), 120 days, sd 0.35) + block- and hour-specific slow departures (AR(1), 60 days, sd 0.12 each); noise variance 0.8, within a day a common part (30%) plus an AR(1) chain over hours (0.85), AR(2) across days, correlated 0.3 across series; day and block series are means of their hours, all sd factors 1. Exact: mean (beta_hat - beta_h)^2. Recovered - exact ± se over realisations.

| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |
|---|---|---|---|---|
| (f) hour c+e 14 | 0.258 | 0.249 | -0.0046 ± 0.0016 | -2.8 |
| (f) hour c+e 30 | 0.261 | 0.245 | -0.0080 ± 0.0027 | -2.9 |
| (h) hour curve+kernel e30 b=1 | 0.267 | 0.252 | -0.0081 ± 0.0027 | -2.9 |
| (g) hour curve+block e30 | 0.271 | 0.256 | -0.0081 ± 0.0027 | -3.0 |
| (h) hour curve+kernel e30 b=2 | 0.272 | 0.257 | -0.0079 ± 0.0028 | -2.8 |
| (c) block c+e30 | 0.276 | 0.260 | -0.0081 ± 0.0027 | -3.0 |
| (f) hour c+e 60 | 0.291 | 0.274 | -0.0094 ± 0.0036 | -2.6 |
| (f) hour c+e 90 | 0.313 | 0.297 | -0.0097 ± 0.0040 | -2.4 |
| (a) day c+e30 | 0.360 | 0.350 | -0.0070 ± 0.0035 | -2.0 |

max |z| = 3.0 over 9 estimators.

Run time: 112 s. No OPF solves.
