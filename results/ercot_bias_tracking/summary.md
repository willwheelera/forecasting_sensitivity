# Tracking the current bias of the NYISO day-ahead load-forecast error

Daily x = mean over the day's hours of the error (actual - forecast, MW) / sd of the series in that calendar month (rms over years of the within-month-year sd of hourly errors), so x is in the units of b = bias/sd (params). all zones and the total (sum of the zones' hourly errors, in its own sd). 2017-09-01 to 2026-08-31; days with < 20 hours are missing (37 zone days, the spring DST days). Test years 2020-2025, rolling origin: the estimate for day t uses x through day t-2; anything fitted (seasonal curve, Kalman variances, shrinkage) uses years before the test year only. Targets: (i) x on day t; (ii) the mean of x over days t..t+29 (>= 25 present). All estimators are scored on the same days.

Delta^2 = E(beta_hat - beta_target)^2 = MSE - noise + cov. noise: variance of the target's own noise (eps of day t, or its 30-day mean). cov: 2 Cov(beta_hat, eps_target), nonzero because eps is autocorrelated and an estimator's weights on days t-2.. overlap its memory. Noise autocovariance gamma(h): autocovariance of x minus the all-years seasonal curve, minus the slow part (a quadratic in h fitted over lags 15-90 days, extrapolated), for h <= 14, zero beyond; from the test years. se: bootstrap over the 6 test years (1000 replicates, seed 20261201; the noise autocovariance is re-estimated in each). 'zones': Delta^2 averaged over all zones, then sqrt. Delta is at the calendar month's sd (fixed scale, not re-estimated). Reference: the case118 study's Delta_b = 0.46 (one-year change sd of b, season cells, pooled over zones).

## Noise of the daily mean

Zones pooled: noise variance gamma(0) = 1.023 (sd units^2), slow (bias) variance at lag 0 (the extrapolated line) = 0.461, autocovariance of x - curve at lag 0 = 1.484. tau_int = 1 + 2 sum_(k<=14) r_k = 2.60 (params: 2.93 ± 0.19 for b, whole day). total: gamma(0) = 0.677, tau_int = 1.79.

| lag k | 1 | 2 | 3 | 5 | 7 | 10 | 14 |
|---|---|---|---|---|---|---|---|
| r_k here, zones | 0.389 | 0.119 | 0.060 | 0.026 | 0.047 | 0.002 | 0.040 |
| r_k params (b) | 0.349 | 0.117 | 0.066 | 0.052 | 0.057 | 0.026 | 0.025 |
| r_k here, total | 0.400 | 0.052 | -0.037 | -0.020 | 0.002 | 0.003 | 0.018 |

Target noise variance (zones mean; total): (i) 1.023; 0.677. (ii) 0.083; 0.039.

## Delta by estimator

Delta ± se (sd units). MSE and noise for the zones pooled. Best per column in bold.

| estimator | (i) zones | (i) total | (ii) zones | (ii) total | (i) MSE zones | (i) cov zones | (ii) MSE zones | (ii) cov zones |
|---|---|---|---|---|---|---|---|---|
| zero | 1.129 ± 0.084 | 0.319 ± 0.041 | 1.118 ± 0.093 | 0.309 ± 0.028 | 2.297 | 0.0000 | 1.334 | 0.0000 |
| trail 7 | 0.560 ± 0.046 | 0.413 ± 0.041 | 0.623 ± 0.036 | 0.441 ± 0.032 | 1.232 | 0.1045 | 0.457 | 0.0146 |
| trail 30 | 0.408 ± 0.028 | 0.251 ± 0.034 | 0.472 ± 0.026 | 0.264 ± 0.007 | 1.161 | 0.0281 | 0.301 | 0.0041 |
| trail 90 | 0.479 ± 0.051 | 0.239 ± 0.032 | 0.522 ± 0.054 | 0.253 ± 0.028 | 1.242 | 0.0094 | 0.354 | 0.0014 |
| trail 365 | 0.581 ± 0.059 | 0.248 ± 0.049 | 0.574 ± 0.066 | 0.238 ± 0.042 | 1.358 | 0.0023 | 0.412 | 0.0003 |
| month last year | 0.824 ± 0.055 | 0.312 ± 0.042 | 0.820 ± 0.060 | 0.313 ± 0.038 | 1.702 | 0.0000 | 0.755 | 0.0000 |
| curve | 0.770 ± 0.065 | 0.289 ± 0.045 | 0.756 ± 0.067 | 0.275 ± 0.037 | 1.616 | 0.0000 | 0.654 | 0.0000 |
| ewma 3 | 0.499 ± 0.040 | 0.358 ± 0.042 | 0.570 ± 0.031 | 0.396 ± 0.027 | 1.168 | 0.1041 | 0.393 | 0.0147 |
| ewma 7 | 0.395 ± 0.028 | 0.257 ± 0.040 | 0.473 ± 0.024 | 0.292 ± 0.015 | 1.119 | 0.0604 | 0.297 | 0.0087 |
| ewma 14 | **0.370 ± 0.028** | 0.216 ± 0.036 | **0.442 ± 0.028** | 0.246 ± 0.008 | 1.124 | 0.0350 | 0.273 | 0.0051 |
| ewma 30 | 0.405 ± 0.042 | **0.207 ± 0.036** | 0.456 ± 0.043 | **0.229 ± 0.021** | 1.169 | 0.0179 | 0.288 | 0.0026 |
| ewma 60 | 0.462 ± 0.053 | 0.218 ± 0.042 | 0.489 ± 0.057 | 0.229 ± 0.034 | 1.227 | 0.0093 | 0.320 | 0.0014 |
| ewma 90 | 0.495 ± 0.057 | 0.226 ± 0.047 | 0.510 ± 0.062 | 0.230 ± 0.038 | 1.262 | 0.0063 | 0.342 | 0.0009 |
| ewma 180 | 0.555 ± 0.057 | 0.237 ± 0.055 | 0.556 ± 0.063 | 0.233 ± 0.043 | 1.327 | 0.0032 | 0.391 | 0.0005 |
| ewma 365 | 0.619 ± 0.053 | 0.247 ± 0.058 | 0.613 ± 0.060 | 0.238 ± 0.044 | 1.405 | 0.0016 | 0.458 | 0.0002 |
| curve+ewma 3 | 0.500 ± 0.040 | 0.358 ± 0.042 | 0.573 ± 0.030 | 0.397 ± 0.026 | 1.168 | 0.1041 | 0.396 | 0.0147 |
| curve+ewma 7 | 0.396 ± 0.027 | 0.258 ± 0.040 | 0.477 ± 0.021 | 0.296 ± 0.015 | 1.119 | 0.0604 | 0.302 | 0.0087 |
| curve+ewma 14 | 0.373 ± 0.027 | 0.218 ± 0.037 | 0.448 ± 0.023 | 0.255 ± 0.006 | 1.127 | 0.0350 | 0.278 | 0.0051 |
| curve+ewma 30 | 0.408 ± 0.037 | 0.216 ± 0.034 | 0.461 ± 0.035 | 0.244 ± 0.019 | 1.172 | 0.0179 | 0.292 | 0.0026 |
| curve+ewma 60 | 0.466 ± 0.047 | 0.233 ± 0.036 | 0.493 ± 0.047 | 0.248 ± 0.029 | 1.231 | 0.0093 | 0.324 | 0.0014 |
| curve+ewma 90 | 0.502 ± 0.051 | 0.243 ± 0.039 | 0.516 ± 0.052 | 0.251 ± 0.034 | 1.268 | 0.0063 | 0.348 | 0.0009 |
| curve+ewma 180 | 0.566 ± 0.052 | 0.255 ± 0.045 | 0.566 ± 0.055 | 0.253 ± 0.038 | 1.339 | 0.0032 | 0.403 | 0.0005 |
| curve+ewma 365 | 0.631 ± 0.050 | 0.264 ± 0.047 | 0.625 ± 0.053 | 0.257 ± 0.039 | 1.420 | 0.0016 | 0.473 | 0.0002 |
| shrink | 0.431 ± 0.028 | 0.233 ± 0.038 | 0.517 ± 0.069 | 0.260 ± 0.034 | 1.142 | 0.0661 | 0.347 | 0.0034 |
| reg30 | 0.424 ± 0.050 | 0.240 ± 0.042 | 0.515 ± 0.074 | 0.271 ± 0.033 | 1.183 | 0.0191 | 0.346 | 0.0020 |
| reg3 | 0.427 ± 0.056 | 0.236 ± 0.041 | 0.531 ± 0.069 | 0.266 ± 0.033 | 1.187 | 0.0183 | 0.363 | 0.0019 |
| blup | 0.530 ± 0.059 | 0.257 ± 0.045 | 0.536 ± 0.058 | 0.252 ± 0.035 | 1.283 | 0.0197 | 0.368 | 0.0024 |
| kalman | nan ± nan | 0.229 ± 0.035 | nan ± nan | 0.246 ± 0.028 | 1.133 | nan | 0.325 | nan |

**Paired differences in Delta^2 against the best estimator of each column** (bootstrap se; same replicates), for the leading estimators:

| estimator | (i) zones | (i) total | (ii) zones | (ii) total |
|---|---|---|---|---|
| ewma 14 | +0.0000 ± 0.0000 | +0.0036 ± 0.0085 | +0.0000 ± 0.0000 | +0.0082 ± 0.0075 |
| curve+ewma 14 | +0.0021 ± 0.0029 | +0.0047 ± 0.0090 | +0.0055 ± 0.0068 | +0.0126 ± 0.0090 |
| ewma 30 | +0.0270 ± 0.0184 | +0.0000 ± 0.0000 | +0.0130 ± 0.0181 | +0.0000 ± 0.0000 |
| curve+ewma 30 | +0.0300 ± 0.0163 | +0.0036 ± 0.0042 | +0.0169 ± 0.0135 | +0.0072 ± 0.0071 |
| ewma 7 | +0.0194 ± 0.0162 | +0.0232 ± 0.0175 | +0.0281 ± 0.0140 | +0.0329 ± 0.0157 |
| curve+ewma 7 | +0.0203 ± 0.0164 | +0.0234 ± 0.0177 | +0.0327 ± 0.0157 | +0.0353 ± 0.0161 |
| trail 30 | +0.0295 ± 0.0057 | +0.0199 ± 0.0132 | +0.0271 ± 0.0054 | +0.0172 ± 0.0109 |
| reg30 | +0.0426 ± 0.0249 | +0.0148 ± 0.0088 | +0.0703 ± 0.0618 | +0.0212 ± 0.0103 |

**Recommended: kalman** (lowest Delta^2 summed over the four columns; then ewma 14, curve+ewma 14, ewma 30).

**Delta per zone** (± se), leading estimators. Zones pooled without MHKVL in the last row.

| zone | kalman (i) | kalman (ii) | blup (i) | blup (ii) | reg3 (i) | reg3 (ii) |
|---|---|---|---|---|---|---|
| COAST | 0.319 ± 0.091 | 0.393 ± 0.088 | 0.371 ± 0.081 | 0.398 ± 0.081 | 0.323 ± 0.092 | 0.384 ± 0.084 |
| EAST | 0.359 ± 0.037 | 0.387 ± 0.025 | 0.415 ± 0.056 | 0.417 ± 0.037 | 0.382 ± 0.036 | 0.432 ± 0.042 |
| FWEST | 0.789 ± 0.083 | 0.910 ± 0.114 | 0.920 ± 0.121 | 0.926 ± 0.115 | 0.712 ± 0.108 | 0.821 ± 0.138 |
| NCENT | nan ± nan | nan ± nan | 0.185 ± 0.061 | 0.190 ± 0.049 | 0.186 ± 0.054 | 0.204 ± 0.047 |
| NORTH | 0.538 ± 0.052 | 0.705 ± 0.136 | 0.869 ± 0.165 | 0.859 ± 0.170 | 0.633 ± 0.138 | 0.911 ± 0.188 |
| SCENT | 0.210 ± 0.070 | 0.271 ± 0.012 | 0.258 ± 0.048 | 0.281 ± 0.015 | 0.226 ± 0.067 | 0.285 ± 0.019 |
| SOUTH | 0.214 ± 0.093 | 0.264 ± 0.068 | 0.280 ± 0.118 | 0.288 ± 0.074 | 0.240 ± 0.100 | 0.278 ± 0.075 |
| WEST | 0.373 ± 0.062 | 0.419 ± 0.086 | 0.392 ± 0.049 | 0.420 ± 0.083 | 0.399 ± 0.093 | 0.467 ± 0.126 |
| total | 0.229 ± 0.035 | 0.246 ± 0.028 | 0.257 ± 0.045 | 0.252 ± 0.035 | 0.236 ± 0.041 | 0.266 ± 0.033 |
| zones ex MHKVL | 0.442 | 0.527 | 0.530 | 0.536 | 0.427 | 0.531 |

## Between-zone correlation of the estimation errors

rbar = mean over the 55 zone pairs of Delta_zw / mean over all zones of Delta_zz, Delta_zw the covariance of beta_hat - beta between zones, from the cross-products of the errors with the same noise correction (noise cross-covariances from the same slow/noise split). It is the r of an equicorrelated model with Delta^2 the zones' mean.

| estimator | (i) rbar | (ii) rbar |
|---|---|---|
| kalman | nan ± nan | nan ± nan |
| ewma 14 | 0.037 ± 0.041 | 0.048 ± 0.032 |
| curve+ewma 14 | 0.021 ± 0.046 | 0.021 ± 0.037 |
| ewma 30 | 0.020 ± 0.039 | 0.033 ± 0.032 |
| curve+ewma 30 | -0.013 ± 0.050 | -0.010 ± 0.040 |
| ewma 7 | 0.055 ± 0.043 | 0.063 ± 0.029 |
| curve+ewma 7 | 0.050 ± 0.045 | 0.048 ± 0.031 |
| trail 30 | 0.045 ± 0.036 | 0.047 ± 0.033 |
| reg30 | -0.012 ± 0.036 | -0.036 ± 0.033 |

## Kalman model: its own split and calibration

Per test year and series the model x - curve = a + e (a AR(1), e AR(2)) is fitted by Whittle likelihood on the training years. Medians over test years, then mean over zones (total separate). Calibration: realised MSE of the model's prediction of x (target i) or of the 30-day mean (ii), including the predictable part of e, against the model's predictive variance, on the evaluation days. Model Delta^2: the model's posterior variance of a (its own signal/noise split), against the nonparametric Delta^2 for the same estimator.

| series | phi_a | slow sd | a innovation sd | noise var (model) | noise var (nonparam.) | noise var 30-day (model) | noise var 30-day (nonparam.) |
|---|---|---|---|---|---|---|---|
| zones | 0.9791 | 0.655 | 0.1289 | 0.737 | 1.023 | 0.0454 | 0.0828 |
| total | 0.9637 | 0.229 | 0.0612 | 0.661 | 0.677 | 0.0415 | 0.0392 |

| target | series | realised MSE of x | predicted MSE of x | ratio | model Delta^2 | nonparametric Delta^2 (kalman) |
|---|---|---|---|---|---|---|
| i | zones | 1.1149 | 0.8090 | 1.378 | 0.1114 | nan |
| i | total | 0.7231 | 0.6871 | 1.053 | 0.0345 | 0.0524 |
| ii | zones | 0.3236 | 0.1850 | 1.750 | 0.1401 | nan |
| ii | total | 0.0995 | 0.0649 | 1.533 | 0.0245 | 0.0605 |

**Shrinkage weights** (median over test years; zones mean, total): 
- target i: w = 0.59, 0.29; window n (most common) = 14 days.
- target ii: w = 0.53, 0.29; window n (most common) = 90 days.

## Robustness of Delta to the noise window M (lags 0..M are noise)

| M (days) | kalman (i) zones / total | kalman (ii) zones / total | trail 30 (i) zones / total | trail 30 (ii) zones / total |
|---|---|---|---|---|
| 7 | nan / 0.228 | nan / 0.247 | 0.401 / 0.247 | 0.473 / 0.263 |
| 10 | nan / 0.227 | nan / 0.249 | 0.404 / 0.243 | 0.472 / 0.265 |
| 14 | nan / 0.229 | nan / 0.246 | 0.408 / 0.251 | 0.472 / 0.264 |
| 21 | nan / 0.227 | nan / 0.247 | 0.410 / 0.242 | 0.471 / 0.261 |

## Between-zone correlation of the bias estimation errors against distance

Skipped: size-attenuation model fitted for NYISO only (no results/<DATASET>_distance/shapes.parquet).


## Synthetic check (known bias)

bias_tracking.synthetic, 30 realisations (seeds 20261202..20261231): 4 series (the last stands in for the total), season-years 2017-2025 daily, beta = 0.6 + 0.3 cos(season) + AR(1) (time constant 120 days, sd 0.35, correlated 0.4 across series), eps AR(2) (0.45, -0.10), variance 0.5, correlated 0.3. Same pipeline and test years. Exact: mean (beta_hat - beta_target)^2 with the true beta, same days. Pooled over the first 3 series. Columns: mean over realisations; recovered - exact ± its se over realisations; sd over realisations of the recovered Delta against the mean bootstrap se (200 replicates each); rbar.

| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|---|---|
| zero | i | 0.748 | 0.748 | +0.0005 ± 0.0047 | +0.1 | 0.085 | 0.060 | 0.857 | 0.862 |
| trail 30 | i | 0.239 | 0.238 | -0.0003 ± 0.0010 | -0.3 | 0.012 | 0.012 | 0.386 | 0.393 |
| month last year | i | 0.522 | 0.523 | +0.0005 ± 0.0040 | +0.1 | 0.077 | 0.046 | 0.410 | 0.409 |
| curve | i | 0.392 | 0.391 | -0.0008 ± 0.0029 | -0.3 | 0.050 | 0.044 | 0.411 | 0.422 |
| ewma 14 | i | 0.224 | 0.223 | -0.0004 ± 0.0010 | -0.4 | 0.012 | 0.012 | 0.424 | 0.443 |
| curve+ewma 30 | i | 0.226 | 0.225 | -0.0004 ± 0.0014 | -0.3 | 0.023 | 0.020 | 0.372 | 0.400 |
| shrink | i | 0.238 | 0.238 | -0.0001 ± 0.0015 | -0.1 | 0.025 | 0.023 | 0.346 | 0.369 |
| reg30 | i | 0.229 | 0.228 | -0.0002 ± 0.0013 | -0.1 | 0.020 | 0.020 | 0.364 | 0.384 |
| reg3 | i | 0.236 | 0.235 | -0.0006 ± 0.0014 | -0.4 | 0.026 | 0.024 | 0.358 | 0.377 |
| blup | i | 0.237 | 0.235 | -0.0009 ± 0.0009 | -0.9 | 0.028 | 0.020 | 0.302 | 0.321 |
| kalman | i | 0.219 | 0.218 | -0.0002 ± 0.0012 | -0.2 | 0.019 | 0.019 | 0.350 | 0.377 |
| zero | ii | 0.742 | 0.742 | +0.0004 ± 0.0041 | +0.1 | 0.086 | 0.059 | 0.866 | 0.869 |
| trail 30 | ii | 0.285 | 0.285 | -0.0003 ± 0.0013 | -0.2 | 0.018 | 0.017 | 0.459 | 0.474 |
| month last year | ii | 0.513 | 0.514 | +0.0012 ± 0.0037 | +0.3 | 0.078 | 0.044 | 0.410 | 0.407 |
| curve | ii | 0.380 | 0.380 | -0.0005 ± 0.0024 | -0.2 | 0.050 | 0.043 | 0.410 | 0.415 |
| ewma 14 | ii | 0.273 | 0.272 | -0.0006 ± 0.0014 | -0.4 | 0.020 | 0.017 | 0.499 | 0.515 |
| curve+ewma 30 | ii | 0.255 | 0.255 | -0.0001 ± 0.0013 | -0.1 | 0.026 | 0.021 | 0.376 | 0.397 |
| shrink | ii | 0.264 | 0.264 | -0.0002 ± 0.0015 | -0.1 | 0.030 | 0.026 | 0.357 | 0.374 |
| reg30 | ii | 0.257 | 0.257 | +0.0000 ± 0.0014 | +0.0 | 0.027 | 0.024 | 0.374 | 0.394 |
| reg3 | ii | 0.270 | 0.269 | -0.0004 ± 0.0015 | -0.3 | 0.033 | 0.027 | 0.359 | 0.372 |
| blup | ii | 0.257 | 0.257 | +0.0001 ± 0.0014 | +0.1 | 0.029 | 0.024 | 0.355 | 0.371 |
| kalman | ii | 0.249 | 0.249 | -0.0001 ± 0.0014 | -0.1 | 0.025 | 0.023 | 0.359 | 0.380 |

All 56 rows: max |z| = 1.0; recovered - exact Delta^2 ranges -0.0031 to +0.0012 (mean -0.0005). The remaining small negative offset is the quadratic extrapolation of the slow autocovariance to lag 0 (a line gave about -0.004). The bootstrap over 6 years understates the se: mean boot se / sd over realisations = 0.84 (median over rows), so the se in the tables above are likely ~16% low.

Run time: 23 s (estimators on the NYISO data 2 s). No OPF solves.
