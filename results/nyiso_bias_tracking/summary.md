# Tracking the current bias of the NYISO day-ahead load-forecast error

Daily x = mean over the day's hours of the error (actual - forecast, MW) / sd of the series in that calendar month (rms over years of the within-month-year sd of hourly errors), so x is in the units of b = bias/sd (params). all zones and the total (sum of the zones' hourly errors, in its own sd). 2005-03-01 to 2026-02-28; days with < 20 hours are missing (43 zone days, the spring DST days). Test years 2008-2025, rolling origin: the estimate for day t uses x through day t-2; anything fitted (seasonal curve, Kalman variances, shrinkage) uses years before the test year only. Targets: (i) x on day t; (ii) the mean of x over days t..t+29 (>= 25 present). All estimators are scored on the same days.

Delta^2 = E(beta_hat - beta_target)^2 = MSE - noise + cov. noise: variance of the target's own noise (eps of day t, or its 30-day mean). cov: 2 Cov(beta_hat, eps_target), nonzero because eps is autocorrelated and an estimator's weights on days t-2.. overlap its memory. Noise autocovariance gamma(h): autocovariance of x minus the all-years seasonal curve, minus the slow part (a quadratic in h fitted over lags 15-90 days, extrapolated), for h <= 14, zero beyond; from the test years. se: bootstrap over the 18 test years (1000 replicates, seed 20261201; the noise autocovariance is re-estimated in each). 'zones': Delta^2 averaged over all zones, then sqrt. Delta is at the calendar month's sd (fixed scale, not re-estimated). Reference: the case118 study's Delta_b = 0.34 (one-year change sd of b, season cells, pooled over zones).

## Noise of the daily mean

Zones pooled: noise variance gamma(0) = 0.521 (sd units^2), slow (bias) variance at lag 0 (the extrapolated line) = 0.168, autocovariance of x - curve at lag 0 = 0.689. tau_int = 1 + 2 sum_(k<=14) r_k = 2.23 (params: 2.33 ± 0.31 for b, whole day). total: gamma(0) = 0.489, tau_int = 2.47.

| lag k | 1 | 2 | 3 | 5 | 7 | 10 | 14 |
|---|---|---|---|---|---|---|---|
| r_k here, zones | 0.500 | 0.161 | 0.061 | -0.004 | -0.035 | -0.015 | 0.029 |
| r_k params (b) | 0.431 | 0.138 | 0.058 | 0.021 | -0.000 | 0.000 | 0.029 |
| r_k here, total | 0.518 | 0.174 | 0.058 | -0.013 | -0.036 | 0.004 | 0.050 |

Target noise variance (zones mean; total): (i) 0.521; 0.489. (ii) 0.038; 0.039.

## Delta by estimator

Delta ± se (sd units). MSE and noise for the zones pooled. Best per column in bold.

| estimator | (i) zones | (i) total | (ii) zones | (ii) total | (i) MSE zones | (i) cov zones | (ii) MSE zones | (ii) cov zones |
|---|---|---|---|---|---|---|---|---|
| zero | 1.129 ± 0.038 | 1.009 ± 0.029 | 1.126 ± 0.037 | 1.010 ± 0.028 | 1.795 | 0.0000 | 1.305 | 0.0000 |
| trail 7 | 0.412 ± 0.019 | 0.394 ± 0.037 | 0.437 ± 0.019 | 0.408 ± 0.034 | 0.673 | 0.0183 | 0.232 | -0.0023 |
| trail 30 | 0.249 ± 0.013 | 0.214 ± 0.011 | 0.291 ± 0.016 | 0.257 ± 0.008 | 0.580 | 0.0039 | 0.124 | -0.0003 |
| trail 90 | 0.298 ± 0.022 | 0.272 ± 0.014 | 0.336 ± 0.025 | 0.336 ± 0.013 | 0.609 | 0.0013 | 0.152 | -0.0001 |
| trail 365 | 0.380 ± 0.039 | 0.348 ± 0.020 | 0.378 ± 0.041 | 0.348 ± 0.018 | 0.666 | 0.0003 | 0.181 | -0.0000 |
| month last year | 0.484 ± 0.058 | 0.245 ± 0.041 | 0.485 ± 0.059 | 0.282 ± 0.027 | 0.756 | 0.0000 | 0.274 | 0.0000 |
| curve | 0.441 ± 0.052 | 0.173 ± 0.047 | 0.432 ± 0.051 | 0.175 ± 0.035 | 0.716 | 0.0000 | 0.225 | 0.0000 |
| ewma 3 | 0.358 ± 0.015 | 0.340 ± 0.029 | 0.387 ± 0.016 | 0.358 ± 0.025 | 0.611 | 0.0385 | 0.189 | -0.0010 |
| ewma 7 | 0.263 ± 0.011 | 0.239 ± 0.017 | 0.302 ± 0.013 | 0.272 ± 0.011 | 0.576 | 0.0147 | 0.130 | -0.0008 |
| ewma 14 | 0.232 ± 0.012 | 0.202 ± 0.007 | 0.278 ± 0.016 | 0.254 ± 0.007 | 0.568 | 0.0067 | 0.116 | -0.0004 |
| ewma 30 | 0.253 ± 0.019 | 0.233 ± 0.011 | 0.295 ± 0.022 | 0.292 ± 0.011 | 0.583 | 0.0029 | 0.126 | -0.0002 |
| ewma 60 | 0.299 ± 0.026 | 0.291 ± 0.015 | 0.325 ± 0.028 | 0.334 ± 0.014 | 0.609 | 0.0014 | 0.144 | -0.0001 |
| ewma 90 | 0.323 ± 0.029 | 0.314 ± 0.017 | 0.340 ± 0.032 | 0.347 ± 0.015 | 0.625 | 0.0009 | 0.154 | -0.0001 |
| ewma 180 | 0.357 ± 0.035 | 0.335 ± 0.019 | 0.362 ± 0.037 | 0.352 ± 0.017 | 0.649 | 0.0005 | 0.170 | -0.0000 |
| ewma 365 | 0.387 ± 0.040 | 0.344 ± 0.021 | 0.385 ± 0.040 | 0.352 ± 0.018 | 0.671 | 0.0002 | 0.187 | -0.0000 |
| curve+ewma 3 | 0.357 ± 0.015 | 0.339 ± 0.029 | 0.382 ± 0.016 | 0.343 ± 0.026 | 0.611 | 0.0385 | 0.185 | -0.0010 |
| curve+ewma 7 | 0.260 ± 0.011 | 0.232 ± 0.017 | 0.290 ± 0.014 | 0.238 ± 0.013 | 0.574 | 0.0147 | 0.123 | -0.0008 |
| curve+ewma 14 | 0.222 ± 0.013 | 0.171 ± 0.009 | 0.256 ± 0.018 | 0.183 ± 0.013 | 0.564 | 0.0067 | 0.104 | -0.0004 |
| curve+ewma 30 | 0.226 ± 0.021 | 0.136 ± 0.021 | 0.254 ± 0.025 | 0.152 ± 0.022 | 0.570 | 0.0029 | 0.103 | -0.0002 |
| curve+ewma 60 | 0.256 ± 0.030 | 0.129 ± 0.038 | 0.273 ± 0.033 | 0.145 ± 0.031 | 0.586 | 0.0014 | 0.113 | -0.0001 |
| curve+ewma 90 | 0.277 ± 0.034 | 0.133 ± 0.043 | 0.287 ± 0.037 | 0.146 ± 0.033 | 0.597 | 0.0009 | 0.121 | -0.0001 |
| curve+ewma 180 | 0.311 ± 0.040 | 0.144 ± 0.047 | 0.312 ± 0.041 | 0.154 ± 0.035 | 0.618 | 0.0005 | 0.136 | -0.0000 |
| curve+ewma 365 | 0.344 ± 0.044 | 0.155 ± 0.048 | 0.340 ± 0.044 | 0.161 ± 0.036 | 0.639 | 0.0002 | 0.154 | -0.0000 |
| shrink | 0.228 ± 0.011 | 0.149 ± 0.029 | 0.259 ± 0.019 | 0.143 ± 0.034 | 0.569 | 0.0048 | 0.105 | -0.0003 |
| reg30 | 0.224 ± 0.015 | 0.137 ± 0.036 | 0.265 ± 0.021 | 0.158 ± 0.034 | 0.570 | 0.0019 | 0.108 | -0.0001 |
| reg3 | 0.219 ± 0.017 | 0.138 ± 0.036 | 0.256 ± 0.022 | 0.151 ± 0.034 | 0.568 | 0.0017 | 0.104 | -0.0001 |
| blup | 0.235 ± 0.014 | 0.131 ± 0.051 | 0.254 ± 0.018 | 0.155 ± 0.033 | 0.568 | 0.0091 | 0.103 | -0.0001 |
| kalman | **0.204 ± 0.017** | **0.126 ± 0.043** | **0.249 ± 0.018** | **0.142 ± 0.033** | 0.553 | 0.0099 | 0.100 | 0.0000 |

**Paired differences in Delta^2 against the best estimator of each column** (bootstrap se; same replicates), for the leading estimators:

| estimator | (i) zones | (i) total | (ii) zones | (ii) total |
|---|---|---|---|---|
| kalman | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 |
| reg3 | +0.0066 ± 0.0038 | +0.0032 ± 0.0025 | +0.0033 ± 0.0041 | +0.0027 ± 0.0022 |
| curve+ewma 14 | +0.0077 ± 0.0061 | +0.0135 ± 0.0091 | +0.0033 ± 0.0030 | +0.0132 ± 0.0061 |
| curve+ewma 30 | +0.0097 ± 0.0071 | +0.0026 ± 0.0047 | +0.0025 ± 0.0053 | +0.0029 ± 0.0035 |
| shrink | +0.0106 ± 0.0031 | +0.0064 ± 0.0029 | +0.0047 ± 0.0019 | +0.0003 ± 0.0007 |
| blup | +0.0138 ± 0.0076 | +0.0015 ± 0.0037 | +0.0026 ± 0.0025 | +0.0037 ± 0.0014 |
| reg30 | +0.0086 ± 0.0030 | +0.0029 ± 0.0015 | +0.0079 ± 0.0024 | +0.0048 ± 0.0021 |
| ewma 14 | +0.0121 ± 0.0062 | +0.0249 ± 0.0094 | +0.0151 ± 0.0038 | +0.0445 ± 0.0070 |

**Recommended: kalman** (lowest Delta^2 summed over the four columns; then reg3, curve+ewma 30, blup).

**Delta per zone** (± se), leading estimators. Zones pooled without MHKVL in the last row.

| zone | kalman (i) | kalman (ii) | blup (i) | blup (ii) | reg3 (i) | reg3 (ii) |
|---|---|---|---|---|---|---|
| CAPITL | 0.173 ± 0.021 | 0.197 ± 0.021 | 0.206 ± 0.034 | 0.215 ± 0.027 | 0.184 ± 0.018 | 0.207 ± 0.021 |
| CENTRL | 0.216 ± 0.015 | 0.226 ± 0.019 | 0.247 ± 0.028 | 0.224 ± 0.021 | 0.226 ± 0.019 | 0.234 ± 0.022 |
| DUNWOD | 0.157 ± 0.033 | 0.166 ± 0.027 | 0.171 ± 0.026 | 0.166 ± 0.028 | 0.167 ± 0.029 | 0.175 ± 0.026 |
| GENESE | 0.207 ± 0.022 | 0.227 ± 0.022 | 0.233 ± 0.028 | 0.232 ± 0.022 | 0.219 ± 0.025 | 0.239 ± 0.026 |
| HUDVL | 0.139 ± 0.049 | 0.152 ± 0.041 | 0.178 ± 0.052 | 0.162 ± 0.041 | 0.143 ± 0.040 | 0.153 ± 0.041 |
| LONGIL | 0.000 ± 0.070 | 0.063 ± 0.067 | 0.000 ± 0.053 | 0.000 ± 0.056 | 0.000 ± 0.066 | 0.000 ± 0.061 |
| MHKVL | 0.337 ± 0.009 | 0.425 ± 0.025 | 0.354 ± 0.027 | 0.377 ± 0.025 | 0.322 ± 0.019 | 0.400 ± 0.032 |
| MILLWD | 0.136 ± 0.036 | 0.139 ± 0.028 | 0.139 ± 0.031 | 0.116 ± 0.023 | 0.146 ± 0.048 | 0.158 ± 0.049 |
| NORTH | 0.377 ± 0.058 | 0.478 ± 0.099 | 0.473 ± 0.046 | 0.548 ± 0.088 | 0.413 ± 0.084 | 0.517 ± 0.118 |
| NYC | 0.126 ± 0.052 | 0.137 ± 0.041 | 0.000 ± 0.067 | 0.134 ± 0.037 | 0.140 ± 0.055 | 0.138 ± 0.039 |
| WEST | 0.194 ± 0.030 | 0.201 ± 0.024 | 0.210 ± 0.034 | 0.193 ± 0.021 | 0.197 ± 0.028 | 0.201 ± 0.022 |
| total | 0.126 ± 0.043 | 0.142 ± 0.033 | 0.131 ± 0.051 | 0.155 ± 0.033 | 0.138 ± 0.036 | 0.151 ± 0.034 |
| zones ex MHKVL | 0.185 | 0.224 | 0.220 | 0.239 | 0.206 | 0.236 |

## Between-zone correlation of the estimation errors

rbar = mean over the 55 zone pairs of Delta_zw / mean over all zones of Delta_zz, Delta_zw the covariance of beta_hat - beta between zones, from the cross-products of the errors with the same noise correction (noise cross-covariances from the same slow/noise split). It is the r of an equicorrelated model with Delta^2 the zones' mean.

| estimator | (i) rbar | (ii) rbar |
|---|---|---|
| kalman | 0.127 ± 0.063 | 0.105 ± 0.046 |
| reg3 | 0.130 ± 0.064 | 0.112 ± 0.055 |
| curve+ewma 14 | 0.191 ± 0.036 | 0.173 ± 0.040 |
| curve+ewma 30 | 0.152 ± 0.058 | 0.144 ± 0.053 |
| shrink | 0.124 ± 0.046 | 0.098 ± 0.051 |
| blup | 0.122 ± 0.046 | 0.099 ± 0.042 |
| reg30 | 0.115 ± 0.054 | 0.093 ± 0.043 |
| ewma 14 | 0.230 ± 0.035 | 0.250 ± 0.042 |

## Kalman model: its own split and calibration

Per test year and series the model x - curve = a + e (a AR(1), e AR(2)) is fitted by Whittle likelihood on the training years. Medians over test years, then mean over zones (total separate). Calibration: realised MSE of the model's prediction of x (target i) or of the 30-day mean (ii), including the predictable part of e, against the model's predictive variance, on the evaluation days. Model Delta^2: the model's posterior variance of a (its own signal/noise split), against the nonparametric Delta^2 for the same estimator.

| series | phi_a | slow sd | a innovation sd | noise var (model) | noise var (nonparam.) | noise var 30-day (model) | noise var 30-day (nonparam.) |
|---|---|---|---|---|---|---|---|
| zones | 0.9907 | 0.380 | 0.0595 | 0.538 | 0.521 | 0.0449 | 0.0383 |
| total | 0.9927 | 0.162 | 0.0179 | 0.536 | 0.489 | 0.0439 | 0.0385 |

| target | series | realised MSE of x | predicted MSE of x | ratio | model Delta^2 | nonparametric Delta^2 (kalman) |
|---|---|---|---|---|---|---|
| i | zones | 0.5433 | 0.5519 | 0.984 | 0.0479 | 0.0415 |
| i | total | 0.4890 | 0.5398 | 0.906 | 0.0229 | 0.0158 |
| ii | zones | 0.1002 | 0.0954 | 1.050 | 0.0513 | 0.0621 |
| ii | total | 0.0583 | 0.0600 | 0.972 | 0.0157 | 0.0202 |

**Shrinkage weights** (median over test years; zones mean, total): 
- target i: w = 0.56, 0.30; window n (most common) = 14 days.
- target ii: w = 0.55, 0.31; window n (most common) = 90 days.

## Robustness of Delta to the noise window M (lags 0..M are noise)

| M (days) | kalman (i) zones / total | kalman (ii) zones / total | trail 30 (i) zones / total | trail 30 (ii) zones / total |
|---|---|---|---|---|
| 7 | 0.206 / 0.125 | 0.246 / 0.143 | 0.254 / 0.209 | 0.289 / 0.256 |
| 10 | 0.203 / 0.122 | 0.250 / 0.150 | 0.246 / 0.203 | 0.292 / 0.259 |
| 14 | 0.204 / 0.126 | 0.249 / 0.142 | 0.249 / 0.214 | 0.291 / 0.257 |
| 21 | 0.203 / 0.126 | 0.249 / 0.142 | 0.249 / 0.215 | 0.292 / 0.258 |

## Between-zone correlation of the bias estimation errors against distance (target i)

Per zone pair: corr = Delta_zw / sqrt(Delta_zz Delta_ww), Delta_zw = cross MSE - noise cross-covariance + estimator-noise cross terms (as for the pooled rbar). se: half the 16-84% range of the year-block bootstrap (the ratio is heavy-tailed where a zone's Delta is small); pairs with se > 0.5 or no estimate are dropped from the fits. Distances and zone mean loads from results/<DATASET>_distance (load-centre cities, great-circle km). Fits weighted by 1/se^2; se of parameters: leave-one-zone-out jackknife; R^2 weighted, in sample and leave-one-zone-out (each zone's pairs predicted without it). Size model: corr = exp(-d/d0) a_i a_j, a_i^2 = 1/(1 + kappa/L_i). Hourly forecast errors (distance): c0 0.61, d0 335 km; size model d0 326 km, kappa 672 MW.

| estimator | MHKVL | model | pairs | c0 | d0 (km) | kappa (MW) | R^2 | R^2 LOZO |
|---|---|---|---|---|---|---|---|---|
| curve+ewma 30 | in | c0 exp(-d/d0) | 55 | 0.46 ± 0.26 | 459 ± 90445 | - | 0.04 | -0.16 |
| curve+ewma 30 | in | size, kappa free | 55 | 1 | 1094 ± 120507 | 1896 ± 1582 | 0.17 | 0.04 |
| curve+ewma 30 | in | size, kappa fixed | 55 | 1 | 330 ± 270 | 672 (fixed) | 0.11 | 0.01 |
| curve+ewma 30 | out | c0 exp(-d/d0) | 45 | 0.40 ± 0.23 | 643 ± 89246 | - | 0.02 | -0.19 |
| curve+ewma 30 | out | size, kappa free | 45 | 1 | 2620 ± 134486 | 2460 ± 1594 | 0.15 | 0.03 |
| curve+ewma 30 | out | size, kappa fixed | 45 | 1 | 358 ± 380 | 672 (fixed) | 0.07 | -0.04 |
| kalman | in | c0 exp(-d/d0) | 43 | 0.54 ± 0.43 | 181 ± 902 | - | 0.21 | -0.14 |
| kalman | in | size, kappa free | 43 | 1 | 262 ± 491 | 1484 ± 2028 | 0.33 | 0.14 |
| kalman | in | size, kappa fixed | 43 | 1 | 173 ± 66 | 672 (fixed) | 0.30 | 0.19 |
| kalman | out | c0 exp(-d/d0) | 34 | 0.55 ± 0.76 | 200 ± 89499 | - | 0.15 | -0.55 |
| kalman | out | size, kappa free | 34 | 1 | 291 ± 89640 | 1531 ± 9038 | 0.27 | -0.15 |
| kalman | out | size, kappa fixed | 34 | 1 | 196 ± 263 | 672 (fixed) | 0.25 | -0.20 |

**Ratio to the forecast-error correlation.** y = c x through the origin, weights 1/se_y^2 (x's se ignored), jackknife se over zones; chi2/df of the residuals (1 if the ratio is constant up to noise); correlation of y with x over pairs. x: hourly errors (whole record, distance); daily-mean errors (x - seasonal curve, test years, includes the slow common drift); the short-memory noise part of the daily mean (lags <= 14 days removed of the slow part, as in the Delta correction).

| estimator | x | c ± se | chi2/df | corr(y, x) | median per-pair ratio | mean x |
|---|---|---|---|---|---|---|
| curve+ewma 30 | hourly | 0.95 ± 0.14 | 3.58 | 0.13 | 0.89 | 0.304 |
| curve+ewma 30 | daily | 1.05 ± 0.13 | 3.54 | 0.14 | 1.07 | 0.267 |
| curve+ewma 30 | daily_noise | 0.95 ± 0.16 | 3.89 | 0.06 | 0.92 | 0.294 |
| kalman | hourly | 0.70 ± 0.14 | 1.34 | 0.33 | 0.59 | 0.286 |
| kalman | daily | 0.79 ± 0.12 | 1.15 | 0.40 | 0.69 | 0.250 |
| kalman | daily_noise | 0.67 ± 0.17 | 1.69 | 0.23 | 0.62 | 0.278 |

The mean of the per-pair correlations is above the pooled rbar of the main table, because rbar divides by the mean Delta_zz, which MHKVL inflates. Mean over pairs (all 55): hourly 0.304, daily-mean 0.267, daily-mean noise part 0.294; curve+ewma 30 0.412, kalman 0.145.

**Consistency: total Delta from all zones.** Delta_N^2 = mean over the test-year days' (season-year, month) cells of sum_zw (sd_z sd_w / sd_N^2) Delta_z Delta_w corr_zw, sd the trailing monthly sd (the units of x), Delta_z measured. corr_zw: measured per pair (the cross Delta^2 directly), the fitted models (MHKVL in), 0 and 1.

| estimator | measured total | measured corr | gap (measured corr - total) ± se | c0 exp(-d/d0) | size, kappa free | size, kappa fixed | corr 0 | corr 1 |
|---|---|---|---|---|---|---|---|---|
| curve+ewma 30 | 0.136 | 0.138 | +0.002 ± 0.006 | 0.131 | 0.141 | 0.138 | 0.075 | 0.219 |
| kalman | 0.126 | 0.105 | -0.021 ± 0.025 | 0.113 | 0.119 | 0.117 | 0.078 | 0.220 |

The fitted correlations reproduce the measured-correlation value, so the gap to the total's own Delta is in the aggregation formula, not in the distance model. With month-varying scales, the mean weights are only approximate: total variance of x - curve aggregates (total 0.5111, from the zones 0.5131), but the noise variance from the slow/noise split does not (total 0.4889, from the zones 0.4839), because the 15-90 day cross-covariances that set the slow part mix months with different weights.

**The same check at a constant scale per series** (x divided by the rms over months of the monthly sd instead of the month's sd; then x_N = sum_z (sd_z/sd_N) x_z exactly and Delta_N^2 = sum_zw w_zw Delta_zw holds for estimators linear in x with the same weights in every series). Same seeds, 1000 replicates. Fitted correlations as above (MHKVL in).

| estimator | total own Delta | measured corr | c0 exp(-d/d0) | size, kappa free | size, kappa fixed | corr 0 | corr 1 | zones Delta (this scale) |
|---|---|---|---|---|---|---|---|---|
| curve+ewma 30 | 0.108 ± 0.030 | 0.108 ± 0.030 | 0.115 | 0.125 | 0.123 | 0.065 | 0.194 | 0.212 |
| kalman | 0.101 ± 0.050 | 0.066 ± 0.048 | 0.092 | 0.098 | 0.096 | 0.063 | 0.181 | 0.192 |


## Synthetic check (known bias)

bias_tracking.synthetic, 30 realisations (seeds 20261202..20261231): 4 series (the last stands in for the total), season-years 2005-2025 daily, beta = 0.6 + 0.3 cos(season) + AR(1) (time constant 120 days, sd 0.35, correlated 0.4 across series), eps AR(2) (0.45, -0.10), variance 0.5, correlated 0.3. Same pipeline and test years. Exact: mean (beta_hat - beta_target)^2 with the true beta, same days. Pooled over the first 3 series. Columns: mean over realisations; recovered - exact ± its se over realisations; sd over realisations of the recovered Delta against the mean bootstrap se (200 replicates each); rbar.

| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|---|---|
| zero | i | 0.735 | 0.737 | +0.0027 ± 0.0029 | +0.9 | 0.065 | 0.038 | 0.860 | 0.863 |
| trail 30 | i | 0.237 | 0.236 | -0.0005 ± 0.0005 | -0.9 | 0.008 | 0.008 | 0.380 | 0.384 |
| month last year | i | 0.519 | 0.520 | +0.0004 ± 0.0025 | +0.2 | 0.046 | 0.029 | 0.401 | 0.409 |
| curve | i | 0.377 | 0.376 | -0.0001 ± 0.0019 | -0.1 | 0.030 | 0.027 | 0.413 | 0.420 |
| ewma 14 | i | 0.221 | 0.220 | -0.0004 ± 0.0005 | -0.7 | 0.009 | 0.008 | 0.417 | 0.424 |
| curve+ewma 30 | i | 0.219 | 0.218 | -0.0007 ± 0.0010 | -0.6 | 0.014 | 0.013 | 0.383 | 0.390 |
| shrink | i | 0.221 | 0.220 | -0.0005 ± 0.0010 | -0.5 | 0.013 | 0.013 | 0.336 | 0.343 |
| reg30 | i | 0.216 | 0.215 | -0.0005 ± 0.0008 | -0.6 | 0.011 | 0.011 | 0.362 | 0.369 |
| reg3 | i | 0.216 | 0.215 | -0.0006 ± 0.0010 | -0.6 | 0.013 | 0.013 | 0.362 | 0.370 |
| blup | i | 0.218 | 0.216 | -0.0007 ± 0.0006 | -1.2 | 0.013 | 0.010 | 0.321 | 0.327 |
| kalman | i | 0.205 | 0.204 | -0.0004 ± 0.0008 | -0.5 | 0.010 | 0.011 | 0.355 | 0.361 |
| zero | ii | 0.728 | 0.730 | +0.0039 ± 0.0027 | +1.5 | 0.066 | 0.039 | 0.868 | 0.870 |
| trail 30 | ii | 0.280 | 0.280 | +0.0001 ± 0.0007 | +0.1 | 0.012 | 0.011 | 0.450 | 0.456 |
| month last year | ii | 0.510 | 0.512 | +0.0012 ± 0.0022 | +0.5 | 0.046 | 0.028 | 0.401 | 0.410 |
| curve | ii | 0.364 | 0.365 | +0.0010 ± 0.0015 | +0.7 | 0.030 | 0.026 | 0.414 | 0.422 |
| ewma 14 | ii | 0.267 | 0.267 | +0.0002 ± 0.0007 | +0.2 | 0.013 | 0.011 | 0.492 | 0.499 |
| curve+ewma 30 | ii | 0.246 | 0.246 | +0.0001 ± 0.0010 | +0.2 | 0.015 | 0.013 | 0.392 | 0.400 |
| shrink | ii | 0.242 | 0.242 | +0.0003 ± 0.0010 | +0.3 | 0.014 | 0.014 | 0.359 | 0.370 |
| reg30 | ii | 0.238 | 0.239 | +0.0005 ± 0.0009 | +0.5 | 0.014 | 0.013 | 0.375 | 0.386 |
| reg3 | ii | 0.241 | 0.242 | +0.0005 ± 0.0010 | +0.5 | 0.015 | 0.014 | 0.371 | 0.381 |
| blup | ii | 0.236 | 0.237 | +0.0004 ± 0.0008 | +0.5 | 0.014 | 0.012 | 0.358 | 0.368 |
| kalman | ii | 0.229 | 0.230 | +0.0005 ± 0.0009 | +0.6 | 0.013 | 0.013 | 0.370 | 0.380 |

All 56 rows: max |z| = 1.6; recovered - exact Delta^2 ranges -0.0010 to +0.0039 (mean +0.0001). The remaining small negative offset is the quadratic extrapolation of the slow autocovariance to lag 0 (a line gave about -0.004). The bootstrap over 18 years understates the se: mean boot se / sd over realisations = 0.86 (median over rows), so the se in the tables above are likely ~14% low.

Run time: 91 s (estimators on the NYISO data 7 s). No OPF solves.
