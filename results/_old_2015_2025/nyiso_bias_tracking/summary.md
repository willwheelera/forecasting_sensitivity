# Tracking the current bias of the NYISO day-ahead load-forecast error

Daily x = mean over the day's hours of the error (actual - forecast, MW) / sd of the series in that calendar month (rms over years of the within-month-year sd of hourly errors), so x is in the units of b = bias/sd (nyiso_params). 11 zones and the NYCA total (sum of the zones' hourly errors, in its own sd). 2015-01-01 to 2025-12-31; days with < 20 hours are missing (11 zone days, the spring DST days). Test years 2018-2025, rolling origin: the estimate for day t uses x through day t-2; anything fitted (seasonal curve, Kalman variances, shrinkage) uses years before the test year only. Targets: (i) x on day t; (ii) the mean of x over days t..t+29 (>= 25 present). All estimators are scored on the same days.

Delta^2 = E(beta_hat - beta_target)^2 = MSE - noise + cov. noise: variance of the target's own noise (eps of day t, or its 30-day mean). cov: 2 Cov(beta_hat, eps_target), nonzero because eps is autocorrelated and an estimator's weights on days t-2.. overlap its memory. Noise autocovariance gamma(h): autocovariance of x minus the all-years seasonal curve, minus the slow part (a quadratic in h fitted over lags 15-90 days, extrapolated), for h <= 14, zero beyond; from the test years. se: bootstrap over the 8 test years (1000 replicates, seed 20261201; the noise autocovariance is re-estimated in each). 'zones': Delta^2 averaged over the 11 zones, then sqrt. Delta is at the calendar month's sd (fixed scale, not re-estimated). Reference: the case118 study's Delta_b = 0.34 (one-year change sd of b, month cells, pooled over zones).

## Noise of the daily mean

Zones pooled: noise variance gamma(0) = 0.531 (sd units^2), slow (bias) variance at lag 0 (the extrapolated line) = 0.148, autocovariance of x - curve at lag 0 = 0.679. tau_int = 1 + 2 sum_(k<=14) r_k = 2.33 (nyiso_params: 2.09 ± 0.21 for b, whole day). NYCA: gamma(0) = 0.531, tau_int = 2.45.

| lag k | 1 | 2 | 3 | 5 | 7 | 10 | 14 |
|---|---|---|---|---|---|---|---|
| r_k here, zones | 0.455 | 0.113 | 0.047 | 0.016 | -0.041 | -0.003 | 0.036 |
| r_k nyiso_params (b) | 0.405 | 0.101 | 0.034 | 0.018 | -0.023 | 0.004 | 0.031 |
| r_k here, NYCA | 0.465 | 0.094 | 0.016 | 0.009 | -0.041 | 0.010 | 0.072 |

Target noise variance (zones mean; NYCA): (i) 0.531; 0.531. (ii) 0.039; 0.040.

## Delta by estimator

Delta ± se (sd units). MSE and noise for the zones pooled. Best per column in bold.

| estimator | (i) zones | (i) NYCA | (ii) zones | (ii) NYCA | (i) MSE zones | (i) cov zones | (ii) MSE zones | (ii) cov zones |
|---|---|---|---|---|---|---|---|---|
| zero | 1.081 ± 0.065 | 1.130 ± 0.069 | 1.072 ± 0.065 | 1.118 ± 0.063 | 1.701 | 0.0000 | 1.188 | 0.0000 |
| trail 7 | 0.399 ± 0.019 | 0.387 ± 0.018 | 0.424 ± 0.016 | 0.417 ± 0.020 | 0.673 | 0.0170 | 0.217 | 0.0023 |
| trail 30 | 0.243 ± 0.011 | 0.233 ± 0.019 | 0.293 ± 0.011 | 0.310 ± 0.021 | 0.583 | 0.0074 | 0.124 | 0.0011 |
| trail 90 | 0.285 ± 0.018 | 0.326 ± 0.023 | 0.320 ± 0.017 | 0.399 ± 0.023 | 0.610 | 0.0025 | 0.141 | 0.0004 |
| trail 365 | 0.326 ± 0.026 | 0.415 ± 0.032 | 0.316 ± 0.021 | 0.409 ± 0.029 | 0.637 | 0.0006 | 0.139 | 0.0001 |
| month last year | 0.371 ± 0.019 | 0.307 ± 0.039 | 0.372 ± 0.014 | 0.339 ± 0.032 | 0.669 | 0.0000 | 0.178 | 0.0000 |
| curve | 0.450 ± 0.056 | 0.271 ± 0.062 | 0.444 ± 0.054 | 0.270 ± 0.057 | 0.734 | 0.0000 | 0.236 | 0.0000 |
| ewma 3 | 0.350 ± 0.015 | 0.340 ± 0.013 | 0.378 ± 0.013 | 0.375 ± 0.018 | 0.620 | 0.0342 | 0.179 | 0.0030 |
| ewma 7 | 0.257 ± 0.010 | 0.247 ± 0.011 | 0.298 ± 0.010 | 0.307 ± 0.018 | 0.581 | 0.0168 | 0.126 | 0.0020 |
| ewma 14 | 0.226 ± 0.011 | 0.225 ± 0.015 | 0.273 ± 0.011 | 0.302 ± 0.019 | 0.573 | 0.0093 | 0.113 | 0.0013 |
| ewma 30 | 0.240 ± 0.016 | 0.273 ± 0.020 | 0.278 ± 0.015 | 0.344 ± 0.021 | 0.584 | 0.0047 | 0.116 | 0.0007 |
| ewma 60 | 0.272 ± 0.021 | 0.340 ± 0.023 | 0.293 ± 0.018 | 0.387 ± 0.023 | 0.603 | 0.0024 | 0.125 | 0.0004 |
| ewma 90 | 0.289 ± 0.022 | 0.369 ± 0.025 | 0.301 ± 0.019 | 0.400 ± 0.025 | 0.613 | 0.0017 | 0.129 | 0.0002 |
| ewma 180 | 0.316 ± 0.024 | 0.398 ± 0.027 | 0.316 ± 0.021 | 0.410 ± 0.027 | 0.631 | 0.0008 | 0.139 | 0.0001 |
| ewma 365 | 0.351 ± 0.028 | 0.414 ± 0.031 | 0.346 ± 0.025 | 0.416 ± 0.031 | 0.654 | 0.0004 | 0.159 | 0.0001 |
| curve+ewma 3 | 0.349 ± 0.016 | 0.337 ± 0.013 | 0.369 ± 0.014 | 0.348 ± 0.018 | 0.619 | 0.0342 | 0.172 | 0.0030 |
| curve+ewma 7 | 0.253 ± 0.011 | 0.234 ± 0.011 | 0.279 ± 0.011 | 0.252 ± 0.017 | 0.578 | 0.0168 | 0.115 | 0.0020 |
| curve+ewma 14 | 0.210 ± 0.011 | 0.177 ± 0.016 | 0.238 ± 0.012 | 0.199 ± 0.020 | 0.566 | 0.0093 | 0.095 | 0.0013 |
| curve+ewma 30 | **0.200 ± 0.017** | **0.146 ± 0.029** | **0.221 ± 0.015** | 0.168 ± 0.030 | 0.567 | 0.0047 | 0.087 | 0.0007 |
| curve+ewma 60 | 0.212 ± 0.021 | 0.148 ± 0.046 | 0.223 ± 0.019 | **0.167 ± 0.044** | 0.574 | 0.0024 | 0.089 | 0.0004 |
| curve+ewma 90 | 0.225 ± 0.023 | 0.160 ± 0.052 | 0.230 ± 0.020 | 0.177 ± 0.050 | 0.580 | 0.0017 | 0.092 | 0.0002 |
| curve+ewma 180 | 0.253 ± 0.024 | 0.187 ± 0.057 | 0.252 ± 0.020 | 0.198 ± 0.053 | 0.594 | 0.0008 | 0.103 | 0.0001 |
| curve+ewma 365 | 0.294 ± 0.028 | 0.211 ± 0.063 | 0.290 ± 0.024 | 0.217 ± 0.059 | 0.617 | 0.0004 | 0.123 | 0.0001 |
| shrink | 0.233 ± 0.014 | 0.182 ± 0.044 | 0.243 ± 0.015 | 0.182 ± 0.039 | 0.579 | 0.0068 | 0.098 | 0.0003 |
| reg30 | 0.226 ± 0.017 | 0.189 ± 0.036 | 0.251 ± 0.015 | 0.202 ± 0.034 | 0.578 | 0.0044 | 0.102 | 0.0005 |
| reg3 | 0.222 ± 0.017 | 0.189 ± 0.054 | 0.245 ± 0.016 | 0.206 ± 0.052 | 0.577 | 0.0036 | 0.099 | 0.0003 |
| blup | 0.222 ± 0.021 | 0.162 ± 0.040 | 0.235 ± 0.017 | 0.176 ± 0.037 | 0.574 | 0.0065 | 0.094 | 0.0008 |
| kalman | 0.214 ± 0.016 | 0.150 ± 0.043 | 0.252 ± 0.013 | 0.168 ± 0.041 | 0.569 | 0.0081 | 0.102 | 0.0008 |

**Paired differences in Delta^2 against the best estimator of each column** (bootstrap se; same replicates), for the leading estimators:

| estimator | (i) zones | (i) NYCA | (ii) zones | (ii) NYCA |
|---|---|---|---|---|
| curve+ewma 30 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | +0.0001 ± 0.0044 |
| curve+ewma 60 | +0.0050 ± 0.0025 | +0.0006 ± 0.0046 | +0.0009 ± 0.0019 | +0.0000 ± 0.0000 |
| curve+ewma 14 | +0.0041 ± 0.0030 | +0.0103 ± 0.0034 | +0.0079 ± 0.0024 | +0.0115 ± 0.0082 |
| curve+ewma 90 | +0.0104 ± 0.0038 | +0.0044 ± 0.0075 | +0.0040 ± 0.0028 | +0.0031 ± 0.0025 |
| blup | +0.0092 ± 0.0029 | +0.0051 ± 0.0052 | +0.0066 ± 0.0024 | +0.0029 ± 0.0016 |
| reg3 | +0.0091 ± 0.0034 | +0.0145 ± 0.0133 | +0.0112 ± 0.0037 | +0.0145 ± 0.0091 |
| kalman | +0.0057 ± 0.0019 | +0.0014 ± 0.0042 | +0.0148 ± 0.0055 | +0.0002 ± 0.0014 |
| shrink | +0.0142 ± 0.0026 | +0.0118 ± 0.0086 | +0.0103 ± 0.0028 | +0.0052 ± 0.0029 |

**Recommended: curve+ewma 30** (lowest Delta^2 summed over the four columns; then curve+ewma 60, curve+ewma 90, kalman).

**Delta per zone** (± se), leading estimators. Zones pooled without MHKVL in the last row.

| zone | curve+ewma 30 (i) | curve+ewma 30 (ii) | kalman (i) | kalman (ii) | blup (i) | blup (ii) | reg3 (i) | reg3 (ii) |
|---|---|---|---|---|---|---|---|---|
| WEST | 0.205 ± 0.063 | 0.218 ± 0.046 | 0.249 ± 0.085 | 0.252 ± 0.071 | 0.235 ± 0.088 | 0.242 ± 0.074 | 0.247 ± 0.079 | 0.256 ± 0.072 |
| GENESE | 0.193 ± 0.040 | 0.208 ± 0.044 | 0.214 ± 0.041 | 0.227 ± 0.038 | 0.212 ± 0.042 | 0.209 ± 0.036 | 0.221 ± 0.039 | 0.231 ± 0.036 |
| CENTRL | 0.204 ± 0.023 | 0.211 ± 0.019 | 0.207 ± 0.024 | 0.211 ± 0.022 | 0.208 ± 0.026 | 0.211 ± 0.026 | 0.221 ± 0.032 | 0.245 ± 0.045 |
| NORTH | 0.264 ± 0.036 | 0.302 ± 0.044 | 0.260 ± 0.032 | 0.296 ± 0.039 | 0.293 ± 0.042 | 0.318 ± 0.044 | 0.277 ± 0.030 | 0.314 ± 0.045 |
| MHKVL | 0.327 ± 0.018 | 0.355 ± 0.019 | 0.359 ± 0.026 | 0.511 ± 0.072 | 0.367 ± 0.026 | 0.400 ± 0.036 | 0.328 ± 0.022 | 0.366 ± 0.033 |
| CAPITL | 0.191 ± 0.028 | 0.216 ± 0.031 | 0.189 ± 0.024 | 0.213 ± 0.025 | 0.188 ± 0.024 | 0.210 ± 0.024 | 0.201 ± 0.019 | 0.235 ± 0.025 |
| HUDVL | 0.149 ± 0.040 | 0.172 ± 0.030 | 0.160 ± 0.032 | 0.186 ± 0.027 | 0.171 ± 0.033 | 0.187 ± 0.028 | 0.163 ± 0.029 | 0.202 ± 0.030 |
| MILLWD | 0.104 ± 0.062 | 0.124 ± 0.062 | 0.105 ± 0.081 | 0.123 ± 0.069 | 0.099 ± 0.068 | 0.112 ± 0.064 | 0.102 ± 0.083 | 0.113 ± 0.070 |
| DUNWOD | 0.190 ± 0.049 | 0.210 ± 0.035 | 0.188 ± 0.050 | 0.206 ± 0.036 | 0.233 ± 0.063 | 0.231 ± 0.039 | 0.200 ± 0.047 | 0.235 ± 0.034 |
| NYC | 0.171 ± 0.039 | 0.195 ± 0.046 | 0.200 ± 0.061 | 0.207 ± 0.056 | 0.197 ± 0.060 | 0.209 ± 0.059 | 0.229 ± 0.068 | 0.235 ± 0.070 |
| LONGIL | 0.096 ± 0.056 | 0.107 ± 0.049 | 0.093 ± 0.064 | 0.108 ± 0.054 | 0.105 ± 0.062 | 0.114 ± 0.053 | 0.168 ± 0.090 | 0.173 ± 0.083 |
| NYCA | 0.146 ± 0.029 | 0.168 ± 0.030 | 0.150 ± 0.043 | 0.168 ± 0.041 | 0.162 ± 0.040 | 0.176 ± 0.037 | 0.189 ± 0.054 | 0.206 ± 0.052 |
| zones ex MHKVL | 0.183 | 0.203 | 0.194 | 0.210 | 0.202 | 0.212 | 0.208 | 0.230 |

## Between-zone correlation of the estimation errors

rbar = mean over the 55 zone pairs of Delta_zw / mean over the 11 zones of Delta_zz, Delta_zw the covariance of beta_hat - beta between zones, from the cross-products of the errors with the same noise correction (noise cross-covariances from the same slow/noise split). It is the r of an equicorrelated model with Delta^2 the zones' mean.

| estimator | (i) rbar | (ii) rbar |
|---|---|---|
| curve+ewma 30 | 0.247 ± 0.085 | 0.262 ± 0.085 |
| curve+ewma 60 | 0.263 ± 0.116 | 0.274 ± 0.106 |
| curve+ewma 14 | 0.236 ± 0.035 | 0.260 ± 0.056 |
| curve+ewma 90 | 0.272 ± 0.123 | 0.282 ± 0.113 |
| blup | 0.220 ± 0.093 | 0.224 ± 0.087 |
| reg3 | 0.250 ± 0.099 | 0.242 ± 0.086 |
| kalman | 0.237 ± 0.086 | 0.211 ± 0.075 |
| shrink | 0.232 ± 0.089 | 0.222 ± 0.081 |

## Kalman model: its own split and calibration

Per test year and series the model x - curve = a + e (a AR(1), e AR(2)) is fitted by Whittle likelihood on the training years. Medians over test years, then mean over zones (NYCA separate). Calibration: realised MSE of the model's prediction of x (target i) or of the 30-day mean (ii), including the predictable part of e, against the model's predictive variance, on the evaluation days. Model Delta^2: the model's posterior variance of a (its own signal/noise split), against the nonparametric Delta^2 for the same estimator.

| series | phi_a | slow sd | a innovation sd | noise var (model) | noise var (nonparam.) | noise var 30-day (model) | noise var 30-day (nonparam.) |
|---|---|---|---|---|---|---|---|
| zones | 0.9471 | 0.297 | 0.0439 | 0.564 | 0.531 | 0.0412 | 0.0393 |
| NYCA | 0.9973 | 0.284 | 0.0200 | 0.646 | 0.531 | 0.0458 | 0.0400 |

| target | series | realised MSE of x | predicted MSE of x | ratio | model Delta^2 | nonparametric Delta^2 (kalman) |
|---|---|---|---|---|---|---|
| i | zones | 0.5629 | 0.5794 | 0.971 | 0.0305 | 0.0458 |
| i | NYCA | 0.5475 | 0.6515 | 0.840 | 0.0214 | 0.0226 |
| ii | zones | 0.1021 | 0.0740 | 1.379 | 0.0322 | 0.0637 |
| ii | NYCA | 0.0672 | 0.0706 | 0.951 | 0.0239 | 0.0283 |

**Shrinkage weights** (median over test years; zones mean, NYCA): 
- target i: w = 0.59, 0.69; window n (most common) = 30 days.
- target ii: w = 0.56, 0.68; window n (most common) = 90 days.

## Robustness of Delta to the noise window M (lags 0..M are noise)

| M (days) | kalman (i) zones / NYCA | kalman (ii) zones / NYCA | trail 30 (i) zones / NYCA | trail 30 (ii) zones / NYCA |
|---|---|---|---|---|
| 7 | 0.212 / 0.143 | 0.253 / 0.175 | 0.238 / 0.218 | 0.293 / 0.311 |
| 10 | 0.211 / 0.141 | 0.255 / 0.178 | 0.235 / 0.215 | 0.294 / 0.312 |
| 14 | 0.214 / 0.150 | 0.252 / 0.168 | 0.243 / 0.233 | 0.293 / 0.310 |
| 21 | 0.214 / 0.155 | 0.252 / 0.166 | 0.244 / 0.242 | 0.293 / 0.311 |

## Between-zone correlation of the bias estimation errors against distance (target i)

Per zone pair: corr = Delta_zw / sqrt(Delta_zz Delta_ww), Delta_zw = cross MSE - noise cross-covariance + estimator-noise cross terms (as for the pooled rbar). se: half the 16-84% range of the year-block bootstrap (the ratio is heavy-tailed where a zone's Delta is small); pairs with se > 0.5 or no estimate are dropped from the fits. Distances and zone mean loads from results/nyiso_distance (load-centre cities, great-circle km). Fits weighted by 1/se^2; se of parameters: leave-one-zone-out jackknife; R^2 weighted, in sample and leave-one-zone-out (each zone's pairs predicted without it). Size model: corr = exp(-d/d0) a_i a_j, a_i^2 = 1/(1 + kappa/L_i). Hourly forecast errors (nyiso_distance): c0 0.65, d0 272 km; size model d0 263 km, kappa 522 MW.

| estimator | MHKVL | model | pairs | c0 | d0 (km) | kappa (MW) | R^2 | R^2 LOZO |
|---|---|---|---|---|---|---|---|---|
| curve+ewma 30 | in | c0 exp(-d/d0) | 53 | 0.72 ± 0.22 | 248 ± 822 | - | 0.19 | -0.05 |
| curve+ewma 30 | in | size, kappa free | 53 | 1 | 305 ± 317 | 616 ± 413 | 0.24 | 0.09 |
| curve+ewma 30 | in | size, kappa 522 | 53 | 1 | 284 ± 235 | 522 (fixed) | 0.24 | 0.10 |
| curve+ewma 30 | out | c0 exp(-d/d0) | 43 | 0.73 ± 0.22 | 280 ± 1268 | - | 0.20 | -0.04 |
| curve+ewma 30 | out | size, kappa free | 43 | 1 | 314 ± 339 | 535 ± 376 | 0.24 | 0.09 |
| curve+ewma 30 | out | size, kappa 522 | 43 | 1 | 311 ± 275 | 522 (fixed) | 0.24 | 0.11 |
| kalman | in | c0 exp(-d/d0) | 53 | 0.66 ± 0.22 | 244 ± 689 | - | 0.15 | -0.10 |
| kalman | in | size, kappa free | 53 | 1 | 339 ± 473 | 880 ± 643 | 0.22 | 0.06 |
| kalman | in | size, kappa 522 | 53 | 1 | 256 ± 172 | 522 (fixed) | 0.21 | 0.07 |
| kalman | out | c0 exp(-d/d0) | 43 | 0.64 ± 0.23 | 354 ± 8697 | - | 0.12 | -0.12 |
| kalman | out | size, kappa free | 43 | 1 | 418 ± 777 | 796 ± 642 | 0.18 | 0.01 |
| kalman | out | size, kappa 522 | 43 | 1 | 334 ± 298 | 522 (fixed) | 0.17 | 0.04 |

**Ratio to the forecast-error correlation.** y = c x through the origin, weights 1/se_y^2 (x's se ignored), jackknife se over zones; chi2/df of the residuals (1 if the ratio is constant up to noise); correlation of y with x over pairs. x: hourly errors (whole record, nyiso_distance); daily-mean errors (x - seasonal curve, test years, includes the slow common drift); the short-memory noise part of the daily mean (lags <= 14 days removed of the slow part, as in the Delta correction).

| estimator | x | c ± se | chi2/df | corr(y, x) | median per-pair ratio | mean x |
|---|---|---|---|---|---|---|
| curve+ewma 30 | hourly | 1.11 ± 0.19 | 1.85 | 0.56 | 0.99 | 0.288 |
| curve+ewma 30 | daily | 1.11 ± 0.22 | 1.90 | 0.60 | 1.17 | 0.276 |
| curve+ewma 30 | daily_noise | 1.09 ± 0.19 | 2.03 | 0.49 | 0.97 | 0.290 |
| kalman | hourly | 1.04 ± 0.19 | 1.96 | 0.50 | 1.01 | 0.290 |
| kalman | daily | 0.99 ± 0.28 | 2.04 | 0.58 | 1.15 | 0.279 |
| kalman | daily_noise | 1.01 ± 0.18 | 2.18 | 0.43 | 0.85 | 0.292 |

The mean of the per-pair correlations is above the pooled rbar of the main table, because rbar divides by the mean Delta_zz, which MHKVL inflates. Mean over pairs (all 55): hourly 0.284, daily-mean 0.272, daily-mean noise part 0.283; curve+ewma 30 0.334, kalman 0.311.

**Consistency: NYCA Delta from the 11 zones.** Delta_N^2 = mean over calendar months of sum_zw (sd_z sd_w / sd_N^2) Delta_z Delta_w corr_zw, sd per calendar month (the units of x), Delta_z measured. corr_zw: measured per pair (the cross Delta^2 directly), the fitted models (MHKVL in), 0 and 1.

| estimator | measured NYCA | measured corr | gap (measured corr - NYCA) ± se | c0 exp(-d/d0) | size, kappa free | size, kappa 522 | corr 0 | corr 1 |
|---|---|---|---|---|---|---|---|---|
| curve+ewma 30 | 0.146 | 0.177 | +0.031 ± 0.009 | 0.170 | 0.176 | 0.176 | 0.097 | 0.275 |
| kalman | 0.150 | 0.190 | +0.039 ± 0.011 | 0.178 | 0.188 | 0.186 | 0.108 | 0.298 |

The fitted correlations reproduce the measured-correlation value, so the gap to the NYCA's own Delta is in the aggregation formula, not in the distance model. With month-varying scales, the mean weights are only approximate: total variance of x - curve aggregates (NYCA 0.5825, from the zones 0.5800), but the noise variance from the slow/noise split does not (NYCA 0.5314, from the zones 0.5105), because the 15-90 day cross-covariances that set the slow part mix months with different weights.

**The same check at a constant scale per series** (x divided by the rms over months of the monthly sd instead of the month's sd; then x_N = sum_z (sd_z/sd_N) x_z exactly and Delta_N^2 = sum_zw w_zw Delta_zw holds for estimators linear in x with the same weights in every series). Same seeds, 1000 replicates. Fitted correlations as above (MHKVL in).

| estimator | NYCA own Delta | measured corr | c0 exp(-d/d0) | size, kappa free | size, kappa 522 | corr 0 | corr 1 | zones Delta (this scale) |
|---|---|---|---|---|---|---|---|---|
| curve+ewma 30 | 0.164 ± 0.024 | 0.164 ± 0.024 | 0.156 | 0.162 | 0.162 | 0.087 | 0.252 | 0.189 |
| kalman | 0.198 ± 0.045 | 0.187 ± 0.032 | 0.178 | 0.189 | 0.187 | 0.108 | 0.291 | 0.204 |


## Synthetic check (known bias)

nyiso_bias_tracking.synthetic, 30 realisations (seeds 20261202..20261231): 4 series (the last stands in for the total), 2015-2025 daily, beta = 0.6 + 0.3 cos(season) + AR(1) (time constant 120 days, sd 0.35, correlated 0.4 across series), eps AR(2) (0.45, -0.10), variance 0.5, correlated 0.3. Same pipeline and test years. Exact: mean (beta_hat - beta_target)^2 with the true beta, same days. Pooled over the first 3 series. Columns: mean over realisations; recovered - exact ± its se over realisations; sd over realisations of the recovered Delta against the mean bootstrap se (200 replicates each); rbar.

| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|---|---|
| zero | i | 0.740 | 0.738 | -0.0026 ± 0.0043 | -0.6 | 0.064 | 0.052 | 0.854 | 0.855 |
| trail 30 | i | 0.238 | 0.235 | -0.0011 ± 0.0008 | -1.4 | 0.012 | 0.010 | 0.372 | 0.373 |
| month last year | i | 0.522 | 0.519 | -0.0030 ± 0.0034 | -0.9 | 0.057 | 0.041 | 0.401 | 0.392 |
| curve | i | 0.387 | 0.382 | -0.0041 ± 0.0028 | -1.4 | 0.043 | 0.037 | 0.413 | 0.402 |
| ewma 14 | i | 0.221 | 0.220 | -0.0007 ± 0.0008 | -0.9 | 0.013 | 0.010 | 0.408 | 0.416 |
| curve+ewma 30 | i | 0.225 | 0.222 | -0.0016 ± 0.0014 | -1.1 | 0.022 | 0.017 | 0.386 | 0.377 |
| shrink | i | 0.231 | 0.227 | -0.0022 ± 0.0013 | -1.7 | 0.020 | 0.016 | 0.349 | 0.332 |
| reg30 | i | 0.226 | 0.220 | -0.0026 ± 0.0012 | -2.3 | 0.018 | 0.015 | 0.375 | 0.360 |
| reg3 | i | 0.230 | 0.224 | -0.0025 ± 0.0014 | -1.8 | 0.022 | 0.018 | 0.364 | 0.346 |
| blup | i | 0.231 | 0.226 | -0.0022 ± 0.0009 | -2.5 | 0.023 | 0.014 | 0.320 | 0.308 |
| kalman | i | 0.214 | 0.209 | -0.0021 ± 0.0011 | -1.9 | 0.019 | 0.015 | 0.367 | 0.352 |
| zero | ii | 0.731 | 0.729 | -0.0019 ± 0.0040 | -0.5 | 0.065 | 0.052 | 0.862 | 0.861 |
| trail 30 | ii | 0.281 | 0.281 | +0.0001 ± 0.0012 | +0.1 | 0.019 | 0.014 | 0.436 | 0.445 |
| month last year | ii | 0.513 | 0.511 | -0.0022 ± 0.0030 | -0.7 | 0.057 | 0.040 | 0.401 | 0.391 |
| curve | ii | 0.375 | 0.371 | -0.0033 ± 0.0024 | -1.4 | 0.041 | 0.036 | 0.414 | 0.402 |
| ewma 14 | ii | 0.268 | 0.268 | +0.0001 ± 0.0012 | +0.1 | 0.019 | 0.014 | 0.476 | 0.485 |
| curve+ewma 30 | ii | 0.253 | 0.251 | -0.0010 ± 0.0014 | -0.7 | 0.023 | 0.018 | 0.388 | 0.380 |
| shrink | ii | 0.255 | 0.251 | -0.0022 ± 0.0015 | -1.4 | 0.025 | 0.019 | 0.362 | 0.351 |
| reg30 | ii | 0.250 | 0.246 | -0.0020 ± 0.0014 | -1.4 | 0.024 | 0.018 | 0.381 | 0.371 |
| reg3 | ii | 0.260 | 0.257 | -0.0017 ± 0.0015 | -1.1 | 0.028 | 0.020 | 0.363 | 0.348 |
| blup | ii | 0.252 | 0.248 | -0.0019 ± 0.0012 | -1.5 | 0.027 | 0.017 | 0.362 | 0.352 |
| kalman | ii | 0.242 | 0.238 | -0.0019 ± 0.0013 | -1.4 | 0.023 | 0.017 | 0.372 | 0.360 |

All 56 rows: max |z| = 2.5; recovered - exact Delta^2 ranges -0.0041 to +0.0004 (mean -0.0014). The remaining small negative offset is the quadratic extrapolation of the slow autocovariance to lag 0 (a line gave about -0.004). The bootstrap over 8 years understates the se: mean boot se / sd over realisations = 0.80 (median over rows), so the se in the tables above are likely ~20% low.

Run time: 35 s (estimators on the NYISO data 2 s). No OPF solves.
