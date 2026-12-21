# Bias tracking by single hour (extension of bias_tracking / bias_hourblock)

Target: day t's error at hour h (local hour beginning), in units of the hour's sd for the calendar month (rms over years of the within-month-year sd of that hour's errors). Lag-2 rolling origin, test years 2008-2025, noise correction per hour (jointly with the source series each estimator draws on), year bootstrap (1000 replicates, seed 20261231; same draws in every hour). Pooled: Delta^2 averaged over the 24 hours (and all zones), then sqrt. Estimators: see the script docstring.

## Delta pooled over the 24 hours (hour-sd units)

| estimator | zones | total | Delta^2 - (c), zones | Delta^2 - (c), total |
|---|---|---|---|---|
| (h) hour curve+kernel e30 b=1 | 0.299 ± 0.021 | 0.233 ± 0.022 | -0.0132 ± 0.0028 | -0.0226 ± 0.0056 |
| (f) hour c+e 30 | 0.298 ± 0.020 | 0.235 ± 0.021 | -0.0135 ± 0.0030 | -0.0215 ± 0.0049 |
| (h) hour curve+kernel e30 b=2 | 0.305 ± 0.021 | 0.240 ± 0.022 | -0.0097 ± 0.0027 | -0.0195 ± 0.0061 |
| (f) hour c+e 14 | 0.294 ± 0.013 | 0.258 ± 0.015 | -0.0161 ± 0.0068 | -0.0104 ± 0.0072 |
| (g) hour curve+block e30 | 0.314 ± 0.020 | 0.257 ± 0.022 | -0.0039 ± 0.0031 | -0.0109 ± 0.0066 |
| (f) hour c+e 60 | 0.333 ± 0.028 | 0.242 ± 0.029 | +0.0084 ± 0.0055 | -0.0181 ± 0.0080 |
| (c) block c+e30 | 0.320 ± 0.022 | 0.277 ± 0.019 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 |
| (f) hour c+e 90 | 0.356 ± 0.032 | 0.251 ± 0.033 | +0.0245 ± 0.0096 | -0.0140 ± 0.0099 |
| (a) day c+e30 | 0.405 ± 0.024 | 0.417 ± 0.030 | +0.0616 ± 0.0091 | +0.0970 ± 0.0193 |

**Recommended: (h) hour curve+kernel e30 b=1** (lowest pooled Delta^2, zones + total).

## Delta per hour (zones pooled / total)

| hour | (a) day c+e30 | (c) block c+e30 | (h) hour curve+kernel e30 b=1 | (f) hour c+e 30 | (g) hour curve+block e30 |
|---|---|---|---|---|---|
| 0 | 0.549 / 0.614 | 0.305 / 0.197 | 0.294 / 0.158 | 0.262 / 0.154 | 0.316 / 0.206 |
| 1 | 0.552 / 0.625 | 0.286 / 0.191 | 0.291 / 0.188 | 0.287 / 0.193 | 0.292 / 0.191 |
| 2 | 0.551 / 0.628 | 0.293 / 0.217 | 0.293 / 0.216 | 0.295 / 0.219 | 0.299 / 0.227 |
| 3 | 0.541 / 0.577 | 0.326 / 0.271 | 0.307 / 0.233 | 0.308 / 0.236 | 0.333 / 0.283 |
| 4 | 0.481 / 0.461 | 0.420 / 0.501 | 0.309 / 0.219 | 0.309 / 0.217 | 0.352 / 0.309 |
| 5 | 0.376 / 0.314 | 0.289 / 0.230 | 0.283 / 0.196 | 0.278 / 0.186 | 0.287 / 0.213 |
| 6 | 0.368 / 0.408 | 0.293 / 0.244 | 0.277 / 0.208 | 0.277 / 0.201 | 0.286 / 0.227 |
| 7 | 0.348 / 0.401 | 0.321 / 0.260 | 0.285 / 0.230 | 0.288 / 0.241 | 0.304 / 0.249 |
| 8 | 0.347 / 0.420 | 0.317 / 0.319 | 0.295 / 0.294 | 0.296 / 0.303 | 0.329 / 0.319 |
| 9 | 0.369 / 0.420 | 0.315 / 0.320 | 0.316 / 0.324 | 0.316 / 0.326 | 0.319 / 0.330 |
| 10 | 0.364 / 0.364 | 0.310 / 0.293 | 0.311 / 0.288 | 0.312 / 0.290 | 0.315 / 0.294 |
| 11 | 0.352 / 0.318 | 0.312 / 0.285 | 0.310 / 0.264 | 0.312 / 0.268 | 0.323 / 0.282 |
| 12 | 0.342 / 0.282 | 0.307 / 0.273 | 0.300 / 0.242 | 0.303 / 0.247 | 0.304 / 0.258 |
| 13 | 0.318 / 0.259 | 0.280 / 0.244 | 0.284 / 0.239 | 0.286 / 0.243 | 0.281 / 0.244 |
| 14 | 0.301 / 0.242 | 0.269 / 0.226 | 0.274 / 0.228 | 0.275 / 0.232 | 0.274 / 0.233 |
| 15 | 0.312 / 0.273 | 0.279 / 0.239 | 0.277 / 0.229 | 0.279 / 0.233 | 0.287 / 0.244 |
| 16 | 0.386 / 0.386 | 0.332 / 0.270 | 0.302 / 0.223 | 0.305 / 0.231 | 0.311 / 0.241 |
| 17 | 0.431 / 0.456 | 0.352 / 0.329 | 0.358 / 0.329 | 0.355 / 0.322 | 0.360 / 0.344 |
| 18 | 0.358 / 0.281 | 0.342 / 0.268 | 0.316 / 0.270 | 0.317 / 0.269 | 0.339 / 0.284 |
| 19 | 0.329 / 0.178 | 0.352 / 0.264 | 0.309 / 0.171 | 0.310 / 0.180 | 0.340 / 0.206 |
| 20 | 0.327 / 0.239 | 0.379 / 0.337 | 0.310 / 0.226 | 0.311 / 0.229 | 0.350 / 0.291 |
| 21 | 0.324 / 0.309 | 0.291 / 0.188 | 0.291 / 0.180 | 0.295 / 0.189 | 0.295 / 0.186 |
| 22 | 0.418 / 0.486 | 0.307 / 0.225 | 0.287 / 0.169 | 0.288 / 0.171 | 0.297 / 0.193 |
| 23 | 0.479 / 0.561 | 0.359 / 0.285 | 0.279 / 0.147 | 0.279 / 0.155 | 0.319 / 0.216 |

## Converting to MW

Ratios of the month sds (rms over test-year cells): sd_hour / sd_day and sd_block / sd_day, sd_day the whole-day month sd of bias_tracking; zones mean / total. Also sd_day (rms over test-year cells) / whole-record sd of the hourly errors (case118's bus sds come from whole-record zone sds).

| ratio | all hours (rms) | hours 16-19 (rms) |
|---|---|---|
| sd_hour / sd_day | 0.946 / 0.920 | 1.090 / 1.095 |
| sd_block / sd_day | 0.958 / 0.939 | 1.104 / 1.120 |
| sd_day / whole-record sd | 0.964 / 1.044 | same |

**Delta_MW / sd_day** (= sqrt(mean over hours of Delta_h^2 (sd_h/sd_day)^2), month ratios rms) ± se, and Delta_MW / whole-record sd (times sd_day/whole-record):

| estimator | all hours: zones / total | hours 16-19: zones / total | all hours / whole-record sd: zones / total |
|---|---|---|---|
| (h) hour curve+kernel e30 b=1 | 0.282 ± 0.020 / 0.218 ± 0.021 | 0.341 ± 0.022 / 0.281 ± 0.028 | 0.274 ± 0.020 / 0.228 ± 0.022 |
| (c) block c+e30 | 0.300 ± 0.021 / 0.251 ± 0.019 | 0.365 ± 0.026 / 0.312 ± 0.029 | 0.291 ± 0.020 / 0.262 ± 0.020 |
| (a) day c+e30 | 0.364 ± 0.022 / 0.353 ± 0.025 | 0.406 ± 0.024 / 0.382 ± 0.033 | 0.353 ± 0.021 / 0.369 ± 0.026 |

For comparison, the whole-day tracker's Delta in sd_day units is 0.200 (zones) / 0.146 (total) for the daily mean (bias_tracking summary.md); the hourly target adds each hour's own departure.

## Synthetic check (known hour shape)

bias_hour.synthetic_hours, 12 realisations (seeds 20261232..): 3 series (pooled over the first 2), beta_h(t) = 0.6 + 0.3 cos(2 pi h/24) + 0.2 sin(2 pi h/24) cos(season) + common slow level (AR(1), 120 days, sd 0.35) + block- and hour-specific slow departures (AR(1), 60 days, sd 0.12 each); noise variance 0.8, within a day a common part (30%) plus an AR(1) chain over hours (0.85), AR(2) across days, correlated 0.3 across series; day and block series are means of their hours, all sd factors 1. Exact: mean (beta_hat - beta_h)^2. Recovered - exact ± se over realisations.

| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |
|---|---|---|---|---|
| (f) hour c+e 14 | 0.258 | 0.256 | -0.0011 ± 0.0004 | -2.5 |
| (f) hour c+e 30 | 0.261 | 0.258 | -0.0016 ± 0.0012 | -1.4 |
| (h) hour curve+kernel e30 b=1 | 0.267 | 0.263 | -0.0018 ± 0.0012 | -1.5 |
| (g) hour curve+block e30 | 0.270 | 0.267 | -0.0018 ± 0.0012 | -1.5 |
| (h) hour curve+kernel e30 b=2 | 0.271 | 0.267 | -0.0019 ± 0.0012 | -1.6 |
| (c) block c+e30 | 0.276 | 0.272 | -0.0018 ± 0.0012 | -1.5 |
| (f) hour c+e 60 | 0.291 | 0.288 | -0.0021 ± 0.0018 | -1.2 |
| (f) hour c+e 90 | 0.313 | 0.309 | -0.0022 ± 0.0020 | -1.1 |
| (a) day c+e30 | 0.356 | 0.353 | -0.0026 ± 0.0015 | -1.7 |

max |z| = 2.5 over 9 estimators.

Run time: 381 s. No OPF solves.
