# Bias tracking by single hour (extension of nyiso_bias_tracking / nyiso_bias_hourblock)

Target: day t's error at hour h (local hour beginning), in units of the hour's sd for the calendar month (rms over years of the within-month-year sd of that hour's errors). Lag-2 rolling origin, test years 2018-2025, noise correction per hour (jointly with the source series each estimator draws on), year bootstrap (1000 replicates, seed 20261231; same draws in every hour). Pooled: Delta^2 averaged over the 24 hours (and 11 zones), then sqrt. Estimators: see the script docstring.

## Delta pooled over the 24 hours (hour-sd units)

| estimator | zones | NYCA | Delta^2 - (c), zones | Delta^2 - (c), NYCA |
|---|---|---|---|---|
| (h) hour curve+kernel e30 b=1 | 0.269 ± 0.020 | 0.257 ± 0.031 | -0.0063 ± 0.0011 | -0.0050 ± 0.0018 |
| (f) hour c+e 30 | 0.270 ± 0.019 | 0.257 ± 0.031 | -0.0059 ± 0.0012 | -0.0054 ± 0.0019 |
| (h) hour curve+kernel e30 b=2 | 0.273 ± 0.020 | 0.263 ± 0.032 | -0.0046 ± 0.0007 | -0.0018 ± 0.0015 |
| (c) block c+e30 | 0.281 ± 0.019 | 0.267 ± 0.032 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 |
| (f) hour c+e 14 | 0.280 ± 0.014 | 0.274 ± 0.020 | -0.0007 ± 0.0039 | +0.0039 ± 0.0061 |
| (g) hour curve+block e30 | 0.281 ± 0.020 | 0.273 ± 0.033 | -0.0000 ± 0.0012 | +0.0033 ± 0.0025 |
| (f) hour c+e 60 | 0.289 ± 0.024 | 0.270 ± 0.042 | +0.0046 ± 0.0034 | +0.0014 ± 0.0062 |
| (f) hour c+e 90 | 0.305 ± 0.025 | 0.284 ± 0.047 | +0.0142 ± 0.0050 | +0.0095 ± 0.0103 |
| (a) day c+e30 | 0.335 ± 0.022 | 0.316 ± 0.039 | +0.0335 ± 0.0079 | +0.0283 ± 0.0102 |

**Recommended: (h) hour curve+kernel e30 b=1** (lowest pooled Delta^2, zones + NYCA).

## Delta per hour (zones pooled / NYCA)

| hour | (a) day c+e30 | (c) block c+e30 | (h) hour curve+kernel e30 b=1 | (f) hour c+e 30 | (g) hour curve+block e30 |
|---|---|---|---|---|---|
| 0 | 0.371 / 0.302 | 0.267 / 0.284 | 0.262 / 0.238 | 0.258 / 0.239 | 0.272 / 0.246 |
| 1 | 0.397 / 0.348 | 0.272 / 0.298 | 0.274 / 0.299 | 0.274 / 0.299 | 0.272 / 0.293 |
| 2 | 0.423 / 0.388 | 0.279 / 0.301 | 0.279 / 0.316 | 0.280 / 0.315 | 0.283 / 0.326 |
| 3 | 0.440 / 0.422 | 0.287 / 0.325 | 0.283 / 0.340 | 0.284 / 0.342 | 0.294 / 0.369 |
| 4 | 0.438 / 0.436 | 0.318 / 0.322 | 0.288 / 0.348 | 0.287 / 0.344 | 0.315 / 0.395 |
| 5 | 0.412 / 0.442 | 0.300 / 0.339 | 0.298 / 0.352 | 0.297 / 0.346 | 0.303 / 0.354 |
| 6 | 0.376 / 0.452 | 0.306 / 0.386 | 0.310 / 0.381 | 0.310 / 0.378 | 0.316 / 0.391 |
| 7 | 0.360 / 0.448 | 0.360 / 0.437 | 0.315 / 0.382 | 0.317 / 0.386 | 0.338 / 0.401 |
| 8 | 0.315 / 0.386 | 0.320 / 0.376 | 0.281 / 0.338 | 0.280 / 0.333 | 0.325 / 0.385 |
| 9 | 0.279 / 0.308 | 0.257 / 0.277 | 0.256 / 0.275 | 0.258 / 0.274 | 0.262 / 0.283 |
| 10 | 0.290 / 0.286 | 0.250 / 0.228 | 0.255 / 0.234 | 0.256 / 0.235 | 0.253 / 0.230 |
| 11 | 0.285 / 0.277 | 0.240 / 0.204 | 0.242 / 0.215 | 0.245 / 0.216 | 0.245 / 0.212 |
| 12 | 0.281 / 0.255 | 0.254 / 0.236 | 0.238 / 0.196 | 0.241 / 0.197 | 0.249 / 0.224 |
| 13 | 0.269 / 0.216 | 0.234 / 0.188 | 0.234 / 0.177 | 0.238 / 0.181 | 0.234 / 0.183 |
| 14 | 0.260 / 0.182 | 0.230 / 0.148 | 0.235 / 0.171 | 0.237 / 0.172 | 0.234 / 0.166 |
| 15 | 0.270 / 0.206 | 0.247 / 0.169 | 0.237 / 0.166 | 0.238 / 0.171 | 0.251 / 0.178 |
| 16 | 0.300 / 0.245 | 0.276 / 0.219 | 0.250 / 0.167 | 0.252 / 0.174 | 0.265 / 0.183 |
| 17 | 0.348 / 0.289 | 0.295 / 0.235 | 0.302 / 0.251 | 0.301 / 0.243 | 0.305 / 0.255 |
| 18 | 0.313 / 0.216 | 0.277 / 0.197 | 0.270 / 0.184 | 0.275 / 0.186 | 0.275 / 0.199 |
| 19 | 0.291 / 0.166 | 0.294 / 0.210 | 0.265 / 0.159 | 0.268 / 0.161 | 0.284 / 0.202 |
| 20 | 0.309 / 0.215 | 0.296 / 0.190 | 0.285 / 0.204 | 0.281 / 0.192 | 0.306 / 0.231 |
| 21 | 0.293 / 0.230 | 0.273 / 0.186 | 0.272 / 0.179 | 0.272 / 0.174 | 0.276 / 0.181 |
| 22 | 0.296 / 0.266 | 0.270 / 0.184 | 0.264 / 0.170 | 0.265 / 0.167 | 0.268 / 0.176 |
| 23 | 0.317 / 0.289 | 0.302 / 0.203 | 0.247 / 0.150 | 0.251 / 0.154 | 0.281 / 0.202 |

## Converting to MW

Ratios of the month sds (rms over months): sd_hour / sd_day and sd_block / sd_day, sd_day the whole-day month sd of nyiso_bias_tracking; zones mean / NYCA. Also sd_day (rms over months) / whole-record sd of the hourly errors (case118's bus sds come from whole-record zone sds).

| ratio | all hours (rms) | hours 16-19 (rms) |
|---|---|---|
| sd_hour / sd_day | 0.964 / 0.955 | 1.103 / 1.134 |
| sd_block / sd_day | 0.971 / 0.965 | 1.112 / 1.147 |
| sd_day / whole-record sd | 0.924 / 0.951 | same |

**Delta_MW / sd_day** (= sqrt(mean over hours of Delta_h^2 (sd_h/sd_day)^2), month ratios rms) ± se, and Delta_MW / whole-record sd (times sd_day/whole-record):

| estimator | all hours: zones / NYCA | hours 16-19: zones / NYCA | all hours / whole-record sd: zones / NYCA |
|---|---|---|---|
| (h) hour curve+kernel e30 b=1 | 0.252 ± 0.017 / 0.221 ± 0.027 | 0.296 ± 0.024 / 0.221 ± 0.048 | 0.234 ± 0.016 / 0.210 ± 0.026 |
| (c) block c+e30 | 0.262 ± 0.017 / 0.232 ± 0.029 | 0.309 ± 0.026 / 0.246 ± 0.056 | 0.243 ± 0.016 / 0.220 ± 0.027 |
| (a) day c+e30 | 0.302 ± 0.020 / 0.271 ± 0.035 | 0.341 ± 0.024 / 0.269 ± 0.047 | 0.280 ± 0.019 / 0.258 ± 0.033 |

For comparison, the whole-day tracker's Delta in sd_day units is 0.200 (zones) / 0.146 (NYCA) for the daily mean (nyiso_bias_tracking summary.md); the hourly target adds each hour's own departure.

## Synthetic check (known hour shape)

nyiso_bias_hour.synthetic_hours, 12 realisations (seeds 20261232..): 3 series (pooled over the first 2), beta_h(t) = 0.6 + 0.3 cos(2 pi h/24) + 0.2 sin(2 pi h/24) cos(season) + common slow level (AR(1), 120 days, sd 0.35) + block- and hour-specific slow departures (AR(1), 60 days, sd 0.12 each); noise variance 0.8, within a day a common part (30%) plus an AR(1) chain over hours (0.85), AR(2) across days, correlated 0.3 across series; day and block series are means of their hours, all sd factors 1. Exact: mean (beta_hat - beta_h)^2. Recovered - exact ± se over realisations.

| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |
|---|---|---|---|---|
| (f) hour c+e 14 | 0.260 | 0.256 | -0.0019 ± 0.0014 | -1.3 |
| (f) hour c+e 30 | 0.266 | 0.257 | -0.0047 ± 0.0021 | -2.2 |
| (h) hour curve+kernel e30 b=1 | 0.272 | 0.263 | -0.0048 ± 0.0021 | -2.3 |
| (g) hour curve+block e30 | 0.276 | 0.267 | -0.0048 ± 0.0021 | -2.2 |
| (h) hour curve+kernel e30 b=2 | 0.276 | 0.267 | -0.0049 ± 0.0022 | -2.3 |
| (c) block c+e30 | 0.281 | 0.272 | -0.0049 ± 0.0021 | -2.3 |
| (f) hour c+e 60 | 0.300 | 0.288 | -0.0070 ± 0.0026 | -2.7 |
| (f) hour c+e 90 | 0.322 | 0.310 | -0.0081 ± 0.0028 | -2.9 |
| (a) day c+e30 | 0.364 | 0.357 | -0.0050 ± 0.0021 | -2.4 |

max |z| = 2.9 over 9 estimators.

Run time: 148 s. No OPF solves.
