# Bias tracking by 4-hour block (extension of bias_tracking)

Target: day t's mean error in block k (local hour beginning 0-3, ..., 20-23), in units of the block's trailing sd for the calendar month (rms over earlier season-years of the within-month-year sd of the block's hourly errors). Same lag-2 rolling origin, test years 2008-2025, noise correction (noise autocovariance per block, jointly with the whole-day series for estimators that draw on it) and year bootstrap (1000 replicates, seed 20261221; the same draws in every block). Target (i) only. All estimators scored on the same days per block. Pooled: Delta^2 averaged over the 6 blocks (and the 11 zones), then sqrt. Estimators: see the script's docstring; (a) is the current whole-day tracker applied to every block (the same MW bias in every hour).

## Delta pooled over blocks

Delta ± se; paired difference in Delta^2 against (a) ± se (negative: better than the whole-day tracker).

| estimator | zones | total | Delta^2 - (a), zones | Delta^2 - (a), total |
|---|---|---|---|---|
| (c) block c+e 30 | 0.277 ± 0.020 | 0.211 ± 0.021 | -0.0590 ± 0.0087 | -0.0928 ± 0.0185 |
| (c) block c+e 14 | 0.273 ± 0.013 | 0.236 ± 0.014 | -0.0614 ± 0.0109 | -0.0819 ± 0.0173 |
| (c) block c+e 60 | 0.311 ± 0.027 | 0.216 ± 0.029 | -0.0395 ± 0.0082 | -0.0907 ± 0.0202 |
| (c) block c+e 90 | 0.333 ± 0.031 | 0.224 ± 0.033 | -0.0249 ± 0.0100 | -0.0873 ± 0.0213 |
| (e) block curve+day kalman | 0.311 ± 0.019 | 0.293 ± 0.032 | -0.0389 ± 0.0176 | -0.0514 ± 0.0283 |
| (c) block c+e 7 | 0.318 ± 0.012 | 0.297 ± 0.020 | -0.0345 ± 0.0125 | -0.0492 ± 0.0185 |
| (b) block curve+day e30 | 0.335 ± 0.019 | 0.312 ± 0.028 | -0.0236 ± 0.0127 | -0.0404 ± 0.0267 |
| (d) block trail 91 | 0.355 ± 0.021 | 0.353 ± 0.016 | -0.0098 ± 0.0080 | -0.0131 ± 0.0210 |
| (d) wd/we trail 91 | 0.366 ± 0.021 | 0.363 ± 0.016 | -0.0021 ± 0.0089 | -0.0058 ± 0.0217 |
| (a) day c+e30 | 0.369 ± 0.022 | 0.371 ± 0.027 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 |
| block curve | 0.521 ± 0.049 | 0.316 ± 0.037 | +0.1357 ± 0.0435 | -0.0375 ± 0.0318 |
| (d) wd/we trail 365 | 0.438 ± 0.036 | 0.425 ± 0.022 | +0.0557 ± 0.0190 | +0.0429 ± 0.0273 |
| (d) block trail 365 | 0.440 ± 0.036 | 0.428 ± 0.022 | +0.0577 ± 0.0190 | +0.0460 ± 0.0263 |
| (d) block trail 182 | 0.434 ± 0.030 | 0.482 ± 0.019 | +0.0527 ± 0.0133 | +0.0954 ± 0.0259 |
| (d) wd/we trail 182 | 0.438 ± 0.029 | 0.487 ± 0.019 | +0.0558 ± 0.0135 | +0.0995 ± 0.0263 |

**Recommended: (c) block c+e 30** (lowest pooled Delta^2, zones + total).

**Weekday/weekend split** (Delta^2 of the split minus the plain rolling mean, same window):

| window (days) | zones | total |
|---|---|---|
| 91 | +0.0076 ± 0.0013 | +0.0072 ± 0.0019 |
| 182 | +0.0031 ± 0.0009 | +0.0041 ± 0.0014 |
| 365 | -0.0020 ± 0.0012 | -0.0031 ± 0.0017 |

## Delta per block (zones pooled / total)

| block | (a) day c+e30 | (b) block curve+day e30 | (e) block curve+day kalman | (c) block c+e 30 | (d) block trail 91 | (d) wd/we trail 91 | gain of the recommended over (a), Delta (zones / total) |
|---|---|---|---|---|---|---|---|
| 0-3 | 0.518 / 0.591 | 0.405 / 0.402 | 0.349 / 0.338 | 0.263 / 0.184 | 0.317 / 0.333 | 0.331 / 0.348 | +0.255 / +0.407 |
| 4-7 | 0.329 / 0.296 | 0.314 / 0.268 | 0.281 / 0.216 | 0.260 / 0.178 | 0.322 / 0.288 | 0.332 / 0.300 | +0.069 / +0.118 |
| 8-11 | 0.341 / 0.359 | 0.345 / 0.379 | 0.339 / 0.383 | 0.295 / 0.281 | 0.376 / 0.411 | 0.383 / 0.419 | +0.046 / +0.078 |
| 12-15 | 0.305 / 0.253 | 0.307 / 0.275 | 0.305 / 0.290 | 0.271 / 0.233 | 0.349 / 0.367 | 0.357 / 0.371 | +0.034 / +0.020 |
| 16-19 | 0.348 / 0.279 | 0.321 / 0.231 | 0.306 / 0.230 | 0.301 / 0.205 | 0.409 / 0.391 | 0.420 / 0.401 | +0.047 / +0.075 |
| 20-23 | 0.329 / 0.342 | 0.307 / 0.276 | 0.283 / 0.267 | 0.272 / 0.163 | 0.350 / 0.309 | 0.363 / 0.322 | +0.057 / +0.179 |

Largest gain of (c) block c+e 30 over (a): block 0-3 (+0.255 zones, +0.407 total in Delta).

## Synthetic check (known hour shape)

bias_hourblock.synthetic_blocks, 20 realisations (seeds 20261222..): 4 series, 6 blocks, beta_k(t) = 0.6 + 0.3 cos(2 pi k/6) + 0.2 sin(2 pi k/6) cos(season) + common slow level (AR(1), 120 days, sd 0.35) + block-specific slow departure (AR(1), 60 days, sd 0.15); noise AR(2) across days (variance 0.6), correlated 0.5 between blocks and 0.3 across series; whole-day series = mean of the blocks. Exact: mean (beta_hat - beta_k)^2. Pooled over blocks and the first 3 series; recovered - exact ± se over realisations.

| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |
|---|---|---|---|---|
| (c) block c+e 14 | 0.237 | 0.233 | -0.0022 ± 0.0006 | -3.5 |
| (e) block curve+day kalman | 0.243 | 0.237 | -0.0027 ± 0.0007 | -3.8 |
| (c) block c+e 30 | 0.247 | 0.241 | -0.0031 ± 0.0008 | -3.7 |
| (b) block curve+day e30 | 0.260 | 0.254 | -0.0032 ± 0.0008 | -3.8 |
| (c) block c+e 7 | 0.269 | 0.267 | -0.0009 ± 0.0005 | -1.9 |
| (c) block c+e 60 | 0.282 | 0.275 | -0.0037 ± 0.0010 | -3.7 |
| (d) block trail 91 | 0.286 | 0.279 | -0.0035 ± 0.0011 | -3.4 |
| (d) wd/we trail 91 | 0.302 | 0.297 | -0.0031 ± 0.0011 | -2.8 |
| (c) block c+e 90 | 0.305 | 0.299 | -0.0040 ± 0.0011 | -3.7 |
| (d) block trail 182 | 0.341 | 0.335 | -0.0041 ± 0.0012 | -3.4 |
| (a) day c+e30 | 0.348 | 0.343 | -0.0035 ± 0.0009 | -3.8 |
| (d) wd/we trail 182 | 0.348 | 0.343 | -0.0039 ± 0.0012 | -3.1 |
| (d) block trail 365 | 0.375 | 0.369 | -0.0046 ± 0.0013 | -3.5 |
| (d) wd/we trail 365 | 0.378 | 0.372 | -0.0044 ± 0.0013 | -3.3 |
| block curve | 0.404 | 0.398 | -0.0047 ± 0.0017 | -2.8 |

max |z| = 3.8 over 15 estimators.

Run time: 80 s. No OPF solves.
