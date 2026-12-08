# Bias tracking by 4-hour block (extension of nyiso_bias_tracking)

Target: day t's mean error in block k (local hour beginning 0-3, ..., 20-23), in units of the block's sd for the calendar month (rms over years of the within-month-year sd of the block's hourly errors). Same lag-2 rolling origin, test years 2018-2025, noise correction (noise autocovariance per block, jointly with the whole-day series for estimators that draw on it) and year bootstrap (1000 replicates, seed 20261221; the same draws in every block). Target (i) only. All estimators scored on the same days per block. Pooled: Delta^2 averaged over the 6 blocks (and the 11 zones), then sqrt. Estimators: see the script's docstring; (a) is the current whole-day tracker applied to every block (the same MW bias in every hour).

## Delta pooled over blocks

Delta ± se; paired difference in Delta^2 against (a) ± se (negative: better than the whole-day tracker).

| estimator | zones | NYCA | Delta^2 - (a), zones | Delta^2 - (a), NYCA |
|---|---|---|---|---|
| (c) block c+e 30 | 0.255 ± 0.018 | 0.236 ± 0.032 | -0.0320 ± 0.0074 | -0.0258 ± 0.0094 |
| (c) block c+e 14 | 0.264 ± 0.013 | 0.255 ± 0.020 | -0.0272 ± 0.0074 | -0.0163 ± 0.0128 |
| (c) block c+e 60 | 0.273 ± 0.023 | 0.248 ± 0.045 | -0.0226 ± 0.0075 | -0.0203 ± 0.0071 |
| (c) block c+e 90 | 0.289 ± 0.024 | 0.262 ± 0.051 | -0.0138 ± 0.0078 | -0.0131 ± 0.0082 |
| (a) day c+e30 | 0.312 ± 0.021 | 0.286 ± 0.039 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 |
| (e) block curve+day kalman | 0.305 ± 0.023 | 0.301 ± 0.047 | -0.0041 ± 0.0044 | +0.0091 ± 0.0071 |
| (b) block curve+day e30 | 0.306 ± 0.023 | 0.311 ± 0.044 | -0.0035 ± 0.0053 | +0.0149 ± 0.0075 |
| (c) block c+e 7 | 0.315 ± 0.012 | 0.310 ± 0.015 | +0.0020 ± 0.0079 | +0.0143 ± 0.0140 |
| (d) block trail 91 | 0.343 ± 0.017 | 0.408 ± 0.028 | +0.0206 ± 0.0121 | +0.0852 ± 0.0105 |
| (d) wd/we trail 91 | 0.359 ± 0.017 | 0.418 ± 0.026 | +0.0315 ± 0.0124 | +0.0934 ± 0.0112 |
| (d) block trail 365 | 0.392 ± 0.024 | 0.491 ± 0.038 | +0.0568 ± 0.0146 | +0.1590 ± 0.0206 |
| (d) wd/we trail 365 | 0.394 ± 0.024 | 0.491 ± 0.037 | +0.0584 ± 0.0149 | +0.1591 ± 0.0200 |
| block curve | 0.521 ± 0.055 | 0.372 ± 0.063 | +0.1739 ± 0.0547 | +0.0567 ± 0.0295 |
| (d) block trail 182 | 0.395 ± 0.023 | 0.526 ± 0.031 | +0.0589 ± 0.0160 | +0.1953 ± 0.0214 |
| (d) wd/we trail 182 | 0.402 ± 0.023 | 0.530 ± 0.030 | +0.0641 ± 0.0160 | +0.1991 ± 0.0211 |

**Recommended: (c) block c+e 30** (lowest pooled Delta^2, zones + NYCA).

**Weekday/weekend split** (Delta^2 of the split minus the plain rolling mean, same window):

| window (days) | zones | NYCA |
|---|---|---|
| 91 | +0.0109 ± 0.0012 | +0.0082 ± 0.0027 |
| 182 | +0.0052 ± 0.0010 | +0.0038 ± 0.0021 |
| 365 | +0.0015 ± 0.0007 | +0.0001 ± 0.0021 |

## Delta per block (zones pooled / NYCA)

| block | (a) day c+e30 | (b) block curve+day e30 | (e) block curve+day kalman | (c) block c+e 30 | (d) block trail 91 | (d) wd/we trail 91 | gain of the recommended over (a), Delta (zones / NYCA) |
|---|---|---|---|---|---|---|---|
| 0-3 | 0.399 / 0.353 | 0.370 / 0.414 | 0.333 / 0.360 | 0.268 / 0.291 | 0.331 / 0.464 | 0.346 / 0.471 | +0.131 / +0.062 |
| 4-7 | 0.356 / 0.398 | 0.367 / 0.456 | 0.347 / 0.445 | 0.281 / 0.334 | 0.345 / 0.424 | 0.357 / 0.424 | +0.076 / +0.064 |
| 8-11 | 0.274 / 0.289 | 0.270 / 0.283 | 0.284 / 0.299 | 0.244 / 0.243 | 0.334 / 0.397 | 0.351 / 0.410 | +0.029 / +0.046 |
| 12-15 | 0.259 / 0.202 | 0.258 / 0.199 | 0.283 / 0.218 | 0.230 / 0.175 | 0.324 / 0.368 | 0.340 / 0.380 | +0.029 / +0.027 |
| 16-19 | 0.285 / 0.184 | 0.267 / 0.162 | 0.287 / 0.175 | 0.253 / 0.156 | 0.376 / 0.387 | 0.393 / 0.401 | +0.032 / +0.028 |
| 20-23 | 0.271 / 0.221 | 0.282 / 0.232 | 0.290 / 0.219 | 0.252 / 0.156 | 0.345 / 0.404 | 0.362 / 0.417 | +0.019 / +0.064 |

Largest gain of (c) block c+e 30 over (a): block 0-3 (+0.131 zones, +0.062 NYCA in Delta).

## Synthetic check (known hour shape)

nyiso_bias_hourblock.synthetic_blocks, 20 realisations (seeds 20261222..): 4 series, 6 blocks, beta_k(t) = 0.6 + 0.3 cos(2 pi k/6) + 0.2 sin(2 pi k/6) cos(season) + common slow level (AR(1), 120 days, sd 0.35) + block-specific slow departure (AR(1), 60 days, sd 0.15); noise AR(2) across days (variance 0.6), correlated 0.5 between blocks and 0.3 across series; whole-day series = mean of the blocks. Exact: mean (beta_hat - beta_k)^2. Pooled over blocks and the first 3 series; recovered - exact ± se over realisations.

| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |
|---|---|---|---|---|
| (c) block c+e 14 | 0.238 | 0.236 | -0.0012 ± 0.0010 | -1.1 |
| (e) block curve+day kalman | 0.247 | 0.245 | -0.0011 ± 0.0010 | -1.2 |
| (c) block c+e 30 | 0.252 | 0.248 | -0.0020 ± 0.0015 | -1.3 |
| (b) block curve+day e30 | 0.266 | 0.262 | -0.0021 ± 0.0016 | -1.3 |
| (c) block c+e 7 | 0.268 | 0.269 | +0.0001 ± 0.0007 | +0.1 |
| (d) block trail 91 | 0.287 | 0.283 | -0.0025 ± 0.0022 | -1.1 |
| (c) block c+e 60 | 0.291 | 0.286 | -0.0025 ± 0.0019 | -1.3 |
| (d) wd/we trail 91 | 0.304 | 0.300 | -0.0023 ± 0.0022 | -1.0 |
| (c) block c+e 90 | 0.315 | 0.311 | -0.0027 ± 0.0020 | -1.3 |
| (d) block trail 182 | 0.347 | 0.343 | -0.0027 ± 0.0025 | -1.1 |
| (a) day c+e30 | 0.349 | 0.346 | -0.0018 ± 0.0017 | -1.0 |
| (d) wd/we trail 182 | 0.354 | 0.350 | -0.0027 ± 0.0025 | -1.1 |
| (d) block trail 365 | 0.378 | 0.374 | -0.0024 ± 0.0023 | -1.0 |
| (d) wd/we trail 365 | 0.381 | 0.378 | -0.0025 ± 0.0023 | -1.1 |
| block curve | 0.421 | 0.416 | -0.0038 ± 0.0021 | -1.8 |

max |z| = 1.8 over 15 estimators.

Run time: 30 s. No OPF solves.
