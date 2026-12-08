# Bias tracking by 4-hour block (extension of bias_tracking)

Target: day t's mean error in block k (local hour beginning 0-3, ..., 20-23), in units of the block's trailing sd for the calendar month (rms over earlier season-years of the within-month-year sd of the block's hourly errors). Same lag-2 rolling origin, test years 2020-2025, noise correction (noise autocovariance per block, jointly with the whole-day series for estimators that draw on it) and year bootstrap (1000 replicates, seed 20261221; the same draws in every block). Target (i) only. All estimators scored on the same days per block. Pooled: Delta^2 averaged over the 6 blocks (and the 8 zones), then sqrt. Estimators: see the script's docstring; (a) is the current whole-day tracker applied to every block (the same MW bias in every hour).

## Delta pooled over blocks

Delta ± se; paired difference in Delta^2 against (a) ± se (negative: better than the whole-day tracker).

| estimator | zones | total | Delta^2 - (a), zones | Delta^2 - (a), total |
|---|---|---|---|---|
| (c) block c+e 14 | 0.477 ± 0.030 | 0.310 ± 0.021 | -0.1410 ± 0.0269 | -0.0882 ± 0.0177 |
| (c) block c+e 30 | 0.520 ± 0.049 | 0.304 ± 0.028 | -0.0985 ± 0.0069 | -0.0919 ± 0.0109 |
| (c) block c+e 7 | 0.506 ± 0.026 | 0.361 ± 0.026 | -0.1123 ± 0.0492 | -0.0540 ± 0.0281 |
| (c) block c+e 60 | 0.589 ± 0.063 | 0.324 ± 0.038 | -0.0214 ± 0.0249 | -0.0793 ± 0.0123 |
| (b) block curve+day e30 | 0.590 ± 0.036 | 0.357 ± 0.030 | -0.0213 ± 0.0152 | -0.0568 ± 0.0097 |
| (d) block trail 91 | 0.628 ± 0.070 | 0.342 ± 0.037 | +0.0251 ± 0.0406 | -0.0676 ± 0.0158 |
| (c) block c+e 90 | 0.632 ± 0.068 | 0.337 ± 0.042 | +0.0302 ± 0.0363 | -0.0707 ± 0.0149 |
| (d) wd/we trail 91 | 0.646 ± 0.069 | 0.361 ± 0.035 | +0.0486 ± 0.0424 | -0.0544 ± 0.0152 |
| (a) day c+e30 | 0.607 ± 0.043 | 0.429 ± 0.017 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 |
| (d) block trail 365 | 0.752 ± 0.082 | 0.364 ± 0.051 | +0.1971 ± 0.0789 | -0.0518 ± 0.0223 |
| (d) wd/we trail 365 | 0.755 ± 0.082 | 0.367 ± 0.049 | +0.2019 ± 0.0800 | -0.0497 ± 0.0220 |
| (d) wd/we trail 182 | 0.746 ± 0.082 | 0.386 ± 0.048 | +0.1880 ± 0.0794 | -0.0355 ± 0.0230 |
| block curve | 0.937 ± 0.068 | 0.411 ± 0.048 | +0.5086 ± 0.0984 | -0.0154 ± 0.0248 |
| (e) block curve+day kalman | nan ± nan | 0.363 ± 0.041 | +nan ± nan | -0.0525 ± 0.0173 |
| (d) block trail 182 | 0.736 ± 0.082 | 0.377 ± 0.049 | +0.1734 ± 0.0783 | -0.0420 ± 0.0227 |

**Recommended: (c) block c+e 14** (lowest pooled Delta^2, zones + total).

**Weekday/weekend split** (Delta^2 of the split minus the plain rolling mean, same window):

| window (days) | zones | total |
|---|---|---|
| 91 | +0.0235 ± 0.0029 | +0.0133 ± 0.0021 |
| 182 | +0.0146 ± 0.0026 | +0.0065 ± 0.0016 |
| 365 | +0.0048 ± 0.0019 | +0.0021 ± 0.0026 |

## Delta per block (zones pooled / total)

| block | (a) day c+e30 | (b) block curve+day e30 | (e) block curve+day kalman | (c) block c+e 14 | (d) block trail 91 | (d) wd/we trail 91 | gain of the recommended over (a), Delta (zones / total) |
|---|---|---|---|---|---|---|---|
| 0-3 | 0.656 / 0.487 | 0.615 / 0.408 | nan / 0.393 | 0.482 / 0.321 | 0.646 / 0.396 | 0.666 / 0.417 | +0.174 / +0.166 |
| 4-7 | 0.720 / 0.656 | 0.645 / 0.440 | nan / 0.428 | 0.500 / 0.330 | 0.696 / 0.415 | 0.714 / 0.436 | +0.220 / +0.326 |
| 8-11 | 0.596 / 0.420 | 0.608 / 0.428 | nan / 0.487 | 0.486 / 0.326 | 0.615 / 0.361 | 0.632 / 0.379 | +0.110 / +0.094 |
| 12-15 | 0.571 / 0.362 | 0.594 / 0.304 | nan / 0.323 | 0.478 / 0.313 | 0.617 / 0.317 | 0.635 / 0.331 | +0.093 / +0.049 |
| 16-19 | 0.547 / 0.262 | 0.524 / 0.242 | nan / 0.225 | 0.450 / 0.275 | 0.570 / 0.257 | 0.585 / 0.277 | +0.096 / -0.012 |
| 20-23 | 0.534 / 0.250 | 0.542 / 0.266 | nan / 0.249 | 0.466 / 0.292 | 0.614 / 0.274 | 0.637 / 0.294 | +0.067 / -0.042 |

Largest gain of (c) block c+e 14 over (a): block 4-7 (+0.220 zones, +0.326 total in Delta).

## Synthetic check (known hour shape)

bias_hourblock.synthetic_blocks, 20 realisations (seeds 20261222..): 4 series, 6 blocks, beta_k(t) = 0.6 + 0.3 cos(2 pi k/6) + 0.2 sin(2 pi k/6) cos(season) + common slow level (AR(1), 120 days, sd 0.35) + block-specific slow departure (AR(1), 60 days, sd 0.15); noise AR(2) across days (variance 0.6), correlated 0.5 between blocks and 0.3 across series; whole-day series = mean of the blocks. Exact: mean (beta_hat - beta_k)^2. Pooled over blocks and the first 3 series; recovered - exact ± se over realisations.

| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |
|---|---|---|---|---|
| (c) block c+e 14 | 0.240 | 0.235 | -0.0020 ± 0.0010 | -2.1 |
| (c) block c+e 30 | 0.254 | 0.246 | -0.0040 ± 0.0015 | -2.7 |
| (e) block curve+day kalman | 0.255 | 0.249 | -0.0034 ± 0.0013 | -2.6 |
| (b) block curve+day e30 | 0.269 | 0.261 | -0.0043 ± 0.0017 | -2.6 |
| (c) block c+e 7 | 0.270 | 0.270 | +0.0002 ± 0.0009 | +0.3 |
| (d) block trail 91 | 0.290 | 0.280 | -0.0055 ± 0.0020 | -2.7 |
| (c) block c+e 60 | 0.292 | 0.283 | -0.0055 ± 0.0019 | -2.9 |
| (d) wd/we trail 91 | 0.306 | 0.297 | -0.0058 ± 0.0021 | -2.7 |
| (c) block c+e 90 | 0.317 | 0.306 | -0.0063 ± 0.0021 | -3.0 |
| (d) block trail 182 | 0.347 | 0.338 | -0.0056 ± 0.0024 | -2.4 |
| (a) day c+e30 | 0.352 | 0.347 | -0.0036 ± 0.0015 | -2.3 |
| (d) wd/we trail 182 | 0.354 | 0.346 | -0.0055 ± 0.0025 | -2.2 |
| (d) block trail 365 | 0.376 | 0.366 | -0.0072 ± 0.0025 | -2.9 |
| (d) wd/we trail 365 | 0.379 | 0.370 | -0.0073 ± 0.0026 | -2.8 |
| block curve | 0.415 | 0.406 | -0.0078 ± 0.0025 | -3.1 |

max |z| = 3.1 over 15 estimators.

Run time: 23 s. No OPF solves.
