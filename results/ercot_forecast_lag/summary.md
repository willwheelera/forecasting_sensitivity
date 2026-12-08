# Lag structure of ERCOT load-forecast errors (standardized residual r)

Cells using the most recent earlier year (cell missing from the memory window), summed over targets 2021..2021 and all levels/specs: 48

Zones ['COAST', 'EAST', 'FWEST', 'NCENT', 'NORTH', 'SCENT', 'SOUTH', 'WEST']; test years [2022, 2023, 2024, 2025]; r = (e - b sd0)/sd0 with the Y-1 cell, units of the cell sd. Statistics pool the season-years 2022..2025 where the lagged value is finite; per-year se = sd over years / sqrt(n years). OPF solves: 0.

## 1. Lag correlation corr(r_t, r_(t-k)); pacf from Durbin-Levinson on the pooled acf, k <= 48

|   lag_h |   corr |   se_years |   min_year |   max_year |    pacf |
|--------:|-------:|-----------:|-----------:|-----------:|--------:|
|       1 |  0.947 |      0.004 |      0.934 |      0.955 |   0.947 |
|       2 |  0.875 |      0.01  |      0.844 |      0.889 |  -0.22  |
|       3 |  0.802 |      0.014 |      0.757 |      0.819 |  -0.006 |
|       6 |  0.629 |      0.022 |      0.562 |      0.665 |   0.024 |
|      12 |  0.475 |      0.033 |      0.373 |      0.52  |   0.014 |
|      18 |  0.434 |      0.028 |      0.362 |      0.489 |   0.004 |
|      24 |  0.485 |      0.021 |      0.42  |      0.516 |  -0.028 |
|      36 |  0.287 |      0.033 |      0.192 |      0.352 |   0.005 |
|      48 |  0.34  |      0.021 |      0.296 |      0.386 |  -0.005 |
|      72 |  0.301 |      0.021 |      0.249 |      0.343 | nan     |
|      96 |  0.288 |      0.02  |      0.229 |      0.327 | nan     |
|     120 |  0.276 |      0.023 |      0.208 |      0.322 | nan     |
|     144 |  0.273 |      0.026 |      0.203 |      0.329 | nan     |
|     168 |  0.293 |      0.032 |      0.215 |      0.359 | nan     |

## 2. corr(r_t, EWMA of r ending k h back), rows k, columns half-life H (h)

|   k |     3 |     6 |    12 |    24 |    48 |   168 |   720 |
|----:|------:|------:|------:|------:|------:|------:|------:|
|   1 | 0.846 | 0.787 | 0.721 | 0.652 | 0.588 | 0.504 | 0.426 |
|   6 | 0.613 | 0.609 | 0.592 | 0.562 | 0.53  | 0.481 | 0.418 |
|  12 | 0.512 | 0.528 | 0.526 | 0.511 | 0.495 | 0.465 | 0.412 |
|  24 | 0.46  | 0.448 | 0.442 | 0.442 | 0.445 | 0.443 | 0.404 |
|  36 | 0.324 | 0.349 | 0.371 | 0.392 | 0.412 | 0.429 | 0.398 |
|  48 | 0.335 | 0.338 | 0.352 | 0.374 | 0.398 | 0.421 | 0.394 |
|  72 | 0.299 | 0.307 | 0.326 | 0.353 | 0.382 | 0.412 | 0.389 |

## 2. corr(|r|_t, EWMA of |r| ending k h back), rows k, columns half-life H (h)

|   k |     3 |     6 |    12 |    24 |    48 |   168 |   720 |
|----:|------:|------:|------:|------:|------:|------:|------:|
|   1 | 0.782 | 0.713 | 0.642 | 0.571 | 0.505 | 0.405 | 0.308 |
|   6 | 0.5   | 0.502 | 0.492 | 0.468 | 0.437 | 0.377 | 0.297 |
|  12 | 0.407 | 0.427 | 0.429 | 0.419 | 0.402 | 0.36  | 0.291 |
|  24 | 0.358 | 0.353 | 0.353 | 0.354 | 0.354 | 0.336 | 0.28  |
|  36 | 0.248 | 0.271 | 0.292 | 0.31  | 0.322 | 0.32  | 0.272 |
|  48 | 0.248 | 0.257 | 0.273 | 0.292 | 0.307 | 0.31  | 0.268 |
|  72 | 0.223 | 0.233 | 0.249 | 0.268 | 0.286 | 0.296 | 0.26  |

## 3. Combined forecast, headline = k25h (the day-ahead age, same information as gas_both; rows k=24, 36 are an oracle age, not available day-ahead). Mean log density per zone-hour; diff = variant minus reference; se = spread across years

| k                                         | variant    |   mean_logscore |   diff_vs_default |   se_default |   years_better_default |   diff_vs_gas_both |   se_gas |   years_better_gas |   H_mode |   beta_mean |   gamma_mean |   check_default_vs_gas_file |
|:------------------------------------------|:-----------|----------------:|------------------:|-------------:|-----------------------:|-------------------:|---------:|-------------------:|---------:|------------:|-------------:|----------------------------:|
| k25h (day-ahead, age 25+h)                | beta       |         -7.028  |            0.1286 |       0.0245 |                      4 |            -0.0402 |   0.0043 |                  0 |      168 |      0.8612 |     nan      |                           0 |
| k25h (day-ahead, age 25+h)                | beta_gamma |         -7.0007 |            0.1559 |       0.0284 |                      4 |            -0.0129 |   0.0009 |                  0 |      168 |      0.8308 |       0.4205 |                           0 |
| k=24 oracle age (not available day-ahead) | beta       |         -7.0149 |            0.1417 |       0.0208 |                      4 |            -0.0271 |   0.016  |                  1 |        3 |      0.56   |     nan      |                           0 |
| k=24 oracle age (not available day-ahead) | beta_gamma |         -6.9885 |            0.1681 |       0.0216 |                      4 |            -0.0007 |   0.014  |                  2 |        3 |      0.551  |       0.2485 |                           0 |
| k=36 oracle age (not available day-ahead) | beta       |         -7.0271 |            0.1295 |       0.0244 |                      4 |            -0.0393 |   0.0043 |                  0 |      168 |      0.8626 |     nan      |                           0 |
| k=36 oracle age (not available day-ahead) | beta_gamma |         -6.9997 |            0.1569 |       0.0283 |                      4 |            -0.0119 |   0.0009 |                  0 |      168 |      0.832  |       0.4223 |                           0 |
| k=48 (day-ahead)                          | beta       |         -7.0312 |            0.1254 |       0.0243 |                      4 |            -0.0434 |   0.0043 |                  0 |      168 |      0.851  |     nan      |                           0 |
| k=48 (day-ahead)                          | beta_gamma |         -7.0048 |            0.1519 |       0.0283 |                      4 |            -0.0169 |   0.0011 |                  0 |      168 |      0.8191 |       0.4135 |                           0 |
