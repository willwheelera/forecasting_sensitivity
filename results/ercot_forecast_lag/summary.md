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

## 1b. Lag correlation by season of the target hour t (winter Dec-Feb, spring Mar-May, summer Jun-Aug, autumn Sep-Nov), pooled over test years and zones; corr = pooled pairs, corr_year_mean = mean of the per-year correlations, se = sd of those over season-years / sqrt(n years); hours = local hour of day of t ('all' or 16-19, the battery runs' cell). within = False: r as in section 1 (a season-year's level shift of r counts as correlation); within = True: r minus its (season-year, season, hour, zone) mean and both errors in the same season of the same season-year, the day-to-day correlation for fixed season parameters

| season   | hours   | within   |   lag_h |   corr |   corr_year_mean |   se_years |   n_years |   n_pairs |
|:---------|:--------|:---------|--------:|-------:|-----------------:|-----------:|----------:|----------:|
| winter   | all     | False    |       1 |  0.958 |            0.955 |      0.005 |         4 |     69312 |
| winter   | all     | False    |      24 |  0.495 |            0.464 |      0.044 |         4 |     69312 |
| winter   | all     | False    |      48 |  0.329 |            0.286 |      0.058 |         4 |     69312 |
| winter   | all     | False    |     168 |  0.229 |            0.199 |      0.048 |         4 |     69312 |
| spring   | all     | False    |       1 |  0.942 |            0.941 |      0.001 |         4 |     69856 |
| spring   | all     | False    |      24 |  0.417 |            0.395 |      0.03  |         4 |     69120 |
| spring   | all     | False    |      48 |  0.284 |            0.261 |      0.02  |         4 |     69120 |
| spring   | all     | False    |     168 |  0.262 |            0.236 |      0.038 |         4 |     69120 |
| summer   | all     | False    |       1 |  0.936 |            0.935 |      0.007 |         4 |     70456 |
| summer   | all     | False    |      24 |  0.478 |            0.474 |      0.034 |         4 |     70272 |
| summer   | all     | False    |      48 |  0.328 |            0.325 |      0.026 |         4 |     70272 |
| summer   | all     | False    |     168 |  0.313 |            0.308 |      0.022 |         4 |     70272 |
| autumn   | all     | False    |       1 |  0.951 |            0.952 |      0.004 |         4 |     69080 |
| autumn   | all     | False    |      24 |  0.531 |            0.532 |      0.016 |         4 |     68160 |
| autumn   | all     | False    |      48 |  0.4   |            0.398 |      0.024 |         4 |     67968 |
| autumn   | all     | False    |     168 |  0.352 |            0.338 |      0.025 |         4 |     67008 |
| winter   | 16-19   | False    |      24 |  0.472 |            0.447 |      0.037 |         4 |     11552 |
| winter   | 16-19   | False    |      48 |  0.28  |            0.247 |      0.052 |         4 |     11552 |
| spring   | 16-19   | False    |      24 |  0.399 |            0.382 |      0.038 |         4 |     11520 |
| spring   | 16-19   | False    |      48 |  0.264 |            0.247 |      0.046 |         4 |     11520 |
| summer   | 16-19   | False    |      24 |  0.407 |            0.404 |      0.045 |         4 |     11712 |
| summer   | 16-19   | False    |      48 |  0.233 |            0.234 |      0.061 |         4 |     11712 |
| autumn   | 16-19   | False    |      24 |  0.502 |            0.499 |      0.008 |         4 |     11360 |
| autumn   | 16-19   | False    |      48 |  0.353 |            0.353 |      0.022 |         4 |     11328 |
| winter   | all     | True     |       1 |  0.954 |            0.952 |      0.004 |         4 |     69280 |
| winter   | all     | True     |      24 |  0.363 |            0.35  |      0.039 |         4 |     68544 |
| winter   | all     | True     |      48 |  0.151 |            0.136 |      0.036 |         4 |     67776 |
| winter   | all     | True     |     168 |  0.027 |            0.033 |      0.015 |         4 |     63936 |
| spring   | all     | True     |       1 |  0.941 |            0.941 |      0.003 |         4 |     69824 |
| spring   | all     | True     |      24 |  0.265 |            0.256 |      0.041 |         4 |     68352 |
| spring   | all     | True     |      48 |  0.096 |            0.092 |      0.014 |         4 |     67584 |
| spring   | all     | True     |     168 |  0.07  |            0.067 |      0.033 |         4 |     63744 |
| summer   | all     | True     |       1 |  0.938 |            0.938 |      0.005 |         4 |     70424 |
| summer   | all     | True     |      24 |  0.287 |            0.286 |      0.041 |         4 |     69504 |
| summer   | all     | True     |      48 |  0.086 |            0.085 |      0.036 |         4 |     68736 |
| summer   | all     | True     |     168 |  0.077 |            0.071 |      0.035 |         4 |     64896 |
| autumn   | all     | True     |       1 |  0.943 |            0.943 |      0.006 |         4 |     69056 |
| autumn   | all     | True     |      24 |  0.334 |            0.328 |      0.023 |         4 |     67584 |
| autumn   | all     | True     |      48 |  0.149 |            0.14  |      0.017 |         4 |     66816 |
| autumn   | all     | True     |     168 |  0.07  |            0.047 |      0.038 |         4 |     62976 |
| winter   | 16-19   | True     |      24 |  0.359 |            0.347 |      0.032 |         4 |     11424 |
| winter   | 16-19   | True     |      48 |  0.123 |            0.113 |      0.032 |         4 |     11296 |
| spring   | 16-19   | True     |      24 |  0.246 |            0.24  |      0.029 |         4 |     11392 |
| spring   | 16-19   | True     |      48 |  0.076 |            0.073 |      0.015 |         4 |     11264 |
| summer   | 16-19   | True     |      24 |  0.302 |            0.303 |      0.039 |         4 |     11584 |
| summer   | 16-19   | True     |      48 |  0.098 |            0.107 |      0.056 |         4 |     11456 |
| autumn   | 16-19   | True     |      24 |  0.34  |            0.327 |      0.037 |         4 |     11264 |
| autumn   | 16-19   | True     |      48 |  0.141 |            0.136 |      0.012 |         4 |     11136 |

Summer minus winter, mean over years of the per-year differences (paired by year, so it is the difference of the corr_year_mean values, not of corr)

| within   | hours   |   lag_h |   summer_minus_winter_yearmean |   se_paired_years |   diff_in_se |
|:---------|:--------|--------:|-------------------------------:|------------------:|-------------:|
| False    | all     |      24 |                          0.01  |             0.023 |        0.425 |
| False    | all     |      48 |                          0.039 |             0.04  |        0.977 |
| False    | 16-19   |      24 |                         -0.043 |             0.048 |       -0.902 |
| False    | 16-19   |      48 |                         -0.012 |             0.083 |       -0.146 |
| True     | all     |      24 |                         -0.064 |             0.022 |       -2.973 |
| True     | all     |      48 |                         -0.051 |             0.045 |       -1.137 |
| True     | 16-19   |      24 |                         -0.044 |             0.014 |       -3.132 |
| True     | 16-19   |      48 |                         -0.006 |             0.043 |       -0.135 |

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
