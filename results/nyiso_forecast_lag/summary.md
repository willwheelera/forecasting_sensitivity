# Lag structure of NYISO load-forecast errors (standardized residual r)

Cells using the most recent earlier year (cell missing from the memory window), summed over targets none and all levels/specs: 0

Zones ['CAPITL', 'CENTRL', 'DUNWOD', 'GENESE', 'HUDVL', 'LONGIL', 'MHKVL', 'MILLWD', 'NORTH', 'NYC', 'WEST']; test years [2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025]; r = (e - b sd0)/sd0 with the Y-1 cell, units of the cell sd. Statistics pool the season-years 2010..2025 where the lagged value is finite; per-year se = sd over years / sqrt(n years). OPF solves: 0.

## 1. Lag correlation corr(r_t, r_(t-k)); pacf from Durbin-Levinson on the pooled acf, k <= 48

|   lag_h |   corr |   se_years |   min_year |   max_year |    pacf |
|--------:|-------:|-----------:|-----------:|-----------:|--------:|
|       1 |  0.921 |      0.004 |      0.885 |      0.942 |   0.921 |
|       2 |  0.831 |      0.006 |      0.786 |      0.881 |  -0.114 |
|       3 |  0.753 |      0.01  |      0.685 |      0.833 |   0.033 |
|       6 |  0.577 |      0.018 |      0.483 |      0.74  |   0.01  |
|      12 |  0.426 |      0.024 |      0.299 |      0.643 |   0.019 |
|      18 |  0.381 |      0.022 |      0.263 |      0.588 |   0.032 |
|      24 |  0.455 |      0.019 |      0.345 |      0.629 |   0.023 |
|      36 |  0.222 |      0.025 |      0.091 |      0.46  |   0.002 |
|      48 |  0.248 |      0.024 |      0.096 |      0.468 |   0.018 |
|      72 |  0.196 |      0.024 |      0.021 |      0.419 | nan     |
|      96 |  0.174 |      0.023 |     -0.022 |      0.39  | nan     |
|     120 |  0.158 |      0.022 |     -0.02  |      0.376 | nan     |
|     144 |  0.15  |      0.022 |      0.005 |      0.393 | nan     |
|     168 |  0.159 |      0.022 |      0.042 |      0.411 | nan     |

## 1b. Lag correlation by season of the target hour t (winter Dec-Feb, spring Mar-May, summer Jun-Aug, autumn Sep-Nov), pooled over test years and zones; corr = pooled pairs, corr_year_mean = mean of the per-year correlations, se = sd of those over season-years / sqrt(n years); hours = local hour of day of t ('all' or 16-19, the battery runs' cell). within = False: r as in section 1 (a season-year's level shift of r counts as correlation); within = True: r minus its (season-year, season, hour, zone) mean and both errors in the same season of the same season-year, the day-to-day correlation for fixed season parameters

| season   | hours   | within   |   lag_h |   corr |   corr_year_mean |   se_years |   n_years |   n_pairs |
|:---------|:--------|:---------|--------:|-------:|-----------------:|-----------:|----------:|----------:|
| winter   | all     | False    |       1 |  0.921 |            0.915 |      0.005 |        16 |    381194 |
| winter   | all     | False    |      24 |  0.4   |            0.411 |      0.018 |        16 |    381194 |
| winter   | all     | False    |      48 |  0.189 |            0.182 |      0.02  |        16 |    381194 |
| winter   | all     | False    |     168 |  0.141 |            0.129 |      0.015 |        16 |    381194 |
| spring   | all     | False    |       1 |  0.917 |            0.913 |      0.004 |        16 |    384182 |
| spring   | all     | False    |      24 |  0.48  |            0.45  |      0.022 |        16 |    379872 |
| spring   | all     | False    |      48 |  0.287 |            0.248 |      0.03  |        16 |    379608 |
| spring   | all     | False    |     168 |  0.192 |            0.147 |      0.033 |        16 |    378288 |
| summer   | all     | False    |       1 |  0.923 |            0.918 |      0.004 |        16 |    388608 |
| summer   | all     | False    |      24 |  0.441 |            0.404 |      0.029 |        16 |    388608 |
| summer   | all     | False    |      48 |  0.247 |            0.198 |      0.037 |        16 |    388608 |
| summer   | all     | False    |     168 |  0.2   |            0.149 |      0.038 |        16 |    388608 |
| autumn   | all     | False    |       1 |  0.924 |            0.917 |      0.005 |        16 |    379916 |
| autumn   | all     | False    |      24 |  0.503 |            0.465 |      0.026 |        16 |    375846 |
| autumn   | all     | False    |      48 |  0.276 |            0.233 |      0.029 |        16 |    375846 |
| autumn   | all     | False    |     168 |  0.104 |            0.08  |      0.028 |        16 |    375846 |
| winter   | 16-19   | False    |      24 |  0.5   |            0.47  |      0.014 |        16 |     63536 |
| winter   | 16-19   | False    |      48 |  0.251 |            0.21  |      0.02  |        16 |     63536 |
| spring   | 16-19   | False    |      24 |  0.449 |            0.401 |      0.023 |        16 |     63316 |
| spring   | 16-19   | False    |      48 |  0.253 |            0.194 |      0.03  |        16 |     63272 |
| summer   | 16-19   | False    |      24 |  0.416 |            0.371 |      0.032 |        16 |     64768 |
| summer   | 16-19   | False    |      48 |  0.214 |            0.159 |      0.04  |        16 |     64768 |
| autumn   | 16-19   | False    |      24 |  0.525 |            0.483 |      0.022 |        16 |     62656 |
| autumn   | 16-19   | False    |      48 |  0.285 |            0.23  |      0.028 |        16 |     62656 |
| winter   | all     | True     |       1 |  0.923 |            0.92  |      0.003 |        16 |    381018 |
| winter   | all     | True     |      24 |  0.313 |            0.34  |      0.016 |        16 |    376970 |
| winter   | all     | True     |      48 |  0.072 |            0.082 |      0.015 |        16 |    372746 |
| winter   | all     | True     |     168 |  0.022 |            0.027 |      0.011 |        16 |    351626 |
| spring   | all     | True     |       1 |  0.913 |            0.914 |      0.004 |        16 |    384017 |
| spring   | all     | True     |      24 |  0.359 |            0.358 |      0.014 |        16 |    375912 |
| spring   | all     | True     |      48 |  0.123 |            0.123 |      0.02  |        16 |    371688 |
| spring   | all     | True     |     168 |  0.006 |            0.001 |      0.021 |        16 |    350568 |
| summer   | all     | True     |       1 |  0.922 |            0.921 |      0.004 |        16 |    388432 |
| summer   | all     | True     |      24 |  0.301 |            0.3   |      0.014 |        16 |    384384 |
| summer   | all     | True     |      48 |  0.059 |            0.058 |      0.014 |        16 |    380160 |
| summer   | all     | True     |     168 |  0.011 |            0.012 |      0.014 |        16 |    359040 |
| autumn   | all     | True     |       1 |  0.921 |            0.916 |      0.006 |        16 |    379740 |
| autumn   | all     | True     |      24 |  0.409 |            0.386 |      0.024 |        16 |    371622 |
| autumn   | all     | True     |      48 |  0.139 |            0.117 |      0.023 |        16 |    367398 |
| autumn   | all     | True     |     168 | -0.076 |           -0.064 |      0.021 |        16 |    346289 |
| winter   | 16-19   | True     |      24 |  0.399 |            0.395 |      0.013 |        16 |     62832 |
| winter   | 16-19   | True     |      48 |  0.103 |            0.101 |      0.018 |        16 |     62128 |
| spring   | 16-19   | True     |      24 |  0.345 |            0.341 |      0.021 |        16 |     62656 |
| spring   | 16-19   | True     |      48 |  0.114 |            0.114 |      0.027 |        16 |     61952 |
| summer   | 16-19   | True     |      24 |  0.302 |            0.296 |      0.017 |        16 |     64064 |
| summer   | 16-19   | True     |      48 |  0.061 |            0.059 |      0.017 |        16 |     63360 |
| autumn   | 16-19   | True     |      24 |  0.438 |            0.412 |      0.021 |        16 |     61952 |
| autumn   | 16-19   | True     |      48 |  0.151 |            0.123 |      0.024 |        16 |     61248 |

Summer minus winter, mean over years of the per-year differences (paired by year, so it is the difference of the corr_year_mean values, not of corr)

| within   | hours   |   lag_h |   summer_minus_winter_yearmean |   se_paired_years |   diff_in_se |
|:---------|:--------|--------:|-------------------------------:|------------------:|-------------:|
| False    | all     |      24 |                         -0.007 |             0.038 |       -0.192 |
| False    | all     |      48 |                          0.016 |             0.045 |        0.354 |
| False    | 16-19   |      24 |                         -0.099 |             0.041 |       -2.444 |
| False    | 16-19   |      48 |                         -0.051 |             0.046 |       -1.126 |
| True     | all     |      24 |                         -0.04  |             0.025 |       -1.587 |
| True     | all     |      48 |                         -0.024 |             0.019 |       -1.286 |
| True     | 16-19   |      24 |                         -0.099 |             0.028 |       -3.509 |
| True     | 16-19   |      48 |                         -0.041 |             0.02  |       -2.046 |

## 2. corr(r_t, EWMA of r ending k h back), rows k, columns half-life H (h)

|   k |     3 |     6 |    12 |    24 |    48 |   168 |   720 |
|----:|------:|------:|------:|------:|------:|------:|------:|
|   1 | 0.816 | 0.754 | 0.681 | 0.599 | 0.517 | 0.408 | 0.329 |
|   6 | 0.567 | 0.563 | 0.54  | 0.497 | 0.446 | 0.378 | 0.319 |
|  12 | 0.465 | 0.48  | 0.468 | 0.436 | 0.401 | 0.357 | 0.312 |
|  24 | 0.417 | 0.391 | 0.367 | 0.347 | 0.333 | 0.326 | 0.301 |
|  36 | 0.245 | 0.259 | 0.267 | 0.274 | 0.282 | 0.304 | 0.293 |
|  48 | 0.234 | 0.23  | 0.234 | 0.245 | 0.259 | 0.293 | 0.289 |
|  72 | 0.19  | 0.191 | 0.201 | 0.216 | 0.236 | 0.282 | 0.284 |

## 2. corr(|r|_t, EWMA of |r| ending k h back), rows k, columns half-life H (h)

|   k |     3 |     6 |    12 |    24 |    48 |   168 |   720 |
|----:|------:|------:|------:|------:|------:|------:|------:|
|   1 | 0.739 | 0.67  | 0.598 | 0.527 | 0.462 | 0.369 | 0.282 |
|   6 | 0.448 | 0.451 | 0.443 | 0.42  | 0.393 | 0.34  | 0.272 |
|  12 | 0.353 | 0.375 | 0.38  | 0.372 | 0.358 | 0.324 | 0.266 |
|  24 | 0.32  | 0.314 | 0.312 | 0.312 | 0.314 | 0.303 | 0.257 |
|  36 | 0.21  | 0.232 | 0.251 | 0.268 | 0.283 | 0.287 | 0.251 |
|  48 | 0.211 | 0.218 | 0.231 | 0.25  | 0.268 | 0.279 | 0.247 |
|  72 | 0.179 | 0.189 | 0.207 | 0.23  | 0.252 | 0.267 | 0.241 |

## 3. Combined forecast, headline = k25h (the day-ahead age, same information as gas_both; rows k=24, 36 are an oracle age, not available day-ahead). Mean log density per zone-hour; diff = variant minus reference; se = spread across years

| k                                         | variant    |   mean_logscore |   diff_vs_default |   se_default |   years_better_default |   diff_vs_gas_both |   se_gas |   years_better_gas |   H_mode |   beta_mean |   gamma_mean |   check_default_vs_gas_file |
|:------------------------------------------|:-----------|----------------:|------------------:|-------------:|-----------------------:|-------------------:|---------:|-------------------:|---------:|------------:|-------------:|----------------------------:|
| k25h (day-ahead, age 25+h)                | beta       |         -5.3122 |            0.0573 |       0.0127 |                     15 |            -0.0261 |   0.0022 |                  0 |      168 |      0.7713 |     nan      |                           0 |
| k25h (day-ahead, age 25+h)                | beta_gamma |         -5.2933 |            0.0762 |       0.0124 |                     16 |            -0.0072 |   0.0023 |                  1 |      168 |      0.6995 |       0.4749 |                           0 |
| k=24 oracle age (not available day-ahead) | beta       |         -5.258  |            0.1115 |       0.0124 |                     16 |             0.0281 |   0.0075 |                 14 |        3 |      0.5436 |     nan      |                           0 |
| k=24 oracle age (not available day-ahead) | beta_gamma |         -5.238  |            0.1314 |       0.0142 |                     16 |             0.0481 |   0.0072 |                 15 |        3 |      0.5254 |       0.2494 |                           0 |
| k=36 oracle age (not available day-ahead) | beta       |         -5.312  |            0.0575 |       0.0127 |                     15 |            -0.0259 |   0.0022 |                  0 |      168 |      0.774  |     nan      |                           0 |
| k=36 oracle age (not available day-ahead) | beta_gamma |         -5.293  |            0.0764 |       0.0124 |                     16 |            -0.0069 |   0.0023 |                  1 |      168 |      0.7028 |       0.4773 |                           0 |
| k=48 (day-ahead)                          | beta       |         -5.3161 |            0.0534 |       0.0124 |                     15 |            -0.03   |   0.0024 |                  0 |      168 |      0.7485 |     nan      |                           0 |
| k=48 (day-ahead)                          | beta_gamma |         -5.2981 |            0.0714 |       0.0123 |                     16 |            -0.012  |   0.0023 |                  1 |      168 |      0.6733 |       0.4626 |                           0 |
