# Score-driven (GAS) bias/scale update vs yearly step (NYISO)

Raw ISO forecast errors (actual - raw ISO day-ahead forecast, MW). Test years 2010..2025; mean log predictive density per zone-hour, all zones pooled; diff = variant minus reference (positive = better), paired by year, se over years. Deterministic (no randomness). OPF solves: 0. Cells using the most recent earlier year (cell missing from the memory window), summed over targets none and all levels/specs: 0 (fallback cells use the raw earlier-year value, not a pooled one). Model, 2-day lag and I^-1 scaling: see experiments/forecast_gas.py docstring.

| variant             |   mean_logscore |   diff_vs_default |   se_default |   years_better_default |   diff_vs_mem3 |   se_mem3 |   years_better_mem3 |   diff_vs_gas_both |   se_gas_both |   years_better_gas_both |
|:--------------------|----------------:|------------------:|-------------:|-----------------------:|---------------:|----------:|--------------------:|-------------------:|--------------:|------------------------:|
| gas_both_harm_blend |         -5.2451 |            0.1243 |       0.0134 |                     16 |         0.1026 |    0.0142 |                  16 |             0.041  |        0.0056 |                      16 |
| harm_blend          |         -5.2539 |            0.1155 |       0.0124 |                     16 |         0.0938 |    0.0139 |                  16 |             0.0322 |        0.0051 |                      16 |
| gas_both_harm_ewma  |         -5.2544 |            0.115  |       0.0141 |                     16 |         0.0933 |    0.0143 |                  16 |             0.0317 |        0.0058 |                      16 |
| harm_ewma           |         -5.262  |            0.1075 |       0.0137 |                     16 |         0.0857 |    0.0143 |                  16 |             0.0242 |        0.0053 |                      16 |
| gas_both_kalman     |         -5.2655 |            0.1039 |       0.0145 |                     16 |         0.0822 |    0.0134 |                  16 |             0.0206 |        0.0058 |                      14 |
| gas_both_mem3       |         -5.2661 |            0.1033 |       0.0147 |                     16 |         0.0816 |    0.0136 |                  16 |             0.02   |        0.0056 |                      16 |
| gas_both            |         -5.2861 |            0.0833 |       0.0135 |                     16 |         0.0616 |    0.0158 |                  15 |             0      |        0      |                       0 |
| gas_loc             |         -5.3102 |            0.0592 |       0.0125 |                     15 |         0.0375 |    0.0144 |                  12 |            -0.0241 |        0.0028 |                       1 |
| pool_kalman         |         -5.3431 |            0.0263 |       0.0126 |                     11 |         0.0046 |    0.0044 |                   9 |            -0.057  |        0.0155 |                       1 |
| mem3                |         -5.3477 |            0.0217 |       0.0119 |                      9 |         0      |    0      |                   0 |            -0.0616 |        0.0158 |                       1 |
| default             |         -5.3694 |            0      |       0      |                      0 |        -0.0217 |    0.0119 |                   7 |            -0.0833 |        0.0135 |                       0 |

Fitted static parameters (pooled over zones, ML on years <= Y-1):

| variant             |   ('phi_m', 'mean') |   ('phi_m', 'min') |   ('phi_m', 'max') |   ('alpha_m', 'mean') |   ('alpha_m', 'min') |   ('alpha_m', 'max') |   ('phi_h', 'mean') |   ('phi_h', 'min') |   ('phi_h', 'max') |   ('alpha_h', 'mean') |   ('alpha_h', 'min') |   ('alpha_h', 'max') |
|:--------------------|--------------------:|-------------------:|-------------------:|----------------------:|---------------------:|---------------------:|--------------------:|-------------------:|-------------------:|----------------------:|---------------------:|---------------------:|
| gas_both            |               0.991 |              0.99  |              0.992 |                 0.046 |                0.044 |                0.052 |               0.926 |              0.898 |              0.955 |                 0.081 |                0.071 |                0.091 |
| gas_both_harm_blend |              -0.125 |             -0.291 |              0.03  |                 0.182 |                0.166 |                0.198 |               0.233 |              0.06  |              0.367 |                 0.1   |                0.082 |                0.116 |
| gas_both_harm_ewma  |              -0.299 |             -0.428 |             -0.091 |                 0.175 |                0.161 |                0.187 |               0.145 |              0.05  |              0.256 |                 0.106 |                0.084 |                0.124 |
| gas_both_kalman     |               0.991 |              0.99  |              0.992 |                 0.037 |                0.035 |                0.044 |               0.93  |              0.921 |              0.939 |                 0.081 |                0.077 |                0.087 |
| gas_both_mem3       |               0.991 |              0.988 |              0.992 |                 0.039 |                0.037 |                0.044 |               0.934 |              0.927 |              0.941 |                 0.081 |                0.077 |                0.088 |
| gas_loc             |               0.99  |              0.989 |              0.991 |                 0.055 |                0.051 |                0.065 |             nan     |            nan     |            nan     |               nan     |              nan     |              nan     |

Per year:

|   year | variant             |   phi_m |   alpha_m |   phi_h |   alpha_h |
|-------:|:--------------------|--------:|----------:|--------:|----------:|
|   2010 | gas_loc             |   0.989 |     0.057 | nan     |   nan     |
|   2010 | gas_both            |   0.99  |     0.049 |   0.952 |     0.077 |
|   2010 | gas_both_mem3       |   0.988 |     0.042 |   0.938 |     0.085 |
|   2010 | gas_both_kalman     |   0.99  |     0.043 |   0.937 |     0.082 |
|   2010 | gas_both_harm_blend |   0.005 |     0.198 |   0.06  |     0.091 |
|   2010 | gas_both_harm_ewma  |  -0.123 |     0.187 |   0.054 |     0.089 |
|   2011 | gas_loc             |   0.99  |     0.051 | nan     |   nan     |
|   2011 | gas_both            |   0.99  |     0.046 |   0.955 |     0.071 |
|   2011 | gas_both_mem3       |   0.989 |     0.039 |   0.938 |     0.079 |
|   2011 | gas_both_kalman     |   0.99  |     0.038 |   0.938 |     0.077 |
|   2011 | gas_both_harm_blend |  -0.02  |     0.192 |   0.138 |     0.082 |
|   2011 | gas_both_harm_ewma  |  -0.165 |     0.187 |   0.05  |     0.084 |
|   2012 | gas_loc             |   0.989 |     0.065 | nan     |   nan     |
|   2012 | gas_both            |   0.99  |     0.05  |   0.952 |     0.073 |
|   2012 | gas_both_mem3       |   0.99  |     0.044 |   0.941 |     0.079 |
|   2012 | gas_both_kalman     |   0.99  |     0.044 |   0.939 |     0.078 |
|   2012 | gas_both_harm_blend |   0.03  |     0.192 |   0.367 |     0.085 |
|   2012 | gas_both_harm_ewma  |  -0.091 |     0.182 |   0.256 |     0.088 |
|   2013 | gas_loc             |   0.99  |     0.064 | nan     |   nan     |
|   2013 | gas_both            |   0.992 |     0.052 |   0.927 |     0.082 |
|   2013 | gas_both_mem3       |   0.99  |     0.043 |   0.927 |     0.087 |
|   2013 | gas_both_kalman     |   0.99  |     0.042 |   0.925 |     0.086 |
|   2013 | gas_both_harm_blend |   0.016 |     0.193 |   0.264 |     0.103 |
|   2013 | gas_both_harm_ewma  |  -0.17  |     0.177 |   0.182 |     0.107 |
|   2014 | gas_loc             |   0.99  |     0.06  | nan     |   nan     |
|   2014 | gas_both            |   0.992 |     0.049 |   0.933 |     0.083 |
|   2014 | gas_both_mem3       |   0.991 |     0.041 |   0.928 |     0.088 |
|   2014 | gas_both_kalman     |   0.991 |     0.04  |   0.924 |     0.087 |
|   2014 | gas_both_harm_blend |  -0.032 |     0.187 |   0.315 |     0.099 |
|   2014 | gas_both_harm_ewma  |  -0.246 |     0.175 |   0.206 |     0.103 |
|   2015 | gas_loc             |   0.99  |     0.058 | nan     |   nan     |
|   2015 | gas_both            |   0.992 |     0.047 |   0.939 |     0.079 |
|   2015 | gas_both_mem3       |   0.991 |     0.04  |   0.934 |     0.085 |
|   2015 | gas_both_kalman     |   0.991 |     0.038 |   0.928 |     0.084 |
|   2015 | gas_both_harm_blend |  -0.036 |     0.183 |   0.31  |     0.096 |
|   2015 | gas_both_harm_ewma  |  -0.225 |     0.172 |   0.206 |     0.1   |
|   2016 | gas_loc             |   0.991 |     0.054 | nan     |   nan     |
|   2016 | gas_both            |   0.992 |     0.044 |   0.942 |     0.077 |
|   2016 | gas_both_mem3       |   0.991 |     0.037 |   0.936 |     0.083 |
|   2016 | gas_both_kalman     |   0.992 |     0.035 |   0.928 |     0.083 |
|   2016 | gas_both_harm_blend |  -0.121 |     0.182 |   0.344 |     0.09  |
|   2016 | gas_both_harm_ewma  |  -0.356 |     0.174 |   0.218 |     0.095 |
|   2017 | gas_loc             |   0.991 |     0.052 | nan     |   nan     |
|   2017 | gas_both            |   0.991 |     0.045 |   0.898 |     0.091 |
|   2017 | gas_both_mem3       |   0.992 |     0.037 |   0.928 |     0.084 |
|   2017 | gas_both_kalman     |   0.991 |     0.036 |   0.921 |     0.084 |
|   2017 | gas_both_harm_blend |  -0.181 |     0.187 |   0.189 |     0.116 |
|   2017 | gas_both_harm_ewma  |  -0.403 |     0.18  |   0.116 |     0.124 |
|   2018 | gas_loc             |   0.99  |     0.053 | nan     |   nan     |
|   2018 | gas_both            |   0.991 |     0.045 |   0.905 |     0.087 |
|   2018 | gas_both_mem3       |   0.991 |     0.037 |   0.933 |     0.081 |
|   2018 | gas_both_kalman     |   0.992 |     0.036 |   0.927 |     0.08  |
|   2018 | gas_both_harm_blend |  -0.21  |     0.183 |   0.194 |     0.111 |
|   2018 | gas_both_harm_ewma  |  -0.417 |     0.178 |   0.106 |     0.12  |
|   2019 | gas_loc             |   0.99  |     0.052 | nan     |   nan     |
|   2019 | gas_both            |   0.99  |     0.045 |   0.908 |     0.087 |
|   2019 | gas_both_mem3       |   0.991 |     0.037 |   0.932 |     0.082 |
|   2019 | gas_both_kalman     |   0.991 |     0.035 |   0.927 |     0.081 |
|   2019 | gas_both_harm_blend |  -0.113 |     0.187 |   0.225 |     0.108 |
|   2019 | gas_both_harm_ewma  |  -0.302 |     0.181 |   0.132 |     0.117 |
|   2020 | gas_loc             |   0.99  |     0.052 | nan     |   nan     |
|   2020 | gas_both            |   0.99  |     0.045 |   0.913 |     0.085 |
|   2020 | gas_both_mem3       |   0.991 |     0.037 |   0.935 |     0.08  |
|   2020 | gas_both_kalman     |   0.991 |     0.035 |   0.93  |     0.08  |
|   2020 | gas_both_harm_blend |  -0.152 |     0.182 |   0.201 |     0.107 |
|   2020 | gas_both_harm_ewma  |  -0.335 |     0.178 |   0.11  |     0.115 |
|   2021 | gas_loc             |   0.99  |     0.052 | nan     |   nan     |
|   2021 | gas_both            |   0.99  |     0.046 |   0.917 |     0.082 |
|   2021 | gas_both_mem3       |   0.991 |     0.038 |   0.934 |     0.079 |
|   2021 | gas_both_kalman     |   0.991 |     0.036 |   0.929 |     0.079 |
|   2021 | gas_both_harm_blend |  -0.149 |     0.177 |   0.205 |     0.106 |
|   2021 | gas_both_harm_ewma  |  -0.336 |     0.172 |   0.124 |     0.113 |
|   2022 | gas_loc             |   0.99  |     0.051 | nan     |   nan     |
|   2022 | gas_both            |   0.99  |     0.045 |   0.921 |     0.08  |
|   2022 | gas_both_mem3       |   0.991 |     0.037 |   0.937 |     0.077 |
|   2022 | gas_both_kalman     |   0.991 |     0.035 |   0.932 |     0.077 |
|   2022 | gas_both_harm_blend |  -0.291 |     0.173 |   0.21  |     0.103 |
|   2022 | gas_both_harm_ewma  |  -0.428 |     0.167 |   0.121 |     0.111 |
|   2023 | gas_loc             |   0.99  |     0.051 | nan     |   nan     |
|   2023 | gas_both            |   0.99  |     0.045 |   0.918 |     0.082 |
|   2023 | gas_both_mem3       |   0.991 |     0.037 |   0.934 |     0.079 |
|   2023 | gas_both_kalman     |   0.991 |     0.036 |   0.929 |     0.079 |
|   2023 | gas_both_harm_blend |  -0.258 |     0.169 |   0.227 |     0.103 |
|   2023 | gas_both_harm_ewma  |  -0.405 |     0.164 |   0.136 |     0.11  |
|   2024 | gas_loc             |   0.989 |     0.051 | nan     |   nan     |
|   2024 | gas_both            |   0.99  |     0.045 |   0.919 |     0.081 |
|   2024 | gas_both_mem3       |   0.991 |     0.037 |   0.934 |     0.079 |
|   2024 | gas_both_kalman     |   0.991 |     0.036 |   0.928 |     0.078 |
|   2024 | gas_both_harm_blend |  -0.233 |     0.169 |   0.233 |     0.102 |
|   2024 | gas_both_harm_ewma  |  -0.387 |     0.164 |   0.147 |     0.108 |
|   2025 | gas_loc             |   0.989 |     0.051 | nan     |   nan     |
|   2025 | gas_both            |   0.99  |     0.045 |   0.922 |     0.08  |
|   2025 | gas_both_mem3       |   0.992 |     0.037 |   0.936 |     0.077 |
|   2025 | gas_both_kalman     |   0.992 |     0.035 |   0.932 |     0.077 |
|   2025 | gas_both_harm_blend |  -0.256 |     0.166 |   0.245 |     0.099 |
|   2025 | gas_both_harm_ewma  |  -0.395 |     0.161 |   0.148 |     0.106 |

Per-year logscore:

|   year |   default |   gas_both |   gas_both_harm_blend |   gas_both_harm_ewma |   gas_both_kalman |   gas_both_mem3 |   gas_loc |   harm_blend |   harm_ewma |    mem3 |   pool_kalman |
|-------:|----------:|-----------:|----------------------:|---------------------:|------------------:|----------------:|----------:|-------------:|------------:|--------:|--------------:|
|   2010 |   -5.3954 |    -5.3238 |               -5.2947 |              -5.3089 |           -5.3162 |         -5.3129 |   -5.3461 |      -5.3052 |     -5.319  | -5.3541 |       -5.3451 |
|   2011 |   -5.6299 |    -5.3839 |               -5.3612 |              -5.3676 |           -5.3815 |         -5.3781 |   -5.4291 |      -5.3807 |     -5.3799 | -5.6339 |       -5.624  |
|   2012 |   -5.5868 |    -5.4127 |               -5.372  |              -5.3692 |           -5.3513 |         -5.3532 |   -5.4352 |      -5.3918 |     -5.3806 | -5.4158 |       -5.4015 |
|   2013 |   -5.3181 |    -5.2457 |               -5.2113 |              -5.2203 |           -5.225  |         -5.2374 |   -5.2804 |      -5.2176 |     -5.2266 | -5.3243 |       -5.2834 |
|   2014 |   -5.2761 |    -5.2302 |               -5.2046 |              -5.2178 |           -5.2214 |         -5.2277 |   -5.2615 |      -5.2122 |     -5.2248 | -5.2818 |       -5.2606 |
|   2015 |   -5.2928 |    -5.2623 |               -5.2399 |              -5.2513 |           -5.2488 |         -5.2512 |   -5.293  |      -5.2453 |     -5.2575 | -5.272  |       -5.2891 |
|   2016 |   -5.4732 |    -5.4247 |               -5.3415 |              -5.3585 |           -5.3417 |         -5.3442 |   -5.4163 |      -5.3682 |     -5.3868 | -5.4308 |       -5.4339 |
|   2017 |   -5.4053 |    -5.3315 |               -5.2645 |              -5.2689 |           -5.3079 |         -5.3069 |   -5.3542 |      -5.2702 |     -5.2745 | -5.3851 |       -5.4074 |
|   2018 |   -5.4338 |    -5.3657 |               -5.2924 |              -5.3047 |           -5.3453 |         -5.3437 |   -5.3958 |      -5.3143 |     -5.3233 | -5.3989 |       -5.4071 |
|   2019 |   -5.2505 |    -5.2055 |               -5.1257 |              -5.1294 |           -5.1715 |         -5.1645 |   -5.2249 |      -5.1273 |     -5.132  | -5.1983 |       -5.2157 |
|   2020 |   -5.3131 |    -5.2231 |               -5.175  |              -5.1834 |           -5.1929 |         -5.1988 |   -5.2465 |      -5.1783 |     -5.1856 | -5.2811 |       -5.2549 |
|   2021 |   -5.2795 |    -5.2268 |               -5.2041 |              -5.2139 |           -5.2087 |         -5.2119 |   -5.2474 |      -5.1984 |     -5.2103 | -5.2454 |       -5.2346 |
|   2022 |   -5.2576 |    -5.1904 |               -5.1705 |              -5.1833 |           -5.1859 |         -5.1873 |   -5.2141 |      -5.1789 |     -5.1898 | -5.2749 |       -5.2603 |
|   2023 |   -5.2835 |    -5.2169 |               -5.1849 |              -5.1969 |           -5.2123 |         -5.2135 |   -5.2352 |      -5.1955 |     -5.2059 | -5.3155 |       -5.3021 |
|   2024 |   -5.3375 |    -5.2552 |               -5.2311 |              -5.2379 |           -5.2563 |         -5.2512 |   -5.2757 |      -5.231  |     -5.2368 | -5.3598 |       -5.3706 |
|   2025 |   -5.378  |    -5.2792 |               -5.2483 |              -5.2585 |           -5.281  |         -5.2756 |   -5.3086 |      -5.2477 |     -5.2579 | -5.3917 |       -5.4001 |

## GAS on top of the daily-cycle (Fourier) forecast

Raw ISO forecast errors (actual - raw ISO day-ahead forecast, MW). Baseline = forecast_harmonic's harm_blend / harm_ewma predictive law (sd0 = its sigma, b = mu / sigma, same tail u as the default cell), each season-year y with the hyperparameters selected for y on years 2006..y-1; 2006 is burn-in (filtered, left out of the fit objective). The GAS state shifts the level (in baseline-sd units) and log-scales the sd once per day, 2-day lag; (phi, alpha) refitted per test year Y on years <= Y-1. diff = variant minus reference (positive = better), paired by year, se = sd over years / sqrt(n years).

| variant             | reference       |   diff |   se_years |   years_better |   n_years |
|:--------------------|:----------------|-------:|-----------:|---------------:|----------:|
| gas_both_harm_blend | harm_blend      | 0.0088 |     0.0023 |             13 |        16 |
| gas_both_harm_ewma  | harm_ewma       | 0.0076 |     0.002  |             13 |        16 |
| gas_both_harm_blend | gas_both_kalman | 0.0204 |     0.0046 |             15 |        16 |
| gas_both_harm_ewma  | gas_both_kalman | 0.0111 |     0.0046 |             12 |        16 |

Fitted (phi, alpha) ranges over test years:

| variant             | phi_m          | alpha_m      | phi_h        | alpha_h      |
|:--------------------|:---------------|:-------------|:-------------|:-------------|
| gas_both_harm_blend | -0.291..0.030  | 0.166..0.198 | 0.060..0.367 | 0.082..0.116 |
| gas_both_harm_ewma  | -0.428..-0.091 | 0.161..0.187 | 0.050..0.256 | 0.084..0.124 |

Test-year rows without a harmonic prediction (default cell used): {'harm_blend': 0, 'harm_ewma': 0}. Check: the harmonic baseline built here matches forecast_harmonic's scores.parquet, max |per-year logscore difference| = 8.9e-16 (asserted < 1e-8); the GAS filter with alpha = 0 reproduces that baseline (asserted).
