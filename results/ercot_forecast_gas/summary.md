# Score-driven (GAS) bias/scale update vs yearly step (ERCOT)

Raw ISO forecast errors (actual - raw ISO day-ahead forecast, MW). Test years 2022..2025; mean log predictive density per zone-hour, all zones pooled; diff = variant minus reference (positive = better), paired by year, se over years. Deterministic (no randomness). OPF solves: 0. Cells using the most recent earlier year (cell missing from the memory window), summed over targets 2021..2021 and all levels/specs: 48 (fallback cells use the raw earlier-year value, not a pooled one). Model, 2-day lag and I^-1 scaling: see experiments/forecast_gas.py docstring.

| variant             |   mean_logscore |   diff_vs_default |   se_default |   years_better_default |   diff_vs_mem3 |   se_mem3 |   years_better_mem3 |   diff_vs_gas_both |   se_gas_both |   years_better_gas_both |
|:--------------------|----------------:|------------------:|-------------:|-----------------------:|---------------:|----------:|--------------------:|-------------------:|--------------:|------------------------:|
| gas_both_harm_blend |         -6.9531 |            0.2036 |       0.0295 |                      4 |         0.2314 |    0.0273 |                   4 |             0.0348 |        0.005  |                       4 |
| harm_blend          |         -6.9619 |            0.1947 |       0.0281 |                      4 |         0.2225 |    0.0271 |                   4 |             0.0259 |        0.006  |                       4 |
| gas_both_harm_ewma  |         -6.9622 |            0.1944 |       0.0308 |                      4 |         0.2222 |    0.0292 |                   4 |             0.0256 |        0.006  |                       4 |
| harm_ewma           |         -6.968  |            0.1886 |       0.0309 |                      4 |         0.2164 |    0.0303 |                   4 |             0.0198 |        0.0072 |                       3 |
| gas_both_kalman     |         -6.9726 |            0.184  |       0.0296 |                      4 |         0.2118 |    0.0273 |                   4 |             0.0152 |        0.0021 |                       4 |
| gas_both_mem3       |         -6.9815 |            0.1751 |       0.0304 |                      4 |         0.2029 |    0.0265 |                   4 |             0.0063 |        0.0037 |                       3 |
| gas_both            |         -6.9878 |            0.1688 |       0.0276 |                      4 |         0.1966 |    0.0253 |                   4 |             0      |        0      |                       0 |
| gas_loc             |         -7.0254 |            0.1312 |       0.024  |                      4 |         0.159  |    0.0209 |                   4 |            -0.0376 |        0.005  |                       0 |
| pool_kalman         |         -7.1264 |            0.0302 |       0.0066 |                      4 |         0.058  |    0.0175 |                   4 |            -0.1386 |        0.0277 |                       0 |
| default             |         -7.1566 |            0      |       0      |                      0 |         0.0278 |    0.0157 |                   4 |            -0.1688 |        0.0276 |                       0 |
| mem3                |         -7.1844 |           -0.0278 |       0.0157 |                      0 |         0      |    0      |                   0 |            -0.1966 |        0.0253 |                       0 |

Fitted static parameters (pooled over zones, ML on years <= Y-1):

| variant             |   ('phi_m', 'mean') |   ('phi_m', 'min') |   ('phi_m', 'max') |   ('alpha_m', 'mean') |   ('alpha_m', 'min') |   ('alpha_m', 'max') |   ('phi_h', 'mean') |   ('phi_h', 'min') |   ('phi_h', 'max') |   ('alpha_h', 'mean') |   ('alpha_h', 'min') |   ('alpha_h', 'max') |
|:--------------------|--------------------:|-------------------:|-------------------:|----------------------:|---------------------:|---------------------:|--------------------:|-------------------:|-------------------:|----------------------:|---------------------:|---------------------:|
| gas_both            |               0.988 |              0.987 |              0.988 |                 0.08  |                0.077 |                0.084 |               0.931 |              0.925 |              0.94  |                 0.085 |                0.081 |                0.091 |
| gas_both_harm_blend |               0.899 |              0.89  |              0.917 |                 0.073 |                0.068 |                0.076 |               0.545 |              0.5   |              0.627 |                 0.083 |                0.072 |                0.09  |
| gas_both_harm_ewma  |               0.774 |              0.721 |              0.824 |                 0.078 |                0.077 |                0.08  |               0.516 |              0.479 |              0.577 |                 0.087 |                0.077 |                0.094 |
| gas_both_kalman     |               0.987 |              0.985 |              0.987 |                 0.081 |                0.079 |                0.083 |               0.93  |              0.925 |              0.935 |                 0.088 |                0.084 |                0.091 |
| gas_both_mem3       |               0.989 |              0.987 |              0.99  |                 0.079 |                0.078 |                0.081 |               0.933 |              0.929 |              0.938 |                 0.088 |                0.084 |                0.093 |
| gas_loc             |               0.983 |              0.982 |              0.984 |                 0.099 |                0.094 |                0.106 |             nan     |            nan     |            nan     |               nan     |              nan     |              nan     |

Per year:

|   year | variant             |   phi_m |   alpha_m |   phi_h |   alpha_h |
|-------:|:--------------------|--------:|----------:|--------:|----------:|
|   2022 | gas_loc             |   0.983 |     0.106 | nan     |   nan     |
|   2022 | gas_both            |   0.988 |     0.084 |   0.925 |     0.091 |
|   2022 | gas_both_mem3       |   0.989 |     0.079 |   0.929 |     0.093 |
|   2022 | gas_both_kalman     |   0.987 |     0.083 |   0.932 |     0.091 |
|   2022 | gas_both_harm_blend |   0.917 |     0.076 |   0.5   |     0.09  |
|   2022 | gas_both_harm_ewma  |   0.824 |     0.077 |   0.5   |     0.09  |
|   2023 | gas_loc             |   0.982 |     0.101 | nan     |   nan     |
|   2023 | gas_both            |   0.987 |     0.08  |   0.931 |     0.084 |
|   2023 | gas_both_mem3       |   0.987 |     0.081 |   0.938 |     0.086 |
|   2023 | gas_both_kalman     |   0.985 |     0.082 |   0.935 |     0.086 |
|   2023 | gas_both_harm_blend |   0.9   |     0.075 |   0.627 |     0.072 |
|   2023 | gas_both_harm_ewma  |   0.803 |     0.077 |   0.577 |     0.077 |
|   2024 | gas_loc             |   0.983 |     0.097 | nan     |   nan     |
|   2024 | gas_both            |   0.988 |     0.078 |   0.928 |     0.086 |
|   2024 | gas_both_mem3       |   0.989 |     0.078 |   0.929 |     0.089 |
|   2024 | gas_both_kalman     |   0.987 |     0.08  |   0.925 |     0.088 |
|   2024 | gas_both_harm_blend |   0.89  |     0.072 |   0.505 |     0.09  |
|   2024 | gas_both_harm_ewma  |   0.747 |     0.08  |   0.479 |     0.094 |
|   2025 | gas_loc             |   0.984 |     0.094 | nan     |   nan     |
|   2025 | gas_both            |   0.988 |     0.077 |   0.94  |     0.081 |
|   2025 | gas_both_mem3       |   0.99  |     0.078 |   0.937 |     0.084 |
|   2025 | gas_both_kalman     |   0.987 |     0.079 |   0.929 |     0.084 |
|   2025 | gas_both_harm_blend |   0.89  |     0.068 |   0.548 |     0.081 |
|   2025 | gas_both_harm_ewma  |   0.721 |     0.077 |   0.509 |     0.086 |

Per-year logscore:

|   year |   default |   gas_both |   gas_both_harm_blend |   gas_both_harm_ewma |   gas_both_kalman |   gas_both_mem3 |   gas_loc |   harm_blend |   harm_ewma |    mem3 |   pool_kalman |
|-------:|----------:|-----------:|----------------------:|---------------------:|------------------:|----------------:|----------:|-------------:|------------:|--------:|--------------:|
|   2022 |   -7.0715 |    -6.9518 |               -6.9304 |              -6.9439 |           -6.9402 |         -6.9495 |   -6.9845 |      -6.9399 |     -6.9526 | -7.0946 |       -7.0296 |
|   2023 |   -7.1387 |    -6.9805 |               -6.9351 |              -6.9469 |           -6.9679 |         -6.9694 |   -7.0074 |      -6.9434 |     -6.9547 | -7.1476 |       -7.1268 |
|   2024 |   -7.1283 |    -6.9788 |               -6.9414 |              -6.9466 |           -6.9633 |         -6.9809 |   -7.0197 |      -6.9443 |     -6.9465 | -7.2018 |       -7.0989 |
|   2025 |   -7.288  |    -7.0402 |               -7.0053 |              -7.0116 |           -7.0192 |         -7.0263 |   -7.0902 |      -7.0198 |     -7.0184 | -7.2936 |       -7.2504 |

## GAS on top of the daily-cycle (Fourier) forecast

Raw ISO forecast errors (actual - raw ISO day-ahead forecast, MW). Baseline = forecast_harmonic's harm_blend / harm_ewma predictive law (sd0 = its sigma, b = mu / sigma, same tail u as the default cell), each season-year y with the hyperparameters selected for y on years 2018..y-1; 2018 is burn-in (filtered, left out of the fit objective). The GAS state shifts the level (in baseline-sd units) and log-scales the sd once per day, 2-day lag; (phi, alpha) refitted per test year Y on years <= Y-1. diff = variant minus reference (positive = better), paired by year, se = sd over years / sqrt(n years).

| variant             | reference       |   diff |   se_years |   years_better |   n_years |
|:--------------------|:----------------|-------:|-----------:|---------------:|----------:|
| gas_both_harm_blend | harm_blend      | 0.0088 |     0.0024 |              4 |         4 |
| gas_both_harm_ewma  | harm_ewma       | 0.0058 |     0.002  |              3 |         4 |
| gas_both_harm_blend | gas_both_kalman | 0.0196 |     0.0051 |              4 |         4 |
| gas_both_harm_ewma  | gas_both_kalman | 0.0104 |     0.0055 |              3 |         4 |

Fitted (phi, alpha) ranges over test years:

| variant             | phi_m        | alpha_m      | phi_h        | alpha_h      |
|:--------------------|:-------------|:-------------|:-------------|:-------------|
| gas_both_harm_blend | 0.890..0.917 | 0.068..0.076 | 0.500..0.627 | 0.072..0.090 |
| gas_both_harm_ewma  | 0.721..0.824 | 0.077..0.080 | 0.479..0.577 | 0.077..0.094 |

Test-year rows without a harmonic prediction (default cell used): {'harm_blend': 0, 'harm_ewma': 0}. Check: the harmonic baseline built here matches forecast_harmonic's scores.parquet, max |per-year logscore difference| = 8.9e-16 (asserted < 1e-8); the GAS filter with alpha = 0 reproduces that baseline (asserted).
