# Partial pooling of cell parameters, rolling-origin hold-out (ERCOT)

Test years 2022..2025 (4 scored), seed 20261123 (deterministic; no resampling). Sampling variance v = se^2 from params.parquet (column `se`), no new bootstrap. Score = mean log predictive density per zone-hour, paired by year; positive mean_diff = better than the reference. OPF solves: 0. Cells using the most recent earlier year (cell missing from the memory window), summed over targets none and all levels/specs: 0 (fallback cells use the raw earlier-year value, not a pooled one).

|                            |   mean_diff |   se_years |   years_better |
|:---------------------------|------------:|-----------:|---------------:|
| ('default', 'mem3')        |     -0.0278 |     0.0157 |              0 |
| ('default', 'pool_kalman') |      0.0302 |     0.0066 |              4 |
| ('default', 'pool_reml')   |      0.0305 |     0.0052 |              4 |
| ('default', 'pool_zone')   |      0.0185 |     0.0121 |              3 |
| ('mem3', 'default')        |      0.0278 |     0.0157 |              4 |
| ('mem3', 'pool_kalman')    |      0.058  |     0.0175 |              4 |
| ('mem3', 'pool_reml')      |      0.0583 |     0.017  |              4 |
| ('mem3', 'pool_zone')      |      0.0463 |     0.0212 |              3 |

Median over test years of the estimated components (q, h: local-level step and one-year-shock variance; var_a, var_c, var_d: zone, year, zone-year variance in the REML model; mean_v: mean sampling variance; w_zone, tau2_zone: pool_zone weight on last year and its between-zone variance):

| parameter   |       q |       h |    h_over_q |   var_a |   var_c |   var_d |   mean_v |   w_zone |   tau2_zone |
|:------------|--------:|--------:|------------:|--------:|--------:|--------:|---------:|---------:|------------:|
| b           | 0.16984 | 0.03659 | 0.21639     | 0.84786 | 0.00036 | 0.20843 |  0.04793 |  0.97599 |     1.17552 |
| inv_nu_k    | 0.00028 | 0.00149 | 5.31483     | 0.00151 | 0.00019 | 0.00177 |  0.00286 |  0.38124 |     0.00143 |
| log_s       | 0       | 0.02656 | 1.49417e+06 | 0.08512 | 0.01265 | 0.01456 |  0.02244 |  0.85574 |     0.10296 |

Counts over the 4 test years of components at the floor (not identified), optimiser non-convergence (kalman_fail, reml_fail), and pooled 1/nu predictions clipped at 0.0 (n_clipped, summed over cells, variants and years):

| parameter   |   kalman_floor |   reml_floor |   zone_floor |   kalman_fail |   reml_fail |   n_clipped |
|:------------|---------------:|-------------:|-------------:|--------------:|------------:|------------:|
| b           |              0 |            2 |            0 |             0 |           0 |           0 |
| inv_nu_k    |              0 |            0 |            0 |             0 |           0 |           1 |
| log_s       |              1 |            0 |            0 |             0 |           0 |           0 |

Contribution of each parameter: only that parameter taken from the pooled variant, the others left at the last-year value (diff vs default):

| variant              |   mean_diff |   se_years |   years_better |
|:---------------------|------------:|-----------:|---------------:|
| pool_kalman:b        |     -0.0023 |     0.0041 |              2 |
| pool_kalman:inv_nu_k |      0.0066 |     0.0044 |              3 |
| pool_kalman:log_s    |      0.0187 |     0.0103 |              3 |
| pool_reml:b          |      0.0074 |     0.0027 |              4 |
| pool_reml:inv_nu_k   |      0.0024 |     0.0024 |              2 |
| pool_reml:log_s      |      0.0158 |     0.0057 |              4 |
| pool_zone:b          |      0.0095 |     0.0045 |              3 |
| pool_zone:inv_nu_k   |      0.0053 |     0.0032 |              3 |
| pool_zone:log_s      |      0.0055 |     0.0105 |              3 |

Local-level (q, h) by ML next to the moment estimates (cov of successive changes = -(h + mean v), var of changes = q + 2h + 2 mean v; moments floored at 1e-8), with the local-level log likelihood at each (ll_ml, ll_moment), last test year 2025:

| parameter   |       q |       h |   moment_q |   moment_h |     ll_ml |   ll_moment |
|:------------|--------:|--------:|-----------:|-----------:|----------:|------------:|
| b           | 0.19618 | 0.02015 |    0.21701 |    0.01951 |   82.3832 |     80.8134 |
| log_s       | 0       | 0.02478 |    0.02855 |    0.0012  | 1395.78   |   1280.85   |
| inv_nu_k    | 0.00028 | 0.00161 |    0.00094 |   -0.00018 | 3204.55   |   3102.5    |

Median over test years of the moment estimates:

| parameter   |   moment_q |   moment_h |
|:------------|-----------:|-----------:|
| b           |    0.20776 |    0.02372 |
| inv_nu_k    |    0.00048 |    8e-05   |
| log_s       |    0.03372 |   -0.00143 |
