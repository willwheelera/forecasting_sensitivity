# Partial pooling of NYISO cell parameters, rolling-origin hold-out

Test years 2010..2025 (16 scored), seed 20261123 (deterministic; no resampling). Sampling variance v = se^2 from params.parquet (column `se`), no new bootstrap. Score = mean log predictive density per zone-hour, paired by year; positive mean_diff = better than the reference. OPF solves: 0.

|                            |   mean_diff |   se_years |   years_better |
|:---------------------------|------------:|-----------:|---------------:|
| ('default', 'mem3')        |      0.0217 |     0.0119 |              9 |
| ('default', 'pool_kalman') |      0.0263 |     0.0126 |             11 |
| ('default', 'pool_reml')   |      0.0121 |     0.0099 |              9 |
| ('default', 'pool_zone')   |      0.004  |     0.0055 |             11 |
| ('mem3', 'default')        |     -0.0217 |     0.0119 |              7 |
| ('mem3', 'pool_kalman')    |      0.0046 |     0.0044 |              9 |
| ('mem3', 'pool_reml')      |     -0.0096 |     0.0088 |              5 |
| ('mem3', 'pool_zone')      |     -0.0178 |     0.0125 |              7 |

Median over test years of the estimated components (q, h: local-level step and one-year-shock variance; var_a, var_c, var_d: zone, year, zone-year variance in the REML model; mean_v: mean sampling variance; w_zone, tau2_zone: pool_zone weight on last year and its between-zone variance):

| parameter   |       q |       h |   h_over_q |   var_a |   var_c |   var_d |   mean_v |   w_zone |   tau2_zone |
|:------------|--------:|--------:|-----------:|--------:|--------:|--------:|---------:|---------:|------------:|
| b           | 0.01661 | 0.05944 |    3.69438 | 0.56977 | 0.02458 | 0.06751 |  0.03735 |  0.96551 |     0.69018 |
| inv_nu_k    | 9e-05   | 0.00151 |   15.1546  | 0.00092 | 0.00072 | 0.00122 |  0.00368 |  0.12663 |     0.00034 |
| log_s       | 0.0047  | 0.01375 |    2.92847 | 0.10704 | 0.00715 | 0.01957 |  0.0183  |  0.91494 |     0.12309 |

Counts over the 16 test years of components at the floor (not identified), optimiser non-convergence (kalman_fail, reml_fail), and pooled 1/nu predictions clipped at 0.0 (n_clipped, summed over cells, variants and years):

| parameter   |   kalman_floor |   reml_floor |   zone_floor |   kalman_fail |   reml_fail |   n_clipped |
|:------------|---------------:|-------------:|-------------:|--------------:|------------:|------------:|
| b           |              0 |            0 |            0 |             0 |           0 |           0 |
| inv_nu_k    |              0 |            0 |            0 |             0 |           0 |          32 |
| log_s       |              0 |            0 |            0 |             0 |           0 |           0 |

Contribution of each parameter: only that parameter taken from the pooled variant, the others left at the last-year value (diff vs default):

| variant              |   mean_diff |   se_years |   years_better |
|:---------------------|------------:|-----------:|---------------:|
| pool_kalman:b        |     -0.0017 |     0.0114 |              5 |
| pool_kalman:inv_nu_k |      0.0054 |     0.003  |             11 |
| pool_kalman:log_s    |     -0.0058 |     0.005  |              7 |
| pool_reml:b          |      0.0026 |     0.009  |              7 |
| pool_reml:inv_nu_k   |      0.0014 |     0.0008 |              9 |
| pool_reml:log_s      |     -0.0003 |     0.0042 |             10 |
| pool_zone:b          |     -0.0008 |     0.0046 |              9 |
| pool_zone:inv_nu_k   |      0.0031 |     0.0012 |             11 |
| pool_zone:log_s      |      0.0025 |     0.0015 |             11 |

Local-level (q, h) by ML next to the moment estimates (cov of successive changes = -(h + mean v), var of changes = q + 2h + 2 mean v; moments floored at 1e-8), with the local-level log likelihood at each (ll_ml, ll_moment), last test year 2025:

| parameter   |       q |       h |   moment_q |   moment_h |    ll_ml |   ll_moment |
|:------------|--------:|--------:|-----------:|-----------:|---------:|------------:|
| b           | 0.02975 | 0.0518  |    0.07242 |    0.04571 |  2298.26 |     2170.95 |
| log_s       | 0.00666 | 0.01091 |    0.01128 |    0.00876 |  6259.04 |     6225.95 |
| inv_nu_k    | 0.0001  | 0.00144 |    0.00039 |   -6e-05   | 12850.1  |    12352.2  |

Median over test years of the moment estimates:

| parameter   |   moment_q |   moment_h |
|:------------|-----------:|-----------:|
| b           |    0.0611  |    0.05731 |
| inv_nu_k    |    0.00032 |   -5e-05   |
| log_s       |    0.01127 |    0.01122 |
