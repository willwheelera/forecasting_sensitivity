# Cap sweep, ny strata_A_ml_inner_tracker_scarcity_iso

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261900, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 33 | 32.92 ± 0.00062 | 32.91 ± 0.00059 | 0.02104 ± 0.00044 | -0.007106 ± 0.00086 | 87.3 ± 3.7 | 0.5541 |
| 34 | 33.08 ± 0.0012 | 33.09 ± 0.0011 | 0.04374 ± 0.00086 | 0.009234 ± 0.0016 | 77.9 ± 3.1 | 0.0837 |
| 35 | 33.16 ± 0.0019 | 33.18 ± 0.0014 | 0.06989 ± 0.0012 | 0.02018 ± 0.0024 | 76.6 ± 2.6 | 0.0797 |
| 40 | 33.56 ± 0.0061 | 33.62 ± 0.0043 | 0.2441 ± 0.0035 | 0.06273 ± 0.0074 | 61.6 ± 1.8 | 0.0796 |
| 45 | 33.96 ± 0.01 | 34.06 ± 0.0075 | 0.4266 ± 0.006 | 0.1046 ± 0.013 | 58.4 ± 1.7 | 0.0796 |
| 50 | 34.36 ± 0.015 | 34.5 ± 0.011 | 0.6101 ± 0.0086 | 0.1464 ± 0.018 | 57.1 ± 1.6 | 0.0796 |
| 60 | 35.15 ± 0.023 | 35.38 ± 0.017 | 0.9776 ± 0.014 | 0.23 ± 0.029 | 56 ± 1.6 | 0.0796 |
| 75 | 36.29 ± 0.035 | 36.65 ± 0.027 | 1.513 ± 0.021 | 0.3536 ± 0.044 | 54.7 ± 1.5 | 0.0536 |
| 100 | 37.63 ± 0.051 | 38.17 ± 0.039 | 2.234 ± 0.031 | 0.5384 ± 0.064 | 52.1 ± 1.5 | 0.0534 |
| 150 | 40.09 ± 0.082 | 40.98 ± 0.062 | 3.6 ± 0.05 | 0.8904 ± 0.1 | 52.3 ± 1.5 | 0.0413 |
| 200 | 42.16 ± 0.11 | 43.36 ± 0.082 | 4.819 ± 0.068 | 1.209 ± 0.14 | 53 ± 1.5 | 0.0413 |
| 250 | 44.22 ± 0.14 | 45.75 ± 0.1 | 6.039 ± 0.085 | 1.527 ± 0.17 | 54.3 ± 1.5 | 0.0413 |
| 500 | 51.42 ± 0.26 | 54.25 ± 0.18 | 10.8 ± 0.15 | 2.824 ± 0.31 | 56 ± 1.6 | 0.0255 |
| 1000 | 58.27 ± 0.38 | 62.52 ± 0.26 | 15.95 ± 0.24 | 4.246 ± 0.46 | 58.1 ± 1.7 | 0.0011 |
| 2000 | 59.07 ± 0.41 | 63.63 ± 0.27 | 16.97 ± 0.26 | 4.562 ± 0.49 | 59.2 ± 1.8 | 0.0006 |
