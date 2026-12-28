# Cap sweep, ny strata_A_ml_inner_tracker_scarcity_iso

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261900, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 33 | 22.27 ± 0.011 | 22.31 ± 0.013 | 0.6083 ± 0.01 | 0.0343 ± 0.017 | 33.3 ± 1.1 | 0.0796 |
| 34 | 22.35 ± 0.012 | 22.39 ± 0.013 | 0.6412 ± 0.01 | 0.04265 ± 0.018 | 34.3 ± 1.1 | 0.0796 |
| 35 | 22.43 ± 0.013 | 22.48 ± 0.014 | 0.6745 ± 0.011 | 0.05101 ± 0.019 | 35.3 ± 1.1 | 0.0796 |
| 40 | 22.83 ± 0.017 | 22.92 ± 0.017 | 0.8453 ± 0.013 | 0.09279 ± 0.023 | 39 ± 1.2 | 0.0796 |
| 45 | 23.23 ± 0.021 | 23.36 ± 0.019 | 1.021 ± 0.015 | 0.1346 ± 0.029 | 41.6 ± 1.2 | 0.0796 |
| 50 | 23.63 ± 0.025 | 23.8 ± 0.022 | 1.199 ± 0.018 | 0.1763 ± 0.034 | 43.5 ± 1.3 | 0.0796 |
| 60 | 24.42 ± 0.033 | 24.68 ± 0.029 | 1.559 ± 0.023 | 0.2596 ± 0.044 | 46 ± 1.3 | 0.0796 |
| 75 | 25.3 ± 0.043 | 25.68 ± 0.036 | 2.008 ± 0.029 | 0.3732 ± 0.056 | 46.2 ± 1.3 | 0.0534 |
| 100 | 26.64 ± 0.059 | 27.2 ± 0.048 | 2.721 ± 0.038 | 0.5573 ± 0.076 | 47.3 ± 1.3 | 0.0534 |
| 150 | 28.98 ± 0.089 | 29.88 ± 0.07 | 4.033 ± 0.056 | 0.8989 ± 0.11 | 49.1 ± 1.4 | 0.0413 |
| 200 | 31.04 ± 0.12 | 32.26 ± 0.09 | 5.247 ± 0.074 | 1.217 ± 0.15 | 50.7 ± 1.4 | 0.0413 |
| 250 | 33.11 ± 0.15 | 34.64 ± 0.11 | 6.464 ± 0.091 | 1.535 ± 0.18 | 52.5 ± 1.5 | 0.0412 |
| 500 | 40.15 ± 0.26 | 42.97 ± 0.18 | 11.14 ± 0.16 | 2.815 ± 0.32 | 55 ± 1.6 | 0.0255 |
| 1000 | 45.84 ± 0.37 | 49.8 ± 0.25 | 15.23 ± 0.22 | 3.965 ± 0.44 | 58 ± 1.7 | 0.0000 |
| 2000 | 45.84 ± 0.37 | 49.82 ± 0.25 | 15.24 ± 0.22 | 3.982 ± 0.44 | 57.8 ± 1.7 | 0.0000 |
