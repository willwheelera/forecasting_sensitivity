# Cap sweep, ny strata_A_ml_inner_tracker_scarcity_iso

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261900, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 33 | 31.61 ± 0.0014 | 31.62 ± 0.00096 | 0.0559 ± 0.00082 | 0.008099 ± 0.0017 | 62.2 ± 1.8 | 0.0796 |
| 34 | 31.69 ± 0.0022 | 31.71 ± 0.0016 | 0.09233 ± 0.0013 | 0.01653 ± 0.0027 | 57.3 ± 1.6 | 0.0796 |
| 35 | 31.77 ± 0.003 | 31.8 ± 0.0022 | 0.129 ± 0.0018 | 0.02495 ± 0.0038 | 55.8 ± 1.6 | 0.0796 |
| 40 | 32.17 ± 0.0073 | 32.24 ± 0.0055 | 0.3128 ± 0.0044 | 0.06684 ± 0.0091 | 54.5 ± 1.5 | 0.0796 |
| 45 | 32.57 ± 0.012 | 32.68 ± 0.0088 | 0.4968 ± 0.007 | 0.1087 ± 0.015 | 54.3 ± 1.5 | 0.0796 |
| 50 | 32.97 ± 0.016 | 33.12 ± 0.012 | 0.6808 ± 0.0096 | 0.1505 ± 0.02 | 54.2 ± 1.5 | 0.0796 |
| 60 | 33.76 ± 0.024 | 34 ± 0.019 | 1.049 ± 0.015 | 0.2341 ± 0.031 | 54.2 ± 1.5 | 0.0796 |
| 75 | 34.87 ± 0.036 | 35.22 ± 0.028 | 1.574 ± 0.022 | 0.3566 ± 0.046 | 53.2 ± 1.5 | 0.0535 |
| 100 | 36.2 ± 0.052 | 36.75 ± 0.04 | 2.295 ± 0.032 | 0.5411 ± 0.066 | 51.4 ± 1.4 | 0.0534 |
| 150 | 38.65 ± 0.083 | 39.55 ± 0.063 | 3.655 ± 0.051 | 0.8918 ± 0.1 | 51.8 ± 1.5 | 0.0413 |
| 200 | 40.72 ± 0.11 | 41.93 ± 0.083 | 4.873 ± 0.068 | 1.21 ± 0.14 | 52.7 ± 1.5 | 0.0413 |
| 250 | 42.78 ± 0.14 | 44.31 ± 0.1 | 6.093 ± 0.086 | 1.529 ± 0.18 | 54.1 ± 1.5 | 0.0413 |
| 500 | 49.96 ± 0.26 | 52.79 ± 0.18 | 10.84 ± 0.16 | 2.823 ± 0.31 | 55.9 ± 1.6 | 0.0255 |
| 1000 | 56.71 ± 0.38 | 60.93 ± 0.26 | 15.91 ± 0.24 | 4.226 ± 0.46 | 58 ± 1.7 | 0.0011 |
| 2000 | 57.45 ± 0.41 | 61.97 ± 0.27 | 16.86 ± 0.26 | 4.526 ± 0.49 | 58.9 ± 1.8 | 0.0000 |
