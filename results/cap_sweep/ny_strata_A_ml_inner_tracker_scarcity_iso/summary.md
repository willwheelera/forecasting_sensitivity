# Cap sweep, ny strata_A_ml_inner_tracker_scarcity_iso

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261900, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 33 | 32.32 ± 0.0009 | 32.33 ± 0.00065 | 0.02835 ± 0.00054 | 0.004999 ± 0.0011 | 101 ± 3.8 | 0.0837 |
| 34 | 32.4 ± 0.0016 | 32.42 ± 0.0011 | 0.05926 ± 0.00091 | 0.01423 ± 0.0019 | 74.9 ± 2.3 | 0.0796 |
| 35 | 32.48 ± 0.0024 | 32.51 ± 0.0017 | 0.09439 ± 0.0014 | 0.0227 ± 0.0029 | 66.3 ± 1.9 | 0.0796 |
| 40 | 32.88 ± 0.0067 | 32.95 ± 0.0048 | 0.2767 ± 0.0039 | 0.06466 ± 0.0082 | 57.8 ± 1.6 | 0.0796 |
| 45 | 33.28 ± 0.011 | 33.39 ± 0.0081 | 0.4604 ± 0.0065 | 0.1065 ± 0.014 | 56.3 ± 1.6 | 0.0796 |
| 50 | 33.68 ± 0.015 | 33.83 ± 0.011 | 0.6443 ± 0.0091 | 0.1483 ± 0.019 | 55.6 ± 1.6 | 0.0796 |
| 60 | 34.47 ± 0.024 | 34.71 ± 0.018 | 1.012 ± 0.014 | 0.2319 ± 0.03 | 55.1 ± 1.6 | 0.0796 |
| 75 | 35.6 ± 0.036 | 35.95 ± 0.027 | 1.543 ± 0.022 | 0.355 ± 0.045 | 54 ± 1.5 | 0.0535 |
| 100 | 36.93 ± 0.052 | 37.47 ± 0.039 | 2.264 ± 0.032 | 0.5397 ± 0.065 | 51.8 ± 1.5 | 0.0534 |
| 150 | 39.39 ± 0.083 | 40.28 ± 0.062 | 3.627 ± 0.051 | 0.891 ± 0.1 | 52.1 ± 1.5 | 0.0413 |
| 200 | 41.45 ± 0.11 | 42.66 ± 0.083 | 4.846 ± 0.068 | 1.21 ± 0.14 | 52.8 ± 1.5 | 0.0413 |
| 250 | 43.51 ± 0.14 | 45.04 ± 0.1 | 6.065 ± 0.085 | 1.528 ± 0.17 | 54.2 ± 1.5 | 0.0413 |
| 500 | 50.71 ± 0.26 | 53.53 ± 0.18 | 10.82 ± 0.15 | 2.823 ± 0.31 | 55.9 ± 1.6 | 0.0255 |
| 1000 | 57.51 ± 0.38 | 61.74 ± 0.26 | 15.93 ± 0.24 | 4.236 ± 0.46 | 58.1 ± 1.7 | 0.0011 |
| 2000 | 58.28 ± 0.41 | 62.82 ± 0.27 | 16.92 ± 0.26 | 4.545 ± 0.49 | 59.1 ± 1.8 | 0.0005 |
