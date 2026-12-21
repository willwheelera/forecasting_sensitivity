# Cap sweep, texas2k strata_A_ml_inner_tracker_fs6000

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/texas2k_nested/strata_A_ml_inner_tracker_fs6000 (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261950, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 150 | 148.8 ± 0.037 | 147.4 ± 0.1 | 3.77 ± 0.15 | -1.33 ± 0.11 | 9.63 ± 0.79 | 0.9864 |
| 200 | 187.1 ± 0.057 | 185.5 ± 0.13 | 4.544 ± 0.2 | -1.559 ± 0.15 | 15.5 ± 1.4 | 0.2806 |
| 225 | 190.6 ± 0.069 | 189.4 ± 0.13 | 3.88 ± 0.19 | -1.181 ± 0.14 | 31.4 ± 3 | 0.0991 |
| 250 | 191.8 ± 0.076 | 190.9 ± 0.13 | 3.732 ± 0.18 | -0.9234 ± 0.15 | 41.1 ± 3.9 | 0.0021 |
| 275 | 191.8 ± 0.076 | 190.9 ± 0.13 | 3.704 ± 0.18 | -0.8943 ± 0.15 | 41.8 ± 4 | 0.0002 |
| 300 | 191.8 ± 0.076 | 190.9 ± 0.13 | 3.691 ± 0.18 | -0.877 ± 0.15 | 42.1 ± 4 | 0.0001 |
| 350 | 191.8 ± 0.076 | 191 ± 0.13 | 3.678 ± 0.17 | -0.8488 ± 0.15 | 42.6 ± 4 | 0.0001 |
| 400 | 191.8 ± 0.076 | 191 ± 0.13 | 3.667 ± 0.17 | -0.8227 ± 0.15 | 43 ± 4.1 | 0.0001 |
| 500 | 191.8 ± 0.076 | 191.1 ± 0.13 | 3.651 ± 0.17 | -0.7734 ± 0.15 | 43.8 ± 4.2 | 0.0001 |
| 750 | 191.9 ± 0.078 | 191.2 ± 0.13 | 3.631 ± 0.17 | -0.6631 ± 0.15 | 46.3 ± 4.4 | 0.0001 |
| 1000 | 191.9 ± 0.08 | 191.3 ± 0.13 | 3.632 ± 0.17 | -0.5609 ± 0.15 | 48.7 ± 4.6 | 0.0001 |
| 1500 | 191.9 ± 0.085 | 191.6 ± 0.13 | 3.689 ± 0.17 | -0.3672 ± 0.16 | 52.9 ± 4.8 | 0.0001 |
| 2000 | 192 ± 0.091 | 191.8 ± 0.13 | 3.802 ± 0.17 | -0.1895 ± 0.16 | 57.3 ± 5.2 | 0.0001 |
| 3000 | 192 ± 0.1 | 192.1 ± 0.14 | 4.137 ± 0.19 | 0.129 ± 0.17 | 62.5 ± 5.9 | 0.0000 |
| 5000 | 192.1 ± 0.13 | 192.7 ± 0.15 | 4.981 ± 0.28 | 0.6528 ± 0.19 | 65.9 ± 7.3 | 0.0000 |
