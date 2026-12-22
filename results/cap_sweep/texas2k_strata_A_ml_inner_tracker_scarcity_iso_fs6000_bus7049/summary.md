# Cap sweep, texas2k strata_A_ml_inner_tracker_scarcity_iso_fs6000

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000 (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261950, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 150 | 35.32 ± 0.035 | 36.45 ± 0.039 | 2.593 ± 0.057 | 1.128 ± 0.053 | 18.3 ± 0.81 | 0.0011 |
| 200 | 35.37 ± 0.037 | 36.63 ± 0.043 | 2.848 ± 0.067 | 1.255 ± 0.057 | 17 ± 0.8 | 0.0010 |
| 225 | 35.4 ± 0.038 | 36.71 ± 0.045 | 2.974 ± 0.072 | 1.316 ± 0.059 | 16.6 ± 0.81 | 0.0010 |
| 250 | 35.42 ± 0.04 | 36.8 ± 0.047 | 3.1 ± 0.077 | 1.377 ± 0.061 | 16.3 ± 0.81 | 0.0010 |
| 275 | 35.45 ± 0.041 | 36.89 ± 0.049 | 3.226 ± 0.082 | 1.437 ± 0.064 | 16.2 ± 0.83 | 0.0010 |
| 300 | 35.48 ± 0.043 | 36.97 ± 0.051 | 3.353 ± 0.087 | 1.497 ± 0.066 | 16.2 ± 0.84 | 0.0010 |
| 350 | 35.53 ± 0.046 | 37.14 ± 0.055 | 3.605 ± 0.097 | 1.616 ± 0.072 | 16.2 ± 0.87 | 0.0010 |
| 400 | 35.57 ± 0.049 | 37.31 ± 0.059 | 3.856 ± 0.11 | 1.734 ± 0.077 | 16.4 ± 0.91 | 0.0010 |
| 500 | 35.67 ± 0.057 | 37.63 ± 0.067 | 4.349 ± 0.13 | 1.96 ± 0.088 | 17.2 ± 1 | 0.0010 |
| 750 | 35.91 ± 0.078 | 38.43 ± 0.086 | 5.581 ± 0.18 | 2.517 ± 0.12 | 19.6 ± 1.2 | 0.0010 |
| 1000 | 36.16 ± 0.1 | 39.22 ± 0.11 | 6.813 ± 0.23 | 3.067 ± 0.15 | 21.9 ± 1.5 | 0.0010 |
| 1500 | 36.28 ± 0.11 | 39.81 ± 0.12 | 7.858 ± 0.28 | 3.532 ± 0.17 | 21 ± 1.5 | 0.0001 |
| 2000 | 36.36 ± 0.12 | 40.21 ± 0.14 | 8.631 ± 0.32 | 3.858 ± 0.18 | 20.9 ± 1.6 | 0.0001 |
| 3000 | 36.51 ± 0.15 | 41.01 ± 0.16 | 10.17 ± 0.41 | 4.5 ± 0.22 | 22.2 ± 1.8 | 0.0001 |
| 5000 | 36.76 ± 0.21 | 42.39 ± 0.21 | 12.97 ± 0.58 | 5.629 ± 0.3 | 25.6 ± 2.3 | 0.0000 |
