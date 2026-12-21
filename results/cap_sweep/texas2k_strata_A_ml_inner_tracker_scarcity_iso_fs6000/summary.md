# Cap sweep, texas2k strata_A_ml_inner_tracker_scarcity_iso_fs6000

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000 (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261950, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 150 | 148.8 ± 0.037 | 147.5 ± 0.1 | 3.697 ± 0.16 | -1.289 ± 0.11 | 10 ± 0.86 | 0.9865 |
| 200 | 187.3 ± 0.057 | 186 ± 0.13 | 4.436 ± 0.21 | -1.382 ± 0.14 | 16.4 ± 1.5 | 0.2989 |
| 225 | 191.3 ± 0.07 | 190.5 ± 0.13 | 3.743 ± 0.19 | -0.7939 ± 0.14 | 35.2 ± 3.6 | 0.1176 |
| 250 | 193 ± 0.079 | 192.7 ± 0.13 | 3.676 ± 0.17 | -0.3177 ± 0.15 | 46.8 ± 4.4 | 0.0204 |
| 275 | 193.5 ± 0.083 | 193.4 ± 0.13 | 3.798 ± 0.16 | -0.0555 ± 0.15 | 48.3 ± 4.2 | 0.0177 |
| 300 | 193.7 ± 0.087 | 193.9 ± 0.13 | 3.958 ± 0.16 | 0.1582 ± 0.16 | 47.9 ± 3.8 | 0.0109 |
| 350 | 194.3 ± 0.094 | 194.8 ± 0.14 | 4.417 ± 0.15 | 0.555 ± 0.16 | 45.5 ± 3.1 | 0.0104 |
| 400 | 194.7 ± 0.1 | 195.5 ± 0.14 | 4.875 ± 0.15 | 0.87 ± 0.17 | 43 ± 2.6 | 0.0012 |
| 500 | 194.8 ± 0.1 | 195.9 ± 0.14 | 5.221 ± 0.15 | 1.177 ± 0.18 | 39.5 ± 2.3 | 0.0010 |
| 750 | 195 ± 0.11 | 196.8 ± 0.15 | 6.201 ± 0.18 | 1.805 ± 0.19 | 33.6 ± 1.9 | 0.0010 |
| 1000 | 195.3 ± 0.13 | 197.6 ± 0.16 | 7.251 ± 0.22 | 2.364 ± 0.21 | 30.8 ± 1.8 | 0.0010 |
| 1500 | 195.6 ± 0.15 | 198.8 ± 0.18 | 8.963 ± 0.29 | 3.221 ± 0.24 | 28.8 ± 1.9 | 0.0003 |
| 2000 | 195.7 ± 0.16 | 199.3 ± 0.19 | 9.81 ± 0.34 | 3.643 ± 0.25 | 27.2 ± 1.9 | 0.0002 |
| 3000 | 195.9 ± 0.18 | 200.2 ± 0.22 | 11.37 ± 0.43 | 4.381 ± 0.28 | 25.7 ± 1.9 | 0.0001 |
| 5000 | 196.1 ± 0.23 | 201.8 ± 0.26 | 14.33 ± 0.61 | 5.655 ± 0.35 | 26.8 ± 2.3 | 0.0001 |
