# Cap sweep, texas2k strata_A_ml_inner_tracker

E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/texas2k_nested/strata_A_ml_inner_tracker (no OPF solves): 100000 theta0 plain samples, 2000 stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. Bootstrap within strata, 1000 resamples, seed [20261950, 33] (stream restarted for each cap). sigma_dist is net of inner noise. n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. Mean - Q0: se is the hypot of the two (independent runs).

| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |
|---|---|---|---|---|---|---|
| 150 | 148.8 ± 0.037 | 147.6 ± 0.098 | 3.394 ± 0.15 | -1.164 ± 0.1 | 11.8 ± 1 | 0.9868 |
| 200 | 188.9 ± 0.057 | 187.7 ± 0.13 | 4.046 ± 0.2 | -1.276 ± 0.14 | 20 ± 2 | 0.3495 |
| 225 | 193.7 ± 0.071 | 193 ± 0.12 | 3.51 ± 0.17 | -0.7243 ± 0.14 | 41.5 ± 4.1 | 0.1388 |
| 250 | 195.9 ± 0.083 | 195.7 ± 0.13 | 3.841 ± 0.15 | -0.2519 ± 0.16 | 46.7 ± 3.6 | 0.0370 |
| 275 | 196.6 ± 0.088 | 196.7 ± 0.13 | 4.205 ± 0.14 | 0.1374 ± 0.16 | 43.6 ± 2.8 | 0.0217 |
| 300 | 197.1 ± 0.093 | 197.6 ± 0.14 | 4.631 ± 0.13 | 0.4706 ± 0.17 | 40.3 ± 2.3 | 0.0198 |
| 350 | 198.1 ± 0.11 | 199.1 ± 0.15 | 5.636 ± 0.13 | 1.079 ± 0.18 | 35.1 ± 1.7 | 0.0194 |
| 400 | 199 ± 0.12 | 200.7 ± 0.16 | 6.787 ± 0.15 | 1.68 ± 0.2 | 31.6 ± 1.4 | 0.0193 |
| 500 | 201 ± 0.16 | 203.8 ± 0.18 | 9.305 ± 0.19 | 2.871 ± 0.24 | 28 ± 1.2 | 0.0193 |
| 750 | 205.8 ± 0.25 | 211.6 ± 0.27 | 16 ± 0.32 | 5.81 ± 0.37 | 25.3 ± 1 | 0.0191 |
| 1000 | 210.5 ± 0.36 | 219.3 ± 0.37 | 22.86 ± 0.46 | 8.729 ± 0.51 | 24.6 ± 0.98 | 0.0190 |
| 1500 | 220 ± 0.57 | 234.5 ± 0.57 | 36.61 ± 0.73 | 14.49 ± 0.81 | 24.2 ± 0.96 | 0.0189 |
| 2000 | 229.5 ± 0.78 | 249.7 ± 0.78 | 50.37 ± 1 | 20.22 ± 1.1 | 24.2 ± 0.96 | 0.0189 |
| 3000 | 247.9 ± 1.2 | 279.4 ± 1.2 | 77.5 ± 1.5 | 31.47 ± 1.7 | 24.1 ± 0.96 | 0.0181 |
| 5000 | 283.8 ± 2 | 337.2 ± 2 | 130.7 ± 2.6 | 53.41 ± 2.9 | 24.1 ± 0.97 | 0.0166 |
