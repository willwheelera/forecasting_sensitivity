# n* for texas2k (nested_all_T2, variant all)

n* = Var(single sample at theta0) / sigma_dist^2. (a) sigma_dist = B (linear response, sqrt of summed B2 over bias, spread, tail, skew; NY: plus the cross terms of the correlated pairs drawn in the nested run, B (independent) without them); (b) sigma_dist^2 = Var_b(Qbar_b) - mean(s2_b)/R (inner sampling noise removed; 100 outer draws, R = 1000); n*(b) interval = 5% and 95% quantiles of 2000 bootstrap resamples of the outer draws together with 300 resamples of the theta0 samples (uncertainty of var1); resamples with variance <= 0 give n* = inf and are kept (share in the last column; seed [20263001, case index]). flag = deconvolved variance < 2 se. Units: E and excess $/MWh, P unitless; Q0, single-sample sd, B, nested sd in those units. T(...) rows: single-sample variance by the influence function of c + E/P, B from the gradient cache.

| case | quantity | Q0 | single-sample sd | B | B (independent) | nested sd (deconv.) ± se | n* (a) | n* (b) [q05, q95] | share resamples v <= 0 | flag |
|---|---|---|---|---|---|---|---|---|---|---|
| texas2k | E[λ7293] | 307 | 923 | 186 | 186 | 387 ± 44.2 | 24.6 | 5.68 [4.13, 8.93] | 0.000 |  |
| texas2k | E[λ7049] | 84 | 415 | 87.8 | 87.8 | 207 ± 26.9 | 22.3 | 4.01 [2.8, 6.79] | 0.000 |  |
| texas2k | P(λ7293>234.97) | 0.0994 | 0.299 | 0.0487 | 0.0487 | 0.0871 ± 0.00781 | 37.8 | 11.8 [9.18, 16.9] | 0.000 |  |
| texas2k | P(λ7049>38.29) | 0.0996 | 0.3 | 0.11 | 0.11 | 0.147 ± 0.0106 | 7.46 | 4.12 [3.38, 5.41] | 0.000 |  |
| texas2k | P(shed) | 0.0148 | 0.121 | 0.0247 | 0.0247 | 0.055 ± 0.00665 | 24 | 4.83 [3.48, 8.02] | 0.000 |  |
| texas2k | E[λ_up 7293] | 311 | 950 | 191 | 191 | 392 ± 44.5 | 24.6 | 5.87 [4.33, 9.31] | 0.000 |  |
| texas2k | E[λ_dn 7293] | 268 | 581 | 122 | 122 | 268 ± 32.4 | 22.7 | 4.72 [3.35, 7.96] | 0.000 |  |
| texas2k | E[λ_up−λ_dn 7293] | 42.7 | 401 | nan | nan | 126 ± 12.6 | nan | 10.2 [7.62, 15.2] | 0.000 |  |
| texas2k | E[(λ7293−234.97)+] | 112 | 918 | 184 | 184 | 384 ± 43.7 | 24.9 | 5.7 [4.16, 9.28] | 0.000 |  |
| texas2k | E[(λ7049−38.29)+] | 49.5 | 414 | 86.9 | 86.9 | 206 ± 26.9 | 22.8 | 4.03 [2.83, 6.86] | 0.000 |  |
| texas2k | T(λ7293>234.97) | 1.36e+03 | 8.6e+03 | 1.47e+03 | 1.47e+03 | 1.75e+03 ± 91.6 | 34.1 | 24.1 [20.6, 29.3] | 0.000 |  |
| texas2k | T(λ7049>38.29) | 535 | 3.88e+03 | 326 | 326 | 369 ± 54.6 | 142 | 111 [75.1, 228] | 0.000 |  |
