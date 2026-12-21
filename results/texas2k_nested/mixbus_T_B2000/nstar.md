# n* for texas2k (mixbus_T_B2000, variant all)

Raw prices (no VOLL cap).

n* = Var(single sample at theta0) / sigma_dist^2. (a) sigma_dist = B (linear response, sqrt of summed B2 over bias, spread, tail, skew; NY: plus the cross terms of the correlated pairs drawn in the nested run, B (independent) without them); (b) sigma_dist^2 = Var_b(Qbar_b) - mean(s2_b)/R (inner sampling noise removed; 2000 outer draws, R = 600); n*(b) interval = 5% and 95% quantiles of 2000 bootstrap resamples of the outer draws together with 300 resamples of the theta0 samples (uncertainty of var1); resamples with variance <= 0 give n* = inf and are kept (share in the last column; seed [20263001, case index]). flag = deconvolved variance < 2 se. Units: E and excess $/MWh, P unitless; Q0, single-sample sd, B, nested sd in those units. T(...) rows: single-sample variance by the influence function of c + E/P, B from the gradient cache.

| case | quantity | Q0 | single-sample sd | B | B (independent) | nested sd (deconv.) ± se | n* (a) | n* (b) [q05, q95] | share resamples v <= 0 | flag |
|---|---|---|---|---|---|---|---|---|---|---|
| texas2k | E[λ7293] | 268 | 581 | 122 | 122 | 225 ± 8.35 | 22.7 | 6.68 [5.89, 7.56] | 0.000 |  |
| texas2k | E[λ7049] | 84 | 415 | 87.8 | 87.8 | 171 ± 6.96 | 22.3 | 5.87 [5.1, 6.8] | 0.000 |  |
| texas2k | E[λ7337] | 125 | 551 | 114 | 114 | 212 ± 8.1 | 23.2 | 6.75 [5.95, 7.73] | 0.000 |  |
| texas2k | E[λ6320] | 107 | 561 | 120 | 120 | 221 ± 8.41 | 21.7 | 6.44 [5.68, 7.38] | 0.000 |  |
| texas2k | P(λ7293>234.97) | 0.0994 | 0.299 | 0.0487 | 0.0487 | 0.0771 ± 0.00154 | 37.8 | 15.1 [14.1, 16.2] | 0.000 |  |
| texas2k | P(λ7049>38.29) | 0.0996 | 0.3 | 0.11 | 0.11 | 0.124 ± 0.0025 | 7.46 | 5.84 [5.44, 6.26] | 0.000 |  |
| texas2k | P(λ7337>64.01) | 0.0993 | 0.299 | 0.106 | 0.106 | 0.114 ± 0.0025 | 7.93 | 6.88 [6.43, 7.42] | 0.000 |  |
| texas2k | P(λ6320>42.68) | 0.0999 | 0.3 | 0.107 | 0.107 | 0.12 ± 0.00258 | 7.83 | 6.27 [5.86, 6.75] | 0.000 |  |
| texas2k | P(shed) | 0.0148 | 0.121 | 0.0247 | 0.0247 | 0.0462 ± 0.00172 | 24 | 6.84 [6.07, 7.8] | 0.000 |  |
| texas2k | E[λ_up 7293] | 268 | 581 | 122 | 122 | 225 ± 8.35 | 22.7 | 6.68 [5.91, 7.67] | 0.000 |  |
| texas2k | E[λ_dn 7293] | 268 | 581 | 122 | 122 | 225 ± 8.35 | 22.7 | 6.68 [5.92, 7.65] | 0.000 |  |
| texas2k | E[λ_up−λ_dn 7293] | 0 | 0 | nan | nan | 0 ± nan | nan | nan [nan, nan] | 1.000 |  |
| texas2k | E[(λ7293−234.97)+] | 72.8 | 576 | 120 | 120 | 222 ± 8.27 | 23.1 | 6.71 [5.95, 7.6] | 0.000 |  |
| texas2k | E[(λ7049−38.29)+] | 49.5 | 414 | 86.9 | 86.9 | 170 ± 6.96 | 22.8 | 5.91 [5.15, 6.94] | 0.000 |  |
| texas2k | E[(λ7337−64.01)+] | 67 | 550 | 114 | 114 | 212 ± 8.1 | 23.4 | 6.75 [5.89, 7.74] | 0.000 |  |
| texas2k | E[(λ6320−42.68)+] | 71.9 | 560 | 119 | 119 | 220 ± 8.39 | 22.2 | 6.49 [5.7, 7.49] | 0.000 |  |
| texas2k | T(λ7293>234.97) | 967 | 5.36e+03 | 1.47e+03 | 1.47e+03 | 1.02e+03 ± 15.4 | 13.2 | 27.5 [25.9, 29.2] | 0.000 |  |
| texas2k | T(λ7049>38.29) | 535 | 3.88e+03 | 326 | 326 | 358 ± 7.55 | 142 | 118 [109, 128] | 0.000 |  |
| texas2k | T(λ7337>64.01) | 738 | 5.15e+03 | nan | nan | 497 ± 9.7 | nan | 107 [99.4, 116] | 0.000 |  |
| texas2k | T(λ6320>42.68) | 762 | 5.17e+03 | nan | nan | 579 ± 9.19 | nan | 79.5 [74.4, 85.3] | 0.000 |  |
