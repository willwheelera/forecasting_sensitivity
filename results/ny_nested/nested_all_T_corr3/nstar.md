# n* for ny (nested_all_T_corr3, variant all)

n* = Var(single sample at theta0) / sigma_dist^2. (a) sigma_dist = B (linear response, sqrt of summed B2 over bias, spread, tail, skew; NY: plus the cross terms of the correlated pairs drawn in the nested run, B (independent) without them); (b) sigma_dist^2 = Var_b(Qbar_b) - mean(s2_b)/R (inner sampling noise removed; 100 outer draws, R = 1000); n*(b) interval = 5% and 95% quantiles of 2000 bootstrap resamples of the outer draws together with 300 resamples of the theta0 samples (uncertainty of var1); resamples with variance <= 0 give n* = inf and are kept (share in the last column; seed [20263001, case index]). flag = deconvolved variance < 2 se. Units: E and excess $/MWh, P unitless; Q0, single-sample sd, B, nested sd in those units. T(...) rows: single-sample variance by the influence function of c + E/P, B from the gradient cache.

| case | quantity | Q0 | single-sample sd | B | B (independent) | nested sd (deconv.) ± se | n* (a) | n* (b) [q05, q95] | share resamples v <= 0 | flag |
|---|---|---|---|---|---|---|---|---|---|---|
| ny | E[λ1486] | 34.3 | 57.4 | 1.87 | 2.28 | 5.44 ± 0.865 | 944 | 111 [69.9, 220] | 0.000 |  |
| ny | E[λ1493] | 33.4 | 53.2 | 1.74 | 2.11 | 5.05 ± 0.805 | 937 | 111 [69.7, 223] | 0.000 |  |
| ny | P(λ1486>32.49) | 0.0998 | 0.3 | 0.0402 | 0.0411 | 0.0505 ± 0.00656 | 55.6 | 35.2 [24.1, 55.9] | 0.000 |  |
| ny | P(λ1493>31.50) | 0.0922 | 0.289 | 0.0562 | 0.0566 | 0.0605 ± 0.00605 | 26.5 | 22.9 [17, 33.3] | 0.000 |  |
| ny | P(shed) | 0.00073 | 0.027 | 0.000415 | 0.000664 | 0.00214 ± 0.000357 | 4.23e+03 | 160 [99.3, 346] | 0.000 |  |
| ny | E[λ_up 1486] | 34.3 | 57.4 | 1.87 | 2.28 | 5.44 ± 0.865 | 944 | 111 [68.3, 233] | 0.000 |  |
| ny | E[λ_dn 1486] | 34.3 | 57.4 | 1.87 | 2.28 | 5.44 ± 0.865 | 944 | 111 [70.8, 232] | 0.000 |  |
| ny | E[λ_up−λ_dn 1486] | 3.16e-07 | 3.85e-05 | nan | nan | 7.28e-07 ± 2.19e-07 | nan | 2.8e+03 [209, 2.22e+04] | 0.014 | not clearly > 0 |
| ny | E[(λ1486−32.49)+] | 2.08 | 57.4 | 1.87 | 2.28 | 5.44 ± 0.866 | 939 | 111 [69.3, 243] | 0.000 |  |
| ny | E[(λ1493−31.50)+] | 1.92 | 53.2 | 1.74 | 2.11 | 5.05 ± 0.804 | 940 | 111 [68.6, 228] | 0.000 |  |
| ny | T(λ1486>32.49) | 53.3 | 572 | 17.5 | 20.6 | 47.5 ± 12.2 | 1.07e+03 | 145 [74.7, 456] | 0.000 | not clearly > 0 |
| ny | T(λ1493>31.50) | 52.4 | 574 | 8.42 | 12.2 | 36.4 ± 9 | 4.64e+03 | 248 [127, 777] | 0.000 |  |
