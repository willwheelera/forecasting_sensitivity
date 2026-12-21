# n* for ny (strata_A_ml_inner_tracker_scarcity_iso, variant all)

theta0 samples capped at VOLL = 2000 $/MWh; nested draws used as saved (scarcity curve; no raw nested samples to recap).

Stratified outer draws: sigma_dist (b) is the stratified-weighted estimator of outer_strata.boot_stratified (equal-probability strata, 4 strata, weights W_h / n_h, inner noise removed, bootstrap within strata); the n*(b) interval resamples the draws within strata. Prices are capped with lmpsens.dcopf.capped_lmp at VOLL = 2000 $/MWh.

n* = Var(single sample at theta0) / sigma_dist^2. (a) sigma_dist = B (linear response, sqrt of summed B2 over bias, spread, tail, skew; NY: plus the cross terms of the correlated pairs drawn in the nested run, B (independent) without them); (b) sigma_dist^2 = Var_b(Qbar_b) - mean(s2_b)/R (inner sampling noise removed; 2000 outer draws, R = 1456); n*(b) interval = 5% and 95% quantiles of 2000 bootstrap resamples of the outer draws together with 300 resamples of the theta0 samples (uncertainty of var1); resamples with variance <= 0 give n* = inf and are kept (share in the last column; seed [20263001, case index]). flag = deconvolved variance < 2 se. Units: E and excess $/MWh, P unitless; Q0, single-sample sd, B, nested sd in those units. T(...) rows: single-sample variance by the influence function of c + E/P, B from the gradient cache.

| case | quantity | Q0 | single-sample sd | B | B (independent) | nested sd (deconv.) ± se | n* (a) | n* (b) [q05, q95] | share resamples v <= 0 | flag |
|---|---|---|---|---|---|---|---|---|---|---|
| ny | E[λ1486] | 58.3 | 130 | 19.6 | 19.6 | 16.9 ± 0.265 | 44.1 | 59.1 [55.3, 63.1] | 0.000 |  |
| ny | E[λ1493] | 57.4 | 129 | 19.5 | 19.5 | 16.9 ± 0.267 | 43.9 | 58.9 [55.4, 63.1] | 0.000 |  |
| ny | E[λ651] | 59.1 | 131 | 19.6 | 19.6 | 17 ± 0.27 | 44.2 | 59.2 [55.5, 63.2] | 0.000 |  |
| ny | E[λ818] | 45.8 | 116 | 18.2 | 18.2 | 15.2 ± 0.223 | 40.8 | 57.8 [54.7, 61.2] | 0.000 |  |
| ny | P(λ1486>32.52) | 0.0999 | 0.3 | 0.0518 | 0.0518 | 0.0397 ± 0.000599 | 33.5 | 57.1 [54.2, 60.1] | 0.000 |  |
| ny | P(λ1493>31.50) | 0.0988 | 0.298 | 0.0573 | 0.0573 | 0.041 ± 0.000607 | 27.2 | 52.9 [50.3, 55.7] | 0.000 |  |
| ny | P(λ651>33.49) | 0.099 | 0.299 | 0.0509 | 0.0509 | 0.0394 ± 0.000588 | 34.4 | 57.4 [54.5, 60.4] | 0.000 |  |
| ny | P(λ818>24.57) | 0.0989 | 0.299 | 0.0564 | 0.0564 | 0.043 ± 0.000639 | 28 | 48.3 [45.9, 50.8] | 0.000 |  |
| ny | P(shed) | 0.00054 | 0.0232 | 0.000728 | 0.000728 | 0.00105 ± 3.7e-05 | 1.02e+03 | 485 [363, 626] | 0.000 |  |
| ny | E[λ_up 1486] | 58.3 | 130 | 19.6 | 19.6 | 16.9 ± 0.268 | 44.1 | 59.1 [55.5, 62.9] | 0.000 |  |
| ny | E[λ_dn 1486] | 58.3 | 130 | 19.6 | 19.6 | 16.9 ± 0.267 | 44.1 | 59.1 [55.5, 63.1] | 0.000 |  |
| ny | E[λ_up−λ_dn 1486] | 0 | 0 | nan | nan | 0 ± nan | nan | nan [nan, nan] | 1.000 |  |
| ny | E[(λ1486−32.52)+] | 26 | 130 | 19.6 | 19.6 | 16.9 ± 0.261 | 44.1 | 59 [55.5, 63.2] | 0.000 |  |
| ny | E[(λ1493−31.50)+] | 26 | 129 | 19.5 | 19.5 | 16.9 ± 0.265 | 43.9 | 58.9 [55.4, 63.1] | 0.000 |  |
| ny | E[(λ651−33.49)+] | 26 | 130 | 19.6 | 19.6 | 17 ± 0.274 | 44.2 | 59.1 [55.5, 63.3] | 0.000 |  |
| ny | E[(λ818−24.57)+] | 24.2 | 115 | 17.8 | 17.8 | 15 ± 0.221 | 41.9 | 58.8 [55.8, 62.3] | 0.000 |  |
| ny | T(λ1486>32.52) | 293 | 1.04e+03 | nan | nan | 67.4 ± 1.2 | nan | 238 [223, 257] | 0.000 |  |
| ny | T(λ1493>31.50) | 294 | 1.04e+03 | nan | nan | 62.4 ± 1.17 | nan | 279 [259, 302] | 0.000 |  |
| ny | T(λ651>33.49) | 296 | 1.05e+03 | nan | nan | 68.2 ± 1.22 | nan | 238 [221, 255] | 0.000 |  |
| ny | T(λ818>24.57) | 270 | 901 | nan | nan | 48.6 ± 1.02 | nan | 344 [321, 372] | 0.000 |  |
