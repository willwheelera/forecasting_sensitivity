# n* for texas2k (strata_A_ml_inner_tracker_scarcity_iso_fs6000, variant all)

theta0 samples capped at VOLL = 5000 $/MWh; nested draws used as saved (scarcity curve; no raw nested samples to recap).

Stratified outer draws: sigma_dist (b) is the stratified-weighted estimator of outer_strata.boot_stratified (equal-probability strata, 4 strata, weights W_h / n_h, inner noise removed, bootstrap within strata); the n*(b) interval resamples the draws within strata. Prices are capped with lmpsens.dcopf.capped_lmp at VOLL = 5000 $/MWh.

n* = Var(single sample at theta0) / sigma_dist^2. (a) sigma_dist = B (linear response, sqrt of summed B2 over bias, spread, tail, skew; NY: plus the cross terms of the correlated pairs drawn in the nested run, B (independent) without them); (b) sigma_dist^2 = Var_b(Qbar_b) - mean(s2_b)/R (inner sampling noise removed; 2000 outer draws, R = 520); n*(b) interval = 5% and 95% quantiles of 2000 bootstrap resamples of the outer draws together with 300 resamples of the theta0 samples (uncertainty of var1); resamples with variance <= 0 give n* = inf and are kept (share in the last column; seed [20263001, case index]). flag = deconvolved variance < 2 se. Units: E and excess $/MWh, P unitless; Q0, single-sample sd, B, nested sd in those units. T(...) rows: single-sample variance by the influence function of c + E/P, B from the gradient cache.

| case | quantity | Q0 | single-sample sd | B | B (independent) | nested sd (deconv.) ± se | n* (a) | n* (b) [q05, q95] | share resamples v <= 0 | flag |
|---|---|---|---|---|---|---|---|---|---|---|
| texas2k | E[λ7293] | 196 | 74.2 | 7.61 | 7.61 | 14.3 ± 0.627 | 94.9 | 26.8 [19.5, 35.7] | 0.000 |  |
| texas2k | E[λ7049] | 36.8 | 65.6 | 6.18 | 6.18 | 13 ± 0.61 | 112 | 25.6 [17.3, 36.2] | 0.000 |  |
| texas2k | E[λ7337] | 60.1 | 64.7 | 6.16 | 6.16 | 12.2 ± 0.591 | 110 | 28.1 [18.8, 39.5] | 0.000 |  |
| texas2k | E[λ6320] | 38.8 | 70.9 | 8.5 | 8.5 | 14.2 ± 0.636 | 69.7 | 25 [17.7, 34] | 0.000 |  |
| texas2k | P(λ7293>231.18) | 0.0997 | 0.3 | 0.0421 | 0.0421 | 0.0594 ± 0.0013 | 50.7 | 25.4 [23.7, 27.4] | 0.000 |  |
| texas2k | P(λ7049>35.71) | 0.0823 | 0.275 | 0.0939 | 0.0939 | 0.0917 ± 0.00165 | 8.56 | 8.98 [8.46, 9.58] | 0.000 |  |
| texas2k | P(λ7337>60.77) | 0.1 | 0.3 | 0.0974 | 0.0974 | 0.0602 ± 0.000932 | 9.49 | 24.8 [23.6, 26.2] | 0.000 |  |
| texas2k | P(λ6320>41.60) | 0.1 | 0.3 | 0.105 | 0.105 | 0.0606 ± 0.000977 | 8.22 | 24.5 [23.3, 26] | 0.000 |  |
| texas2k | P(shed) | 0.0002 | 0.0141 | 0.000165 | 0.000165 | 0.00182 ± 0.000108 | 7.34e+03 | 60.6 [36.9, 89.2] | 0.000 |  |
| texas2k | E[λ_up 7293] | 196 | 74.2 | 7.61 | 7.61 | 14.3 ± 0.614 | 94.9 | 26.8 [19.8, 35.6] | 0.000 |  |
| texas2k | E[λ_dn 7293] | 196 | 74.2 | 7.61 | 7.61 | 14.3 ± 0.634 | 94.9 | 26.8 [20, 36] | 0.000 |  |
| texas2k | E[λ_up−λ_dn 7293] | 0 | 0 | nan | nan | 0 ± nan | nan | nan [nan, nan] | 1.000 |  |
| texas2k | E[(λ7293−231.18)+] | 4.13 | 68.1 | 6.94 | 6.94 | 14.1 ± 0.622 | 96.2 | 23.2 [16, 31.9] | 0.000 |  |
| texas2k | E[(λ7049−35.71)+] | 2.77 | 65.5 | 5.56 | 5.56 | 12.9 ± 0.612 | 139 | 25.8 [18.1, 37.5] | 0.000 |  |
| texas2k | E[(λ7337−60.77)+] | 2.62 | 64.2 | 5.31 | 5.31 | 12.3 ± 0.57 | 146 | 27.2 [18.1, 38.5] | 0.000 |  |
| texas2k | E[(λ6320−41.60)+] | 4.34 | 70.4 | 7.27 | 7.27 | 13.9 ± 0.635 | 94 | 25.8 [17.4, 34.6] | 0.000 |  |
| texas2k | T(λ7293>231.18) | 273 | 672 | nan | nan | 85 ± 5.7 | nan | 62.4 [42.5, 89.4] | 0.000 |  |
| texas2k | T(λ7049>35.71) | 69.3 | 787 | nan | nan | 53.8 ± 1.91 | nan | 214 [150, 293] | 0.000 |  |
| texas2k | T(λ7337>60.77) | 87 | 638 | nan | nan | 60.4 ± 2.31 | nan | 112 [74.9, 157] | 0.000 |  |
| texas2k | T(λ6320>41.60) | 85 | 692 | nan | nan | 72.6 ± 2.32 | nan | 91 [62.7, 122] | 0.000 |  |
