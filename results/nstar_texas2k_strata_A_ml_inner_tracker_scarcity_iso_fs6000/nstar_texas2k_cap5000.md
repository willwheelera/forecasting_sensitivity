# n* for texas2k at price cap 5000 $/MWh (strata_A_ml_inner_tracker_scarcity_iso_fs6000)

Prices min(lambda, 5000 $/MWh), recomputed from the saved inner IS samples (inner.parquet, inner_buses.parquet, samples.parquet) of results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/, 0 solves (experiments.nstar_grids.run_cap; per-draw statistics as experiments.moderate_cap_stats). Threshold c = theta0 0.9 quantile of min(lambda, VOLL) of the run. Seed [20263001, case index, cap] for the bootstraps (2000 resamples of the outer draws within strata, 300 of the theta0 samples); outer draws are the saved stratified draws (R = 520 inner samples, 2000 draws).

n*(b) = Var(single sample at theta0) / sigma_dist^2, sigma_dist the stratified deconvolved nested sd (as run_case). Detection hours = E_theta[Var(x | theta)] / sigma_dist^2 (variance of one realised price averaged over the outer draws; interval = bootstrap q05, q95, se = bootstrap sd). Units: E $/MWh, P unitless; Q0, sd in those units.

| bus | quantity | Q0 | single-sample sd | nested sd (deconv.) ± se | n* (b) [q05, q95] | detection hours ± se [q05, q95] |
|---|---|---|---|---|---|---|
| 7293 | E[λ7293] | 196 | 74.2 | 14.3 ± 0.617 | 26.8 [19.8, 35.8] | 114 ± 7.59 [102, 127] |
| 7293 | P(λ7293>231.18) | 0.0997 | 0.3 | 0.0594 ± 0.00126 | 25.4 [23.7, 27.4] | 29 ± 1.32 [26.9, 31.3] |
| 7293 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.00011 | 60.6 [38.1, 89.3] | 286 ± 29.4 [243, 341] |
| 7293 | E[(λ7293−231.18)+] | 4.13 | 68.1 | 14.1 ± 0.622 | 23.2 [16.1, 32.2] | 109 ± 7.28 [97.8, 122] |
| 7293 | T(λ7293>231.18) | 273 | 672 | 85 ± 5.53 | 62.4 [41.6, 91.4] | nan ± nan [nan, nan] |
| 7049 | E[λ7049] | 36.8 | 65.6 | 13 ± 0.602 | 25.6 [17.1, 37.1] | 122 ± 8.66 [108, 137] |
| 7049 | P(λ7049>35.71) | 0.0823 | 0.275 | 0.0917 ± 0.0016 | 8.98 [8.49, 9.57] | 12.4 ± 0.447 [11.8, 13.3] |
| 7049 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.000115 | 60.6 [34.7, 89.2] | 286 ± 28.8 [244, 337] |
| 7049 | E[(λ7049−35.71)+] | 2.77 | 65.5 | 12.9 ± 0.595 | 25.8 [16.9, 36.4] | 123 ± 8.61 [110, 138] |
| 7049 | T(λ7049>35.71) | 69.3 | 787 | 53.8 ± 1.92 | 214 [143, 302] | nan ± nan [nan, nan] |
| 7337 | E[λ7337] | 60.1 | 64.7 | 12.2 ± 0.562 | 28.1 [18.6, 39.7] | 134 ± 9.41 [120, 151] |
| 7337 | P(λ7337>60.77) | 0.1 | 0.3 | 0.0602 ± 0.000944 | 24.8 [23.6, 26.2] | 26.5 ± 0.891 [25.1, 28] |
| 7337 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.000112 | 60.6 [37.8, 91.9] | 286 ± 29 [243, 339] |
| 7337 | E[(λ7337−60.77)+] | 2.62 | 64.2 | 12.3 ± 0.56 | 27.2 [18.5, 39.4] | 130 ± 9.33 [117, 147] |
| 7337 | T(λ7337>60.77) | 87 | 638 | 60.4 ± 2.31 | 112 [77.7, 158] | nan ± nan [nan, nan] |
| 6320 | E[λ6320] | 38.8 | 70.9 | 14.2 ± 0.621 | 25 [17.8, 34.6] | 111 ± 7.34 [100, 124] |
| 6320 | P(λ6320>41.60) | 0.1 | 0.3 | 0.0606 ± 0.00094 | 24.5 [23.3, 25.9] | 23.2 ± 0.803 [22, 24.6] |
| 6320 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.000112 | 60.6 [38.5, 88.8] | 286 ± 28.3 [245, 336] |
| 6320 | E[(λ6320−41.60)+] | 4.34 | 70.4 | 13.9 ± 0.626 | 25.8 [17.9, 34.7] | 115 ± 7.92 [103, 129] |
| 6320 | T(λ6320>41.60) | 85 | 692 | 72.6 ± 2.36 | 91 [61.8, 119] | nan ± nan [nan, nan] |
