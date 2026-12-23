# n* for texas2k at price cap 1000 $/MWh (strata_A_ml_inner_tracker_scarcity_iso_fs6000)

Prices min(lambda, 1000 $/MWh), recomputed from the saved inner IS samples (inner.parquet, inner_buses.parquet, samples.parquet) of results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/, 0 solves (experiments.nstar_grids.run_cap; per-draw statistics as experiments.moderate_cap_stats). Threshold c = theta0 0.9 quantile of min(lambda, VOLL) of the run. Seed [20263001, case index, cap] for the bootstraps (2000 resamples of the outer draws within strata, 300 of the theta0 samples); outer draws are the saved stratified draws (R = 520 inner samples, 2000 draws).

n*(b) = Var(single sample at theta0) / sigma_dist^2, sigma_dist the stratified deconvolved nested sd (as run_case). Detection hours = E_theta[Var(x | theta)] / sigma_dist^2 (variance of one realised price averaged over the outer draws; interval = bootstrap q05, q95, se = bootstrap sd). Units: E $/MWh, P unitless; Q0, sd in those units.

| bus | quantity | Q0 | single-sample sd | nested sd (deconv.) ± se | n* (b) [q05, q95] | detection hours ± se [q05, q95] |
|---|---|---|---|---|---|---|
| 7293 | E[λ7293] | 195 | 40.3 | 7.25 ± 0.22 | 30.8 [27.4, 34.7] | 69.4 ± 3.76 [63.7, 76.1] |
| 7293 | P(λ7293>231.18) | 0.0997 | 0.3 | 0.0594 ± 0.00126 | 25.4 [23.7, 27.4] | 29 ± 1.31 [26.9, 31.2] |
| 7293 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.000113 | 60.6 [37.4, 89.8] | 286 ± 29.4 [243, 339] |
| 7293 | E[(λ7293−231.18)+] | 3.24 | 28.7 | 6.58 ± 0.208 | 19 [16.5, 22.1] | 53.2 ± 2.59 [49.3, 57.8] |
| 7293 | T(λ7293>231.18) | 264 | 271 | 39 ± 1.25 | 48.3 [41, 56.6] | nan ± nan [nan, nan] |
| 7049 | E[λ7049] | 36.2 | 31.9 | 6.81 ± 0.238 | 21.9 [17.9, 26] | 67.2 ± 3.56 [61.8, 73.6] |
| 7049 | P(λ7049>35.71) | 0.0823 | 0.275 | 0.0917 ± 0.00162 | 8.98 [8.49, 9.56] | 12.4 ± 0.428 [11.8, 13.2] |
| 7049 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.000109 | 60.6 [38.5, 87.9] | 286 ± 28.9 [243, 339] |
| 7049 | E[(λ7049−35.71)+] | 2.16 | 31.7 | 6.7 ± 0.231 | 22.3 [18.7, 26.7] | 69 ± 3.75 [63.2, 75.6] |
| 7049 | T(λ7049>35.71) | 61.9 | 375 | 26.6 ± 0.72 | 198 [168, 236] | nan ± nan [nan, nan] |
| 7337 | E[λ7337] | 59.5 | 31.4 | 6.16 ± 0.207 | 26 [21.2, 31.4] | 78.5 ± 4.39 [71.9, 86.1] |
| 7337 | P(λ7337>60.77) | 0.1 | 0.3 | 0.0602 ± 0.000966 | 24.8 [23.5, 26.3] | 26.5 ± 0.917 [25.2, 28.1] |
| 7337 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.000112 | 60.6 [37.5, 91.3] | 286 ± 29.4 [245, 341] |
| 7337 | E[(λ7337−60.77)+] | 2.03 | 30.6 | 6.24 ± 0.22 | 24 [19.9, 28.7] | 73.9 ± 3.99 [67.8, 80.9] |
| 7337 | T(λ7337>60.77) | 81.1 | 300 | 30 ± 0.868 | 99.9 [83.6, 118] | nan ± nan [nan, nan] |
| 6320 | E[λ6320] | 38 | 33.8 | 7.52 ± 0.227 | 20.2 [17.1, 23.7] | 57.9 ± 2.82 [53.6, 62.6] |
| 6320 | P(λ6320>41.60) | 0.1 | 0.3 | 0.0606 ± 0.000974 | 24.5 [23.2, 25.9] | 23.2 ± 0.81 [22, 24.6] |
| 6320 | P(shed) | 0.0002 | 0.0141 | 0.00182 ± 0.000109 | 60.6 [37.5, 89.9] | 286 ± 29.2 [244, 338] |
| 6320 | E[(λ6320−41.60)+] | 3.56 | 32.9 | 7.13 ± 0.229 | 21.3 [17.9, 25.3] | 62.6 ± 3.2 [57.8, 68.2] |
| 6320 | T(λ6320>41.60) | 77.2 | 311 | 35.1 ± 0.848 | 78.8 [66.3, 90.5] | nan ± nan [nan, nan] |
