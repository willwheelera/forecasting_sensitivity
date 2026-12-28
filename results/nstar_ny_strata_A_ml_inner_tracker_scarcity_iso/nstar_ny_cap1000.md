# n* for ny at price cap 1000 $/MWh (strata_A_ml_inner_tracker_scarcity_iso)

Prices min(lambda, 1000 $/MWh), recomputed from the saved inner IS samples (inner.parquet, inner_buses.parquet, samples.parquet) of results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/, 0 solves (experiments.nstar_grids.run_cap; per-draw statistics as experiments.moderate_cap_stats). Threshold c = theta0 0.9 quantile of min(lambda, VOLL) of the run. Seed [20263001, case index, cap] for the bootstraps (2000 resamples of the outer draws within strata, 300 of the theta0 samples); outer draws are the saved stratified draws (R = 1456 inner samples, 2000 draws).

n*(b) = Var(single sample at theta0) / sigma_dist^2, sigma_dist the stratified deconvolved nested sd (as run_case). Detection hours = E_theta[Var(x | theta)] / sigma_dist^2 (variance of one realised price averaged over the outer draws; interval = bootstrap q05, q95, se = bootstrap sd). Units: E $/MWh, P unitless; Q0, sd in those units.

| bus | quantity | Q0 | single-sample sd | nested sd (deconv.) ± se | n* (b) [q05, q95] | detection hours ± se [q05, q95] |
|---|---|---|---|---|---|---|
| 1486 | E[λ1486] | 57.5 | 121 | 15.9 ± 0.246 | 58.1 [54.7, 61.5] | 67.9 ± 1.96 [64.7, 71.2] |
| 1486 | P(λ1486>32.52) | 0.0999 | 0.3 | 0.0397 ± 0.000598 | 57.1 [54.3, 60.1] | 64.8 ± 2.01 [61.7, 68.4] |
| 1486 | P(shed) | 0.00054 | 0.0232 | 0.00105 ± 3.7e-05 | 485 [367, 614] | 717 ± 41.5 [654, 789] |
| 1486 | E[(λ1486−32.52)+] | 25.2 | 121 | 15.9 ± 0.24 | 58 [54.8, 61.5] | 67.9 ± 1.97 [64.8, 71.2] |
| 1486 | T(λ1486>32.52) | 285 | 949 | 62 ± 1.2 | 234 [220, 252] | nan ± nan [nan, nan] |
| 1493 | E[λ1493] | 56.7 | 121 | 15.9 ± 0.242 | 58 [54.6, 61.6] | 67.8 ± 2.03 [64.6, 71.3] |
| 1493 | P(λ1493>31.50) | 0.0988 | 0.298 | 0.041 ± 0.000599 | 52.9 [50.3, 55.8] | 58.2 ± 1.78 [55.4, 61.3] |
| 1493 | P(shed) | 0.00054 | 0.0232 | 0.00105 ± 3.77e-05 | 485 [376, 622] | 717 ± 41.8 [651, 791] |
| 1493 | E[(λ1493−31.50)+] | 25.2 | 121 | 15.9 ± 0.24 | 58 [54.8, 61.4] | 67.8 ± 1.93 [64.8, 71.1] |
| 1493 | T(λ1493>31.50) | 287 | 954 | 56.9 ± 1.1 | 281 [263, 301] | nan ± nan [nan, nan] |
| 651 | E[λ651] | 58.3 | 122 | 16 ± 0.247 | 58.1 [54.8, 61.6] | 68 ± 1.96 [64.9, 71.4] |
| 651 | P(λ651>33.49) | 0.099 | 0.299 | 0.0394 ± 0.000586 | 57.4 [54.7, 60.5] | 65.4 ± 1.99 [62.5, 68.8] |
| 651 | P(shed) | 0.00054 | 0.0232 | 0.00105 ± 3.76e-05 | 485 [369, 636] | 717 ± 41.2 [655, 792] |
| 651 | E[(λ651−33.49)+] | 25.2 | 122 | 16 ± 0.243 | 58.1 [54.8, 61.4] | 67.9 ± 1.93 [64.9, 71.2] |
| 651 | T(λ651>33.49) | 288 | 957 | 62.7 ± 1.21 | 233 [218, 250] | nan ± nan [nan, nan] |
| 818 | E[λ818] | 45.8 | 116 | 15.2 ± 0.228 | 58 [54.8, 61.6] | 67.5 ± 1.9 [64.5, 70.7] |
| 818 | P(λ818>24.57) | 0.0989 | 0.299 | 0.043 ± 0.000605 | 48.3 [46.2, 50.7] | 51.1 ± 1.57 [48.8, 54] |
| 818 | P(shed) | 0.00054 | 0.0232 | 0.00105 ± 3.9e-05 | 485 [362, 613] | 717 ± 43.4 [649, 791] |
| 818 | E[(λ818−24.57)+] | 24.2 | 115 | 15 ± 0.225 | 59 [55.6, 62.5] | 68.7 ± 2 [65.7, 72.2] |
| 818 | T(λ818>24.57) | 270 | 901 | 48.5 ± 1.05 | 345 [321, 373] | nan ± nan [nan, nan] |
