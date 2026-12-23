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
