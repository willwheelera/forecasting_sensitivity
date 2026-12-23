# n* for ny at price cap 2000 $/MWh (strata_A_ml_inner_tracker_scarcity_iso)

Prices min(lambda, 2000 $/MWh), recomputed from the saved inner IS samples (inner.parquet, inner_buses.parquet, samples.parquet) of results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/, 0 solves (experiments.nstar_grids.run_cap; per-draw statistics as experiments.moderate_cap_stats). Threshold c = theta0 0.9 quantile of min(lambda, VOLL) of the run. Seed [20263001, case index, cap] for the bootstraps (2000 resamples of the outer draws within strata, 300 of the theta0 samples); outer draws are the saved stratified draws (R = 1456 inner samples, 2000 draws).

n*(b) = Var(single sample at theta0) / sigma_dist^2, sigma_dist the stratified deconvolved nested sd (as run_case). Detection hours = E_theta[Var(x | theta)] / sigma_dist^2 (variance of one realised price averaged over the outer draws; interval = bootstrap q05, q95, se = bootstrap sd). Units: E $/MWh, P unitless; Q0, sd in those units.

| bus | quantity | Q0 | single-sample sd | nested sd (deconv.) ± se | n* (b) [q05, q95] | detection hours ± se [q05, q95] |
|---|---|---|---|---|---|---|
| 1486 | E[λ1486] | 58.3 | 130 | 16.9 ± 0.262 | 59.1 [55.3, 63.1] | 70.7 ± 2.06 [67.5, 74.3] |
| 1486 | P(λ1486>32.52) | 0.0999 | 0.3 | 0.0397 ± 0.000597 | 57.1 [54.3, 60.2] | 64.8 ± 2 [61.7, 68.3] |
| 1486 | P(shed) | 0.00054 | 0.0232 | 0.00105 ± 3.82e-05 | 485 [379, 622] | 717 ± 42.6 [653, 791] |
| 1486 | E[(λ1486−32.52)+] | 26 | 130 | 16.9 ± 0.264 | 59 [55.1, 62.8] | 70.6 ± 2.12 [67.2, 74.1] |
| 1486 | T(λ1486>32.52) | 293 | 1.04e+03 | 67.4 ± 1.23 | 238 [221, 256] | nan ± nan [nan, nan] |
