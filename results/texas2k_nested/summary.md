# LMP sensitivity band, texas2k (ercot fits, raw ISO forecast errors)

Family gauss; theta0 run: n = 100000 samples, 100000 OPF solves (one direct Network.solve each, 28.0 ms mean; plus 17220 dual-face LP solves for lambda_up / lambda_dn, 2 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 367.4 km, per-zone beta 0.045-0.770, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 282.36 $/MWh, 7049 35.22 $/MWh; shed 0 MW.
Sample median LMP: 7293 275.49 $/MWh, 7049 34.36 $/MWh.

Reference changes (results/ercot_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/texas2k_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.4885 | C | ercot_param_table/tracking.parquet ('b, zones pooled'), ercot_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.2039 | 0.169 | ercot_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1237 per pair; mean 0.02764 (dt = 0.276 linear, 0.267 / -0.289 exact) | scalar | ercot_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.2 | scalar | choice: nug in [0.3, 0.7] (not identified by the zone fit); equal-fit refits <case>_buscorr_frac/adopted.parquet |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.1717 at theta0, slope 0.1 per unit t (analytic). Target: the sd of the mean over P = 28 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1237 × sqrt(0.0147 + 0.985 / 28) = 0.02764; linear dt = 0.276; exact shifts for +Δz_mean / -Δz_mean: t = 0.267 / -0.289 (largest reachable change +0.4369 as beta -> 1, -0.1717 as beta -> 0); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.7 / 0.3 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.32, spread 1.98, rho 0.29, nug 0.52, nug_up 0.51, nug_dn 0.53

| statistic | Q0 ± se | B bias ± se | B spread ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 353 ± 1 | 79.4 ± 0.95 (B² 6.3e+03 ± 1.5e+02) | 32.1 ± 5.7 (B² 1.03e+03 ± 3.6e+02) | 6.45 ± 0.31 (B² 41.6 ± 3.9) | 6.23 ± 0.3 (B² 38.8 ± 3.7) | 6.74 ± 0.32 (B² 45.4 ± 4.3) | B² -278 ± 5.3e+02, B < 28 | 7.88 ± 48 (B² 62.2 ± 7.6e+02) | B² -316 ± 4.5e+02, B < 24.3 |
| E[λ7049] | 65.8 ± 0.46 | 34 ± 0.51 (B² 1.16e+03 ± 35) | 14.4 ± 2.5 (B² 207 ± 73) | 3.77 ± 0.15 (B² 14.2 ± 1.1) | 3.64 ± 0.15 (B² 13.2 ± 1.1) | 3.94 ± 0.16 (B² 15.5 ± 1.2) | B² -53.7 ± 1e+02, B < 12.5 | B² -92.9 ± 1.3e+02, B < 13.3 | 0.835 ± 54 (B² 0.697 ± 90) |
| P(λ7293>339.68) | 0.1 ± 0.00095 | 0.0821 ± 0.00079 (B² 0.00674 ± 0.00013) | 0.0357 ± 0.0052 (B² 0.00127 ± 0.00037) | 0.00638 ± 0.00028 (B² 4.07e-05 ± 3.5e-06) | 0.00616 ± 0.00027 (B² 3.79e-05 ± 3.3e-06) | 0.00667 ± 0.00029 (B² 4.44e-05 ± 3.8e-06) | B² -4.77e-05 ± 0.00045, B < 0.0293 | 0.0231 ± 0.024 (B² 0.000533 ± 0.0011) | B² -0.000205 ± 0.00039, B < 0.0238 |
| P(λ7049>42.77) | 0.1 ± 0.00095 | 0.084 ± 0.0008 (B² 0.00706 ± 0.00013) | 0.0355 ± 0.0051 (B² 0.00126 ± 0.00036) | 0.00626 ± 0.00028 (B² 3.92e-05 ± 3.5e-06) | 0.00604 ± 0.00027 (B² 3.65e-05 ± 3.2e-06) | 0.00654 ± 0.00029 (B² 4.28e-05 ± 3.8e-06) | B² -0.000306 ± 0.00045, B < 0.0243 | B² -0.000126 ± 0.00058, B < 0.032 | B² -0.000252 ± 0.00038, B < 0.0227 |
| P(shed) | 0.0574 ± 0.00074 | 0.0556 ± 0.00072 (B² 0.00309 ± 8.1e-05) | 0.0261 ± 0.0041 (B² 0.00068 ± 0.00022) | 0.00516 ± 0.00023 (B² 2.66e-05 ± 2.4e-06) | 0.00498 ± 0.00022 (B² 2.49e-05 ± 2.2e-06) | 0.0054 ± 0.00024 (B² 2.91e-05 ± 2.6e-06) | B² -0.000153 ± 0.00027, B < 0.0198 | 0.00757 ± 0.028 (B² 5.73e-05 ± 0.00042) | B² -0.000164 ± 0.00023, B < 0.0173 |
| E[λ_up 7293] | 353 ± 1 | 79.4 ± 0.96 (B² 6.31e+03 ± 1.5e+02) | 32.4 ± 5.7 (B² 1.05e+03 ± 3.7e+02) | 6.46 ± 0.31 (B² 41.7 ± 4) | 6.24 ± 0.3 (B² 38.9 ± 3.7) | 6.75 ± 0.32 (B² 45.6 ± 4.3) | B² -260 ± 5.3e+02, B < 28.4 | 10.5 ± 39 (B² 111 ± 8.3e+02) | B² -313 ± 4.5e+02, B < 24.4 |
| E[λ_dn 7293] | 320 ± 0.53 | 48.8 ± 0.52 (B² 2.38e+03 ± 50) | 19.2 ± 3 (B² 370 ± 1.1e+02) | 3.73 ± 0.16 (B² 13.9 ± 1.2) | 3.6 ± 0.16 (B² 13 ± 1.1) | 3.9 ± 0.17 (B² 15.2 ± 1.3) | B² -50.2 ± 1.4e+02, B < 15.4 | 10.1 ± 15 (B² 101 ± 2.9e+02) | B² -80.2 ± 1.2e+02, B < 12.8 |
| E[λ_up−λ_dn 7293] | 32.9 ± 0.56 | 30.7 ± 0.51 (B² 943 ± 31) | 13.2 ± 3.1 (B² 174 ± 81) | 2.73 ± 0.16 (B² 7.46 ± 0.9) | 2.64 ± 0.16 (B² 6.96 ± 0.84) | 2.86 ± 0.17 (B² 8.16 ± 0.98) | B² -100 ± 1.6e+02, B < 14.9 | B² -61.5 ± 2.1e+02, B < 18.7 | B² -96.6 ± 1.4e+02, B < 13.3 |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 1.6, sample 31.6, solve 2795.1, face 3234.1, band 0.2

Upper and lower LMP at bus 7293 ($/MWh). Where shed or spill > 1e-06 MW the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP. Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 353 ± 1 | 320 ± 0.53 | 353 ± 1 | 32.9 ± 0.56 | 1802 | 0.0574 | 5740 | 17220 | 2 | 2 | 0 |
