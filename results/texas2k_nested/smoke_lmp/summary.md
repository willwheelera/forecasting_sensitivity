# LMP sensitivity band, texas2k (ercot fits, raw ISO forecast errors)

Family gauss; theta0 run: n = 300 samples, 300 OPF solves (one direct Network.solve each, 20.1 ms mean; plus 60 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 367.4 km, per-zone beta 0.045-0.770, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 282.36 $/MWh, 7049 35.22 $/MWh; shed 0 MW.
Sample median LMP: 7293 275.51 $/MWh, 7049 34.36 $/MWh.

Reference changes (results/ercot_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/texas2k_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.4885 | C | ercot_param_table/tracking.parquet ('b, zones pooled'), ercot_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.2039 | 0.169 | ercot_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1237 per pair; mean 0.02764 (dt = 0.276 linear, 0.267 / -0.289 exact) | scalar | ercot_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.2 | scalar | choice: nug in [0.3, 0.7] (not identified by the zone fit); equal-fit refits <case>_buscorr_frac/adopted.parquet |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.1717 at theta0, slope 0.1 per unit t (analytic). Target: the sd of the mean over P = 28 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1237 × sqrt(0.0147 + 0.985 / 28) = 0.02764; linear dt = 0.276; exact shifts for +Δz_mean / -Δz_mean: t = 0.267 / -0.289 (largest reachable change +0.4369 as beta -> 1, -0.1717 as beta -> 0); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.7 / 0.3 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 2.53, spread 1.35, rho 0.82, nug 0.37, nug_up 0.37, nug_dn 0.37

| statistic | Q0 ± se | B bias ± se | B spread ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 356 ± 18 | 83.3 ± 20 (B² 6.94e+03 ± 3.3e+03) | B² -1.05e+04 ± 1.7e+04, B < 152 | 1.95 ± 8.3 (B² 3.79 ± 32) | 1.88 ± 8 (B² 3.53 ± 30) | 2.04 ± 8.7 (B² 4.14 ± 35) | B² -8.36e+04 ± 1.2e+05, B < 400 | B² -1.08e+05 ± 1.5e+05, B < 447 | B² -7.04e+04 ± 1e+05, B < 372 |
| E[λ7049] | 68.3 ± 8.7 | 35.7 ± 11 (B² 1.28e+03 ± 8e+02) | 26.6 ± 98 (B² 707 ± 5.2e+03) | 1.15 ± 2.5 (B² 1.33 ± 5.7) | 1.11 ± 2.4 (B² 1.24 ± 5.3) | 1.2 ± 2.6 (B² 1.45 ± 6.2) | B² -1.34e+04 ± 2.6e+04, B < 196 | B² -1.88e+04 ± 3.3e+04, B < 216 | B² -1.06e+04 ± 2.2e+04, B < 184 |
| P(λ7293>333.36) | 0.1 ± 0.017 | 0.0838 ± 0.016 (B² 0.00702 ± 0.0026) | B² -0.0123 ± 0.022, B < 0.179 | B² -1.99e-05 ± 3.1e-05, B < 0.00648 | B² -1.86e-05 ± 2.9e-05, B < 0.00626 | B² -2.17e-05 ± 3.4e-05, B < 0.00678 | B² -0.0945 ± 0.18, B < 0.522 | B² -0.108 ± 0.23, B < 0.6 | B² -0.0862 ± 0.16, B < 0.477 |
| P(λ7049>41.40) | 0.1 ± 0.017 | 0.0863 ± 0.016 (B² 0.00745 ± 0.0027) | B² -0.0203 ± 0.02, B < 0.142 | B² -1.26e-05 ± 3e-05, B < 0.00696 | B² -1.18e-05 ± 2.8e-05, B < 0.00672 | B² -1.38e-05 ± 3.3e-05, B < 0.00727 | B² -0.0903 ± 0.16, B < 0.479 | B² -0.124 ± 0.2, B < 0.534 | B² -0.0723 ± 0.14, B < 0.448 |
| P(shed) | 0.0667 ± 0.014 | 0.0657 ± 0.016 (B² 0.00431 ± 0.0021) | B² -0.0018 ± 0.013, B < 0.153 | B² -1.31e-05 ± 2.1e-05, B < 0.00536 | B² -1.22e-05 ± 1.9e-05, B < 0.00517 | B² -1.43e-05 ± 2.3e-05, B < 0.0056 | B² -0.0328 ± 0.092, B < 0.389 | B² -0.0324 ± 0.12, B < 0.451 | B² -0.032 ± 0.079, B < 0.354 |
| E[λ_up 7293] | 356 ± 18 | 83.3 ± 20 (B² 6.94e+03 ± 3.3e+03) | B² -1.05e+04 ± 1.7e+04, B < 152 | 1.95 ± 8.3 (B² 3.79 ± 32) | 1.88 ± 8 (B² 3.53 ± 30) | 2.04 ± 8.7 (B² 4.14 ± 35) | B² -8.36e+04 ± 1.2e+05, B < 400 | B² -1.08e+05 ± 1.5e+05, B < 447 | B² -7.04e+04 ± 1e+05, B < 372 |
| E[λ_dn 7293] | 325 ± 10 | 52.7 ± 11 (B² 2.78e+03 ± 1.2e+03) | B² -2.44e+03 ± 6.5e+03, B < 103 | 0.488 ± 8.4 (B² 0.238 ± 8.2) | 0.471 ± 8.1 (B² 0.222 ± 7.6) | 0.51 ± 8.8 (B² 0.26 ± 8.9) | B² -2.22e+04 ± 4.9e+04, B < 276 | B² -2.45e+04 ± 6.3e+04, B < 318 | B² -2.05e+04 ± 4.2e+04, B < 252 |
| E[λ_up−λ_dn 7293] | 31.5 ± 9.6 | 31 ± 11 (B² 959 ± 7e+02) | 20.1 ± 1.1e+02 (B² 405 ± 4.4e+03) | B² -0.556 ± 9, B < 4.17 | B² -0.518 ± 8.4, B < 4.02 | B² -0.607 ± 9.8, B < 4.36 | 90 ± 2e+02 (B² 8.1e+03 ± 3.5e+04) | 84.7 ± 2.4e+02 (B² 7.18e+03 ± 4.1e+04) | 91.6 ± 1.7e+02 (B² 8.39e+03 ± 3.2e+04) |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 1.7, sample 0.1, solve 6.0, face 6.4, band 0.0

Upper and lower LMP at bus 7293 ($/MWh). Where shed or spill > 1e-06 MW the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP. Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 356 ± 18 | 325 ± 10 | 356 ± 18 | 31.5 ± 9.6 | 1786 | 0.0667 | 20 | 60 | 0 | 0 | 0 |
