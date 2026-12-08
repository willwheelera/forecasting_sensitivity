# LMP sensitivity interval, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (5.94 ms OPF time per sample, 6.95 ms incl. the 32 warm-start Network.solve calls of the dual-face LPs; plus 96 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 26 lines, growing per worker to at most 33; 2011 LP solves of which 11 re-solves (pilot 7.4 s, not counted); plus 32 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 201.1 km, per-zone beta 0.000-1.000, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh; shed 0 MW.
Sample median LMP: 7293 189.90 $/MWh, 7049 34.35 $/MWh.

Reference changes (results/ercot_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/texas2k_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.4885 | C | ercot_param_table/tracking.parquet ('b, zones pooled'), ercot_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.2039 | 0.169 | ercot_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1237 per pair; mean 0.02764 (dt = 0.610 linear, 0.609 / -0.634 exact) | scalar | ercot_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.2656 | scalar | nug uniform on [0.01, 0.93] (summer 16-19 zone fit: chi2/dof-scaled dchi2 <= 1 range; pooled fit: a choice), Delta = its sd (hi - lo) / sqrt(12); equal-fit refits <case>_buscorr_frac/adopted.parquet |
| tail | 1/ν per zone | 0.06965 | -0.105 | ercot_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.04164 | 0.128 | ercot_shape_tracking ewma 365 (target ii) |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.1163 at theta0, slope 0.0453 per unit t (analytic). Target: the sd of the mean over P = 28 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1237 × sqrt(0.0147 + 0.985 / 28) = 0.02764; linear dt = 0.610; exact shifts for +Δz_mean / -Δz_mean: t = 0.609 / -0.634 (largest reachable change +0.1232 as beta -> 1, -0.1150 as beta -> 0); columns rho_up / rho_dn are the interval with these exact (secant) steps in place of the linear one, on the same scores.
The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2656, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.93]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.93 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.68, spread 1.81, tail 1.26, skew 1.61, rho 0.28, nug 0.64, nug_up 0.84, nug_dn 0.54

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 310 ± 21 | 120 ± 83 (B² 1.45e+04 ± 2e+04) | 220 ± 1.2e+02 (B² 4.84e+04 ± 5.1e+04) | B² -9.74e+03 ± 1.3e+04, B < 131 | 173 ± 98 (B² 3e+04 ± 3.4e+04) | 20.1 ± 13 (B² 403 ± 5.1e+02) | 20 ± 13 (B² 402 ± 5.1e+02) | 20.9 ± 13 (B² 436 ± 5.6e+02) | 544 ± 5.7e+02 (B² 2.96e+05 ± 6.2e+05) | 1.77e+03 ± 1.3e+03 (B² 3.13e+06 ± 4.7e+06) | 744 ± 9.6e+02 (B² 5.54e+05 ± 1.4e+06) |
| E[λ7049] | 88.7 ± 9.7 | 48.1 ± 36 (B² 2.32e+03 ± 3.5e+03) | 110 ± 51 (B² 1.2e+04 ± 1.1e+04) | B² -2.67e+03 ± 3.6e+03, B < 67.2 | 92.5 ± 48 (B² 8.55e+03 ± 8.9e+03) | 8.87 ± 6.5 (B² 78.7 ± 1.2e+02) | 8.86 ± 6.5 (B² 78.5 ± 1.2e+02) | 9.23 ± 6.8 (B² 85.2 ± 1.2e+02) | 226 ± 2.5e+02 (B² 5.12e+04 ± 1.1e+05) | 780 ± 5.6e+02 (B² 6.08e+05 ± 8.7e+05) | 296 ± 4.4e+02 (B² 8.78e+04 ± 2.6e+05) |
| E[λ7337] | 141 ± 15 | 57.2 ± 55 (B² 3.28e+03 ± 6.3e+03) | 159 ± 79 (B² 2.52e+04 ± 2.5e+04) | B² -5.83e+03 ± 8.9e+03, B < 110 | 145 ± 79 (B² 2.1e+04 ± 2.3e+04) | 15.1 ± 9.6 (B² 228 ± 2.9e+02) | 15.1 ± 9.5 (B² 227 ± 2.9e+02) | 15.7 ± 9.9 (B² 247 ± 3.1e+02) | 360 ± 3.8e+02 (B² 1.29e+05 ± 2.7e+05) | 1.17e+03 ± 8.5e+02 (B² 1.36e+06 ± 2e+06) | 496 ± 6.5e+02 (B² 2.46e+05 ± 6.4e+05) |
| E[λ6320] | 116 ± 14 | 71.3 ± 54 (B² 5.08e+03 ± 7.8e+03) | 180 ± 77 (B² 3.24e+04 ± 2.8e+04) | B² -4.24e+03 ± 6.7e+03, B < 95.5 | 149 ± 69 (B² 2.21e+04 ± 2.1e+04) | 15.1 ± 8.8 (B² 228 ± 2.7e+02) | 15.1 ± 8.8 (B² 227 ± 2.6e+02) | 15.7 ± 9.1 (B² 247 ± 2.9e+02) | 485 ± 3.4e+02 (B² 2.35e+05 ± 3.3e+05) | 1.47e+03 ± 8e+02 (B² 2.16e+06 ± 2.4e+06) | 699 ± 5.6e+02 (B² 4.89e+05 ± 7.9e+05) |
| P(λ7293>235.01) | 0.1 ± 0.0067 | 0.0537 ± 0.025 (B² 0.00288 ± 0.0027) | 0.105 ± 0.035 (B² 0.011 ± 0.0073) | 0.0325 ± 0.022 (B² 0.00106 ± 0.0014) | 0.0407 ± 0.018 (B² 0.00166 ± 0.0014) | 0.00224 ± 0.0067 (B² 5.03e-06 ± 3e-05) | 0.00224 ± 0.0067 (B² 5.02e-06 ± 3e-05) | 0.00233 ± 0.007 (B² 5.45e-06 ± 3.3e-05) | 0.326 ± 0.17 (B² 0.106 ± 0.11) | 0.862 ± 0.41 (B² 0.743 ± 0.71) | 0.509 ± 0.27 (B² 0.26 ± 0.27) |
| P(λ7049>37.52) | 0.1 ± 0.0067 | 0.0569 ± 0.019 (B² 0.00324 ± 0.0021) | 0.0274 ± 0.053 (B² 0.000749 ± 0.0029) | B² -0.000373 ± 0.00071, B < 0.0324 | 0.0527 ± 0.027 (B² 0.00278 ± 0.0029) | B² -1.77e-05 ± 2.8e-05, B < 0.00619 | B² -1.76e-05 ± 2.8e-05, B < 0.00618 | B² -1.91e-05 ± 3e-05, B < 0.00644 | B² -0.0137 ± 0.034, B < 0.233 | B² -0.0167 ± 0.21, B < 0.633 | B² -0.0432 ± 0.086, B < 0.359 |
| P(λ7337>63.22) | 0.1 ± 0.0067 | 0.0496 ± 0.017 (B² 0.00246 ± 0.0017) | B² -0.00136 ± 0.0022, B < 0.0542 | B² -9.65e-05 ± 0.00087, B < 0.0405 | 0.05 ± 0.025 (B² 0.0025 ± 0.0025) | B² -1.76e-05 ± 2.5e-05, B < 0.00573 | B² -1.76e-05 ± 2.5e-05, B < 0.00572 | B² -1.91e-05 ± 2.7e-05, B < 0.00596 | B² -0.0155 ± 0.035, B < 0.232 | B² -0.131 ± 0.21, B < 0.546 | B² -0.0316 ± 0.088, B < 0.38 |
| P(λ6320>41.21) | 0.1 ± 0.0067 | 0.0868 ± 0.017 (B² 0.00754 ± 0.0029) | 0.0448 ± 0.04 (B² 0.00201 ± 0.0036) | B² -0.000223 ± 0.00068, B < 0.0338 | 0.0251 ± 0.031 (B² 0.000631 ± 0.0016) | B² -7.13e-06 ± 2.9e-05, B < 0.00712 | B² -7.11e-06 ± 2.9e-05, B < 0.00711 | B² -7.72e-06 ± 3.1e-05, B < 0.00741 | B² -0.0171 ± 0.032, B < 0.218 | B² -0.0173 ± 0.2, B < 0.611 | B² -0.0523 ± 0.083, B < 0.337 |
| P(shed) | 0.016 ± 0.0028 | 0.0151 ± 0.012 (B² 0.000227 ± 0.00036) | 0.033 ± 0.015 (B² 0.00109 ± 0.001) | B² -0.00021 ± 0.00027, B < 0.0184 | 0.0258 ± 0.013 (B² 0.000665 ± 0.00068) | 0.00272 ± 0.0018 (B² 7.4e-06 ± 9.9e-06) | 0.00272 ± 0.0018 (B² 7.38e-06 ± 9.8e-06) | 0.00283 ± 0.0019 (B² 8.01e-06 ± 1.1e-05) | 0.0846 ± 0.072 (B² 0.00715 ± 0.012) | 0.269 ± 0.17 (B² 0.0722 ± 0.09) | 0.118 ± 0.12 (B² 0.0139 ± 0.029) |
| E[λ_up 7293] | 325 ± 23 | 116 ± 93 (B² 1.34e+04 ± 2.1e+04) | 265 ± 1.3e+02 (B² 7.04e+04 ± 6.8e+04) | B² -1.15e+04 ± 1.9e+04, B < 163 | 221 ± 1.1e+02 (B² 4.87e+04 ± 5e+04) | 21.6 ± 14 (B² 468 ± 6e+02) | 21.6 ± 14 (B² 467 ± 6e+02) | 22.5 ± 15 (B² 507 ± 6.5e+02) | 763 ± 6.1e+02 (B² 5.83e+05 ± 9.3e+05) | 2.28e+03 ± 1.4e+03 (B² 5.19e+06 ± 6.5e+06) | 1.11e+03 ± 1e+03 (B² 1.23e+06 ± 2.2e+06) |
| E[λ_dn 7293] | 274 ± 14 | 79.1 ± 58 (B² 6.25e+03 ± 9.1e+03) | 166 ± 72 (B² 2.77e+04 ± 2.4e+04) | B² -4.9e+03 ± 6.3e+03, B < 88.1 | 128 ± 62 (B² 1.63e+04 ± 1.6e+04) | 13.8 ± 8.7 (B² 189 ± 2.4e+02) | 13.7 ± 8.7 (B² 189 ± 2.4e+02) | 14.3 ± 9 (B² 205 ± 2.6e+02) | 442 ± 3.4e+02 (B² 1.95e+05 ± 3e+05) | 1.37e+03 ± 8e+02 (B² 1.89e+06 ± 2.2e+06) | 625 ± 5.7e+02 (B² 3.91e+05 ± 7.1e+05) |
| E[λ_up−λ_dn 7293] | 50.4 ± 9.8 | 42.3 ± 35 (B² 1.79e+03 ± 3e+03) | 97.9 ± 59 (B² 9.58e+03 ± 1.2e+04) | B² -741 ± 3.7e+03, B < 82.1 | 94.9 ± 52 (B² 9.01e+03 ± 9.8e+03) | 7.62 ± 5.8 (B² 58.1 ± 89) | 7.61 ± 5.8 (B² 57.9 ± 89) | 7.93 ± 6.1 (B² 62.9 ± 96) | 315 ± 2.8e+02 (B² 9.93e+04 ± 1.8e+05) | 888 ± 6.6e+02 (B² 7.88e+05 ± 1.2e+06) | 473 ± 4.6e+02 (B² 2.24e+05 ± 4.3e+05) |
| E[(λ7293−235.01)+] | 114 ± 20 | 119 ± 82 (B² 1.41e+04 ± 1.9e+04) | 215 ± 1.2e+02 (B² 4.61e+04 ± 5e+04) | B² -9.61e+03 ± 1.3e+04, B < 131 | 171 ± 98 (B² 2.94e+04 ± 3.4e+04) | 20.1 ± 13 (B² 404 ± 5.1e+02) | 20.1 ± 13 (B² 403 ± 5.1e+02) | 20.9 ± 13 (B² 438 ± 5.5e+02) | 525 ± 5.7e+02 (B² 2.75e+05 ± 6e+05) | 1.72e+03 ± 1.3e+03 (B² 2.97e+06 ± 4.5e+06) | 712 ± 9.7e+02 (B² 5.07e+05 ± 1.4e+06) |
| E[(λ7049−37.52)+] | 54.3 ± 9.7 | 47.1 ± 36 (B² 2.22e+03 ± 3.4e+03) | 110 ± 51 (B² 1.2e+04 ± 1.1e+04) | B² -2.67e+03 ± 3.6e+03, B < 67.2 | 92.3 ± 48 (B² 8.52e+03 ± 8.9e+03) | 8.93 ± 6.5 (B² 79.7 ± 1.2e+02) | 8.92 ± 6.5 (B² 79.5 ± 1.2e+02) | 9.29 ± 6.8 (B² 86.3 ± 1.3e+02) | 227 ± 2.5e+02 (B² 5.13e+04 ± 1.1e+05) | 780 ± 5.6e+02 (B² 6.08e+05 ± 8.7e+05) | 297 ± 4.4e+02 (B² 8.8e+04 ± 2.6e+05) |
| E[(λ7337−63.22)+] | 83.8 ± 15 | 56 ± 56 (B² 3.13e+03 ± 6.3e+03) | 158 ± 79 (B² 2.49e+04 ± 2.5e+04) | B² -5.78e+03 ± 8.9e+03, B < 110 | 144 ± 79 (B² 2.07e+04 ± 2.3e+04) | 14.9 ± 9.6 (B² 223 ± 2.9e+02) | 14.9 ± 9.5 (B² 222 ± 2.8e+02) | 15.5 ± 9.9 (B² 241 ± 3.1e+02) | 361 ± 3.8e+02 (B² 1.3e+05 ± 2.7e+05) | 1.17e+03 ± 8.5e+02 (B² 1.37e+06 ± 2e+06) | 498 ± 6.5e+02 (B² 2.48e+05 ± 6.4e+05) |
| E[(λ6320−41.21)+] | 81.2 ± 14 | 69.9 ± 55 (B² 4.88e+03 ± 7.6e+03) | 180 ± 77 (B² 3.23e+04 ± 2.8e+04) | B² -4.22e+03 ± 6.7e+03, B < 95.4 | 148 ± 69 (B² 2.2e+04 ± 2e+04) | 15.2 ± 8.8 (B² 230 ± 2.7e+02) | 15.1 ± 8.8 (B² 229 ± 2.7e+02) | 15.8 ± 9.1 (B² 249 ± 2.9e+02) | 485 ± 3.4e+02 (B² 2.35e+05 ± 3.3e+05) | 1.47e+03 ± 8e+02 (B² 2.16e+06 ± 2.3e+06) | 700 ± 5.6e+02 (B² 4.9e+05 ± 7.9e+05) |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.4, sample 9.5, pilot 7.4, solve 11.9, face 10.6, band 0.0, scan 1099.3, nested 1284.1
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 26.9 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 7293 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 325 ± 23 | 274 ± 14 | 310 ± 21 | 50.4 ± 9.8 | 5068 | 0.016 | 32 | 96 | 0 | 0 | 0 |

## Nested runs (true theta draws)

B = 5 parameter draws x R = 100 samples, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261950, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261950, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Groups drawn independently (--corr-pairs none or the case default). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.93], not centred on nug0 = 0.5 (midpoint 0.47), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (1250 solves)

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 310 ± 21 | 657 ± 1.3e+02 | 616 ± 5.1e+02 | 207 – 1.55e+03 | -703 – 1.32e+03 | 383 | 86.9 |
| E[λ7049] | 88.7 ± 9.7 | 383 ± 88 | 267 ± 2.1e+02 | 37 – 820 | -351 – 529 | 224 | 45.6 |
| E[λ7337] | 141 ± 15 | 514 ± 1.1e+02 | 416 ± 3.3e+02 | 62.1 – 1.11e+03 | -543 – 826 | 294 | 64.4 |
| E[λ6320] | 116 ± 14 | 504 ± 1.3e+02 | 539 ± 3.1e+02 | 39.8 – 1.07e+03 | -771 – 1e+03 | 275 | 58.1 |
| P(λ7293>235.01) | 0.1 ± 0.0067 | 0.169 ± 0.035 | 0.35 ± 0.16 | 0.0273 – 0.414 | -0.476 – 0.676 | 0.111 | 0.0275 |
| P(λ7049>37.52) | 0.1 ± 0.0067 | 0.24 ± 0.038 | nan | 0.0208 – 0.52 | n/a | 0.125 | 0.0217 |
| P(λ7337>63.22) | 0.1 ± 0.0067 | 0.193 ± 0.045 | nan | 0.0191 – 0.429 | n/a | 0.0747 | 0.0194 |
| P(λ6320>41.21) | 0.1 ± 0.0067 | 0.254 ± 0.082 | nan | 0.0201 – 0.545 | n/a | 0.0931 | 0.0191 |
| P(shed) | 0.016 ± 0.0028 | 0.1 ± 0.017 | 0.0945 ± 0.065 | 0.00144 – 0.203 | -0.139 – 0.171 | 0.0601 | 0.0124 |
| E[λ_up 7293] | 325 ± 23 | 660 ± 1.3e+02 | 839 ± 5.6e+02 | 207 – 1.55e+03 | -1.06e+03 – 1.71e+03 | 372 | 87.5 |
| E[λ_dn 7293] | 274 ± 14 | 470 ± 1e+02 | 490 ± 3.1e+02 | 203 – 1.16e+03 | -532 – 1.08e+03 | 271 | 57.2 |
| E[λ_up−λ_dn 7293] | 50.4 ± 9.8 | 192 ± 28 | 345 ± 2.6e+02 | 3.34 – 389 | -517 – 618 | 101 | 35.3 |
| E[(λ7293−235.01)+] | 114 ± 20 | 654 ± 1.3e+02 | 596 ± 5.1e+02 | 11.5 – 1.34e+03 | -867 – 1.09e+03 | 382 | 86.3 |
| E[(λ7049−37.52)+] | 54.3 ± 9.7 | 382 ± 88 | 267 ± 2.1e+02 | 4.28 – 784 | -385 – 494 | 224 | 45.6 |
| E[(λ7337−63.22)+] | 83.8 ± 15 | 515 ± 1.1e+02 | 417 ± 3.3e+02 | 6.68 – 1.06e+03 | -602 – 769 | 296 | 64.3 |
| E[(λ6320−41.21)+] | 81.2 ± 14 | 502 ± 1.3e+02 | 539 ± 3.1e+02 | 7.18 – 1.04e+03 | -805 – 968 | 275 | 58 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = 50 from p_thetab (round(alpha R), alpha = 0.5, R = 100) shared by every test bus, and n_j = [50, 50, 50, 50] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = 250 samples with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 18068 scan + 8000 pilot solves, 1099 s): test bus 0: K 40, scan 3758, pilot 2000 (674 hits); test bus 1: K 41, scan 4858, pilot 2000 (619 hits); test bus 2: K 41, scan 4946, pilot 2000 (578 hits); test bus 3: K 40, scan 4506, pilot 2000 (640 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.585 (0.351) | 4.23 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ7293>235.01): 8.04 / 25.9 (P_b = 0 in 0 draws); λ7049>37.52): 24.4 / 46.6 (P_b = 0 in 0 draws); λ7337>63.22): 22.7 / 45.5 (P_b = 0 in 0 draws); λ6320>41.21): 26.2 / 35.4 (P_b = 0 in 0 draws) |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ7293>235.01) | 1.38e+03 | 1.4e+03 ± 2.1e+02 | 458 | 3.47e+03 | 1.82e+03 | 296 | 0 | 0 of 5 |
| T(λ7049>37.52) | 581 | 606 ± 1.2e+02 | 191 | 1.53e+03 | 772 | 114 | 0 | 0 of 5 |
| T(λ7337>63.22) | 902 | 1.07e+03 ± 1.2e+02 | 363 | 2.53e+03 | 1.33e+03 | 192 | 0 | 0 of 5 |
| T(λ6320>41.21) | 853 | 936 ± 1.7e+02 | 384 | 2.39e+03 | 1.2e+03 | 167 | 0 | 0 of 5 |

