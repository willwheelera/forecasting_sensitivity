# LMP sensitivity band, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (6.60 ms OPF time per sample, 7.53 ms incl. the 67 warm-start Network.solve calls of the dual-face LPs; plus 201 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 39 lines, growing per worker to at most 53; 2013 LP solves of which 13 re-solves (pilot 5.0 s, not counted); plus 67 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 367.4 km, per-zone beta 0.045-0.770, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh; shed 0 MW.
Sample median LMP: 7293 195.26 $/MWh, 7049 34.27 $/MWh.

Reference changes (results/ercot_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/texas2k_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.4885 | C | ercot_param_table/tracking.parquet ('b, zones pooled'), ercot_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.2039 | 0.169 | ercot_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1237 per pair; mean 0.02764 (dt = 0.276 linear, 0.267 / -0.289 exact) | scalar | ercot_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.2 | scalar | choice: nug in [0.3, 0.7] (not identified by the zone fit); equal-fit refits <case>_buscorr_frac/adopted.parquet |
| tail | 1/ν per zone | 0.06965 | -0.105 | ercot_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.04164 | 0.128 | ercot_shape_tracking ewma 365 (target ii) |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.1717 at theta0, slope 0.1 per unit t (analytic). Target: the sd of the mean over P = 28 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1237 × sqrt(0.0147 + 0.985 / 28) = 0.02764; linear dt = 0.276; exact shifts for +Δz_mean / -Δz_mean: t = 0.267 / -0.289 (largest reachable change +0.4369 as beta -> 1, -0.1717 as beta -> 0); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.7 / 0.3 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.80, spread 1.71, tail 1.46, skew 1.23, rho 0.50, nug 0.53, nug_up 0.55, nug_dn 0.51

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 443 ± 30 | B² -4.15e+03 ± 1.8e+04, B < 176 | 125 ± 1.5e+02 (B² 1.57e+04 ± 3.8e+04) | 40.9 ± 2.4e+02 (B² 1.67e+03 ± 2e+04) | 246 ± 1.2e+02 (B² 6.05e+04 ± 5.8e+04) | 20.8 ± 8.9 (B² 434 ± 3.7e+02) | 20.1 ± 8.6 (B² 405 ± 3.5e+02) | 21.8 ± 9.3 (B² 475 ± 4.1e+02) | B² -2.58e+05 ± 3.7e+05, B < 688 | B² -3.15e+05 ± 4.5e+05, B < 762 | B² -2.27e+05 ± 3.2e+05, B < 645 |
| E[λ7049] | 163 ± 16 | B² -1.36e+03 ± 5.1e+03, B < 94 | 79.8 ± 83 (B² 6.37e+03 ± 1.3e+04) | B² -2.2e+03 ± 4.3e+03, B < 80.6 | 132 ± 62 (B² 1.75e+04 ± 1.6e+04) | 15.1 ± 4.8 (B² 229 ± 1.5e+02) | 14.6 ± 4.6 (B² 213 ± 1.4e+02) | 15.8 ± 5 (B² 250 ± 1.6e+02) | B² -5.62e+04 ± 9.1e+04, B < 354 | B² -6.59e+04 ± 1.1e+05, B < 399 | B² -5.07e+04 ± 7.9e+04, B < 329 |
| P(λ7293>239.88) | 0.1 ± 0.0067 | 0.0221 ± 0.025 (B² 0.00049 ± 0.0011) | 0.0648 ± 0.033 (B² 0.00421 ± 0.0043) | B² -0.000602 ± 0.00049, B < 0.0196 | 0.031 ± 0.022 (B² 0.000961 ± 0.0013) | 0.00133 ± 0.0026 (B² 1.78e-06 ± 6.9e-06) | 0.00129 ± 0.0025 (B² 1.66e-06 ± 6.4e-06) | 0.0014 ± 0.0027 (B² 1.95e-06 ± 7.5e-06) | 0.0855 ± 0.16 (B² 0.00731 ± 0.027) | 0.0991 ± 0.17 (B² 0.00982 ± 0.034) | 0.0781 ± 0.15 (B² 0.00609 ± 0.023) |
| P(λ7049>39.41) | 0.1 ± 0.0067 | 0.0562 ± 0.018 (B² 0.00315 ± 0.002) | B² -0.00174 ± 0.0018, B < 0.0426 | 0.0208 ± 0.021 (B² 0.000434 ± 0.00087) | 0.0272 ± 0.025 (B² 0.000738 ± 0.0014) | 0.00473 ± 0.002 (B² 2.24e-05 ± 1.9e-05) | 0.00457 ± 0.0019 (B² 2.09e-05 ± 1.8e-05) | 0.00494 ± 0.0021 (B² 2.44e-05 ± 2.1e-05) | B² -0.00303 ± 0.019, B < 0.187 | B² -0.00608 ± 0.024, B < 0.203 | B² -0.00146 ± 0.017, B < 0.178 |
| P(shed) | 0.0335 ± 0.004 | B² -4.22e-05 ± 0.00032, B < 0.0245 | 0.0158 ± 0.024 (B² 0.00025 ± 0.00076) | B² -3.8e-05 ± 0.00033, B < 0.0248 | 0.0343 ± 0.016 (B² 0.00117 ± 0.0011) | 0.0035 ± 0.0012 (B² 1.22e-05 ± 8.6e-06) | 0.00338 ± 0.0012 (B² 1.14e-05 ± 8e-06) | 0.00365 ± 0.0013 (B² 1.34e-05 ± 9.4e-06) | B² -0.00399 ± 0.006, B < 0.0897 | B² -0.00478 ± 0.0074, B < 0.1 | B² -0.00355 ± 0.0053, B < 0.0838 |
| E[λ_up 7293] | 447 ± 30 | B² -4.47e+03 ± 1.8e+04, B < 176 | 129 ± 1.5e+02 (B² 1.67e+04 ± 3.9e+04) | 48.5 ± 2.1e+02 (B² 2.35e+03 ± 2e+04) | 252 ± 1.2e+02 (B² 6.35e+04 ± 6e+04) | 20.6 ± 9 (B² 424 ± 3.7e+02) | 19.9 ± 8.7 (B² 395 ± 3.4e+02) | 21.5 ± 9.4 (B² 463 ± 4e+02) | B² -2.59e+05 ± 3.7e+05, B < 689 | B² -3.17e+05 ± 4.5e+05, B < 763 | B² -2.28e+05 ± 3.2e+05, B < 646 |
| E[λ_dn 7293] | 363 ± 19 | B² -1.26e+03 ± 7.4e+03, B < 116 | 88.5 ± 1e+02 (B² 7.83e+03 ± 1.9e+04) | B² -1.43e+03 ± 7.1e+03, B < 113 | 169 ± 75 (B² 2.85e+04 ± 2.5e+04) | 16.4 ± 5.9 (B² 267 ± 1.9e+02) | 15.8 ± 5.7 (B² 249 ± 1.8e+02) | 17.1 ± 6.2 (B² 292 ± 2.1e+02) | B² -9.02e+04 ± 1.4e+05, B < 434 | B² -1.07e+05 ± 1.7e+05, B < 485 | B² -8.05e+04 ± 1.2e+05, B < 405 |
| E[λ_up−λ_dn 7293] | 83.8 ± 12 | B² -1.43e+03 ± 2.9e+03, B < 65.6 | 56.7 ± 54 (B² 3.21e+03 ± 6.1e+03) | 36.5 ± 50 (B² 1.33e+03 ± 3.6e+03) | 81.1 ± 49 (B² 6.57e+03 ± 7.9e+03) | 3.68 ± 4 (B² 13.5 ± 29) | 3.55 ± 3.9 (B² 12.6 ± 27) | 3.84 ± 4.2 (B² 14.8 ± 32) | B² -3.93e+04 ± 6.4e+04, B < 297 | B² -4.78e+04 ± 7.8e+04, B < 328 | B² -3.47e+04 ± 5.6e+04, B < 278 |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.4, sample 10.0, pilot 5.0, solve 13.2, face 20.2, band 0.0
Workers: 1. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks; 'pilot' the monitored-set seeding; wall-clock solve loop 35.3 s (incl. worker start-up and face LPs). The serial path resets to a cold basis every 1000 samples.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 7293 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 447 ± 30 | 363 ± 19 | 443 ± 30 | 83.8 ± 12 | 5070 | 0.0335 | 67 | 201 | 0 | 0 | 0 |
