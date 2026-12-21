# LMP sensitivity interval, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (9.57 ms OPF time per sample, 9.57 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 37 lines, growing per worker to at most 55; 2021 LP solves of which 21 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 4.5 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 201.1 km, per-zone beta 0.000-1.000, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh, 7337 60.03 $/MWh, 6320 34.94 $/MWh; shed 0 MW.
Sample median LMP: 7293 190.19 $/MWh, 7049 34.38 $/MWh, 7337 58.58 $/MWh, 6320 34.12 $/MWh.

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
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), (Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step 0.2656, on 100 common normals (seed [20261950, 13]) through the models at nug 0.2344 / 0.7656 (h = 0.2656, ell and beta interpolated in nug_grid.parquet); 200 extra OPF solves (2 s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise dominated in this many dimensions. The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2656, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.93]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.93 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.73, spread 1.81, tail 1.26, skew 1.73, rho 0.28, nug 0.67, nug_up 0.89, nug_dn 0.57

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 291 ± 15 | 68.9 ± 56 (B² 4.75e+03 ± 7.8e+03) | 198 ± 73 (B² 3.93e+04 ± 2.9e+04) | B² -5.15e+03 ± 6.8e+03, B < 91.9 | 172 ± 63 (B² 2.96e+04 ± 2.2e+04) | 16.3 ± 9.2 (B² 267 ± 3e+02) | 16.3 ± 9.2 (B² 266 ± 3e+02) | 17 ± 9.6 (B² 289 ± 3.3e+02) | B² -793 ± 2.4e+03, B < 62.9 | 1.78e+03 ± 8.2e+02 (B² 3.17e+06 ± 2.9e+06) | 920 ± 5.6e+02 (B² 8.46e+05 ± 1e+06) | 619 ± 3.4e+02 (B² 3.84e+05 ± 4.3e+05) |
| E[λ7049] | 101 ± 11 | 37.7 ± 50 (B² 1.42e+03 ± 3.7e+03) | 129 ± 53 (B² 1.67e+04 ± 1.4e+04) | B² -3.35e+03 ± 4e+03, B < 67.5 | 121 ± 49 (B² 1.46e+04 ± 1.2e+04) | 12 ± 6.9 (B² 144 ± 1.6e+02) | 12 ± 6.9 (B² 143 ± 1.6e+02) | 12.5 ± 7.2 (B² 156 ± 1.8e+02) | B² -293 ± 8.9e+02, B < 38.6 | 1.07e+03 ± 5.9e+02 (B² 1.15e+06 ± 1.3e+06) | 515 ± 4.2e+02 (B² 2.65e+05 ± 4.3e+05) | 356 ± 2.5e+02 (B² 1.27e+05 ± 1.8e+05) |
| E[λ7337] | 148 ± 14 | 46.1 ± 67 (B² 2.12e+03 ± 6.2e+03) | 174 ± 71 (B² 3.02e+04 ± 2.5e+04) | B² -5.57e+03 ± 6.7e+03, B < 88.1 | 162 ± 64 (B² 2.63e+04 ± 2.1e+04) | 17.5 ± 8.8 (B² 307 ± 3.1e+02) | 17.5 ± 8.8 (B² 306 ± 3.1e+02) | 18.2 ± 9.2 (B² 332 ± 3.4e+02) | B² -161 ± 1.9e+03, B < 60.5 | 1.54e+03 ± 8e+02 (B² 2.39e+06 ± 2.5e+06) | 798 ± 5.6e+02 (B² 6.36e+05 ± 8.9e+05) | 537 ± 3.4e+02 (B² 2.89e+05 ± 3.6e+05) |
| E[λ6320] | 128 ± 14 | 60.4 ± 51 (B² 3.64e+03 ± 6.2e+03) | 199 ± 72 (B² 3.95e+04 ± 2.9e+04) | B² -4.58e+03 ± 6.4e+03, B < 91 | 181 ± 63 (B² 3.27e+04 ± 2.3e+04) | 14.6 ± 8.9 (B² 214 ± 2.6e+02) | 14.6 ± 8.9 (B² 214 ± 2.6e+02) | 15.2 ± 9.3 (B² 232 ± 2.8e+02) | B² -1.81e+03 ± 2.8e+03, B < 61 | 1.78e+03 ± 7.8e+02 (B² 3.17e+06 ± 2.8e+06) | 915 ± 5.3e+02 (B² 8.36e+05 ± 9.7e+05) | 617 ± 3.2e+02 (B² 3.8e+05 ± 4e+05) |
| P(λ7293>235.42) | 0.0995 ± 0.0067 | 0.0462 ± 0.029 (B² 0.00213 ± 0.0027) | 0.0945 ± 0.037 (B² 0.00893 ± 0.0069) | 0.0475 ± 0.026 (B² 0.00225 ± 0.0025) | 0.0494 ± 0.019 (B² 0.00245 ± 0.0018) | 0.00463 ± 0.0048 (B² 2.15e-05 ± 4.5e-05) | 0.00463 ± 0.0048 (B² 2.14e-05 ± 4.5e-05) | 0.00482 ± 0.005 (B² 2.32e-05 ± 4.8e-05) | 0.067 ± 0.021 (B² 0.00449 ± 0.0028) | 0.899 ± 0.41 (B² 0.808 ± 0.75) | 0.54 ± 0.27 (B² 0.292 ± 0.29) | 0.344 ± 0.17 (B² 0.119 ± 0.12) |
| P(λ7049>38.29) | 0.0995 ± 0.0067 | 0.0482 ± 0.019 (B² 0.00232 ± 0.0019) | B² -0.00141 ± 0.0019, B < 0.0485 | B² -0.00057 ± 0.00096, B < 0.0367 | 0.0291 ± 0.033 (B² 0.000846 ± 0.0019) | B² -1.95e-05 ± 2.8e-05, B < 0.00603 | B² -1.95e-05 ± 2.8e-05, B < 0.00602 | B² -2.11e-05 ± 3e-05, B < 0.00627 | 0.0213 ± 0.014 (B² 0.000455 ± 0.00061) | B² -0.125 ± 0.19, B < 0.505 | B² -0.0553 ± 0.08, B < 0.325 | B² -0.0222 ± 0.031, B < 0.202 |
| P(λ7337>63.95) | 0.1 ± 0.0067 | 0.0448 ± 0.019 (B² 0.002 ± 0.0017) | B² -0.00137 ± 0.002, B < 0.0516 | B² -0.000355 ± 0.001, B < 0.0406 | 0.0469 ± 0.025 (B² 0.0022 ± 0.0023) | B² -1.07e-05 ± 2.4e-05, B < 0.00618 | B² -1.07e-05 ± 2.4e-05, B < 0.00617 | B² -1.16e-05 ± 2.6e-05, B < 0.00643 | B² -0.000202 ± 0.00029, B < 0.0192 | B² -0.105 ± 0.2, B < 0.539 | B² -0.0242 ± 0.083, B < 0.377 | B² -0.012 ± 0.033, B < 0.23 |
| P(λ6320>43.58) | 0.1 ± 0.0067 | 0.0735 ± 0.017 (B² 0.0054 ± 0.0025) | 0.0484 ± 0.034 (B² 0.00234 ± 0.0033) | B² -0.000424 ± 0.00097, B < 0.0389 | 0.0345 ± 0.025 (B² 0.00119 ± 0.0018) | 0.00151 ± 0.01 (B² 2.28e-06 ± 3.2e-05) | 0.00151 ± 0.01 (B² 2.27e-06 ± 3.2e-05) | 0.00157 ± 0.011 (B² 2.47e-06 ± 3.4e-05) | B² -0.000303 ± 0.00043, B < 0.0235 | B² -0.00517 ± 0.18, B < 0.603 | B² -0.0475 ± 0.08, B < 0.336 | B² -0.0149 ± 0.031, B < 0.217 |
| P(shed) | 0.02 ± 0.0031 | 0.0139 ± 0.011 (B² 0.000194 ± 0.00031) | 0.0408 ± 0.015 (B² 0.00166 ± 0.0013) | B² -0.000232 ± 0.0003, B < 0.0189 | 0.0359 ± 0.013 (B² 0.00129 ± 0.00096) | 0.00342 ± 0.0019 (B² 1.17e-05 ± 1.3e-05) | 0.00341 ± 0.0019 (B² 1.17e-05 ± 1.3e-05) | 0.00356 ± 0.002 (B² 1.27e-05 ± 1.4e-05) | B² -5.05e-05 ± 0.00011, B < 0.0128 | 0.367 ± 0.17 (B² 0.134 ± 0.13) | 0.188 ± 0.12 (B² 0.0353 ± 0.044) | 0.127 ± 0.072 (B² 0.0161 ± 0.018) |
| E[λ_up 7293] | 291 ± 15 | 68.9 ± 56 (B² 4.75e+03 ± 7.8e+03) | 198 ± 73 (B² 3.93e+04 ± 2.9e+04) | B² -5.15e+03 ± 6.8e+03, B < 91.9 | 172 ± 63 (B² 2.96e+04 ± 2.2e+04) | 16.3 ± 9.2 (B² 267 ± 3e+02) | 16.3 ± 9.2 (B² 266 ± 3e+02) | 17 ± 9.6 (B² 289 ± 3.3e+02) | B² -793 ± 2.4e+03, B < 62.9 | 1.78e+03 ± 8.2e+02 (B² 3.17e+06 ± 2.9e+06) | 920 ± 5.6e+02 (B² 8.46e+05 ± 1e+06) | 619 ± 3.4e+02 (B² 3.84e+05 ± 4.3e+05) |
| E[λ_dn 7293] | 291 ± 15 | 68.9 ± 56 (B² 4.75e+03 ± 7.8e+03) | 198 ± 73 (B² 3.93e+04 ± 2.9e+04) | B² -5.15e+03 ± 6.8e+03, B < 91.9 | 172 ± 63 (B² 2.96e+04 ± 2.2e+04) | 16.3 ± 9.2 (B² 267 ± 3e+02) | 16.3 ± 9.2 (B² 266 ± 3e+02) | 17 ± 9.6 (B² 289 ± 3.3e+02) | B² -793 ± 2.4e+03, B < 62.9 | 1.78e+03 ± 8.2e+02 (B² 3.17e+06 ± 2.9e+06) | 920 ± 5.6e+02 (B² 8.46e+05 ± 1e+06) | 619 ± 3.4e+02 (B² 3.84e+05 ± 4.3e+05) |
| E[λ_up−λ_dn 7293] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ7293−235.42)+] | 95.6 ± 15 | 66.2 ± 55 (B² 4.39e+03 ± 7.2e+03) | 193 ± 72 (B² 3.71e+04 ± 2.8e+04) | B² -5.23e+03 ± 6.7e+03, B < 90.1 | 169 ± 63 (B² 2.87e+04 ± 2.1e+04) | 16.4 ± 9.1 (B² 270 ± 3e+02) | 16.4 ± 9.1 (B² 269 ± 3e+02) | 17.1 ± 9.5 (B² 292 ± 3.2e+02) | B² -938 ± 2.3e+03, B < 61 | 1.73e+03 ± 8.2e+02 (B² 3e+06 ± 2.8e+06) | 888 ± 5.6e+02 (B² 7.89e+05 ± 9.9e+05) | 600 ± 3.4e+02 (B² 3.6e+05 ± 4.1e+05) |
| E[(λ7049−38.29)+] | 66.6 ± 11 | 36.4 ± 51 (B² 1.33e+03 ± 3.7e+03) | 129 ± 53 (B² 1.67e+04 ± 1.4e+04) | B² -3.34e+03 ± 3.9e+03, B < 67.5 | 121 ± 49 (B² 1.46e+04 ± 1.2e+04) | 12 ± 6.9 (B² 145 ± 1.7e+02) | 12 ± 6.9 (B² 145 ± 1.6e+02) | 12.5 ± 7.1 (B² 157 ± 1.8e+02) | B² -298 ± 8.9e+02, B < 38.5 | 1.07e+03 ± 5.9e+02 (B² 1.15e+06 ± 1.3e+06) | 515 ± 4.2e+02 (B² 2.65e+05 ± 4.3e+05) | 356 ± 2.5e+02 (B² 1.27e+05 ± 1.8e+05) |
| E[(λ7337−63.95)+] | 90.3 ± 14 | 45 ± 69 (B² 2.03e+03 ± 6.2e+03) | 174 ± 70 (B² 3.01e+04 ± 2.4e+04) | B² -5.62e+03 ± 6.6e+03, B < 87.6 | 161 ± 64 (B² 2.6e+04 ± 2.1e+04) | 17.2 ± 8.8 (B² 297 ± 3e+02) | 17.2 ± 8.8 (B² 296 ± 3e+02) | 17.9 ± 9.2 (B² 322 ± 3.3e+02) | B² -58.5 ± 1.9e+03, B < 61.3 | 1.55e+03 ± 8e+02 (B² 2.42e+06 ± 2.5e+06) | 802 ± 5.5e+02 (B² 6.43e+05 ± 8.9e+05) | 540 ± 3.4e+02 (B² 2.92e+05 ± 3.7e+05) |
| E[(λ6320−43.58)+] | 93.5 ± 14 | 58.6 ± 52 (B² 3.43e+03 ± 6.1e+03) | 198 ± 72 (B² 3.93e+04 ± 2.9e+04) | B² -4.56e+03 ± 6.4e+03, B < 90.8 | 180 ± 63 (B² 3.26e+04 ± 2.3e+04) | 14.7 ± 8.9 (B² 216 ± 2.6e+02) | 14.7 ± 8.9 (B² 215 ± 2.6e+02) | 15.3 ± 9.2 (B² 234 ± 2.8e+02) | B² -1.81e+03 ± 2.8e+03, B < 60.9 | 1.78e+03 ± 7.7e+02 (B² 3.17e+06 ± 2.8e+06) | 916 ± 5.3e+02 (B² 8.39e+05 ± 9.7e+05) | 617 ± 3.2e+02 (B² 3.81e+05 ± 4e+05) |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 5000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.5, sample 11.0, pilot 4.5, nug_pairs 2.2, solve 19.1, face 0.0, band 0.0, scan 106.4, nested 559.4
Nested stage: 1266 LP solves, of which 7 samples with more than 50 violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct). Scarcity pricing, unweighted inner samples: reserve price > 0 in 0, reserve shortfall in 0, line overload in 0.
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 27.8 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so the raw solver LMP saved in the sample files is not exactly reproducible there (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]); the capped price min(λ, VOLL) used by every statistic is the same for every optimal dual at a shedding bus.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Nested runs (true theta draws)

Outer law: tracker (--theta-law tracker; results/tracker_range/): bias centre theta0_b, bias range per zone Delta' (tracker error, sd units) = COAST 0.252, EAST 0.354, FWEST 0.595, NCENT 0.223, NORTH 0.541, SCENT 0.187, SOUTH 0.243, WEST 0.363 (replaces the scalar yearly Delta_b); log s, 1/nu, g centred at theta0 + (tracked fit - raw fit): log_s [0.011, 0.021, -0.015, 0.008, -0.036, -0.008, -0.007, -0.037]; inv_nu [-0.018, -0.008, 0.03, -0.009, 0.003, 0.031, 0.009, -0.006]; g [0.031, 0.003, 0.003, 0.003, -0.005, -0.01, -0.001, 0.016]; correlation, the other Deltas and L stay at their yearly values. The local B table above (delta.parquet) is at the yearly Deltas.

B = 16 parameter draws x samples per draw N = n0 + sum n_j of the shared design with nominal R_h = [12, 12, 20, 40] by stratum, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261950, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261950, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Same-zone errors drawn jointly (--corr-pairs log_s:inv_nu,bias:inv_nu) with r = {'log_s|inv_nu': -0.376, 'bias|inv_nu': 0.101} (cross-tracking corr.parquet, primary, target ii), marginals unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly (variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); single-group variants are unchanged. Correlated pairs are the default on both grids (--corr-pairs none gives independent draws). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se from the per-draw terms; T rows use v_jk of the jackknife in place of s2_b / R); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.93], not centred on nug0 = 0.5 (midpoint 0.47), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (1120 solves)

Stratified outer draws: the nested sd here has no se; the se of sigma_dist and the weighted mean are in the 'Stratified outer draws' table below.

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 291 ± 15 | 70.7 | 261 ± 72 | 247 – 525 | -138 – 720 | 48.6 | 70.7 |
| E[λ7049] | 101 ± 11 | 65.7 | 171 ± 55 | 66.9 – 290 | -181 – 383 | 33.5 | 46.2 |
| E[λ7337] | 148 ± 14 | 69.5 | 231 ± 72 | 94.3 – 375 | -232 – 527 | 41 | 64.2 |
| E[λ6320] | 128 ± 14 | 74.8 | 264 ± 72 | 86.1 – 354 | -306 – 563 | 42 | 56.9 |
| P(λ7293>235.42) | 0.0995 ± 0.0067 | 0.0478 | 0.142 ± 0.03 | 0.0148 – 0.222 | -0.135 – 0.334 | 0.00977 | 0.053 |
| P(λ7049>38.29) | 0.0995 ± 0.0067 | 0.0644 | 0.0402 ± 0.043 | 0.0414 – 0.288 | 0.0333 – 0.166 | 0.0561 | 0.0458 |
| P(λ7337>63.95) | 0.1 ± 0.0067 | 0.0455 | 0.0477 ± 0.038 | 0.0412 – 0.247 | 0.0216 – 0.178 | 0.0458 | 0.0454 |
| P(λ6320>43.58) | 0.1 ± 0.0067 | 0.0544 | 0.0906 ± 0.026 | 0.0222 – 0.245 | -0.0491 – 0.249 | 0.0197 | 0.0406 |
| P(shed) | 0.02 ± 0.0031 | 0.0151 | 0.0536 ± 0.015 | 0.00817 – 0.0681 | -0.0682 – 0.108 | 0.0106 | 0.0146 |
| E[λ_up 7293] | 291 ± 15 | 70.7 | 261 ± 72 | 247 – 525 | -138 – 720 | 48.6 | 70.7 |
| E[λ_dn 7293] | 291 ± 15 | 70.7 | 261 ± 72 | 247 – 525 | -138 – 720 | 48.6 | 70.7 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | 0 | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ7293−235.42)+] | 95.6 ± 15 | 71.4 | 254 ± 72 | 42.4 – 325 | -321 – 513 | 51.7 | 69.4 |
| E[(λ7049−38.29)+] | 66.6 ± 11 | 65.4 | 171 ± 55 | 34.2 – 255 | -214 – 347 | 33.4 | 46.1 |
| E[(λ7337−63.95)+] | 90.3 ± 14 | 68.7 | 230 ± 72 | 43.5 – 316 | -288 – 468 | 41.8 | 63.9 |
| E[(λ6320−43.58)+] | 93.5 ± 14 | 74.2 | 263 ± 72 | 53.3 – 317 | -339 – 526 | 41.8 | 56.7 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = [6, 6, 10, 20] from p_thetab (round(alpha R_h), alpha = 0.5, R_h = [12, 12, 20, 40] by stratum) shared by every test bus, and n_j = [[6, 6, 6, 6], [6, 6, 6, 6], [10, 10, 10, 10], [20, 20, 20, 20]] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = [30, 30, 50, 100] samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 14712 scan + 8000 pilot solves, 106 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 49, scan 2820, pilot 2000 (714 hits); test bus 1: K 51, scan 3652, pilot 2000 (609 hits); test bus 2: K 51, scan 3756, pilot 2000 (583 hits); test bus 3: K 49, scan 3236, pilot 2000 (667 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.537 (0.354) | 3.92 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ7293>235.42): 1.92 / 7.08 (P_b = 0 in 0 draws); λ7049>38.29): 6.67 / 16.4 (P_b = 0 in 0 draws); λ7337>63.95): 6.21 / 14.3 (P_b = 0 in 0 draws); λ6320>43.58): 5.16 / 16.5 (P_b = 0 in 0 draws) |


## Stratified outer draws

Design from the plain run results/texas2k_nested/mixbus_T_B2000_ml (2000 draws, latent draws rebuilt by plain_latent and checked against its params): u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized E[λ7293], E[λ7049], E[λ7337], E[λ6320], P(shed), T(λ7293>235.42), T(λ7049>38.53), T(λ7337>65.05), T(λ6320>44.24) on the five params, mapped to the latent by outer_is.latent_gradient); squared weights of u by group bias 0.773, spread 0.172, tail 0.004, skew 0.030, rho 0.020. 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), z drawn by outer_strata.stratified_z (seed [20261950, 31, v], interleaved), inner seeds [20261950, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over E[λ7293], E[λ7049], E[λ7337], E[λ6320], P(shed) of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = [2, 2, 4, 8], R_h = [12, 12, 20, 40] nominal (1120 solves). Weights W_h / n_h; se by bootstrap within strata (1000, seed [20261950, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.

| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |
|---|---|---|---|---|
| E[λ7293] | 16 | 339 ± 12 | 70.7 ± 31 | 525 ± 75 |
| E[λ7049] | 16 | 134 ± 11 | 65.7 ± 26 | 290 ± 83 |
| E[λ7337] | 16 | 189 ± 13 | 69.5 ± 32 | 375 ± 84 |
| E[λ6320] | 16 | 170 ± 13 | 74.8 ± 24 | 354 ± 73 |
| P(λ7293>235.42) | 16 | 0.109 ± 0.02 | 0.0478 ± 0.014 | 0.222 ± 0.016 |
| P(λ7049>38.29) | 16 | 0.156 ± 0.021 | 0.0644 ± 0.018 | 0.288 ± 0.026 |
| P(λ7337>63.95) | 16 | 0.146 ± 0.016 | 0.0455 ± 0.02 | 0.247 ± 0.014 |
| P(λ6320>43.58) | 16 | 0.12 ± 0.011 | 0.0544 ± 0.011 | 0.245 ± 0.017 |
| P(shed) | 16 | 0.0306 ± 0.0027 | 0.0151 ± 0.006 | 0.0681 ± 0.016 |
| E[λ_up 7293] | 16 | 339 ± 13 | 70.7 ± 31 | 525 ± 77 |
| E[λ_dn 7293] | 16 | 339 ± 12 | 70.7 ± 32 | 525 ± 76 |
| E[λ_up−λ_dn 7293] | 16 | 0 ± 0 | 0 ± 0 | 0 ± 0 |
| E[(λ7293−235.42)+] | 16 | 147 ± 13 | 71.4 ± 29 | 325 ± 77 |
| E[(λ7049−38.29)+] | 16 | 100 ± 11 | 65.4 ± 26 | 255 ± 81 |
| E[(λ7337−63.95)+] | 16 | 132 ± 13 | 68.7 ± 31 | 316 ± 84 |
| E[(λ6320−43.58)+] | 16 | 135 ± 12 | 74.2 ± 23 | 317 ± 73 |
| T(λ7293>235.42) | 16 | 2.03e+03 ± 4e+02 | 898 ± 4.4e+02 | 4.95e+03 ± 5.8e+02 |
| T(λ7049>38.29) | 16 | 734 ± 1.1e+02 | 286 ± 1.5e+02 | 1.74e+03 ± 2.9e+02 |
| T(λ7337>63.95) | 16 | 1.02e+03 ± 1.4e+02 | 370 ± 2.3e+02 | 2.4e+03 ± 4.1e+02 |
| T(λ6320>43.58) | 16 | 1.09e+03 ± 1.3e+02 | 0 ± 0 | 2.32e+03 ± 2.2e+02 |
