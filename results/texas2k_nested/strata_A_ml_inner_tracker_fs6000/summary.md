# LMP sensitivity interval, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 100000 samples (13.35 ms OPF time per sample, 13.35 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 35 lines, growing per worker to at most 104; 100685 LP solves of which 684 re-solves and 1 samples with more than 50 violated lines solved directly on the full network (pilot 4.8 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 201.1 km, per-zone beta 0.000-1.000, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh, 7337 60.03 $/MWh, 6320 34.94 $/MWh; shed 0 MW.
Sample median LMP: 7293 184.37 $/MWh, 7049 34.45 $/MWh, 7337 58.65 $/MWh, 6320 34.23 $/MWh.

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
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), (Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step 0.2656, on 5000 common normals (seed [20261950, 13]) through the models at nug 0.2344 / 0.7656 (h = 0.2656, ell and beta interpolated in nug_grid.parquet); 10000 extra OPF solves (39 s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise dominated in this many dimensions. The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2656, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.93]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.93 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.14, spread 1.85, tail 1.87, skew 1.68, rho 0.58, nug 0.65, nug_up 0.66, nug_dn 0.64

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 192 ± 0.13 | 2.65 ± 0.32 (B² 7.04 ± 1.7) | B² -0.419 ± 0.51, B < 0.771 | 0.464 ± 0.35 (B² 0.215 ± 0.33) | 0.353 ± 0.56 (B² 0.124 ± 0.4) | 0.146 ± 0.15 (B² 0.0213 ± 0.043) | 0.146 ± 0.15 (B² 0.0212 ± 0.043) | 0.152 ± 0.15 (B² 0.023 ± 0.047) | 1.2 ± 0.24 (B² 1.45 ± 0.58) | B² -44.1 ± 64, B < 9.2 | B² -25.5 ± 39, B < 7.19 | B² -9.08 ± 14, B < 4.25 |
| E[λ7049] | 34.2 ± 0.044 | 1.07 ± 0.2 (B² 1.14 ± 0.44) | B² -0.0592 ± 0.067, B < 0.274 | B² -0.0222 ± 0.045, B < 0.26 | B² -0.0396 ± 0.059, B < 0.282 | 0.0592 ± 0.056 (B² 0.00351 ± 0.0066) | 0.0591 ± 0.056 (B² 0.0035 ± 0.0066) | 0.0616 ± 0.058 (B² 0.0038 ± 0.0071) | 0.122 ± 0.012 (B² 0.0149 ± 0.0029) | B² -5.67 ± 8.4, B < 3.34 | B² -3.06 ± 5.7, B < 2.88 | B² -1.13 ± 1.9, B < 1.66 |
| E[λ7337] | 57.5 ± 0.047 | 1.26 ± 0.18 (B² 1.58 ± 0.44) | 0.435 ± 0.23 (B² 0.189 ± 0.2) | B² -0.0256 ± 0.048, B < 0.266 | 0.0599 ± 0.42 (B² 0.00358 ± 0.05) | 0.0803 ± 0.041 (B² 0.00645 ± 0.0065) | 0.0802 ± 0.041 (B² 0.00643 ± 0.0065) | 0.0836 ± 0.042 (B² 0.00699 ± 0.0071) | 0.564 ± 0.063 (B² 0.318 ± 0.071) | 2.37 ± 3.2 (B² 5.61 ± 15) | B² -2.44 ± 5.9, B < 3.05 | B² -0.428 ± 2, B < 1.91 |
| E[λ6320] | 36.3 ± 0.11 | 3.55 ± 0.45 (B² 12.6 ± 3.2) | 1.17 ± 0.47 (B² 1.37 ± 1.1) | B² -0.0835 ± 0.3, B < 0.72 | B² -0.068 ± 0.4, B < 0.855 | 0.216 ± 0.13 (B² 0.0465 ± 0.057) | 0.215 ± 0.13 (B² 0.0464 ± 0.057) | 0.224 ± 0.14 (B² 0.0504 ± 0.062) | 0.0827 ± 0.067 (B² 0.00684 ± 0.011) | B² -30.6 ± 48, B < 8.11 | B² -7.46 ± 32, B < 7.58 | B² -5.68 ± 11, B < 4.06 |
| P(λ7293>224.25) | 0.1 ± 0.00095 | 0.036 ± 0.0033 (B² 0.00129 ± 0.00024) | 0.0183 ± 0.0042 (B² 0.000336 ± 0.00015) | 0.0133 ± 0.0026 (B² 0.000178 ± 6.8e-05) | 0.00947 ± 0.0018 (B² 8.97e-05 ± 3.5e-05) | B² -5.05e-08 ± 5e-07, B < 0.000979 | B² -5.03e-08 ± 5e-07, B < 0.000978 | B² -5.47e-08 ± 5.5e-07, B < 0.00102 | 0.0521 ± 0.0024 (B² 0.00272 ± 0.00025) | 0.212 ± 0.052 (B² 0.045 ± 0.022) | 0.156 ± 0.034 (B² 0.0242 ± 0.011) | 0.0938 ± 0.021 (B² 0.0088 ± 0.004) |
| P(λ7049>35.71) | 0.0933 ± 0.00092 | 0.0905 ± 0.0028 (B² 0.0082 ± 0.0005) | 0.0364 ± 0.0038 (B² 0.00132 ± 0.00028) | 0.0115 ± 0.0027 (B² 0.000132 ± 6.3e-05) | 0.0179 ± 0.003 (B² 0.000319 ± 0.00011) | 0.00581 ± 0.00062 (B² 3.38e-05 ± 7.2e-06) | 0.0058 ± 0.00062 (B² 3.37e-05 ± 7.2e-06) | 0.00605 ± 0.00064 (B² 3.66e-05 ± 7.8e-06) | 0.0336 ± 0.0025 (B² 0.00113 ± 0.00017) | 0.139 ± 0.052 (B² 0.0193 ± 0.015) | B² -0.000849 ± 0.0015, B < 0.0472 | 0.014 ± 0.03 (B² 0.000197 ± 0.00083) |
| P(λ7337>60.76) | 0.0997 ± 0.00095 | 0.0908 ± 0.0028 (B² 0.00825 ± 0.00051) | 0.0198 ± 0.0037 (B² 0.000391 ± 0.00015) | 0.00426 ± 0.0032 (B² 1.82e-05 ± 2.7e-05) | 0.00838 ± 0.0025 (B² 7.03e-05 ± 4.2e-05) | 0.00632 ± 0.00062 (B² 4e-05 ± 7.9e-06) | 0.00631 ± 0.00062 (B² 3.98e-05 ± 7.9e-06) | 0.00658 ± 0.00065 (B² 4.33e-05 ± 8.5e-06) | 0.00112 ± 0.0039 (B² 1.26e-06 ± 8.7e-06) | B² -0.0028 ± 0.004, B < 0.0716 | 0.0387 ± 0.041 (B² 0.0015 ± 0.0031) | 0.0065 ± 0.055 (B² 4.22e-05 ± 0.00071) |
| P(λ6320>37.59) | 0.1 ± 0.00095 | 0.0958 ± 0.0024 (B² 0.00918 ± 0.00046) | 0.0442 ± 0.0034 (B² 0.00196 ± 0.0003) | 0.0118 ± 0.002 (B² 0.00014 ± 4.7e-05) | 0.0119 ± 0.0025 (B² 0.000142 ± 6e-05) | 0.00159 ± 0.00067 (B² 2.54e-06 ± 2.1e-06) | 0.00159 ± 0.00067 (B² 2.53e-06 ± 2.1e-06) | 0.00166 ± 0.00069 (B² 2.75e-06 ± 2.3e-06) | 0.00713 ± 0.002 (B² 5.08e-05 ± 2.9e-05) | 0.151 ± 0.053 (B² 0.0229 ± 0.016) | B² -0.00112 ± 0.0016, B < 0.0457 | 0.00463 ± 0.071 (B² 2.14e-05 ± 0.00066) |
| P(shed) | 0.00016 ± 4e-05 | 0.000373 ± 0.00021 (B² 1.39e-07 ± 1.6e-07) | 0.00021 ± 0.0003 (B² 4.41e-08 ± 1.2e-07) | B² -6.57e-09 ± 4.7e-08, B < 0.000295 | B² -3.15e-08 ± 4.5e-08, B < 0.000243 | 4.71e-05 ± 3.8e-05 (B² 2.22e-09 ± 3.6e-09) | 4.7e-05 ± 3.8e-05 (B² 2.21e-09 ± 3.6e-09) | 4.9e-05 ± 4e-05 (B² 2.4e-09 ± 3.9e-09) | B² 0 ± 0, B < 0 | B² -2.86e-06 ± 8.7e-06, B < 0.00382 | B² -3e-06 ± 4.3e-06, B < 0.00235 | B² -1.05e-06 ± 1.6e-06, B < 0.00146 |
| E[λ_up 7293] | 192 ± 0.13 | 2.65 ± 0.32 (B² 7.04 ± 1.7) | B² -0.419 ± 0.51, B < 0.771 | 0.464 ± 0.35 (B² 0.215 ± 0.33) | 0.353 ± 0.56 (B² 0.124 ± 0.4) | 0.146 ± 0.15 (B² 0.0213 ± 0.043) | 0.146 ± 0.15 (B² 0.0212 ± 0.043) | 0.152 ± 0.15 (B² 0.023 ± 0.047) | 1.2 ± 0.24 (B² 1.45 ± 0.58) | B² -44.1 ± 64, B < 9.2 | B² -25.5 ± 39, B < 7.19 | B² -9.08 ± 14, B < 4.25 |
| E[λ_dn 7293] | 192 ± 0.13 | 2.65 ± 0.32 (B² 7.04 ± 1.7) | B² -0.419 ± 0.51, B < 0.771 | 0.464 ± 0.35 (B² 0.215 ± 0.33) | 0.353 ± 0.56 (B² 0.124 ± 0.4) | 0.146 ± 0.15 (B² 0.0213 ± 0.043) | 0.146 ± 0.15 (B² 0.0212 ± 0.043) | 0.152 ± 0.15 (B² 0.023 ± 0.047) | 1.2 ± 0.24 (B² 1.45 ± 0.58) | B² -44.1 ± 64, B < 9.2 | B² -25.5 ± 39, B < 7.19 | B² -9.08 ± 14, B < 4.25 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ7293−224.25)+] | 1.57 ± 0.1 | 0.477 ± 0.51 (B² 0.228 ± 0.49) | B² -0.172 ± 0.32, B < 0.69 | B² -0.116 ± 0.25, B < 0.62 | B² -0.203 ± 0.34, B < 0.693 | 0.174 ± 0.13 (B² 0.0303 ± 0.044) | 0.174 ± 0.13 (B² 0.0302 ± 0.044) | 0.181 ± 0.13 (B² 0.0328 ± 0.048) | 0.842 ± 0.042 (B² 0.71 ± 0.07) | B² -28.5 ± 41, B < 7.34 | B² -18.9 ± 28, B < 6.15 | B² -6.67 ± 9.6, B < 3.55 |
| E[(λ7049−35.71)+] | 0.218 ± 0.044 | 0.303 ± 0.24 (B² 0.0917 ± 0.15) | B² -0.0479 ± 0.066, B < 0.29 | B² -0.025 ± 0.044, B < 0.252 | B² -0.0393 ± 0.059, B < 0.281 | 0.0809 ± 0.052 (B² 0.00654 ± 0.0084) | 0.0807 ± 0.052 (B² 0.00652 ± 0.0084) | 0.0841 ± 0.054 (B² 0.00708 ± 0.0091) | 0.102 ± 0.0081 (B² 0.0104 ± 0.0016) | B² -5.64 ± 8.2, B < 3.29 | B² -2.54 ± 5.6, B < 2.94 | B² -1.02 ± 1.9, B < 1.67 |
| E[(λ7337−60.76)+] | 0.0936 ± 0.043 | 0.123 ± 0.34 (B² 0.015 ± 0.084) | B² -0.026 ± 0.092, B < 0.397 | B² -0.0156 ± 0.044, B < 0.268 | B² -0.00249 ± 0.046, B < 0.298 | B² -0.000328 ± 0.0017, B < 0.0563 | B² -0.000327 ± 0.0017, B < 0.0562 | B² -0.000355 ± 0.0019, B < 0.0586 | B² -6.46e-07 ± 1e-06, B < 0.00117 | B² -2.67 ± 7.4, B < 3.47 | B² -1.1 ± 5.1, B < 3.02 | B² -0.445 ± 1.7, B < 1.74 |
| E[(λ6320−37.59)+] | 2.29 ± 0.11 | 2.72 ± 0.44 (B² 7.38 ± 2.4) | 1.09 ± 0.47 (B² 1.18 ± 1) | B² -0.112 ± 0.3, B < 0.695 | B² -0.0853 ± 0.4, B < 0.841 | 0.236 ± 0.13 (B² 0.0558 ± 0.062) | 0.236 ± 0.13 (B² 0.0556 ± 0.062) | 0.246 ± 0.14 (B² 0.0604 ± 0.067) | 0.0696 ± 0.065 (B² 0.00484 ± 0.009) | B² -31.2 ± 47, B < 7.98 | B² -5.18 ± 32, B < 7.68 | B² -5.12 ± 11, B < 4.1 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 5000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 1.4, sample 488.4, pilot 4.8, nug_pairs 39.4, solve 1334.9, face 0.0, band 0.5, scan 108.0, nested 16294.0
Nested stage: 1748570 LP solves, of which 28227 samples with more than 50 violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct).
Workers: 6. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 850.5 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so the raw solver LMP saved in the sample files is not exactly reproducible there (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]); the capped price min(λ, VOLL) used by every statistic is the same for every optimal dual at a shedding bus.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Nested runs (true theta draws)

Outer law: tracker (--theta-law tracker; results/tracker_range/): bias centre theta0_b, bias range per zone Delta' (tracker error, sd units) = COAST 0.252, EAST 0.354, FWEST 0.595, NCENT 0.223, NORTH 0.541, SCENT 0.187, SOUTH 0.243, WEST 0.363 (replaces the scalar yearly Delta_b); log s, 1/nu, g centred at theta0 + (tracked fit - raw fit): log_s [0.011, 0.021, -0.015, 0.008, -0.036, -0.008, -0.007, -0.037]; inv_nu [-0.018, -0.008, 0.03, -0.009, 0.003, 0.031, 0.009, -0.006]; g [0.031, 0.003, 0.003, 0.003, -0.005, -0.01, -0.001, 0.016]; correlation, the other Deltas and L stay at their yearly values. The local B table above (delta.parquet) is at the yearly Deltas.

B = 2000 parameter draws x samples per draw N = n0 + sum n_j of the shared design with nominal R_h = [52, 52, 112, 520] by stratum, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261950, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261950, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Same-zone errors drawn jointly (--corr-pairs log_s:inv_nu,bias:inv_nu) with r = {'log_s|inv_nu': -0.376, 'bias|inv_nu': 0.101} (cross-tracking corr.parquet, primary, target ii), marginals unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly (variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); single-group variants are unchanged. Correlated pairs are the default on both grids (--corr-pairs none gives independent draws). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se from the per-draw terms; T rows use v_jk of the jackknife in place of s2_b / R); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.93], not centred on nug0 = 0.5 (midpoint 0.47), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (1316990 solves)

Stratified outer draws: the nested sd here has no se; the se of sigma_dist and the weighted mean are in the 'Stratified outer draws' table below.

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 192 ± 0.13 | 4.98 | 2.9 ± 0.33 | 185 – 201 | 187 – 197 | 0.653 | 3.08 |
| E[λ7049] | 34.2 ± 0.044 | 2.33 | 1.02 ± 0.22 | 33.5 – 38.9 | 32.5 – 35.9 | 0.969 | 0.54 |
| E[λ7337] | 57.5 ± 0.047 | 2.19 | 1.44 ± 0.17 | 54.5 – 60.6 | 55.2 – 59.9 | 0.131 | 0.83 |
| E[λ6320] | 36.3 ± 0.11 | 5.29 | 3.72 ± 0.46 | 33.7 – 47.3 | 30.2 – 42.4 | 1.61 | 1.01 |
| P(λ7293>224.25) | 0.1 ± 0.00095 | 0.0633 | 0.0679 ± 0.0028 | 0.0138 – 0.24 | -0.0118 – 0.212 | 0.013 | 0.0336 |
| P(λ7049>35.71) | 0.0933 ± 0.00092 | 0.0903 | 0.106 ± 0.0029 | 0.0245 – 0.324 | -0.0803 – 0.267 | 0.0464 | 0.0215 |
| P(λ7337>60.76) | 0.0997 ± 0.00095 | 0.0582 | 0.0936 ± 0.0028 | 0.0235 – 0.218 | -0.0543 – 0.254 | 0.00898 | 0.0189 |
| P(λ6320>37.59) | 0.1 ± 0.00095 | 0.0598 | 0.107 ± 0.0026 | 0.00768 – 0.212 | -0.0762 – 0.276 | -0.00889 | 0.0175 |
| P(shed) | 0.00016 ± 4e-05 | 0.00164 | 0.000384 ± 0.00028 | 1.32e-06 – 0.00366 | -0.000472 – 0.000792 | 0.000732 | 0.000645 |
| E[λ_up 7293] | 192 ± 0.13 | 4.98 | 2.9 ± 0.33 | 185 – 201 | 187 – 197 | 0.653 | 3.08 |
| E[λ_dn 7293] | 192 ± 0.13 | 4.98 | 2.9 ± 0.33 | 185 – 201 | 187 – 197 | 0.653 | 3.08 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | 0 | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ7293−224.25)+] | 1.57 ± 0.1 | 4.25 | 0.691 ± 0.53 | 0.495 – 9.53 | 0.432 – 2.71 | 1.84 | 0.983 |
| E[(λ7049−35.71)+] | 0.218 ± 0.044 | 2.26 | nan | 0.0387 – 4.72 | n/a | 0.99 | 0.497 |
| E[(λ7337−60.76)+] | 0.0936 ± 0.043 | 2.04 | nan | 0.00793 – 3.85 | n/a | 0.753 | 0.488 |
| E[(λ6320−37.59)+] | 2.29 ± 0.11 | 5.15 | 2.9 ± 0.45 | 0.259 – 13.1 | -2.49 – 7.06 | 1.68 | 0.953 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = [26, 26, 56, 260] from p_thetab (round(alpha R_h), alpha = 0.5, R_h = [52, 52, 112, 520] by stratum) shared by every test bus, and n_j = [[26, 26, 26, 26], [26, 26, 26, 26], [56, 56, 56, 56], [260, 260, 260, 260]] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = [130, 130, 280, 1300] samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 9304 scan + 8000 pilot solves, 108 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 28, scan 112, pilot 2000 (747 hits); test bus 1: K 48, scan 2816, pilot 2000 (567 hits); test bus 2: K 37, scan 2896, pilot 2000 (425 hits); test bus 3: K 44, scan 2236, pilot 2000 (695 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.519 (0.299) | 4.5 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ7293>224.25): 1 / 16.3 (P_b = 0 in 0 draws); λ7049>35.71): 2.33 / 50.4 (P_b = 0 in 0 draws); λ7337>60.76): 1.7 / 41.6 (P_b = 0 in 0 draws); λ6320>37.59): 1.29 / 39.8 (P_b = 0 in 0 draws) |


## Stratified outer draws

Design from the plain run results/texas2k_nested/mixbus_T_B2000_ml (2000 draws, latent draws rebuilt by plain_latent and checked against its params): u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized E[λ7293], E[λ7049], E[λ7337], E[λ6320], P(shed), T(λ7293>235.42), T(λ7049>38.53), T(λ7337>65.05), T(λ6320>44.24) on the five params, mapped to the latent by outer_is.latent_gradient); squared weights of u by group bias 0.773, spread 0.172, tail 0.004, skew 0.030, rho 0.020. 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), z drawn by outer_strata.stratified_z (seed [20261950, 31, v], interleaved), inner seeds [20261950, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over E[λ7293], E[λ7049], E[λ7337], E[λ6320], P(shed) of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = [168, 409, 596, 827], R_h = [52, 52, 112, 520] nominal (1316990 solves). Weights W_h / n_h; se by bootstrap within strata (1000, seed [20261950, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.

| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |
|---|---|---|---|---|
| E[λ7293] | 2000 | 193 ± 0.15 | 4.98 ± 0.28 | 201 ± 0.28 |
| E[λ7049] | 2000 | 35.2 ± 0.042 | 2.33 ± 0.16 | 38.9 ± 0.33 |
| E[λ7337] | 2000 | 57.7 ± 0.051 | 2.19 ± 0.13 | 60.6 ± 0.24 |
| E[λ6320] | 2000 | 37.9 ± 0.094 | 5.29 ± 0.3 | 47.3 ± 0.51 |
| P(λ7293>224.25) | 2000 | 0.113 ± 0.002 | 0.0633 ± 0.0015 | 0.24 ± 0.0037 |
| P(λ7049>35.71) | 2000 | 0.14 ± 0.0019 | 0.0903 ± 0.0016 | 0.324 ± 0.0065 |
| P(λ7337>60.76) | 2000 | 0.109 ± 0.00097 | 0.0582 ± 0.00096 | 0.218 ± 0.0023 |
| P(λ6320>37.59) | 2000 | 0.0911 ± 0.0014 | 0.0598 ± 0.001 | 0.212 ± 0.0047 |
| P(shed) | 2000 | 0.000892 ± 3.6e-05 | 0.00164 ± 0.00011 | 0.00366 ± 0.00019 |
| E[λ_up 7293] | 2000 | 193 ± 0.14 | 4.98 ± 0.28 | 201 ± 0.29 |
| E[λ_dn 7293] | 2000 | 193 ± 0.14 | 4.98 ± 0.28 | 201 ± 0.28 |
| E[λ_up−λ_dn 7293] | 2000 | 0 ± 0 | 0 ± 0 | 0 ± 0 |
| E[(λ7293−224.25)+] | 2000 | 3.41 ± 0.081 | 4.25 ± 0.31 | 9.53 ± 0.63 |
| E[(λ7049−35.71)+] | 2000 | 1.21 ± 0.043 | 2.26 ± 0.17 | 4.72 ± 0.32 |
| E[(λ7337−60.76)+] | 2000 | 0.847 ± 0.039 | 2.04 ± 0.16 | 3.85 ± 0.35 |
| E[(λ6320−37.59)+] | 2000 | 3.97 ± 0.1 | 5.15 ± 0.31 | 13.1 ± 0.52 |
| T(λ7293>224.25) | 2000 | 218 ± 16 | 266 ± 57 | 384 ± 13 |
| T(λ7049>35.71) | 2000 | 43.5 ± 0.26 | 10.1 ± 0.53 | 65 ± 1.5 |
| T(λ7337>60.76) | 2000 | 67.2 ± 0.3 | 12.1 ± 1.1 | 88 ± 1.7 |
| T(λ6320>37.59) | 2000 | 79.8 ± 1 | 32.6 ± 5.7 | 156 ± 6.8 |
