# LMP sensitivity interval, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 100000 samples (10.85 ms OPF time per sample, 10.85 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 37 lines, growing per worker to at most 97; 100581 LP solves of which 580 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 3.0 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 201.1 km, per-zone beta 0.000-1.000, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh, 7337 60.03 $/MWh, 6320 34.94 $/MWh; shed 0 MW.
Sample median LMP: 7293 189.33 $/MWh, 7049 34.48 $/MWh, 7337 58.63 $/MWh, 6320 34.23 $/MWh.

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
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), (Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step 0.2656, on 5000 common normals (seed [20261950, 13]) through the models at nug 0.2344 / 0.7656 (h = 0.2656, ell and beta interpolated in nug_grid.parquet); 10000 extra OPF solves (29 s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise dominated in this many dimensions. The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2656, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.93]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.93 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.14, spread 1.85, tail 1.87, skew 1.68, rho 0.58, nug 0.65, nug_up 0.66, nug_dn 0.64

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 284 ± 2 | 120 ± 7 (B² 1.43e+04 ± 1.7e+03) | 66.4 ± 8.6 (B² 4.4e+03 ± 1.1e+03) | 12.3 ± 6.3 (B² 151 ± 1.6e+02) | 30.4 ± 7.1 (B² 922 ± 4.3e+02) | 14.3 ± 1.5 (B² 205 ± 43) | 14.3 ± 1.5 (B² 204 ± 42) | 14.9 ± 1.5 (B² 221 ± 46) | 10.5 ± 4.6 (B² 111 ± 97) | 278 ± 1.1e+02 (B² 7.72e+04 ± 6e+04) | B² -4.23e+03 ± 6.8e+03, B < 96.6 | B² -1.14e+03 ± 2.6e+03, B < 63.9 |
| E[λ7049] | 95.8 ± 1.5 | 87.2 ± 5.2 (B² 7.6e+03 ± 9e+02) | 48.7 ± 6.2 (B² 2.37e+03 ± 6e+02) | 8.31 ± 5.1 (B² 69 ± 85) | 22.5 ± 5.3 (B² 506 ± 2.4e+02) | 10.8 ± 1.1 (B² 117 ± 24) | 10.8 ± 1.1 (B² 117 ± 24) | 11.3 ± 1.2 (B² 127 ± 26) | 6.83 ± 3.3 (B² 46.6 ± 45) | 197 ± 77 (B² 3.88e+04 ± 3.1e+04) | B² -1.86e+03 ± 3.5e+03, B < 72.1 | B² -726 ± 1.4e+03, B < 44.5 |
| E[λ7337] | 139 ± 1.9 | 112 ± 6.6 (B² 1.26e+04 ± 1.5e+03) | 61.2 ± 8.2 (B² 3.74e+03 ± 1e+03) | 9.9 ± 6.7 (B² 98 ± 1.3e+02) | 28.6 ± 6.9 (B² 819 ± 3.9e+02) | 13.6 ± 1.4 (B² 184 ± 39) | 13.6 ± 1.4 (B² 184 ± 39) | 14.1 ± 1.5 (B² 200 ± 42) | 8.45 ± 4.4 (B² 71.4 ± 75) | 244 ± 1e+02 (B² 5.96e+04 ± 5e+04) | B² -3.42e+03 ± 6.1e+03, B < 93.7 | B² -1.28e+03 ± 2.3e+03, B < 58.5 |
| E[λ6320] | 122 ± 2 | 118 ± 6.7 (B² 1.39e+04 ± 1.6e+03) | 63.6 ± 8.2 (B² 4.05e+03 ± 1e+03) | 11.9 ± 5.8 (B² 142 ± 1.4e+02) | 28.2 ± 6.7 (B² 798 ± 3.8e+02) | 14.2 ± 1.4 (B² 201 ± 41) | 14.2 ± 1.4 (B² 200 ± 40) | 14.8 ± 1.5 (B² 218 ± 44) | 6.9 ± 4.4 (B² 47.6 ± 61) | 257 ± 1e+02 (B² 6.6e+04 ± 5.3e+04) | B² -3.3e+03 ± 6.2e+03, B < 95.5 | B² -1.3e+03 ± 2.4e+03, B < 59 |
| P(λ7293>235.42) | 0.0998 ± 0.00095 | 0.0444 ± 0.0031 (B² 0.00197 ± 0.00027) | 0.0259 ± 0.0043 (B² 0.000673 ± 0.00023) | 0.00975 ± 0.0027 (B² 9.51e-05 ± 5.3e-05) | 0.0137 ± 0.0023 (B² 0.000187 ± 6.3e-05) | 0.00226 ± 0.00063 (B² 5.13e-06 ± 2.8e-06) | 0.00226 ± 0.00063 (B² 5.11e-06 ± 2.8e-06) | 0.00236 ± 0.00065 (B² 5.55e-06 ± 3.1e-06) | 0.0527 ± 0.0025 (B² 0.00278 ± 0.00026) | 0.216 ± 0.053 (B² 0.0466 ± 0.023) | 0.106 ± 0.035 (B² 0.0112 ± 0.0073) | 0.0727 ± 0.022 (B² 0.00529 ± 0.0031) |
| P(λ7049>38.53) | 0.0999 ± 0.00095 | 0.0983 ± 0.003 (B² 0.00966 ± 0.00059) | 0.042 ± 0.0043 (B² 0.00176 ± 0.00036) | 0.00969 ± 0.0027 (B² 9.39e-05 ± 5.3e-05) | 0.0193 ± 0.0031 (B² 0.000374 ± 0.00012) | 0.00717 ± 0.00066 (B² 5.13e-05 ± 9.4e-06) | 0.00716 ± 0.00065 (B² 5.12e-05 ± 9.4e-06) | 0.00746 ± 0.00068 (B² 5.56e-05 ± 1e-05) | 0.0267 ± 0.0022 (B² 0.000713 ± 0.00012) | 0.205 ± 0.053 (B² 0.0421 ± 0.022) | B² -0.000693 ± 0.0016, B < 0.0508 | 0.0287 ± 0.024 (B² 0.000821 ± 0.0014) |
| P(λ7337>65.05) | 0.1 ± 0.00095 | 0.0978 ± 0.0029 (B² 0.00956 ± 0.00058) | 0.0344 ± 0.0044 (B² 0.00118 ± 0.0003) | 0.00764 ± 0.0027 (B² 5.84e-05 ± 4.2e-05) | 0.0136 ± 0.0032 (B² 0.000185 ± 8.6e-05) | 0.00793 ± 0.00065 (B² 6.29e-05 ± 1e-05) | 0.00792 ± 0.00064 (B² 6.28e-05 ± 1e-05) | 0.00826 ± 0.00067 (B² 6.82e-05 ± 1.1e-05) | 0.00723 ± 0.002 (B² 5.22e-05 ± 3e-05) | 0.159 ± 0.054 (B² 0.0254 ± 0.017) | B² -0.0011 ± 0.0016, B < 0.0467 | 0.0115 ± 0.035 (B² 0.000132 ± 0.0008) |
| P(λ6320>44.24) | 0.1 ± 0.00095 | 0.0942 ± 0.0027 (B² 0.00887 ± 0.0005) | 0.0422 ± 0.0036 (B² 0.00178 ± 0.00031) | 0.0101 ± 0.002 (B² 0.000101 ± 4e-05) | 0.0128 ± 0.0026 (B² 0.000164 ± 6.6e-05) | 0.0032 ± 0.00066 (B² 1.02e-05 ± 4.2e-06) | 0.0032 ± 0.00066 (B² 1.02e-05 ± 4.2e-06) | 0.00333 ± 0.00069 (B² 1.11e-05 ± 4.6e-06) | 0.00763 ± 0.0021 (B² 5.83e-05 ± 3.2e-05) | 0.146 ± 0.053 (B² 0.0212 ± 0.015) | B² -0.000732 ± 0.0016, B < 0.0496 | B² -0.000322 ± 0.00062, B < 0.0304 |
| P(shed) | 0.0181 ± 0.00042 | 0.0243 ± 0.0015 (B² 0.000589 ± 7e-05) | 0.0136 ± 0.0018 (B² 0.000184 ± 4.9e-05) | 0.00237 ± 0.0014 (B² 5.61e-06 ± 6.6e-06) | 0.00615 ± 0.0015 (B² 3.78e-05 ± 1.8e-05) | 0.00288 ± 0.00031 (B² 8.32e-06 ± 1.8e-06) | 0.00288 ± 0.00031 (B² 8.3e-06 ± 1.8e-06) | 0.003 ± 0.00032 (B² 9.01e-06 ± 1.9e-06) | 0.00154 ± 0.001 (B² 2.36e-06 ± 3.1e-06) | 0.0561 ± 0.022 (B² 0.00314 ± 0.0025) | B² -0.000173 ± 0.00029, B < 0.0203 | B² -5.55e-05 ± 0.00011, B < 0.0131 |
| E[λ_up 7293] | 284 ± 2 | 120 ± 7 (B² 1.43e+04 ± 1.7e+03) | 66.4 ± 8.6 (B² 4.4e+03 ± 1.1e+03) | 12.3 ± 6.3 (B² 151 ± 1.6e+02) | 30.4 ± 7.1 (B² 922 ± 4.3e+02) | 14.3 ± 1.5 (B² 205 ± 43) | 14.3 ± 1.5 (B² 204 ± 42) | 14.9 ± 1.5 (B² 221 ± 46) | 10.5 ± 4.6 (B² 111 ± 97) | 278 ± 1.1e+02 (B² 7.72e+04 ± 6e+04) | B² -4.23e+03 ± 6.8e+03, B < 96.6 | B² -1.14e+03 ± 2.6e+03, B < 63.9 |
| E[λ_dn 7293] | 284 ± 2 | 120 ± 7 (B² 1.43e+04 ± 1.7e+03) | 66.4 ± 8.6 (B² 4.4e+03 ± 1.1e+03) | 12.3 ± 6.3 (B² 151 ± 1.6e+02) | 30.4 ± 7.1 (B² 922 ± 4.3e+02) | 14.3 ± 1.5 (B² 205 ± 43) | 14.3 ± 1.5 (B² 204 ± 42) | 14.9 ± 1.5 (B² 221 ± 46) | 10.5 ± 4.6 (B² 111 ± 97) | 278 ± 1.1e+02 (B² 7.72e+04 ± 6e+04) | B² -4.23e+03 ± 6.8e+03, B < 96.6 | B² -1.14e+03 ± 2.6e+03, B < 63.9 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ7293−235.42)+] | 88.8 ± 2 | 118 ± 6.9 (B² 1.39e+04 ± 1.6e+03) | 65.2 ± 8.5 (B² 4.25e+03 ± 1.1e+03) | 11.5 ± 6.3 (B² 132 ± 1.5e+02) | 29.4 ± 7 (B² 863 ± 4.1e+02) | 14.1 ± 1.5 (B² 199 ± 42) | 14.1 ± 1.5 (B² 199 ± 42) | 14.7 ± 1.5 (B² 216 ± 45) | 8.79 ± 4.6 (B² 77.2 ± 81) | 268 ± 1.1e+02 (B² 7.17e+04 ± 5.7e+04) | B² -3.86e+03 ± 6.7e+03, B < 97.2 | B² -1.28e+03 ± 2.6e+03, B < 62 |
| E[(λ7049−38.53)+] | 61.3 ± 1.5 | 86.1 ± 5.2 (B² 7.41e+03 ± 8.9e+02) | 48.6 ± 6.2 (B² 2.37e+03 ± 6e+02) | 8.32 ± 5.1 (B² 69.3 ± 85) | 22.5 ± 5.3 (B² 505 ± 2.4e+02) | 10.8 ± 1.1 (B² 117 ± 24) | 10.8 ± 1.1 (B² 117 ± 24) | 11.3 ± 1.2 (B² 127 ± 26) | 6.72 ± 3.3 (B² 45.2 ± 44) | 196 ± 77 (B² 3.86e+04 ± 3e+04) | B² -1.84e+03 ± 3.5e+03, B < 72.1 | B² -729 ± 1.4e+03, B < 44.4 |
| E[(λ7337−65.05)+] | 81.7 ± 1.9 | 111 ± 6.6 (B² 1.23e+04 ± 1.5e+03) | 61.6 ± 8.2 (B² 3.79e+03 ± 1e+03) | 10 ± 6.7 (B² 100 ± 1.3e+02) | 28.7 ± 6.9 (B² 821 ± 3.9e+02) | 13.4 ± 1.4 (B² 180 ± 38) | 13.4 ± 1.4 (B² 180 ± 38) | 14 ± 1.5 (B² 195 ± 41) | 9.27 ± 4.4 (B² 86 ± 81) | 247 ± 1e+02 (B² 6.1e+04 ± 5.1e+04) | B² -3.4e+03 ± 6.1e+03, B < 93.6 | B² -1.26e+03 ± 2.3e+03, B < 58.5 |
| E[(λ6320−44.24)+] | 87.1 ± 1.9 | 116 ± 6.7 (B² 1.35e+04 ± 1.6e+03) | 63.3 ± 8.2 (B² 4.01e+03 ± 1e+03) | 11.8 ± 5.8 (B² 140 ± 1.4e+02) | 28.1 ± 6.7 (B² 792 ± 3.8e+02) | 14.2 ± 1.4 (B² 201 ± 40) | 14.1 ± 1.4 (B² 200 ± 40) | 14.7 ± 1.5 (B² 217 ± 44) | 6.76 ± 4.4 (B² 45.7 ± 60) | 255 ± 1e+02 (B² 6.49e+04 ± 5.3e+04) | B² -3.27e+03 ± 6.2e+03, B < 95.5 | B² -1.3e+03 ± 2.4e+03, B < 58.8 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 5000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.5, sample 403.9, pilot 3.0, nug_pairs 29.4, solve 1084.5, face 0.0, band 0.4, scan 76.8, nested 8225.1
Nested stage: 1561999 LP solves, of which 10495 samples with more than 50 violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct).
Workers: 6. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 689.5 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so the raw solver LMP saved in the sample files is not exactly reproducible there (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]); the capped price min(λ, VOLL) used by every statistic is the same for every optimal dual at a shedding bus.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Nested runs (true theta draws)

Outer law: yearly (the Deltas of the table above).

B = 2000 parameter draws x samples per draw N = n0 + sum n_j of the shared design with nominal R_h = [52, 52, 112, 520] by stratum (N_h = [130, 130, 280, 1300] for n_h = [168, 409, 596, 827] draws; the per-draw N is not fixed: mean 658, range 130-1300; 1316990 inner solves per variant), one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261950, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261950, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Same-zone errors drawn jointly (--corr-pairs log_s:inv_nu,bias:inv_nu) with r = {'log_s|inv_nu': -0.376, 'bias|inv_nu': 0.101} (cross-tracking corr.parquet, primary, target ii), marginals unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly (variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); single-group variants are unchanged. Correlated pairs are the default on both grids (--corr-pairs none gives independent draws). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se from the per-draw terms; T rows use v_jk of the jackknife in place of s2_b / R); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included); with the pairs drawn jointly, B = sqrt(B² (independent) + cross terms), the quadratic form g^T D C D g with the draws' r (cross_group_effect.cross_b2, debiased like B²; λ_up, λ_dn use the E[λ] gradient, as their B equals it; falls back to B (independent) where the cross term is n/a, e.g. λ_up−λ_dn). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.93], not centred on nug0 = 0.5 (midpoint 0.47), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (1316990 solves)

Stratified outer draws: the nested sd here is given without se (the unstratified se is not defined); the se of sigma_dist and the weighted mean are in the 'Stratified outer draws' table below.

| statistic | Q0 ± se | nested sd | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 284 ± 2 | 131 | 143 ± 7.3 | 203 – 601 | 48.2 – 519 | 53.4 | 23 |
| E[λ7049] | 95.8 ± 1.5 | 101 | 104 ± 5.3 | 39.1 – 344 | -76.1 – 268 | 42.5 | 15.8 |
| E[λ7337] | 139 ± 1.9 | 124 | 133 ± 6.9 | 64.1 – 440 | -80.1 – 359 | 50.6 | 21.2 |
| E[λ6320] | 122 ± 2 | 124 | 140 ± 6.9 | 43.6 – 422 | -107 – 352 | 47.3 | 20.6 |
| P(λ7293>235.42) | 0.0998 ± 0.00095 | 0.0638 | 0.0765 ± 0.0029 | 0.0213 – 0.245 | -0.026 – 0.226 | 0.0191 | 0.0274 |
| P(λ7049>38.53) | 0.0999 ± 0.00095 | 0.0778 | 0.113 ± 0.0032 | 0.0231 – 0.283 | -0.0858 – 0.286 | 0.0326 | 0.0177 |
| P(λ7337>65.05) | 0.1 ± 0.00095 | 0.0634 | 0.106 ± 0.0031 | 0.0237 – 0.231 | -0.0737 – 0.274 | 0.0136 | 0.0157 |
| P(λ6320>44.24) | 0.1 ± 0.00095 | 0.0626 | 0.105 ± 0.0028 | 0.0152 – 0.224 | -0.0734 – 0.273 | 0.00471 | 0.0159 |
| P(shed) | 0.0181 ± 0.00042 | 0.0272 | 0.029 ± 0.0015 | 0.00216 – 0.0849 | -0.0296 – 0.0659 | 0.0115 | 0.0048 |
| E[λ_up 7293] | 284 ± 2 | 131 | 143 ± 7.3 | 203 – 601 | 48.2 – 519 | 53.4 | 23 |
| E[λ_dn 7293] | 284 ± 2 | 131 | 143 ± 7.3 | 203 – 601 | 48.2 – 519 | 53.4 | 23 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | 0 | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ7293−235.42)+] | 88.8 ± 2 | 130 | 141 ± 7.2 | 9.54 – 407 | -143 – 320 | 53.9 | 22.5 |
| E[(λ7049−38.53)+] | 61.3 ± 1.5 | 101 | 104 ± 5.3 | 5.84 – 308 | -109 – 232 | 42.5 | 15.8 |
| E[(λ7337−65.05)+] | 81.7 ± 1.9 | 124 | 133 ± 6.9 | 7.37 – 383 | -137 – 300 | 51.2 | 21.1 |
| E[(λ6320−44.24)+] | 87.1 ± 1.9 | 123 | 138 ± 6.9 | 9.42 – 385 | -140 – 314 | 47.3 | 20.6 |

## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = [26, 26, 56, 260] from p_thetab (round(alpha R_h), alpha = 0.5, R_h = [52, 52, 112, 520] by stratum) shared by every test bus, and n_j = [[26, 26, 26, 26], [26, 26, 26, 26], [56, 56, 56, 56], [260, 260, 260, 260]] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = [130, 130, 280, 1300] samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 14568 scan + 8000 pilot solves, 77 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 49, scan 2820, pilot 2000 (714 hits); test bus 1: K 51, scan 3616, pilot 2000 (616 hits); test bus 2: K 51, scan 3692, pilot 2000 (569 hits); test bus 3: K 49, scan 3192, pilot 2000 (670 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.513 (0.263) | 4.61 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ7293>235.42): 1.12 / 33.9 (P_b = 0 in 0 draws); λ7049>38.53): 4.92 / 70.6 (P_b = 0 in 0 draws); λ7337>65.05): 2.69 / 64.6 (P_b = 0 in 0 draws); λ6320>44.24): 4.41 / 62.2 (P_b = 0 in 0 draws) |


## Stratified outer draws

Design from the plain run results/texas2k_nested/mixbus_T_B2000_ml (2000 draws, latent draws rebuilt by plain_latent and checked against its params): u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized E[λ7293], E[λ7049], E[λ7337], E[λ6320], P(shed), T(λ7293>235.42), T(λ7049>38.53), T(λ7337>65.05), T(λ6320>44.24) on the five params, mapped to the latent by outer_is.latent_gradient); squared weights of u by group bias 0.773, spread 0.172, tail 0.004, skew 0.030, rho 0.020. 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), z drawn by outer_strata.stratified_z (seed [20261950, 31, v], interleaved), inner seeds [20261950, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over E[λ7293], E[λ7049], E[λ7337], E[λ6320], P(shed) of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = [168, 409, 596, 827], R_h = [52, 52, 112, 520] nominal (1316990 solves). Weights W_h / n_h; se by bootstrap within strata (1000, seed [20261950, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.

| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |
|---|---|---|---|---|
| E[λ7293] | 2000 | 337 ± 2 | 131 ± 2.6 | 601 ± 9.1 |
| E[λ7049] | 2000 | 138 ± 1.5 | 101 ± 2.2 | 344 ± 7.9 |
| E[λ7337] | 2000 | 190 ± 1.9 | 124 ± 2.5 | 440 ± 10 |
| E[λ6320] | 2000 | 169 ± 1.8 | 124 ± 2.6 | 422 ± 8.6 |
| P(λ7293>235.42) | 2000 | 0.119 ± 0.0017 | 0.0638 ± 0.0012 | 0.245 ± 0.0034 |
| P(λ7049>38.53) | 2000 | 0.133 ± 0.0014 | 0.0778 ± 0.0011 | 0.283 ± 0.0044 |
| P(λ7337>65.05) | 2000 | 0.114 ± 0.00089 | 0.0634 ± 0.00088 | 0.231 ± 0.0035 |
| P(λ6320>44.24) | 2000 | 0.105 ± 0.0012 | 0.0626 ± 0.00096 | 0.224 ± 0.0029 |
| P(shed) | 2000 | 0.0297 ± 0.00043 | 0.0272 ± 0.00056 | 0.0849 ± 0.002 |
| E[λ_up 7293] | 2000 | 337 ± 2 | 131 ± 2.8 | 601 ± 9 |
| E[λ_dn 7293] | 2000 | 337 ± 2 | 131 ± 2.8 | 601 ± 9.1 |
| E[λ_up−λ_dn 7293] | 2000 | 0 ± 0 | 0 ± 0 | 0 ± 0 |
| E[(λ7293−235.42)+] | 2000 | 143 ± 1.9 | 130 ± 2.7 | 407 ± 9.8 |
| E[(λ7049−38.53)+] | 2000 | 104 ± 1.6 | 101 ± 2.2 | 308 ± 8 |
| E[(λ7337−65.05)+] | 2000 | 133 ± 1.9 | 124 ± 2.6 | 383 ± 11 |
| E[(λ6320−44.24)+] | 2000 | 134 ± 1.9 | 123 ± 2.7 | 385 ± 9.1 |
| T(λ7293>235.42) | 2000 | 1.47e+03 ± 27 | 889 ± 29 | 3.6e+03 ± 1.1e+02 |
| T(λ7049>38.53) | 2000 | 699 ± 7.1 | 311 ± 6.1 | 1.32e+03 ± 15 |
| T(λ7337>65.05) | 2000 | 1.05e+03 ± 11 | 434 ± 9.2 | 1.95e+03 ± 28 |
| T(λ6320>44.24) | 2000 | 1.23e+03 ± 14 | 560 ± 11 | 2.3e+03 ± 25 |
