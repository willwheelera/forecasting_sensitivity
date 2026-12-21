# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 400 samples (2.01 ms OPF time per sample, 2.01 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 13; 400 LP solves of which 0 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 2.5 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation exp_sharez_nug (ell 244.4 km, per-zone beta 0.193-0.944, nug 0.12 (a choice), refitted at fixed nug, results/ny_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh, 651 33.09 $/MWh, 818 20.79 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.32 $/MWh, 1493 31.50 $/MWh, 651 33.09 $/MWh, 818 21.05 $/MWh.

Reference changes (results/nyiso_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/ny_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.2988 | C | nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.1793 | 0.0738 | nyiso_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1126 per pair; mean 0.06212 (dt = 0.626 linear, 0.711 / -0.582 exact) | scalar | nyiso_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.08372 | scalar | nug uniform on [0.01, 0.3] (summer 16-19 zone fit: chi2/dof-scaled dchi2 <= 1 range; pooled fit: a choice), Delta = its sd (hi - lo) / sqrt(12); equal-fit refits <case>_buscorr_frac/adopted.parquet |
| tail | 1/ν per zone | 0.06011 | 0.291 | nyiso_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.02391 | 0.352 | nyiso_shape_tracking ewma 365 (target ii) |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.3761 at theta0, slope 0.0992 per unit t (analytic). Target: the sd of the mean over P = 55 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1126 × sqrt(0.291 + 0.709 / 55) = 0.06212; linear dt = 0.626; exact shifts for +Δz_mean / -Δz_mean: t = 0.711 / -0.582 (largest reachable change +0.1714 as beta -> 1, -0.3761 as beta -> 0); columns rho_up / rho_dn are the interval with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), (Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step 0.08372, on 20 common normals (seed [20261900, 13]) through the models at nug 0.03628 / 0.2037 (h = 0.08372, ell and beta interpolated in nug_grid.parquet); 40 extra OPF solves (0 s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise dominated in this many dimensions. The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.11 / 0.13 refits) with step 0.08372, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.3]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.3 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.32, spread 1.03, tail 2.34, skew 1.40, rho 0.61, nug 0.59, nug_up 0.59, nug_dn 0.59

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 32.7 ± 0.46 | 0.108 ± 2.9 (B² 0.0116 ± 0.61) | 0.699 ± 11 (B² 0.489 ± 16) | 0.204 ± 5.1 (B² 0.0417 ± 2.1) | B² -0.0176 ± 2.4, B < 2.19 | B² -0.0194 ± 0.53, B < 1.02 | B² -0.025 ± 0.68, B < 1.15 | B² -0.0167 ± 0.45, B < 0.944 | B² -6.37e-05 ± 0.00035, B < 0.0251 | 6.87 ± 58 (B² 47.2 ± 8e+02) | 4.12 ± 35 (B² 17 ± 2.9e+02) | 3.16 ± 27 (B² 9.95 ± 1.7e+02) |
| E[λ1493] | 31.9 ± 0.42 | 0.119 ± 2.2 (B² 0.0143 ± 0.51) | 0.79 ± 8.4 (B² 0.625 ± 13) | 0.151 ± 5.6 (B² 0.0227 ± 1.7) | B² -0.0189 ± 2, B < 2 | B² -0.0117 ± 0.44, B < 0.928 | B² -0.0151 ± 0.56, B < 1.05 | B² -0.0101 ± 0.38, B < 0.863 | 0.00126 ± 0.11 (B² 1.59e-06 ± 0.00029) | 6.98 ± 49 (B² 48.7 ± 6.8e+02) | 4.18 ± 29 (B² 17.5 ± 2.4e+02) | 3.2 ± 22 (B² 10.3 ± 1.4e+02) |
| E[λ651] | 33.5 ± 0.5 | 0.102 ± 3.5 (B² 0.0105 ± 0.72) | 0.571 ± 16 (B² 0.326 ± 18) | 0.25 ± 4.9 (B² 0.0627 ± 2.5) | B² -0.0164 ± 2.8, B < 2.38 | B² -0.0278 ± 0.62, B < 1.1 | B² -0.0358 ± 0.8, B < 1.25 | B² -0.024 ± 0.53, B < 1.02 | B² -0.000132 ± 0.00041, B < 0.0263 | 6.68 ± 69 (B² 44.6 ± 9.3e+02) | 4.01 ± 42 (B² 16.1 ± 3.3e+02) | 3.07 ± 32 (B² 9.44 ± 2e+02) |
| E[λ818] | 21.3 ± 0.14 | 0.444 ± 0.11 (B² 0.197 ± 0.098) | B² -0.885 ± 1, B < 1.09 | 0.227 ± 0.51 (B² 0.0517 ± 0.23) | B² -0.0305 ± 0.22, B < 0.644 | B² -0.0214 ± 0.042, B < 0.252 | B² -0.0275 ± 0.055, B < 0.286 | B² -0.0184 ± 0.037, B < 0.234 | 0.015 ± 0.029 (B² 0.000224 ± 0.00087) | B² -34.7 ± 61, B < 9.36 | B² -12.4 ± 22, B < 5.63 | B² -7.31 ± 13, B < 4.3 |
| P(λ1486>32.50) | 0.09 ± 0.014 | 0.00912 ± 0.058 (B² 8.32e-05 ± 0.0011) | B² -0.00227 ± 0.0085, B < 0.122 | B² -0.00115 ± 0.0014, B < 0.0416 | 0.058 ± 0.038 (B² 0.00336 ± 0.0044) | B² -0.000242 ± 0.0004, B < 0.0237 | B² -0.000312 ± 0.00052, B < 0.0269 | B² -0.000209 ± 0.00035, B < 0.022 | 6.59e-10 ± 6.7e+05 (B² 4.34e-19 ± 0.00088) | B² -0.248 ± 0.56, B < 0.936 | B² -0.0915 ± 0.2, B < 0.561 | B² -0.0532 ± 0.12, B < 0.43 |
| P(λ1493>31.50) | 0.1 ± 0.015 | 0.0352 ± 0.013 (B² 0.00124 ± 0.00095) | 0.0599 ± 0.092 (B² 0.00359 ± 0.011) | B² -0.000715 ± 0.0016, B < 0.0492 | B² -3.32e-05 ± 0.0026, B < 0.0715 | 0.0119 ± 0.019 (B² 0.000141 ± 0.00046) | 0.0135 ± 0.022 (B² 0.000182 ± 0.0006) | 0.011 ± 0.018 (B² 0.000122 ± 0.0004) | B² 0 ± 0, B < 0 | B² -0.399 ± 0.59, B < 0.88 | B² -0.144 ± 0.21, B < 0.528 | B² -0.0843 ± 0.12, B < 0.404 |
| P(λ651>33.39) | 0.0925 ± 0.015 | 0.0129 ± 0.045 (B² 0.000168 ± 0.0012) | 0.116 ± 0.074 (B² 0.0136 ± 0.017) | 0.00717 ± 0.1 (B² 5.14e-05 ± 0.0015) | B² -0.000501 ± 0.0025, B < 0.0675 | B² -0.000231 ± 0.00038, B < 0.0228 | B² -0.000298 ± 0.00048, B < 0.0259 | B² -0.0002 ± 0.00032, B < 0.0212 | 6.59e-10 ± 6.7e+05 (B² 4.34e-19 ± 0.00088) | B² -0.24 ± 0.57, B < 0.947 | B² -0.0885 ± 0.21, B < 0.568 | B² -0.0515 ± 0.12, B < 0.435 |
| P(λ818>22.82) | 0.09 ± 0.014 | 0.0427 ± 0.02 (B² 0.00183 ± 0.0017) | 0.0805 ± 0.077 (B² 0.00648 ± 0.012) | B² -0.0032 ± 0.0048, B < 0.0804 | B² -0.00346 ± 0.0049, B < 0.0793 | B² -0.000177 ± 0.0003, B < 0.0208 | B² -0.000228 ± 0.00039, B < 0.0236 | B² -0.000153 ± 0.00026, B < 0.0193 | 5.7e-10 ± 7.7e+05 (B² 3.25e-19 ± 0.00088) | B² -0.357 ± 0.55, B < 0.857 | B² -0.129 ± 0.2, B < 0.513 | B² -0.0755 ± 0.12, B < 0.393 |
| P(shed) | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[λ_up 1486] | 32.7 ± 0.46 | 0.108 ± 2.9 (B² 0.0116 ± 0.61) | 0.699 ± 11 (B² 0.489 ± 16) | 0.204 ± 5.1 (B² 0.0417 ± 2.1) | B² -0.0176 ± 2.4, B < 2.19 | B² -0.0194 ± 0.53, B < 1.02 | B² -0.025 ± 0.68, B < 1.15 | B² -0.0167 ± 0.45, B < 0.944 | B² -6.37e-05 ± 0.00035, B < 0.0251 | 6.87 ± 58 (B² 47.2 ± 8e+02) | 4.12 ± 35 (B² 17 ± 2.9e+02) | 3.16 ± 27 (B² 9.95 ± 1.7e+02) |
| E[λ_dn 1486] | 32.7 ± 0.46 | 0.108 ± 2.9 (B² 0.0116 ± 0.61) | 0.699 ± 11 (B² 0.489 ± 16) | 0.204 ± 5.1 (B² 0.0417 ± 2.1) | B² -0.0176 ± 2.4, B < 2.19 | B² -0.0194 ± 0.53, B < 1.02 | B² -0.025 ± 0.68, B < 1.15 | B² -0.0167 ± 0.45, B < 0.944 | B² -6.37e-05 ± 0.00035, B < 0.0251 | 6.87 ± 58 (B² 47.2 ± 8e+02) | 4.12 ± 35 (B² 17 ± 2.9e+02) | 3.16 ± 27 (B² 9.95 ± 1.7e+02) |
| E[λ_up−λ_dn 1486] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ1486−32.50)+] | 0.479 ± 0.46 | 0.119 ± 2.6 (B² 0.0143 ± 0.62) | 0.751 ± 10 (B² 0.564 ± 16) | 0.168 ± 6.1 (B² 0.0282 ± 2) | B² -0.0087 ± 2.4, B < 2.19 | B² -0.0145 ± 0.52, B < 1.02 | B² -0.0187 ± 0.68, B < 1.15 | B² -0.0125 ± 0.45, B < 0.945 | 1.65e-10 ± 5e+05 (B² 2.71e-20 ± 0.00017) | 6.34 ± 62 (B² 40.2 ± 7.9e+02) | 3.8 ± 37 (B² 14.4 ± 2.8e+02) | 2.91 ± 29 (B² 8.47 ± 1.7e+02) |
| E[(λ1493−31.50)+] | 0.448 ± 0.42 | 0.121 ± 2.1 (B² 0.0147 ± 0.52) | 0.732 ± 9 (B² 0.536 ± 13) | 0.15 ± 5.6 (B² 0.0226 ± 1.7) | 0.0563 ± 18 (B² 0.00317 ± 2) | B² -0.0132 ± 0.44, B < 0.927 | B² -0.0171 ± 0.56, B < 1.05 | B² -0.0114 ± 0.38, B < 0.862 | B² -9.76e-08 ± 0.00029, B < 0.024 | 6.07 ± 55 (B² 36.8 ± 6.6e+02) | 3.63 ± 33 (B² 13.2 ± 2.4e+02) | 2.78 ± 25 (B² 7.75 ± 1.4e+02) |
| E[(λ651−33.39)+] | 0.521 ± 0.5 | 0.123 ± 2.9 (B² 0.0152 ± 0.72) | 0.785 ± 12 (B² 0.616 ± 18) | 0.176 ± 6.8 (B² 0.0309 ± 2.4) | B² -0.0133 ± 2.8, B < 2.37 | B² -0.0157 ± 0.62, B < 1.1 | B² -0.0203 ± 0.79, B < 1.25 | B² -0.0136 ± 0.53, B < 1.02 | B² -2.07e-05 ± 0.00013, B < 0.0153 | 6.89 ± 67 (B² 47.4 ± 9.3e+02) | 4.13 ± 41 (B² 17 ± 3.3e+02) | 3.16 ± 31 (B² 9.99 ± 2e+02) |
| E[(λ818−22.82)+] | 0.114 ± 0.022 | 0.0437 ± 0.032 (B² 0.00191 ± 0.0028) | 0.0951 ± 0.13 (B² 0.00905 ± 0.025) | B² -0.00954 ± 0.014, B < 0.137 | B² -0.00861 ± 0.014, B < 0.142 | B² -2.87e-05 ± 0.00079, B < 0.0394 | B² -3.7e-05 ± 0.001, B < 0.0447 | B² -2.48e-05 ± 0.00068, B < 0.0366 | 3.31e-05 ± 0.0032 (B² 1.1e-09 ± 2.1e-07) | B² -0.935 ± 1.3, B < 1.31 | B² -0.336 ± 0.48, B < 0.785 | B² -0.197 ± 0.28, B < 0.601 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 2000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.6, sample 3.1, pilot 2.5, nug_pairs 0.4, solve 0.8, face 0.0, band 0.0, scan 25.7, nested 393.1
Nested stage: 1076 LP solves, of which 0 samples with more than 50 violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct).
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 5.8 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so the raw solver LMP saved in the sample files is not exactly reproducible there (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]); the capped price min(λ, VOLL) used by every statistic is the same for every optimal dual at a shedding bus.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Nested runs (true theta draws)

Outer law: tracker (--theta-law tracker; results/tracker_range/): bias centre theta0_b, bias range per zone Delta' (tracker error, sd units) = CAPITL 0.200, CENTRL 0.219, DUNWOD 0.161, GENESE 0.200, HUDVL 0.173, LONGIL 0.165, MHKVL 0.306, MILLWD 0.142, NORTH 0.394, NYC 0.166, WEST 0.185 (replaces the scalar yearly Delta_b); log s, 1/nu, g centred at theta0 + (tracked fit - raw fit): log_s [0.036, 0.047, 0.023, 0.023, 0.029, 0.02, 0.082, 0.038, 0.012, 0.022, 0.035]; inv_nu [0.002, 0.003, -0.016, -0.002, 0.019, -0.018, 0.005, 0.024, -0.017, 0.001, 0.004]; g [-0.007, -0.011, -0.005, -0.007, -0.013, -0.001, -0.017, -0.009, -0.004, -0.007, -0.003]; correlation, the other Deltas and L stay at their yearly values. The local B table above (delta.parquet) is at the yearly Deltas.

B = 16 parameter draws x samples per draw N = n0 + sum n_j of the shared design with nominal R_h = [12, 12, 20, 40] by stratum, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261900, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261900, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Same-zone errors drawn jointly (--corr-pairs log_s:inv_nu,bias:inv_nu) with r = {'log_s|inv_nu': -0.458, 'bias|inv_nu': -0.203} (cross-tracking corr.parquet, primary, target ii), marginals unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly (variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); single-group variants are unchanged. Correlated pairs are the default on both grids (--corr-pairs none gives independent draws). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se from the per-draw terms; T rows use v_jk of the jackknife in place of s2_b / R); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.3], not centred on nug0 = 0.12 (midpoint 0.155), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (1050 solves)

Stratified outer draws: the nested sd here has no se; the se of sigma_dist and the weighted mean are in the 'Stratified outer draws' table below.

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 32.7 ± 0.46 | 2.76 | 0.711 ± 11 | 32.8 – 42.8 | 31.6 – 33.9 | 2.13 | 1.58 |
| E[λ1493] | 31.9 ± 0.42 | 2.72 | 0.794 ± 8.5 | 32 – 41.9 | 30.6 – 33.2 | 2.13 | 1.57 |
| E[λ651] | 33.5 ± 0.5 | 2.8 | 0.596 ± 15 | 33.5 – 43.7 | 32.5 – 34.5 | 2.12 | 1.58 |
| E[λ818] | 21.3 ± 0.14 | 0.128 | nan | 20.7 – 22.2 | n/a | 0.118 | 0.372 |
| P(λ1486>32.50) | 0.09 ± 0.014 | 0 | nan | 0.0171 – 0.167 | n/a | 0.00267 | 0.0636 |
| P(λ1493>31.50) | 0.1 ± 0.015 | 0.0195 | 0.065 ± 0.088 | 0.0221 – 0.199 | -0.00691 – 0.207 | -0.008 | 0.047 |
| P(λ651>33.39) | 0.0925 ± 0.015 | 0 | 0.114 ± 0.076 | 0.00934 – 0.152 | -0.0954 – 0.28 | -0.0034 | 0.0716 |
| P(λ818>22.82) | 0.09 ± 0.014 | 0 | 0.0382 ± 0.19 | 0.0486 – 0.214 | 0.0271 – 0.153 | 0.0259 | 0.0524 |
| P(shed) | 0 ± 0 | 0.00123 | nan | 0.000153 – 0.00461 | n/a | 0.00104 | 0.000809 |
| E[λ_up 1486] | 32.7 ± 0.46 | 2.76 | 0.711 ± 11 | 32.8 – 42.8 | 31.6 – 33.9 | 2.13 | 1.58 |
| E[λ_dn 1486] | 32.7 ± 0.46 | 2.76 | 0.711 ± 11 | 32.8 – 42.8 | 31.6 – 33.9 | 2.13 | 1.58 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | 0 | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ1486−32.50)+] | 0.479 ± 0.46 | 2.77 | 0.764 ± 10 | 0.523 – 10.6 | -0.777 – 1.74 | 2.14 | 1.58 |
| E[(λ1493−31.50)+] | 0.448 ± 0.42 | 2.74 | 0.751 ± 8.9 | 0.518 – 10.4 | -0.787 – 1.68 | 2.12 | 1.57 |
| E[(λ651−33.39)+] | 0.521 ± 0.5 | 2.8 | 0.796 ± 12 | 0.543 – 10.7 | -0.788 – 1.83 | 2.15 | 1.58 |
| E[(λ818−22.82)+] | 0.114 ± 0.022 | 0.0338 | nan | 0.0808 – 0.384 | n/a | 0.0642 | 0.0781 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = [6, 6, 10, 20] from p_thetab (round(alpha R_h), alpha = 0.5, R_h = [12, 12, 20, 40] by stratum) shared by every test bus, and n_j = [[6, 6, 6, 6], [6, 6, 6, 6], [10, 10, 10, 10], [20, 20, 20, 20]] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = [30, 30, 50, 100] samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 9720 scan + 8000 pilot solves, 26 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 29, scan 1184, pilot 2000 (561 hits); test bus 1: K 29, scan 1228, pilot 2000 (666 hits); test bus 2: K 29, scan 1184, pilot 2000 (690 hits); test bus 3: K 15, scan 4640, pilot 2000 (631 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.46 (0.371) | 4.04 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ1486>32.50): 1.28 / 5.31 (P_b = 0 in 0 draws); λ1493>31.50): 2.53 / 8.73 (P_b = 0 in 0 draws); λ651>33.39): 1.13 / 4.35 (P_b = 0 in 0 draws); λ818>22.82): 2.88 / 6.37 (P_b = 0 in 0 draws) |


## Stratified outer draws

Design from the plain run results/ny_nested/mixbus_T_B2000_ml (2000 draws, latent draws rebuilt by plain_latent and checked against its params): u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed), T(λ1486>32.49), T(λ1493>31.50), T(λ651>33.38), T(λ818>22.82) on the five params, mapped to the latent by outer_is.latent_gradient); squared weights of u by group bias 0.504, spread 0.128, tail 0.143, skew 0.161, rho 0.064. 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), z drawn by outer_strata.stratified_z (seed [20261900, 31, v], interleaved), inner seeds [20261900, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed) of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = [2, 3, 4, 7], R_h = [12, 12, 20, 40] nominal (1050 solves). Weights W_h / n_h; se by bootstrap within strata (1000, seed [20261900, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.

| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |
|---|---|---|---|---|
| E[λ1486] | 16 | 34.9 ± 0.71 | 2.76 ± 1.1 | 42.8 ± 3.3 |
| E[λ1493] | 16 | 34.1 ± 0.71 | 2.72 ± 1.1 | 41.9 ± 3.4 |
| E[λ651] | 16 | 35.6 ± 0.7 | 2.8 ± 1.1 | 43.7 ± 3.4 |
| E[λ818] | 16 | 21.5 ± 0.086 | 0.128 ± 0.11 | 22.2 ± 0.21 |
| P(λ1486>32.50) | 16 | 0.0927 ± 0.0083 | 0 ± 0.002 | 0.167 ± 0.0094 |
| P(λ1493>31.50) | 16 | 0.092 ± 0.014 | 0.0195 ± 0.013 | 0.199 ± 0.036 |
| P(λ651>33.39) | 16 | 0.0891 ± 0.011 | 0 ± 0.00099 | 0.152 ± 0.01 |
| P(λ818>22.82) | 16 | 0.116 ± 0.01 | 0 ± 0.01 | 0.214 ± 0.024 |
| P(shed) | 16 | 0.00104 ± 0.00033 | 0.00123 ± 0.00059 | 0.00461 ± 0.0017 |
| E[λ_up 1486] | 16 | 34.9 ± 0.68 | 2.76 ± 1.1 | 42.8 ± 3.2 |
| E[λ_dn 1486] | 16 | 34.9 ± 0.72 | 2.76 ± 1.2 | 42.8 ± 3.5 |
| E[λ_up−λ_dn 1486] | 16 | 0 ± 0 | 0 ± 0 | 0 ± 0 |
| E[(λ1486−32.50)+] | 16 | 2.62 ± 0.71 | 2.77 ± 1.1 | 10.6 ± 3.4 |
| E[(λ1493−31.50)+] | 16 | 2.57 ± 0.7 | 2.74 ± 1.2 | 10.4 ± 3.4 |
| E[(λ651−33.39)+] | 16 | 2.67 ± 0.7 | 2.8 ± 1.1 | 10.7 ± 3.4 |
| E[(λ818−22.82)+] | 16 | 0.178 ± 0.019 | 0.0338 ± 0.025 | 0.384 ± 0.061 |
| T(λ1486>32.50) | 16 | 52.2 ± 12 | 0 ± 6.5 | 169 ± 33 |
| T(λ1493>31.50) | 16 | 59.8 ± 8.2 | 0 ± 8.7 | 136 ± 17 |
| T(λ651>33.39) | 16 | 69 ± 17 | 33.6 ± 17 | 265 ± 53 |
| T(λ818>22.82) | 16 | 24.3 ± 0.12 | 0.269 ± 0.16 | 24.8 ± 0.2 |
