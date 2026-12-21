# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (3.01 ms OPF time per sample, 3.01 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 13; 2000 LP solves of which 0 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 2.5 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples. Scarcity pricing (lmpsens.dcopf.Scarcity), unweighted theta0 samples: reserve price > 0 in 169, reserve shortfall below the requirement in 169, line-limit overload in 10 of them.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation exp_sharez_nug (ell 244.4 km, per-zone beta 0.193-0.944, nug 0.12 (a choice), refitted at fixed nug, results/ny_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh, 651 33.09 $/MWh, 818 20.79 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.32 $/MWh, 1493 31.50 $/MWh, 651 33.09 $/MWh, 818 22.03 $/MWh.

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
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), (Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step 0.08372, on 100 common normals (seed [20261900, 13]) through the models at nug 0.03628 / 0.2037 (h = 0.08372, ell and beta interpolated in nug_grid.parquet); 200 extra OPF solves (1 s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise dominated in this many dimensions. The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.11 / 0.13 refits) with step 0.08372, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.3]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.3 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 2.14, spread 1.69, tail 2.85, skew 1.49, rho 0.87, nug 0.54, nug_up 0.54, nug_dn 0.54

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 63.9 ± 3.4 | 21.1 ± 5.8 (B² 446 ± 2.4e+02) | B² -82.1 ± 4.4e+02, B < 28.3 | B² -142 ± 4.6e+02, B < 27.8 | B² -75.4 ± 2.7e+02, B < 21.4 | B² -13.4 ± 19, B < 4.96 | B² -17.3 ± 24, B < 5.63 | B² -11.6 ± 16, B < 4.61 | B² -0.341 ± 1.1, B < 1.35 | B² -9.7e+03 ± 1.8e+04, B < 164 | B² -3.58e+03 ± 6.6e+03, B < 98 | B² -2.08e+03 ± 3.9e+03, B < 75.2 |
| E[λ1493] | 63 ± 3.3 | 21.1 ± 5.7 (B² 444 ± 2.4e+02) | B² -78.9 ± 4.4e+02, B < 28.2 | B² -135 ± 4.5e+02, B < 27.8 | B² -71.6 ± 2.6e+02, B < 21.4 | B² -13.2 ± 19, B < 4.92 | B² -17.1 ± 24, B < 5.59 | B² -11.4 ± 16, B < 4.58 | B² -0.345 ± 1.1, B < 1.35 | B² -9.76e+03 ± 1.8e+04, B < 163 | B² -3.6e+03 ± 6.5e+03, B < 97.4 | B² -2.1e+03 ± 3.8e+03, B < 74.7 |
| E[λ651] | 64.7 ± 3.4 | 21.1 ± 5.8 (B² 447 ± 2.4e+02) | B² -85.1 ± 4.4e+02, B < 28.3 | B² -149 ± 4.6e+02, B < 27.8 | B² -78.9 ± 2.7e+02, B < 21.3 | B² -13.6 ± 19, B < 4.99 | B² -17.5 ± 25, B < 5.67 | B² -11.7 ± 17, B < 4.64 | B² -0.337 ± 1.1, B < 1.35 | B² -9.63e+03 ± 1.8e+04, B < 165 | B² -3.56e+03 ± 6.6e+03, B < 98.6 | B² -2.07e+03 ± 3.9e+03, B < 75.6 |
| E[λ818] | 50.4 ± 2.9 | 17.2 ± 3.8 (B² 297 ± 1.3e+02) | B² -88.9 ± 3.3e+02, B < 23.9 | 7.4 ± 14 (B² 54.8 ± 2.1e+02) | B² -15.3 ± 1.5e+02, B < 16.8 | B² -5.96 ± 13, B < 4.48 | B² -7.68 ± 17, B < 5.09 | B² -5.15 ± 11, B < 4.17 | B² -0.391 ± 1.1, B < 1.32 | B² -4.51e+03 ± 1.4e+04, B < 155 | B² -1.72e+03 ± 5.2e+03, B < 92.8 | B² -994 ± 3e+03, B < 71.2 |
| P(λ1486>32.59) | 0.097 ± 0.0066 | 0.0467 ± 0.0079 (B² 0.00218 ± 0.00074) | B² -0.00104 ± 0.0019, B < 0.0516 | B² -7.39e-05 ± 0.00079, B < 0.0387 | B² -0.000574 ± 0.00074, B < 0.0299 | B² -3.16e-05 ± 6.4e-05, B < 0.00985 | B² -4.07e-05 ± 8.3e-05, B < 0.0112 | B² -2.73e-05 ± 5.6e-05, B < 0.00916 | B² -5.05e-05 ± 0.00011, B < 0.0128 | B² -0.0308 ± 0.093, B < 0.395 | B² -0.0116 ± 0.034, B < 0.236 | B² -0.0067 ± 0.02, B < 0.181 |
| P(λ1493>31.50) | 0.0955 ± 0.0066 | 0.0483 ± 0.008 (B² 0.00234 ± 0.00077) | B² -0.000673 ± 0.0019, B < 0.0553 | B² -0.000106 ± 0.00078, B < 0.0381 | B² -0.000542 ± 0.00073, B < 0.0304 | B² -3.46e-05 ± 6.3e-05, B < 0.00961 | B² -4.46e-05 ± 8.2e-05, B < 0.0109 | B² -2.99e-05 ± 5.5e-05, B < 0.00893 | B² -5.05e-05 ± 0.00011, B < 0.0128 | B² -0.0327 ± 0.093, B < 0.392 | B² -0.0123 ± 0.033, B < 0.234 | B² -0.00711 ± 0.02, B < 0.179 |
| P(λ651>33.63) | 0.1 ± 0.0067 | 0.0439 ± 0.0081 (B² 0.00193 ± 0.00071) | B² -0.000954 ± 0.0018, B < 0.0524 | 0.00987 ± 0.04 (B² 9.74e-05 ± 0.00079) | B² -0.000524 ± 0.00076, B < 0.0316 | B² -2.82e-05 ± 6.7e-05, B < 0.0103 | B² -3.64e-05 ± 8.7e-05, B < 0.0117 | B² -2.44e-05 ± 5.8e-05, B < 0.00958 | 0.00711 ± 0.0086 (B² 5.05e-05 ± 0.00012) | B² -0.0508 ± 0.095, B < 0.374 | B² -0.0187 ± 0.034, B < 0.223 | B² -0.0109 ± 0.02, B < 0.171 |
| P(λ818>24.57) | 0.0975 ± 0.0066 | 0.0563 ± 0.0081 (B² 0.00317 ± 0.00092) | B² -0.00078 ± 0.0019, B < 0.0548 | B² -0.000603 ± 0.00091, B < 0.0348 | B² -0.000887 ± 0.00082, B < 0.0273 | B² -3.36e-05 ± 6.3e-05, B < 0.00959 | B² -4.33e-05 ± 8.1e-05, B < 0.0109 | B² -2.9e-05 ± 5.4e-05, B < 0.00891 | 2.1e-10 ± 8.4e+04 (B² 4.4e-20 ± 3.5e-05) | B² -0.0183 ± 0.099, B < 0.425 | B² -0.00729 ± 0.036, B < 0.253 | B² -0.00416 ± 0.021, B < 0.194 |
| P(shed) | 0.001 ± 0.00071 | 0.00206 ± 0.0035 (B² 4.24e-06 ± 1.4e-05) | 0.00429 ± 0.0067 (B² 1.84e-05 ± 5.8e-05) | 0.00603 ± 0.01 (B² 3.64e-05 ± 0.00012) | 0.00455 ± 0.0069 (B² 2.07e-05 ± 6.3e-05) | 0.00087 ± 0.001 (B² 7.57e-07 ± 1.8e-06) | 0.000988 ± 0.0012 (B² 9.76e-07 ± 2.3e-06) | 0.000809 ± 0.00095 (B² 6.54e-07 ± 1.5e-06) | B² 0 ± 0, B < 0 | 0.021 ± 0.028 (B² 0.000441 ± 0.0012) | 0.0127 ± 0.017 (B² 0.000161 ± 0.00043) | 0.00969 ± 0.013 (B² 9.39e-05 ± 0.00025) |
| E[λ_up 1486] | 63.9 ± 3.4 | 21.1 ± 5.8 (B² 446 ± 2.4e+02) | B² -82.1 ± 4.4e+02, B < 28.3 | B² -142 ± 4.6e+02, B < 27.8 | B² -75.4 ± 2.7e+02, B < 21.4 | B² -13.4 ± 19, B < 4.96 | B² -17.3 ± 24, B < 5.63 | B² -11.6 ± 16, B < 4.61 | B² -0.341 ± 1.1, B < 1.35 | B² -9.7e+03 ± 1.8e+04, B < 164 | B² -3.58e+03 ± 6.6e+03, B < 98 | B² -2.08e+03 ± 3.9e+03, B < 75.2 |
| E[λ_dn 1486] | 63.9 ± 3.4 | 21.1 ± 5.8 (B² 446 ± 2.4e+02) | B² -82.1 ± 4.4e+02, B < 28.3 | B² -142 ± 4.6e+02, B < 27.8 | B² -75.4 ± 2.7e+02, B < 21.4 | B² -13.4 ± 19, B < 4.96 | B² -17.3 ± 24, B < 5.63 | B² -11.6 ± 16, B < 4.61 | B² -0.341 ± 1.1, B < 1.35 | B² -9.7e+03 ± 1.8e+04, B < 164 | B² -3.58e+03 ± 6.6e+03, B < 98 | B² -2.08e+03 ± 3.9e+03, B < 75.2 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ1486−32.59)+] | 31.6 ± 3.4 | 21.1 ± 5.8 (B² 446 ± 2.4e+02) | B² -82 ± 4.4e+02, B < 28.3 | B² -142 ± 4.6e+02, B < 27.8 | B² -75.4 ± 2.7e+02, B < 21.4 | B² -13.4 ± 19, B < 4.96 | B² -17.3 ± 24, B < 5.63 | B² -11.6 ± 16, B < 4.61 | B² -0.342 ± 1.1, B < 1.35 | B² -9.7e+03 ± 1.8e+04, B < 164 | B² -3.58e+03 ± 6.6e+03, B < 97.9 | B² -2.08e+03 ± 3.9e+03, B < 75.1 |
| E[(λ1493−31.50)+] | 31.5 ± 3.3 | 21.1 ± 5.7 (B² 444 ± 2.4e+02) | B² -79 ± 4.4e+02, B < 28.2 | B² -135 ± 4.5e+02, B < 27.8 | B² -71.7 ± 2.6e+02, B < 21.4 | B² -13.2 ± 19, B < 4.92 | B² -17.1 ± 24, B < 5.59 | B² -11.4 ± 16, B < 4.58 | B² -0.345 ± 1.1, B < 1.35 | B² -9.76e+03 ± 1.8e+04, B < 163 | B² -3.6e+03 ± 6.5e+03, B < 97.4 | B² -2.1e+03 ± 3.8e+03, B < 74.7 |
| E[(λ651−33.63)+] | 31.7 ± 3.4 | 21.2 ± 5.8 (B² 447 ± 2.4e+02) | B² -85 ± 4.4e+02, B < 28.3 | B² -149 ± 4.6e+02, B < 27.8 | B² -78.9 ± 2.7e+02, B < 21.3 | B² -13.6 ± 19, B < 4.99 | B² -17.5 ± 25, B < 5.66 | B² -11.7 ± 17, B < 4.64 | B² -0.338 ± 1.1, B < 1.35 | B² -9.63e+03 ± 1.8e+04, B < 165 | B² -3.56e+03 ± 6.6e+03, B < 98.5 | B² -2.07e+03 ± 3.9e+03, B < 75.5 |
| E[(λ818−24.57)+] | 28.8 ± 2.9 | 16.8 ± 3.8 (B² 283 ± 1.3e+02) | B² -86.3 ± 3.3e+02, B < 23.8 | 7.45 ± 14 (B² 55.5 ± 2.1e+02) | B² -13.7 ± 1.5e+02, B < 16.7 | B² -5.95 ± 13, B < 4.45 | B² -7.67 ± 17, B < 5.06 | B² -5.14 ± 11, B < 4.14 | B² -0.325 ± 1.1, B < 1.34 | B² -4.42e+03 ± 1.4e+04, B < 155 | B² -1.69e+03 ± 5.1e+03, B < 92.3 | B² -975 ± 3e+03, B < 70.9 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 2000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.7, sample 15.2, pilot 2.5, nug_pairs 0.9, solve 6.0, face 0.0, band 0.0, scan 52.1, nested 493.6
Nested stage: 1077 LP solves, of which 1 samples with more than 50 violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct). Scarcity pricing, unweighted inner samples: reserve price > 0 in 467, reserve shortfall in 467, line overload in 122.
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 20.8 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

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
| E[λ1486] | 63.9 ± 3.4 | 15 | 11.5 ± 32 | 44.3 – 94.7 | 45 – 82.8 | -1.61 | 10.9 |
| E[λ1493] | 63 ± 3.3 | 15 | 12 ± 30 | 43.5 – 93.9 | 43.2 – 82.8 | -1.57 | 10.8 |
| E[λ651] | 64.7 ± 3.4 | 15.1 | 11 ± 33 | 45 – 95.5 | 46.7 – 82.8 | -1.65 | 10.9 |
| E[λ818] | 50.4 ± 2.9 | 14.5 | 15.5 ± 14 | 32.8 – 83.7 | 24.8 – 75.9 | -0.124 | 10.5 |
| P(λ1486>32.59) | 0.097 ± 0.0066 | 0 | 0.0202 ± 0.056 | 0.0411 – 0.215 | 0.0637 – 0.13 | 0.0305 | 0.0529 |
| P(λ1493>31.50) | 0.0955 ± 0.0066 | 0.0413 | 0.0305 ± 0.037 | 0.0396 – 0.215 | 0.0453 – 0.146 | 0.0203 | 0.0416 |
| P(λ651>33.63) | 0.1 ± 0.0067 | 0 | 0.0239 ± 0.047 | 0.0407 – 0.215 | 0.0607 – 0.139 | 0.0269 | 0.053 |
| P(λ818>24.57) | 0.0975 ± 0.0066 | 0.0225 | 0.0294 ± 0.041 | 0.0351 – 0.169 | 0.0491 – 0.146 | 0.00378 | 0.0348 |
| P(shed) | 0.001 ± 0.00071 | 0.000256 | 0.00897 ± 0.0085 | -0.00011 – 0.00121 | -0.0138 – 0.0158 | -0.000735 | 0.000304 |
| E[λ_up 1486] | 63.9 ± 3.4 | 15 | 11.5 ± 32 | 44.3 – 94.7 | 45 – 82.8 | -1.61 | 10.9 |
| E[λ_dn 1486] | 63.9 ± 3.4 | 15 | 11.5 ± 32 | 44.3 – 94.7 | 45 – 82.8 | -1.61 | 10.9 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | 0 | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ1486−32.59)+] | 31.6 ± 3.4 | 15 | 11.5 ± 32 | 12 – 62.4 | 12.7 – 50.6 | -1.61 | 10.8 |
| E[(λ1493−31.50)+] | 31.5 ± 3.3 | 15 | 12 ± 30 | 12 – 62.4 | 11.7 – 51.4 | -1.57 | 10.8 |
| E[(λ651−33.63)+] | 31.7 ± 3.4 | 15.1 | 11 ± 33 | 12 – 62.3 | 13.6 – 49.8 | -1.64 | 10.9 |
| E[(λ818−24.57)+] | 28.8 ± 2.9 | 14.5 | 15.2 ± 14 | 11.3 – 61.9 | 3.72 – 53.9 | -0.306 | 10.5 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = [6, 6, 10, 20] from p_thetab (round(alpha R_h), alpha = 0.5, R_h = [12, 12, 20, 40] by stratum) shared by every test bus, and n_j = [[6, 6, 6, 6], [6, 6, 6, 6], [10, 10, 10, 10], [20, 20, 20, 20]] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = [30, 30, 50, 100] samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 23200 scan + 8000 pilot solves, 52 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 34, scan 5416, pilot 2000 (637 hits); test bus 1: K 34, scan 5416, pilot 2000 (620 hits); test bus 2: K 34, scan 5416, pilot 2000 (655 hits); test bus 3: K 34, scan 5468, pilot 2000 (611 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.505 (0.422) | 3.81 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ1486>32.59): 1.9 / 13 (P_b = 0 in 0 draws); λ1493>31.50): 3.53 / 15.1 (P_b = 0 in 0 draws); λ651>33.63): 1.9 / 13 (P_b = 0 in 0 draws); λ818>24.57): 4.08 / 14.5 (P_b = 0 in 0 draws) |


## Stratified outer draws

Design from the plain run results/ny_nested/mixbus_T_B2000_ml (2000 draws, latent draws rebuilt by plain_latent and checked against its params): u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed), T(λ1486>32.49), T(λ1493>31.50), T(λ651>33.38), T(λ818>22.82) on the five params, mapped to the latent by outer_is.latent_gradient); squared weights of u by group bias 0.504, spread 0.128, tail 0.143, skew 0.161, rho 0.064. 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), z drawn by outer_strata.stratified_z (seed [20261900, 31, v], interleaved), inner seeds [20261900, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed) of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = [2, 3, 4, 7], R_h = [12, 12, 20, 40] nominal (1050 solves). Weights W_h / n_h; se by bootstrap within strata (1000, seed [20261900, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.

| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |
|---|---|---|---|---|
| E[λ1486] | 16 | 62.3 ± 3.9 | 15 ± 2.6 | 94.7 ± 3.2 |
| E[λ1493] | 16 | 61.5 ± 3.9 | 15 ± 2.8 | 93.9 ± 3.8 |
| E[λ651] | 16 | 63.1 ± 3.9 | 15.1 ± 2.9 | 95.5 ± 4 |
| E[λ818] | 16 | 50.2 ± 3.8 | 14.5 ± 2.7 | 83.7 ± 4.5 |
| P(λ1486>32.59) | 16 | 0.128 ± 0.011 | 0 ± 0.011 | 0.215 ± 0.023 |
| P(λ1493>31.50) | 16 | 0.116 ± 0.014 | 0.0413 ± 0.015 | 0.215 ± 0.022 |
| P(λ651>33.63) | 16 | 0.127 ± 0.01 | 0 ± 0.011 | 0.215 ± 0.021 |
| P(λ818>24.57) | 16 | 0.101 ± 0.0089 | 0.0225 ± 0.012 | 0.169 ± 0.011 |
| P(shed) | 16 | 0.000265 ± 7.8e-05 | 0.000256 ± 0.00011 | 0.00121 ± 0.00027 |
| E[λ_up 1486] | 16 | 62.3 ± 3.9 | 15 ± 2.7 | 94.7 ± 3.5 |
| E[λ_dn 1486] | 16 | 62.3 ± 4 | 15 ± 2.7 | 94.7 ± 3.7 |
| E[λ_up−λ_dn 1486] | 16 | 0 ± 0 | 0 ± 0 | 0 ± 0 |
| E[(λ1486−32.59)+] | 16 | 30 ± 4.1 | 15 ± 2.8 | 62.4 ± 3.9 |
| E[(λ1493−31.50)+] | 16 | 30 ± 4 | 15 ± 2.8 | 62.4 ± 4 |
| E[(λ651−33.63)+] | 16 | 30 ± 4 | 15.1 ± 2.7 | 62.3 ± 3.7 |
| E[(λ818−24.57)+] | 16 | 28.5 ± 3.9 | 14.5 ± 2.8 | 61.9 ± 4.7 |
| T(λ1486>32.59) | 16 | 243 ± 16 | 88.8 ± 25 | 454 ± 38 |
| T(λ1493>31.50) | 16 | 273 ± 21 | 0 ± 34 | 451 ± 37 |
| T(λ651>33.63) | 16 | 247 ± 18 | 98.9 ± 27 | 484 ± 54 |
| T(λ818>24.57) | 16 | 273 ± 20 | 0 ± 24 | 462 ± 38 |
