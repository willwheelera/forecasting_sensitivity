# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 400 samples (4.06 ms OPF time per sample, 4.06 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 13; 400 LP solves of which 0 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 4.1 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples. Scarcity pricing (lmpsens.dcopf.Scarcity), unweighted theta0 samples: reserve price > 0 in 36, reserve shortfall below the requirement in 36, line-limit overload in 1 of them.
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
| E[λ1486] | 60.2 ± 6.3 | 14.6 ± 7.7 (B² 213 ± 2.2e+02) | B² -271 ± 1.6e+03, B < 53.9 | 18.2 ± 18 (B² 332 ± 6.7e+02) | 9.75 ± 32 (B² 95 ± 6.2e+02) | B² -14.8 ± 70, B < 11.2 | B² -19.1 ± 90, B < 12.7 | B² -12.8 ± 60, B < 10.4 | 0.168 ± 4.3 (B² 0.0282 ± 1.5) | B² -8.17e+04 ± 1.2e+05, B < 398 | B² -2.96e+04 ± 4.3e+04, B < 239 | B² -1.73e+04 ± 2.5e+04, B < 183 |
| E[λ1493] | 59.4 ± 6.3 | 14.6 ± 7.6 (B² 213 ± 2.2e+02) | B² -282 ± 1.6e+03, B < 53.7 | 18.2 ± 18 (B² 331 ± 6.7e+02) | 9.62 ± 32 (B² 92.6 ± 6.2e+02) | B² -15.1 ± 69, B < 11.1 | B² -19.4 ± 89, B < 12.6 | B² -13 ± 60, B < 10.3 | 0.174 ± 4.2 (B² 0.0301 ± 1.5) | B² -8.14e+04 ± 1.2e+05, B < 397 | B² -2.95e+04 ± 4.3e+04, B < 238 | B² -1.73e+04 ± 2.5e+04, B < 182 |
| E[λ651] | 61 ± 6.3 | 14.6 ± 7.7 (B² 213 ± 2.2e+02) | B² -261 ± 1.6e+03, B < 54.1 | 18.2 ± 18 (B² 333 ± 6.7e+02) | 9.87 ± 31 (B² 97.4 ± 6.2e+02) | B² -14.5 ± 70, B < 11.2 | B² -18.8 ± 90, B < 12.7 | B² -12.6 ± 61, B < 10.4 | 0.163 ± 4.5 (B² 0.0264 ± 1.4) | B² -8.19e+04 ± 1.2e+05, B < 399 | B² -2.97e+04 ± 4.4e+04, B < 240 | B² -1.74e+04 ± 2.6e+04, B < 184 |
| E[λ818] | 48.8 ± 6.1 | 14.6 ± 7.6 (B² 212 ± 2.2e+02) | B² -430 ± 1.5e+03, B < 51.2 | 17.8 ± 19 (B² 318 ± 6.6e+02) | 7.76 ± 39 (B² 60.2 ± 6.1e+02) | B² -18.6 ± 64, B < 10.5 | B² -24 ± 83, B < 11.9 | B² -16.1 ± 56, B < 9.76 | 0.232 ± 3.2 (B² 0.054 ± 1.5) | B² -7.86e+04 ± 1.1e+05, B < 383 | B² -2.84e+04 ± 4.1e+04, B < 230 | B² -1.67e+04 ± 2.4e+04, B < 176 |
| P(λ1486>32.94) | 0.0925 ± 0.015 | 0.0442 ± 0.018 (B² 0.00196 ± 0.0016) | B² -0.00395 ± 0.0091, B < 0.12 | B² -0.00229 ± 0.004, B < 0.076 | B² -0.00235 ± 0.0043, B < 0.0795 | 0.0126 ± 0.024 (B² 0.000158 ± 0.00061) | 0.0143 ± 0.028 (B² 0.000204 ± 0.00079) | 0.0117 ± 0.023 (B² 0.000137 ± 0.00053) | 8.71e-10 ± 5.1e+05 (B² 7.59e-19 ± 0.00088) | B² -0.312 ± 0.57, B < 0.915 | B² -0.114 ± 0.21, B < 0.547 | B² -0.0666 ± 0.12, B < 0.42 |
| P(λ1493>32.07) | 0.0925 ± 0.015 | 0.0442 ± 0.018 (B² 0.00196 ± 0.0016) | B² -0.00395 ± 0.0091, B < 0.12 | B² -0.00229 ± 0.004, B < 0.076 | B² -0.00235 ± 0.0043, B < 0.0795 | 0.0126 ± 0.024 (B² 0.000158 ± 0.00061) | 0.0143 ± 0.028 (B² 0.000204 ± 0.00079) | 0.0117 ± 0.023 (B² 0.000137 ± 0.00053) | 8.71e-10 ± 5.1e+05 (B² 7.59e-19 ± 0.00088) | B² -0.312 ± 0.57, B < 0.915 | B² -0.114 ± 0.21, B < 0.547 | B² -0.0666 ± 0.12, B < 0.42 |
| P(λ651>33.76) | 0.0925 ± 0.015 | 0.0442 ± 0.018 (B² 0.00196 ± 0.0016) | B² -0.00395 ± 0.0091, B < 0.12 | B² -0.00229 ± 0.004, B < 0.076 | B² -0.00235 ± 0.0043, B < 0.0795 | 0.0126 ± 0.024 (B² 0.000158 ± 0.00061) | 0.0143 ± 0.028 (B² 0.000204 ± 0.00079) | 0.0117 ± 0.023 (B² 0.000137 ± 0.00053) | 8.71e-10 ± 5.1e+05 (B² 7.59e-19 ± 0.00088) | B² -0.312 ± 0.57, B < 0.915 | B² -0.114 ± 0.21, B < 0.547 | B² -0.0666 ± 0.12, B < 0.42 |
| P(λ818>24.57) | 0.1 ± 0.015 | 0.0472 ± 0.019 (B² 0.00223 ± 0.0018) | B² -0.00297 ± 0.01, B < 0.133 | B² -0.00405 ± 0.0046, B < 0.0713 | B² -0.00161 ± 0.0046, B < 0.0877 | 0.0136 ± 0.024 (B² 0.000184 ± 0.00065) | 0.0154 ± 0.027 (B² 0.000238 ± 0.00084) | 0.0126 ± 0.022 (B² 0.000159 ± 0.00057) | 8.71e-10 ± 5.1e+05 (B² 7.59e-19 ± 0.00088) | B² -0.227 ± 0.61, B < 0.994 | B² -0.0848 ± 0.22, B < 0.594 | B² -0.0492 ± 0.13, B < 0.455 |
| P(shed) | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[λ_up 1486] | 60.2 ± 6.3 | 14.6 ± 7.7 (B² 213 ± 2.2e+02) | B² -271 ± 1.6e+03, B < 53.9 | 18.2 ± 18 (B² 332 ± 6.7e+02) | 9.75 ± 32 (B² 95 ± 6.2e+02) | B² -14.8 ± 70, B < 11.2 | B² -19.1 ± 90, B < 12.7 | B² -12.8 ± 60, B < 10.4 | 0.168 ± 4.3 (B² 0.0282 ± 1.5) | B² -8.17e+04 ± 1.2e+05, B < 398 | B² -2.96e+04 ± 4.3e+04, B < 239 | B² -1.73e+04 ± 2.5e+04, B < 183 |
| E[λ_dn 1486] | 60.2 ± 6.3 | 14.6 ± 7.7 (B² 213 ± 2.2e+02) | B² -271 ± 1.6e+03, B < 53.9 | 18.2 ± 18 (B² 332 ± 6.7e+02) | 9.75 ± 32 (B² 95 ± 6.2e+02) | B² -14.8 ± 70, B < 11.2 | B² -19.1 ± 90, B < 12.7 | B² -12.8 ± 60, B < 10.4 | 0.168 ± 4.3 (B² 0.0282 ± 1.5) | B² -8.17e+04 ± 1.2e+05, B < 398 | B² -2.96e+04 ± 4.3e+04, B < 239 | B² -1.73e+04 ± 2.5e+04, B < 183 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ1486−32.94)+] | 27.9 ± 6.3 | 14.6 ± 7.7 (B² 212 ± 2.2e+02) | B² -272 ± 1.6e+03, B < 53.8 | 18.2 ± 18 (B² 333 ± 6.7e+02) | 9.78 ± 31 (B² 95.7 ± 6.1e+02) | B² -14.8 ± 70, B < 11.2 | B² -19.1 ± 90, B < 12.7 | B² -12.8 ± 60, B < 10.4 | 2.36e-08 ± 2.9e+07 (B² 5.55e-16 ± 1.4) | B² -8.16e+04 ± 1.2e+05, B < 398 | B² -2.95e+04 ± 4.3e+04, B < 239 | B² -1.73e+04 ± 2.5e+04, B < 183 |
| E[(λ1493−32.07)+] | 27.9 ± 6.3 | 14.5 ± 7.6 (B² 212 ± 2.2e+02) | B² -284 ± 1.6e+03, B < 53.6 | 18.2 ± 18 (B² 332 ± 6.6e+02) | 9.64 ± 32 (B² 92.9 ± 6.1e+02) | B² -15.1 ± 69, B < 11.1 | B² -19.4 ± 89, B < 12.6 | B² -13 ± 60, B < 10.3 | B² 0 ± 1.4, B < 1.66 | B² -8.14e+04 ± 1.2e+05, B < 397 | B² -2.95e+04 ± 4.3e+04, B < 238 | B² -1.73e+04 ± 2.5e+04, B < 182 |
| E[(λ651−33.76)+] | 27.9 ± 6.3 | 14.6 ± 7.7 (B² 212 ± 2.2e+02) | B² -260 ± 1.6e+03, B < 54 | 18.3 ± 18 (B² 333 ± 6.7e+02) | 9.92 ± 31 (B² 98.5 ± 6.2e+02) | B² -14.6 ± 70, B < 11.2 | B² -18.8 ± 90, B < 12.7 | B² -12.6 ± 60, B < 10.4 | 3.65e-08 ± 1.8e+07 (B² 1.33e-15 ± 1.3) | B² -8.17e+04 ± 1.2e+05, B < 399 | B² -2.96e+04 ± 4.3e+04, B < 239 | B² -1.73e+04 ± 2.5e+04, B < 183 |
| E[(λ818−24.57)+] | 27.2 ± 6.1 | 14.2 ± 7.6 (B² 200 ± 2.1e+02) | B² -443 ± 1.5e+03, B < 50.8 | 18 ± 18 (B² 324 ± 6.6e+02) | 7.48 ± 40 (B² 56 ± 6e+02) | B² -18.9 ± 64, B < 10.4 | B² -24.4 ± 82, B < 11.8 | B² -16.4 ± 55, B < 9.68 | B² -4.44e-16 ± 1.3, B < 1.61 | B² -7.8e+04 ± 1.1e+05, B < 380 | B² -2.82e+04 ± 4e+04, B < 228 | B² -1.65e+04 ± 2.4e+04, B < 175 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 2000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.8, sample 4.3, pilot 4.1, nug_pairs 0.5, solve 1.6, face 0.0, band 0.0, scan 65.5, nested 523.9
Nested stage: 1078 LP solves, of which 1 samples with more than 50 violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct). Scarcity pricing, unweighted inner samples: reserve price > 0 in 467, reserve shortfall in 467, line overload in 121.
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 8.5 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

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
| E[λ1486] | 60.2 ± 6.3 | 14.4 | 18.8 ± 49 | 44.5 – 94.4 | 29.3 – 91.2 | 3.04 | 10.6 |
| E[λ1493] | 59.4 ± 6.3 | 14.3 | 18.4 ± 50 | 43.7 – 93.4 | 29.1 – 89.7 | 3.02 | 10.6 |
| E[λ651] | 61 ± 6.3 | 14.4 | 19.2 ± 48 | 45.3 – 95.3 | 29.5 – 92.5 | 3.06 | 10.6 |
| E[λ818] | 48.8 ± 6.1 | 13.7 | 11.9 ± 75 | 33 – 82.5 | 29.2 – 68.4 | 2.43 | 10.5 |
| P(λ1486>32.94) | 0.0925 ± 0.015 | 0.0233 | nan | 0.0403 – 0.163 | n/a | 0.00394 | 0.033 |
| P(λ1493>32.07) | 0.0925 ± 0.015 | 0.022 | nan | 0.0403 – 0.163 | n/a | 0.00284 | 0.0325 |
| P(λ651>33.76) | 0.0925 ± 0.015 | 0.0233 | nan | 0.0403 – 0.163 | n/a | 0.00394 | 0.033 |
| P(λ818>24.57) | 0.1 ± 0.015 | 0.0235 | nan | 0.0393 – 0.169 | n/a | -0.00157 | 0.0337 |
| P(shed) | 0 ± 0 | 0.000195 | nan | 0 – 0.000914 | n/a | 0.000252 | 0.000238 |
| E[λ_up 1486] | 60.2 ± 6.3 | 14.4 | 18.8 ± 49 | 44.5 – 94.4 | 29.3 – 91.2 | 3.04 | 10.6 |
| E[λ_dn 1486] | 60.2 ± 6.3 | 14.4 | 18.8 ± 49 | 44.5 – 94.4 | 29.3 – 91.2 | 3.04 | 10.6 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | 0 | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ1486−32.94)+] | 27.9 ± 6.3 | 14.4 | 18.8 ± 49 | 12.2 – 62.1 | -3.04 – 58.8 | 3.06 | 10.6 |
| E[(λ1493−32.07)+] | 27.9 ± 6.3 | 14.3 | 18.4 ± 50 | 12.2 – 61.9 | -2.33 – 58.1 | 3.02 | 10.6 |
| E[(λ651−33.76)+] | 27.9 ± 6.3 | 14.4 | 19.2 ± 48 | 12.3 – 62.2 | -3.71 – 59.5 | 3.09 | 10.6 |
| E[(λ818−24.57)+] | 27.2 ± 6.1 | 13.7 | 10.9 ± 81 | 11.3 – 60.7 | 9.32 – 45.1 | 2.22 | 10.4 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = [6, 6, 10, 20] from p_thetab (round(alpha R_h), alpha = 0.5, R_h = [12, 12, 20, 40] by stratum) shared by every test bus, and n_j = [[6, 6, 6, 6], [6, 6, 6, 6], [10, 10, 10, 10], [20, 20, 20, 20]] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = [30, 30, 50, 100] samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 23200 scan + 8000 pilot solves, 66 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 34, scan 5416, pilot 2000 (600 hits); test bus 1: K 34, scan 5416, pilot 2000 (586 hits); test bus 2: K 34, scan 5416, pilot 2000 (627 hits); test bus 3: K 34, scan 5468, pilot 2000 (607 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.505 (0.425) | 3.81 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ1486>32.94): 3.52 / 14.3 (P_b = 0 in 0 draws); λ1493>32.07): 3.52 / 14.3 (P_b = 0 in 0 draws); λ651>33.76): 3.52 / 14.3 (P_b = 0 in 0 draws); λ818>24.57): 4.05 / 14 (P_b = 0 in 0 draws) |


## Stratified outer draws

Design from the plain run results/ny_nested/mixbus_T_B2000_ml (2000 draws, latent draws rebuilt by plain_latent and checked against its params): u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed), T(λ1486>32.49), T(λ1493>31.50), T(λ651>33.38), T(λ818>22.82) on the five params, mapped to the latent by outer_is.latent_gradient); squared weights of u by group bias 0.504, spread 0.128, tail 0.143, skew 0.161, rho 0.064. 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), z drawn by outer_strata.stratified_z (seed [20261900, 31, v], interleaved), inner seeds [20261900, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed) of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = [2, 3, 4, 7], R_h = [12, 12, 20, 40] nominal (1050 solves). Weights W_h / n_h; se by bootstrap within strata (1000, seed [20261900, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.

| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |
|---|---|---|---|---|
| E[λ1486] | 16 | 63.3 ± 3.8 | 14.4 ± 2.6 | 94.4 ± 2.9 |
| E[λ1493] | 16 | 62.4 ± 3.7 | 14.3 ± 2.8 | 93.4 ± 3.6 |
| E[λ651] | 16 | 64.1 ± 3.8 | 14.4 ± 2.8 | 95.3 ± 3.9 |
| E[λ818] | 16 | 51.2 ± 3.7 | 13.7 ± 2.6 | 82.5 ± 3.9 |
| P(λ1486>32.94) | 16 | 0.0964 ± 0.0091 | 0.0233 ± 0.012 | 0.163 ± 0.012 |
| P(λ1493>32.07) | 16 | 0.0953 ± 0.0086 | 0.022 ± 0.011 | 0.163 ± 0.016 |
| P(λ651>33.76) | 16 | 0.0964 ± 0.0091 | 0.0233 ± 0.011 | 0.163 ± 0.012 |
| P(λ818>24.57) | 16 | 0.0984 ± 0.0088 | 0.0235 ± 0.012 | 0.169 ± 0.014 |
| P(shed) | 16 | 0.000252 ± 5.4e-05 | 0.000195 ± 7.4e-05 | 0.000914 ± 0.00015 |
| E[λ_up 1486] | 16 | 63.3 ± 3.8 | 14.4 ± 2.7 | 94.4 ± 3.3 |
| E[λ_dn 1486] | 16 | 63.3 ± 3.8 | 14.4 ± 2.7 | 94.4 ± 3.5 |
| E[λ_up−λ_dn 1486] | 16 | 0 ± 0 | 0 ± 0 | 0 ± 0 |
| E[(λ1486−32.94)+] | 16 | 30.9 ± 4 | 14.4 ± 2.7 | 62.1 ± 3.7 |
| E[(λ1493−32.07)+] | 16 | 30.9 ± 3.9 | 14.3 ± 2.8 | 61.9 ± 3.8 |
| E[(λ651−33.76)+] | 16 | 31 ± 3.9 | 14.4 ± 2.7 | 62.2 ± 3.6 |
| E[(λ818−24.57)+] | 16 | 29.5 ± 3.8 | 13.7 ± 2.7 | 60.7 ± 4.1 |
| T(λ1486>32.94) | 16 | 320 ± 16 | 0 ± 15 | 494 ± 38 |
| T(λ1493>32.07) | 16 | 323 ± 17 | 0 ± 21 | 501 ± 31 |
| T(λ651>33.76) | 16 | 322 ± 16 | 0 ± 17 | 496 ± 40 |
| T(λ818>24.57) | 16 | 295 ± 16 | 0 ± 18 | 469 ± 28 |
