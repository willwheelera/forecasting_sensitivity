# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (2.14 ms OPF time per sample, 2.14 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 13; 2000 LP solves of which 0 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 2.5 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation exp_sharez_nug (ell 244.4 km, per-zone beta 0.193-0.944, nug 0.12 (a choice), refitted at fixed nug, results/ny_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh, 651 33.09 $/MWh, 818 20.79 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.30 $/MWh, 1493 31.50 $/MWh, 651 33.06 $/MWh, 818 21.05 $/MWh.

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
| E[λ1486] | 36 ± 1.7 | 5.15 ± 6.2 (B² 26.6 ± 64) | B² -46.4 ± 1.7e+02, B < 17.2 | 2.75 ± 67 (B² 7.56 ± 3.7e+02) | B² -18.5 ± 1.6e+02, B < 17.4 | 2.62 ± 2.4 (B² 6.84 ± 13) | 2.97 ± 2.8 (B² 8.82 ± 16) | 2.43 ± 2.3 (B² 5.91 ± 11) | B² -9.64e-06 ± 2.5e-05, B < 0.00632 | B² -1.46e+03 ± 3.6e+03, B < 76 | B² -522 ± 1.3e+03, B < 45.8 | B² -308 ± 7.7e+02, B < 35 |
| E[λ1493] | 35.2 ± 1.7 | 5.11 ± 6.3 (B² 26.1 ± 64) | B² -45.8 ± 1.7e+02, B < 17.2 | 2.86 ± 64 (B² 8.17 ± 3.7e+02) | B² -17.4 ± 1.6e+02, B < 17.4 | 2.65 ± 2.4 (B² 7.03 ± 13) | 3.01 ± 2.8 (B² 9.06 ± 17) | 2.46 ± 2.3 (B² 6.07 ± 11) | B² -1.14e-05 ± 1.7e-05, B < 0.0048 | B² -1.42e+03 ± 3.6e+03, B < 76 | B² -506 ± 1.3e+03, B < 45.9 | B² -298 ± 7.6e+02, B < 35 |
| E[λ651] | 36.8 ± 1.7 | 5.19 ± 6.2 (B² 26.9 ± 65) | B² -46.7 ± 1.7e+02, B < 17.2 | 2.71 ± 68 (B² 7.34 ± 3.7e+02) | B² -19.4 ± 1.6e+02, B < 17.4 | 2.58 ± 2.5 (B² 6.64 ± 13) | 2.93 ± 2.8 (B² 8.56 ± 16) | 2.4 ± 2.3 (B² 5.74 ± 11) | 0.00338 ± 0.008 (B² 1.14e-05 ± 5.4e-05) | B² -1.5e+03 ± 3.6e+03, B < 75.9 | B² -535 ± 1.3e+03, B < 45.8 | B² -316 ± 7.7e+02, B < 35 |
| E[λ818] | 21.2 ± 0.077 | 0.416 ± 0.1 (B² 0.173 ± 0.087) | B² -0.156 ± 0.23, B < 0.56 | B² -0.0563 ± 0.31, B < 0.756 | B² -0.0835 ± 0.13, B < 0.419 | B² -0.00662 ± 0.011, B < 0.121 | B² -0.00853 ± 0.014, B < 0.137 | B² -0.00572 ± 0.0091, B < 0.112 | 0.0435 ± 0.024 (B² 0.00189 ± 0.0021) | B² -7.35 ± 10, B < 3.67 | B² -2.65 ± 3.7, B < 2.2 | B² -1.55 ± 2.2, B < 1.69 |
| P(λ1486>32.50) | 0.086 ± 0.0063 | 0.0288 ± 0.0079 (B² 0.00083 ± 0.00045) | B² -0.000895 ± 0.0015, B < 0.0458 | B² -0.000495 ± 0.00045, B < 0.0201 | 0.00944 ± 0.031 (B² 8.9e-05 ± 0.00059) | 0.00485 ± 0.0085 (B² 2.35e-05 ± 8.2e-05) | 0.00551 ± 0.0096 (B² 3.03e-05 ± 0.00011) | 0.00451 ± 0.0079 (B² 2.03e-05 ± 7.1e-05) | B² -5.05e-05 ± 0.00011, B < 0.0128 | B² -0.0484 ± 0.087, B < 0.354 | B² -0.0173 ± 0.031, B < 0.213 | B² -0.0102 ± 0.018, B < 0.163 |
| P(λ1493>31.50) | 0.0985 ± 0.0067 | 0.0444 ± 0.0064 (B² 0.00197 ± 0.00057) | 0.0183 ± 0.059 (B² 0.000336 ± 0.0021) | B² -0.000516 ± 0.00048, B < 0.021 | B² -0.000313 ± 0.00051, B < 0.0267 | B² -4.22e-05 ± 6.1e-05, B < 0.00892 | B² -5.44e-05 ± 7.8e-05, B < 0.0101 | B² -3.64e-05 ± 5.3e-05, B < 0.00829 | B² -5.05e-05 ± 0.00011, B < 0.0128 | B² -0.0423 ± 0.096, B < 0.386 | B² -0.0154 ± 0.034, B < 0.231 | B² -0.00896 ± 0.02, B < 0.177 |
| P(λ651>33.39) | 0.0935 ± 0.0065 | 0.0285 ± 0.0092 (B² 0.000815 ± 0.00052) | 0.0477 ± 0.034 (B² 0.00228 ± 0.0032) | B² -0.000435 ± 0.00044, B < 0.0212 | 0.0194 ± 0.019 (B² 0.000377 ± 0.00075) | 0.00558 ± 0.0088 (B² 3.11e-05 ± 9.8e-05) | 0.00633 ± 0.01 (B² 4.01e-05 ± 0.00013) | 0.00519 ± 0.0082 (B² 2.69e-05 ± 8.5e-05) | B² -5.05e-05 ± 0.00011, B < 0.0128 | 0.241 ± 0.34 (B² 0.0579 ± 0.16) | 0.142 ± 0.2 (B² 0.0202 ± 0.058) | 0.109 ± 0.15 (B² 0.012 ± 0.034) |
| P(λ818>22.82) | 0.094 ± 0.0065 | 0.0615 ± 0.0075 (B² 0.00378 ± 0.00093) | 0.0332 ± 0.035 (B² 0.0011 ± 0.0024) | B² -0.000244 ± 0.00091, B < 0.0398 | 0.00486 ± 0.12 (B² 2.37e-05 ± 0.0011) | 0.00151 ± 0.021 (B² 2.27e-06 ± 6.2e-05) | 0.00171 ± 0.024 (B² 2.93e-06 ± 8e-05) | 0.0014 ± 0.019 (B² 1.96e-06 ± 5.4e-05) | B² -5.05e-05 ± 0.00011, B < 0.0128 | B² -0.0648 ± 0.092, B < 0.344 | B² -0.0233 ± 0.033, B < 0.206 | B² -0.0137 ± 0.019, B < 0.158 |
| P(shed) | 0.0015 ± 0.00087 | 0.0022 ± 0.0034 (B² 4.85e-06 ± 1.5e-05) | B² -1.18e-05 ± 4.4e-05, B < 0.00876 | 0.00156 ± 0.029 (B² 2.43e-06 ± 9.1e-05) | B² -2.38e-06 ± 4.1e-05, B < 0.00897 | 0.00155 ± 0.0012 (B² 2.39e-06 ± 3.7e-06) | 0.00176 ± 0.0014 (B² 3.08e-06 ± 4.7e-06) | 0.00144 ± 0.0011 (B² 2.07e-06 ± 3.2e-06) | B² 0 ± 0, B < 0 | B² -0.000274 ± 0.00091, B < 0.0392 | B² -9.74e-05 ± 0.00033, B < 0.0237 | B² -5.76e-05 ± 0.00019, B < 0.0181 |
| E[λ_up 1486] | 36 ± 1.7 | 5.15 ± 6.2 (B² 26.6 ± 64) | B² -46.4 ± 1.7e+02, B < 17.2 | 2.75 ± 67 (B² 7.56 ± 3.7e+02) | B² -18.5 ± 1.6e+02, B < 17.4 | 2.62 ± 2.4 (B² 6.84 ± 13) | 2.97 ± 2.8 (B² 8.82 ± 16) | 2.43 ± 2.3 (B² 5.91 ± 11) | B² -9.64e-06 ± 2.5e-05, B < 0.00632 | B² -1.46e+03 ± 3.6e+03, B < 76 | B² -522 ± 1.3e+03, B < 45.8 | B² -308 ± 7.7e+02, B < 35 |
| E[λ_dn 1486] | 36 ± 1.7 | 5.15 ± 6.2 (B² 26.6 ± 64) | B² -46.4 ± 1.7e+02, B < 17.2 | 2.75 ± 67 (B² 7.56 ± 3.7e+02) | B² -18.5 ± 1.6e+02, B < 17.4 | 2.62 ± 2.4 (B² 6.84 ± 13) | 2.97 ± 2.8 (B² 8.82 ± 16) | 2.43 ± 2.3 (B² 5.91 ± 11) | B² -9.64e-06 ± 2.5e-05, B < 0.00632 | B² -1.46e+03 ± 3.6e+03, B < 76 | B² -522 ± 1.3e+03, B < 45.8 | B² -308 ± 7.7e+02, B < 35 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ1486−32.50)+] | 3.72 ± 1.7 | 5.18 ± 6.2 (B² 26.8 ± 65) | B² -46.4 ± 1.7e+02, B < 17.2 | 2.79 ± 66 (B² 7.79 ± 3.7e+02) | B² -18.2 ± 1.6e+02, B < 17.4 | 2.61 ± 2.4 (B² 6.8 ± 13) | 2.96 ± 2.8 (B² 8.77 ± 16) | 2.42 ± 2.3 (B² 5.88 ± 11) | B² -3.22e-06 ± 7.6e-06, B < 0.00345 | B² -1.46e+03 ± 3.6e+03, B < 76 | B² -521 ± 1.3e+03, B < 45.8 | B² -307 ± 7.7e+02, B < 35 |
| E[(λ1493−31.50)+] | 3.66 ± 1.7 | 5.11 ± 6.3 (B² 26.1 ± 64) | B² -45.9 ± 1.7e+02, B < 17.2 | 2.82 ± 65 (B² 7.98 ± 3.7e+02) | B² -17.3 ± 1.6e+02, B < 17.4 | 2.65 ± 2.4 (B² 7 ± 13) | 3 ± 2.8 (B² 9.02 ± 17) | 2.46 ± 2.3 (B² 6.05 ± 11) | B² -1.14e-05 ± 1.7e-05, B < 0.0048 | B² -1.42e+03 ± 3.6e+03, B < 76 | B² -506 ± 1.3e+03, B < 45.9 | B² -299 ± 7.6e+02, B < 35 |
| E[(λ651−33.39)+] | 3.78 ± 1.7 | 5.23 ± 6.2 (B² 27.4 ± 65) | B² -46.7 ± 1.7e+02, B < 17.2 | 2.82 ± 65 (B² 7.93 ± 3.7e+02) | B² -18.9 ± 1.6e+02, B < 17.4 | 2.57 ± 2.5 (B² 6.6 ± 13) | 2.92 ± 2.8 (B² 8.51 ± 16) | 2.39 ± 2.3 (B² 5.7 ± 11) | B² -2.25e-06 ± 5.3e-06, B < 0.00289 | B² -1.49e+03 ± 3.6e+03, B < 75.9 | B² -533 ± 1.3e+03, B < 45.8 | B² -315 ± 7.7e+02, B < 35 |
| E[(λ818−22.82)+] | 0.127 ± 0.01 | 0.0813 ± 0.012 (B² 0.00661 ± 0.002) | 0.0349 ± 0.082 (B² 0.00122 ± 0.0057) | B² -0.00071 ± 0.0026, B < 0.0675 | 0.0243 ± 0.069 (B² 0.00059 ± 0.0033) | B² -9.53e-06 ± 0.00014, B < 0.0167 | B² -1.23e-05 ± 0.00019, B < 0.019 | B² -8.24e-06 ± 0.00012, B < 0.0155 | B² -0.000153 ± 0.00022, B < 0.0167 | B² -0.0892 ± 0.23, B < 0.607 | B² -0.031 ± 0.082, B < 0.366 | B² -0.0183 ± 0.048, B < 0.28 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 2000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.7, sample 14.8, pilot 2.5, nug_pairs 0.8, solve 4.3, face 0.0, band 0.0, scan 27.4, nested 389.6
Nested stage: 1073 LP solves, of which 1 samples with more than 50 violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct). Scarcity pricing, unweighted inner samples: reserve price > 0 in 0, reserve shortfall in 0, line overload in 0.
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 19.4 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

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
| E[λ1486] | 36 ± 1.7 | 2.47 | nan | 32.7 – 42.6 | n/a | -0.838 | 1.86 |
| E[λ1493] | 35.2 ± 1.7 | 2.43 | nan | 31.9 – 41.7 | n/a | -0.827 | 1.84 |
| E[λ651] | 36.8 ± 1.7 | 2.51 | nan | 33.4 – 43.5 | n/a | -0.863 | 1.86 |
| E[λ818] | 21.2 ± 0.077 | 0.133 | nan | 20.7 – 22.1 | n/a | 0.207 | 0.37 |
| P(λ1486>32.50) | 0.086 ± 0.0063 | 0 | nan | 0.0161 – 0.155 | n/a | 0.00482 | 0.0633 |
| P(λ1493>31.50) | 0.0985 ± 0.0067 | 0.0234 | 0.0373 ± 0.031 | 0.0245 – 0.205 | 0.0372 – 0.16 | -0.000515 | 0.0482 |
| P(λ651>33.39) | 0.0935 ± 0.0065 | 0 | 0.0549 ± 0.031 | 0.0103 – 0.146 | 0.00319 – 0.184 | -0.00624 | 0.0713 |
| P(λ818>22.82) | 0.094 ± 0.0065 | 0 | 0.0679 ± 0.021 | 0.0472 – 0.219 | -0.0177 – 0.206 | 0.0191 | 0.0518 |
| P(shed) | 0.0015 ± 0.00087 | 0.00107 | nan | 9.59e-05 – 0.00464 | n/a | -0.000304 | 0.000933 |
| E[λ_up 1486] | 36 ± 1.7 | 2.47 | nan | 32.7 – 42.6 | n/a | -0.838 | 1.86 |
| E[λ_dn 1486] | 36 ± 1.7 | 2.47 | nan | 32.7 – 42.6 | n/a | -0.838 | 1.86 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | 0 | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ1486−32.50)+] | 3.72 ± 1.7 | 2.48 | nan | 0.435 – 10.4 | n/a | -0.83 | 1.86 |
| E[(λ1493−31.50)+] | 3.66 ± 1.7 | 2.46 | nan | 0.428 – 10.3 | n/a | -0.831 | 1.84 |
| E[(λ651−33.39)+] | 3.78 ± 1.7 | 2.51 | nan | 0.456 – 10.5 | n/a | -0.845 | 1.87 |
| E[(λ818−22.82)+] | 0.127 ± 0.01 | 0.0464 | 0.0869 ± 0.043 | 0.0701 – 0.381 | -0.0161 – 0.27 | 0.0464 | 0.0771 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = [6, 6, 10, 20] from p_thetab (round(alpha R_h), alpha = 0.5, R_h = [12, 12, 20, 40] by stratum) shared by every test bus, and n_j = [[6, 6, 6, 6], [6, 6, 6, 6], [10, 10, 10, 10], [20, 20, 20, 20]] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = [30, 30, 50, 100] samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 9720 scan + 8000 pilot solves, 27 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 29, scan 1184, pilot 2000 (561 hits); test bus 1: K 29, scan 1228, pilot 2000 (681 hits); test bus 2: K 29, scan 1184, pilot 2000 (690 hits); test bus 3: K 15, scan 4640, pilot 2000 (631 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.465 (0.388) | 4.03 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ1486>32.50): 1.4 / 5.42 (P_b = 0 in 0 draws); λ1493>31.50): 2.67 / 7.53 (P_b = 0 in 0 draws); λ651>33.39): 1.12 / 3.84 (P_b = 0 in 0 draws); λ818>22.82): 2.58 / 6.38 (P_b = 0 in 0 draws) |


## Stratified outer draws

Design from the plain run results/ny_nested/mixbus_T_B2000_ml (2000 draws, latent draws rebuilt by plain_latent and checked against its params): u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed), T(λ1486>32.49), T(λ1493>31.50), T(λ651>33.38), T(λ818>22.82) on the five params, mapped to the latent by outer_is.latent_gradient); squared weights of u by group bias 0.504, spread 0.128, tail 0.143, skew 0.161, rho 0.064. 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), z drawn by outer_strata.stratified_z (seed [20261900, 31, v], interleaved), inner seeds [20261900, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over E[λ1486], E[λ1493], E[λ651], E[λ818], P(shed) of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = [2, 3, 4, 7], R_h = [12, 12, 20, 40] nominal (1050 solves). Weights W_h / n_h; se by bootstrap within strata (1000, seed [20261900, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.

| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |
|---|---|---|---|---|
| E[λ1486] | 16 | 35.1 ± 0.71 | 2.47 ± 1.1 | 42.6 ± 2.9 |
| E[λ1493] | 16 | 34.3 ± 0.72 | 2.43 ± 1.1 | 41.7 ± 3 |
| E[λ651] | 16 | 35.9 ± 0.71 | 2.51 ± 1.1 | 43.5 ± 3 |
| E[λ818] | 16 | 21.4 ± 0.085 | 0.133 ± 0.12 | 22.1 ± 0.18 |
| P(λ1486>32.50) | 16 | 0.0908 ± 0.0077 | 0 ± 0.00092 | 0.155 ± 0.0057 |
| P(λ1493>31.50) | 16 | 0.098 ± 0.017 | 0.0234 ± 0.0099 | 0.205 ± 0.032 |
| P(λ651>33.39) | 16 | 0.0873 ± 0.011 | 0 ± 0.00058 | 0.146 ± 0.0052 |
| P(λ818>22.82) | 16 | 0.113 ± 0.01 | 0 ± 0.011 | 0.219 ± 0.028 |
| P(shed) | 16 | 0.0012 ± 0.00033 | 0.00107 ± 0.00056 | 0.00464 ± 0.0016 |
| E[λ_up 1486] | 16 | 35.1 ± 0.69 | 2.47 ± 1 | 42.6 ± 2.9 |
| E[λ_dn 1486] | 16 | 35.1 ± 0.72 | 2.47 ± 1.1 | 42.6 ± 3.1 |
| E[λ_up−λ_dn 1486] | 16 | 0 ± 0 | 0 ± 0 | 0 ± 0 |
| E[(λ1486−32.50)+] | 16 | 2.89 ± 0.72 | 2.48 ± 1.1 | 10.4 ± 3 |
| E[(λ1493−31.50)+] | 16 | 2.83 ± 0.7 | 2.46 ± 1.1 | 10.3 ± 3.1 |
| E[(λ651−33.39)+] | 16 | 2.94 ± 0.7 | 2.51 ± 1.1 | 10.5 ± 3 |
| E[(λ818−22.82)+] | 16 | 0.173 ± 0.02 | 0.0464 ± 0.029 | 0.381 ± 0.059 |
| T(λ1486>32.50) | 16 | 60.7 ± 13 | 0 ± 10 | 189 ± 33 |
| T(λ1493>31.50) | 16 | 54.4 ± 6.3 | 0 ± 6.3 | 117 ± 19 |
| T(λ651>33.39) | 16 | 69.9 ± 17 | 25.7 ± 19 | 263 ± 45 |
| T(λ818>22.82) | 16 | 24.3 ± 0.14 | 0.369 ± 0.18 | 24.8 ± 0.23 |
