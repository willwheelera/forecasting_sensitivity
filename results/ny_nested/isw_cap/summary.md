# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (1.94 ms OPF time per sample, 1.94 ms incl. the 0 warm-start Network.solve calls of the dual-face LPs; plus 0 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 13; 2000 LP solves of which 0 re-solves (pilot 4.1 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation exp_sharez_nug (ell 244.4 km, per-zone beta 0.193-0.944, nug 0.12 (a choice), refitted at fixed nug, results/ny_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.30 $/MWh, 1493 31.50 $/MWh.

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
E[score] check, max |t| over parameters: bias 2.15, spread 1.77, tail 2.85, skew 1.48, rho 0.87, nug 0.54, nug_up 0.54, nug_dn 0.54

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 35.9 ± 1.7 | 5.46 ± 6.2 (B² 29.8 ± 68) | B² -39.7 ± 1.4e+02, B < 15.6 | 4.02 ± 48 (B² 16.1 ± 3.9e+02) | B² -16.3 ± 1.3e+02, B < 15.5 | 2.67 ± 2.4 (B² 7.12 ± 13) | 3.03 ± 2.8 (B² 9.17 ± 17) | 2.48 ± 2.3 (B² 6.15 ± 11) | B² -1.5e-05 ± 2.4e-05, B < 0.00573 | B² -1.48e+03 ± 3.6e+03, B < 75.8 | B² -529 ± 1.3e+03, B < 45.7 | B² -312 ± 7.7e+02, B < 35 |
| E[λ1493] | 35.1 ± 1.7 | 5.42 ± 6.3 (B² 29.4 ± 68) | B² -39.4 ± 1.4e+02, B < 15.6 | 4.06 ± 48 (B² 16.5 ± 3.9e+02) | B² -15.3 ± 1.3e+02, B < 15.5 | 2.7 ± 2.4 (B² 7.28 ± 13) | 3.06 ± 2.7 (B² 9.38 ± 17) | 2.51 ± 2.2 (B² 6.29 ± 11) | B² -1.14e-05 ± 1.7e-05, B < 0.0048 | B² -1.43e+03 ± 3.6e+03, B < 75.9 | B² -512 ± 1.3e+03, B < 45.8 | B² -302 ± 7.6e+02, B < 35 |
| P(λ1486>32.50) | 0.0865 ± 0.0063 | 0.0336 ± 0.0088 (B² 0.00113 ± 0.00059) | B² -0.000908 ± 0.0014, B < 0.0444 | B² -0.000575 ± 0.00047, B < 0.019 | B² -1.99e-05 ± 0.00037, B < 0.0269 | 0.00523 ± 0.0082 (B² 2.73e-05 ± 8.6e-05) | 0.00593 ± 0.0093 (B² 3.52e-05 ± 0.00011) | 0.00486 ± 0.0076 (B² 2.36e-05 ± 7.4e-05) | B² -5.05e-05 ± 0.00011, B < 0.0128 | B² -0.0413 ± 0.085, B < 0.359 | B² -0.0147 ± 0.031, B < 0.216 | B² -0.00868 ± 0.018, B < 0.165 |
| P(λ1493>31.50) | 0.097 ± 0.0066 | 0.0463 ± 0.006 (B² 0.00214 ± 0.00055) | 0.0102 ± 0.088 (B² 0.000105 ± 0.0018) | B² -0.000444 ± 0.00049, B < 0.0231 | B² -0.000207 ± 0.00041, B < 0.0247 | B² -4.27e-05 ± 6e-05, B < 0.00884 | B² -5.5e-05 ± 7.8e-05, B < 0.01 | B² -3.69e-05 ± 5.2e-05, B < 0.00822 | B² -5.05e-05 ± 0.00011, B < 0.0128 | B² -0.0621 ± 0.093, B < 0.353 | B² -0.0224 ± 0.034, B < 0.212 | B² -0.0131 ± 0.02, B < 0.162 |
| P(shed) | 0.0015 ± 0.00087 | 0.00239 ± 0.0034 (B² 5.72e-06 ± 1.6e-05) | B² -1.11e-05 ± 3.7e-05, B < 0.00788 | 0.00186 ± 0.026 (B² 3.45e-06 ± 9.5e-05) | B² -2.22e-06 ± 3.3e-05, B < 0.00798 | 0.00155 ± 0.0012 (B² 2.39e-06 ± 3.7e-06) | 0.00176 ± 0.0014 (B² 3.08e-06 ± 4.7e-06) | 0.00144 ± 0.0011 (B² 2.07e-06 ± 3.2e-06) | B² 0 ± 0, B < 0 | B² -0.000276 ± 0.00091, B < 0.0392 | B² -9.79e-05 ± 0.00033, B < 0.0237 | B² -5.79e-05 ± 0.00019, B < 0.0181 |
| E[λ_up 1486] | 35.9 ± 1.7 | 5.46 ± 6.2 (B² 29.8 ± 68) | B² -39.7 ± 1.4e+02, B < 15.6 | 4.02 ± 48 (B² 16.1 ± 3.9e+02) | B² -16.3 ± 1.3e+02, B < 15.5 | 2.67 ± 2.4 (B² 7.12 ± 13) | 3.03 ± 2.8 (B² 9.17 ± 17) | 2.48 ± 2.3 (B² 6.15 ± 11) | B² -1.5e-05 ± 2.4e-05, B < 0.00573 | B² -1.48e+03 ± 3.6e+03, B < 75.8 | B² -529 ± 1.3e+03, B < 45.7 | B² -312 ± 7.7e+02, B < 35 |
| E[λ_dn 1486] | 35.9 ± 1.7 | 5.46 ± 6.2 (B² 29.8 ± 68) | B² -39.7 ± 1.4e+02, B < 15.6 | 4.02 ± 48 (B² 16.1 ± 3.9e+02) | B² -16.3 ± 1.3e+02, B < 15.5 | 2.67 ± 2.4 (B² 7.12 ± 13) | 3.03 ± 2.8 (B² 9.17 ± 17) | 2.48 ± 2.3 (B² 6.15 ± 11) | B² -1.5e-05 ± 2.4e-05, B < 0.00573 | B² -1.48e+03 ± 3.6e+03, B < 75.8 | B² -529 ± 1.3e+03, B < 45.7 | B² -312 ± 7.7e+02, B < 35 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |
| E[(λ1486−32.50)+] | 3.66 ± 1.7 | 5.48 ± 6.2 (B² 30.1 ± 68) | B² -39.6 ± 1.4e+02, B < 15.6 | 4.05 ± 48 (B² 16.4 ± 3.9e+02) | B² -16 ± 1.3e+02, B < 15.5 | 2.66 ± 2.4 (B² 7.09 ± 13) | 3.02 ± 2.8 (B² 9.14 ± 17) | 2.47 ± 2.3 (B² 6.12 ± 11) | B² -3.22e-06 ± 7.6e-06, B < 0.00345 | B² -1.48e+03 ± 3.6e+03, B < 75.8 | B² -529 ± 1.3e+03, B < 45.7 | B² -312 ± 7.7e+02, B < 35 |
| E[(λ1493−31.50)+] | 3.61 ± 1.7 | 5.42 ± 6.3 (B² 29.4 ± 68) | B² -39.4 ± 1.4e+02, B < 15.6 | 4.04 ± 48 (B² 16.3 ± 3.9e+02) | B² -15.2 ± 1.3e+02, B < 15.5 | 2.69 ± 2.4 (B² 7.26 ± 13) | 3.06 ± 2.7 (B² 9.36 ± 17) | 2.5 ± 2.2 (B² 6.27 ± 11) | B² -1.14e-05 ± 1.7e-05, B < 0.0048 | B² -1.44e+03 ± 3.6e+03, B < 75.9 | B² -513 ± 1.3e+03, B < 45.8 | B² -303 ± 7.6e+02, B < 35 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 2000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ = VOLL + e, e >= 0, so the capped price is unique there and equals λ_dn; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.6, sample 13.5, pilot 4.1, nug_pairs 0.6, solve 3.9, face 0.0, band 0.0, scan 10.6, nested 13.9
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 17.5 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so the raw solver LMP saved in the sample files is not exactly reproducible there (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]); the capped price min(λ, VOLL) used by every statistic is the same for every optimal dual at a shedding bus.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Nested runs (true theta draws)

B = 3 parameter draws x N = 150 samples (n0 + sum n_j of the shared design; R = 100 is nominal; 450 solves per variant), one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261900, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261900, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Same-zone errors drawn jointly (--corr-pairs log_s:inv_nu,bias:inv_nu) with r = {'log_s|inv_nu': -0.458, 'bias|inv_nu': -0.203} (cross-tracking corr.parquet, primary, target ii), marginals unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly (variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); single-group variants are unchanged. Correlated pairs are the default for ny (--corr-pairs none gives independent draws); texas2k defaults to independent. Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included); with the pairs drawn jointly, B = sqrt(B² (independent) + cross terms), the quadratic form g^T D C D g with the draws' r (cross_group_effect.cross_b2, debiased like B²; λ_up, λ_dn use the E[λ] gradient, as their B equals it; falls back to B (independent) where the cross term is n/a, e.g. λ_up−λ_dn). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.3], not centred on nug0 = 0.12 (midpoint 0.155), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (450 solves)

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 35.9 ± 1.7 | 6.45 ± 1.5 | nan | 32.5 – 43.1 | n/a | 0.553 | 1.91 |
| E[λ1493] | 35.1 ± 1.7 | 6.38 ± 1.5 | nan | 31.7 – 42.2 | n/a | 0.535 | 1.9 |
| P(λ1486>32.50) | 0.0865 ± 0.0063 | 0.037 ± 0.011 | nan | 0.082 – 0.166 | n/a | 0.0347 | 0.0294 |
| P(λ1493>31.50) | 0.097 ± 0.0066 | 0.086 ± 0.025 | 0.0381 ± 0.026 | 0.0421 – 0.183 | 0.0343 – 0.16 | 0.0331 | 0.0247 |
| P(shed) | 0.0015 ± 0.00087 | 0.00277 ± 0.00061 | nan | 5.54e-05 – 0.00462 | n/a | 0.000249 | 0.000962 |
| E[λ_up 1486] | 35.9 ± 1.7 | 6.45 ± 1.5 | nan | 32.5 – 43.1 | n/a | 0.553 | 1.91 |
| E[λ_dn 1486] | 35.9 ± 1.7 | 6.45 ± 1.5 | nan | 32.5 – 43.1 | n/a | 0.553 | 1.91 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | 0 ± nan | nan | 0 – 0 | n/a | 0 | 0 |
| E[(λ1486−32.50)+] | 3.66 ± 1.7 | 6.47 ± 1.5 | nan | 0.199 – 10.8 | n/a | 0.55 | 1.91 |
| E[(λ1493−31.50)+] | 3.61 ± 1.7 | 6.38 ± 1.5 | nan | 0.193 – 10.7 | n/a | 0.542 | 1.9 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = 50 from p_thetab (round(alpha R), alpha = 0.5, R = 100) shared by every test bus, and n_j = [50, 50] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = 150 samples with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 3. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 3856 scan + 4000 pilot solves, 11 s; the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): test bus 0: K 29, scan 1164, pilot 2000 (558 hits); test bus 1: K 29, scan 1208, pilot 2000 (679 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|
| all | 0.564 (0.462) | 2.77 | 0.333 | 0.333 | 0.333 | λ1486>32.50): 5.75 / 19.3 (P_b = 0 in 0 draws); λ1493>31.50): 6.8 / 27.8 (P_b = 0 in 0 draws) |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ1486>32.50) | 74.8 | 57.7 ± 13 | 33.7 | 129 | 69.5 | 19.8 | 0 | 0 of 3 |
| T(λ1493>31.50) | 68.7 | 33.9 ± 7.4 | 33.8 | 90.3 | 55 | 12 | 0 | 0 of 3 |

