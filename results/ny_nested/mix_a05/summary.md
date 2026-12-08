# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 20000 samples (2.08 ms OPF time per sample, 2.10 ms incl. the 18 warm-start Network.solve calls of the dual-face LPs; plus 54 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 18; 20005 LP solves of which 5 re-solves (pilot 4.1 s, not counted); plus 18 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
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
The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.11 / 0.13 refits) with step 0.08372, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.3]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.3 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.96, spread 1.67, tail 1.91, skew 1.09, rho 0.23, nug 0.69, nug_up 0.69, nug_dn 0.69

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 34.6 ± 0.44 | 2.99 ± 0.88 (B² 8.93 ± 5.2) | 2.76 ± 2.1 (B² 7.59 ± 12) | B² -0.836 ± 12, B < 4.81 | 1.33 ± 1.8 (B² 1.76 ± 4.8) | 1.83 ± 0.53 (B² 3.35 ± 1.9) | 2.08 ± 0.6 (B² 4.32 ± 2.5) | 1.7 ± 0.49 (B² 2.9 ± 1.7) | 6.03 ± 7.8 (B² 36.4 ± 94) | 13 ± 17 (B² 170 ± 4.4e+02) | 7.94 ± 10 (B² 63 ± 1.6e+02) |
| E[λ1493] | 33.7 ± 0.41 | 2.78 ± 0.81 (B² 7.75 ± 4.5) | 2.55 ± 1.9 (B² 6.51 ± 9.9) | B² -0.701 ± 10, B < 4.46 | 1.23 ± 1.7 (B² 1.52 ± 4.2) | 1.7 ± 0.49 (B² 2.88 ± 1.7) | 1.93 ± 0.56 (B² 3.71 ± 2.2) | 1.58 ± 0.46 (B² 2.48 ± 1.4) | 5.59 ± 7.2 (B² 31.2 ± 81) | 12.1 ± 16 (B² 146 ± 3.8e+02) | 7.36 ± 9.4 (B² 54.1 ± 1.4e+02) |
| P(λ1486>32.47) | 0.0993 ± 0.0021 | 0.0327 ± 0.0029 (B² 0.00107 ± 0.00019) | 0.0183 ± 0.0066 (B² 0.000334 ± 0.00024) | B² -5.01e-05 ± 4.7e-05, B < 0.00663 | 0.0032 ± 0.0067 (B² 1.02e-05 ± 4.3e-05) | 0.00896 ± 0.0022 (B² 8.04e-05 ± 3.9e-05) | 0.0102 ± 0.0024 (B² 0.000104 ± 5e-05) | 0.00833 ± 0.002 (B² 6.94e-05 ± 3.3e-05) | B² -0.00146 ± 0.0021, B < 0.0531 | B² -0.00682 ± 0.01, B < 0.116 | B² -0.0025 ± 0.0036, B < 0.0692 |
| P(λ1493>31.50) | 0.0914 ± 0.002 | 0.05 ± 0.0019 (B² 0.0025 ± 0.00019) | 0.0282 ± 0.0054 (B² 0.000796 ± 0.0003) | B² -2.79e-05 ± 4.3e-05, B < 0.00761 | B² -1.09e-05 ± 3.8e-05, B < 0.00807 | B² -1.27e-06 ± 5.7e-06, B < 0.00317 | B² -1.64e-06 ± 7.3e-06, B < 0.0036 | B² -1.1e-06 ± 4.9e-06, B < 0.00295 | B² -0.000939 ± 0.002, B < 0.0545 | B² -0.00425 ± 0.0093, B < 0.12 | B² -0.00164 ± 0.0033, B < 0.0709 |
| P(shed) | 0.0009 ± 0.00021 | 0.0012 ± 0.00042 (B² 1.45e-06 ± 1e-06) | 0.00118 ± 0.0011 (B² 1.39e-06 ± 2.6e-06) | 0.000314 ± 0.0046 (B² 9.88e-08 ± 2.9e-06) | 0.000796 ± 0.00082 (B² 6.34e-07 ± 1.3e-06) | 0.000795 ± 0.00025 (B² 6.32e-07 ± 4e-07) | 0.000903 ± 0.00029 (B² 8.15e-07 ± 5.2e-07) | 0.000739 ± 0.00023 (B² 5.46e-07 ± 3.5e-07) | 0.00548 ± 0.0036 (B² 3.01e-05 ± 4e-05) | 0.0119 ± 0.0079 (B² 0.000141 ± 0.00019) | 0.00719 ± 0.0048 (B² 5.17e-05 ± 6.9e-05) |
| E[λ_up 1486] | 34.6 ± 0.44 | 2.99 ± 0.88 (B² 8.93 ± 5.2) | 2.76 ± 2.1 (B² 7.59 ± 12) | B² -0.836 ± 12, B < 4.81 | 1.33 ± 1.8 (B² 1.76 ± 4.8) | 1.83 ± 0.53 (B² 3.35 ± 1.9) | 2.08 ± 0.6 (B² 4.32 ± 2.5) | 1.7 ± 0.49 (B² 2.9 ± 1.7) | 6.03 ± 7.8 (B² 36.4 ± 94) | 13 ± 17 (B² 170 ± 4.4e+02) | 7.94 ± 10 (B² 63 ± 1.6e+02) |
| E[λ_dn 1486] | 34.6 ± 0.44 | 2.99 ± 0.88 (B² 8.93 ± 5.2) | 2.76 ± 2.1 (B² 7.59 ± 12) | B² -0.836 ± 12, B < 4.81 | 1.33 ± 1.8 (B² 1.76 ± 4.8) | 1.83 ± 0.53 (B² 3.35 ± 1.9) | 2.08 ± 0.6 (B² 4.32 ± 2.5) | 1.7 ± 0.49 (B² 2.9 ± 1.7) | 6.03 ± 7.8 (B² 36.4 ± 94) | 13 ± 17 (B² 170 ± 4.4e+02) | 7.94 ± 10 (B² 63 ± 1.6e+02) |
| E[λ_up−λ_dn 1486] | 1.86e-07 ± 1.1e-07 | 1.98e-07 ± 6.6e-07 (B² 3.91e-14 ± 2.6e-13) | 5.79e-07 ± 1.2e-06 (B² 3.35e-13 ± 1.3e-12) | B² -9.69e-14 ± 1.3e-12, B < 1.56e-06 | 2.24e-07 ± 1.6e-06 (B² 5.01e-14 ± 7.4e-13) | 1.4e-07 ± 1.3e-07 (B² 1.96e-14 ± 3.8e-14) | 1.59e-07 ± 1.5e-07 (B² 2.52e-14 ± 4.9e-14) | 1.3e-07 ± 1.3e-07 (B² 1.69e-14 ± 3.3e-14) | 4.63e-07 ± 5.2e-06 (B² 2.14e-13 ± 4.9e-12) | 1.01e-06 ± 1.1e-05 (B² 1.03e-12 ± 2.3e-11) | 6.07e-07 ± 6.9e-06 (B² 3.68e-13 ± 8.3e-12) |
| E[(λ1486−32.47)+] | 2.34 ± 0.44 | 2.99 ± 0.88 (B² 8.96 ± 5.2) | 2.76 ± 2.1 (B² 7.64 ± 12) | B² -0.835 ± 12, B < 4.81 | 1.33 ± 1.8 (B² 1.76 ± 4.8) | 1.83 ± 0.53 (B² 3.36 ± 2) | 2.08 ± 0.6 (B² 4.33 ± 2.5) | 1.7 ± 0.49 (B² 2.9 ± 1.7) | 6.01 ± 7.8 (B² 36.2 ± 94) | 13 ± 17 (B² 169 ± 4.4e+02) | 7.92 ± 10 (B² 62.6 ± 1.6e+02) |
| E[(λ1493−31.50)+] | 2.17 ± 0.41 | 2.78 ± 0.81 (B² 7.72 ± 4.5) | 2.56 ± 1.9 (B² 6.57 ± 10) | B² -0.708 ± 10, B < 4.46 | 1.23 ± 1.7 (B² 1.52 ± 4.2) | 1.7 ± 0.49 (B² 2.88 ± 1.7) | 1.93 ± 0.56 (B² 3.71 ± 2.2) | 1.58 ± 0.46 (B² 2.49 ± 1.4) | 5.59 ± 7.2 (B² 31.3 ± 81) | 12.1 ± 16 (B² 146 ± 3.8e+02) | 7.36 ± 9.4 (B² 54.2 ± 1.4e+02) |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.5, sample 141.5, pilot 4.1, solve 41.7, face 1.3, band 0.1, scan 13.4, nested 52.9
Workers: 2. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 168.7 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 34.6 ± 0.44 | 34.6 ± 0.44 | 34.6 ± 0.44 | 1.86e-07 ± 1.1e-07 | 0.00202 | 0.0009 | 18 | 54 | 0 | 0 | 0 |

## Nested runs (true theta draws)

B = 100 parameter draws x R = 100 samples, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261900, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261900, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Same-zone errors drawn jointly (--corr-pairs log_s:inv_nu,bias:inv_nu) with r = {'log_s|inv_nu': -0.458, 'bias|inv_nu': -0.203} (cross-tracking corr.parquet, primary, target ii), marginals unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly (variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); single-group variants are unchanged. Correlated pairs are the default for ny (--corr-pairs none gives independent draws); texas2k defaults to independent. Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included); with the pairs drawn jointly, B = sqrt(B² (independent) + cross terms), the quadratic form g^T D C D g with the draws' r (cross_group_effect.cross_b2, debiased like B²; λ_up, λ_dn use the E[λ] gradient, as their B equals it; falls back to B (independent) where the cross term is n/a, e.g. λ_up−λ_dn). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.3], not centred on nug0 = 0.12 (midpoint 0.155), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not. Variant all: 1 of 100 rho draws beyond the zbar bound, clipped to beta = 1 or 0 (draw, dz, nug: (7, 0.1796, 0.141)); their realised dz is the bound, not the draw.

### variant all (10000 solves)

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 34.6 ± 0.44 | 5.78 ± 1.5 | 7.45 ± 6.4 | 32.2 – 43.2 | 22.3 – 46.8 | 0.997 | 3.38 |
| E[λ1493] | 33.7 ± 0.41 | 5.37 ± 1.4 | 6.91 ± 6 | 31.4 – 41.6 | 22.3 – 45 | 0.925 | 3.14 |
| P(λ1486>32.47) | 0.0993 ± 0.0021 | 0.0551 ± 0.011 | nan | 0.0298 – 0.207 | n/a | 0.0128 | 0.0342 |
| P(λ1493>31.50) | 0.0914 ± 0.002 | 0.0596 ± 0.0053 | 0.0476 ± 0.021 | 0.0171 – 0.24 | 0.0131 – 0.17 | 0.011 | 0.0243 |
| P(shed) | 0.0009 ± 0.00021 | 0.00233 ± 0.00069 | 0.00583 ± 0.0035 | -8.77e-05 – 0.00497 | -0.00869 – 0.0105 | 0.000254 | 0.00157 |
| E[λ_up 1486] | 34.6 ± 0.44 | 5.78 ± 1.5 | 7.45 ± 6.4 | 32.2 – 43.2 | 22.3 – 46.8 | 0.997 | 3.38 |
| E[λ_dn 1486] | 34.6 ± 0.44 | 5.78 ± 1.5 | 7.45 ± 6.4 | 32.2 – 43.2 | 22.3 – 46.8 | 0.997 | 3.38 |
| E[λ_up−λ_dn 1486] | 1.86e-07 ± 1.1e-07 | 4.02e-07 ± 2.4e-07 | 7.49e-07 ± 3.5e-06 | -1.81e-08 – 2e-06 | -1.05e-06 – 1.42e-06 | 2.87e-07 | 1.7e-06 |
| E[(λ1486−32.47)+] | 2.34 ± 0.44 | 5.78 ± 1.5 | 7.44 ± 6.4 | -0.0533 – 11 | -9.9 – 14.6 | 1 | 3.38 |
| E[(λ1493−31.50)+] | 2.17 ± 0.41 | 5.36 ± 1.4 | 6.91 ± 6 | -0.051 – 10.2 | -9.2 – 13.5 | 0.93 | 3.14 |


## Inner importance sampling

Inner samples (R = 100 per outer draw) from q_b = alpha p_thetab + (1 - alpha) sum_k omega_k g_kb, alpha = 0.5 (mix_proposal): g_kb replaces y = u_k.z (z the draw's latent normal scores, N(0, R_b)) by loc_kb + 0.5 sd_b(y) t_4 and keeps z given y, so g_kb / p_thetab = t / N(y; 0, u'R_b u) exactly. Candidate directions (1484): every single bus, the total (prop. sd), each zone (indicator), both signs of each line monitored at the start (prop. -/+ sd_i PTDF). Theta0 scan: bisection along the conditional-mean path z = R u y / (u'R u), y up to 5 sd, for the first y with LMP > c at a test bus, 5108 solves (10 s); kept: the 10 single buses with the lowest thresholds and every other direction with a finite threshold, 29 components. Per draw loc_kb = u_k . z_b(x*_k), the draw's normal scores of the theta0 MW scan point. omega from one theta0 pilot of 2000 solves (662 hits, 3 s; responsibility-attributed weighted hits, floor 0.16 / K), the same for every draw; top omega: bus628 0.042, bus570 0.041, bus588 0.039, zone NYC 0.039, bus623 0.038, bus1506 0.038, bus995 0.038, line1266+ 0.037. Scan and pilot solves are not in the per-draw solves below. Weights w = p_thetab / q_b <= 2 with p_thetab the draw's own density (its own R when rho / nug are drawn, -log|R| / 2 included); Qbar_b = Q0 + mean(w (F - Q0)), s2_b = var(w (F - Q0)) (unbiased since E_q w = 1; centring at the theta0 means Q0 removes the weights' spread from near-constant statistics such as E[lambda]); T_b = c + E_b / P_b, E_b = mean(w (lambda - c)+), P_b = mean(w 1{lambda > c}); s2 its delta-method variance per sample, var(w [(lambda - c)+ - (T_b - c) 1{lambda > c}], ddof 1) / P_b^2 (li.weighted_tail_mean; variance of T_b = s2 / R); k the raw exceeder count, sk2 NaN, no draw dropped. ESS fraction = (sum w)^2 / (R sum w^2) over the R samples of a draw; effective exceeder count = (sum w 1{lambda > c})^2 / sum w^2 1{lambda > c}.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share g prod | share g common | share g nominal | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|
| all | 0.659 (0.466) | 2 | 0.495 | 0.505 | 0 | 0 | λ1486>32.47): 2.17 / 10.3 (P_b = 0 in 0 draws); λ1493>31.50): 3.6 / 19.5 (P_b = 0 in 0 draws) |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ1486>32.47) | 56 | 40.2 ± 8.1 | 32.6 | 162 | 64.7 | 35.3 | 0 | 0 of 100 |
| T(λ1493>31.50) | 55.2 | 32.4 ± 6.4 | 31.8 | 125 | 57.9 | 23.6 | 0 | 0 of 100 |

