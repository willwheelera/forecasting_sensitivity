# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (1.85 ms OPF time per sample, 1.98 ms incl. the 3 warm-start Network.solve calls of the dual-face LPs; plus 9 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 13; 2000 LP solves of which 0 re-solves (pilot 4.0 s, not counted); plus 3 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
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
E[score] check, max |t| over parameters: bias 2.15, spread 1.77, tail 2.85, skew 1.48, rho 0.87, nug 0.54, nug_up 0.54, nug_dn 0.54

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 36.2 ± 1.9 | 5.83 ± 6.7 (B² 34 ± 79) | B² -45.9 ± 1.6e+02, B < 16.8 | 4.37 ± 52 (B² 19.1 ± 4.5e+02) | B² -18 ± 1.5e+02, B < 16.7 | 2.9 ± 2.6 (B² 8.43 ± 15) | 3.3 ± 3 (B² 10.9 ± 20) | 2.7 ± 2.4 (B² 7.28 ± 13) | B² -353 ± 8.9e+02, B < 37.7 | B² -1.68e+03 ± 4.2e+03, B < 81.8 | B² -598 ± 1.5e+03, B < 49.3 |
| E[λ1493] | 35.1 ± 1.7 | 5.42 ± 6.3 (B² 29.4 ± 68) | B² -39.4 ± 1.4e+02, B < 15.6 | 4.06 ± 48 (B² 16.5 ± 3.9e+02) | B² -15.3 ± 1.3e+02, B < 15.5 | 2.7 ± 2.4 (B² 7.28 ± 13) | 3.06 ± 2.7 (B² 9.38 ± 17) | 2.51 ± 2.2 (B² 6.29 ± 11) | B² -302 ± 7.6e+02, B < 35 | B² -1.43e+03 ± 3.6e+03, B < 75.9 | B² -512 ± 1.3e+03, B < 45.8 |
| E[λ651] | 37.2 ± 2 | 6.21 ± 7.2 (B² 38.6 ± 90) | B² -52.6 ± 1.9e+02, B < 18 | 4.68 ± 55 (B² 21.9 ± 5.2e+02) | B² -20.7 ± 1.7e+02, B < 17.8 | 3.1 ± 2.8 (B² 9.61 ± 17) | 3.52 ± 3.2 (B² 12.4 ± 22) | 2.88 ± 2.6 (B² 8.3 ± 15) | B² -405 ± 1e+03, B < 40.3 | B² -1.92e+03 ± 4.8e+03, B < 87.4 | B² -686 ± 1.7e+03, B < 52.7 |
| E[λ818] | 21.2 ± 0.076 | 0.417 ± 0.1 (B² 0.174 ± 0.085) | B² -0.157 ± 0.21, B < 0.519 | B² -0.0432 ± 0.35, B < 0.808 | B² -0.0604 ± 0.1, B < 0.379 | B² -0.00593 ± 0.011, B < 0.123 | B² -0.00764 ± 0.014, B < 0.14 | B² -0.00512 ± 0.0091, B < 0.114 | B² -1.54 ± 2.2, B < 1.68 | B² -7.28 ± 10, B < 3.66 | B² -2.63 ± 3.7, B < 2.19 |
| P(λ1486>32.50) | 0.0865 ± 0.0063 | 0.0336 ± 0.0088 (B² 0.00113 ± 0.00059) | B² -0.000908 ± 0.0014, B < 0.0444 | B² -0.000575 ± 0.00047, B < 0.019 | B² -1.99e-05 ± 0.00037, B < 0.0269 | 0.00523 ± 0.0082 (B² 2.73e-05 ± 8.6e-05) | 0.00593 ± 0.0093 (B² 3.52e-05 ± 0.00011) | 0.00486 ± 0.0076 (B² 2.36e-05 ± 7.4e-05) | B² -0.00868 ± 0.018, B < 0.165 | B² -0.0413 ± 0.085, B < 0.359 | B² -0.0147 ± 0.031, B < 0.216 |
| P(λ1493>31.50) | 0.097 ± 0.0066 | 0.0463 ± 0.006 (B² 0.00214 ± 0.00055) | 0.0102 ± 0.088 (B² 0.000105 ± 0.0018) | B² -0.000444 ± 0.00049, B < 0.0231 | B² -0.000207 ± 0.00041, B < 0.0247 | B² -4.27e-05 ± 6e-05, B < 0.00884 | B² -5.5e-05 ± 7.8e-05, B < 0.01 | B² -3.69e-05 ± 5.2e-05, B < 0.00822 | B² -0.0131 ± 0.02, B < 0.162 | B² -0.0621 ± 0.093, B < 0.353 | B² -0.0224 ± 0.034, B < 0.212 |
| P(λ651>33.38) | 0.1 ± 0.0067 | 0.0286 ± 0.011 (B² 0.000815 ± 0.00064) | 0.0534 ± 0.034 (B² 0.00285 ± 0.0036) | B² -0.000441 ± 0.00047, B < 0.0222 | B² -0.000125 ± 0.00042, B < 0.0267 | 0.00362 ± 0.012 (B² 1.31e-05 ± 8.5e-05) | 0.00411 ± 0.013 (B² 1.69e-05 ± 0.00011) | 0.00336 ± 0.011 (B² 1.13e-05 ± 7.3e-05) | 0.182 ± 0.14 (B² 0.0333 ± 0.051) | 0.399 ± 0.3 (B² 0.159 ± 0.24) | 0.238 ± 0.18 (B² 0.0565 ± 0.087) |
| P(λ818>22.82) | 0.0925 ± 0.0065 | 0.0619 ± 0.0086 (B² 0.00383 ± 0.0011) | 0.0228 ± 0.044 (B² 0.000522 ± 0.002) | B² -0.000293 ± 0.00079, B < 0.036 | B² -0.000115 ± 0.00063, B < 0.034 | B² -3.32e-06 ± 5.9e-05, B < 0.0107 | B² -4.28e-06 ± 7.6e-05, B < 0.0122 | B² -2.87e-06 ± 5.1e-05, B < 0.00997 | B² -0.0129 ± 0.019, B < 0.158 | B² -0.0613 ± 0.09, B < 0.343 | B² -0.0219 ± 0.032, B < 0.206 |
| P(shed) | 0.0015 ± 0.00087 | 0.00239 ± 0.0034 (B² 5.72e-06 ± 1.6e-05) | B² -1.11e-05 ± 3.7e-05, B < 0.00788 | 0.00186 ± 0.026 (B² 3.45e-06 ± 9.5e-05) | B² -2.22e-06 ± 3.3e-05, B < 0.00798 | 0.00155 ± 0.0012 (B² 2.39e-06 ± 3.7e-06) | 0.00176 ± 0.0014 (B² 3.08e-06 ± 4.7e-06) | 0.00144 ± 0.0011 (B² 2.07e-06 ± 3.2e-06) | B² -5.79e-05 ± 0.00019, B < 0.0181 | B² -0.000276 ± 0.00091, B < 0.0392 | B² -9.79e-05 ± 0.00033, B < 0.0237 |
| E[λ_up 1486] | 36.2 ± 1.9 | 5.83 ± 6.7 (B² 34 ± 79) | B² -45.9 ± 1.6e+02, B < 16.8 | 4.37 ± 52 (B² 19.1 ± 4.5e+02) | B² -18 ± 1.5e+02, B < 16.7 | 2.9 ± 2.6 (B² 8.43 ± 15) | 3.3 ± 3 (B² 10.9 ± 20) | 2.7 ± 2.4 (B² 7.28 ± 13) | B² -353 ± 8.9e+02, B < 37.7 | B² -1.68e+03 ± 4.2e+03, B < 81.8 | B² -598 ± 1.5e+03, B < 49.3 |
| E[λ_dn 1486] | 36.2 ± 1.9 | 5.83 ± 6.7 (B² 34 ± 79) | B² -45.9 ± 1.6e+02, B < 16.8 | 4.37 ± 52 (B² 19.1 ± 4.5e+02) | B² -18 ± 1.5e+02, B < 16.7 | 2.9 ± 2.6 (B² 8.43 ± 15) | 3.3 ± 3 (B² 10.9 ± 20) | 2.7 ± 2.4 (B² 7.28 ± 13) | B² -353 ± 8.9e+02, B < 37.7 | B² -1.68e+03 ± 4.2e+03, B < 81.8 | B² -598 ± 1.5e+03, B < 49.3 |
| E[λ_up−λ_dn 1486] | 1.14e-06 ± 1e-06 | 1.13e-06 ± 1e-05 (B² 1.28e-12 ± 2.4e-11) | B² -1.09e-12 ± 9.4e-11, B < 1.37e-05 | 2.07e-06 ± 3.2e-05 (B² 4.3e-12 ± 1.3e-10) | 7.92e-07 ± 4.3e-05 (B² 6.28e-13 ± 6.8e-11) | 6.79e-07 ± 1.8e-06 (B² 4.61e-13 ± 2.4e-12) | 7.71e-07 ± 2e-06 (B² 5.94e-13 ± 3.1e-12) | 6.31e-07 ± 1.7e-06 (B² 3.98e-13 ± 2.1e-12) | B² -1.62e-11 ± 4.3e-10, B < 2.9e-05 | B² -7.72e-11 ± 2e-09, B < 6.29e-05 | B² -2.73e-11 ± 7.3e-10, B < 3.79e-05 |
| E[(λ1486−32.50)+] | 3.89 ± 1.9 | 5.85 ± 6.7 (B² 34.2 ± 79) | B² -45.8 ± 1.6e+02, B < 16.8 | 4.41 ± 51 (B² 19.5 ± 4.5e+02) | B² -17.7 ± 1.5e+02, B < 16.7 | 2.9 ± 2.6 (B² 8.4 ± 15) | 3.29 ± 3 (B² 10.8 ± 19) | 2.69 ± 2.4 (B² 7.26 ± 13) | B² -353 ± 8.9e+02, B < 37.7 | B² -1.67e+03 ± 4.2e+03, B < 81.8 | B² -598 ± 1.5e+03, B < 49.3 |
| E[(λ1493−31.50)+] | 3.61 ± 1.7 | 5.42 ± 6.3 (B² 29.4 ± 68) | B² -39.4 ± 1.4e+02, B < 15.6 | 4.04 ± 48 (B² 16.3 ± 3.9e+02) | B² -15.2 ± 1.3e+02, B < 15.5 | 2.69 ± 2.4 (B² 7.26 ± 13) | 3.06 ± 2.7 (B² 9.36 ± 17) | 2.5 ± 2.2 (B² 6.27 ± 11) | B² -303 ± 7.6e+02, B < 35 | B² -1.44e+03 ± 3.6e+03, B < 75.9 | B² -513 ± 1.3e+03, B < 45.8 |
| E[(λ651−33.38)+] | 4.17 ± 2 | 6.26 ± 7.2 (B² 39.2 ± 90) | B² -52.4 ± 1.9e+02, B < 18 | 4.76 ± 54 (B² 22.7 ± 5.2e+02) | B² -20.3 ± 1.7e+02, B < 17.9 | 3.09 ± 2.8 (B² 9.57 ± 17) | 3.51 ± 3.2 (B² 12.3 ± 22) | 2.88 ± 2.6 (B² 8.27 ± 15) | B² -404 ± 1e+03, B < 40.3 | B² -1.92e+03 ± 4.8e+03, B < 87.4 | B² -685 ± 1.7e+03, B < 52.7 |
| E[(λ818−22.82)+] | 0.123 ± 0.01 | 0.0811 ± 0.014 (B² 0.00658 ± 0.0023) | B² -0.000493 ± 0.0043, B < 0.0903 | B² -0.00122 ± 0.0023, B < 0.0575 | B² -0.000439 ± 0.0016, B < 0.0532 | B² -4e-05 ± 0.00014, B < 0.0157 | B² -5.15e-05 ± 0.00018, B < 0.0178 | B² -3.45e-05 ± 0.00012, B < 0.0146 | B² -0.014 ± 0.046, B < 0.28 | B² -0.0688 ± 0.22, B < 0.607 | B² -0.0236 ± 0.079, B < 0.366 |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.6, sample 13.3, pilot 4.0, solve 3.7, face 0.2, band 0.0, scan 54.7, nested 65.3
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 16.8 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 36.2 ± 1.9 | 36.2 ± 1.9 | 36.2 ± 1.9 | 1.14e-06 ± 1e-06 | 0.00202 | 0.0015 | 3 | 9 | 0 | 0 | 0 |

## Nested runs (true theta draws)

B = 5 parameter draws x R = 100 samples, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261900, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261900, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Same-zone errors drawn jointly (--corr-pairs log_s:inv_nu,bias:inv_nu) with r = {'log_s|inv_nu': -0.458, 'bias|inv_nu': -0.203} (cross-tracking corr.parquet, primary, target ii), marginals unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly (variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); single-group variants are unchanged. Correlated pairs are the default for ny (--corr-pairs none gives independent draws); texas2k defaults to independent. Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included); with the pairs drawn jointly, B = sqrt(B² (independent) + cross terms), the quadratic form g^T D C D g with the draws' r (cross_group_effect.cross_b2, debiased like B²; λ_up, λ_dn use the E[λ] gradient, as their B equals it; falls back to B (independent) where the cross term is n/a, e.g. λ_up−λ_dn). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.3], not centred on nug0 = 0.12 (midpoint 0.155), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (1250 solves)

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 36.2 ± 1.9 | 3.66 ± 1.3 | nan | 32.5 – 39.7 | n/a | -1.58 | 0.853 |
| E[λ1493] | 35.1 ± 1.7 | 3.39 ± 1.2 | nan | 31.7 – 38.4 | n/a | -1.47 | 0.791 |
| E[λ651] | 37.2 ± 2 | 3.91 ± 1.4 | nan | 33.2 – 41 | n/a | -1.69 | 0.913 |
| E[λ818] | 21.2 ± 0.076 | 0.346 ± 0.089 | nan | 20.8 – 21.6 | n/a | 0.0377 | 0.178 |
| P(λ1486>32.50) | 0.0865 ± 0.0063 | 0 ± nan | nan | 0.0621 – 0.0943 | n/a | -0.00693 | 0.0221 |
| P(λ1493>31.50) | 0.097 ± 0.0066 | 0.0493 ± 0.0061 | nan | 0.0548 – 0.16 | n/a | 0.00612 | 0.0197 |
| P(λ651>33.38) | 0.1 ± 0.0067 | 0.0333 ± 0.017 | 0.191 ± 0.13 | 0.0566 – 0.153 | -0.214 – 0.414 | -0.00479 | 0.0291 |
| P(λ818>22.82) | 0.0925 ± 0.0065 | 0.0516 ± 0.018 | nan | 0.0524 – 0.169 | n/a | 0.00107 | 0.0202 |
| P(shed) | 0.0015 ± 0.00087 | 0.00151 ± 0.00055 | nan | 5.02e-05 – 0.00305 | n/a | -0.000589 | 0.000406 |
| E[λ_up 1486] | 36.2 ± 1.9 | 3.66 ± 1.3 | nan | 32.5 – 39.7 | n/a | -1.58 | 0.853 |
| E[λ_dn 1486] | 36.2 ± 1.9 | 3.66 ± 1.3 | nan | 32.5 – 39.7 | n/a | -1.58 | 0.853 |
| E[λ_up−λ_dn 1486] | 1.14e-06 ± 1e-06 | 5.19e-07 ± 1.9e-07 | nan | 1.4e-08 – 1.08e-06 | n/a | -8.17e-07 | 2.03e-07 |
| E[(λ1486−32.50)+] | 3.89 ± 1.9 | 3.64 ± 1.3 | nan | 0.249 – 7.44 | n/a | -1.56 | 0.853 |
| E[(λ1493−31.50)+] | 3.61 ± 1.7 | 3.37 ± 1.2 | nan | 0.238 – 6.89 | n/a | -1.45 | 0.79 |
| E[(λ651−33.38)+] | 4.17 ± 2 | 3.89 ± 1.4 | nan | 0.266 – 7.97 | n/a | -1.67 | 0.914 |
| E[(λ818−22.82)+] | 0.123 ± 0.01 | 0.0834 ± 0.031 | nan | 0.0747 – 0.253 | n/a | 0.00776 | 0.0283 |


## Inner importance sampling

Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = 50 from p_thetab (round(alpha R), alpha = 0.5, R = 100) shared by every test bus, and n_j = [50, 50, 50, 50] from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, symmetric t_4 components at scale 1 sd_b(y), 4 bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. Every bus uses all N = 250 samples with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = 5. Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of w [(lambda - c)+ - (T_b - c) 1{lambda > c}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). Scan and pilot per bus (theta0, not in the per-draw solves below; total 14132 scan + 8000 pilot solves, 55 s): test bus 0: K 29, scan 2648, pilot 2000 (558 hits); test bus 1: K 29, scan 2692, pilot 2000 (678 hits); test bus 2: K 29, scan 2648, pilot 2000 (691 hits); test bus 3: K 15, scan 6144, pilot 2000 (651 hits). Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share bus 0 group | share bus 1 group | share bus 2 group | share bus 3 group | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|---|
| all | 0.427 (0.364) | 4.13 | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 | λ1486>32.50): 7.64 / 12 (P_b = 0 in 0 draws); λ1493>31.50): 11 / 26 (P_b = 0 in 0 draws); λ651>33.38): 8.05 / 9.05 (P_b = 0 in 0 draws); λ818>22.82): 8.85 / 18.5 (P_b = 0 in 0 draws) |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ1486>32.50) | 77.5 | 39.8 ± 14 | 34.9 | 117 | 59.6 | 12.4 | 0 | 0 of 5 |
| T(λ1493>31.50) | 68.7 | 19.3 ± 6.6 | 33.6 | 76.3 | 48.5 | 6.29 | 0 | 0 of 5 |
| T(λ651>33.38) | 75.1 | 44.2 ± 15 | 35.1 | 130 | 64.1 | 17.2 | 0 | 0 of 5 |
| T(λ818>22.82) | 24.2 | 0.145 ± 0.13 | 24 | 24.5 | 24.2 | 0.201 | 0 | 0 of 5 |

