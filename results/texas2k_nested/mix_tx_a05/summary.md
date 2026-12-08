# LMP sensitivity interval, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 20000 samples (7.88 ms OPF time per sample, 8.38 ms incl. the 284 warm-start Network.solve calls of the dual-face LPs; plus 852 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 26 lines, growing per worker to at most 43; 20048 LP solves of which 48 re-solves (pilot 7.4 s, not counted); plus 284 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 201.1 km, per-zone beta 0.000-1.000, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh; shed 0 MW.
Sample median LMP: 7293 188.64 $/MWh, 7049 34.47 $/MWh.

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
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), (Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step 0.2656, on 1000 common normals (seed [20261950, 13]) through the models at nug 0.2344 / 0.7656 (h = 0.2656, ell and beta interpolated in nug_grid.parquet); 2000 extra OPF solves (32 s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise dominated in this many dimensions. The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2656, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.93]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.93 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.27, spread 2.01, tail 1.19, skew 1.65, rho 0.40, nug 0.04, nug_up 0.19, nug_dn 0.00

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 302 ± 6.3 | 172 ± 20 (B² 2.94e+04 ± 6.8e+03) | 81.1 ± 28 (B² 6.57e+03 ± 4.6e+03) | B² -504 ± 8.2e+02, B < 33.7 | B² -220 ± 1e+03, B < 43.3 | 22.8 ± 4.5 (B² 519 ± 2.1e+02) | 22.7 ± 4.5 (B² 518 ± 2e+02) | 23.7 ± 4.7 (B² 562 ± 2.2e+02) | 25.4 ± 18 (B² 643 ± 9.1e+02) | B² -7.54e+04 ± 1.5e+05, B < 470 | B² -1.24e+04 ± 6.4e+04, B < 339 | B² -1.4e+04 ± 2.5e+04, B < 188 |
| E[λ7049] | 81.9 ± 2.9 | 75.4 ± 8.9 (B² 5.69e+03 ± 1.3e+03) | 43.4 ± 13 (B² 1.88e+03 ± 1.1e+03) | B² -133 ± 1.8e+02, B < 15.2 | 14.9 ± 12 (B² 223 ± 3.7e+02) | 11.6 ± 2.1 (B² 135 ± 50) | 11.6 ± 2.1 (B² 134 ± 49) | 12.1 ± 2.2 (B² 146 ± 54) | 11.2 ± 7.3 (B² 125 ± 1.6e+02) | B² -1.55e+04 ± 3.2e+04, B < 221 | B² -2.82e+03 ± 1.4e+04, B < 158 | B² -3.09e+03 ± 5.4e+03, B < 87.6 |
| P(λ7293>234.97) | 0.0998 ± 0.0021 | 0.0459 ± 0.0061 (B² 0.00211 ± 0.00056) | 0.022 ± 0.011 (B² 0.000485 ± 0.00049) | 0.00215 ± 0.014 (B² 4.6e-06 ± 6e-05) | 0.00644 ± 0.0062 (B² 4.15e-05 ± 8e-05) | 0.00191 ± 0.0016 (B² 3.65e-06 ± 6e-06) | 0.00191 ± 0.0016 (B² 3.64e-06 ± 5.9e-06) | 0.00199 ± 0.0016 (B² 3.95e-06 ± 6.5e-06) | 0.0527 ± 0.0055 (B² 0.00278 ± 0.00058) | 0.12 ± 0.14 (B² 0.0144 ± 0.034) | 0.0203 ± 0.22 (B² 0.000414 ± 0.0088) | 0.0264 ± 0.077 (B² 0.000699 ± 0.0041) |
| P(λ7049>38.27) | 0.1 ± 0.0021 | 0.104 ± 0.0059 (B² 0.0107 ± 0.0012) | 0.0471 ± 0.011 (B² 0.00222 ± 0.001) | 0.00566 ± 0.0091 (B² 3.21e-05 ± 0.0001) | 0.0159 ± 0.0077 (B² 0.000253 ± 0.00024) | 0.00594 ± 0.0015 (B² 3.53e-05 ± 1.8e-05) | 0.00593 ± 0.0015 (B² 3.52e-05 ± 1.8e-05) | 0.00618 ± 0.0015 (B² 3.82e-05 ± 1.9e-05) | 0.0199 ± 0.0051 (B² 0.000395 ± 0.0002) | 0.282 ± 0.12 (B² 0.0793 ± 0.07) | 0.045 ± 0.12 (B² 0.00202 ± 0.011) | 0.0593 ± 0.056 (B² 0.00352 ± 0.0066) |
| P(shed) | 0.0142 ± 0.00084 | 0.0225 ± 0.0027 (B² 0.000508 ± 0.00012) | 0.0112 ± 0.0038 (B² 0.000126 ± 8.6e-05) | B² -4.89e-06 ± 1.5e-05, B < 0.00494 | 0.00209 ± 0.005 (B² 4.35e-06 ± 2.1e-05) | 0.00321 ± 0.00059 (B² 1.03e-05 ± 3.8e-06) | 0.00321 ± 0.00059 (B² 1.03e-05 ± 3.8e-06) | 0.00335 ± 0.00062 (B² 1.12e-05 ± 4.1e-06) | 0.004 ± 0.0022 (B² 1.6e-05 ± 1.8e-05) | B² -0.00159 ± 0.0029, B < 0.0645 | B² -0.000192 ± 0.0012, B < 0.0477 | B² -0.000259 ± 0.00048, B < 0.0264 |
| E[λ_up 7293] | 307 ± 6.6 | 176 ± 21 (B² 3.1e+04 ± 7.3e+03) | 90.6 ± 30 (B² 8.2e+03 ± 5.4e+03) | B² -717 ± 9.1e+02, B < 33.1 | 10.2 ± 64 (B² 103 ± 1.3e+03) | 23 ± 4.6 (B² 530 ± 2.1e+02) | 23 ± 4.6 (B² 529 ± 2.1e+02) | 24 ± 4.8 (B² 574 ± 2.3e+02) | 30.6 ± 18 (B² 935 ± 1.1e+03) | B² -5.08e+04 ± 1.7e+05, B < 535 | B² -3.44e+04 ± 7.2e+04, B < 331 | B² -1.92e+04 ± 2.8e+04, B < 192 |
| E[λ_dn 7293] | 266 ± 4 | 114 ± 13 (B² 1.31e+04 ± 2.9e+03) | 57.5 ± 18 (B² 3.31e+03 ± 2.1e+03) | B² -63.1 ± 3.7e+02, B < 26.1 | 10.2 ± 23 (B² 105 ± 4.6e+02) | 15.8 ± 2.9 (B² 248 ± 90) | 15.7 ± 2.9 (B² 248 ± 90) | 16.4 ± 3 (B² 269 ± 98) | 21.6 ± 10 (B² 468 ± 4.5e+02) | B² -3.64e+04 ± 6.6e+04, B < 310 | B² -2.38e+03 ± 2.8e+04, B < 234 | B² -5.68e+03 ± 1.1e+04, B < 128 |
| E[λ_up−λ_dn 7293] | 40.4 ± 2.7 | 61.9 ± 8.7 (B² 3.83e+03 ± 1.1e+03) | 32.5 ± 13 (B² 1.06e+03 ± 8.4e+02) | B² -187 ± 1.6e+02, B < 11.4 | B² -26.3 ± 2.4e+02, B < 21.1 | 7.22 ± 1.9 (B² 52.1 ± 28) | 7.21 ± 1.9 (B² 52 ± 28) | 7.51 ± 2 (B² 56.4 ± 30) | 7.96 ± 9.7 (B² 63.4 ± 1.5e+02) | 69.7 ± 2.5e+02 (B² 4.86e+03 ± 3.5e+04) | B² -8.71e+03 ± 1.2e+04, B < 126 | B² -2.94e+03 ± 4.8e+03, B < 81.6 |
| E[(λ7293−234.97)+] | 106 ± 6.3 | 170 ± 20 (B² 2.88e+04 ± 6.7e+03) | 78.2 ± 28 (B² 6.11e+03 ± 4.4e+03) | B² -518 ± 8.1e+02, B < 33.3 | B² -232 ± 1e+03, B < 42.9 | 22.6 ± 4.5 (B² 509 ± 2e+02) | 22.5 ± 4.5 (B² 507 ± 2e+02) | 23.5 ± 4.7 (B² 551 ± 2.2e+02) | 23.4 ± 18 (B² 546 ± 8.4e+02) | B² -8.06e+04 ± 1.5e+05, B < 461 | B² -7.65e+03 ± 6.3e+04, B < 343 | B² -1.29e+04 ± 2.4e+04, B < 189 |
| E[(λ7049−38.27)+] | 47.4 ± 2.9 | 74.3 ± 8.8 (B² 5.52e+03 ± 1.3e+03) | 43.3 ± 13 (B² 1.87e+03 ± 1.1e+03) | B² -133 ± 1.8e+02, B < 15.2 | 15 ± 12 (B² 224 ± 3.7e+02) | 11.6 ± 2.1 (B² 135 ± 50) | 11.6 ± 2.1 (B² 135 ± 49) | 12.1 ± 2.2 (B² 146 ± 54) | 11.1 ± 7.3 (B² 123 ± 1.6e+02) | B² -1.58e+04 ± 3.2e+04, B < 221 | B² -2.62e+03 ± 1.4e+04, B < 158 | B² -3.04e+03 ± 5.4e+03, B < 87.7 |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.4, sample 100.0, pilot 7.4, nug_pairs 31.7, solve 157.6, face 117.8, band 0.1, nested 259.3
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 239.1 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 7293 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 307 ± 6.6 | 266 ± 4 | 302 ± 6.3 | 40.4 ± 2.7 | 5072 | 0.0142 | 284 | 852 | 0 | 0 | 0 |

## Nested runs (true theta draws)

B = 100 parameter draws x R = 100 samples, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261950, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261950, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Groups drawn independently (--corr-pairs none or the case default). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.93], not centred on nug0 = 0.5 (midpoint 0.47), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (10000 solves)

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 302 ± 6.3 | 364 ± 42 | 191 ± 22 | 192 – 1.42e+03 | -12.3 – 616 | 159 | 131 |
| E[λ7049] | 81.9 ± 2.9 | 197 ± 25 | 89 ± 10 | 32.3 – 669 | -64.5 – 228 | 84 | 63.3 |
| P(λ7293>234.97) | 0.0998 ± 0.0021 | 0.0897 ± 0.0085 | 0.0736 ± 0.0064 | 0.0151 – 0.337 | -0.0213 – 0.221 | 0.0187 | 0.0343 |
| P(λ7049>38.27) | 0.1 ± 0.0021 | 0.147 ± 0.013 | 0.117 ± 0.0069 | 0.00896 – 0.504 | -0.0922 – 0.292 | 0.0548 | 0.0374 |
| P(shed) | 0.0142 ± 0.00084 | 0.053 ± 0.0064 | 0.0257 ± 0.0029 | -0.000141 – 0.173 | -0.0281 – 0.0565 | 0.0236 | 0.0182 |
| E[λ_up 7293] | 307 ± 6.6 | 375 ± 43 | 200 ± 23 | 192 – 1.5e+03 | -22.3 – 636 | 163 | 136 |
| E[λ_dn 7293] | 266 ± 4 | 257 ± 32 | 131 ± 14 | 190 – 1.03e+03 | 51.1 – 482 | 111 | 86.6 |
| E[λ_up−λ_dn 7293] | 40.4 ± 2.7 | 119 ± 13 | 69.2 ± 10 | -0.786 – 412 | -73.4 – 154 | 52.3 | 55.4 |
| E[(λ7293−234.97)+] | 106 ± 6.3 | 361 ± 42 | 188 ± 22 | -0.794 – 1.21e+03 | -203 – 415 | 159 | 131 |
| E[(λ7049−38.27)+] | 47.4 ± 2.9 | 196 ± 25 | 88 ± 10 | -0.401 – 632 | -97.3 – 192 | 84 | 63.2 |


## Inner importance sampling

Inner samples (R = 100 per outer draw) from q_b = alpha p_thetab + (1 - alpha) g_c, alpha = 0.5, g_c = 1-D tilt of theta0 in the whitened normal-score space (tail_proposal): 4 direction(s) u (mean of the whitened scores of the [998, 798, 1317, 473] theta0 errors (of 20000, kept in memory from the theta0 run) with LMP > c, union over the test buses; one tilt per bus, equal mixture, if the cosine with the union direction is below 0.8, or one per k-means cluster if --tail-clusters K; cosines [0.569, 0.533, 0.647, 0.44]), s = u.w ~ t_4 with location [2.249, 2.424, 1.986, 2.895], scale [0.665, 0.681, 0.645, 0.743] (fitted sd x 1.2), orthogonal part N(0, I); applied to the draw's own p_thetab (own whitening, shapes, bias, scale; no chain through theta0): log g_b / p_thetab = log t - log phi exactly. No extra solves for the proposal. Weights w = p_thetab / q_b <= 2 with p_thetab the draw's own density (its own R when rho / nug are drawn, -log|R| / 2 included); Qbar_b = Q0 + mean(w (F - Q0)), s2_b = var(w (F - Q0)) (unbiased since E_q w = 1; centring at the theta0 means Q0 removes the weights' spread from near-constant statistics such as E[lambda]); T_b = c + E_b / P_b, E_b = mean(w (lambda - c)+), P_b = mean(w 1{lambda > c}); s2 its delta-method variance per sample, var(w [(lambda - c)+ - (T_b - c) 1{lambda > c}], ddof 1) / P_b^2 (li.weighted_tail_mean; variance of T_b = s2 / R); k the raw exceeder count, sk2 NaN, no draw dropped. ESS fraction = (sum w)^2 / (R sum w^2) over the R samples of a draw; effective exceeder count = (sum w 1{lambda > c})^2 / sum w^2 1{lambda > c}.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share g prod | share g common | share g nominal | effective exceeders min / median per bus |
|---|---|---|---|---|---|---|---|
| all | 0.654 (0.555) | 1.97 | 0.502 | 0.498 | 0 | 0 | λ7293>234.97): 0 / 8.43 (P_b = 0 in 1 draws); λ7049>38.27): 1 / 9.15 (P_b = 0 in 0 draws) |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ7293>234.97) | 1.3e+03 | 1.84e+03 ± 1.8e+02 | 241 | 6.05e+03 | 2.25e+03 | 834 | 0 | 1 of 100 |
| T(λ7049>38.27) | 512 | 447 ± 77 | 42.2 | 1.69e+03 | 652 | 320 | 2 | 0 of 100 |

