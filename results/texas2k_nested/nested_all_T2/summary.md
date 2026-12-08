# LMP sensitivity interval, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 100000 samples (8.93 ms OPF time per sample, 9.33 ms incl. the 1484 warm-start Network.solve calls of the dual-face LPs; plus 4452 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 26 lines, growing per worker to at most 89; 100163 LP solves of which 163 re-solves (pilot 6.6 s, not counted); plus 1484 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 201.1 km, per-zone beta 0.000-1.000, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh; shed 0 MW.
Sample median LMP: 7293 188.84 $/MWh, 7049 34.44 $/MWh.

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
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), (Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step 0.2656, on 5000 common normals (seed [20261950, 13]) through the models at nug 0.2344 / 0.7656 (h = 0.2656, ell and beta interpolated in nug_grid.parquet); 10000 extra OPF solves (42 s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise dominated in this many dimensions. The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2656, the sd (hi - lo) / sqrt(12) of nug uniform on [0.01, 0.93]; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.93 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.27, spread 1.84, tail 1.93, skew 1.52, rho 0.58, nug 0.65, nug_up 0.66, nug_dn 0.64

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se | B nug_score ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 307 ± 2.9 | 162 ± 9.1 (B² 2.62e+04 ± 2.9e+03) | 86.5 ± 13 (B² 7.49e+03 ± 2.3e+03) | B² -70.1 ± 1.7e+02, B < 16.4 | 31.1 ± 11 (B² 965 ± 6.7e+02) | 18 ± 2.2 (B² 325 ± 78) | 18 ± 2.2 (B² 324 ± 78) | 18.8 ± 2.2 (B² 352 ± 84) | 17.3 ± 7.3 (B² 301 ± 2.5e+02) | 325 ± 1.6e+02 (B² 1.06e+05 ± 1.1e+05) | B² -5.88e+03 ± 1.4e+04, B < 150 | B² -3.64e+03 ± 5.5e+03, B < 86.1 |
| E[λ7049] | 84 ± 1.3 | 76.9 ± 4.2 (B² 5.92e+03 ± 6.5e+02) | 40.3 ± 5.8 (B² 1.62e+03 ± 4.7e+02) | B² -26.9 ± 38, B < 6.97 | 14 ± 5 (B² 196 ± 1.4e+02) | 9.64 ± 1 (B² 92.9 ± 19) | 9.63 ± 1 (B² 92.7 ± 19) | 10 ± 1 (B² 101 ± 21) | 5.7 ± 3 (B² 32.5 ± 35) | 144 ± 73 (B² 2.06e+04 ± 2.1e+04) | B² -465 ± 2.9e+03, B < 73.5 | B² -795 ± 1.1e+03, B < 38.3 |
| P(λ7293>234.97) | 0.0994 ± 0.00095 | 0.0404 ± 0.0027 (B² 0.00163 ± 0.00022) | 0.0247 ± 0.0043 (B² 0.000612 ± 0.00021) | 0.00456 ± 0.0022 (B² 2.08e-05 ± 2e-05) | 0.0101 ± 0.002 (B² 0.000102 ± 4.1e-05) | 0.00178 ± 0.00063 (B² 3.17e-06 ± 2.2e-06) | 0.00178 ± 0.00063 (B² 3.16e-06 ± 2.2e-06) | 0.00185 ± 0.00065 (B² 3.43e-06 ± 2.4e-06) | 0.0535 ± 0.0025 (B² 0.00287 ± 0.00027) | 0.186 ± 0.054 (B² 0.0346 ± 0.02) | 0.0891 ± 0.035 (B² 0.00793 ± 0.0063) | 0.0617 ± 0.022 (B² 0.00381 ± 0.0027) |
| P(λ7049>38.29) | 0.0996 ± 0.00095 | 0.102 ± 0.0026 (B² 0.0104 ± 0.00053) | 0.0383 ± 0.0045 (B² 0.00147 ± 0.00035) | 0.00404 ± 0.0029 (B² 1.63e-05 ± 2.4e-05) | 0.0132 ± 0.003 (B² 0.000174 ± 7.8e-05) | 0.00719 ± 0.00065 (B² 5.16e-05 ± 9.4e-06) | 0.00718 ± 0.00065 (B² 5.15e-05 ± 9.4e-06) | 0.00748 ± 0.00068 (B² 5.59e-05 ± 1e-05) | 0.0213 ± 0.0022 (B² 0.000453 ± 9.3e-05) | 0.175 ± 0.055 (B² 0.0307 ± 0.019) | B² -0.00117 ± 0.0017, B < 0.0469 | 0.0123 ± 0.034 (B² 0.000152 ± 0.00085) |
| P(shed) | 0.0148 ± 0.00038 | 0.0212 ± 0.0012 (B² 0.00045 ± 5.1e-05) | 0.0117 ± 0.0017 (B² 0.000138 ± 4e-05) | B² -5.17e-07 ± 3e-06, B < 0.00233 | 0.00469 ± 0.0014 (B² 2.2e-05 ± 1.3e-05) | 0.00255 ± 0.00029 (B² 6.5e-06 ± 1.5e-06) | 0.00255 ± 0.00029 (B² 6.48e-06 ± 1.5e-06) | 0.00265 ± 0.0003 (B² 7.04e-06 ± 1.6e-06) | 0.00168 ± 0.00095 (B² 2.82e-06 ± 3.2e-06) | 0.0428 ± 0.021 (B² 0.00183 ± 0.0018) | B² -8.69e-05 ± 0.00025, B < 0.0205 | B² -6.65e-05 ± 9.8e-05, B < 0.0114 |
| E[λ_up 7293] | 311 ± 3 | 167 ± 9.3 (B² 2.78e+04 ± 3.1e+03) | 89.4 ± 14 (B² 7.98e+03 ± 2.4e+03) | B² -103 ± 1.8e+02, B < 16 | 31.7 ± 11 (B² 1.01e+03 ± 7.1e+02) | 18.4 ± 2.2 (B² 338 ± 81) | 18.4 ± 2.2 (B² 337 ± 81) | 19.1 ± 2.3 (B² 366 ± 88) | 17.5 ± 7.5 (B² 305 ± 2.6e+02) | 339 ± 1.7e+02 (B² 1.15e+05 ± 1.1e+05) | B² -7.25e+03 ± 1.6e+04, B < 155 | B² -3.91e+03 ± 6.1e+03, B < 90.8 |
| E[λ_dn 7293] | 268 ± 1.8 | 105 ± 5.8 (B² 1.11e+04 ± 1.2e+03) | 57.5 ± 8.3 (B² 3.31e+03 ± 9.5e+02) | B² -10.4 ± 71, B < 11.4 | 21.8 ± 6.9 (B² 475 ± 3e+02) | 12.4 ± 1.4 (B² 155 ± 34) | 12.4 ± 1.4 (B² 154 ± 34) | 12.9 ± 1.4 (B² 167 ± 37) | 10.3 ± 4.3 (B² 106 ± 89) | 213 ± 1e+02 (B² 4.55e+04 ± 4.4e+04) | B² -2.24e+03 ± 5.8e+03, B < 97.1 | B² -1.5e+03 ± 2.3e+03, B < 55 |
| E[λ_up−λ_dn 7293] | 42.7 ± 1.3 | 61.3 ± 3.9 (B² 3.76e+03 ± 4.8e+02) | 31.7 ± 5.9 (B² 1e+03 ± 3.7e+02) | B² -20.8 ± 31, B < 6.48 | 9.54 ± 5 (B² 91 ± 95) | 5.94 ± 0.92 (B² 35.3 ± 11) | 5.94 ± 0.92 (B² 35.2 ± 11) | 6.19 ± 0.96 (B² 38.3 ± 12) | 6.99 ± 3.6 (B² 48.9 ± 50) | 122 ± 73 (B² 1.5e+04 ± 1.8e+04) | B² -1.65e+03 ± 2.8e+03, B < 62.9 | B² -683 ± 1.1e+03, B < 38.8 |
| E[(λ7293−234.97)+] | 112 ± 2.9 | 161 ± 9 (B² 2.58e+04 ± 2.9e+03) | 84.9 ± 13 (B² 7.21e+03 ± 2.2e+03) | B² -71 ± 1.7e+02, B < 16.3 | 30.2 ± 11 (B² 914 ± 6.5e+02) | 17.8 ± 2.1 (B² 318 ± 76) | 17.8 ± 2.1 (B² 317 ± 76) | 18.6 ± 2.2 (B² 345 ± 83) | 15.2 ± 7.3 (B² 230 ± 2.2e+02) | 310 ± 1.6e+02 (B² 9.62e+04 ± 1e+05) | B² -4.75e+03 ± 1.4e+04, B < 153 | B² -3.73e+03 ± 5.5e+03, B < 84.8 |
| E[(λ7049−38.29)+] | 49.5 ± 1.3 | 75.9 ± 4.2 (B² 5.76e+03 ± 6.4e+02) | 40.3 ± 5.8 (B² 1.62e+03 ± 4.7e+02) | B² -26.8 ± 38, B < 6.97 | 14 ± 5 (B² 196 ± 1.4e+02) | 9.64 ± 1 (B² 92.9 ± 19) | 9.63 ± 1 (B² 92.7 ± 19) | 10 ± 1 (B² 101 ± 21) | 5.62 ± 3 (B² 31.6 ± 34) | 143 ± 73 (B² 2.05e+04 ± 2.1e+04) | B² -441 ± 2.9e+03, B < 73.5 | B² -794 ± 1.1e+03, B < 38.3 |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.4, sample 461.5, pilot 6.6, nug_pairs 42.5, solve 892.6, face 557.5, band 0.3, nested 993.6
Workers: 8. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 866.4 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 7293 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 311 ± 3 | 268 ± 1.8 | 307 ± 2.9 | 42.7 ± 1.3 | 5072 | 0.0148 | 1484 | 4452 | 0 | 0 | 0 |

## Nested runs (true theta draws)

B = 100 parameter draws x R = 1000 samples, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, beta at 1 or 0, recorded below); nug uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [20261950, 11, v] (rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), errors of draw i [20261950, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all', 'rho', 'nug') (run: all). Groups drawn independently (--corr-pairs none or the case default). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above (rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the groups' se(B²) in quadrature over 2B (cross terms' se not included). Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless. The nug draws are uniform on [0.01, 0.93], not centred on nug0 = 0.5 (midpoint 0.47), so mean - Q0 of variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not.

### variant all (100000 solves)

| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 307 ± 2.9 | 387 ± 44 | 188 ± 10 | 195 – 1.36e+03 | -1.54 – 616 | 166 | 43.3 |
| E[λ7049] | 84 ± 1.3 | 207 ± 27 | 88.5 ± 4.6 | 33 – 562 | -61.7 – 230 | 87.2 | 21.4 |
| P(λ7293>234.97) | 0.0994 ± 0.00095 | 0.0871 ± 0.0078 | 0.0724 ± 0.0028 | 0.019 – 0.329 | -0.0197 – 0.218 | 0.0174 | 0.00978 |
| P(λ7049>38.29) | 0.0996 ± 0.00095 | 0.147 ± 0.011 | 0.112 ± 0.0029 | 0.0079 – 0.464 | -0.0845 – 0.284 | 0.0534 | 0.0104 |
| P(shed) | 0.0148 ± 0.00038 | 0.055 ± 0.0067 | 0.0249 ± 0.0013 | 0 – 0.15 | -0.0261 – 0.0558 | 0.0235 | 0.00582 |
| E[λ_up 7293] | 311 ± 3 | 392 ± 44 | 193 ± 10 | 195 – 1.36e+03 | -6.57 – 629 | 165 | 43.7 |
| E[λ_dn 7293] | 268 ± 1.8 | 268 ± 32 | 123 ± 6.4 | 195 – 934 | 66 – 471 | 112 | 27.9 |
| E[λ_up−λ_dn 7293] | 42.7 ± 1.3 | 126 ± 13 | 70.1 ± 4.4 | 0 – 412 | -72.7 – 158 | 52.6 | 17.8 |
| E[(λ7293−234.97)+] | 112 ± 2.9 | 384 ± 44 | 185 ± 10 | 0.384 – 1.16e+03 | -193 – 417 | 166 | 43.1 |
| E[(λ7049−38.29)+] | 49.5 ± 1.3 | 206 ± 27 | 87.6 ± 4.6 | 0.0281 – 526 | -94.5 – 194 | 87.2 | 21.4 |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ7293>234.97) | 1.36e+03 | 1.75e+03 ± 92 | 240 | 5.31e+03 | 2.23e+03 | 364 | 0 | 0 of 100 |
| T(λ7049>38.29) | 535 | 369 ± 55 | 41.3 | 1.44e+03 | 621 | 213 | 1 | 1 of 100 |

