# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 100000 samples (2.12 ms OPF time per sample, 2.13 ms incl. the 73 warm-start Network.solve calls of the dual-face LPs; plus 219 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 18; 100014 LP solves of which 14 re-solves (pilot 3.8 s, not counted); plus 73 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation exp_sharez_nug (ell 244.4 km, per-zone beta 0.193-0.944, nug 0.12 (a choice), refitted at fixed nug, results/ny_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.30 $/MWh, 1493 31.50 $/MWh.

Reference changes (results/nyiso_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/ny_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.2988 | C | nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.1793 | 0.0738 | nyiso_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1126 per pair; mean 0.06212 (dt = 0.626 linear, 0.711 / -0.582 exact) | scalar | nyiso_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.18 | scalar | nug in [0.01, 0.3] (summer 16-19 zone fit: chi2/dof-scaled dchi2 <= 1 range; pooled fit: a choice); equal-fit refits <case>_buscorr_frac/adopted.parquet |
| tail | 1/ν per zone | 0.06011 | 0.291 | nyiso_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.02391 | 0.352 | nyiso_shape_tracking ewma 365 (target ii) |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.3761 at theta0, slope 0.0992 per unit t (analytic). Target: the sd of the mean over P = 55 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1126 × sqrt(0.291 + 0.709 / 55) = 0.06212; linear dt = 0.626; exact shifts for +Δz_mean / -Δz_mean: t = 0.711 / -0.582 (largest reachable change +0.1714 as beta -> 1, -0.3761 as beta -> 0); columns rho_up / rho_dn are the interval with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.11 / 0.13 refits) with step 0.18; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.3 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 3.78, spread 3.08, tail 3.07, skew 1.54, rho 0.38, nug 0.93, nug_up 0.93, nug_dn 0.93

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 34.3 ± 0.18 | 1.85 ± 0.29 (B² 3.42 ± 1.1) | 1.41 ± 0.41 (B² 2 ± 1.2) | B² -0.35 ± 1.4, B < 1.59 | 0.349 ± 0.78 (B² 0.122 ± 0.54) | 0.714 ± 0.23 (B² 0.51 ± 0.33) | 0.811 ± 0.26 (B² 0.658 ± 0.42) | 0.664 ± 0.21 (B² 0.441 ± 0.28) | B² -0.0971 ± 58, B < 10.7 | B² -1.65 ± 59, B < 10.8 | 0.463 ± 23 (B² 0.214 ± 22) |
| E[λ1493] | 33.4 ± 0.17 | 1.73 ± 0.27 (B² 2.98 ± 0.93) | 1.3 ± 0.39 (B² 1.7 ± 1) | B² -0.309 ± 1.2, B < 1.48 | 0.318 ± 0.74 (B² 0.101 ± 0.47) | 0.66 ± 0.21 (B² 0.436 ± 0.28) | 0.75 ± 0.24 (B² 0.562 ± 0.36) | 0.614 ± 0.2 (B² 0.377 ± 0.24) | B² -0.519 ± 49, B < 9.92 | B² -1.85 ± 50, B < 9.95 | 0.144 ± 63 (B² 0.0209 ± 18) |
| P(λ1486>32.49) | 0.0998 ± 0.00095 | 0.0348 ± 0.0013 (B² 0.00121 ± 9.4e-05) | 0.021 ± 0.0029 (B² 0.000439 ± 0.00012) | 0.00157 ± 0.003 (B² 2.47e-06 ± 9.5e-06) | 0.00614 ± 0.0012 (B² 3.76e-05 ± 1.4e-05) | 0.00964 ± 0.00095 (B² 9.29e-05 ± 1.8e-05) | 0.0109 ± 0.0011 (B² 0.00012 ± 2.4e-05) | 0.00896 ± 0.00088 (B² 8.02e-05 ± 1.6e-05) | B² -0.00117 ± 0.0019, B < 0.0512 | B² -0.00111 ± 0.0019, B < 0.0526 | B² -0.000443 ± 0.0007, B < 0.0309 |
| P(λ1493>31.50) | 0.0922 ± 0.00091 | 0.0501 ± 0.00086 (B² 0.00251 ± 8.6e-05) | 0.0257 ± 0.0021 (B² 0.00066 ± 0.00011) | 0.00314 ± 0.0019 (B² 9.85e-06 ± 1.2e-05) | 0.00517 ± 0.0013 (B² 2.67e-05 ± 1.4e-05) | 0.00508 ± 0.0009 (B² 2.58e-05 ± 9.2e-06) | 0.00576 ± 0.001 (B² 3.32e-05 ± 1.2e-05) | 0.00472 ± 0.00084 (B² 2.23e-05 ± 7.9e-06) | B² -0.000972 ± 0.0018, B < 0.0512 | B² -0.000924 ± 0.0018, B < 0.0525 | B² -0.000371 ± 0.00066, B < 0.0309 |
| P(shed) | 0.00073 ± 8.5e-05 | 0.000733 ± 0.00014 (B² 5.38e-07 ± 2e-07) | 0.000477 ± 0.00027 (B² 2.28e-07 ± 2.6e-07) | B² -3.12e-07 ± 3.6e-07, B < 0.000633 | B² -1.34e-08 ± 1.3e-07, B < 0.000493 | 0.000267 ± 0.00011 (B² 7.14e-08 ± 5.8e-08) | 0.000303 ± 0.00012 (B² 9.21e-08 ± 7.5e-08) | 0.000248 ± 0.0001 (B² 6.17e-08 ± 5e-08) | 0.000948 ± 0.0079 (B² 8.99e-07 ± 1.5e-05) | 0.000779 ± 0.0095 (B² 6.07e-07 ± 1.5e-05) | 0.000626 ± 0.0045 (B² 3.92e-07 ± 5.6e-06) |
| E[λ_up 1486] | 34.3 ± 0.18 | 1.85 ± 0.29 (B² 3.42 ± 1.1) | 1.41 ± 0.41 (B² 2 ± 1.2) | B² -0.35 ± 1.4, B < 1.59 | 0.349 ± 0.78 (B² 0.122 ± 0.54) | 0.714 ± 0.23 (B² 0.51 ± 0.33) | 0.811 ± 0.26 (B² 0.658 ± 0.42) | 0.664 ± 0.21 (B² 0.441 ± 0.28) | B² -0.0971 ± 58, B < 10.7 | B² -1.65 ± 59, B < 10.8 | 0.463 ± 23 (B² 0.214 ± 22) |
| E[λ_dn 1486] | 34.3 ± 0.18 | 1.85 ± 0.29 (B² 3.42 ± 1.1) | 1.41 ± 0.41 (B² 2 ± 1.2) | B² -0.35 ± 1.4, B < 1.59 | 0.349 ± 0.78 (B² 0.122 ± 0.54) | 0.714 ± 0.23 (B² 0.51 ± 0.33) | 0.811 ± 0.26 (B² 0.658 ± 0.42) | 0.664 ± 0.21 (B² 0.441 ± 0.28) | B² -0.0971 ± 58, B < 10.7 | B² -1.65 ± 59, B < 10.8 | 0.463 ± 23 (B² 0.214 ± 22) |
| E[λ_up−λ_dn 1486] | 3.16e-07 ± 1.2e-07 | 2.31e-07 ± 1.4e-07 (B² 5.32e-14 ± 6.6e-14) | 3.92e-07 ± 1.5e-06 (B² 1.54e-13 ± 1.2e-12) | B² -2.56e-13 ± 1.1e-12, B < 1.42e-06 | 9.99e-08 ± 2.1e-06 (B² 9.98e-15 ± 4.2e-13) | B² -8.01e-14 ± 2.2e-13, B < 6e-07 | B² -1.03e-13 ± 2.8e-13, B < 6.81e-07 | B² -6.92e-14 ± 1.9e-13, B < 5.57e-07 | 2.61e-06 ± 5.4e-06 (B² 6.82e-12 ± 2.8e-11) | 2.62e-06 ± 5.4e-06 (B² 6.88e-12 ± 2.9e-11) | 1.59e-06 ± 3.3e-06 (B² 2.54e-12 ± 1e-11) |
| E[(λ1486−32.49)+] | 2.08 ± 0.18 | 1.85 ± 0.29 (B² 3.43 ± 1.1) | 1.42 ± 0.41 (B² 2.01 ± 1.2) | B² -0.349 ± 1.4, B < 1.59 | 0.339 ± 0.8 (B² 0.115 ± 0.54) | 0.717 ± 0.23 (B² 0.514 ± 0.33) | 0.814 ± 0.26 (B² 0.662 ± 0.42) | 0.666 ± 0.21 (B² 0.444 ± 0.28) | B² -0.269 ± 58, B < 10.7 | B² -1.83 ± 59, B < 10.8 | 0.389 ± 28 (B² 0.151 ± 21) |
| E[(λ1493−31.50)+] | 1.92 ± 0.17 | 1.72 ± 0.27 (B² 2.96 ± 0.92) | 1.31 ± 0.38 (B² 1.72 ± 1) | B² -0.307 ± 1.2, B < 1.48 | 0.312 ± 0.75 (B² 0.0972 ± 0.47) | 0.663 ± 0.21 (B² 0.439 ± 0.28) | 0.753 ± 0.24 (B² 0.567 ± 0.36) | 0.616 ± 0.2 (B² 0.38 ± 0.24) | B² -0.489 ± 49, B < 9.93 | B² -1.83 ± 50, B < 9.95 | 0.182 ± 50 (B² 0.0332 ± 18) |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.5, sample 686.9, pilot 3.8, solve 212.2, face 5.0, band 0.3, scan 11.4, nested 665.5
Workers: 4. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 772.0 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 34.3 ± 0.18 | 34.3 ± 0.18 | 34.3 ± 0.18 | 3.16e-07 ± 1.2e-07 | 0.01117 | 0.00073 | 73 | 219 | 0 | 0 | 0 |

## Nested runs (true theta draws)

B = 100 parameter draws x R = 1000 samples, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; 'all' = bias + spread + tail + skew (rho and nug have no nested run). Seeds (np.random.default_rng): theta draws [20261900, 11, v], errors of draw i [20261900, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all') (run: all). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); delta B = sqrt(sum of the groups' B²) of the same groups from the table above. q05 / q95: 5 / 95% quantiles of the per-draw mean Qbar_b over the B draws; mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless.

### variant all (100000 solves)

| statistic | Q0 ± se | nested sd ± se | delta B | nested / B | q05 | q95 | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 34.3 ± 0.18 | 6.97 ± 1.3 | 2.28 | 3.06 | 32.2 | 52.2 | 2.07 | 3.76 |
| E[λ1493] | 33.4 ± 0.17 | 6.47 ± 1.2 | 2.11 | 3.06 | 31.4 | 50 | 1.92 | 3.49 |
| P(λ1486>32.49) | 0.0998 ± 0.00095 | 0.0497 ± 0.0076 | 0.0411 | 1.21 | 0.0536 | 0.19 | 0.0145 | 0.0141 |
| P(λ1493>31.50) | 0.0922 ± 0.00091 | 0.0596 ± 0.0066 | 0.0566 | 1.05 | 0.0272 | 0.216 | 0.0101 | 0.0134 |
| P(shed) | 0.00073 ± 8.5e-05 | 0.00281 ± 0.00063 | 0.000664 | 4.23 | -3.67e-05 | 0.00798 | 0.000851 | 0.00177 |
| E[λ_up 1486] | 34.3 ± 0.18 | 6.97 ± 1.3 | 2.28 | 3.06 | 32.2 | 52.2 | 2.07 | 3.76 |
| E[λ_dn 1486] | 34.3 ± 0.18 | 6.97 ± 1.3 | 2.28 | 3.06 | 32.2 | 52.2 | 2.07 | 3.76 |
| E[λ_up−λ_dn 1486] | 3.16e-07 ± 1.2e-07 | 8.38e-07 ± 1.8e-07 | nan | nan | -1.59e-08 | 1.85e-06 | 3.6e-07 | 3.67e-06 |
| E[(λ1486−32.49)+] | 2.08 ± 0.18 | 6.98 ± 1.3 | 2.28 | 3.06 | -0.0489 | 19.9 | 2.07 | 3.76 |
| E[(λ1493−31.50)+] | 1.92 ± 0.17 | 6.48 ± 1.2 | 2.11 | 3.06 | -0.05 | 18.5 | 1.92 | 3.49 |


## Inner importance sampling

Inner samples (R = 1000 per outer draw) from q_b = alpha p_thetab + (1 - alpha) g_shed, alpha = 0.5, g_shed the theta0 shed proposal of is_main (shed_proposal: set S of 2 buses, q_prod 1/nu = max(1/nu_i, 1/4) at S, common-mode q_c at loc 3.47, scale 0.479; g_shed = 0.1 p + 0.9 ((1 - 0.5) q_prod + 0.5 q_c)). Weights w = p_thetab / q_b <= 2; Qbar_b = Q0 + mean(w (F - Q0)), s2_b = var(w (F - Q0)) (unbiased since E_q w = 1; centring at the theta0 means Q0 removes the weights' spread from near-constant statistics such as E[lambda]); T_b = c + sum w (lambda - c)+ / sum w 1{lambda > c}, s2 its delta-method variance per sample (li.weighted_tail_mean), k the raw exceeder count (the tail-mean section below describes the plain-draw estimator; here the weighted ratio replaces it, sk2 is NaN). The scan is one-off: 2041 solves (11 s), not in the per-draw solves below.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share g prod | share g common | share g nominal |
|---|---|---|---|---|---|---|
| all | 0.499 (0.458) | 2 | 0.499 | 0.225 | 0.225 | 0.0505 |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ1486>32.49) | 53.3 | 51.5 ± 10 | 32.6 | 176 | 64.7 | 29.9 | 0 | 0 of 100 |
| T(λ1493>31.50) | 52.4 | 42.1 ± 9 | 31.6 | 144 | 60.3 | 28.3 | 0 | 0 of 100 |

