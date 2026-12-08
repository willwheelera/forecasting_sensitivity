# LMP sensitivity interval, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 100000 samples (2.23 ms OPF time per sample, 2.25 ms incl. the 65 warm-start Network.solve calls of the dual-face LPs; plus 195 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 18; 100027 LP solves of which 27 re-solves (pilot 4.3 s, not counted); plus 65 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation higham (ell 244.4 km, free per-pair B 0.181-0.956, nug 0.12 (a choice), refitted at fixed nug, results/ny_buscorr_frac_s1619/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.30 $/MWh, 1493 31.50 $/MWh.

Reference changes (results/nyiso_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/ny_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.2988 | C | nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.1793 | 0.0738 | nyiso_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1126 per pair; mean 0.06212 (dt = 0.249 linear, 0.291 / -0.224 exact) | scalar | nyiso_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.16 | scalar | nug in [0.01, 0.28] (summer 16-19 zone fit: chi2/dof-scaled dchi2 <= 1 range; pooled fit: a choice); equal-fit refits <case>_buscorr_frac/adopted.parquet |
| tail | 1/ν per zone | 0.06011 | 0.291 | nyiso_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.02391 | 0.352 | nyiso_shape_tracking ewma 365 (target ii) |

Variant higham: t is a common shift of arctanh B_AB of the Higham-projected zone factor B (dB/dt = 1 - B^2; PSD is not enforced at the shifted B), not of logit beta; nug range from buscorr --higham (higham_range.parquet).

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.3737 at theta0, slope 0.25 per unit t (analytic). Target: the sd of the mean over P = 55 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1126 × sqrt(0.291 + 0.709 / 55) = 0.06212; linear dt = 0.249; exact shifts for +Δz_mean / -Δz_mean: t = 0.291 / -0.224 (largest reachable change +0.1738 as beta -> 1, -0.9212 as beta -> 0); columns rho_up / rho_dn are the interval with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.11 / 0.13 refits) with step 0.16; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.28 / 0.01 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 3.81, spread 3.11, tail 3.12, skew 1.53, rho 0.65, nug 0.96, nug_up 0.95, nug_dn 0.96

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 34.3 ± 0.17 | 1.94 ± 0.29 (B² 3.77 ± 1.1) | 1.65 ± 0.53 (B² 2.71 ± 1.7) | 0.319 ± 2.1 (B² 0.101 ± 1.3) | 0.524 ± 0.45 (B² 0.274 ± 0.47) | B² -2.41 ± 4.7, B < 2.63 | B² -3.3 ± 6.4, B < 3.07 | B² -1.95 ± 3.8, B < 2.36 | 4.5 ± 7.2 (B² 20.3 ± 64) | 4.46 ± 7.3 (B² 19.9 ± 65) | 3.1 ± 4.9 (B² 9.63 ± 30) |
| E[λ1493] | 33.4 ± 0.16 | 1.81 ± 0.27 (B² 3.28 ± 0.97) | 1.52 ± 0.49 (B² 2.31 ± 1.5) | 0.281 ± 2 (B² 0.0788 ± 1.1) | 0.482 ± 0.42 (B² 0.233 ± 0.4) | B² -2.06 ± 4, B < 2.44 | B² -2.82 ± 5.5, B < 2.85 | B² -1.66 ± 3.2, B < 2.19 | 4.13 ± 6.7 (B² 17.1 ± 55) | 4.09 ± 6.8 (B² 16.7 ± 55) | 2.85 ± 4.5 (B² 8.11 ± 26) |
| P(λ1486>32.50) | 0.085 ± 0.00088 | 0.0323 ± 0.0011 (B² 0.00105 ± 7.2e-05) | 0.0202 ± 0.0027 (B² 0.000406 ± 0.00011) | 0.00297 ± 0.0025 (B² 8.83e-06 ± 1.5e-05) | 0.00651 ± 0.0015 (B² 4.24e-05 ± 2e-05) | 0.0332 ± 0.01 (B² 0.0011 ± 0.00068) | 0.0388 ± 0.012 (B² 0.00151 ± 0.00094) | 0.0298 ± 0.0093 (B² 0.000889 ± 0.00055) | B² -0.000518 ± 0.0013, B < 0.0455 | B² -0.000443 ± 0.0013, B < 0.0469 | B² -0.000262 ± 0.0006, B < 0.0308 |
| P(λ1493>31.50) | 0.0996 ± 0.00095 | 0.0516 ± 0.00094 (B² 0.00266 ± 9.7e-05) | 0.0255 ± 0.0022 (B² 0.00065 ± 0.00011) | B² -4.1e-07 ± 9e-06, B < 0.00419 | 0.00538 ± 0.0017 (B² 2.9e-05 ± 1.9e-05) | 0.0304 ± 0.011 (B² 0.000923 ± 0.00067) | 0.0355 ± 0.013 (B² 0.00126 ± 0.00092) | 0.0273 ± 0.01 (B² 0.000745 ± 0.00054) | B² -0.00105 ± 0.0015, B < 0.0445 | B² -0.00106 ± 0.0016, B < 0.0452 | B² -0.000493 ± 0.00071, B < 0.0304 |
| P(shed) | 0.00065 ± 8.1e-05 | 0.000746 ± 0.00014 (B² 5.56e-07 ± 2e-07) | 0.000602 ± 0.00031 (B² 3.63e-07 ± 3.8e-07) | B² -2.68e-07 ± 3.3e-07, B < 0.000622 | 0.000225 ± 0.00032 (B² 5.07e-08 ± 1.4e-07) | B² -2.77e-07 ± 1.1e-06, B < 0.00139 | B² -3.79e-07 ± 1.5e-06, B < 0.00163 | B² -2.24e-07 ± 9e-07, B < 0.00125 | 0.00273 ± 0.0032 (B² 7.46e-06 ± 1.7e-05) | 0.00273 ± 0.0032 (B² 7.43e-06 ± 1.8e-05) | 0.00188 ± 0.0022 (B² 3.53e-06 ± 8.2e-06) |
| E[λ_up 1486] | 34.3 ± 0.17 | 1.94 ± 0.29 (B² 3.77 ± 1.1) | 1.65 ± 0.53 (B² 2.71 ± 1.7) | 0.319 ± 2.1 (B² 0.101 ± 1.3) | 0.524 ± 0.45 (B² 0.274 ± 0.47) | B² -2.41 ± 4.7, B < 2.63 | B² -3.3 ± 6.4, B < 3.07 | B² -1.95 ± 3.8, B < 2.36 | 4.5 ± 7.2 (B² 20.3 ± 64) | 4.46 ± 7.3 (B² 19.9 ± 65) | 3.1 ± 4.9 (B² 9.63 ± 30) |
| E[λ_dn 1486] | 34.3 ± 0.17 | 1.94 ± 0.29 (B² 3.77 ± 1.1) | 1.65 ± 0.53 (B² 2.71 ± 1.7) | 0.319 ± 2.1 (B² 0.101 ± 1.3) | 0.524 ± 0.45 (B² 0.274 ± 0.47) | B² -2.41 ± 4.7, B < 2.63 | B² -3.3 ± 6.4, B < 3.07 | B² -1.95 ± 3.8, B < 2.36 | 4.5 ± 7.2 (B² 20.3 ± 64) | 4.46 ± 7.3 (B² 19.9 ± 65) | 3.1 ± 4.9 (B² 9.63 ± 30) |
| E[λ_up−λ_dn 1486] | 1.51e-07 ± 3.7e-08 | 1.61e-07 ± 6e-08 (B² 2.6e-14 ± 1.9e-14) | 1.77e-07 ± 2.6e-07 (B² 3.14e-14 ± 9.4e-14) | B² -2.4e-15 ± 4.7e-14, B < 3.03e-07 | 4.16e-08 ± 2.6e-07 (B² 1.73e-15 ± 2.1e-14) | 1.61e-07 ± 6.4e-07 (B² 2.61e-14 ± 2.1e-13) | 1.89e-07 ± 7.5e-07 (B² 3.56e-14 ± 2.8e-13) | 1.45e-07 ± 5.8e-07 (B² 2.11e-14 ± 1.7e-13) | B² -3.99e-13 ± 5.7e-13, B < 8.56e-07 | B² -4.04e-13 ± 5.7e-13, B < 8.61e-07 | B² -1.87e-13 ± 2.7e-13, B < 5.86e-07 |
| E[(λ1486−32.50)+] | 2.01 ± 0.17 | 1.95 ± 0.29 (B² 3.79 ± 1.1) | 1.65 ± 0.52 (B² 2.71 ± 1.7) | 0.32 ± 2.1 (B² 0.103 ± 1.3) | 0.517 ± 0.45 (B² 0.267 ± 0.47) | B² -2.42 ± 4.7, B < 2.62 | B² -3.31 ± 6.4, B < 3.07 | B² -1.96 ± 3.8, B < 2.36 | 4.48 ± 7.2 (B² 20.1 ± 64) | 4.44 ± 7.3 (B² 19.7 ± 65) | 3.09 ± 4.9 (B² 9.54 ± 30) |
| E[(λ1493−31.50)+] | 1.87 ± 0.16 | 1.81 ± 0.27 (B² 3.26 ± 0.97) | 1.53 ± 0.49 (B² 2.33 ± 1.5) | 0.286 ± 2 (B² 0.082 ± 1.1) | 0.478 ± 0.42 (B² 0.229 ± 0.4) | B² -2.08 ± 4, B < 2.43 | B² -2.84 ± 5.5, B < 2.84 | B² -1.68 ± 3.2, B < 2.19 | 4.12 ± 6.7 (B² 17 ± 55) | 4.09 ± 6.8 (B² 16.7 ± 55) | 2.84 ± 4.5 (B² 8.09 ± 26) |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.6, sample 689.0, pilot 4.3, solve 223.2, face 4.4, band 0.3, scan 11.4, nested 518.4
Workers: 8. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 740.2 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 34.3 ± 0.17 | 34.3 ± 0.17 | 34.3 ± 0.17 | 1.51e-07 ± 3.7e-08 | 0.002489 | 0.00065 | 65 | 195 | 0 | 0 | 0 |

## Nested runs (true theta draws)

B = 100 parameter draws x R = 1000 samples, one OPF solve per sample; theta0 run: Q0 above. Draws: zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; 'all' = bias + spread + tail + skew (rho and nug have no nested run). Seeds (np.random.default_rng): theta draws [20261900, 11, v], errors of draw i [20261900, 12, v, i], v the variant's index in VARIANT_IDS ('bias', 'spread', 'tail', 'skew', 'all') (run: all). Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 0.9 quantiles, fixed across draws. Statistics are the same as the delta table.
Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its se); delta B = sqrt(sum of the groups' B²) of the same groups from the table above. q05 / q95: 5 / 95% quantiles of the per-draw mean Qbar_b over the B draws; mean - Q0 is the shift of the draw mean from the theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless.

### variant all (100000 solves)

| statistic | Q0 ± se | nested sd ± se | delta B | nested / B | q05 | q95 | mean - Q0 | inner sd (sd/√R) |
|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 34.3 ± 0.17 | 6.99 ± 1.2 | 2.62 | 2.67 | 32.2 | 55.8 | 2.4 | 3.89 |
| E[λ1493] | 33.4 ± 0.16 | 6.48 ± 1.1 | 2.43 | 2.67 | 31.4 | 53.3 | 2.22 | 3.6 |
| P(λ1486>32.50) | 0.085 ± 0.00088 | 0.0464 ± 0.0078 | 0.0388 | 1.20 | 0.041 | 0.174 | 0.0132 | 0.0132 |
| P(λ1493>31.50) | 0.0996 ± 0.00095 | 0.0607 ± 0.0071 | 0.0578 | 1.05 | 0.0345 | 0.215 | 0.00931 | 0.0138 |
| P(shed) | 0.00065 ± 8.1e-05 | 0.00267 ± 0.00047 | 0.000838 | 3.18 | -2.77e-05 | 0.00998 | 0.00101 | 0.00182 |
| E[λ_up 1486] | 34.3 ± 0.17 | 6.99 ± 1.2 | 2.62 | 2.67 | 32.2 | 55.8 | 2.4 | 3.89 |
| E[λ_dn 1486] | 34.3 ± 0.17 | 6.99 ± 1.2 | 2.62 | 2.67 | 32.2 | 55.8 | 2.4 | 3.89 |
| E[λ_up−λ_dn 1486] | 1.51e-07 ± 3.7e-08 | 1.32e-06 ± 4.7e-07 | 2.38e-07 | 5.54 | -6.44e-09 | 2.52e-06 | 5.64e-07 | 2.1e-06 |
| E[(λ1486−32.50)+] | 2.01 ± 0.17 | 6.99 ± 1.2 | 2.62 | 2.67 | -0.0479 | 23.5 | 2.4 | 3.89 |
| E[(λ1493−31.50)+] | 1.87 ± 0.16 | 6.49 ± 1.1 | 2.43 | 2.67 | -0.0479 | 21.8 | 2.23 | 3.6 |


## Inner importance sampling

Inner samples (R = 1000 per outer draw) from q_b = alpha p_thetab + (1 - alpha) g_shed, alpha = 0.5, g_shed the theta0 shed proposal of is_main (shed_proposal: set S of 2 buses, q_prod 1/nu = max(1/nu_i, 1/4) at S, common-mode q_c at loc 3.47, scale 0.48; g_shed = 0.1 p + 0.9 ((1 - 0.5) q_prod + 0.5 q_c)). Weights w = p_thetab / q_b <= 2; Qbar_b = Q0 + mean(w (F - Q0)), s2_b = var(w (F - Q0)) (unbiased since E_q w = 1; centring at the theta0 means Q0 removes the weights' spread from near-constant statistics such as E[lambda]); T_b = c + sum w (lambda - c)+ / sum w 1{lambda > c}, s2 its delta-method variance per sample (li.weighted_tail_mean), k the raw exceeder count (the tail-mean section below describes the plain-draw estimator; here the weighted ratio replaces it, sk2 is NaN). The scan is one-off: 2041 solves (11 s), not in the per-draw solves below.

| variant | ESS frac mean (min) | max w (max over draws) | share p_thetab | share g prod | share g common | share g nominal |
|---|---|---|---|---|---|---|
| all | 0.499 (0.458) | 2 | 0.499 | 0.225 | 0.225 | 0.0505 |


## Tail mean T = E[λ | λ > c] (nested)

T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.

### variant all

| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |
|---|---|---|---|---|---|---|---|---|
| T(λ1486>32.50) | 56.2 | 56.1 ± 9.1 | 32.6 | 204 | 70.6 | 34.8 | 0 | 0 of 100 |
| T(λ1493>31.50) | 50.2 | 39.3 ± 6.6 | 31.6 | 168 | 61.3 | 29.1 | 0 | 0 of 100 |

