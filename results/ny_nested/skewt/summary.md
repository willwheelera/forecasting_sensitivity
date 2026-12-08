# LMP sensitivity band, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 100000 samples (2.40 ms OPF time per sample, 2.41 ms incl. the 40 warm-start Network.solve calls of the dual-face LPs; plus 120 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 17; 100014 LP solves of which 14 re-solves (pilot 3.7 s, not counted); plus 40 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation exp_sharez_nug (ell 393.6 km, per-zone beta 0.146-0.786, nug 0.50 (a choice), refitted at fixed nug, results/ny_buscorr_frac/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.30 $/MWh, 1493 31.50 $/MWh.

Reference changes (results/nyiso_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/ny_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.2988 | C | nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.1793 | 0.0738 | nyiso_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1126 per pair; mean 0.06212 (dt = 0.425 linear, 0.431 / -0.428 exact) | scalar | nyiso_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.2 | scalar | choice: nug in [0.3, 0.7] (not identified by the zone fit); equal-fit refits <case>_buscorr_frac/adopted.parquet |
| tail | 1/ν per zone | 0.06011 | 0.291 | nyiso_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.02391 | 0.352 | nyiso_shape_tracking ewma 365 (target ii) |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.3346 at theta0, slope 0.146 per unit t (analytic). Target: the sd of the mean over P = 55 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1126 × sqrt(0.291 + 0.709 / 55) = 0.06212; linear dt = 0.425; exact shifts for +Δz_mean / -Δz_mean: t = 0.431 / -0.428 (largest reachable change +0.3383 as beta -> 1, -0.3346 as beta -> 0); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.7 / 0.3 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 3.59, spread 3.10, tail 1.88, skew 1.46, rho 1.03, nug 0.97, nug_up 0.95, nug_dn 0.98

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 33.5 ± 0.14 | 1.17 ± 0.17 (B² 1.37 ± 0.41) | 1.17 ± 0.53 (B² 1.36 ± 1.2) | 0.518 ± 0.75 (B² 0.268 ± 0.77) | 0.64 ± 0.48 (B² 0.41 ± 0.61) | 0.476 ± 0.11 (B² 0.227 ± 0.1) | 0.482 ± 0.11 (B² 0.233 ± 0.11) | 0.48 ± 0.11 (B² 0.23 ± 0.1) | B² -5.18 ± 8.5, B < 3.44 | B² -5.33 ± 11, B < 4.03 | B² -4.87 ± 7.3, B < 3.12 |
| E[λ1493] | 32.6 ± 0.13 | 1.1 ± 0.16 (B² 1.2 ± 0.36) | 1.08 ± 0.49 (B² 1.17 ± 1.1) | 0.476 ± 0.69 (B² 0.227 ± 0.66) | 0.591 ± 0.44 (B² 0.349 ± 0.52) | 0.44 ± 0.1 (B² 0.194 ± 0.089) | 0.446 ± 0.1 (B² 0.199 ± 0.091) | 0.444 ± 0.1 (B² 0.197 ± 0.09) | B² -4.42 ± 7.3, B < 3.19 | B² -4.52 ± 9.3, B < 3.74 | B² -4.16 ± 6.3, B < 2.9 |
| P(λ1486>32.46) | 0.0986 ± 0.00094 | 0.0381 ± 0.0011 (B² 0.00145 ± 8.2e-05) | 0.0165 ± 0.0028 (B² 0.000272 ± 9.3e-05) | 0.000573 ± 0.0059 (B² 3.29e-07 ± 6.8e-06) | 0.00529 ± 0.0015 (B² 2.8e-05 ± 1.6e-05) | 0.0106 ± 0.00049 (B² 0.000113 ± 1e-05) | 0.0108 ± 0.00049 (B² 0.000116 ± 1.1e-05) | 0.0107 ± 0.00049 (B² 0.000115 ± 1.1e-05) | 0.0198 ± 0.021 (B² 0.000391 ± 0.00082) | B² -0.000116 ± 0.00055, B < 0.0314 | 0.0279 ± 0.018 (B² 0.000778 ± 0.00098) |
| P(λ1493>31.50) | 0.09 ± 0.00091 | 0.0497 ± 0.00064 (B² 0.00247 ± 6.4e-05) | 0.0269 ± 0.0022 (B² 0.000724 ± 0.00012) | B² -4.24e-06 ± 6.5e-06, B < 0.00296 | 0.00392 ± 0.00081 (B² 1.54e-05 ± 6.4e-06) | 0.00278 ± 0.00046 (B² 7.75e-06 ± 2.6e-06) | 0.00282 ± 0.00047 (B² 7.96e-06 ± 2.7e-06) | 0.0028 ± 0.00047 (B² 7.86e-06 ± 2.6e-06) | 0.0157 ± 0.022 (B² 0.000246 ± 0.00069) | 0.029 ± 0.022 (B² 0.000843 ± 0.0013) | 0.00361 ± 0.053 (B² 1.3e-05 ± 0.00038) |
| P(shed) | 0.0004 ± 6.3e-05 | 0.000416 ± 8.6e-05 (B² 1.73e-07 ± 7.1e-08) | 0.000526 ± 0.00027 (B² 2.76e-07 ± 2.8e-07) | B² -6.06e-08 ± 1.4e-07, B < 0.000469 | 0.000111 ± 0.0004 (B² 1.22e-08 ± 8.8e-08) | 0.000171 ± 5.2e-05 (B² 2.94e-08 ± 1.8e-08) | 0.000174 ± 5.2e-05 (B² 3.02e-08 ± 1.8e-08) | 0.000173 ± 5.2e-05 (B² 2.99e-08 ± 1.8e-08) | B² -5.32e-07 ± 1.8e-06, B < 0.00175 | B² -2.67e-07 ± 2.3e-06, B < 0.00207 | B² -6.3e-07 ± 1.5e-06, B < 0.00157 |
| E[λ_up 1486] | 33.5 ± 0.14 | 1.17 ± 0.17 (B² 1.37 ± 0.41) | 1.17 ± 0.53 (B² 1.36 ± 1.2) | 0.518 ± 0.75 (B² 0.268 ± 0.77) | 0.64 ± 0.48 (B² 0.41 ± 0.61) | 0.476 ± 0.11 (B² 0.227 ± 0.1) | 0.482 ± 0.11 (B² 0.233 ± 0.11) | 0.48 ± 0.11 (B² 0.23 ± 0.1) | B² -5.18 ± 8.5, B < 3.44 | B² -5.33 ± 11, B < 4.03 | B² -4.87 ± 7.3, B < 3.12 |
| E[λ_dn 1486] | 33.5 ± 0.14 | 1.17 ± 0.17 (B² 1.37 ± 0.41) | 1.17 ± 0.53 (B² 1.36 ± 1.2) | 0.518 ± 0.75 (B² 0.268 ± 0.77) | 0.64 ± 0.48 (B² 0.41 ± 0.61) | 0.476 ± 0.11 (B² 0.227 ± 0.1) | 0.482 ± 0.11 (B² 0.233 ± 0.11) | 0.48 ± 0.11 (B² 0.23 ± 0.1) | B² -5.18 ± 8.5, B < 3.44 | B² -5.33 ± 11, B < 4.03 | B² -4.87 ± 7.3, B < 3.12 |
| E[λ_up−λ_dn 1486] | 1.14e-07 ± 4.4e-08 | 1.07e-07 ± 4.9e-08 (B² 1.14e-14 ± 1e-14) | 1.08e-07 ± 8.5e-07 (B² 1.17e-14 ± 1.8e-13) | B² -2.99e-14 ± 7.6e-14, B < 3.49e-07 | B² -7.59e-15 ± 3.2e-14, B < 2.36e-07 | 4.41e-08 ± 2.3e-08 (B² 1.95e-15 ± 2e-15) | 4.47e-08 ± 2.3e-08 (B² 2e-15 ± 2.1e-15) | 4.45e-08 ± 2.3e-08 (B² 1.98e-15 ± 2.1e-15) | 2.63e-07 ± 2.8e-07 (B² 6.93e-14 ± 1.5e-13) | 3.62e-07 ± 3.1e-07 (B² 1.31e-13 ± 2.3e-13) | 2.03e-07 ± 2.7e-07 (B² 4.11e-14 ± 1.1e-13) |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.5, sample 620.6, pilot 3.7, solve 239.5, face 3.1, band 0.3
Workers: 8. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 658.7 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 33.5 ± 0.14 | 33.5 ± 0.14 | 33.5 ± 0.14 | 1.14e-07 ± 4.4e-08 | 0.004034 | 0.0004 | 40 | 120 | 0 | 0 | 0 |
