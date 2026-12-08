# LMP sensitivity band, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 25000 samples (2.42 ms OPF time per sample, 2.44 ms incl. the 55 warm-start Network.solve calls of the dual-face LPs; plus 165 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 53; 25006 LP solves of which 6 re-solves (pilot 2.2 s, not counted); plus 55 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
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
E[score] check, max |t| over parameters: bias 1.97, spread 1.85, tail 1.70, skew 1.93, rho 1.18, nug 1.11, nug_up 1.11, nug_dn 1.11

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 37.4 ± 0.6 | 3.27 ± 0.89 (B² 10.7 ± 5.9) | 3.94 ± 2.5 (B² 15.6 ± 20) | B² -2.75 ± 4.8, B < 2.6 | B² -2.39 ± 4.6, B < 2.59 | 2.22 ± 0.44 (B² 4.92 ± 2) | 2.25 ± 0.45 (B² 5.06 ± 2) | 2.24 ± 0.45 (B² 5 ± 2) | B² -0.855 ± 1.4e+02, B < 16.5 | 5.98 ± 18 (B² 35.7 ± 2.2e+02) | B² -17.2 ± 1.2e+02, B < 14.8 |
| E[λ1493] | 36.2 ± 0.56 | 3.05 ± 0.83 (B² 9.32 ± 5.1) | 3.67 ± 2.4 (B² 13.5 ± 17) | B² -2.37 ± 4.1, B < 2.41 | B² -2.06 ± 3.9, B < 2.4 | 2.06 ± 0.41 (B² 4.26 ± 1.7) | 2.09 ± 0.42 (B² 4.38 ± 1.8) | 2.08 ± 0.42 (B² 4.32 ± 1.7) | B² -1.21 ± 1.2e+02, B < 15.3 | 5.5 ± 17 (B² 30.3 ± 1.9e+02) | B² -15.2 ± 1e+02, B < 13.7 |
| P(λ1486>32.46) | 0.0993 ± 0.0019 | 0.0388 ± 0.0019 (B² 0.0015 ± 0.00015) | 0.0146 ± 0.0061 (B² 0.000212 ± 0.00018) | 0.000918 ± 0.018 (B² 8.43e-07 ± 3.3e-05) | 0.00897 ± 0.0045 (B² 8.05e-05 ± 8e-05) | 0.0113 ± 0.00098 (B² 0.000127 ± 2.2e-05) | 0.0114 ± 0.00099 (B² 0.00013 ± 2.3e-05) | 0.0113 ± 0.00098 (B² 0.000128 ± 2.2e-05) | B² -0.000673 ± 0.0017, B < 0.0529 | B² -0.00137 ± 0.0022, B < 0.0551 | B² -0.000188 ± 0.0015, B < 0.0529 |
| P(λ1493>31.50) | 0.0911 ± 0.0018 | 0.0448 ± 0.0019 (B² 0.00201 ± 0.00017) | 0.0193 ± 0.0042 (B² 0.000372 ± 0.00016) | B² -8.27e-06 ± 2.2e-05, B < 0.00591 | B² -2.45e-05 ± 2.5e-05, B < 0.00499 | 0.00274 ± 0.00095 (B² 7.53e-06 ± 5.2e-06) | 0.00278 ± 0.00097 (B² 7.73e-06 ± 5.4e-06) | 0.00276 ± 0.00096 (B² 7.64e-06 ± 5.3e-06) | B² -0.000387 ± 0.0017, B < 0.0542 | B² -0.000864 ± 0.0021, B < 0.058 | B² -0.000111 ± 0.0014, B < 0.0524 |
| P(shed) | 0.0022 ± 0.0003 | 0.00137 ± 0.00045 (B² 1.87e-06 ± 1.2e-06) | 0.00161 ± 0.0013 (B² 2.61e-06 ± 4.3e-06) | B² -1.06e-06 ± 1.5e-06, B < 0.00137 | B² -8.32e-07 ± 1.1e-06, B < 0.00119 | 0.000992 ± 0.00022 (B² 9.83e-07 ± 4.4e-07) | 0.001 ± 0.00022 (B² 1.01e-06 ± 4.5e-07) | 0.000999 ± 0.00022 (B² 9.98e-07 ± 4.4e-07) | B² -9.7e-06 ± 3.2e-05, B < 0.00741 | B² -5.51e-06 ± 4e-05, B < 0.00868 | B² -1.13e-05 ± 2.8e-05, B < 0.00669 |
| E[λ_up 1486] | 37.4 ± 0.6 | 3.27 ± 0.89 (B² 10.7 ± 5.9) | 3.94 ± 2.5 (B² 15.6 ± 20) | B² -2.75 ± 4.8, B < 2.6 | B² -2.39 ± 4.6, B < 2.59 | 2.22 ± 0.44 (B² 4.92 ± 2) | 2.25 ± 0.45 (B² 5.06 ± 2) | 2.24 ± 0.45 (B² 5 ± 2) | B² -0.855 ± 1.4e+02, B < 16.5 | 5.98 ± 18 (B² 35.7 ± 2.2e+02) | B² -17.2 ± 1.2e+02, B < 14.8 |
| E[λ_dn 1486] | 37.4 ± 0.6 | 3.27 ± 0.89 (B² 10.7 ± 5.9) | 3.94 ± 2.5 (B² 15.6 ± 20) | B² -2.75 ± 4.8, B < 2.6 | B² -2.39 ± 4.6, B < 2.59 | 2.22 ± 0.44 (B² 4.92 ± 2) | 2.25 ± 0.45 (B² 5.06 ± 2) | 2.24 ± 0.45 (B² 5 ± 2) | B² -0.855 ± 1.4e+02, B < 16.5 | 5.98 ± 18 (B² 35.7 ± 2.2e+02) | B² -17.2 ± 1.2e+02, B < 14.8 |
| E[λ_up−λ_dn 1486] | 4.56e-07 ± 1.2e-07 | 3.57e-07 ± 4.3e-07 (B² 1.27e-13 ± 3.1e-13) | B² -1.68e-13 ± 3.7e-13, B < 7.52e-07 | B² -4.4e-14 ± 3.1e-13, B < 7.62e-07 | B² -1.17e-13 ± 1.8e-13, B < 4.83e-07 | 2.82e-07 ± 1.1e-07 (B² 7.96e-14 ± 6.1e-14) | 2.86e-07 ± 1.1e-07 (B² 8.17e-14 ± 6.2e-14) | 2.84e-07 ± 1.1e-07 (B² 8.08e-14 ± 6.2e-14) | B² -2.91e-12 ± 4.3e-12, B < 2.39e-06 | B² -3.66e-12 ± 5.3e-12, B < 2.63e-06 | B² -2.51e-12 ± 3.8e-12, B < 2.25e-06 |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.4, sample 156.4, pilot 2.2, solve 60.5, face 3.2, band 0.1
Workers: 1. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks; 'pilot' the monitored-set seeding; wall-clock solve loop 64.3 s (incl. worker start-up and face LPs). The serial path resets to a cold basis every 1000 samples.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 37.4 ± 0.6 | 37.4 ± 0.6 | 37.4 ± 0.6 | 4.56e-07 ± 1.2e-07 | 0.001783 | 0.0022 | 55 | 165 | 0 | 0 | 0 |
