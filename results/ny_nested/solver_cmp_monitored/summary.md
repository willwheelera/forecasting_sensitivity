# LMP sensitivity band, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 2000 samples (1.60 ms OPF time per sample, 1.66 ms incl. the 5 warm-start Network.solve calls of the dual-face LPs; plus 15 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 15; 2001 LP solves of which 1 re-solves (pilot 2.1 s, not counted); plus 5 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation exp_sharez_nug (ell 393.6 km, per-zone beta 0.146-0.786, nug 0.50 (a choice), refitted at fixed nug, results/ny_buscorr_frac/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.32 $/MWh, 1493 31.50 $/MWh.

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
E[score] check, max |t| over parameters: bias 2.02, spread 1.73, tail 2.11, skew 1.64, rho 0.96, nug 0.75, nug_up 0.74, nug_dn 0.76

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 39 ± 2.4 | 3.35 ± 8.3 (B² 11.2 ± 56) | 11.4 ± 15 (B² 130 ± 3.5e+02) | B² -21.8 ± 55, B < 9.34 | B² -25.6 ± 68, B < 10.5 | 3.84 ± 2.3 (B² 14.7 ± 18) | 3.89 ± 2.4 (B² 15.1 ± 18) | 3.87 ± 2.4 (B² 15 ± 18) | B² -644 ± 1.1e+03, B < 39.8 | B² -861 ± 1.4e+03, B < 43 | B² -522 ± 9.9e+02, B < 38.1 |
| E[λ1493] | 37.7 ± 2.2 | 3.15 ± 7.6 (B² 9.94 ± 48) | 10.6 ± 14 (B² 112 ± 3e+02) | B² -18.7 ± 47, B < 8.66 | B² -21.9 ± 58, B < 9.72 | 3.57 ± 2.2 (B² 12.7 ± 15) | 3.61 ± 2.2 (B² 13.1 ± 16) | 3.59 ± 2.2 (B² 12.9 ± 16) | B² -552 ± 9.6e+02, B < 36.9 | B² -739 ± 1.2e+03, B < 39.8 | B² -448 ± 8.5e+02, B < 35.3 |
| P(λ1486>32.47) | 0.099 ± 0.0067 | 0.0392 ± 0.0067 (B² 0.00153 ± 0.00053) | B² -0.00111 ± 0.0017, B < 0.0472 | B² -0.000312 ± 0.00039, B < 0.0218 | B² -0.000193 ± 0.00039, B < 0.0243 | 0.00738 ± 0.004 (B² 5.45e-05 ± 5.8e-05) | 0.00748 ± 0.004 (B² 5.59e-05 ± 6e-05) | 0.00743 ± 0.004 (B² 5.53e-05 ± 5.9e-05) | B² -0.0129 ± 0.021, B < 0.169 | B² -0.0176 ± 0.026, B < 0.187 | B² -0.0103 ± 0.018, B < 0.159 |
| P(λ1493>31.50) | 0.1 ± 0.0067 | 0.0495 ± 0.0064 (B² 0.00245 ± 0.00064) | B² -0.0011 ± 0.0017, B < 0.0483 | 0.0156 ± 0.013 (B² 0.000244 ± 0.00039) | 0.000903 ± 0.25 (B² 8.15e-07 ± 0.00046) | B² -1.27e-05 ± 1.9e-05, B < 0.005 | B² -1.31e-05 ± 1.9e-05, B < 0.00506 | B² -1.29e-05 ± 1.9e-05, B < 0.00503 | B² -0.0134 ± 0.02, B < 0.165 | B² -0.0176 ± 0.026, B < 0.184 | B² -0.0111 ± 0.017, B < 0.154 |
| P(shed) | 0.0025 ± 0.0011 | 0.00179 ± 0.0036 (B² 3.19e-06 ± 1.3e-05) | 0.00505 ± 0.0074 (B² 2.55e-05 ± 7.5e-05) | B² -4.73e-06 ± 1.2e-05, B < 0.00437 | B² -4.33e-06 ± 1.5e-05, B < 0.00504 | 0.00203 ± 0.0011 (B² 4.12e-06 ± 4.4e-06) | 0.00206 ± 0.0011 (B² 4.23e-06 ± 4.5e-06) | 0.00204 ± 0.0011 (B² 4.18e-06 ± 4.4e-06) | B² -0.000134 ± 0.00023, B < 0.0183 | B² -0.000178 ± 0.00029, B < 0.0198 | B² -0.00011 ± 0.00021, B < 0.0175 |
| E[λ_up 1486] | 39 ± 2.4 | 3.35 ± 8.3 (B² 11.2 ± 56) | 11.4 ± 15 (B² 130 ± 3.5e+02) | B² -21.8 ± 55, B < 9.34 | B² -25.6 ± 68, B < 10.5 | 3.84 ± 2.3 (B² 14.7 ± 18) | 3.89 ± 2.4 (B² 15.1 ± 18) | 3.87 ± 2.4 (B² 15 ± 18) | B² -644 ± 1.1e+03, B < 39.8 | B² -861 ± 1.4e+03, B < 43 | B² -522 ± 9.9e+02, B < 38.1 |
| E[λ_dn 1486] | 39 ± 2.4 | 3.35 ± 8.3 (B² 11.2 ± 56) | 11.4 ± 15 (B² 130 ± 3.5e+02) | B² -21.8 ± 55, B < 9.34 | B² -25.6 ± 68, B < 10.5 | 3.84 ± 2.3 (B² 14.7 ± 18) | 3.89 ± 2.4 (B² 15.1 ± 18) | 3.87 ± 2.4 (B² 15 ± 18) | B² -644 ± 1.1e+03, B < 39.8 | B² -861 ± 1.4e+03, B < 43 | B² -522 ± 9.9e+02, B < 38.1 |
| E[λ_up−λ_dn 1486] | 2.07e-07 ± 1.1e-07 | B² -6.25e-15 ± 2.5e-14, B < 2.08e-07 | 4.21e-07 ± 8.4e-07 (B² 1.78e-13 ± 7.1e-13) | B² -5.81e-14 ± 1.3e-13, B < 4.51e-07 | B² -3.83e-14 ± 6.4e-14, B < 3e-07 | 1.61e-07 ± 1.1e-07 (B² 2.59e-14 ± 3.4e-14) | 1.63e-07 ± 1.1e-07 (B² 2.66e-14 ± 3.5e-14) | 1.62e-07 ± 1.1e-07 (B² 2.63e-14 ± 3.5e-14) | B² -3.42e-13 ± 9e-13, B < 1.21e-06 | B² -3.17e-13 ± 1.2e-12, B < 1.43e-06 | B² -3.42e-13 ± 7.6e-13, B < 1.08e-06 |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.5, sample 13.8, pilot 2.1, solve 3.2, face 0.3, band 0.0
Workers: 1. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks; 'pilot' the monitored-set seeding; wall-clock solve loop 3.6 s (incl. worker start-up and face LPs). The serial path resets to a cold basis every 1000 samples.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 39 ± 2.4 | 39 ± 2.4 | 39 ± 2.4 | 2.07e-07 ± 1.1e-07 | 0.0001694 | 0.0025 | 5 | 15 | 0 | 0 | 0 |
