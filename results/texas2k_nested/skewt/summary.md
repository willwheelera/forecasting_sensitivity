# LMP sensitivity band, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 100000 samples (11.09 ms OPF time per sample, 11.75 ms incl. the 2158 warm-start Network.solve calls of the dual-face LPs; plus 6474 dual-face LP solves for lambda_up / lambda_dn, 0 failed samples), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 29 lines, growing per worker to at most 159; 100126 LP solves of which 126 re-solves (pilot 6.7 s, not counted); plus 2158 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 367.4 km, per-zone beta 0.045-0.770, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 183.55 $/MWh, 7049 35.20 $/MWh; shed 0 MW.
Sample median LMP: 7293 189.50 $/MWh, 7049 34.48 $/MWh.

Reference changes (results/ercot_param_table/uncertainty.parquet; bias from tracking.parquet; C from results/texas2k_buscorr_frac/pairs.parquet, observed; nug a choice):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.4885 | C | ercot_param_table/tracking.parquet ('b, zones pooled'), ercot_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.2039 | 0.169 | ercot_spread_tracking hour_pooled block ewma 60 |
| rho | common shift of logit beta at fixed ell, nug, from Fisher z | 0.1237 per pair; mean 0.02764 (dt = 0.276 linear, 0.267 / -0.289 exact) | scalar | ercot_spread_tracking rho_delta curve+ewma 90 |
| nug | nug along the equal-fit curve (ell, beta, s refitted) | 0.2 | scalar | choice: nug in [0.3, 0.7] (not identified by the zone fit); equal-fit refits <case>_buscorr_frac/adopted.parquet |
| tail | 1/ν per zone | 0.06965 | -0.105 | ercot_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.04164 | 0.128 | ercot_shape_tracking ewma 365 (target ii) |

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.1717 at theta0, slope 0.1 per unit t (analytic). Target: the sd of the mean over P = 28 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1237 × sqrt(0.0147 + 0.985 / 28) = 0.02764; linear dt = 0.276; exact shifts for +Δz_mean / -Δz_mean: t = 0.267 / -0.289 (largest reachable change +0.4369 as beta -> 1, -0.1717 as beta -> 0); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.7 / 0.3 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 1.59, spread 1.88, tail 1.80, skew 1.37, rho 0.29, nug 0.67, nug_up 0.68, nug_dn 0.66

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 356 ± 3.5 | 224 ± 12 (B² 5.03e+04 ± 5.2e+03) | 77.9 ± 15 (B² 6.07e+03 ± 2.4e+03) | B² -66.9 ± 2.5e+02, B < 20.7 | 16.1 ± 16 (B² 259 ± 5.1e+02) | 23.4 ± 1.1 (B² 549 ± 53) | 22.6 ± 1.1 (B² 512 ± 50) | 24.5 ± 1.2 (B² 600 ± 58) | 31 ± 96 (B² 962 ± 6e+03) | B² -3.13e+03 ± 5.9e+03, B < 93.6 | 65.6 ± 63 (B² 4.3e+03 ± 8.2e+03) |
| E[λ7049] | 109 ± 1.6 | 111 ± 5.7 (B² 1.24e+04 ± 1.3e+03) | 42.3 ± 7.2 (B² 1.79e+03 ± 6e+02) | B² -30.6 ± 62, B < 9.65 | 11.8 ± 6.5 (B² 140 ± 1.5e+02) | 12.1 ± 0.58 (B² 146 ± 14) | 11.7 ± 0.56 (B² 136 ± 13) | 12.6 ± 0.61 (B² 160 ± 15) | 4.25 ± 1.2e+02 (B² 18.1 ± 1.1e+03) | B² -824 ± 1.3e+03, B < 41.9 | 28.2 ± 30 (B² 795 ± 1.7e+03) |
| P(λ7293>235.42) | 0.0999 ± 0.00095 | 0.0506 ± 0.0029 (B² 0.00256 ± 0.0003) | 0.0209 ± 0.0042 (B² 0.000438 ± 0.00018) | 0.00383 ± 0.0021 (B² 1.46e-05 ± 1.6e-05) | 0.00763 ± 0.0022 (B² 5.83e-05 ± 3.4e-05) | 0.00194 ± 0.00026 (B² 3.76e-06 ± 1e-06) | 0.00187 ± 0.00026 (B² 3.5e-06 ± 9.6e-07) | 0.00203 ± 0.00028 (B² 4.11e-06 ± 1.1e-06) | 0.0244 ± 0.018 (B² 0.000597 ± 0.00089) | 0.0324 ± 0.02 (B² 0.00105 ± 0.0013) | 0.0196 ± 0.017 (B² 0.000386 ± 0.00068) |
| P(λ7049>38.61) | 0.0985 ± 0.00094 | 0.104 ± 0.0029 (B² 0.0108 ± 0.0006) | 0.0364 ± 0.0045 (B² 0.00133 ± 0.00032) | 0.00548 ± 0.0026 (B² 3e-05 ± 2.8e-05) | 0.012 ± 0.0031 (B² 0.000144 ± 7.5e-05) | 0.00681 ± 0.00027 (B² 4.64e-05 ± 3.7e-06) | 0.00658 ± 0.00027 (B² 4.33e-05 ± 3.5e-06) | 0.00712 ± 0.00029 (B² 5.07e-05 ± 4.1e-06) | B² -0.000156 ± 0.00037, B < 0.0244 | 0.0172 ± 0.023 (B² 0.000296 ± 0.00078) | B² -0.000225 ± 0.00032, B < 0.0206 |
| P(shed) | 0.0216 ± 0.00046 | 0.0307 ± 0.0016 (B² 0.000941 ± 9.5e-05) | 0.0107 ± 0.002 (B² 0.000114 ± 4.3e-05) | B² -2.82e-06 ± 4.4e-06, B < 0.00245 | 0.00215 ± 0.002 (B² 4.62e-06 ± 8.8e-06) | 0.00324 ± 0.00016 (B² 1.05e-05 ± 1e-06) | 0.00313 ± 0.00015 (B² 9.82e-06 ± 9.4e-07) | 0.00339 ± 0.00016 (B² 1.15e-05 ± 1.1e-06) | 0.00437 ± 0.012 (B² 1.91e-05 ± 0.00011) | B² -5.53e-05 ± 0.0001, B < 0.0122 | 0.00904 ± 0.0081 (B² 8.17e-05 ± 0.00015) |
| E[λ_up 7293] | 361 ± 3.6 | 230 ± 12 (B² 5.29e+04 ± 5.5e+03) | 78.7 ± 16 (B² 6.2e+03 ± 2.5e+03) | B² -49.6 ± 2.6e+02, B < 21.5 | 15.4 ± 17 (B² 237 ± 5.1e+02) | 23.8 ± 1.2 (B² 569 ± 56) | 23 ± 1.1 (B² 530 ± 52) | 24.9 ± 1.2 (B² 621 ± 61) | 36.1 ± 91 (B² 1.3e+03 ± 6.6e+03) | B² -3.12e+03 ± 6.2e+03, B < 96.8 | 69.8 ± 64 (B² 4.87e+03 ± 8.9e+03) |
| E[λ_dn 7293] | 301 ± 2.2 | 150 ± 7.5 (B² 2.24e+04 ± 2.2e+03) | 53.9 ± 9.8 (B² 2.91e+03 ± 1.1e+03) | B² -59.4 ± 1e+02, B < 12 | 12.1 ± 9.5 (B² 148 ± 2.3e+02) | 15.8 ± 0.75 (B² 249 ± 24) | 15.2 ± 0.72 (B² 232 ± 22) | 16.5 ± 0.78 (B² 272 ± 26) | 8.66 ± 1.2e+02 (B² 75 ± 2e+03) | B² -1.47e+03 ± 2.4e+03, B < 57.2 | 38.1 ± 40 (B² 1.45e+03 ± 3.1e+03) |
| E[λ_up−λ_dn 7293] | 59.5 ± 1.5 | 80.4 ± 4.8 (B² 6.46e+03 ± 7.8e+02) | 24.7 ± 6.5 (B² 610 ± 3.2e+02) | 3.99 ± 5.4 (B² 16 ± 43) | B² -3.4 ± 62, B < 11 | 8.08 ± 0.47 (B² 65.2 ± 7.5) | 7.8 ± 0.45 (B² 60.8 ± 7) | 8.44 ± 0.49 (B² 71.3 ± 8.3) | 20.1 ± 33 (B² 406 ± 1.3e+03) | B² -301 ± 1.1e+03, B < 43.3 | 30.1 ± 26 (B² 908 ± 1.6e+03) |

Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.4, sample 431.6, pilot 6.7, solve 1109.1, face 1031.1, band 0.2
Workers: 8. 'solve' is the OPF time of each chunk of 1000 samples (timed as a batch, face LPs apart), summed over chunks (CPU-summed over workers, not wall-clock); 'pilot' the monitored-set seeding; wall-clock solve loop 755.0 s (incl. worker start-up, face LPs and block sampling). Each worker chunk starts from a cold basis.

Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], their difference; table below) are reproducible to solver tolerance.

Upper and lower LMP at bus 7293 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| theta0 | 361 ± 3.6 | 301 ± 2.2 | 356 ± 3.5 | 59.5 ± 1.5 | 5077 | 0.0216 | 2158 | 6474 | 0 | 0 | 0 |
