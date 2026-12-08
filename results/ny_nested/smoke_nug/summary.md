# LMP sensitivity band, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 300 samples, 300 OPF solves (one direct Network.solve each, 6.1 ms mean), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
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
E[score] check, max |t| over parameters: bias 2.08, spread 1.58, tail 1.06, skew 1.34, rho 0.00, nug 0.39, nug_up 0.40, nug_dn 0.38

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 33.8 ± 1.1 | B² -2.7 ± 8.2, B < 3.69 | B² -26.3 ± 92, B < 12.6 | B² -6.57 ± 34, B < 7.77 | B² -4.41 ± 27, B < 7.08 | 1.01 ± 1.3 (B² 1.02 ± 2.6) | 1.02 ± 1.3 (B² 1.04 ± 2.6) | 1.02 ± 1.3 (B² 1.03 ± 2.6) | 22.9 ± 33 (B² 526 ± 1.5e+03) | 24.8 ± 36 (B² 617 ± 1.8e+03) | 21.8 ± 31 (B² 477 ± 1.4e+03) |
| E[λ1493] | 32.9 ± 0.97 | B² -2.21 ± 6.9, B < 3.4 | B² -22.2 ± 78, B < 11.6 | B² -5.51 ± 28, B < 7.17 | B² -3.68 ± 23, B < 6.52 | 0.928 ± 1.2 (B² 0.862 ± 2.2) | 0.941 ± 1.2 (B² 0.885 ± 2.2) | 0.935 ± 1.2 (B² 0.875 ± 2.2) | 20.9 ± 30 (B² 437 ± 1.3e+03) | 22.6 ± 33 (B² 512 ± 1.5e+03) | 19.9 ± 28 (B² 396 ± 1.1e+03) |
| P(λ1486>32.47) | 0.1 ± 0.017 | 0.0289 ± 0.031 (B² 0.000835 ± 0.0018) | B² -0.0129 ± 0.013, B < 0.111 | B² -0.00263 ± 0.0028, B < 0.054 | B² -0.00194 ± 0.003, B < 0.0631 | B² -8.16e-05 ± 0.00012, B < 0.0125 | B² -8.38e-05 ± 0.00012, B < 0.0127 | B² -8.28e-05 ± 0.00012, B < 0.0126 | B² -0.0896 ± 0.17, B < 0.5 | B² -0.123 ± 0.21, B < 0.551 | B² -0.0721 ± 0.15, B < 0.47 |
| P(λ1493>31.50) | 0.1 ± 0.017 | 0.0458 ± 0.02 (B² 0.0021 ± 0.0018) | 0.0356 ± 0.2 (B² 0.00127 ± 0.014) | B² -0.00123 ± 0.0023, B < 0.0582 | B² -0.00215 ± 0.003, B < 0.0624 | B² -1.43e-05 ± 0.0001, B < 0.0138 | B² -1.47e-05 ± 0.0001, B < 0.014 | B² -1.45e-05 ± 0.0001, B < 0.0139 | B² -0.105 ± 0.21, B < 0.555 | B² -0.14 ± 0.26, B < 0.621 | B² -0.0866 ± 0.18, B < 0.517 |
| P(shed) | 0 ± 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 | B² 0 ± 0, B < 0 |

Units: E[λ] in $/MWh, P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.7, sample 3.6, solve 1.8, band 0.0
