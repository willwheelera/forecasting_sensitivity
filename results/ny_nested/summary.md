# LMP sensitivity band, ny (nyiso fits, raw ISO forecast errors)

Family gauss; theta0 run: n = 100000 samples, 100000 OPF solves (one direct Network.solve each, 5.9 ms mean), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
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

rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z 0.3346 at theta0, slope 0.146 per unit t (analytic). Target: the sd of the mean over P = 55 pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = 0.1126 × sqrt(0.291 + 0.709 / 55) = 0.06212; linear dt = 0.425; exact shifts for +Δz_mean / -Δz_mean: t = 0.431 / -0.428 (largest reachable change +0.3383 as beta -> 1, -0.3346 as beta -> 0); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same scores.
nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the tangent score (central difference of the 0.49 / 0.51 refits) with step 0.2; columns nug_up / nug_dn are the directional scores along the secants to the nug = 0.7 / 0.3 refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).
E[score] check, max |t| over parameters: bias 3.55, spread 3.02, rho 1.03, nug 1.03, nug_up 1.02, nug_dn 1.03

| statistic | Q0 ± se | B bias ± se | B spread ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 33.3 ± 0.082 | 1.03 ± 0.091 (B² 1.06 ± 0.19) | 0.989 ± 0.28 (B² 0.979 ± 0.56) | 0.407 ± 0.064 (B² 0.166 ± 0.052) | 0.413 ± 0.065 (B² 0.17 ± 0.053) | 0.41 ± 0.064 (B² 0.168 ± 0.053) | B² -2.35 ± 3.6, B < 2.2 | B² -2.48 ± 4.7, B < 2.62 | B² -2.12 ± 3, B < 1.98 |
| E[λ1493] | 32.5 ± 0.076 | 0.961 ± 0.084 (B² 0.923 ± 0.16) | 0.909 ± 0.26 (B² 0.827 ± 0.48) | 0.375 ± 0.059 (B² 0.14 ± 0.044) | 0.38 ± 0.06 (B² 0.144 ± 0.045) | 0.378 ± 0.059 (B² 0.143 ± 0.045) | B² -1.98 ± 3, B < 2.02 | B² -2.08 ± 4, B < 2.41 | B² -1.79 ± 2.6, B < 1.83 |
| P(λ1486>32.47) | 0.0999 ± 0.00095 | 0.0385 ± 0.00044 (B² 0.00149 ± 3.4e-05) | 0.0202 ± 0.0033 (B² 0.000409 ± 0.00013) | 0.0121 ± 0.00049 (B² 0.000146 ± 1.2e-05) | 0.0123 ± 0.00049 (B² 0.00015 ± 1.2e-05) | 0.0122 ± 0.00049 (B² 0.000149 ± 1.2e-05) | 0.0165 ± 0.025 (B² 0.000272 ± 0.00083) | B² -0.000279 ± 0.00068, B < 0.033 | 0.0266 ± 0.02 (B² 0.000706 ± 0.001) |
| P(λ1493>31.50) | 0.0976 ± 0.00094 | 0.0507 ± 0.0005 (B² 0.00257 ± 5.1e-05) | 0.033 ± 0.0031 (B² 0.00109 ± 0.0002) | 0.00328 ± 0.00048 (B² 1.07e-05 ± 3.1e-06) | 0.00332 ± 0.00048 (B² 1.1e-05 ± 3.2e-06) | 0.0033 ± 0.00048 (B² 1.09e-05 ± 3.2e-06) | 0.0493 ± 0.02 (B² 0.00243 ± 0.002) | 0.066 ± 0.022 (B² 0.00436 ± 0.0029) | 0.0394 ± 0.018 (B² 0.00155 ± 0.0015) |
| P(shed) | 0.00058 ± 7.6e-05 | 0.00062 ± 8.5e-05 (B² 3.84e-07 ± 1.1e-07) | 0.000517 ± 0.00039 (B² 2.67e-07 ± 4e-07) | 0.00026 ± 5.9e-05 (B² 6.78e-08 ± 3.1e-08) | 0.000264 ± 6e-05 (B² 6.97e-08 ± 3.2e-08) | 0.000262 ± 5.9e-05 (B² 6.89e-08 ± 3.1e-08) | B² -1.56e-06 ± 2.9e-06, B < 0.00206 | B² -1.54e-06 ± 3.8e-06, B < 0.00245 | B² -1.5e-06 ± 2.5e-06, B < 0.00184 |

Units: E[λ] in $/MWh, P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.7, sample 44.4, solve 594.7, band 0.1
