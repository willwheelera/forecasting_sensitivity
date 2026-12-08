# LMP sensitivity band, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 300 samples, 300 OPF solves (one direct Network.solve each, 17.7 ms mean), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; fractional-nugget bus correlation matern52_sharez_nug (ell 367.4 km, per-zone beta 0.045-0.770, nug 0.50 (a choice), refitted at fixed nug, results/texas2k_buscorr_frac/adopted.parquet). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 282.36 $/MWh, 7049 35.22 $/MWh; shed 0 MW.
Sample median LMP: 7293 275.79 $/MWh, 7049 34.36 $/MWh.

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
E[score] check, max |t| over parameters: bias 1.40, spread 1.44, tail 1.57, skew 1.43, rho 0.82, nug 0.42, nug_up 0.42, nug_dn 0.41

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se | B nug ± se | B nug_up ± se | B nug_dn ± se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 353 ± 20 | B² -1.38e+03 ± 5.6e+03, B < 99.2 | B² -2.24e+03 ± 9.9e+03, B < 132 | B² -1.35e+03 ± 5.7e+03, B < 100 | 49.7 ± 68 (B² 2.47e+03 ± 6.8e+03) | B² -14.2 ± 20, B < 5.12 | B² -13.3 ± 19, B < 4.95 | B² -15.6 ± 22, B < 5.36 | B² -5.11e+04 ± 9.2e+04, B < 364 | B² -6.49e+04 ± 1.1e+05, B < 397 | B² -4.38e+04 ± 8.1e+04, B < 345 |
| E[λ7049] | 61.9 ± 7.7 | B² -578 ± 8.5e+02, B < 33.5 | 34.5 ± 37 (B² 1.19e+03 ± 2.6e+03) | B² -550 ± 1e+03, B < 38 | 24.9 ± 29 (B² 621 ± 1.5e+03) | 0.895 ± 2.3 (B² 0.801 ± 4.2) | 0.865 ± 2.3 (B² 0.747 ± 3.9) | 0.936 ± 2.4 (B² 0.876 ± 4.6) | B² -2.7e+03 ± 1.7e+04, B < 177 | B² -4.66e+03 ± 2.1e+04, B < 193 | B² -1.74e+03 ± 1.5e+04, B < 168 |
| P(λ7293>325.48) | 0.1 ± 0.017 | B² -0.00239 ± 0.0038, B < 0.0725 | B² -0.0134 ± 0.014, B < 0.118 | B² -0.00143 ± 0.0037, B < 0.0772 | B² -0.000351 ± 0.0039, B < 0.0861 | B² -3.89e-07 ± 3.6e-05, B < 0.00851 | B² -3.63e-07 ± 3.4e-05, B < 0.00822 | B² -4.25e-07 ± 4e-05, B < 0.0089 | B² -0.103 ± 0.15, B < 0.434 | B² -0.126 ± 0.18, B < 0.483 | B² -0.0902 ± 0.13, B < 0.406 |
| P(λ7049>40.02) | 0.1 ± 0.017 | B² -0.00208 ± 0.0038, B < 0.074 | B² -0.0133 ± 0.013, B < 0.11 | B² -0.00191 ± 0.0035, B < 0.071 | 0.0177 ± 0.1 (B² 0.000315 ± 0.0037) | 0.00339 ± 0.0073 (B² 1.15e-05 ± 4.9e-05) | 0.00327 ± 0.007 (B² 1.07e-05 ± 4.6e-05) | 0.00354 ± 0.0076 (B² 1.26e-05 ± 5.4e-05) | B² -0.0734 ± 0.13, B < 0.434 | B² -0.0975 ± 0.16, B < 0.478 | B² -0.0607 ± 0.11, B < 0.408 |
| P(shed) | 0.0533 ± 0.013 | B² -0.00112 ± 0.0022, B < 0.0575 | B² -0.00287 ± 0.0053, B < 0.0884 | 0.0146 ± 0.075 (B² 0.000214 ± 0.0022) | 0.045 ± 0.043 (B² 0.00203 ± 0.0039) | B² -8.09e-06 ± 1.6e-05, B < 0.00494 | B² -7.54e-06 ± 1.5e-05, B < 0.00477 | B² -8.84e-06 ± 1.8e-05, B < 0.00517 | B² -0.0336 ± 0.05, B < 0.257 | B² -0.042 ± 0.061, B < 0.283 | B² -0.029 ± 0.044, B < 0.242 |

Units: E[λ] in $/MWh, P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 1.5, sample 2.9, solve 5.3, band 0.0
