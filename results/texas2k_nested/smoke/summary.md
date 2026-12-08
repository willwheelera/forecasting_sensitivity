# LMP sensitivity band, texas2k (ercot fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 4000 samples, 4000 OPF solves (one direct Network.solve each, 19.8 ms mean), seed 20261950 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
Base model: 1165 loaded buses, 8 zones; summer x 16-19 cell b and sd fraction per zone; ns_exp_size bus correlation (kappa 3121 MW, pooled target). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 7293 282.36 $/MWh, 7049 35.22 $/MWh; shed 0 MW.
Sample median LMP: 7293 264.75 $/MWh, 7049 36.55 $/MWh.

Reference changes (results/ercot_param_table/uncertainty.parquet; bias from tracking.parquet):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.4885 | C | ercot_param_table/tracking.parquet ('b, zones pooled'), ercot_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.2039 | 0.169 | ercot_spread_tracking hour_pooled block ewma 60 |
| rho | log kappa, from Fisher z | 0.1237 (dlog κ = 1.879 linear, 2.333 / -2.264 exact) | scalar | ercot_spread_tracking rho_delta curve+ewma 90 |
| tail | 1/ν per zone | 0.06965 | -0.105 | ercot_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.04164 | 0.128 | ercot_shape_tracking ewma 365 (target ii) |

rho via log kappa: mean zone-pair Fisher z 0.1676 at kappa0, slope -2.11e-05 per MW; exact changes for -Δz / +Δz: dκ = 2.905e+04 / -2796 MW (dlog κ = 2.333 / -2.264); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same log-kappa scores.
E[score] check, max |t| over parameters: bias 1.74, spread 1.86, tail 2.59, skew 1.57, rho 0.31

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se |
|---|---|---|---|---|---|---|---|---|
| E[λ7293] | 344 ± 7 | 81.1 ± 9.2 (B² 6.58e+03 ± 1.5e+03) | 26.7 ± 44 (B² 713 ± 2.3e+03) | 20 ± 15 (B² 399 ± 6e+02) | 7.47 ± 26 (B² 55.8 ± 3.9e+02) | B² -2.62e+04 ± 5.2e+04, B < 280 | B² -4.04e+04 ± 8.1e+04, B < 348 | B² -3.8e+04 ± 7.6e+04, B < 337 |
| E[λ7049] | 72.3 ± 2.2 | 36.5 ± 3.7 (B² 1.33e+03 ± 2.7e+02) | 13.6 ± 14 (B² 186 ± 3.8e+02) | 2.66 ± 7.5 (B² 7.05 ± 40) | B² -27.7 ± 37, B < 6.79 | B² -3.16e+03 ± 4.5e+03, B < 76.4 | B² -4.87e+03 ± 6.9e+03, B < 94.9 | B² -4.58e+03 ± 6.5e+03, B < 92 |
| P(λ7293>755.98) | 0.1 ± 0.0047 | 0.0663 ± 0.0064 (B² 0.0044 ± 0.00085) | 0.0364 ± 0.024 (B² 0.00133 ± 0.0018) | B² -5.84e-07 ± 0.00017, B < 0.0183 | B² -2.64e-05 ± 0.00019, B < 0.0186 | B² -0.0123 ± 0.022, B < 0.179 | B² -0.0189 ± 0.034, B < 0.222 | B² -0.0178 ± 0.032, B < 0.215 |
| P(λ7049>83.10) | 0.1 ± 0.0047 | 0.0769 ± 0.0064 (B² 0.00591 ± 0.00098) | 0.0692 ± 0.022 (B² 0.00479 ± 0.0031) | 0.0272 ± 0.0095 (B² 0.000741 ± 0.00052) | 0.00813 ± 0.011 (B² 6.62e-05 ± 0.00017) | 0.157 ± 0.15 (B² 0.0247 ± 0.046) | 0.195 ± 0.18 (B² 0.0381 ± 0.071) | 0.189 ± 0.18 (B² 0.0359 ± 0.067) |
| P(shed) | 0.355 ± 0.0076 | 0.0886 ± 0.0088 (B² 0.00785 ± 0.0016) | 0.127 ± 0.035 (B² 0.0161 ± 0.0089) | B² -0.000143 ± 0.00039, B < 0.0253 | 0.0191 ± 0.016 (B² 0.000364 ± 0.00059) | 0.639 ± 0.21 (B² 0.408 ± 0.27) | 0.793 ± 0.26 (B² 0.629 ± 0.41) | 0.769 ± 0.25 (B² 0.592 ± 0.39) |

Units: E[λ] in $/MWh, P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 1.2, sample 19.5, solve 79.2, band 0.0
