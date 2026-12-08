# LMP sensitivity band, ny (nyiso fits, raw ISO forecast errors)

Family skewt; theta0 run: n = 4000 samples, 4000 OPF solves (one direct Network.solve each, 6.1 ms mean), seed 20261900 (np.random.default_rng); Hutchinson probes seed 0. Quantile method grid.
Base model: 1446 loaded buses, 11 zones; summer x 16-19 cell b and sd fraction per zone; ns_exp_size bus correlation (kappa 1265 MW, pooled target). Errors: actual - raw ISO forecast (MW).
Forecast (zero error) LMP at test buses: 1486 32.32 $/MWh, 1493 31.50 $/MWh; shed 0 MW.
Sample median LMP: 1486 32.30 $/MWh, 1493 31.50 $/MWh.

Reference changes (results/nyiso_param_table/uncertainty.parquet; bias from tracking.parquet):

| group | parameter | Delta | r | source |
|---|---|---|---|---|
| bias | b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.) | 0.2988 | C | nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet |
| spread | log s per zone | 0.1793 | 0.0738 | nyiso_spread_tracking hour_pooled block ewma 60 |
| rho | log kappa, from Fisher z | 0.1126 (dlog κ = 0.733 linear, 0.773 / -0.740 exact) | scalar | nyiso_spread_tracking rho_delta curve+ewma 90 |
| tail | 1/ν per zone | 0.06011 | 0.291 | nyiso_shape_tracking curve+ewma 365 (target ii) |
| skew | g per zone | 0.02391 | 0.352 | nyiso_shape_tracking ewma 365 (target ii) |

rho via log kappa: mean zone-pair Fisher z 0.3354 at kappa0, slope -0.000121 per MW; exact changes for -Δz / +Δz: dκ = 1475 / -661.6 MW (dlog κ = 0.773 / -0.740); columns rho_up / rho_dn are the band with these exact (secant) steps in place of the linear one, on the same log-kappa scores.
E[score] check, max |t| over parameters: bias 1.53, spread 1.99, tail 1.78, skew 1.82, rho 0.79

| statistic | Q0 ± se | B bias ± se | B spread ± se | B tail ± se | B skew ± se | B rho ± se | B rho_up ± se | B rho_dn ± se |
|---|---|---|---|---|---|---|---|---|
| E[λ1486] | 35 ± 0.72 | 2.46 ± 0.92 (B² 6.07 ± 4.5) | B² -11.5 ± 31, B < 7.07 | 1.44 ± 1.4 (B² 2.07 ± 4.1) | B² -1.78 ± 6.4, B < 3.33 | B² -70.8 ± 1.1e+02, B < 12.3 | B² -78.6 ± 1.2e+02, B < 13 | B² -72.1 ± 1.1e+02, B < 12.4 |
| E[λ1493] | 34 ± 0.66 | 2.27 ± 0.85 (B² 5.16 ± 3.8) | B² -9.53 ± 26, B < 6.51 | 1.31 ± 1.3 (B² 1.72 ± 3.4) | B² -1.57 ± 5.4, B < 3.05 | B² -59.1 ± 94, B < 11.4 | B² -65.7 ± 1e+02, B < 12 | B² -60.2 ± 96, B < 11.5 |
| P(λ1486>32.49) | 0.1 ± 0.0047 | 0.0349 ± 0.0022 (B² 0.00122 ± 0.00016) | B² -0.000969 ± 0.00089, B < 0.0283 | B² -2.31e-05 ± 0.00012, B < 0.0144 | 0.00494 ± 0.015 (B² 2.44e-05 ± 0.00015) | B² -0.000296 ± 0.0032, B < 0.0778 | B² -0.000329 ± 0.0035, B < 0.082 | B² -0.000302 ± 0.0032, B < 0.0785 |
| P(λ1493>31.50) | 0.0988 ± 0.0047 | 0.0449 ± 0.0029 (B² 0.00201 ± 0.00026) | 0.0227 ± 0.021 (B² 0.000514 ± 0.00094) | B² -0.000119 ± 0.00012, B < 0.0112 | B² -0.000156 ± 0.00014, B < 0.0113 | B² -0.00259 ± 0.0037, B < 0.0689 | B² -0.00288 ± 0.0041, B < 0.0726 | B² -0.00264 ± 0.0037, B < 0.0695 |
| P(shed) | 0.0192 ± 0.0022 | 0.00703 ± 0.0012 (B² 4.94e-05 ± 1.7e-05) | 0.018 ± 0.0095 (B² 0.000324 ± 0.00034) | 0.00447 ± 0.0039 (B² 2e-05 ± 3.5e-05) | 0.00504 ± 0.0055 (B² 2.54e-05 ± 5.5e-05) | B² -0.00024 ± 0.00081, B < 0.0372 | B² -0.000267 ± 0.0009, B < 0.0392 | B² -0.000245 ± 0.00083, B < 0.0375 |

Units: E[λ] in $/MWh, P unitless; B is the delta-method sd of the statistic under the parameter changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.

Timing (s): setup 0.3, sample 27.3, solve 24.3, band 0.0
