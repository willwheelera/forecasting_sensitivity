# Bus-level error correlation, ny (nyiso targets, pooled)

**Chosen model: ns_exp_size** (12 parameters, Paciorek-Schervish nonstationary exponential when ns_exp). per-zone ell (km): CAPITL 623.1, CENTRL 542.3, DUNWOD 397.8, GENESE 551.9, HUDVL 488.6, LONGIL 452.8, MHKVL 478.9, MILLWD 472.4, NORTH 1678, NYC 260.9, WEST 342.9; kappa 1265 MW. Min eigenvalue of bus R 0.56; median off-diagonal bus rho 0.00401.
A very large ell (e.g. NY MHKVL) or an ell at the 1 km floor (e.g. TX FWEST) is not a physical length scale: through the PS prefactor (2 l_i l_j / (l_i^2 + l_j^2))^(3/2) it acts as a decoupling factor that lowers that zone's correlation with the others.
Selection rule: on leave-one-year-out (LOYO) loss among the contenders (exp_size, exp_share, exp_sharez, matern52_sharez, ns_exp_size), the fewest-parameter variant within one paired se (over years) of the lowest LOYO loss; ties in parameter count go to the lower loss. LOZO is not used (few zones, noisy). LOYO: exp_size 1.90, exp_share 1.68, exp_sharez 1.35, matern52_sharez 1.35, ns_exp_size 1.29.

Targets: nyiso_params, pooled: per year the equal-weight mean of rho over the 4 seasons x 6 hour blocks (each cell de-trended and standardised by its own bias and scale; block 'all' excluded), then mean over years; 0 (year, pair) rows dropped for missing cells, raw ISO day-ahead forecast errors; 55 zone pairs, 21 years. Weights 1/se_year^2.
Buses: 1446 loaded (Pd > 0), total 29800 MW, 11 zones.

Model: sd_i = s_z L_i sqrt(1 + kappa/L_i) MW; rho_ij = (w + (1 - w) r(d_ij/ell)) a_i a_j, a_i^2 = 1/(1 + kappa/L_i); d chordal km. Parameters at fixed zone sd (s_z set from the observed sd fraction).

## Variants

| variant | shape | params (se_ls, se_jk) | chi2 / dof | rms resid | rms se_year | CV loss (se) | fit s |
|---|---|---|---|---|---|---|---|
| exp | exponential | ell 149.3 (11, 21) | 6028.6 / 54 | 0.171 | 0.016 | 115.23 (15.08 vs chosen) | 2.4 |
| exp_size | exponential | ell 391.9 (34, 46); kappa 1327 (1.3e+02, 3.1e+02) | 933.6 / 53 | 0.055 | 0.016 | 20.98 (3.64 vs chosen) | 4.3 |
| matern32_size | matern32 | ell 354.8 (24, 33); kappa 1789 (1.5e+02, 3.9e+02) | 1078.4 / 53 | 0.057 | 0.016 | 24.30 (4.36 vs chosen) | 5.4 |
| exp_size_floor | exponential | ell 320.6 (1.6e+02, 2.8e+02); kappa 1271 (2e+02, 5.4e+02); w 0.09512 (0.21, 0.34) | 932.1 / 52 | 0.056 | 0.016 | 22.60 (3.24 vs chosen) | 7.4 |
| ns_exp_size (chosen) | ns_exp | kappa 1265 (72, 1.9e+02) | 204.7 / 43 | 0.034 | 0.016 | 14.42 (0.00 vs chosen) | 33.3 |

CV loss: leave-one-zone-out mean squared standardised error of the dropped zone's pairs, averaged over zones; se of the paired difference to the chosen variant over zones. Chosen by the LOYO rule stated at the top (not by this LOZO loss). kappa = 0 (variant exp) is not eligible: 32 bus pairs share coordinates, so R = C would be singular. Parameters at a bound of the fit are marked 'at bound' and given no se.

## Leave-out schemes

| variant | n params | chi2/dof | LOZO (11 folds; se of diff vs exp_size, lower bound) | LOYO (21 folds; se of diff vs exp_size) | LOPO (55 folds; se of diff vs exp_size, lower bound) | LOCO (24 folds; se of diff vs exp_size, lower bound) | CV s |
|---|---|---|---|---|---|---|---|
| exp | 1 | 111.64 | 115.23 (14.42) | - | - | - | 5 |
| exp_size | 2 | 17.61 | 20.98 (0.00) | 1.90 (0.00) | 18.70 (0.00) | 10.92 (0.00) | 24 |
| matern32_size | 2 | 20.35 | 24.30 (2.00) | - | - | - | 3 |
| exp_size_floor | 3 | 17.93 | 22.60 (0.82) | - | - | - | 7 |
| gauss_size | 2 | 21.13 | 24.89 (2.26) | - | - | - | 2 |
| matern52_size | 2 | 20.69 | 24.60 (2.19) | - | - | - | 3 |
| cauchy_size | 3 | 15.09 | 24.59 (3.46) | - | - | - | 18 |
| exp2_size | 4 | 8.86 | 12.05 (4.46) | - | - | - | 7 |
| exp_gauss_size | 4 | 8.55 | 11.37 (4.88) | - | - | - | 7 |
| ns_exp_size | 12 | 4.76 | 14.42 (3.64) | 1.29 (0.06) | 7.44 (3.53) | 8.43 (0.30) | 787 |
| exp_share | 3 | 13.05 | 18.78 (2.58) | 1.68 (0.04) | 13.90 (3.72) | 10.56 (0.14) | 18 |
| exp_sharez | 12 | 5.63 | 14.31 (3.00) | 1.35 (0.06) | 7.36 (3.30) | 9.52 (0.78) | 22 |
| matern52_sharez | 12 | 5.75 | 12.76 (2.73) | 1.35 (0.06) | 9.06 (2.98) | 9.38 (0.72) | 35 |
| ns_exp_mhkvl | 4 | 16.97 | 20.82 (0.86) | - | - | - | 10 |
| ns_exp_mhkvl_k | 3 | 17.76 | 20.98 (0.17) | - | - | - | 11 |

Loss per fold: mean squared standardised prediction error of the held-out pairs; table entries are the mean over folds and, in brackets, the se over folds of the paired difference to exp_size (not a ratio). For LOPO and LOCO the folds are not independent (pairs share zones; neighbouring season x block cells are correlated), so that se is a lower bound. LOZO: leave one zone out (all its pairs), standardised by se_year; its paired se is also a lower bound (folds share pairs). LOYO: leave one year out; fit the mean of the other years (se = their sd / sqrt(n - 1)), predict the held-out year's rho, standardised by the single-year sd of the other years. With n normal years and no year effect the expected LOYO loss is (n - 2)/(n - 4) if the prediction is the true mean and (1 + 1/(n - 1)) (n - 2)/(n - 4) if it is the mean of the other years (saturated); an exact model with few parameters lies between (n = 21: 1.12 to 1.17). LOPO: leave one pair out, standardised by se_year; pairs share zones, so the held-out pair's zones stay in the fit and LOPO is optimistic. LOCO (pooled target only): leave one season x block cell out, fit the pooled mean of the other 23 cells, predict the held-out cell's year-mean rho standardised by its se_year; this tests whether one time-invariant bus model fits every season and hour block, so the loss includes real time variation of rho, not only sampling error. Every refit starts from the full-data fit and is uncapped (max_nfev not set). exp_sharez, matern52_sharez hold kappa fixed, in each fold at the exp_size kappa refitted on that same fold (in the full fit at the full exp_size kappa). LOYO/LOPO/LOCO run for exp_size, exp_share, exp_sharez, matern52_sharez, ns_exp_size only ('-' elsewhere). CV s: seconds for all schemes of the variant.

## Pooled against summer 16-19 targets

Observed rho of raw ISO day-ahead forecast errors per zone pair: pooled over the 24 season x hour-block cells (equal weight) and the summer 16-19 cell (each the mean over years), and the range of the 24 cell means over years (lowest and highest cell).

| pair | pooled (se_year) | summer 16-19 | min cell mean (cell) | max cell mean (cell) |
|---|---|---|---|---|
| NORTH|NYC | 0.080 (0.015) | 0.051 | 0.048 (summer 12-15) | 0.138 (winter 0-3) |
| DUNWOD|NORTH | 0.083 (0.015) | 0.055 | 0.054 (winter 4-7) | 0.114 (spring 20-23) |
| LONGIL|NORTH | 0.102 (0.016) | 0.064 | 0.058 (winter 4-7) | 0.159 (winter 20-23) |
| MILLWD|NORTH | 0.102 (0.017) | 0.093 | 0.056 (spring 8-11) | 0.185 (winter 0-3) |
| HUDVL|NORTH | 0.123 (0.013) | 0.077 | 0.077 (summer 16-19) | 0.195 (winter 20-23) |
| NORTH|WEST | 0.138 (0.015) | 0.176 | 0.063 (autumn 0-3) | 0.234 (winter 20-23) |
| GENESE|NORTH | 0.145 (0.015) | 0.175 | 0.062 (autumn 0-3) | 0.202 (winter 12-15) |
| MILLWD|WEST | 0.147 (0.016) | 0.122 | 0.094 (autumn 0-3) | 0.227 (winter 16-19) |
| MHKVL|NORTH | 0.147 (0.015) | 0.127 | 0.071 (autumn 0-3) | 0.215 (winter 0-3) |
| DUNWOD|WEST | 0.176 (0.016) | 0.109 | 0.101 (spring 0-3) | 0.297 (winter 16-19) |
| LONGIL|WEST | 0.183 (0.021) | 0.054 | 0.054 (summer 16-19) | 0.375 (winter 16-19) |
| CENTRL|NORTH | 0.189 (0.019) | 0.184 | 0.122 (autumn 0-3) | 0.245 (winter 20-23) |
| CAPITL|NORTH | 0.191 (0.017) | 0.193 | 0.125 (autumn 0-3) | 0.265 (winter 16-19) |
| GENESE|MILLWD | 0.199 (0.013) | 0.169 | 0.116 (autumn 8-11) | 0.321 (winter 16-19) |
| NYC|WEST | 0.202 (0.023) | 0.084 | 0.084 (summer 16-19) | 0.322 (winter 20-23) |
| DUNWOD|GENESE | 0.209 (0.017) | 0.173 | 0.098 (spring 0-3) | 0.300 (winter 16-19) |
| HUDVL|WEST | 0.217 (0.017) | 0.162 | 0.098 (autumn 0-3) | 0.372 (winter 16-19) |
| DUNWOD|MILLWD | 0.227 (0.041) | 0.683 | -0.070 (spring 0-3) | 0.683 (summer 16-19) |
| CENTRL|DUNWOD | 0.243 (0.019) | 0.250 | 0.146 (autumn 0-3) | 0.367 (winter 16-19) |
| DUNWOD|MHKVL | 0.247 (0.011) | 0.344 | 0.152 (spring 0-3) | 0.344 (summer 16-19) |
| MHKVL|MILLWD | 0.248 (0.012) | 0.342 | 0.145 (spring 0-3) | 0.380 (winter 20-23) |
| MHKVL|WEST | 0.249 (0.015) | 0.159 | 0.154 (autumn 0-3) | 0.354 (winter 16-19) |
| CENTRL|MILLWD | 0.253 (0.013) | 0.251 | 0.175 (spring 0-3) | 0.377 (winter 16-19) |
| MHKVL|NYC | 0.269 (0.011) | 0.256 | 0.157 (spring 0-3) | 0.435 (winter 0-3) |
| CAPITL|WEST | 0.278 (0.017) | 0.249 | 0.146 (autumn 0-3) | 0.395 (winter 16-19) |
| GENESE|LONGIL | 0.281 (0.016) | 0.110 | 0.105 (summer 12-15) | 0.491 (winter 20-23) |
| GENESE|NYC | 0.291 (0.018) | 0.126 | 0.103 (summer 12-15) | 0.513 (winter 20-23) |
| LONGIL|MHKVL | 0.294 (0.012) | 0.292 | 0.193 (autumn 0-3) | 0.468 (winter 20-23) |
| CAPITL|MILLWD | 0.303 (0.011) | 0.408 | 0.173 (spring 0-3) | 0.413 (winter 16-19) |
| CAPITL|DUNWOD | 0.304 (0.018) | 0.389 | 0.176 (spring 0-3) | 0.389 (summer 16-19) |
| CENTRL|LONGIL | 0.310 (0.022) | 0.187 | 0.157 (summer 12-15) | 0.511 (winter 16-19) |
| CAPITL|NYC | 0.317 (0.013) | 0.304 | 0.189 (spring 0-3) | 0.447 (winter 16-19) |
| CENTRL|NYC | 0.318 (0.018) | 0.220 | 0.180 (summer 12-15) | 0.532 (winter 16-19) |
| GENESE|HUDVL | 0.322 (0.013) | 0.261 | 0.195 (autumn 0-3) | 0.459 (winter 20-23) |
| GENESE|MHKVL | 0.355 (0.017) | 0.287 | 0.250 (autumn 0-3) | 0.508 (winter 0-3) |
| CAPITL|LONGIL | 0.378 (0.016) | 0.289 | 0.278 (autumn 0-3) | 0.538 (winter 16-19) |
| CAPITL|GENESE | 0.379 (0.012) | 0.341 | 0.254 (autumn 0-3) | 0.516 (winter 16-19) |
| MILLWD|NYC | 0.381 (0.017) | 0.581 | 0.214 (spring 0-3) | 0.581 (summer 16-19) |
| CENTRL|HUDVL | 0.391 (0.012) | 0.363 | 0.251 (autumn 0-3) | 0.548 (winter 16-19) |
| HUDVL|MHKVL | 0.394 (0.013) | 0.499 | 0.224 (spring 0-3) | 0.514 (winter 20-23) |
| CENTRL|WEST | 0.421 (0.023) | 0.467 | 0.290 (autumn 0-3) | 0.519 (spring 16-19) |
| LONGIL|MILLWD | 0.421 (0.013) | 0.588 | 0.270 (spring 0-3) | 0.588 (summer 16-19) |
| HUDVL|MILLWD | 0.422 (0.017) | 0.706 | 0.227 (spring 0-3) | 0.706 (summer 16-19) |
| CENTRL|MHKVL | 0.447 (0.015) | 0.470 | 0.311 (autumn 0-3) | 0.562 (winter 12-15) |
| CAPITL|CENTRL | 0.469 (0.012) | 0.476 | 0.321 (autumn 0-3) | 0.601 (winter 16-19) |
| CAPITL|MHKVL | 0.485 (0.010) | 0.549 | 0.400 (autumn 0-3) | 0.549 (summer 16-19) |
| DUNWOD|HUDVL | 0.488 (0.016) | 0.709 | 0.283 (spring 0-3) | 0.709 (summer 16-19) |
| HUDVL|NYC | 0.497 (0.011) | 0.569 | 0.366 (spring 0-3) | 0.588 (summer 20-23) |
| GENESE|WEST | 0.500 (0.016) | 0.610 | 0.344 (spring 0-3) | 0.622 (summer 20-23) |
| CAPITL|HUDVL | 0.515 (0.010) | 0.589 | 0.341 (spring 0-3) | 0.635 (winter 16-19) |
| DUNWOD|NYC | 0.522 (0.015) | 0.761 | 0.242 (spring 0-3) | 0.761 (summer 16-19) |
| DUNWOD|LONGIL | 0.539 (0.012) | 0.696 | 0.319 (spring 0-3) | 0.696 (summer 16-19) |
| HUDVL|LONGIL | 0.567 (0.011) | 0.560 | 0.459 (spring 0-3) | 0.685 (winter 16-19) |
| CENTRL|GENESE | 0.586 (0.020) | 0.626 | 0.422 (spring 0-3) | 0.734 (winter 12-15) |
| LONGIL|NYC | 0.642 (0.008) | 0.704 | 0.497 (spring 0-3) | 0.732 (summer 20-23) |

## Richer correlation models (comparison only)

| variant | shape | n params | params | chi2 / dof | chi2/dof | rms resid | CV loss (se vs chosen) | min eig R | jac cond | fit s |
|---|---|---|---|---|---|---|---|---|---|---|
| exp | exponential | 1 | ell 149.3 | 6028.6 / 54 | 111.64 | 0.171 | 115.23 (15.08) | 0 (near-singular) | 1 | 2.4 |
| exp_size | exponential | 2 | ell 391.9; kappa 1327 | 933.6 / 53 | 17.61 | 0.055 | 20.98 (3.64) | 0.569 | 3.3 | 4.3 |
| matern32_size | matern32 | 2 | ell 354.8; kappa 1789 | 1078.4 / 53 | 20.35 | 0.057 | 24.30 (4.36) | 0.636 | 2.7 | 5.4 |
| exp_size_floor | exponential | 3 | ell 320.6; kappa 1271; w 0.09512 | 932.1 / 52 | 17.93 | 0.056 | 22.60 (3.24) | 0.559 | 25 | 7.4 |
| gauss_size | gaussian | 2 | ell 437.9; kappa 1978 | 1119.7 / 53 | 21.13 | 0.059 | 24.89 (4.50) | 0.659 | 2.5 | 3.6 |
| matern52_size | matern52 | 2 | ell 339.1; kappa 1877 | 1096.3 / 53 | 20.69 | 0.058 | 24.60 (4.47) | 0.647 | 2.6 | 5.0 |
| cauchy_size | cauchy | 3 | ell 8.824; beta 0.1998; kappa 393.8 | 784.5 / 52 | 15.09 | 0.059 | 24.59 (1.63) | 0.29 | 13 | 52.6 |
| exp2_size | exp2 | 4 | ell 9.341; ell2 384.6; p 0.4781; kappa 481.3 | 451.6 / 51 | 8.86 | 0.044 | 12.05 (4.87) | 0.363 | 27 | 42.3 |
| exp_gauss_size | exp_gauss | 4 | ell 382.5; ell2 12.31; p 0.5824; kappa 545.3 | 436.1 / 51 | 8.55 | 0.044 | 11.37 (5.40) | 0.36 | 20 | 65.2 |
| ns_exp_size | ns_exp | 12 | kappa 1265; ell_z 261 to 1.68e+03 (median 479; 0 at bound) | 204.7 / 43 | 4.76 | 0.034 | 14.42 (0.00) | 0.56 | 15 | 33.3 |
| exp_share | exponential | 3 | ell 395.4; kappa 727.8; share 0.8066 | 678.4 / 52 | 13.05 | 0.054 | 18.78 (2.53) | 0.422 | 14 | 8.0 |
| exp_sharez | exponential | 12 | ell 480.7; share_z 0.396 to 1 (median 0.996; 5 at bound) | 270.4 / 48 | 5.63 | 0.035 | 14.31 (4.48) | 0.569 | 3.6 | 1.6 |
| matern52_sharez | matern52 | 12 | ell 342.9; share_z 0.382 to 1 (median 0.895; 2 at bound) | 258.8 / 45 | 5.75 | 0.035 | 12.76 (3.77) | 0.566 | 4.4 | 2.6 |
| ns_exp_mhkvl | ns_exp | 4 | ell_z 200 to 398 (median 299; 0 at bound); kappa_z 0.00101 to 1.43e+03 (median 713; 0 at bound) | 865.2 / 51 | 16.97 | 0.054 | 20.82 (3.65) | 0.000194 (near-singular) | 3.2e+07 | 8.0 |
| ns_exp_mhkvl_k | ns_exp | 3 | kappa 1324; ell_z 387 to 436 (median 412; 0 at bound) | 923.8 / 52 | 17.76 | 0.055 | 20.98 (3.69) | 0.569 | 11 | 4.0 |

Shapes: cauchy r = (1 + (d/ell)^2)^-beta; exp2 r = p e^(-d/ell) + (1 - p) e^(-d/ell2); exp_gauss r = p e^(-d/ell) + (1 - p) e^(-(d/ell2)^2); ns_exp the Paciorek-Schervish nonstationary exponential (2 l_i l_j / (l_i^2 + l_j^2))^(3/2) exp(-sqrt(2) d / sqrt(l_i^2 + l_j^2)), bus length scale l_i = exp(sum_A M_iA log ell_A), M inverse-squared-distance weights from bus i to the load-weighted zone centroids (chordal km, floored at 1 km). ns_exp_size: per-zone ell, common kappa. No regularisation. Per-zone ell and kappa (ns_exp_sizez) was unidentified (NY chi2/dof 0.28 with jac cond 6.6e7, TX jac cond 2.2e8), so it is not run by default. Per-zone fits start from the exp_size fit plus 2 jitters (log values + 0.5 N(0,1), seed 20261125). In leave-one-zone-out the dropped zone's per-zone parameters are tied to the geometric mean of the other zones'. min eig R: bus correlation matrix of each variant; jac cond: ratio of largest to smallest singular value of the interior Jacobian (large = weakly identified combinations); above 1e+06 no least-squares se is reported. A parameter within 0.001 (fitted scale, log for scales and kappa) of a bound, or active in the solver, is at bound: no se, not counted in dof. Variants with min eig R below 0.001 are flagged (near-singular R: co-located buses with kappa near 0).

| zone | ns_exp_size ell |
|---|---|
| CAPITL | 623.1 |
| CENTRL | 542.3 |
| DUNWOD | 397.8 |
| GENESE | 551.9 |
| HUDVL | 488.6 |
| LONGIL | 452.8 |
| MHKVL | 478.9 |
| MILLWD | 472.4 |
| NORTH | 1678 |
| NYC | 260.9 |
| WEST | 342.9 |

Two-group variants (ns_exp_mhkvl, ns_exp_mhkvl_k): ns_exp with piecewise-constant ell, ell_MHKVL on MHKVL buses and ell_rest elsewhere (no interpolation), kappa per group (ns_exp_mhkvl) or common (ns_exp_mhkvl_k). In leave-one-zone-out, dropping MHKVL ties its group parameters to the rest's.

| group | ns_exp_mhkvl ell | ns_exp_mhkvl kappa | ns_exp_mhkvl_k ell |
|---|---|---|---|
| MHKVL | 200 | 0.001006 | 436 |
| rest | 398.3 | 1426 | 387 |

chi2 split: pairs involving MHKVL against the rest.

| variant | chi2 pairs with MHKVL (n) | chi2 other pairs (n) |
|---|---|---|
| exp_size | 200.4 (10) | 733.2 (45) |
| ns_exp_mhkvl | 147.4 (10) | 717.9 (45) |
| ns_exp_mhkvl_k | 193.4 (10) | 730.3 (45) |

Zone shared fraction (exp_share: one beta; exp_sharez, matern52_sharez: beta per zone). Smooth bus error sqrt(beta_z) u_i + sqrt(1 - beta_z) v_i with u one network field and v a field of the same shape independent between zones, so C_ij = r(d_ij/ell) within a zone and sqrt(beta_A beta_B) r(d_ij/ell) across zones; kappa is fixed at the exp_size fit (exp_sharez: 1327 MW, matern52_sharez: 1327 MW), not fitted: kappa and per-zone beta are confounded (the zone correlation depends on sqrt(beta_A) (1 + kappa L_A / Q_AA)^(-1/2)), so only the beta <= 1 bound would pin kappa; exp_share (one beta) is fitted jointly with kappa. Zone sums: G_AB = sqrt(beta_A beta_B) Q_AB (A != B), G_AA = Q_AA + kappa L_A (Q = W^T r W, built once per ell). beta in [0, 1], fitted on the bounded linear scale. Unlike exp_size_floor (a constant field added to every bus pair), beta lowers cross-zone correlation only. In leave-one-zone-out the dropped zone's beta is tied to the arithmetic mean of the other zones' (kappa stays at the full-data exp_size value). Per-zone beta, value (least-squares se):

| zone | exp_sharez beta | matern52_sharez beta |
|---|---|---|
| CAPITL | 1 (at bound) | 0.937 (0.051) |
| CENTRL | 1 (at bound) | 0.887 (0.06) |
| DUNWOD | 0.894 (0.061) | 0.839 (0.057) |
| GENESE | 1 (at bound) | 1 (at bound) |
| HUDVL | 1 (at bound) | 0.936 (0.045) |
| LONGIL | 0.972 (0.047) | 0.913 (0.044) |
| MHKVL | 1 (at bound) | 1 (at bound) |
| MILLWD | 0.996 (0.076) | 0.895 (0.069) |
| NORTH | 0.396 (0.075) | 0.382 (0.073) |
| NYC | 0.677 (0.034) | 0.627 (0.032) |
| WEST | 0.804 (0.085) | 0.809 (0.086) |

Worst 5 pairs under ns_exp_size (chosen) (chi2/dof 4.76):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| CAPITL|MHKVL | 175 | 0.485 | 0.010 | 0.437 | -4.6 |
| GENESE|NYC | 398 | 0.291 | 0.018 | 0.214 | -4.2 |
| DUNWOD|NYC | 21 | 0.522 | 0.015 | 0.581 | +4.0 |
| DUNWOD|MILLWD | 38 | 0.227 | 0.041 | 0.363 | +3.3 |
| MHKVL|NYC | 348 | 0.269 | 0.011 | 0.235 | -3.2 |

Worst 5 pairs under exp_sharez (chi2/dof 5.63):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| CAPITL|MHKVL | 175 | 0.485 | 0.010 | 0.413 | -6.9 |
| CAPITL|NYC | 240 | 0.317 | 0.013 | 0.383 | +5.2 |
| CAPITL|GENESE | 312 | 0.379 | 0.012 | 0.324 | -4.7 |
| CAPITL|LONGIL | 241 | 0.378 | 0.016 | 0.442 | +4.1 |
| CENTRL|GENESE | 119 | 0.586 | 0.020 | 0.507 | -4.0 |

Worst 5 pairs under matern52_sharez (chi2/dof 5.75):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| CAPITL|NYC | 240 | 0.317 | 0.013 | 0.401 | +6.5 |
| CAPITL|LONGIL | 241 | 0.378 | 0.016 | 0.457 | +5.1 |
| CAPITL|GENESE | 312 | 0.379 | 0.012 | 0.332 | -4.1 |
| CAPITL|MHKVL | 175 | 0.485 | 0.010 | 0.443 | -4.0 |
| NORTH|WEST | 475 | 0.138 | 0.015 | 0.081 | -3.7 |

Worst 5 pairs under ns_exp_mhkvl (chi2/dof 16.97):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| LONGIL|NYC | 61 | 0.642 | 0.008 | 0.743 | +12.2 |
| CAPITL|GENESE | 312 | 0.379 | 0.012 | 0.277 | -8.7 |
| MHKVL|NORTH | 195 | 0.147 | 0.015 | 0.277 | +8.4 |
| CAPITL|NYC | 240 | 0.317 | 0.013 | 0.416 | +7.7 |
| HUDVL|NYC | 105 | 0.497 | 0.011 | 0.578 | +7.3 |

Worst 5 pairs under ns_exp_mhkvl_k (chi2/dof 17.76):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| LONGIL|NYC | 61 | 0.642 | 0.008 | 0.751 | +13.1 |
| CAPITL|MHKVL | 175 | 0.485 | 0.010 | 0.391 | -9.1 |
| CAPITL|GENESE | 312 | 0.379 | 0.012 | 0.281 | -8.4 |
| HUDVL|NYC | 105 | 0.497 | 0.011 | 0.586 | +8.0 |
| CAPITL|NYC | 240 | 0.317 | 0.013 | 0.418 | +7.9 |

## Chosen variant ns_exp_size

Bus correlation matrix: k = 1446, min eigenvalue 0.56, build 0.05 s, Cholesky 0.03 s.
kappa = 1265 MW, jackknife se 1.9e+02 MW.
The sd fraction (zone sd / zone load) is measured against the mean ISO zone load in the cell and applied to the case zone load L_A, so zone sd in MW scales with the case load, not the ISO load.
Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 0.000402 / 0.0018 / 0.00401 / 0.00915 / 0.436.
a_i quantiles (0, 50, 100%): 0.0271 / 0.0805 / 0.673.

| zone | buses | load MW | sd / load | s_z | smooth share of zone variance |
|---|---|---|---|---|---|
| CAPITL | 231 | 2036 | 0.0365 | 0.0296 | 0.592 |
| CENTRL | 227 | 2533 | 0.0326 | 0.0276 | 0.640 |
| DUNWOD | 3 | 1305 | 0.0457 | 0.0326 | 0.507 |
| GENESE | 90 | 1728 | 0.0341 | 0.0265 | 0.558 |
| HUDVL | 112 | 2030 | 0.0401 | 0.0325 | 0.591 |
| LONGIL | 150 | 4996 | 0.0390 | 0.0362 | 0.781 |
| MHKVL | 244 | 1234 | 0.0469 | 0.0349 | 0.433 |
| MILLWD | 5 | 593 | 0.0756 | 0.0428 | 0.315 |
| NORTH | 14 | 560 | 0.0318 | 0.0177 | 0.304 |
| NYC | 23 | 10415 | 0.0276 | 0.0265 | 0.888 |
| WEST | 347 | 2370 | 0.0317 | 0.0268 | 0.619 |

| pair | km (load-weighted mean bus distance) | observed | se_year | se_cell | implied | z |
|---|---|---|---|---|---|---|
| DUNWOD|NYC | 21 | 0.522 | 0.015 | 0.005 | 0.581 | +4.0 |
| DUNWOD|MILLWD | 38 | 0.227 | 0.041 | 0.005 | 0.363 | +3.3 |
| HUDVL|MILLWD | 58 | 0.422 | 0.017 | 0.005 | 0.406 | -0.9 |
| MILLWD|NYC | 59 | 0.381 | 0.017 | 0.005 | 0.382 | +0.1 |
| DUNWOD|LONGIL | 59 | 0.539 | 0.012 | 0.004 | 0.570 | +2.5 |
| LONGIL|NYC | 61 | 0.642 | 0.008 | 0.004 | 0.664 | +2.7 |
| LONGIL|MILLWD | 75 | 0.421 | 0.013 | 0.005 | 0.437 | +1.2 |
| DUNWOD|HUDVL | 87 | 0.488 | 0.016 | 0.004 | 0.465 | -1.5 |
| HUDVL|NYC | 105 | 0.497 | 0.011 | 0.005 | 0.484 | -1.2 |
| GENESE|WEST | 109 | 0.500 | 0.016 | 0.005 | 0.473 | -1.6 |
| CENTRL|GENESE | 119 | 0.586 | 0.020 | 0.004 | 0.526 | -3.1 |
| HUDVL|LONGIL | 126 | 0.567 | 0.011 | 0.004 | 0.558 | -0.8 |
| CAPITL|HUDVL | 142 | 0.515 | 0.010 | 0.004 | 0.484 | -2.9 |
| CENTRL|MHKVL | 155 | 0.447 | 0.015 | 0.005 | 0.471 | +1.6 |
| CAPITL|MHKVL | 175 | 0.485 | 0.010 | 0.004 | 0.437 | -4.6 |
| CAPITL|MILLWD | 184 | 0.303 | 0.011 | 0.005 | 0.311 | +0.8 |
| MHKVL|NORTH | 195 | 0.147 | 0.015 | 0.005 | 0.177 | +1.9 |
| CAPITL|NORTH | 207 | 0.191 | 0.017 | 0.005 | 0.200 | +0.5 |
| CENTRL|WEST | 210 | 0.421 | 0.023 | 0.005 | 0.417 | -0.2 |
| CAPITL|CENTRL | 214 | 0.469 | 0.012 | 0.004 | 0.463 | -0.5 |
| CAPITL|DUNWOD | 220 | 0.304 | 0.018 | 0.005 | 0.333 | +1.6 |
| GENESE|MHKVL | 228 | 0.355 | 0.017 | 0.005 | 0.375 | +1.2 |
| CAPITL|NYC | 240 | 0.317 | 0.013 | 0.005 | 0.310 | -0.6 |
| CENTRL|HUDVL | 241 | 0.391 | 0.012 | 0.005 | 0.421 | +2.5 |
| CAPITL|LONGIL | 241 | 0.378 | 0.016 | 0.005 | 0.427 | +3.1 |
| HUDVL|MHKVL | 253 | 0.394 | 0.013 | 0.005 | 0.364 | -2.4 |
| CENTRL|MILLWD | 284 | 0.253 | 0.013 | 0.005 | 0.269 | +1.2 |
| MHKVL|MILLWD | 300 | 0.248 | 0.012 | 0.005 | 0.231 | -1.4 |
| CENTRL|NORTH | 304 | 0.189 | 0.019 | 0.005 | 0.164 | -1.3 |
| CENTRL|DUNWOD | 306 | 0.243 | 0.019 | 0.005 | 0.297 | +2.9 |
| CAPITL|GENESE | 312 | 0.379 | 0.012 | 0.005 | 0.357 | -1.9 |
| CENTRL|NYC | 318 | 0.318 | 0.018 | 0.005 | 0.285 | -1.8 |
| MHKVL|WEST | 321 | 0.249 | 0.015 | 0.005 | 0.283 | +2.3 |
| GENESE|HUDVL | 331 | 0.322 | 0.013 | 0.005 | 0.321 | -0.0 |
| DUNWOD|MHKVL | 331 | 0.247 | 0.011 | 0.005 | 0.250 | +0.3 |
| HUDVL|NORTH | 345 | 0.123 | 0.013 | 0.005 | 0.131 | +0.6 |
| MHKVL|NYC | 348 | 0.269 | 0.011 | 0.005 | 0.235 | -3.2 |
| CENTRL|LONGIL | 355 | 0.310 | 0.022 | 0.005 | 0.357 | +2.1 |
| LONGIL|MHKVL | 367 | 0.294 | 0.012 | 0.005 | 0.309 | +1.2 |
| GENESE|MILLWD | 372 | 0.199 | 0.013 | 0.005 | 0.206 | +0.5 |
| GENESE|NORTH | 380 | 0.145 | 0.015 | 0.005 | 0.142 | -0.2 |
| MILLWD|NORTH | 387 | 0.102 | 0.017 | 0.005 | 0.087 | -0.9 |
| DUNWOD|GENESE | 389 | 0.209 | 0.017 | 0.005 | 0.227 | +1.1 |
| GENESE|NYC | 398 | 0.291 | 0.018 | 0.005 | 0.214 | -4.2 |
| CAPITL|WEST | 409 | 0.278 | 0.017 | 0.005 | 0.258 | -1.2 |
| HUDVL|WEST | 413 | 0.217 | 0.017 | 0.005 | 0.250 | +2.0 |
| DUNWOD|NORTH | 424 | 0.083 | 0.015 | 0.005 | 0.086 | +0.2 |
| LONGIL|NORTH | 439 | 0.102 | 0.016 | 0.005 | 0.118 | +1.0 |
| GENESE|LONGIL | 441 | 0.281 | 0.016 | 0.005 | 0.272 | -0.5 |
| NORTH|NYC | 444 | 0.080 | 0.015 | 0.005 | 0.068 | -0.7 |
| MILLWD|WEST | 450 | 0.147 | 0.016 | 0.005 | 0.160 | +0.8 |
| DUNWOD|WEST | 461 | 0.176 | 0.016 | 0.005 | 0.182 | +0.4 |
| NYC|WEST | 467 | 0.202 | 0.023 | 0.005 | 0.182 | -0.9 |
| NORTH|WEST | 475 | 0.138 | 0.015 | 0.005 | 0.092 | -3.0 |
| LONGIL|WEST | 516 | 0.183 | 0.021 | 0.005 | 0.211 | +1.3 |
