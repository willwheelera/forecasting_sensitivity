# Bus-level error correlation, ny (nyiso targets, summer1619)

Targets: nyiso_params, season summer, block 16-19, raw ISO day-ahead forecast errors; 55 zone pairs, 21 years. Weights 1/se_year^2.
Buses: 1446 loaded (Pd > 0), total 29800 MW, 11 zones.

Model: sd_i = s_z L_i sqrt(1 + kappa/L_i) MW; rho_ij = (w + (1 - w) r(d_ij/ell)) a_i a_j, a_i^2 = 1/(1 + kappa/L_i); d chordal km. Parameters at fixed zone sd (s_z set from the observed sd fraction).

## Variants

| variant | shape | params (se_ls, se_jk) | chi2 / dof | rms resid | rms se_year | CV loss (se) | fit s |
|---|---|---|---|---|---|---|---|
| exp | exponential | ell 155.3 (7.9, 18) | 920.1 / 54 | 0.096 | 0.028 | 18.01 (1.69 vs chosen) | 0.8 |
| exp_size (chosen) | exponential | ell 221.2 (13, 21); kappa 334.5 (53, 1.3e+02) | 423.6 / 53 | 0.070 | 0.028 | 8.96 (0.00 vs chosen) | 1.6 |
| matern32_size | matern32 | ell 220.4 (12, 18); kappa 592.7 (70, 2e+02) | 571.8 / 53 | 0.076 | 0.028 | 12.31 (1.39 vs chosen) | 2.6 |
| exp_size_floor | exponential | ell 171.1 (31, 75); kappa 275.2 (67, 1.8e+02); w 0.08128 (0.047, 0.094) | 412.4 / 52 | 0.070 | 0.028 | 9.24 (0.31 vs chosen) | 2.3 |

CV loss: leave-one-zone-out mean squared standardised error of the dropped zone's pairs, averaged over zones; se of the paired difference to the chosen variant over zones. Chosen: fewest parameters within one paired se of the lowest among variants with kappa > 0; at equal parameter count the exponential shape is preferred (for comparability with the case118 exponential model), not the lower CV loss. kappa = 0 (variant exp) is not eligible: 32 bus pairs share coordinates, so R = C would be singular. Parameters at a bound of the fit are marked 'at bound' and given no se.

## Leave-out schemes

| variant | n params | chi2/dof | LOZO (11 folds; se of diff vs exp_size) | LOYO (21 folds; se of diff vs exp_size) | LOPO (55 folds; se of diff vs exp_size, lower bound) | CV s |
|---|---|---|---|---|---|---|
| exp | 1 | 17.04 | 18.01 (1.69) | - | - | 2 |
| exp_size | 2 | 7.99 | 8.96 (0.00) | 1.50 (0.00) | 8.54 (0.00) | 7 |
| matern32_size | 2 | 10.79 | 12.31 (1.39) | - | - | 2 |
| exp_size_floor | 3 | 7.93 | 9.24 (0.31) | - | - | 2 |
| gauss_size | 2 | 13.63 | 15.76 (2.08) | - | - | 2 |
| matern52_size | 2 | 11.78 | 13.50 (1.69) | - | - | 3 |
| cauchy_size | 3 | 9.31 | 12.09 (0.89) | - | - | 11 |
| exp2_size | 4 | 7.48 | 9.28 (0.78) | - | - | 4 |
| exp_gauss_size | 4 | 7.53 | 9.26 (0.76) | - | - | 4 |
| ns_exp_size | 12 | 2.85 | 8.83 (1.87) | 1.27 (0.04) | 4.85 (1.51) | 281 |
| exp_share | 3 | 7.14 | 8.78 (0.84) | 1.46 (0.02) | 7.56 (0.91) | 8 |
| exp_sharez | 12 | 4.79 | 9.37 (1.30) | 1.35 (0.04) | 6.64 (1.31) | 11 |
| matern52_sharez | 12 | 5.52 | 10.20 (1.52) | 1.37 (0.04) | 8.87 (1.46) | 18 |
| ns_exp_mhkvl | 4 | 7.99 | 9.58 (0.46) | - | - | 4 |
| ns_exp_mhkvl_k | 3 | 7.84 | 9.24 (0.38) | - | - | 4 |

Loss per fold: mean squared standardised prediction error of the held-out pairs; table entries are the mean over folds and, in brackets, the se over folds of the paired difference to exp_size (not a ratio). For LOPO and LOCO the folds are not independent (pairs share zones; neighbouring season x block cells are correlated), so that se is a lower bound. LOZO: leave one zone out (all its pairs), standardised by se_year. LOYO: leave one year out; fit the mean of the other years (se = their sd / sqrt(n - 1)), predict the held-out year's rho, standardised by the single-year sd of the other years. With n normal years and no year effect the expected LOYO loss is (n - 2)/(n - 4) if the prediction is the true mean and (1 + 1/(n - 1)) (n - 2)/(n - 4) if it is the mean of the other years (saturated); an exact model with few parameters lies between (n = 21: 1.12 to 1.17). LOPO: leave one pair out, standardised by se_year; pairs share zones, so the held-out pair's zones stay in the fit and LOPO is optimistic. LOCO (pooled target only): leave one season x block cell out, fit the pooled mean of the other 23 cells, predict the held-out cell's year-mean rho standardised by its se_year; this tests whether one time-invariant bus model fits every season and hour block, so the loss includes real time variation of rho, not only sampling error. Every refit starts from the full-data fit and is uncapped (max_nfev not set). exp_sharez, matern52_sharez hold kappa fixed, in each fold at the exp_size kappa refitted on that same fold (in the full fit at the full exp_size kappa). LOYO/LOPO/LOCO run for exp_size, exp_share, exp_sharez, matern52_sharez, ns_exp_size only ('-' elsewhere). CV s: seconds for all schemes of the variant.

## Richer correlation models (comparison only)

| variant | shape | n params | params | chi2 / dof | chi2/dof | rms resid | CV loss (se vs chosen) | min eig R | jac cond | fit s |
|---|---|---|---|---|---|---|---|---|---|---|
| exp | exponential | 1 | ell 155.3 | 920.1 / 54 | 17.04 | 0.096 | 18.01 (1.69) | 0 (near-singular) | 1 | 0.8 |
| exp_size | exponential | 2 | ell 221.2; kappa 334.5 | 423.6 / 53 | 7.99 | 0.070 | 8.96 (0.00) | 0.257 | 4.3 | 1.6 |
| matern32_size | matern32 | 2 | ell 220.4; kappa 592.7 | 571.8 / 53 | 10.79 | 0.076 | 12.31 (1.39) | 0.367 | 3.2 | 2.6 |
| exp_size_floor | exponential | 3 | ell 171.1; kappa 275.2; w 0.08128 | 412.4 / 52 | 7.93 | 0.070 | 9.24 (0.31) | 0.224 | 20 | 2.3 |
| gauss_size | gaussian | 2 | ell 296.4; kappa 743.4 | 722.2 / 53 | 13.63 | 0.086 | 15.76 (2.08) | 0.421 | 3 | 2.4 |
| matern52_size | matern52 | 2 | ell 217; kappa 653.2 | 624.6 / 53 | 11.78 | 0.080 | 13.50 (1.69) | 0.39 | 3.1 | 3.4 |
| cauchy_size | cauchy | 3 | ell 74.18; beta 0.4605; kappa 334.9 | 483.9 / 52 | 9.31 | 0.074 | 12.09 (0.89) | 0.247 | 10 | 41.4 |
| exp2_size | exp2 | 4 | ell 31.47; ell2 236.4; p 0.231; kappa 177.7 | 381.4 / 51 | 7.48 | 0.070 | 9.28 (0.78) | 0.165 | 25 | 17.2 |
| exp_gauss_size | exp_gauss | 4 | ell 73.89; ell2 402.9; p 0.6178; kappa 192.8 | 383.8 / 51 | 7.53 | 0.070 | 9.26 (0.76) | 0.174 | 23 | 41.9 |
| ns_exp_size | ns_exp | 12 | kappa 249.7; ell_z 131 to 2.95e+03 (median 220; 0 at bound) | 122.6 / 43 | 2.85 | 0.039 | 8.83 (1.87) | 0.209 | 10 | 19.4 |
| exp_share | exponential | 3 | ell 228.8; kappa 159.3; share 0.8842 | 371.4 / 52 | 7.14 | 0.070 | 8.78 (0.84) | 0.144 | 30 | 5.7 |
| exp_sharez | exponential | 12 | ell 261.3; share_z 0.29 to 1 (median 0.908; 4 at bound) | 225.2 / 47 | 4.79 | 0.053 | 9.37 (1.30) | 0.256 | 4.1 | 0.9 |
| matern52_sharez | matern52 | 12 | ell 239.1; share_z 0.246 to 1 (median 0.799; 1 at bound) | 242.8 / 44 | 5.52 | 0.053 | 10.20 (1.52) | 0.248 | 4.8 | 1.4 |
| ns_exp_mhkvl | ns_exp | 4 | ell_z 217 to 386 (median 302; 0 at bound); kappa_z 313 to 317 (median 315; 0 at bound) | 407.7 / 51 | 7.99 | 0.067 | 9.58 (0.46) | 0.245 | 37 | 2.1 |
| ns_exp_mhkvl_k | ns_exp | 3 | kappa 313.1; ell_z 217 to 388 (median 302; 0 at bound) | 407.7 / 52 | 7.84 | 0.067 | 9.24 (0.38) | 0.245 | 4.9 | 2.2 |

Shapes: cauchy r = (1 + (d/ell)^2)^-beta; exp2 r = p e^(-d/ell) + (1 - p) e^(-d/ell2); exp_gauss r = p e^(-d/ell) + (1 - p) e^(-(d/ell2)^2); ns_exp the Paciorek-Schervish nonstationary exponential (2 l_i l_j / (l_i^2 + l_j^2))^(3/2) exp(-sqrt(2) d / sqrt(l_i^2 + l_j^2)), bus length scale l_i = exp(sum_A M_iA log ell_A), M inverse-squared-distance weights from bus i to the load-weighted zone centroids (chordal km, floored at 1 km). ns_exp_size: per-zone ell, common kappa. No regularisation. Per-zone ell and kappa (ns_exp_sizez) was unidentified (NY chi2/dof 0.28 with jac cond 6.6e7, TX jac cond 2.2e8), so it is not run by default. Per-zone fits start from the exp_size fit plus 2 jitters (log values + 0.5 N(0,1), seed 20261125). In leave-one-zone-out the dropped zone's per-zone parameters are tied to the geometric mean of the other zones'. min eig R: bus correlation matrix of each variant; jac cond: ratio of largest to smallest singular value of the interior Jacobian (large = weakly identified combinations); above 1e+06 no least-squares se is reported. A parameter within 0.001 (fitted scale, log for scales and kappa) of a bound, or active in the solver, is at bound: no se, not counted in dof. Variants with min eig R below 0.001 are flagged (near-singular R: co-located buses with kappa near 0).

| zone | ns_exp_size ell |
|---|---|
| CAPITL | 361.2 |
| CENTRL | 170.9 |
| DUNWOD | 254.8 |
| GENESE | 219.7 |
| HUDVL | 304.5 |
| LONGIL | 157.2 |
| MHKVL | 2954 |
| MILLWD | 261 |
| NORTH | 131.1 |
| NYC | 165.8 |
| WEST | 179.4 |

Two-group variants (ns_exp_mhkvl, ns_exp_mhkvl_k): ns_exp with piecewise-constant ell, ell_MHKVL on MHKVL buses and ell_rest elsewhere (no interpolation), kappa per group (ns_exp_mhkvl) or common (ns_exp_mhkvl_k). In leave-one-zone-out, dropping MHKVL ties its group parameters to the rest's.

| group | ns_exp_mhkvl ell | ns_exp_mhkvl kappa | ns_exp_mhkvl_k ell |
|---|---|---|---|
| MHKVL | 386.4 | 316.6 | 387.6 |
| rest | 216.9 | 313.2 | 216.9 |

chi2 split: pairs involving MHKVL against the rest.

| variant | chi2 pairs with MHKVL (n) | chi2 other pairs (n) |
|---|---|---|
| exp_size | 185.1 (10) | 238.5 (45) |
| ns_exp_mhkvl | 170.7 (10) | 237.0 (45) |
| ns_exp_mhkvl_k | 170.7 (10) | 237.0 (45) |

Zone shared fraction (exp_share: one beta; exp_sharez, matern52_sharez: beta per zone). Smooth bus error sqrt(beta_z) u_i + sqrt(1 - beta_z) v_i with u one network field and v a field of the same shape independent between zones, so C_ij = r(d_ij/ell) within a zone and sqrt(beta_A beta_B) r(d_ij/ell) across zones; kappa is fixed at the exp_size fit (exp_sharez: 334.5 MW, matern52_sharez: 334.5 MW), not fitted: kappa and per-zone beta are confounded (the zone correlation depends on sqrt(beta_A) (1 + kappa L_A / Q_AA)^(-1/2)), so only the beta <= 1 bound would pin kappa; exp_share (one beta) is fitted jointly with kappa. Zone sums: G_AB = sqrt(beta_A beta_B) Q_AB (A != B), G_AA = Q_AA + kappa L_A (Q = W^T r W, built once per ell). beta in [0, 1], fitted on the bounded linear scale. Unlike exp_size_floor (a constant field added to every bus pair), beta lowers cross-zone correlation only. In leave-one-zone-out the dropped zone's beta is tied to the arithmetic mean of the other zones' (kappa stays at the full-data exp_size value). Per-zone beta, value (least-squares se):

| zone | exp_sharez beta | matern52_sharez beta |
|---|---|---|
| CAPITL | 1 (at bound) | 0.836 (0.084) |
| CENTRL | 0.908 (0.086) | 0.777 (0.079) |
| DUNWOD | 1 (at bound) | 1 (at bound) |
| GENESE | 0.978 (0.1) | 0.855 (0.097) |
| HUDVL | 1 (at bound) | 0.883 (0.057) |
| LONGIL | 0.851 (0.061) | 0.731 (0.055) |
| MHKVL | 0.875 (0.092) | 0.799 (0.089) |
| MILLWD | 1 (at bound) | 0.946 (0.066) |
| NORTH | 0.29 (0.11) | 0.246 (0.1) |
| NYC | 0.809 (0.043) | 0.701 (0.039) |
| WEST | 0.829 (0.12) | 0.781 (0.12) |

Worst 5 pairs under exp_share (lowest CV) (chi2/dof 7.14):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| MHKVL|NORTH | 195 | 0.127 | 0.033 | 0.412 | +8.6 |
| HUDVL|MHKVL | 253 | 0.499 | 0.020 | 0.390 | -5.4 |
| DUNWOD|HUDVL | 87 | 0.709 | 0.018 | 0.612 | -5.3 |
| CAPITL|NORTH | 207 | 0.193 | 0.032 | 0.356 | +5.1 |
| CENTRL|MHKVL | 155 | 0.470 | 0.024 | 0.593 | +5.0 |

Worst 5 pairs under exp_sharez (chi2/dof 4.79):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| HUDVL|MHKVL | 253 | 0.499 | 0.020 | 0.395 | -5.2 |
| MHKVL|WEST | 321 | 0.159 | 0.024 | 0.268 | +4.7 |
| GENESE|MHKVL | 228 | 0.287 | 0.025 | 0.398 | +4.5 |
| DUNWOD|HUDVL | 87 | 0.709 | 0.018 | 0.646 | -3.4 |
| CENTRL|MHKVL | 155 | 0.470 | 0.024 | 0.550 | +3.3 |

Worst 5 pairs under matern52_sharez (chi2/dof 5.52):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| HUDVL|MHKVL | 253 | 0.499 | 0.020 | 0.391 | -5.3 |
| GENESE|MHKVL | 228 | 0.287 | 0.025 | 0.413 | +5.1 |
| MHKVL|WEST | 321 | 0.159 | 0.024 | 0.261 | +4.4 |
| CAPITL|WEST | 409 | 0.249 | 0.025 | 0.159 | -3.6 |
| HUDVL|NYC | 105 | 0.569 | 0.017 | 0.626 | +3.5 |

Worst 5 pairs under ns_exp_mhkvl (chi2/dof 7.99):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| MHKVL|NORTH | 195 | 0.127 | 0.033 | 0.355 | +6.8 |
| HUDVL|MHKVL | 253 | 0.499 | 0.020 | 0.376 | -6.1 |
| MHKVL|WEST | 321 | 0.159 | 0.024 | 0.297 | +5.9 |
| LONGIL|NYC | 61 | 0.704 | 0.018 | 0.799 | +5.3 |
| CAPITL|GENESE | 312 | 0.341 | 0.020 | 0.245 | -4.8 |

Worst 5 pairs under ns_exp_mhkvl_k (chi2/dof 7.84):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| MHKVL|NORTH | 195 | 0.127 | 0.033 | 0.355 | +6.8 |
| HUDVL|MHKVL | 253 | 0.499 | 0.020 | 0.376 | -6.1 |
| MHKVL|WEST | 321 | 0.159 | 0.024 | 0.298 | +5.9 |
| LONGIL|NYC | 61 | 0.704 | 0.018 | 0.799 | +5.3 |
| CAPITL|GENESE | 312 | 0.341 | 0.020 | 0.245 | -4.8 |

## Chosen variant exp_size

Bus correlation matrix: k = 1446, min eigenvalue 0.257, build 0.02 s, Cholesky 0.01 s.
kappa = 334.5 MW, jackknife se 1.3e+02 MW.
The sd fraction (zone sd / zone load) is measured against the mean ISO zone load in the cell and applied to the case zone load L_A, so zone sd in MW scales with the case load, not the ISO load.
Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 0.000626 / 0.00307 / 0.00889 / 0.0238 / 0.737.
a_i quantiles (0, 50, 100%): 0.0527 / 0.155 / 0.87.

| zone | buses | load MW | sd / load | s_z | smooth share of zone variance |
|---|---|---|---|---|---|
| CAPITL | 231 | 2036 | 0.0492 | 0.0505 | 0.826 |
| CENTRL | 227 | 2533 | 0.0407 | 0.0429 | 0.853 |
| DUNWOD | 3 | 1305 | 0.0613 | 0.0548 | 0.795 |
| GENESE | 90 | 1728 | 0.0503 | 0.0493 | 0.814 |
| HUDVL | 112 | 2030 | 0.0604 | 0.0612 | 0.830 |
| LONGIL | 150 | 4996 | 0.0639 | 0.0666 | 0.927 |
| MHKVL | 244 | 1234 | 0.0505 | 0.0538 | 0.693 |
| MILLWD | 5 | 593 | 0.0826 | 0.0670 | 0.629 |
| NORTH | 14 | 560 | 0.0318 | 0.0257 | 0.610 |
| NYC | 23 | 10415 | 0.0401 | 0.0402 | 0.968 |
| WEST | 347 | 2370 | 0.0441 | 0.0455 | 0.850 |

| pair | km (load-weighted mean bus distance) | observed | se_year | se_cell | implied | z |
|---|---|---|---|---|---|---|
| DUNWOD|NYC | 21 | 0.761 | 0.013 | 0.013 | 0.815 | +4.3 |
| DUNWOD|MILLWD | 38 | 0.683 | 0.020 | 0.016 | 0.609 | -3.7 |
| HUDVL|MILLWD | 58 | 0.706 | 0.019 | 0.015 | 0.639 | -3.5 |
| MILLWD|NYC | 59 | 0.581 | 0.016 | 0.019 | 0.623 | +2.6 |
| DUNWOD|LONGIL | 59 | 0.696 | 0.020 | 0.015 | 0.717 | +1.0 |
| LONGIL|NYC | 61 | 0.704 | 0.018 | 0.014 | 0.799 | +5.3 |
| LONGIL|MILLWD | 75 | 0.588 | 0.021 | 0.018 | 0.603 | +0.7 |
| DUNWOD|HUDVL | 87 | 0.709 | 0.018 | 0.015 | 0.618 | -4.9 |
| HUDVL|NYC | 105 | 0.569 | 0.017 | 0.018 | 0.638 | +4.2 |
| GENESE|WEST | 109 | 0.610 | 0.028 | 0.017 | 0.624 | +0.5 |
| CENTRL|GENESE | 119 | 0.626 | 0.017 | 0.017 | 0.609 | -1.0 |
| HUDVL|LONGIL | 126 | 0.560 | 0.023 | 0.020 | 0.606 | +2.0 |
| CAPITL|HUDVL | 142 | 0.589 | 0.021 | 0.019 | 0.566 | -1.1 |
| CENTRL|MHKVL | 155 | 0.470 | 0.024 | 0.021 | 0.584 | +4.7 |
| CAPITL|MHKVL | 175 | 0.549 | 0.021 | 0.018 | 0.511 | -1.8 |
| CAPITL|MILLWD | 184 | 0.408 | 0.028 | 0.022 | 0.371 | -1.3 |
| MHKVL|NORTH | 195 | 0.127 | 0.033 | 0.024 | 0.373 | +7.4 |
| CAPITL|NORTH | 207 | 0.193 | 0.032 | 0.023 | 0.334 | +4.4 |
| CENTRL|WEST | 210 | 0.467 | 0.023 | 0.022 | 0.426 | -1.8 |
| CAPITL|CENTRL | 214 | 0.476 | 0.021 | 0.022 | 0.417 | -2.9 |
| CAPITL|DUNWOD | 220 | 0.389 | 0.024 | 0.023 | 0.347 | -1.7 |
| GENESE|MHKVL | 228 | 0.287 | 0.025 | 0.024 | 0.383 | +3.9 |
| CAPITL|NYC | 240 | 0.304 | 0.027 | 0.024 | 0.355 | +1.9 |
| CENTRL|HUDVL | 241 | 0.363 | 0.032 | 0.024 | 0.366 | +0.1 |
| CAPITL|LONGIL | 241 | 0.289 | 0.034 | 0.024 | 0.367 | +2.3 |
| HUDVL|MHKVL | 253 | 0.499 | 0.020 | 0.019 | 0.377 | -6.0 |
| CENTRL|MILLWD | 284 | 0.251 | 0.029 | 0.024 | 0.239 | -0.4 |
| MHKVL|MILLWD | 300 | 0.342 | 0.027 | 0.022 | 0.242 | -3.7 |
| CENTRL|NORTH | 304 | 0.184 | 0.028 | 0.022 | 0.219 | +1.2 |
| CENTRL|DUNWOD | 306 | 0.250 | 0.033 | 0.024 | 0.239 | -0.3 |
| CAPITL|GENESE | 312 | 0.341 | 0.020 | 0.024 | 0.248 | -4.6 |
| CENTRL|NYC | 318 | 0.220 | 0.031 | 0.025 | 0.254 | +1.1 |
| MHKVL|WEST | 321 | 0.159 | 0.024 | 0.027 | 0.264 | +4.5 |
| GENESE|HUDVL | 331 | 0.261 | 0.026 | 0.025 | 0.225 | -1.3 |
| DUNWOD|MHKVL | 331 | 0.344 | 0.027 | 0.022 | 0.234 | -4.1 |
| HUDVL|NORTH | 345 | 0.077 | 0.033 | 0.024 | 0.175 | +3.0 |
| MHKVL|NYC | 348 | 0.256 | 0.025 | 0.023 | 0.243 | -0.5 |
| CENTRL|LONGIL | 355 | 0.187 | 0.034 | 0.024 | 0.224 | +1.1 |
| LONGIL|MHKVL | 367 | 0.292 | 0.033 | 0.022 | 0.229 | -1.9 |
| GENESE|MILLWD | 372 | 0.169 | 0.026 | 0.024 | 0.148 | -0.8 |
| GENESE|NORTH | 380 | 0.175 | 0.027 | 0.024 | 0.143 | -1.2 |
| MILLWD|NORTH | 387 | 0.093 | 0.038 | 0.023 | 0.114 | +0.6 |
| DUNWOD|GENESE | 389 | 0.173 | 0.032 | 0.025 | 0.152 | -0.7 |
| GENESE|NYC | 398 | 0.126 | 0.035 | 0.025 | 0.163 | +1.1 |
| CAPITL|WEST | 409 | 0.249 | 0.025 | 0.025 | 0.169 | -3.2 |
| HUDVL|WEST | 413 | 0.162 | 0.029 | 0.026 | 0.163 | +0.1 |
| DUNWOD|NORTH | 424 | 0.055 | 0.037 | 0.024 | 0.106 | +1.4 |
| LONGIL|NORTH | 439 | 0.064 | 0.039 | 0.023 | 0.116 | +1.3 |
| GENESE|LONGIL | 441 | 0.110 | 0.038 | 0.025 | 0.140 | +0.8 |
| NORTH|NYC | 444 | 0.051 | 0.033 | 0.023 | 0.109 | +1.7 |
| MILLWD|WEST | 450 | 0.122 | 0.033 | 0.024 | 0.110 | -0.4 |
| DUNWOD|WEST | 461 | 0.109 | 0.036 | 0.026 | 0.115 | +0.2 |
| NYC|WEST | 467 | 0.084 | 0.037 | 0.027 | 0.126 | +1.1 |
| NORTH|WEST | 475 | 0.176 | 0.038 | 0.023 | 0.098 | -2.1 |
| LONGIL|WEST | 516 | 0.054 | 0.036 | 0.027 | 0.105 | +1.4 |
