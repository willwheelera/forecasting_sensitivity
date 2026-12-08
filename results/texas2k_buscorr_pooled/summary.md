# Bus-level error correlation, texas2k (ercot targets, pooled)

**Chosen model: ns_exp_size** (9 parameters, Paciorek-Schervish nonstationary exponential when ns_exp). per-zone ell (km): COAST 255.8, EAST 649.7, FWEST 38.04, NCENT 303.8, NORTH 105.9, SCENT 1072, SOUTH 373.6, WEST 216.2; kappa 3121 MW. Min eigenvalue of bus R 0.871; median off-diagonal bus rho 0.00379.
A very large ell (e.g. NY MHKVL) or an ell at the 1 km floor (e.g. TX FWEST) is not a physical length scale: through the PS prefactor (2 l_i l_j / (l_i^2 + l_j^2))^(3/2) it acts as a decoupling factor that lowers that zone's correlation with the others.
Selection rule: on leave-one-year-out (LOYO) loss among the contenders (exp_size, exp_share, exp_sharez, matern52_sharez, ns_exp_size), the fewest-parameter variant within one paired se (over years) of the lowest LOYO loss; ties in parameter count go to the lower loss. LOZO is not used (few zones, noisy). LOYO: exp_size 3.34, exp_share 3.33, exp_sharez 2.55, matern52_sharez 2.36, ns_exp_size 2.36.

Targets: ercot_params, pooled: per year the equal-weight mean of rho over the 4 seasons x 6 hour blocks (each cell de-trended and standardised by its own bias and scale; block 'all' excluded), then mean over years; 28 (year, pair) rows dropped for missing cells, raw ISO day-ahead forecast errors; 28 zone pairs, 8 years. Weights 1/se_year^2.
Buses: 1165 loaded (Pd > 0), total 85759 MW, 8 zones.

Model: sd_i = s_z L_i sqrt(1 + kappa/L_i) MW; rho_ij = (w + (1 - w) r(d_ij/ell)) a_i a_j, a_i^2 = 1/(1 + kappa/L_i); d chordal km. Parameters at fixed zone sd (s_z set from the observed sd fraction).

## Variants

| variant | shape | params (se_ls, se_jk) | chi2 / dof | rms resid | rms se_year | CV loss (se) | fit s |
|---|---|---|---|---|---|---|---|
| exp | exponential | ell 101.7 (11, 65) | 1371.7 / 27 | 0.141 | 0.023 | 87.42 (29.58 vs chosen) | 0.6 |
| exp_size | exponential | ell 315.6 (55, 1.3e+02); kappa 6148 (1.8e+03, 4.5e+03) | 367.7 / 26 | 0.079 | 0.023 | 20.65 (2.68 vs chosen) | 1.1 |
| matern32_size | matern32 | ell 318.1 (47, 1.3e+02); kappa 8751 (2.4e+03, 6.3e+03) | 404.3 / 26 | 0.081 | 0.023 | 22.58 (3.00 vs chosen) | 1.9 |
| exp_size_floor | exponential | ell 208.7 (75, 92); kappa 4804 (1.9e+03, 3.8e+03); w 0.09954 (0.061, 0.11) | 352.3 / 25 | 0.079 | 0.023 | 19.97 (2.48 vs chosen) | 1.3 |
| ns_exp_size (chosen) | ns_exp | kappa 3121 (1e+03, 1.4e+03) | 127.2 / 19 | 0.050 | 0.023 | 16.31 (0.00 vs chosen) | 16.8 |

CV loss: leave-one-zone-out mean squared standardised error of the dropped zone's pairs, averaged over zones; se of the paired difference to the chosen variant over zones. Chosen by the LOYO rule stated at the top (not by this LOZO loss). kappa = 0 (variant exp) is not eligible: 19 bus pairs share coordinates, so R = C would be singular. Parameters at a bound of the fit are marked 'at bound' and given no se.

## Leave-out schemes

| variant | n params | chi2/dof | LOZO (8 folds; se of diff vs exp_size, lower bound) | LOYO (8 folds; se of diff vs exp_size) | LOPO (28 folds; se of diff vs exp_size, lower bound) | LOCO (24 folds; se of diff vs exp_size, lower bound) | CV s |
|---|---|---|---|---|---|---|---|
| exp | 1 | 50.80 | 87.42 (28.03) | - | - | - | 1 |
| exp_size | 2 | 14.14 | 20.65 (0.00) | 3.34 (0.00) | 17.85 (0.00) | 6.53 (0.00) | 4 |
| matern32_size | 2 | 15.55 | 22.58 (1.51) | - | - | - | 1 |
| exp_size_floor | 3 | 14.09 | 19.97 (0.70) | - | - | - | 1 |
| gauss_size | 2 | 17.74 | 24.95 (3.72) | - | - | - | 1 |
| matern52_size | 2 | 16.23 | 23.43 (2.20) | - | - | - | 1 |
| cauchy_size | 3 | 14.10 | 19.89 (0.83) | - | - | - | 3 |
| exp2_size | 4 | 11.96 | 19.76 (2.06) | - | - | - | 5 |
| exp_gauss_size | 4 | 12.10 | 18.94 (2.01) | - | - | - | 9 |
| ns_exp_size | 9 | 6.69 | 16.31 (2.68) | 2.36 (0.22) | 12.43 (3.07) | 4.18 (0.26) | 69 |
| exp_share | 3 | 14.21 | 20.71 (0.72) | 3.33 (0.06) | 17.66 (0.83) | 6.72 (0.08) | 6 |
| exp_sharez | 9 | 7.69 | 17.55 (4.00) | 2.55 (0.23) | 12.98 (3.81) | 4.73 (0.29) | 8 |
| matern52_sharez | 9 | 6.10 | 16.48 (3.35) | 2.36 (0.21) | 9.91 (3.85) | 4.35 (0.27) | 12 |

Loss per fold: mean squared standardised prediction error of the held-out pairs; table entries are the mean over folds and, in brackets, the se over folds of the paired difference to exp_size (not a ratio). For LOPO and LOCO the folds are not independent (pairs share zones; neighbouring season x block cells are correlated), so that se is a lower bound. LOZO: leave one zone out (all its pairs), standardised by se_year; its paired se is also a lower bound (folds share pairs). LOYO: leave one year out; fit the mean of the other years (se = their sd / sqrt(n - 1)), predict the held-out year's rho, standardised by the single-year sd of the other years. With n normal years and no year effect the expected LOYO loss is (n - 2)/(n - 4) if the prediction is the true mean and (1 + 1/(n - 1)) (n - 2)/(n - 4) if it is the mean of the other years (saturated); an exact model with few parameters lies between (n = 8: 1.50 to 1.71). LOPO: leave one pair out, standardised by se_year; pairs share zones, so the held-out pair's zones stay in the fit and LOPO is optimistic. LOCO (pooled target only): leave one season x block cell out, fit the pooled mean of the other 23 cells, predict the held-out cell's year-mean rho standardised by its se_year; this tests whether one time-invariant bus model fits every season and hour block, so the loss includes real time variation of rho, not only sampling error. Every refit starts from the full-data fit and is uncapped (max_nfev not set). exp_sharez, matern52_sharez hold kappa fixed, in each fold at the exp_size kappa refitted on that same fold (in the full fit at the full exp_size kappa). LOYO/LOPO/LOCO run for exp_size, exp_share, exp_sharez, matern52_sharez, ns_exp_size only ('-' elsewhere). CV s: seconds for all schemes of the variant.

## Pooled against summer 16-19 targets

Observed rho of raw ISO day-ahead forecast errors per zone pair: pooled over the 24 season x hour-block cells (equal weight) and the summer 16-19 cell (each the mean over years), and the range of the 24 cell means over years (lowest and highest cell).

| pair | pooled (se_year) | summer 16-19 | min cell mean (cell) | max cell mean (cell) |
|---|---|---|---|---|
| FWEST|WEST | -0.045 (0.032) | -0.023 | -0.182 (autumn 4-7) | 0.030 (summer 20-23) |
| COAST|WEST | 0.020 (0.029) | 0.058 | -0.052 (autumn 4-7) | 0.083 (spring 4-7) |
| NORTH|SOUTH | 0.034 (0.019) | -0.139 | -0.128 (summer 16-19) | 0.137 (winter 12-15) |
| FWEST|SCENT | 0.037 (0.034) | -0.027 | -0.076 (summer 20-23) | 0.148 (spring 4-7) |
| EAST|FWEST | 0.038 (0.024) | 0.008 | -0.052 (summer 20-23) | 0.101 (summer 12-15) |
| COAST|NORTH | 0.039 (0.014) | -0.038 | -0.051 (summer 16-19) | 0.141 (winter 8-11) |
| FWEST|SOUTH | 0.066 (0.022) | 0.054 | -0.046 (autumn 20-23) | 0.165 (spring 8-11) |
| COAST|FWEST | 0.067 (0.032) | 0.003 | -0.016 (autumn 4-7) | 0.181 (spring 8-11) |
| FWEST|NORTH | 0.084 (0.035) | 0.095 | 0.010 (spring 0-3) | 0.162 (winter 16-19) |
| SOUTH|WEST | 0.086 (0.016) | 0.090 | 0.015 (spring 0-3) | 0.154 (winter 8-11) |
| FWEST|NCENT | 0.087 (0.023) | 0.086 | 0.023 (summer 20-23) | 0.175 (winter 4-7) |
| NORTH|SCENT | 0.098 (0.015) | -0.028 | -0.061 (summer 20-23) | 0.199 (winter 16-19) |
| NORTH|WEST | 0.123 (0.026) | 0.112 | 0.005 (spring 8-11) | 0.234 (winter 20-23) |
| NCENT|SOUTH | 0.147 (0.016) | 0.020 | 0.020 (summer 16-19) | 0.257 (autumn 8-11) |
| EAST|WEST | 0.152 (0.014) | 0.145 | 0.011 (autumn 0-3) | 0.257 (winter 12-15) |
| EAST|SOUTH | 0.170 (0.013) | 0.055 | 0.055 (summer 16-19) | 0.248 (winter 8-11) |
| EAST|NORTH | 0.180 (0.029) | 0.142 | 0.072 (spring 4-7) | 0.275 (winter 20-23) |
| SCENT|WEST | 0.193 (0.006) | 0.193 | 0.084 (spring 0-3) | 0.289 (winter 16-19) |
| COAST|NCENT | 0.198 (0.022) | 0.072 | 0.041 (summer 16-19) | 0.329 (spring 4-7) |
| NCENT|WEST | 0.221 (0.017) | 0.264 | 0.127 (spring 0-3) | 0.339 (winter 12-15) |
| COAST|EAST | 0.269 (0.027) | 0.244 | 0.227 (spring 8-11) | 0.329 (spring 0-3) |
| NCENT|NORTH | 0.294 (0.030) | 0.337 | 0.131 (autumn 0-3) | 0.414 (winter 20-23) |
| SCENT|SOUTH | 0.321 (0.026) | 0.256 | 0.144 (autumn 0-3) | 0.392 (spring 8-11) |
| COAST|SOUTH | 0.328 (0.017) | 0.220 | 0.140 (autumn 4-7) | 0.480 (winter 0-3) |
| COAST|SCENT | 0.334 (0.017) | 0.255 | 0.210 (autumn 16-19) | 0.459 (spring 4-7) |
| EAST|SCENT | 0.336 (0.021) | 0.233 | 0.211 (summer 16-19) | 0.441 (winter 12-15) |
| NCENT|SCENT | 0.347 (0.027) | 0.181 | 0.177 (summer 16-19) | 0.465 (winter 20-23) |
| EAST|NCENT | 0.413 (0.023) | 0.397 | 0.282 (autumn 0-3) | 0.550 (winter 16-19) |

## Richer correlation models (comparison only)

| variant | shape | n params | params | chi2 / dof | chi2/dof | rms resid | CV loss (se vs chosen) | min eig R | jac cond | fit s |
|---|---|---|---|---|---|---|---|---|---|---|
| exp | exponential | 1 | ell 101.7 | 1371.7 / 27 | 50.80 | 0.141 | 87.42 (29.58) | 0 (near-singular) | 1 | 0.6 |
| exp_size | exponential | 2 | ell 315.6; kappa 6148 | 367.7 / 26 | 14.14 | 0.079 | 20.65 (2.68) | 0.929 | 5.1 | 1.1 |
| matern32_size | matern32 | 2 | ell 318.1; kappa 8751 | 404.3 / 26 | 15.55 | 0.081 | 22.58 (3.00) | 0.947 | 4.9 | 1.9 |
| exp_size_floor | exponential | 3 | ell 208.7; kappa 4804; w 0.09954 | 352.3 / 25 | 14.09 | 0.079 | 19.97 (2.48) | 0.912 | 21 | 1.3 |
| gauss_size | gaussian | 2 | ell 449.9; kappa 1.18e+04 | 461.4 / 26 | 17.74 | 0.085 | 24.95 (4.24) | 0.96 | 4.2 | 2.2 |
| matern52_size | matern52 | 2 | ell 317.1; kappa 9682 | 422.1 / 26 | 16.23 | 0.082 | 23.43 (3.32) | 0.952 | 4.7 | 2.8 |
| cauchy_size | cauchy | 3 | ell 122.6; beta 0.5485; kappa 5367 | 352.5 / 25 | 14.10 | 0.080 | 19.89 (2.41) | 0.917 | 16 | 14.7 |
| exp2_size | exp2 | 4 | ell 1.938; ell2 384.7; p 0.9852; kappa 0.001 (at bound) | 298.9 / 25 | 11.96 | 0.070 | 19.76 (3.23) | 6.34e-06 (near-singular) | 6.1e+02 | 17.7 |
| exp_gauss_size | exp_gauss | 4 | ell 385.6; ell2 3.026; p 0.01463; kappa 0.001 (at bound) | 302.5 / 25 | 12.10 | 0.070 | 18.94 (2.50) | 6.34e-06 (near-singular) | 5.5e+02 | 64.6 |
| ns_exp_size | ns_exp | 9 | kappa 3121; ell_z 38 to 1.07e+03 (median 280; 0 at bound) | 127.2 / 19 | 6.69 | 0.050 | 16.31 (0.00) | 0.871 | 13 | 16.8 |
| exp_share | exponential | 3 | ell 365.2; kappa 4429; share 0.7639 | 355.2 / 25 | 14.21 | 0.080 | 20.71 (2.69) | 0.904 | 12 | 3.9 |
| exp_sharez | exponential | 9 | ell 564.1; share_z 0.0698 to 1 (median 0.656; 2 at bound) | 161.6 / 21 | 7.69 | 0.053 | 17.55 (3.50) | 0.928 | 3.7 | 0.6 |
| matern52_sharez | matern52 | 9 | ell 454.8; share_z 0.0661 to 1 (median 0.589; 2 at bound) | 128.0 / 21 | 6.10 | 0.048 | 16.48 (3.15) | 0.926 | 3.5 | 1.0 |

Shapes: cauchy r = (1 + (d/ell)^2)^-beta; exp2 r = p e^(-d/ell) + (1 - p) e^(-d/ell2); exp_gauss r = p e^(-d/ell) + (1 - p) e^(-(d/ell2)^2); ns_exp the Paciorek-Schervish nonstationary exponential (2 l_i l_j / (l_i^2 + l_j^2))^(3/2) exp(-sqrt(2) d / sqrt(l_i^2 + l_j^2)), bus length scale l_i = exp(sum_A M_iA log ell_A), M inverse-squared-distance weights from bus i to the load-weighted zone centroids (chordal km, floored at 1 km). ns_exp_size: per-zone ell, common kappa. No regularisation. Per-zone ell and kappa (ns_exp_sizez) was unidentified (NY chi2/dof 0.28 with jac cond 6.6e7, TX jac cond 2.2e8), so it is not run by default. Per-zone fits start from the exp_size fit plus 2 jitters (log values + 0.5 N(0,1), seed 20261125). In leave-one-zone-out the dropped zone's per-zone parameters are tied to the geometric mean of the other zones'. min eig R: bus correlation matrix of each variant; jac cond: ratio of largest to smallest singular value of the interior Jacobian (large = weakly identified combinations); above 1e+06 no least-squares se is reported. A parameter within 0.001 (fitted scale, log for scales and kappa) of a bound, or active in the solver, is at bound: no se, not counted in dof. Variants with min eig R below 0.001 are flagged (near-singular R: co-located buses with kappa near 0).

| zone | ns_exp_size ell |
|---|---|
| COAST | 255.8 |
| EAST | 649.7 |
| FWEST | 38.04 |
| NCENT | 303.8 |
| NORTH | 105.9 |
| SCENT | 1072 |
| SOUTH | 373.6 |
| WEST | 216.2 |

Zone shared fraction (exp_share: one beta; exp_sharez, matern52_sharez: beta per zone). Smooth bus error sqrt(beta_z) u_i + sqrt(1 - beta_z) v_i with u one network field and v a field of the same shape independent between zones, so C_ij = r(d_ij/ell) within a zone and sqrt(beta_A beta_B) r(d_ij/ell) across zones; kappa is fixed at the exp_size fit (exp_sharez: 6148 MW, matern52_sharez: 6148 MW), not fitted: kappa and per-zone beta are confounded (the zone correlation depends on sqrt(beta_A) (1 + kappa L_A / Q_AA)^(-1/2)), so only the beta <= 1 bound would pin kappa; exp_share (one beta) is fitted jointly with kappa. Zone sums: G_AB = sqrt(beta_A beta_B) Q_AB (A != B), G_AA = Q_AA + kappa L_A (Q = W^T r W, built once per ell). beta in [0, 1], fitted on the bounded linear scale. Unlike exp_size_floor (a constant field added to every bus pair), beta lowers cross-zone correlation only. In leave-one-zone-out the dropped zone's beta is tied to the arithmetic mean of the other zones' (kappa stays at the full-data exp_size value). Per-zone beta, value (least-squares se):

| zone | exp_sharez beta | matern52_sharez beta |
|---|---|---|
| COAST | 0.514 (0.12) | 0.434 (0.083) |
| EAST | 1 (at bound) | 1 (at bound) |
| FWEST | 0.0698 (0.078) | 0.0661 (0.068) |
| NCENT | 0.732 (0.16) | 0.665 (0.12) |
| NORTH | 0.397 (0.18) | 0.39 (0.15) |
| SCENT | 0.804 (0.15) | 0.675 (0.11) |
| SOUTH | 1 (at bound) | 1 (at bound) |
| WEST | 0.58 (0.13) | 0.513 (0.098) |

Worst 5 pairs under ns_exp_size (chosen) (chi2/dof 6.69):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| COAST|SOUTH | 420 | 0.328 | 0.017 | 0.245 | -5.0 |
| COAST|NCENT | 365 | 0.198 | 0.022 | 0.294 | +4.4 |
| FWEST|WEST | 246 | -0.045 | 0.032 | 0.075 | +3.7 |
| COAST|WEST | 488 | 0.020 | 0.029 | 0.107 | +3.0 |
| COAST|NORTH | 510 | 0.039 | 0.014 | 0.076 | +2.6 |

Worst 5 pairs under exp_sharez (chi2/dof 7.69):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| COAST|SOUTH | 420 | 0.328 | 0.017 | 0.240 | -5.3 |
| COAST|NCENT | 365 | 0.198 | 0.022 | 0.282 | +3.9 |
| COAST|NORTH | 510 | 0.039 | 0.014 | 0.089 | +3.5 |
| EAST|SCENT | 327 | 0.336 | 0.021 | 0.267 | -3.3 |
| EAST|NCENT | 205 | 0.413 | 0.023 | 0.337 | -3.3 |

Worst 5 pairs under matern52_sharez (chi2/dof 6.10):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| COAST|SOUTH | 420 | 0.328 | 0.017 | 0.247 | -4.9 |
| COAST|NCENT | 365 | 0.198 | 0.022 | 0.283 | +4.0 |
| COAST|NORTH | 510 | 0.039 | 0.014 | 0.088 | +3.5 |
| FWEST|WEST | 246 | -0.045 | 0.032 | 0.055 | +3.1 |
| COAST|WEST | 488 | 0.020 | 0.029 | 0.106 | +3.0 |

## Chosen variant ns_exp_size

Bus correlation matrix: k = 1165, min eigenvalue 0.871, build 0.02 s, Cholesky 0.01 s.
kappa = 3121 MW, jackknife se 1.4e+03 MW.
The sd fraction (zone sd / zone load) is measured against the mean ISO zone load in the cell and applied to the case zone load L_A, so zone sd in MW scales with the case load, not the ISO load.
Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 2.58e-07 / 0.000363 / 0.00379 / 0.0148 / 0.127.
a_i quantiles (0, 50, 100%): 0.00506 / 0.132 / 0.371.

| zone | buses | load MW | sd / load | s_z | smooth share of zone variance |
|---|---|---|---|---|---|
| COAST | 217 | 22874 | 0.0447 | 0.0454 | 0.859 |
| EAST | 92 | 2965 | 0.0677 | 0.0508 | 0.407 |
| FWEST | 76 | 6495 | 0.0401 | 0.0461 | 0.364 |
| NCENT | 341 | 27546 | 0.0515 | 0.0547 | 0.872 |
| NORTH | 72 | 2150 | 0.0847 | 0.0614 | 0.237 |
| SCENT | 196 | 15181 | 0.0508 | 0.0492 | 0.807 |
| SOUTH | 110 | 6420 | 0.0479 | 0.0440 | 0.590 |
| WEST | 61 | 2128 | 0.0836 | 0.0605 | 0.231 |

| pair | km (load-weighted mean bus distance) | observed | se_year | se_cell | implied | z |
|---|---|---|---|---|---|---|
| NCENT|NORTH | 188 | 0.294 | 0.030 | 0.008 | 0.310 | +0.5 |
| EAST|NCENT | 205 | 0.413 | 0.023 | 0.008 | 0.401 | -0.5 |
| COAST|EAST | 236 | 0.269 | 0.027 | 0.009 | 0.338 | +2.5 |
| FWEST|WEST | 246 | -0.045 | 0.032 | 0.008 | 0.075 | +3.7 |
| COAST|SCENT | 264 | 0.334 | 0.017 | 0.008 | 0.314 | -1.1 |
| SCENT|WEST | 276 | 0.193 | 0.006 | 0.008 | 0.197 | +0.6 |
| EAST|NORTH | 323 | 0.180 | 0.029 | 0.008 | 0.130 | -1.7 |
| EAST|SCENT | 327 | 0.336 | 0.021 | 0.008 | 0.351 | +0.7 |
| NCENT|SCENT | 333 | 0.347 | 0.027 | 0.008 | 0.324 | -0.9 |
| SCENT|SOUTH | 341 | 0.321 | 0.026 | 0.008 | 0.358 | +1.4 |
| NCENT|WEST | 350 | 0.221 | 0.017 | 0.008 | 0.192 | -1.7 |
| COAST|NCENT | 365 | 0.198 | 0.022 | 0.009 | 0.294 | +4.4 |
| NORTH|WEST | 399 | 0.123 | 0.026 | 0.008 | 0.076 | -1.8 |
| COAST|SOUTH | 420 | 0.328 | 0.017 | 0.008 | 0.245 | -5.0 |
| FWEST|SCENT | 454 | 0.037 | 0.034 | 0.008 | 0.027 | -0.3 |
| EAST|WEST | 454 | 0.152 | 0.014 | 0.008 | 0.115 | -2.6 |
| NORTH|SCENT | 463 | 0.098 | 0.015 | 0.008 | 0.090 | -0.5 |
| FWEST|NORTH | 468 | 0.084 | 0.035 | 0.008 | 0.014 | -2.0 |
| FWEST|NCENT | 479 | 0.087 | 0.023 | 0.008 | 0.030 | -2.5 |
| COAST|WEST | 488 | 0.020 | 0.029 | 0.008 | 0.107 | +3.0 |
| COAST|NORTH | 510 | 0.039 | 0.014 | 0.008 | 0.076 | +2.6 |
| SOUTH|WEST | 528 | 0.086 | 0.016 | 0.008 | 0.120 | +2.1 |
| EAST|SOUTH | 598 | 0.170 | 0.013 | 0.008 | 0.165 | -0.3 |
| EAST|FWEST | 618 | 0.038 | 0.024 | 0.008 | 0.015 | -1.0 |
| NCENT|SOUTH | 653 | 0.147 | 0.016 | 0.008 | 0.143 | -0.3 |
| COAST|FWEST | 680 | 0.067 | 0.032 | 0.008 | 0.010 | -1.8 |
| FWEST|SOUTH | 689 | 0.066 | 0.022 | 0.008 | 0.014 | -2.4 |
| NORTH|SOUTH | 782 | 0.034 | 0.019 | 0.008 | 0.034 | -0.0 |
