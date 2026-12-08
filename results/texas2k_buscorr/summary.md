# Bus-level error correlation, texas2k (ercot targets, summer1619)

Targets: ercot_params, season summer, block 16-19, raw ISO day-ahead forecast errors; 28 zone pairs, 9 years. Weights 1/se_year^2.
Buses: 1165 loaded (Pd > 0), total 85759 MW, 8 zones.

Model: sd_i = s_z L_i sqrt(1 + kappa/L_i) MW; rho_ij = (w + (1 - w) r(d_ij/ell)) a_i a_j, a_i^2 = 1/(1 + kappa/L_i); d chordal km. Parameters at fixed zone sd (s_z set from the observed sd fraction).

## Variants

| variant | shape | params (se_ls, se_jk) | chi2 / dof | rms resid | rms se_year | CV loss (se) | fit s |
|---|---|---|---|---|---|---|---|
| exp | exponential | ell 97.77 (13, 37) | 346.7 / 27 | 0.107 | 0.043 | 15.49 (2.13 vs chosen) | 0.6 |
| exp_size (chosen) | exponential | ell 180.8 (42, 55); kappa 3380 (2.3e+03, 4.2e+03) | 212.9 / 26 | 0.078 | 0.043 | 10.02 (0.00 vs chosen) | 1.6 |
| matern32_size | matern32 | ell 199.9 (38, 60); kappa 5243 (3.2e+03, 6.1e+03) | 207.4 / 26 | 0.078 | 0.043 | 9.86 (0.30 vs chosen) | 2.0 |
| exp_size_floor | exponential | ell 180.8 (42, 55); kappa 3380 (2.3e+03, 4.2e+03); w 1.96e-25 (at bound) | 212.9 / 26 | 0.078 | 0.043 | 10.02 (0.00 vs chosen) | 1.9 |

CV loss: leave-one-zone-out mean squared standardised error of the dropped zone's pairs, averaged over zones; se of the paired difference to the chosen variant over zones. Chosen: fewest parameters within one paired se of the lowest among variants with kappa > 0; at equal parameter count the exponential shape is preferred (for comparability with the case118 exponential model), not the lower CV loss. kappa = 0 (variant exp) is not eligible: 19 bus pairs share coordinates, so R = C would be singular. Parameters at a bound of the fit are marked 'at bound' and given no se.

## Leave-out schemes

| variant | n params | chi2/dof | LOZO (8 folds; se of diff vs exp_size) | LOYO (9 folds; se of diff vs exp_size) | LOPO (28 folds; se of diff vs exp_size, lower bound) | CV s |
|---|---|---|---|---|---|---|
| exp | 1 | 12.84 | 15.49 (2.13) | - | - | 1 |
| exp_size | 2 | 8.19 | 10.02 (0.00) | 2.11 (0.00) | 10.45 (0.00) | 5 |
| matern32_size | 2 | 7.98 | 9.86 (0.30) | - | - | 2 |
| exp_size_floor | 3 | 8.19 | 10.02 (0.00) | - | - | 1 |
| gauss_size | 2 | 7.98 | 10.19 (0.77) | - | - | 1 |
| matern52_size | 2 | 7.95 | 9.90 (0.44) | - | - | 2 |
| cauchy_size | 3 | 8.28 | 10.60 (0.62) | - | - | 5 |
| exp2_size | 4 | 7.69 | 10.15 (0.52) | - | - | 5 |
| exp_gauss_size | 4 | 7.31 | 10.29 (0.56) | - | - | 5 |
| ns_exp_size | 9 | 5.24 | 11.87 (1.10) | 1.78 (0.09) | 8.67 (2.81) | 81 |
| exp_share | 3 | 8.19 | 10.17 (0.13) | 2.11 (0.00) | 10.47 (0.02) | 6 |
| exp_sharez | 9 | 6.22 | 11.14 (1.62) | 1.89 (0.10) | 9.61 (3.28) | 7 |
| matern52_sharez | 9 | 4.97 | 9.89 (1.21) | 1.79 (0.09) | 8.82 (2.39) | 11 |

Loss per fold: mean squared standardised prediction error of the held-out pairs; table entries are the mean over folds and, in brackets, the se over folds of the paired difference to exp_size (not a ratio). For LOPO and LOCO the folds are not independent (pairs share zones; neighbouring season x block cells are correlated), so that se is a lower bound. LOZO: leave one zone out (all its pairs), standardised by se_year. LOYO: leave one year out; fit the mean of the other years (se = their sd / sqrt(n - 1)), predict the held-out year's rho, standardised by the single-year sd of the other years. With n normal years and no year effect the expected LOYO loss is (n - 2)/(n - 4) if the prediction is the true mean and (1 + 1/(n - 1)) (n - 2)/(n - 4) if it is the mean of the other years (saturated); an exact model with few parameters lies between (n = 9: 1.40 to 1.57). LOPO: leave one pair out, standardised by se_year; pairs share zones, so the held-out pair's zones stay in the fit and LOPO is optimistic. LOCO (pooled target only): leave one season x block cell out, fit the pooled mean of the other 23 cells, predict the held-out cell's year-mean rho standardised by its se_year; this tests whether one time-invariant bus model fits every season and hour block, so the loss includes real time variation of rho, not only sampling error. Every refit starts from the full-data fit and is uncapped (max_nfev not set). exp_sharez, matern52_sharez hold kappa fixed, in each fold at the exp_size kappa refitted on that same fold (in the full fit at the full exp_size kappa). LOYO/LOPO/LOCO run for exp_size, exp_share, exp_sharez, matern52_sharez, ns_exp_size only ('-' elsewhere). CV s: seconds for all schemes of the variant.

## Richer correlation models (comparison only)

| variant | shape | n params | params | chi2 / dof | chi2/dof | rms resid | CV loss (se vs chosen) | min eig R | jac cond | fit s |
|---|---|---|---|---|---|---|---|---|---|---|
| exp | exponential | 1 | ell 97.77 | 346.7 / 27 | 12.84 | 0.107 | 15.49 (2.13) | 0 (near-singular) | 1 | 0.6 |
| exp_size | exponential | 2 | ell 180.8; kappa 3380 | 212.9 / 26 | 8.19 | 0.078 | 10.02 (0.00) | 0.881 | 6.6 | 1.6 |
| matern32_size | matern32 | 2 | ell 199.9; kappa 5243 | 207.4 / 26 | 7.98 | 0.078 | 9.86 (0.30) | 0.915 | 6.8 | 2.0 |
| exp_size_floor | exponential | 3 | ell 180.8; kappa 3380; w 1.96e-25 (at bound) | 212.9 / 26 | 8.19 | 0.078 | 10.02 (0.00) | 0.881 | 6.6 | 1.9 |
| gauss_size | gaussian | 2 | ell 292.3; kappa 7386 | 207.4 / 26 | 7.98 | 0.080 | 10.19 (0.77) | 0.938 | 6.8 | 1.2 |
| matern52_size | matern52 | 2 | ell 203.3; kappa 5918 | 206.6 / 26 | 7.95 | 0.078 | 9.90 (0.44) | 0.924 | 6.8 | 2.4 |
| cauchy_size | cauchy | 3 | ell 795.8; beta 8.42; kappa 6853 | 207.0 / 25 | 8.28 | 0.079 | 10.60 (0.62) | 0.933 | 89 | 23.6 |
| exp2_size | exp2 | 4 | ell 1 (at bound); ell2 190.7; p 0.9727; kappa 0.001 (at bound) | 200.0 / 26 | 7.69 | 0.073 | 10.15 (0.52) | 6.34e-06 (near-singular) | 34 | 18.0 |
| exp_gauss_size | exp_gauss | 4 | ell 2.791; ell2 337.6; p 0.9867; kappa 0.001 (at bound) | 182.9 / 25 | 7.31 | 0.073 | 10.29 (0.56) | 6.34e-06 (near-singular) | 3e+02 | 75.0 |
| ns_exp_size | ns_exp | 9 | kappa 691.1; ell_z 1 to 1.17e+04 (median 123; 1 at bound) | 104.7 / 20 | 5.24 | 0.056 | 11.87 (1.10) | 0.613 | 26 | 8.7 |
| exp_share | exponential | 3 | ell 180.8; kappa 3380; share 1 (at bound) | 212.9 / 26 | 8.19 | 0.078 | 10.17 (0.13) | 0.881 | 6.6 | 4.3 |
| exp_sharez | exponential | 9 | ell 256.8; share_z 0.003 to 1 (median 0.761; 3 at bound) | 136.8 / 22 | 6.22 | 0.070 | 11.14 (1.62) | 0.88 | 25 | 0.6 |
| matern52_sharez | matern52 | 9 | ell 242; share_z 0.000529 to 1 (median 0.705; 4 at bound) | 114.3 / 23 | 4.97 | 0.061 | 9.89 (1.21) | 0.874 | 5 | 1.2 |

Shapes: cauchy r = (1 + (d/ell)^2)^-beta; exp2 r = p e^(-d/ell) + (1 - p) e^(-d/ell2); exp_gauss r = p e^(-d/ell) + (1 - p) e^(-(d/ell2)^2); ns_exp the Paciorek-Schervish nonstationary exponential (2 l_i l_j / (l_i^2 + l_j^2))^(3/2) exp(-sqrt(2) d / sqrt(l_i^2 + l_j^2)), bus length scale l_i = exp(sum_A M_iA log ell_A), M inverse-squared-distance weights from bus i to the load-weighted zone centroids (chordal km, floored at 1 km). ns_exp_size: per-zone ell, common kappa. No regularisation. Per-zone ell and kappa (ns_exp_sizez) was unidentified (NY chi2/dof 0.28 with jac cond 6.6e7, TX jac cond 2.2e8), so it is not run by default. Per-zone fits start from the exp_size fit plus 2 jitters (log values + 0.5 N(0,1), seed 20261125). In leave-one-zone-out the dropped zone's per-zone parameters are tied to the geometric mean of the other zones'. min eig R: bus correlation matrix of each variant; jac cond: ratio of largest to smallest singular value of the interior Jacobian (large = weakly identified combinations); above 1e+06 no least-squares se is reported. A parameter within 0.001 (fitted scale, log for scales and kappa) of a bound, or active in the solver, is at bound: no se, not counted in dof. Variants with min eig R below 0.001 are flagged (near-singular R: co-located buses with kappa near 0).

| zone | ns_exp_size ell |
|---|---|
| COAST | 135.2 |
| EAST | 111.7 |
| FWEST | 1 (at bound) |
| NCENT | 245.3 |
| NORTH | 32.44 |
| SCENT | 107.3 |
| SOUTH | 182 |
| WEST | 1.172e+04 |

Zone shared fraction (exp_share: one beta; exp_sharez, matern52_sharez: beta per zone). Smooth bus error sqrt(beta_z) u_i + sqrt(1 - beta_z) v_i with u one network field and v a field of the same shape independent between zones, so C_ij = r(d_ij/ell) within a zone and sqrt(beta_A beta_B) r(d_ij/ell) across zones; kappa is fixed at the exp_size fit (exp_sharez: 3380 MW, matern52_sharez: 3380 MW), not fitted: kappa and per-zone beta are confounded (the zone correlation depends on sqrt(beta_A) (1 + kappa L_A / Q_AA)^(-1/2)), so only the beta <= 1 bound would pin kappa; exp_share (one beta) is fitted jointly with kappa. Zone sums: G_AB = sqrt(beta_A beta_B) Q_AB (A != B), G_AA = Q_AA + kappa L_A (Q = W^T r W, built once per ell). beta in [0, 1], fitted on the bounded linear scale. Unlike exp_size_floor (a constant field added to every bus pair), beta lowers cross-zone correlation only. In leave-one-zone-out the dropped zone's beta is tied to the arithmetic mean of the other zones' (kappa stays at the full-data exp_size value). Per-zone beta, value (least-squares se):

| zone | exp_sharez beta | matern52_sharez beta |
|---|---|---|
| COAST | 0.589 (0.3) | 0.52 (0.24) |
| EAST | 1 (at bound) | 0.883 (0.36) |
| FWEST | 0.003 (0.026) | 0.000529 (at bound) |
| NCENT | 1 (at bound) | 1 (at bound) |
| NORTH | 0.189 (0.27) | 0.326 (0.29) |
| SCENT | 0.636 (0.29) | 0.528 (0.22) |
| SOUTH | 0.886 (0.65) | 1 (at bound) |
| WEST | 1 (at bound) | 1 (at bound) |

Worst 5 pairs under matern32_size (lowest CV) (chi2/dof 7.98):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| NORTH|SOUTH | 782 | -0.139 | 0.018 | 0.006 | +8.1 |
| FWEST|WEST | 246 | -0.023 | 0.030 | 0.185 | +6.8 |
| NCENT|WEST | 350 | 0.264 | 0.021 | 0.130 | -6.5 |
| FWEST|SCENT | 454 | -0.027 | 0.034 | 0.075 | +3.0 |
| EAST|WEST | 454 | 0.145 | 0.041 | 0.043 | -2.5 |

Worst 5 pairs under exp_sharez (chi2/dof 6.22):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| NORTH|SOUTH | 782 | -0.139 | 0.018 | 0.014 | +8.5 |
| NCENT|WEST | 350 | 0.264 | 0.021 | 0.201 | -3.1 |
| NCENT|NORTH | 188 | 0.337 | 0.059 | 0.162 | -3.0 |
| COAST|NCENT | 365 | 0.072 | 0.056 | 0.204 | +2.3 |
| FWEST|NCENT | 479 | 0.086 | 0.035 | 0.008 | -2.2 |

Worst 5 pairs under matern52_sharez (chi2/dof 4.97):

| pair | km | observed | se_year | implied | z |
|---|---|---|---|---|---|
| NORTH|SOUTH | 782 | -0.139 | 0.018 | 0.008 | +8.2 |
| FWEST|NCENT | 479 | 0.086 | 0.035 | 0.003 | -2.4 |
| COAST|NCENT | 365 | 0.072 | 0.056 | 0.197 | +2.2 |
| NORTH|SCENT | 463 | -0.028 | 0.033 | 0.044 | +2.2 |
| NCENT|WEST | 350 | 0.264 | 0.021 | 0.221 | -2.1 |

## Chosen variant exp_size

Bus correlation matrix: k = 1165, min eigenvalue 0.881, build 0.01 s, Cholesky 0.01 s.
kappa = 3380 MW, jackknife se 4.2e+03 MW: barely identified (se above half the value); the zone pairs constrain the local-noise share weakly.
The sd fraction (zone sd / zone load) is measured against the mean ISO zone load in the cell and applied to the case zone load L_A, so zone sd in MW scales with the case load, not the ISO load.
Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 5.22e-07 / 0.000306 / 0.0021 / 0.0101 / 0.117.
a_i quantiles (0, 50, 100%): 0.00486 / 0.127 / 0.359.

| zone | buses | load MW | sd / load | s_z | smooth share of zone variance |
|---|---|---|---|---|---|
| COAST | 217 | 22874 | 0.0562 | 0.0587 | 0.839 |
| EAST | 92 | 2965 | 0.0635 | 0.0491 | 0.318 |
| FWEST | 76 | 6495 | 0.0351 | 0.0324 | 0.556 |
| NCENT | 341 | 27546 | 0.0537 | 0.0597 | 0.848 |
| NORTH | 72 | 2150 | 0.0745 | 0.0519 | 0.236 |
| SCENT | 196 | 15181 | 0.0502 | 0.0534 | 0.748 |
| SOUTH | 110 | 6420 | 0.0395 | 0.0389 | 0.490 |
| WEST | 61 | 2128 | 0.0565 | 0.0397 | 0.215 |

| pair | km (load-weighted mean bus distance) | observed | se_year | se_cell | implied | z |
|---|---|---|---|---|---|---|
| NCENT|NORTH | 188 | 0.337 | 0.059 | 0.036 | 0.309 | -0.5 |
| EAST|NCENT | 205 | 0.397 | 0.044 | 0.033 | 0.294 | -2.3 |
| COAST|EAST | 236 | 0.244 | 0.038 | 0.041 | 0.245 | +0.0 |
| FWEST|WEST | 246 | -0.023 | 0.030 | 0.034 | 0.190 | +7.0 |
| COAST|SCENT | 264 | 0.255 | 0.029 | 0.037 | 0.270 | +0.5 |
| SCENT|WEST | 276 | 0.193 | 0.036 | 0.036 | 0.186 | -0.2 |
| EAST|NORTH | 323 | 0.142 | 0.055 | 0.038 | 0.113 | -0.5 |
| EAST|SCENT | 327 | 0.233 | 0.066 | 0.036 | 0.161 | -1.1 |
| NCENT|SCENT | 333 | 0.181 | 0.036 | 0.038 | 0.211 | +0.8 |
| SCENT|SOUTH | 341 | 0.256 | 0.034 | 0.037 | 0.187 | -2.0 |
| NCENT|WEST | 350 | 0.264 | 0.021 | 0.037 | 0.131 | -6.5 |
| COAST|NCENT | 365 | 0.072 | 0.056 | 0.040 | 0.161 | +1.6 |
| NORTH|WEST | 399 | 0.112 | 0.056 | 0.036 | 0.069 | -0.8 |
| COAST|SOUTH | 420 | 0.220 | 0.045 | 0.039 | 0.114 | -2.3 |
| FWEST|SCENT | 454 | -0.027 | 0.034 | 0.032 | 0.084 | +3.2 |
| EAST|WEST | 454 | 0.145 | 0.041 | 0.038 | 0.051 | -2.3 |
| NORTH|SCENT | 463 | -0.028 | 0.033 | 0.033 | 0.061 | +2.7 |
| FWEST|NORTH | 468 | 0.095 | 0.061 | 0.033 | 0.061 | -0.6 |
| FWEST|NCENT | 479 | 0.086 | 0.035 | 0.036 | 0.079 | -0.2 |
| COAST|WEST | 488 | 0.058 | 0.045 | 0.033 | 0.055 | -0.1 |
| COAST|NORTH | 510 | -0.038 | 0.036 | 0.037 | 0.048 | +2.4 |
| SOUTH|WEST | 528 | 0.090 | 0.051 | 0.035 | 0.053 | -0.7 |
| EAST|SOUTH | 598 | 0.055 | 0.029 | 0.035 | 0.036 | -0.6 |
| EAST|FWEST | 618 | 0.008 | 0.053 | 0.035 | 0.025 | +0.3 |
| NCENT|SOUTH | 653 | 0.020 | 0.028 | 0.037 | 0.036 | +0.6 |
| COAST|FWEST | 680 | 0.003 | 0.046 | 0.032 | 0.024 | +0.5 |
| FWEST|SOUTH | 689 | 0.054 | 0.035 | 0.035 | 0.024 | -0.8 |
| NORTH|SOUTH | 782 | -0.139 | 0.018 | 0.034 | 0.011 | +8.4 |
