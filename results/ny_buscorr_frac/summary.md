# Bus-level error correlation with fractional local noise, ny (nyiso targets, pooled)

Model: e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), nug the nugget share, x a unit-variance field with Corr(x_i, x_j) = C_ij (kernel r(d/ell), optional zone shared fraction beta), eps iid N(0, 1). So sd_i = s_z L_i MW (a fixed fraction of bus load), bus rho_ij = (1 - nug) C_ij (i != j), zone covariance per unit scale G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2 (MW^2). Same targets, WLS weights 1/se_year^2, se and LOYO rule as results/ny_buscorr_pooled; contenders: all variants below. The nugget share is fitted free (bounds [0, 0.999)) in every variant and every fold; it is confounded with per-zone beta as kappa is, so it is marked unidentified (flat profile, se not reported) where the profile dchi2 = (chi2 - min(free-fit chi2, profile min)) / max(1, chi2/dof) stays below 1 for at least two grid points on both sides of the minimum, or for at least two grid points on one side all the way to the bound. Per-zone starts: the exp_nug fit plus {NS_STARTS} jitters (seed 20261125), plus the exp_nug start with nug = 0.1 for the sharez variants.

Flat nugget-share range (dchi2 below the tolerance, open sides extended to the bound): exp_sharez_nug 0 to 0.7; matern52_sharez_nug 0 to 0.72093.

**Chosen model (LOYO rule): exp_sharez_nug**; lowest LOYO exp_sharez_nug. Bus R min eigenvalue 0.678.

## Variants

| variant | n params | params value (se_ls, se_jk) | chi2 / dof | chi2/dof | jac cond | LOZO (se diff vs exp_sharez_nug) | LOYO (se diff vs exp_sharez_nug) | LOPO (se diff vs exp_sharez_nug) | LOCO (se diff vs exp_sharez_nug) | fit s |
|---|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 2 | ell 211.5 (14, 34); nug 0.874 (0.022, 0.058) | 2394.4 / 53 | 45.18 | 3.8 | 52.78 (11.39) | 3.18 (0.11) | 48.20 (9.39) | 19.77 (0.63) | 2.4 |
| matern52_nug | 2 | ell 204 (13, 30); nug 0.9305 (0.013, 0.033) | 3831.1 / 53 | 72.28 | 5.9 | 82.71 (15.44) | 4.44 (0.15) | 77.36 (13.83) | 27.76 (1.72) | 5.4 |
| exp_share_nug | 3 | ell 307.8 (25, 64); nug 0.6678 (0.071, 0.22); share 0.6893 (0.035, 0.091) | 1232.4 / 52 | 23.70 | 5.4 | 33.47 (3.69) | 2.17 (0.07) | 26.07 (6.52) | 14.43 (0.29) | 4.1 |
| exp_sharez_nug (chosen) | 13 | ell 393.6 (nan, 38); nug 0.6777 (unidentified (flat profile)); share_z 0.16 to 0.857 (median 0.666; 0 at bound) | 156.3 / 42 | 3.72 | 2.7e+08 | 18.24 (0.00) | 1.27 (0.00) | 5.67 (0.00) | 8.53 (0.00) | 0.8 |
| matern52_sharez_nug | 13 | ell 334.7 (nan, 28); nug 0.7209 (unidentified (flat profile)); share_z 0.144 to 0.865 (median 0.582; 0 at bound) | 242.4 / 42 | 5.77 | 1.7e+08 | 21.45 (1.22) | 1.34 (0.01) | 9.27 (1.00) | 9.21 (0.16) | 1.5 |
| ns_exp_nug | 12 | nug 0.8292 (0.029, 0.12); ell_z 39.4 to 571 (median 241; 0 at bound) | 1019.4 / 43 | 23.71 | 24 | 45.28 (10.54) | 2.05 (0.07) | 52.43 (8.82) | 12.23 (0.32) | 66.9 |

Per-zone parameters (least-squares se):

| zone | exp_sharez_nug share | matern52_sharez_nug share | ns_exp_nug ell |
|---|---|---|---|
| CAPITL | 0.6663 (nan) | 0.571 (nan) | 248.3 (35) |
| CENTRL | 0.667 (nan) | 0.5847 (nan) | 348.7 (86) |
| DUNWOD | 0.8573 (nan) | 0.8646 (nan) | 317.1 (78) |
| GENESE | 0.749 (nan) | 0.6713 (nan) | 571 (1.4e+02) |
| HUDVL | 0.6483 (nan) | 0.582 (nan) | 157.1 (28) |
| LONGIL | 0.7983 (nan) | 0.7471 (nan) | 241.2 (45) |
| MHKVL | 0.4944 (nan) | 0.4662 (nan) | 39.44 (18) |
| MILLWD | 0.4651 (nan) | 0.4375 (nan) | 195.9 (35) |
| NORTH | 0.1602 (nan) | 0.1437 (nan) | 112.7 (22) |
| NYC | 0.6838 (nan) | 0.6364 (nan) | 437.1 (66) |
| WEST | 0.5264 (nan) | 0.5036 (nan) | 193.1 (38) |

## Nugget-share profile

Other parameters refitted at each fixed nugget share nug (exp_nug: ell; sharez variants: ell and per-zone beta). rho median: median off-diagonal bus rho; rho at d km: within-zone bus-pair rho (1 - nug) r(d/ell). max |sd/L - s_z|: bus sd over load against the zone scale (s0 = 1).

| variant | nugget share | chi2 / dof | dchi2 (scaled) | ell km | beta min / median | rho median | rho at 10 km | rho at 50 km | max abs sd/L - s_z |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 0.01 | 6002.5 / 54 | 79.9 | 149.5 | 1 / 1 | 0.21 | 0.926 | 0.708 | 0.0e+00 |
| exp_nug | 0.1 | 5754.0 / 54 | 74.4 | 151.2 | 1 / 1 | 0.194 | 0.842 | 0.647 | 0.0e+00 |
| exp_nug | 0.3 | 5096.4 / 54 | 59.8 | 156.1 | 1 / 1 | 0.159 | 0.657 | 0.508 | 0.0e+00 |
| exp_nug | 0.5 | 4249.9 / 54 | 41.1 | 163.8 | 1 / 1 | 0.122 | 0.47 | 0.368 | 0.0e+00 |
| exp_nug | 0.7 | 3177.9 / 54 | 17.3 | 177.9 | 1 / 1 | 0.0816 | 0.284 | 0.227 | 0.0e+00 |
| exp_nug | 0.8 | 2623.3 / 54 | 5.1 | 191.8 | 1 / 1 | 0.0598 | 0.19 | 0.154 | 0.0e+00 |
| exp_nug | 0.9 | 2453.4 / 54 | 1.3 | 223.6 | 1 / 1 | 0.0355 | 0.0956 | 0.08 | 0.0e+00 |
| exp_nug | 0.98 | 6108.1 / 54 | 82.2 | 427.9 | 1 / 1 | 0.0116 | 0.0195 | 0.0178 | 0.0e+00 |
| exp_sharez_nug | 0.01 | 156.3 / 43 | 0.0 | 393.6 | 0.134 / 0.613 | 0.334 | 0.965 | 0.872 | 0.0e+00 |
| exp_sharez_nug | 0.1 | 156.3 / 43 | 0.0 | 393.6 | 0.135 / 0.617 | 0.304 | 0.877 | 0.793 | 0.0e+00 |
| exp_sharez_nug | 0.3 | 156.3 / 43 | 0.0 | 393.6 | 0.139 / 0.627 | 0.237 | 0.682 | 0.616 | 0.0e+00 |
| exp_sharez_nug | 0.5 | 156.3 / 43 | 0.0 | 393.6 | 0.146 / 0.647 | 0.17 | 0.487 | 0.44 | 0.0e+00 |
| exp_sharez_nug | 0.7 | 156.3 / 43 | 0.0 | 393.6 | 0.163 / 0.667 | 0.103 | 0.292 | 0.264 | 0.0e+00 |
| exp_sharez_nug | 0.8 | 199.3 / 44 | 11.5 | 405.2 | 0.18 / 0.668 | 0.0703 | 0.195 | 0.177 | 0.0e+00 |
| exp_sharez_nug | 0.9 | 677.6 / 44 | 140.0 | 427.7 | 0.231 / 0.703 | 0.0372 | 0.0977 | 0.089 | 0.0e+00 |
| exp_sharez_nug | 0.98 | 4871.0 / 48 | 1266.7 | 1002 | 0.405 / 0.906 | 0.011 | 0.0198 | 0.019 | 0.0e+00 |
| matern52_sharez_nug | 0.01 | 242.4 / 43 | 0.0 | 334.7 | 0.116 / 0.559 | 0.385 | 0.989 | 0.972 | 0.0e+00 |
| matern52_sharez_nug | 0.1 | 242.4 / 43 | 0.0 | 334.7 | 0.117 / 0.562 | 0.35 | 0.899 | 0.884 | 0.0e+00 |
| matern52_sharez_nug | 0.3 | 242.4 / 43 | 0.0 | 334.7 | 0.121 / 0.564 | 0.273 | 0.699 | 0.687 | 0.0e+00 |
| matern52_sharez_nug | 0.5 | 242.4 / 43 | 0.0 | 334.7 | 0.127 / 0.57 | 0.196 | 0.5 | 0.491 | 0.0e+00 |
| matern52_sharez_nug | 0.7 | 242.4 / 43 | 0.0 | 334.7 | 0.141 / 0.58 | 0.119 | 0.3 | 0.295 | 0.0e+00 |
| matern52_sharez_nug | 0.8 | 255.0 / 44 | 2.2 | 337.4 | 0.157 / 0.588 | 0.0805 | 0.2 | 0.196 | 0.0e+00 |
| matern52_sharez_nug | 0.9 | 663.9 / 44 | 73.0 | 347.6 | 0.203 / 0.629 | 0.0421 | 0.0999 | 0.0983 | 0.0e+00 |
| matern52_sharez_nug | 0.98 | 4540.6 / 47 | 744.8 | 456.3 | 0.466 / 0.973 | 0.0113 | 0.02 | 0.0198 | 0.0e+00 |

## Chosen variant exp_sharez_nug: bus model against the zone targets

Bus sd / load equals s_z for every bus: max |sd_i/L_i - s_z(i)| = 1.4e-17. Summing the bus covariance to zones: max |implied - observed| zone rho 0.122 (rms 0.029; max |bus-sum - fit implied| 2.0e-09); zone sd / observed sd 1.000000 to 1.000000. Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 0.0204 / 0.062 / 0.111 / 0.268 / 0.322.

hhi = H_A / L_A^2 (Herfindahl of bus loads), n_eff = 1 / hhi; q_frac = (W^T C W)_AA / L_A^2 under the chosen model's C; local share = nug H_A / G_AA (share of zone variance from the local term).

| zone | buses | load MW | hhi | n_eff | q_frac | sd / load | s_z | local share | zone sd ratio |
|---|---|---|---|---|---|---|---|---|---|
| CAPITL | 231 | 2036 | 0.0057 | 176.6 | 0.867 | 0.0365 | 0.0685 | 0.0135 | 1.000000 |
| CENTRL | 227 | 2533 | 0.0058 | 173.7 | 0.858 | 0.0326 | 0.0615 | 0.0139 | 1.000000 |
| DUNWOD | 3 | 1305 | 0.4137 | 2.4 | 0.998 | 0.0457 | 0.0589 | 0.4658 | 1.000000 |
| GENESE | 90 | 1728 | 0.0169 | 59.3 | 0.909 | 0.0341 | 0.0617 | 0.0376 | 1.000000 |
| HUDVL | 112 | 2030 | 0.0131 | 76.5 | 0.885 | 0.0401 | 0.0740 | 0.0301 | 1.000000 |
| LONGIL | 150 | 4996 | 0.0132 | 75.9 | 0.913 | 0.0390 | 0.0707 | 0.0295 | 1.000000 |
| MHKVL | 244 | 1234 | 0.0053 | 189.2 | 0.748 | 0.0469 | 0.0948 | 0.0146 | 1.000000 |
| MILLWD | 5 | 593 | 0.2232 | 4.5 | 0.976 | 0.0756 | 0.1107 | 0.3247 | 1.000000 |
| NORTH | 14 | 560 | 0.0917 | 10.9 | 0.962 | 0.0318 | 0.0522 | 0.1670 | 1.000000 |
| NYC | 23 | 10415 | 0.0538 | 18.6 | 0.980 | 0.0276 | 0.0465 | 0.1035 | 1.000000 |
| WEST | 347 | 2370 | 0.0039 | 255.8 | 0.881 | 0.0317 | 0.0593 | 0.0092 | 1.000000 |

## Equal-fit family: local + long-range kernel

Kernel off the diagonal: C = (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long(d/ell)], c_long the exponential form of the chosen variant exp_sharez_nug (free: ell, sharez, nug), shape exp_local. At each (ell_s, p) the free parameters are refitted (uncapped least squares; warm starts from the previous p at the same ell_s and from the p = 0 fit, which is fitted once, started from the chosen fit in params.parquet, and shared by every ell_s). s_z: bus sd / bus load (zone sd matched to the observed); mean weighted by zone load. Family: delta chi2 <= 4 from the best grid point (2 of 30 points; 9 s, 26 fits). Within-zone bus rho at d km: (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long(d/ell)].

Within the family: rho at 10 km 0.352 to 0.418; rho at 1 km 0.37 to 0.452; load-weighted mean s_z 0.0560 to 0.0591 (zone s_z 0.0409 to 0.1075); nug 0.544 to 0.627 (nugget share).

| ell_s km | p | chi2 / dof | delta chi2 | family | nugget share | ell km | beta median | rho 1 km | rho 10 km | rho 50 km | rho median | s_z mean | s_z min | s_z max |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 0 | 156.3 / 42 | 16.7 |  | 0.678 | 393.6 | 0.666 | 0.322 | 0.314 | 0.284 | 0.111 | 0.0610 | 0.0465 | 0.1107 |
| 2 | 0.1 | 156.3 / 42 | 16.6 |  | 0.641 | 393.6 | 0.667 | 0.344 | 0.315 | 0.285 | 0.111 | 0.0608 | 0.0461 | 0.1104 |
| 2 | 0.2 | 156.3 / 42 | 16.6 |  | 0.594 | 393.6 | 0.668 | 0.373 | 0.317 | 0.286 | 0.112 | 0.0605 | 0.0457 | 0.1100 |
| 2 | 0.4 | 156.3 / 42 | 16.6 |  | 0.448 | 393.6 | 0.671 | 0.464 | 0.324 | 0.292 | 0.115 | 0.0593 | 0.0443 | 0.1086 |
| 2 | 0.6 | 156.2 / 42 | 16.5 |  | 0.103 | 393.7 | 0.677 | 0.684 | 0.353 | 0.316 | 0.126 | 0.0561 | 0.0410 | 0.1047 |
| 2 | 0.8 | 452.2 / 45 | 312.5 |  | 8.04e-18 | 427.1 | 0.699 | 0.685 | 0.201 | 0.178 | 0.0765 | 0.0693 | 0.0473 | 0.1173 |
| 5 | 0 | 156.3 / 42 | 16.7 |  | 0.678 | 393.6 | 0.666 | 0.322 | 0.314 | 0.284 | 0.111 | 0.0610 | 0.0465 | 0.1107 |
| 5 | 0.1 | 156.0 / 42 | 16.3 |  | 0.637 | 393.8 | 0.669 | 0.356 | 0.323 | 0.288 | 0.113 | 0.0603 | 0.0456 | 0.1097 |
| 5 | 0.2 | 155.6 / 42 | 15.9 |  | 0.585 | 394.1 | 0.672 | 0.4 | 0.335 | 0.293 | 0.115 | 0.0594 | 0.0445 | 0.1084 |
| 5 | 0.4 | 154.6 / 42 | 14.9 |  | 0.415 | 394.9 | 0.681 | 0.542 | 0.374 | 0.309 | 0.124 | 0.0566 | 0.0413 | 0.1046 |
| 5 | 0.6 | 153.6 / 44 | 13.9 |  | 1.11e-12 | 397.6 | 0.698 | 0.89 | 0.471 | 0.353 | 0.147 | 0.0512 | 0.0357 | 0.0964 |
| 5 | 0.8 | 831.8 / 46 | 692.1 |  | 2.16e-23 | 503.1 | 0.744 | 0.855 | 0.304 | 0.181 | 0.0866 | 0.0637 | 0.0402 | 0.1118 |
| 10 | 0 | 156.3 / 42 | 16.7 |  | 0.678 | 393.6 | 0.666 | 0.322 | 0.314 | 0.284 | 0.111 | 0.0610 | 0.0465 | 0.1107 |
| 10 | 0.1 | 154.6 / 42 | 15.0 |  | 0.637 | 394.9 | 0.672 | 0.358 | 0.331 | 0.288 | 0.113 | 0.0600 | 0.0452 | 0.1092 |
| 10 | 0.2 | 153.0 / 42 | 13.4 |  | 0.586 | 396.5 | 0.679 | 0.405 | 0.353 | 0.292 | 0.117 | 0.0588 | 0.0437 | 0.1073 |
| 10 | 0.4 | 151.5 / 42 | 11.8 |  | 0.424 | 401.5 | 0.7 | 0.553 | 0.422 | 0.307 | 0.127 | 0.0555 | 0.0397 | 0.1020 |
| 10 | 0.6 | 161.6 / 44 | 21.9 |  | 5.19e-17 | 412.7 | 0.741 | 0.942 | 0.611 | 0.358 | 0.16 | 0.0486 | 0.0328 | 0.0906 |
| 10 | 0.8 | 1203.3 / 46 | 1063.6 |  | 4.67e-14 | 629.5 | 0.846 | 0.924 | 0.491 | 0.19 | 0.103 | 0.0575 | 0.0351 | 0.1056 |
| 25 | 0 | 156.3 / 42 | 16.7 |  | 0.678 | 393.6 | 0.666 | 0.322 | 0.314 | 0.284 | 0.111 | 0.0610 | 0.0465 | 0.1107 |
| 25 | 0.1 | 150.4 / 42 | 10.8 |  | 0.645 | 400.8 | 0.681 | 0.352 | 0.335 | 0.286 | 0.113 | 0.0600 | 0.0451 | 0.1090 |
| 25 | 0.2 | 146.5 / 42 | 6.9 |  | 0.604 | 409.8 | 0.7 | 0.392 | 0.362 | 0.291 | 0.116 | 0.0587 | 0.0435 | 0.1068 |
| 25 | 0.4 | 152.8 / 42 | 13.1 |  | 0.477 | 437.8 | 0.753 | 0.514 | 0.447 | 0.308 | 0.128 | 0.0551 | 0.0394 | 0.1007 |
| 25 | 0.6 | 220.7 / 44 | 81.0 |  | 1.52e-13 | 507 | 0.825 | 0.976 | 0.794 | 0.444 | 0.193 | 0.0440 | 0.0301 | 0.0834 |
| 25 | 0.8 | 1005.8 / 50 | 866.2 |  | 9.74e-17 | 1334 | 1 | 0.968 | 0.735 | 0.301 | 0.141 | 0.0484 | 0.0309 | 0.0910 |
| 50 | 0 | 156.3 / 42 | 16.7 |  | 0.678 | 393.6 | 0.666 | 0.322 | 0.314 | 0.284 | 0.111 | 0.0610 | 0.0465 | 0.1107 |
| 50 | 0.1 | 146.8 / 42 | 7.1 |  | 0.655 | 412 | 0.686 | 0.344 | 0.332 | 0.288 | 0.112 | 0.0601 | 0.0454 | 0.1092 |
| 50 | 0.2 | 139.7 / 42 | 0.0 | yes | 0.627 | 436 | 0.709 | 0.37 | 0.352 | 0.293 | 0.115 | 0.0591 | 0.0442 | 0.1075 |
| 50 | 0.4 | 139.8 / 42 | 0.1 | yes | 0.544 | 515.6 | 0.773 | 0.452 | 0.418 | 0.315 | 0.123 | 0.0560 | 0.0409 | 0.1026 |
| 50 | 0.6 | 186.8 / 42 | 47.1 |  | 0.292 | 726.3 | 0.831 | 0.699 | 0.627 | 0.421 | 0.164 | 0.0478 | 0.0340 | 0.0904 |
| 50 | 0.8 | 514.2 / 49 | 374.6 |  | 1.22e-12 | 1e+05 | 0.975 | 0.984 | 0.855 | 0.494 | 0.194 | 0.0428 | 0.0293 | 0.0811 |
