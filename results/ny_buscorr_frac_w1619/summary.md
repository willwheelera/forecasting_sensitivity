# Bus-level error correlation with fractional local noise, ny (nyiso targets, winter1619)

Model: e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), nug the nugget share, x a unit-variance field with Corr(x_i, x_j) = C_ij (kernel r(d/ell), optional zone shared fraction beta), eps iid N(0, 1). So sd_i = s_z L_i MW (a fixed fraction of bus load), bus rho_ij = (1 - nug) C_ij (i != j), zone covariance per unit scale G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2 (MW^2). Same targets, WLS weights 1/se_year^2, se and LOYO rule as results/ny_buscorr_pooled; contenders: all variants below. The nugget share is fitted free (bounds [0, 0.999)) in every variant and every fold; it is confounded with per-zone beta as kappa is, so it is marked unidentified (flat profile, se not reported) where the profile dchi2 = (chi2 - min(free-fit chi2, profile min)) / max(1, chi2/dof) stays below 1 for at least two grid points on both sides of the minimum, or for at least two grid points on one side all the way to the bound. Per-zone starts: the exp_nug fit plus {NS_STARTS} jitters (seed 20261125), plus the exp_nug start with nug = 0.1 for the sharez variants.

Flat nugget-share range (dchi2 below the tolerance, open sides extended to the bound): exp_sharez_nug 0 to 0.8; matern52_sharez_nug 0 to 0.8.

**Chosen model (LOYO rule): exp_sharez_nug**; lowest LOYO exp_sharez_nug. Bus R min eigenvalue 0.763.

## Variants

| variant | n params | params value (se_ls, se_jk) | chi2 / dof | chi2/dof | jac cond | LOZO (se diff vs exp_sharez_nug) | LOYO (se diff vs exp_sharez_nug) | LOPO (se diff vs exp_sharez_nug) | fit s |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 2 | ell 358.4 (33, 67); nug 0.8904 (0.023, 0.038) | 821.2 / 53 | 15.49 | 5.2 | 17.14 (3.80) | 1.98 (0.09) | 15.87 (3.63) | 2.0 |
| matern52_nug | 2 | ell 309.4 (24, 50); nug 0.9353 (0.014, 0.036) | 1112.8 / 53 | 21.00 | 7.3 | 24.17 (4.57) | 2.24 (0.10) | 21.86 (4.38) | 5.4 |
| exp_share_nug | 3 | ell 570.8 (81, 2.1e+02); nug 0.7667 (0.055, 0.11); share 0.721 (0.041, 0.11) | 495.6 / 52 | 9.53 | 7.8 | 12.18 (1.14) | 1.69 (0.09) | 10.14 (1.71) | 3.8 |
| exp_sharez_nug (chosen) | 13 | ell 875.1 (nan, 2e+02); nug 0.763 (unidentified (flat profile)); share_z 0.152 to 0.882 (median 0.713; 0 at bound) | 74.7 / 42 | 1.78 | 1.7e+08 | 7.38 (0.00) | 1.37 (0.00) | 2.33 (0.00) | 0.8 |
| matern52_sharez_nug | 13 | ell 548.7 (nan, 76); nug 0.7862 (unidentified (flat profile)); share_z 0.146 to 0.902 (median 0.677; 0 at bound) | 84.7 / 42 | 2.02 | 2.7e+08 | 7.45 (0.15) | 1.38 (0.00) | 2.71 (0.16) | 1.5 |
| ns_exp_nug | 12 | nug 0.8663 (0.018, 0.062); ell_z 54.8 to 939 (median 465; 0 at bound) | 236.6 / 43 | 5.50 | 28 | 12.76 (3.12) | 1.52 (0.04) | 7.89 (1.30) | 32.7 |

Per-zone parameters (least-squares se):

| zone | exp_sharez_nug share | matern52_sharez_nug share | ns_exp_nug ell |
|---|---|---|---|
| CAPITL | 0.6753 (nan) | 0.6207 (nan) | 465.3 (57) |
| CENTRL | 0.7411 (nan) | 0.6889 (nan) | 800.3 (1.5e+02) |
| DUNWOD | 0.8821 (nan) | 0.9016 (nan) | 526.8 (1.5e+02) |
| GENESE | 0.7697 (nan) | 0.7304 (nan) | 938.7 (1.8e+02) |
| HUDVL | 0.713 (nan) | 0.6766 (nan) | 228.5 (43) |
| LONGIL | 0.8224 (nan) | 0.7958 (nan) | 451.2 (86) |
| MHKVL | 0.4149 (nan) | 0.4029 (nan) | 54.75 (20) |
| MILLWD | 0.5873 (nan) | 0.5822 (nan) | 574.4 (1.1e+02) |
| NORTH | 0.1523 (nan) | 0.1463 (nan) | 199.3 (33) |
| NYC | 0.7172 (nan) | 0.6899 (nan) | 757.5 (1.1e+02) |
| WEST | 0.4927 (nan) | 0.4904 (nan) | 303.7 (46) |

## Nugget-share profile

Other parameters refitted at each fixed nugget share nug (exp_nug: ell; sharez variants: ell and per-zone beta). rho median: median off-diagonal bus rho; rho at d km: within-zone bus-pair rho (1 - nug) r(d/ell). max |sd/L - s_z|: bus sd over load against the zone scale (s0 = 1).

| variant | nugget share | chi2 / dof | dchi2 (scaled) | ell km | beta min / median | rho median | rho at 10 km | rho at 50 km | max abs sd/L - s_z |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 0.01 | 1840.5 / 54 | 65.8 | 245.4 | 1 / 1 | 0.385 | 0.95 | 0.808 | 0.0e+00 |
| exp_nug | 0.1 | 1775.6 / 54 | 61.6 | 247.8 | 1 / 1 | 0.354 | 0.864 | 0.736 | 0.0e+00 |
| exp_nug | 0.3 | 1602.6 / 54 | 50.4 | 255 | 1 / 1 | 0.282 | 0.673 | 0.575 | 0.0e+00 |
| exp_nug | 0.5 | 1376.3 / 54 | 35.8 | 266.3 | 1 / 1 | 0.21 | 0.482 | 0.414 | 0.0e+00 |
| exp_nug | 0.7 | 1080.4 / 54 | 16.7 | 288.3 | 1 / 1 | 0.134 | 0.29 | 0.252 | 0.0e+00 |
| exp_nug | 0.8 | 915.9 / 54 | 6.1 | 311.1 | 1 / 1 | 0.095 | 0.194 | 0.17 | 0.0e+00 |
| exp_nug | 0.9 | 823.4 / 54 | 0.1 | 367.7 | 1 / 1 | 0.0533 | 0.0973 | 0.0873 | 0.0e+00 |
| exp_nug | 0.98 | 1583.4 / 54 | 49.2 | 903 | 1 / 1 | 0.0155 | 0.0198 | 0.0189 | 0.0e+00 |
| exp_sharez_nug | 0.01 | 74.7 / 43 | 0.0 | 875.1 | 0.117 / 0.611 | 0.461 | 0.979 | 0.935 | 0.0e+00 |
| exp_sharez_nug | 0.1 | 74.7 / 43 | 0.0 | 875.1 | 0.118 / 0.614 | 0.419 | 0.89 | 0.85 | 0.0e+00 |
| exp_sharez_nug | 0.3 | 74.7 / 43 | 0.0 | 875.1 | 0.122 / 0.625 | 0.327 | 0.692 | 0.661 | 0.0e+00 |
| exp_sharez_nug | 0.5 | 74.7 / 43 | 0.0 | 875.1 | 0.128 / 0.644 | 0.235 | 0.494 | 0.472 | 0.0e+00 |
| exp_sharez_nug | 0.7 | 74.7 / 43 | 0.0 | 875.1 | 0.143 / 0.688 | 0.143 | 0.297 | 0.283 | 0.0e+00 |
| exp_sharez_nug | 0.8 | 74.7 / 44 | 0.0 | 876 | 0.161 / 0.72 | 0.0964 | 0.198 | 0.189 | 0.0e+00 |
| exp_sharez_nug | 0.9 | 136.7 / 45 | 34.8 | 973.6 | 0.209 / 0.768 | 0.0501 | 0.099 | 0.095 | 0.0e+00 |
| exp_sharez_nug | 0.98 | 1039.4 / 50 | 542.5 | 1e+05 | 0.365 / 1 | 0.0137 | 0.02 | 0.02 | 0.0e+00 |
| matern52_sharez_nug | 0.01 | 84.7 / 43 | 0.0 | 548.7 | 0.109 / 0.576 | 0.491 | 0.99 | 0.983 | 0.0e+00 |
| matern52_sharez_nug | 0.1 | 84.7 / 43 | 0.0 | 548.7 | 0.11 / 0.579 | 0.447 | 0.9 | 0.894 | 0.0e+00 |
| matern52_sharez_nug | 0.3 | 84.7 / 43 | 0.0 | 548.7 | 0.114 / 0.589 | 0.348 | 0.7 | 0.695 | 0.0e+00 |
| matern52_sharez_nug | 0.5 | 84.7 / 43 | 0.0 | 548.7 | 0.119 / 0.607 | 0.25 | 0.5 | 0.497 | 0.0e+00 |
| matern52_sharez_nug | 0.7 | 84.7 / 43 | 0.0 | 548.7 | 0.133 / 0.648 | 0.152 | 0.3 | 0.298 | 0.0e+00 |
| matern52_sharez_nug | 0.8 | 84.7 / 43 | 0.0 | 548.7 | 0.149 / 0.679 | 0.102 | 0.2 | 0.199 | 0.0e+00 |
| matern52_sharez_nug | 0.9 | 136.8 / 44 | 25.9 | 571.3 | 0.198 / 0.726 | 0.053 | 0.1 | 0.0994 | 0.0e+00 |
| matern52_sharez_nug | 0.98 | 1037.8 / 49 | 472.8 | 2301 | 0.38 / 1 | 0.0134 | 0.02 | 0.02 | 0.0e+00 |

## Chosen variant exp_sharez_nug: bus model against the zone targets

Bus sd / load equals s_z for every bus: max |sd_i/L_i - s_z(i)| = 1.4e-17. Summing the bus covariance to zones: max |implied - observed| zone rho 0.200 (rms 0.043; max |bus-sum - fit implied| 9.1e-10); zone sd / observed sd 1.000000 to 1.000000. Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 0.0327 / 0.0794 / 0.114 / 0.218 / 0.237.

hhi = H_A / L_A^2 (Herfindahl of bus loads), n_eff = 1 / hhi; q_frac = (W^T C W)_AA / L_A^2 under the chosen model's C; local share = nug H_A / G_AA (share of zone variance from the local term).

| zone | buses | load MW | hhi | n_eff | q_frac | sd / load | s_z | local share | zone sd ratio |
|---|---|---|---|---|---|---|---|---|---|
| CAPITL | 231 | 2036 | 0.0057 | 176.6 | 0.937 | 0.0279 | 0.0585 | 0.0191 | 1.000000 |
| CENTRL | 227 | 2533 | 0.0058 | 173.7 | 0.932 | 0.0286 | 0.0603 | 0.0195 | 1.000000 |
| DUNWOD | 3 | 1305 | 0.4137 | 2.4 | 0.999 | 0.0342 | 0.0460 | 0.5713 | 1.000000 |
| GENESE | 90 | 1728 | 0.0169 | 59.3 | 0.957 | 0.0288 | 0.0588 | 0.0537 | 1.000000 |
| HUDVL | 112 | 2030 | 0.0131 | 76.5 | 0.946 | 0.0302 | 0.0625 | 0.0426 | 1.000000 |
| LONGIL | 150 | 4996 | 0.0132 | 75.9 | 0.960 | 0.0280 | 0.0575 | 0.0423 | 1.000000 |
| MHKVL | 244 | 1234 | 0.0053 | 189.2 | 0.873 | 0.0356 | 0.0774 | 0.0191 | 1.000000 |
| MILLWD | 5 | 593 | 0.2232 | 4.5 | 0.989 | 0.0607 | 0.0953 | 0.4207 | 1.000000 |
| NORTH | 14 | 560 | 0.0917 | 10.9 | 0.983 | 0.0329 | 0.0599 | 0.2310 | 1.000000 |
| NYC | 23 | 10415 | 0.0538 | 18.6 | 0.991 | 0.0215 | 0.0409 | 0.1488 | 1.000000 |
| WEST | 347 | 2370 | 0.0039 | 255.8 | 0.944 | 0.0275 | 0.0578 | 0.0132 | 1.000000 |
