# Bus-level error correlation with fractional local noise, texas2k (ercot targets, pooled)

Model: e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), nug the nugget share, x a unit-variance field with Corr(x_i, x_j) = C_ij (kernel r(d/ell), optional zone shared fraction beta), eps iid N(0, 1). So sd_i = s_z L_i MW (a fixed fraction of bus load), bus rho_ij = (1 - nug) C_ij (i != j), zone covariance per unit scale G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2 (MW^2). Same targets, WLS weights 1/se_year^2, se and LOYO rule as results/texas2k_buscorr_pooled; contenders: all variants below. The nugget share is fitted free (bounds [0, 0.999)) in every variant and every fold; it is confounded with per-zone beta as kappa is, so it is marked unidentified (flat profile, se not reported) where the profile dchi2 = (chi2 - min(free-fit chi2, profile min)) / max(1, chi2/dof) stays below 1 for at least two grid points on both sides of the minimum, or for at least two grid points on one side all the way to the bound. Per-zone starts: the exp_nug fit plus {NS_STARTS} jitters (seed 20261125), plus the exp_nug start with nug = 0.1 for the sharez variants.

Flat nugget-share range (dchi2 below the tolerance, open sides extended to the bound): exp_sharez_nug 0 to 0.9; matern52_sharez_nug 0 to 0.930599.

**Chosen model (LOYO rule): matern52_sharez_nug**; lowest LOYO matern52_sharez_nug. Bus R min eigenvalue 0.931.

## Variants

| variant | n params | params value (se_ls, se_jk) | chi2 / dof | chi2/dof | jac cond | LOZO (se diff vs matern52_sharez_nug) | LOYO (se diff vs matern52_sharez_nug) | LOPO (se diff vs matern52_sharez_nug) | LOCO (se diff vs matern52_sharez_nug) | fit s |
|---|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 2 | ell 349.1 (67, 1.3e+02); nug 0.985 (0.0041, 0.0072) | 325.6 / 26 | 12.52 | 1.2e+02 | 14.82 (7.64) | 3.17 (0.19) | 13.59 (2.54) | 6.25 (0.19) | 1.5 |
| matern52_nug | 2 | ell 354.5 (51, 1.2e+02); nug 0.9904 (0.0021, 0.0038) | 346.8 / 26 | 13.34 | 1.4e+02 | 16.36 (8.44) | 3.27 (0.23) | 14.68 (2.86) | 6.24 (0.19) | 2.8 |
| exp_share_nug | 3 | ell 356.7 (78, 1.5e+02); nug 0.9836 (0.009, 0.012); share 0.9344 (0.31, 0.24) | 325.0 / 25 | 13.00 | 1.8e+02 | 15.61 (7.33) | 3.18 (0.19) | 14.08 (2.59) | 6.31 (0.20) | 4.4 |
| exp_sharez_nug | 10 | ell 342.4 (nan, 1.5e+02); nug 0.8702 (unidentified (flat profile)); share_z 0.0613 to 0.991 (median 0.568; 0 at bound) | 105.7 / 18 | 5.87 | 3.8e+08 | 31.27 (10.39) | 2.28 (0.02) | 10.47 (0.92) | 4.14 (0.03) | 0.7 |
| matern52_sharez_nug (chosen) | 10 | ell 367.4 (nan, 1e+02); nug 0.9306 (unidentified (flat profile)); share_z 0.0558 to 0.979 (median 0.485; 0 at bound) | 99.2 / 18 | 5.51 | 9.7e+08 | 20.27 (0.00) | 2.24 (0.00) | 9.61 (0.00) | 4.08 (0.00) | 1.2 |
| ns_exp_nug | 9 | nug 0.9788 (0.0067, 0.026); ell_z 70.3 to 918 (median 335; 0 at bound) | 130.1 / 19 | 6.85 | 4e+02 | 14.52 (8.05) | 2.36 (0.07) | 13.07 (2.43) | 4.22 (0.12) | 10.8 |

Per-zone parameters (least-squares se):

| zone | exp_sharez_nug share | matern52_sharez_nug share | ns_exp_nug ell |
|---|---|---|---|
| COAST | 0.5465 (nan) | 0.4219 (nan) | 304.6 (58) |
| EAST | 0.5894 (nan) | 0.5865 (nan) | 662 (2.7e+02) |
| FWEST | 0.06127 (nan) | 0.05575 (nan) | 70.34 (52) |
| NCENT | 0.7361 (nan) | 0.6168 (nan) | 347 (81) |
| NORTH | 0.1725 (nan) | 0.1793 (nan) | 93.16 (46) |
| SCENT | 0.6584 (nan) | 0.5476 (nan) | 918.2 (2.6e+02) |
| SOUTH | 0.9914 (nan) | 0.9788 (nan) | 475.9 (1.7e+02) |
| WEST | 0.2275 (nan) | 0.2488 (nan) | 323.7 (1.6e+02) |

## Nugget-share profile

Other parameters refitted at each fixed nugget share nug (exp_nug: ell; sharez variants: ell and per-zone beta). rho median: median off-diagonal bus rho; rho at d km: within-zone bus-pair rho (1 - nug) r(d/ell). max |sd/L - s_z|: bus sd over load against the zone scale (s0 = 1).

| variant | nugget share | chi2 / dof | dchi2 (scaled) | ell km | beta min / median | rho median | rho at 10 km | rho at 50 km | max abs sd/L - s_z |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 0.01 | 1370.3 / 27 | 83.4 | 101.8 | 1 / 1 | 0.041 | 0.897 | 0.606 | 0.0e+00 |
| exp_nug | 0.1 | 1357.1 / 27 | 82.4 | 102.7 | 1 / 1 | 0.0383 | 0.816 | 0.553 | 0.0e+00 |
| exp_nug | 0.3 | 1317.8 / 27 | 79.2 | 105.4 | 1 / 1 | 0.0322 | 0.637 | 0.436 | 0.0e+00 |
| exp_nug | 0.5 | 1254.1 / 27 | 74.1 | 109.9 | 1 / 1 | 0.0261 | 0.457 | 0.317 | 0.0e+00 |
| exp_nug | 0.7 | 1131.8 / 27 | 64.4 | 119.3 | 1 / 1 | 0.0198 | 0.276 | 0.197 | 0.0e+00 |
| exp_nug | 0.8 | 1012.9 / 27 | 54.9 | 129.5 | 1 / 1 | 0.0163 | 0.185 | 0.136 | 0.0e+00 |
| exp_nug | 0.9 | 776.7 / 27 | 36.0 | 154.8 | 1 / 1 | 0.0123 | 0.0937 | 0.0724 | 0.0e+00 |
| exp_nug | 0.98 | 339.5 / 27 | 1.1 | 294.5 | 1 / 1 | 0.00665 | 0.0193 | 0.0169 | 0.0e+00 |
| exp_sharez_nug | 0.01 | 105.7 / 19 | 0.0 | 342.4 | 0.0525 / 0.504 | 0.208 | 0.962 | 0.855 | 0.0e+00 |
| exp_sharez_nug | 0.1 | 105.7 / 19 | 0.0 | 342.4 | 0.0527 / 0.505 | 0.189 | 0.874 | 0.778 | 0.0e+00 |
| exp_sharez_nug | 0.3 | 105.7 / 19 | 0.0 | 342.4 | 0.0531 / 0.508 | 0.148 | 0.68 | 0.605 | 0.0e+00 |
| exp_sharez_nug | 0.5 | 105.7 / 19 | 0.0 | 342.4 | 0.0538 / 0.514 | 0.106 | 0.486 | 0.432 | 0.0e+00 |
| exp_sharez_nug | 0.7 | 105.7 / 19 | 0.0 | 342.4 | 0.0556 / 0.526 | 0.0648 | 0.291 | 0.259 | 0.0e+00 |
| exp_sharez_nug | 0.8 | 105.7 / 19 | 0.0 | 342.4 | 0.0577 / 0.542 | 0.0441 | 0.194 | 0.173 | 0.0e+00 |
| exp_sharez_nug | 0.9 | 105.8 / 20 | 0.0 | 349.6 | 0.0628 / 0.584 | 0.0236 | 0.0972 | 0.0867 | 0.0e+00 |
| exp_sharez_nug | 0.98 | 125.0 / 21 | 3.3 | 491.3 | 0.0783 / 0.673 | 0.00734 | 0.0196 | 0.0181 | 0.0e+00 |
| matern52_sharez_nug | 0.01 | 99.2 / 19 | 0.0 | 367.4 | 0.0436 / 0.415 | 0.25 | 0.989 | 0.975 | 0.0e+00 |
| matern52_sharez_nug | 0.1 | 99.2 / 19 | 0.0 | 367.4 | 0.0437 / 0.415 | 0.228 | 0.899 | 0.886 | 0.0e+00 |
| matern52_sharez_nug | 0.3 | 99.2 / 19 | 0.0 | 367.4 | 0.044 / 0.417 | 0.178 | 0.7 | 0.689 | 0.0e+00 |
| matern52_sharez_nug | 0.5 | 99.2 / 19 | 0.0 | 367.4 | 0.0445 / 0.421 | 0.128 | 0.5 | 0.492 | 0.0e+00 |
| matern52_sharez_nug | 0.7 | 99.2 / 19 | 0.0 | 367.4 | 0.0457 / 0.43 | 0.0779 | 0.3 | 0.295 | 0.0e+00 |
| matern52_sharez_nug | 0.8 | 99.2 / 19 | 0.0 | 367.4 | 0.0472 / 0.441 | 0.053 | 0.2 | 0.197 | 0.0e+00 |
| matern52_sharez_nug | 0.9 | 99.2 / 19 | 0.0 | 367.4 | 0.0518 / 0.468 | 0.028 | 0.0999 | 0.0985 | 0.0e+00 |
| matern52_sharez_nug | 0.98 | 110.0 / 20 | 2.0 | 430.6 | 0.0707 / 0.57 | 0.00802 | 0.02 | 0.0198 | 0.0e+00 |

## Chosen variant matern52_sharez_nug: bus model against the zone targets

Bus sd / load equals s_z for every bus: max |sd_i/L_i - s_z(i)| = 5.6e-17. Summing the bus covariance to zones: max |implied - observed| zone rho 0.108 (rms 0.044; max |bus-sum - fit implied| 3.3e-16); zone sd / observed sd 1.000000 to 1.000000. Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 0.000315 / 0.00477 / 0.0204 / 0.065 / 0.0694.

hhi = H_A / L_A^2 (Herfindahl of bus loads), n_eff = 1 / hhi; q_frac = (W^T C W)_AA / L_A^2 under the chosen model's C; local share = nug H_A / G_AA (share of zone variance from the local term).

| zone | buses | load MW | hhi | n_eff | q_frac | sd / load | s_z | local share | zone sd ratio |
|---|---|---|---|---|---|---|---|---|---|
| COAST | 217 | 22874 | 0.0073 | 137.5 | 0.977 | 0.0447 | 0.1637 | 0.0908 | 1.000000 |
| EAST | 92 | 2965 | 0.0210 | 47.7 | 0.888 | 0.0677 | 0.2377 | 0.2406 | 1.000000 |
| FWEST | 76 | 6495 | 0.0197 | 50.9 | 0.946 | 0.0401 | 0.1383 | 0.2179 | 1.000000 |
| NCENT | 341 | 27546 | 0.0052 | 191.3 | 0.948 | 0.0515 | 0.1936 | 0.0688 | 1.000000 |
| NORTH | 72 | 2150 | 0.0289 | 34.6 | 0.831 | 0.0847 | 0.2912 | 0.3181 | 1.000000 |
| SCENT | 196 | 15181 | 0.0090 | 111.6 | 0.947 | 0.0508 | 0.1865 | 0.1126 | 1.000000 |
| SOUTH | 110 | 6420 | 0.0193 | 51.9 | 0.862 | 0.0479 | 0.1716 | 0.2307 | 1.000000 |
| WEST | 61 | 2128 | 0.0508 | 19.7 | 0.816 | 0.0836 | 0.2594 | 0.4550 | 1.000000 |

## Equal-fit family: local + long-range kernel

Kernel off the diagonal: C = (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long(d/ell)], c_long the matern52 form of the chosen variant matern52_sharez_nug (free: ell, sharez, nug), shape matern52_local. At each (ell_s, p) the free parameters are refitted (uncapped least squares; warm starts from the previous p at the same ell_s and from the p = 0 fit, which is fitted once, started from the chosen fit in params.parquet, and shared by every ell_s). s_z: bus sd / bus load (zone sd matched to the observed); mean weighted by zone load. Family: delta chi2 <= 4 from the best grid point (29 of 30 points; 9 s, 26 fits). Within-zone bus rho at d km: (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long(d/ell)].

Within the family: rho at 10 km 0.0677 to 0.736; rho at 1 km 0.0694 to 0.969; load-weighted mean s_z 0.0891 to 0.1870 (zone s_z 0.0718 to 0.2951); nug 7.76e-13 to 0.931 (nugget share).

| ell_s km | p | chi2 / dof | delta chi2 | family | nugget share | ell km | beta median | rho 1 km | rho 10 km | rho 50 km | rho median | s_z mean | s_z min | s_z max |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 0 | 99.2 / 18 | 0.0 | yes | 0.931 | 367.4 | 0.485 | 0.0694 | 0.0693 | 0.0683 | 0.0204 | 0.1842 | 0.1384 | 0.2913 |
| 2 | 0.1 | 99.2 / 18 | 0.0 | yes | 0.923 | 367.4 | 0.485 | 0.0737 | 0.069 | 0.068 | 0.0203 | 0.1845 | 0.1385 | 0.2917 |
| 2 | 0.2 | 99.2 / 18 | 0.0 | yes | 0.914 | 367.4 | 0.486 | 0.0792 | 0.0688 | 0.0677 | 0.0202 | 0.1848 | 0.1387 | 0.2921 |
| 2 | 0.4 | 99.2 / 18 | 0.0 | yes | 0.887 | 367.4 | 0.487 | 0.0955 | 0.0683 | 0.067 | 0.02 | 0.1856 | 0.1389 | 0.2931 |
| 2 | 0.6 | 99.2 / 18 | 0.0 | yes | 0.832 | 367.4 | 0.488 | 0.128 | 0.0677 | 0.0661 | 0.0198 | 0.1865 | 0.1390 | 0.2943 |
| 2 | 0.8 | 99.2 / 18 | 0.0 | yes | 0.669 | 367.4 | 0.492 | 0.227 | 0.068 | 0.0653 | 0.0197 | 0.1870 | 0.1378 | 0.2951 |
| 5 | 0 | 99.2 / 18 | 0.0 | yes | 0.931 | 367.4 | 0.485 | 0.0694 | 0.0693 | 0.0683 | 0.0204 | 0.1842 | 0.1384 | 0.2913 |
| 5 | 0.1 | 99.2 / 18 | 0.0 | yes | 0.923 | 367.4 | 0.486 | 0.0755 | 0.0702 | 0.0682 | 0.0204 | 0.1842 | 0.1384 | 0.2914 |
| 5 | 0.2 | 99.2 / 18 | 0.0 | yes | 0.914 | 367.4 | 0.487 | 0.0833 | 0.0715 | 0.0681 | 0.0204 | 0.1841 | 0.1383 | 0.2913 |
| 5 | 0.4 | 99.2 / 18 | 0.0 | yes | 0.885 | 367.4 | 0.49 | 0.107 | 0.0751 | 0.0679 | 0.0204 | 0.1839 | 0.1380 | 0.2912 |
| 5 | 0.6 | 99.2 / 18 | 0.0 | yes | 0.827 | 367.4 | 0.497 | 0.154 | 0.0832 | 0.0682 | 0.0207 | 0.1826 | 0.1370 | 0.2899 |
| 5 | 0.8 | 99.2 / 18 | 0.0 | yes | 0.639 | 367.4 | 0.515 | 0.309 | 0.111 | 0.0711 | 0.0221 | 0.1765 | 0.1325 | 0.2832 |
| 10 | 0 | 99.2 / 18 | 0.0 | yes | 0.931 | 367.4 | 0.485 | 0.0694 | 0.0693 | 0.0683 | 0.0204 | 0.1842 | 0.1384 | 0.2913 |
| 10 | 0.1 | 99.2 / 18 | 0.0 | yes | 0.922 | 367.4 | 0.487 | 0.0768 | 0.0726 | 0.0688 | 0.0206 | 0.1833 | 0.1379 | 0.2904 |
| 10 | 0.2 | 99.2 / 18 | 0.0 | yes | 0.912 | 367.4 | 0.491 | 0.0861 | 0.0767 | 0.0693 | 0.0208 | 0.1822 | 0.1373 | 0.2893 |
| 10 | 0.4 | 99.2 / 18 | 0.0 | yes | 0.88 | 367.4 | 0.501 | 0.115 | 0.0894 | 0.0711 | 0.0216 | 0.1788 | 0.1353 | 0.2858 |
| 10 | 0.6 | 99.2 / 18 | 0.0 | yes | 0.81 | 367.5 | 0.521 | 0.179 | 0.118 | 0.0754 | 0.0234 | 0.1717 | 0.1311 | 0.2780 |
| 10 | 0.8 | 99.2 / 18 | 0.0 | yes | 0.512 | 367.6 | 0.548 | 0.451 | 0.241 | 0.0988 | 0.0324 | 0.1461 | 0.1145 | 0.2468 |
| 25 | 0 | 99.2 / 18 | 0.0 | yes | 0.931 | 367.4 | 0.485 | 0.0694 | 0.0693 | 0.0683 | 0.0204 | 0.1842 | 0.1384 | 0.2913 |
| 25 | 0.1 | 99.2 / 18 | 0.0 | yes | 0.921 | 367.6 | 0.493 | 0.0789 | 0.0765 | 0.0713 | 0.0212 | 0.1805 | 0.1362 | 0.2876 |
| 25 | 0.2 | 99.2 / 18 | 0.0 | yes | 0.908 | 367.8 | 0.503 | 0.0915 | 0.0861 | 0.0751 | 0.0223 | 0.1760 | 0.1336 | 0.2829 |
| 25 | 0.4 | 99.3 / 18 | 0.1 | yes | 0.864 | 368.5 | 0.531 | 0.134 | 0.118 | 0.0879 | 0.0259 | 0.1633 | 0.1258 | 0.2691 |
| 25 | 0.6 | 99.4 / 18 | 0.2 | yes | 0.733 | 369.9 | 0.563 | 0.26 | 0.214 | 0.127 | 0.0368 | 0.1372 | 0.1085 | 0.2368 |
| 25 | 0.8 | 100.2 / 20 | 1.1 | yes | 7.76e-13 | 384.9 | 0.676 | 0.969 | 0.736 | 0.306 | 0.0903 | 0.0891 | 0.0718 | 0.1719 |
| 50 | 0 | 99.2 / 18 | 0.0 | yes | 0.931 | 367.4 | 0.485 | 0.0694 | 0.0693 | 0.0683 | 0.0204 | 0.1842 | 0.1384 | 0.2913 |
| 50 | 0.1 | 99.3 / 18 | 0.2 | yes | 0.92 | 368.8 | 0.499 | 0.08 | 0.0787 | 0.074 | 0.0217 | 0.1781 | 0.1346 | 0.2852 |
| 50 | 0.2 | 99.5 / 18 | 0.4 | yes | 0.905 | 370.5 | 0.517 | 0.0943 | 0.0912 | 0.0816 | 0.0236 | 0.1710 | 0.1302 | 0.2778 |
| 50 | 0.4 | 100.2 / 18 | 1.0 | yes | 0.853 | 375.7 | 0.552 | 0.146 | 0.137 | 0.109 | 0.0302 | 0.1512 | 0.1171 | 0.2553 |
| 50 | 0.6 | 101.7 / 18 | 2.5 | yes | 0.631 | 386.1 | 0.604 | 0.365 | 0.329 | 0.227 | 0.0592 | 0.1086 | 0.0865 | 0.1965 |
| 50 | 0.8 | 111.0 / 21 | 11.8 |  | 5.05e-10 | 448.8 | 0.807 | 0.984 | 0.855 | 0.492 | 0.119 | 0.0762 | 0.0604 | 0.1554 |
