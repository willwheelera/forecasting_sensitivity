# Bus-level error correlation with fractional local noise, ny (nyiso targets, summer1619)

Model: e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), nug the nugget share, x a unit-variance field with Corr(x_i, x_j) = C_ij (kernel r(d/ell), optional zone shared fraction beta), eps iid N(0, 1). So sd_i = s_z L_i MW (a fixed fraction of bus load), bus rho_ij = (1 - nug) C_ij (i != j), zone covariance per unit scale G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2 (MW^2). Same targets, WLS weights 1/se_year^2, se and LOYO rule as results/ny_buscorr_pooled; contenders: all variants below. The nugget share is fitted free (bounds [0, 0.999)) in every variant and every fold; it is confounded with per-zone beta as kappa is, so it is marked unidentified (flat profile, se not reported) where the profile dchi2 = (chi2 - min(free-fit chi2, profile min)) / max(1, chi2/dof) stays below 1 for at least two grid points on both sides of the minimum, or for at least two grid points on one side all the way to the bound. Per-zone starts: the exp_nug fit plus {NS_STARTS} jitters (seed 20261125), plus the exp_nug start with nug = 0.1 for the sharez variants.

Flat nugget-share range (dchi2 below the tolerance, open sides extended to the bound): exp_sharez_nug 0 to 0.3; matern52_sharez_nug 0 to 0.3.

**Chosen model (LOYO rule): exp_sharez_nug**; lowest LOYO exp_sharez_nug. Bus R min eigenvalue 0.119.

## Variants

| variant | n params | params value (se_ls, se_jk) | chi2 / dof | chi2/dof | jac cond | LOZO (se diff vs exp_sharez_nug) | LOYO (se diff vs exp_sharez_nug) | LOPO (se diff vs exp_sharez_nug) | fit s |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 2 | ell 172.7 (8.3, 14); nug 0.4697 (0.06, 0.24) | 631.8 / 53 | 11.92 | 1.6 | 16.62 (3.86) | 1.69 (0.06) | 12.39 (2.46) | 2.0 |
| matern52_nug | 2 | ell 159.5 (7.9, 14); nug 0.6586 (0.043, 0.19) | 1207.3 / 53 | 22.78 | 1.4 | 33.15 (9.12) | 2.19 (0.10) | 24.93 (3.86) | 4.4 |
| exp_share_nug | 3 | ell 222.3 (14, 21); nug 1.352e-16 (at bound); share 0.8054 (0.023, 0.033) | 421.7 / 53 | 7.96 | 4.3 | 10.38 (1.46) | 1.50 (0.05) | 8.19 (2.09) | 5.3 |
| exp_sharez_nug (chosen) | 13 | ell 244.4 (nan, 21); nug 0.1189 (unidentified (flat profile)); share_z 0.193 to 0.943 (median 0.783; 0 at bound) | 190.1 / 42 | 4.53 | 8.8e+07 | 8.34 (0.00) | 1.32 (0.00) | 6.55 (0.00) | 1.0 |
| matern52_sharez_nug | 13 | ell 238.8 (nan, 12); nug 0.2298 (unidentified (flat profile)); share_z 0.158 to 0.923 (median 0.682; 0 at bound) | 241.2 / 42 | 5.74 | 1.1e+08 | 11.18 (1.88) | 1.37 (0.01) | 9.19 (1.06) | 1.4 |
| ns_exp_nug | 12 | nug 0.3434 (0.093, 0.34); ell_z 26.4 to 879 (median 185; 0 at bound) | 280.6 / 43 | 6.53 | 13 | 15.00 (2.88) | 1.42 (0.04) | 14.87 (3.65) | 30.4 |

Per-zone parameters (least-squares se):

| zone | exp_sharez_nug share | matern52_sharez_nug share | ns_exp_nug ell |
|---|---|---|---|
| CAPITL | 0.877 (nan) | 0.7119 (nan) | 294.7 (49) |
| CENTRL | 0.799 (nan) | 0.6813 (nan) | 878.6 (2.1e+02) |
| DUNWOD | 0.9433 (nan) | 0.9229 (nan) | 200.7 (19) |
| GENESE | 0.8253 (nan) | 0.7163 (nan) | 236.9 (33) |
| HUDVL | 0.8786 (nan) | 0.7538 (nan) | 250.8 (51) |
| LONGIL | 0.7832 (nan) | 0.6831 (nan) | 127 (20) |
| MHKVL | 0.6362 (nan) | 0.5993 (nan) | 26.42 (15) |
| MILLWD | 0.7148 (nan) | 0.6429 (nan) | 149.5 (19) |
| NORTH | 0.193 (nan) | 0.1583 (nan) | 86.52 (18) |
| NYC | 0.7502 (nan) | 0.6825 (nan) | 135.8 (13) |
| WEST | 0.7517 (nan) | 0.6817 (nan) | 185.1 (28) |

## Nugget-share profile

Other parameters refitted at each fixed nugget share nug (exp_nug: ell; sharez variants: ell and per-zone beta). rho median: median off-diagonal bus rho; rho at d km: within-zone bus-pair rho (1 - nug) r(d/ell). max |sd/L - s_z|: bus sd over load against the zone scale (s0 = 1).

| variant | nugget share | chi2 / dof | dchi2 (scaled) | ell km | beta min / median | rho median | rho at 10 km | rho at 50 km | max abs sd/L - s_z |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 0.01 | 912.1 / 54 | 23.5 | 155.6 | 1 / 1 | 0.223 | 0.928 | 0.718 | 0.0e+00 |
| exp_nug | 0.1 | 839.8 / 54 | 17.5 | 158 | 1 / 1 | 0.208 | 0.845 | 0.656 | 0.0e+00 |
| exp_nug | 0.3 | 693.8 / 54 | 5.2 | 164.7 | 1 / 1 | 0.172 | 0.659 | 0.517 | 0.0e+00 |
| exp_nug | 0.5 | 634.8 / 54 | 0.3 | 174.5 | 1 / 1 | 0.133 | 0.472 | 0.375 | 0.0e+00 |
| exp_nug | 0.7 | 940.1 / 54 | 25.9 | 191 | 1 / 1 | 0.0892 | 0.285 | 0.231 | 0.0e+00 |
| exp_nug | 0.8 | 1557.3 / 54 | 77.6 | 205.7 | 1 / 1 | 0.0649 | 0.191 | 0.157 | 0.0e+00 |
| exp_nug | 0.9 | 3270.2 / 54 | 221.3 | 236.1 | 1 / 1 | 0.0375 | 0.0959 | 0.0809 | 0.0e+00 |
| exp_nug | 0.98 | 8565.4 / 54 | 665.5 | 411.6 | 1 / 1 | 0.0114 | 0.0195 | 0.0177 | 0.0e+00 |
| exp_sharez_nug | 0.01 | 190.1 / 43 | 0.0 | 244.4 | 0.191 / 0.782 | 0.298 | 0.95 | 0.807 | 0.0e+00 |
| exp_sharez_nug | 0.1 | 190.1 / 43 | 0.0 | 244.4 | 0.193 / 0.783 | 0.272 | 0.864 | 0.733 | 0.0e+00 |
| exp_sharez_nug | 0.3 | 193.9 / 44 | 0.8 | 246.1 | 0.197 / 0.79 | 0.213 | 0.672 | 0.571 | 0.0e+00 |
| exp_sharez_nug | 0.5 | 267.3 / 44 | 17.1 | 251.1 | 0.203 / 0.829 | 0.155 | 0.48 | 0.41 | 0.0e+00 |
| exp_sharez_nug | 0.7 | 600.8 / 46 | 90.7 | 261.1 | 0.217 / 0.836 | 0.0957 | 0.289 | 0.248 | 0.0e+00 |
| exp_sharez_nug | 0.8 | 1170.8 / 46 | 216.7 | 288.7 | 0.22 / 0.823 | 0.0674 | 0.193 | 0.168 | 0.0e+00 |
| exp_sharez_nug | 0.9 | 2819.9 / 48 | 581.0 | 355.1 | 0.24 / 0.816 | 0.0373 | 0.0972 | 0.0869 | 0.0e+00 |
| exp_sharez_nug | 0.98 | 8240.5 / 48 | 1778.7 | 798.4 | 0.397 / 0.983 | 0.0114 | 0.0198 | 0.0188 | 0.0e+00 |
| matern52_sharez_nug | 0.01 | 241.2 / 43 | 0.0 | 238.8 | 0.154 / 0.68 | 0.362 | 0.989 | 0.955 | 0.0e+00 |
| matern52_sharez_nug | 0.1 | 241.2 / 43 | 0.0 | 238.8 | 0.156 / 0.681 | 0.33 | 0.899 | 0.869 | 0.0e+00 |
| matern52_sharez_nug | 0.3 | 241.2 / 43 | 0.0 | 238.8 | 0.16 / 0.684 | 0.257 | 0.699 | 0.676 | 0.0e+00 |
| matern52_sharez_nug | 0.5 | 274.8 / 44 | 5.9 | 240 | 0.167 / 0.717 | 0.186 | 0.499 | 0.483 | 0.0e+00 |
| matern52_sharez_nug | 0.7 | 551.5 / 44 | 54.0 | 241.5 | 0.184 / 0.737 | 0.114 | 0.3 | 0.29 | 0.0e+00 |
| matern52_sharez_nug | 0.8 | 1005.2 / 46 | 133.0 | 244.1 | 0.205 / 0.755 | 0.0774 | 0.2 | 0.193 | 0.0e+00 |
| matern52_sharez_nug | 0.9 | 2483.5 / 46 | 390.4 | 256.5 | 0.256 / 0.798 | 0.0415 | 0.0999 | 0.097 | 0.0e+00 |
| matern52_sharez_nug | 0.98 | 7893.7 / 49 | 1332.5 | 351.3 | 0.549 / 1 | 0.0114 | 0.02 | 0.0197 | 0.0e+00 |

## Chosen variant exp_sharez_nug: bus model against the zone targets

Bus sd / load equals s_z for every bus: max |sd_i/L_i - s_z(i)| = 1.4e-17. Summing the bus covariance to zones: max |implied - observed| zone rho 0.114 (rms 0.049; max |bus-sum - fit implied| 3.8e-09); zone sd / observed sd 1.000000 to 1.000000. Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 0.0288 / 0.111 / 0.266 / 0.655 / 0.881.

hhi = H_A / L_A^2 (Herfindahl of bus loads), n_eff = 1 / hhi; q_frac = (W^T C W)_AA / L_A^2 under the chosen model's C; local share = nug H_A / G_AA (share of zone variance from the local term).

| zone | buses | load MW | hhi | n_eff | q_frac | sd / load | s_z | local share | zone sd ratio |
|---|---|---|---|---|---|---|---|---|---|
| CAPITL | 231 | 2036 | 0.0057 | 176.6 | 0.799 | 0.0492 | 0.0586 | 0.0010 | 1.000000 |
| CENTRL | 227 | 2533 | 0.0058 | 173.7 | 0.786 | 0.0407 | 0.0489 | 0.0010 | 1.000000 |
| DUNWOD | 3 | 1305 | 0.4137 | 2.4 | 0.996 | 0.0613 | 0.0636 | 0.0531 | 1.000000 |
| GENESE | 90 | 1728 | 0.0169 | 59.3 | 0.861 | 0.0503 | 0.0577 | 0.0026 | 1.000000 |
| HUDVL | 112 | 2030 | 0.0131 | 76.5 | 0.823 | 0.0604 | 0.0708 | 0.0021 | 1.000000 |
| LONGIL | 150 | 4996 | 0.0132 | 75.9 | 0.866 | 0.0639 | 0.0731 | 0.0020 | 1.000000 |
| MHKVL | 244 | 1234 | 0.0053 | 189.2 | 0.638 | 0.0505 | 0.0673 | 0.0011 | 1.000000 |
| MILLWD | 5 | 593 | 0.2232 | 4.5 | 0.962 | 0.0826 | 0.0884 | 0.0304 | 1.000000 |
| NORTH | 14 | 560 | 0.0917 | 10.9 | 0.940 | 0.0318 | 0.0348 | 0.0130 | 1.000000 |
| NYC | 23 | 10415 | 0.0538 | 18.6 | 0.969 | 0.0401 | 0.0433 | 0.0074 | 1.000000 |
| WEST | 347 | 2370 | 0.0039 | 255.8 | 0.818 | 0.0441 | 0.0520 | 0.0006 | 1.000000 |
