# Bus-level error correlation with fractional local noise, texas2k (ercot targets, summer1619)

Model: e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), nug the nugget share, x a unit-variance field with Corr(x_i, x_j) = C_ij (kernel r(d/ell), optional zone shared fraction beta), eps iid N(0, 1). So sd_i = s_z L_i MW (a fixed fraction of bus load), bus rho_ij = (1 - nug) C_ij (i != j), zone covariance per unit scale G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2 (MW^2). Same targets, WLS weights 1/se_year^2, se and LOYO rule as results/texas2k_buscorr_pooled; contenders: all variants below. The nugget share is fitted free (bounds [0, 0.999)) in every variant and every fold; it is confounded with per-zone beta as kappa is, so it is marked unidentified (flat profile, se not reported) where the profile dchi2 = (chi2 - min(free-fit chi2, profile min)) / max(1, chi2/dof) stays below 1 for at least two grid points on both sides of the minimum, or for at least two grid points on one side all the way to the bound. Per-zone starts: the exp_nug fit plus {NS_STARTS} jitters (seed 20261125), plus the exp_nug start with nug = 0.1 for the sharez variants.

Flat nugget-share range (dchi2 below the tolerance, open sides extended to the bound): none.

**Chosen model (LOYO rule): matern52_sharez_nug**; lowest LOYO matern52_sharez_nug. Bus R min eigenvalue -1.41e-15.

## Variants

| variant | n params | params value (se_ls, se_jk) | chi2 / dof | chi2/dof | jac cond | LOZO (se diff vs matern52_sharez_nug) | LOYO (se diff vs matern52_sharez_nug) | LOPO (se diff vs matern52_sharez_nug) | fit s |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 2 | ell 188.2 (52, 68); nug 0.9737 (0.019, 0.054) | 210.9 / 26 | 8.11 | 35 | 9.55 (1.00) | 2.11 (0.08) | 10.24 (2.09) | 4.5 |
| matern52_nug | 2 | ell 218.8 (47, 66); nug 0.9857 (0.0081, 0.017) | 200.6 / 26 | 7.72 | 58 | 8.81 (1.44) | 2.06 (0.09) | 9.07 (1.91) | 5.6 |
| exp_share_nug | 3 | ell 188.2 (52, 69); nug 0.9737 (0.019, 0.14); share 1 (at bound) | 210.9 / 26 | 8.11 | 35 | 10.03 (0.63) | 2.11 (0.08) | 11.15 (2.54) | 6.9 |
| exp_sharez_nug | 10 | ell 171 (32, 84); nug 7.35e-18 (at bound); share_z 2.71e-40 to 1 (median 0.619; 3 at bound) | 112.0 / 22 | 5.09 | 5.6 | 11.22 (0.75) | 1.77 (0.01) | 10.55 (1.03) | 2.1 |
| matern52_sharez_nug (chosen) | 10 | ell 200.3 (29, 94); nug 4.061e-19 (at bound); share_z 1.21e-24 to 1 (median 0.498; 3 at bound) | 101.8 / 22 | 4.63 | 5.7 | 11.34 (0.00) | 1.73 (0.00) | 9.72 (0.00) | 2.9 |
| ns_exp_nug | 9 | nug 0.8615 (0.13, 0.78); ell_z 1 to 1.42e+04 (median 123; 1 at bound) | 105.1 / 20 | 5.25 | 93 | 10.51 (0.77) | 1.77 (0.03) | 8.95 (1.31) | 20.3 |

Per-zone parameters (least-squares se):

| zone | exp_sharez_nug share | matern52_sharez_nug share | ns_exp_nug ell |
|---|---|---|---|
| COAST | 0.792 (0.41) | 0.646 (0.32) | 137 (49) |
| EAST | 0.4952 (0.22) | 0.3751 (0.15) | 87.27 (63) |
| FWEST | 2.705e-40 (at bound) | 1.208e-24 (at bound) | 1 (at bound) |
| NCENT | 1 (at bound) | 1 (at bound) | 254.1 (1e+02) |
| NORTH | 0.1372 (0.12) | 0.1412 (0.11) | 24.7 (31) |
| SCENT | 0.5675 (0.24) | 0.4485 (0.18) | 109.4 (45) |
| SOUTH | 1 (at bound) | 1 (at bound) | 184 (1.5e+02) |
| WEST | 0.6707 (0.32) | 0.548 (0.25) | 1.418e+04 (6.9e+04) |

## Nugget-share profile

Other parameters refitted at each fixed nugget share nug (exp_nug: ell; sharez variants: ell and per-zone beta). rho median: median off-diagonal bus rho; rho at d km: within-zone bus-pair rho (1 - nug) r(d/ell). max |sd/L - s_z|: bus sd over load against the zone scale (s0 = 1).

| variant | nugget share | chi2 / dof | dchi2 (scaled) | ell km | beta min / median | rho median | rho at 10 km | rho at 50 km | max abs sd/L - s_z |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 0.01 | 346.4 / 27 | 16.7 | 97.83 | 1 / 1 | 0.036 | 0.894 | 0.594 | 0.0e+00 |
| exp_nug | 0.1 | 343.7 / 27 | 16.4 | 98.42 | 1 / 1 | 0.0334 | 0.813 | 0.542 | 0.0e+00 |
| exp_nug | 0.3 | 335.8 / 27 | 15.4 | 100.2 | 1 / 1 | 0.0275 | 0.634 | 0.425 | 0.0e+00 |
| exp_nug | 0.5 | 323.5 / 27 | 13.9 | 103.3 | 1 / 1 | 0.0216 | 0.454 | 0.308 | 0.0e+00 |
| exp_nug | 0.7 | 301.2 / 27 | 11.1 | 109.6 | 1 / 1 | 0.0156 | 0.274 | 0.19 | 0.0e+00 |
| exp_nug | 0.8 | 281.2 / 27 | 8.7 | 116.4 | 1 / 1 | 0.0123 | 0.184 | 0.13 | 0.0e+00 |
| exp_nug | 0.9 | 246.8 / 27 | 4.4 | 132.5 | 1 / 1 | 0.00865 | 0.0927 | 0.0686 | 0.0e+00 |
| exp_nug | 0.98 | 212.7 / 27 | 0.2 | 206.6 | 1 / 1 | 0.00416 | 0.0191 | 0.0157 | 0.0e+00 |
| exp_sharez_nug | 0.01 | 112.0 / 22 | 0.0 | 171 | 3.38e-23 / 0.62 | 0.106 | 0.934 | 0.739 | 0.0e+00 |
| exp_sharez_nug | 0.1 | 112.0 / 22 | 0.0 | 171.1 | 2.58e-23 / 0.624 | 0.0963 | 0.849 | 0.672 | 0.0e+00 |
| exp_sharez_nug | 0.3 | 112.1 / 22 | 0.0 | 171.6 | 6.38e-25 / 0.636 | 0.0755 | 0.66 | 0.523 | 0.0e+00 |
| exp_sharez_nug | 0.5 | 112.3 / 22 | 0.1 | 172.4 | 2.04e-24 / 0.659 | 0.0548 | 0.472 | 0.374 | 0.0e+00 |
| exp_sharez_nug | 0.7 | 112.7 / 22 | 0.2 | 174.3 | 6.63e-26 / 0.684 | 0.034 | 0.283 | 0.225 | 0.0e+00 |
| exp_sharez_nug | 0.8 | 113.3 / 22 | 0.3 | 176.5 | 7.33e-26 / 0.688 | 0.0235 | 0.189 | 0.151 | 0.0e+00 |
| exp_sharez_nug | 0.9 | 116.2 / 23 | 0.8 | 192.7 | 8.21e-06 / 0.675 | 0.0137 | 0.0949 | 0.0772 | 0.0e+00 |
| exp_sharez_nug | 0.98 | 150.2 / 22 | 7.5 | 301.2 | 0.00665 / 0.791 | 0.00494 | 0.0193 | 0.0169 | 0.0e+00 |
| matern52_sharez_nug | 0.01 | 101.8 / 22 | 0.0 | 200.3 | 4.09e-26 / 0.498 | 0.146 | 0.988 | 0.942 | 0.0e+00 |
| matern52_sharez_nug | 0.1 | 101.8 / 22 | 0.0 | 200.4 | 5.6e-26 / 0.501 | 0.133 | 0.898 | 0.856 | 0.0e+00 |
| matern52_sharez_nug | 0.3 | 101.9 / 22 | 0.0 | 200.6 | 3.76e-25 / 0.508 | 0.104 | 0.699 | 0.666 | 0.0e+00 |
| matern52_sharez_nug | 0.5 | 102.1 / 22 | 0.1 | 201.1 | 1.67e-24 / 0.522 | 0.0752 | 0.499 | 0.476 | 0.0e+00 |
| matern52_sharez_nug | 0.7 | 102.4 / 22 | 0.1 | 202.3 | 6.66e-23 / 0.551 | 0.0462 | 0.299 | 0.286 | 0.0e+00 |
| matern52_sharez_nug | 0.8 | 102.8 / 22 | 0.2 | 203.7 | 3.27e-23 / 0.554 | 0.0317 | 0.2 | 0.191 | 0.0e+00 |
| matern52_sharez_nug | 0.9 | 104.1 / 22 | 0.5 | 207.5 | 2.78e-23 / 0.564 | 0.0171 | 0.0998 | 0.0954 | 0.0e+00 |
| matern52_sharez_nug | 0.98 | 126.1 / 22 | 5.2 | 269.2 | 0.0027 / 0.711 | 0.00567 | 0.02 | 0.0194 | 0.0e+00 |

## Chosen variant matern52_sharez_nug: bus model against the zone targets

Bus sd / load equals s_z for every bus: max |sd_i/L_i - s_z(i)| = 1.4e-17. Summing the bus covariance to zones: max |implied - observed| zone rho 0.144 (rms 0.056; max |bus-sum - fit implied| 7.2e-16); zone sd / observed sd 1.000000 to 1.000000. Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 3.33e-16 / 1.15e-13 / 0.148 / 0.812 / 1.

hhi = H_A / L_A^2 (Herfindahl of bus loads), n_eff = 1 / hhi; q_frac = (W^T C W)_AA / L_A^2 under the chosen model's C; local share = nug H_A / G_AA (share of zone variance from the local term).

| zone | buses | load MW | hhi | n_eff | q_frac | sd / load | s_z | local share | zone sd ratio |
|---|---|---|---|---|---|---|---|---|---|
| COAST | 217 | 22874 | 0.0073 | 137.5 | 0.933 | 0.0562 | 0.0582 | 0.0000 | 1.000000 |
| EAST | 92 | 2965 | 0.0210 | 47.7 | 0.725 | 0.0635 | 0.0746 | 0.0000 | 1.000000 |
| FWEST | 76 | 6495 | 0.0197 | 50.9 | 0.854 | 0.0351 | 0.0380 | 0.0000 | 1.000000 |
| NCENT | 341 | 27546 | 0.0052 | 191.3 | 0.864 | 0.0537 | 0.0578 | 0.0000 | 1.000000 |
| NORTH | 72 | 2150 | 0.0289 | 34.6 | 0.647 | 0.0745 | 0.0926 | 0.0000 | 1.000000 |
| SCENT | 196 | 15181 | 0.0090 | 111.6 | 0.853 | 0.0502 | 0.0543 | 0.0000 | 1.000000 |
| SOUTH | 110 | 6420 | 0.0193 | 51.9 | 0.682 | 0.0395 | 0.0478 | 0.0000 | 1.000000 |
| WEST | 61 | 2128 | 0.0508 | 19.7 | 0.601 | 0.0565 | 0.0729 | 0.0000 | 1.000000 |
