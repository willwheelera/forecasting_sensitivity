# Bus-level error correlation with fractional local noise, texas2k (ercot targets, winter1619)

Model: e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), nug the nugget share, x a unit-variance field with Corr(x_i, x_j) = C_ij (kernel r(d/ell), optional zone shared fraction beta), eps iid N(0, 1). So sd_i = s_z L_i MW (a fixed fraction of bus load), bus rho_ij = (1 - nug) C_ij (i != j), zone covariance per unit scale G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2 (MW^2). Same targets, WLS weights 1/se_year^2, se and LOYO rule as results/texas2k_buscorr_pooled; contenders: all variants below. The nugget share is fitted free (bounds [0, 0.999)) in every variant and every fold; it is confounded with per-zone beta as kappa is, so it is marked unidentified (flat profile, se not reported) where the profile dchi2 = (chi2 - min(free-fit chi2, profile min)) / max(1, chi2/dof) stays below 1 for at least two grid points on both sides of the minimum, or for at least two grid points on one side all the way to the bound. Per-zone starts: the exp_nug fit plus {NS_STARTS} jitters (seed 20261125), plus the exp_nug start with nug = 0.1 for the sharez variants.

Flat nugget-share range (dchi2 below the tolerance, open sides extended to the bound): exp_sharez_nug 0 to 0.953865; matern52_sharez_nug 0 to 0.999.

**Chosen model (LOYO rule): ns_exp_nug**; lowest LOYO ns_exp_nug. Bus R min eigenvalue 0.973.

## Variants

| variant | n params | params value (se_ls, se_jk) | chi2 / dof | chi2/dof | jac cond | LOZO (se diff vs ns_exp_nug) | LOYO (se diff vs ns_exp_nug) | LOPO (se diff vs ns_exp_nug) | fit s |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 2 | ell 373.6 (81, 88); nug 0.9766 (0.0084, 0.0083) | 119.3 / 26 | 4.59 | 60 | 5.12 (1.44) | 1.98 (0.13) | 5.22 (1.36) | 1.8 |
| matern52_nug | 2 | ell 379.3 (61, 97); nug 0.9859 (0.0038, 0.0059) | 125.3 / 26 | 4.82 | 81 | 5.68 (1.45) | 2.02 (0.14) | 5.75 (1.57) | 3.7 |
| exp_share_nug | 3 | ell 382.4 (91, 1e+02); nug 0.9715 (0.019, 0.02); share 0.9065 (0.25, 0.31) | 118.8 / 25 | 4.75 | 58 | 5.49 (1.52) | 1.99 (0.13) | 5.65 (1.41) | 5.5 |
| exp_sharez_nug | 10 | ell 459.3 (nan, 3.1e+02); nug 0.9539 (unidentified (flat profile)); share_z 0.0265 to 0.942 (median 0.759; 0 at bound) | 40.4 / 18 | 2.24 | 2.3e+09 | 4.96 (1.21) | 1.73 (0.02) | 3.15 (1.09) | 0.7 |
| matern52_sharez_nug | 10 | ell 436.9 (nan, 1.8e+02); nug 0.9542 (unidentified (flat profile)); share_z 0.0229 to 0.832 (median 0.612; 0 at bound) | 38.4 / 18 | 2.13 | 1.4e+09 | 4.82 (1.14) | 1.73 (0.02) | 2.99 (1.04) | 1.4 |
| ns_exp_nug (chosen) | 9 | nug 0.9726 (0.0065, 0.013); ell_z 44.1 to 6.79e+03 (median 422; 0 at bound) | 34.2 / 19 | 1.80 | 4.9e+02 | 5.89 (0.00) | 1.73 (0.00) | 2.79 (0.00) | 8.7 |

Per-zone parameters (least-squares se):

| zone | exp_sharez_nug share | matern52_sharez_nug share | ns_exp_nug ell |
|---|---|---|---|
| COAST | 0.3893 (nan) | 0.3148 (nan) | 275.3 (60) |
| EAST | 0.912 (nan) | 0.7953 (nan) | 973.5 (3.5e+02) |
| FWEST | 0.02646 (nan) | 0.02289 (nan) | 44.08 (47) |
| NCENT | 0.9425 (nan) | 0.8031 (nan) | 1214 (4.2e+02) |
| NORTH | 0.455 (nan) | 0.4024 (nan) | 204.5 (92) |
| SCENT | 0.8519 (nan) | 0.686 (nan) | 497.6 (1.3e+02) |
| SOUTH | 0.8681 (nan) | 0.8323 (nan) | 346.8 (85) |
| WEST | 0.6652 (nan) | 0.5383 (nan) | 6785 (8e+03) |

## Nugget-share profile

Other parameters refitted at each fixed nugget share nug (exp_nug: ell; sharez variants: ell and per-zone beta). rho median: median off-diagonal bus rho; rho at d km: within-zone bus-pair rho (1 - nug) r(d/ell). max |sd/L - s_z|: bus sd over load against the zone scale (s0 = 1).

| variant | nugget share | chi2 / dof | dchi2 (scaled) | ell km | beta min / median | rho median | rho at 10 km | rho at 50 km | max abs sd/L - s_z |
|---|---|---|---|---|---|---|---|---|---|
| exp_nug | 0.01 | 256.5 / 27 | 29.9 | 164.4 | 1 / 1 | 0.138 | 0.932 | 0.73 | 0.0e+00 |
| exp_nug | 0.1 | 254.6 / 27 | 29.5 | 165.1 | 1 / 1 | 0.126 | 0.847 | 0.665 | 0.0e+00 |
| exp_nug | 0.3 | 248.9 / 27 | 28.3 | 167.5 | 1 / 1 | 0.101 | 0.659 | 0.519 | 0.0e+00 |
| exp_nug | 0.5 | 239.7 / 27 | 26.3 | 171.6 | 1 / 1 | 0.0756 | 0.472 | 0.374 | 0.0e+00 |
| exp_nug | 0.7 | 221.6 / 27 | 22.3 | 180.7 | 1 / 1 | 0.0498 | 0.284 | 0.227 | 0.0e+00 |
| exp_nug | 0.8 | 203.8 / 27 | 18.4 | 191.2 | 1 / 1 | 0.0367 | 0.19 | 0.154 | 0.0e+00 |
| exp_nug | 0.9 | 168.9 / 27 | 10.8 | 219.4 | 1 / 1 | 0.0228 | 0.0955 | 0.0796 | 0.0e+00 |
| exp_nug | 0.98 | 120.2 / 27 | 0.2 | 408.9 | 1 / 1 | 0.00905 | 0.0195 | 0.0177 | 0.0e+00 |
| exp_sharez_nug | 0.01 | 40.4 / 19 | 0.0 | 459.3 | 0.0178 / 0.449 | 0.258 | 0.969 | 0.888 | 0.0e+00 |
| exp_sharez_nug | 0.1 | 40.4 / 19 | 0.0 | 459.3 | 0.0179 / 0.45 | 0.234 | 0.881 | 0.807 | 0.0e+00 |
| exp_sharez_nug | 0.3 | 40.4 / 19 | 0.0 | 459.3 | 0.018 / 0.453 | 0.183 | 0.685 | 0.628 | 0.0e+00 |
| exp_sharez_nug | 0.5 | 40.4 / 19 | 0.0 | 459.3 | 0.0182 / 0.458 | 0.132 | 0.489 | 0.448 | 0.0e+00 |
| exp_sharez_nug | 0.7 | 40.4 / 19 | 0.0 | 459.3 | 0.0188 / 0.469 | 0.081 | 0.294 | 0.269 | 0.0e+00 |
| exp_sharez_nug | 0.8 | 40.4 / 19 | 0.0 | 459.3 | 0.0195 / 0.484 | 0.0554 | 0.196 | 0.179 | 0.0e+00 |
| exp_sharez_nug | 0.9 | 40.4 / 19 | 0.0 | 459.3 | 0.0216 / 0.568 | 0.0298 | 0.0978 | 0.0897 | 0.0e+00 |
| exp_sharez_nug | 0.98 | 47.0 / 22 | 3.0 | 614.1 | 0.0302 / 0.922 | 0.00933 | 0.0197 | 0.0184 | 0.0e+00 |
| matern52_sharez_nug | 0.01 | 38.4 / 19 | 0.0 | 436.9 | 0.0161 / 0.406 | 0.303 | 0.99 | 0.979 | 0.0e+00 |
| matern52_sharez_nug | 0.1 | 38.4 / 19 | 0.0 | 436.9 | 0.0161 / 0.407 | 0.276 | 0.9 | 0.89 | 0.0e+00 |
| matern52_sharez_nug | 0.3 | 38.4 / 19 | 0.0 | 436.9 | 0.0162 / 0.409 | 0.215 | 0.7 | 0.692 | 0.0e+00 |
| matern52_sharez_nug | 0.5 | 38.4 / 19 | 0.0 | 436.9 | 0.0164 / 0.413 | 0.155 | 0.5 | 0.495 | 0.0e+00 |
| matern52_sharez_nug | 0.7 | 38.4 / 19 | 0.0 | 436.9 | 0.0168 / 0.422 | 0.0948 | 0.3 | 0.297 | 0.0e+00 |
| matern52_sharez_nug | 0.8 | 38.4 / 19 | 0.0 | 436.9 | 0.0174 / 0.443 | 0.0646 | 0.2 | 0.198 | 0.0e+00 |
| matern52_sharez_nug | 0.9 | 38.4 / 19 | 0.0 | 436.9 | 0.019 / 0.496 | 0.0343 | 0.1 | 0.0989 | 0.0e+00 |
| matern52_sharez_nug | 0.98 | 40.0 / 21 | 0.7 | 466.9 | 0.0296 / 0.863 | 0.00994 | 0.02 | 0.0198 | 0.0e+00 |

## Chosen variant ns_exp_nug: bus model against the zone targets

Bus sd / load equals s_z for every bus: max |sd_i/L_i - s_z(i)| = 5.6e-17. Summing the bus covariance to zones: max |implied - observed| zone rho 0.231 (rms 0.058; max |bus-sum - fit implied| 1.4e-10); zone sd / observed sd 1.000000 to 1.000000. Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): 4.11e-05 / 0.00219 / 0.0113 / 0.0226 / 0.0274.

hhi = H_A / L_A^2 (Herfindahl of bus loads), n_eff = 1 / hhi; q_frac = (W^T C W)_AA / L_A^2 under the chosen model's C; local share = nug H_A / G_AA (share of zone variance from the local term).

| zone | buses | load MW | hhi | n_eff | q_frac | sd / load | s_z | local share | zone sd ratio |
|---|---|---|---|---|---|---|---|---|---|
| COAST | 217 | 22874 | 0.0073 | 137.5 | 0.843 | 0.0515 | 0.2965 | 0.2344 | 1.000000 |
| EAST | 92 | 2965 | 0.0210 | 47.7 | 0.800 | 0.0840 | 0.4085 | 0.4821 | 1.000000 |
| FWEST | 76 | 6495 | 0.0197 | 50.9 | 0.347 | 0.0600 | 0.3548 | 0.6677 | 1.000000 |
| NCENT | 341 | 27546 | 0.0052 | 191.3 | 0.876 | 0.0675 | 0.3959 | 0.1748 | 1.000000 |
| NORTH | 72 | 2150 | 0.0289 | 34.6 | 0.638 | 0.1063 | 0.4980 | 0.6164 | 1.000000 |
| SCENT | 196 | 15181 | 0.0090 | 111.6 | 0.859 | 0.0692 | 0.3853 | 0.2702 | 1.000000 |
| SOUTH | 110 | 6420 | 0.0193 | 51.9 | 0.708 | 0.0733 | 0.3755 | 0.4916 | 1.000000 |
| WEST | 61 | 2128 | 0.0508 | 19.7 | 0.552 | 0.1082 | 0.4258 | 0.7657 | 1.000000 |
