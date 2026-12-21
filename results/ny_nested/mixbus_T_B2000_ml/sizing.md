# Stratum sizing for ny, from results/ny_nested/mixbus_T_B2000_ml

Rule (experiments/size_strata.py; TX 12-09 design A): K = 4 equal-probability strata on s = u.z; R_h = largest over the E[λ] and P(shed) rows of the size where the median inner sd is 0.1 sigma_dist, at least 50, rounded up to a multiple of 4; n = smallest of [2000, 3000, 4000] with cost-aware Neyman n_h and predicted se(E)/|E| <= 2% and se(sigma_dist)/sigma_dist <= 5% on every row of u. Plain run: nominal R0 = 600, 2.5 solves per unit R.

**Chosen: R_h [1024, 948, 992, 1456], n 2000, n_h [199, 342, 507, 952], about 6.04e+06 nested solves; targets met; predicted wall 1.82 h (965 solves/s from results/ny_nested/mixbus_T_B2000_ml.log, plus 300 s setup; strata timeout 12600 s, limit 0.8 of it).**

**STOP: size_strata: R_h > plain R0 = 600 in h0: R_h 1024 from E[λ818] (median s2 2.725, sigma_dist^2 0.2663, R needed 1024); h1: R_h 948 from E[λ818] (median s2 2.518, sigma_dist^2 0.2663, R needed 946); h2: R_h 992 from E[λ818] (median s2 2.64, sigma_dist^2 0.2663, R needed 991); h3: R_h 1456 from E[λ818] (median s2 3.872, sigma_dist^2 0.2663, R needed 1454). Strata step not started; decide the design by hand.**

| stratum | R_h | driving row | R needed |
|---|---|---|---|
| h0 | 1024 | E[λ818] | 1024 |
| h1 | 948 | E[λ818] | 946 |
| h2 | 992 | E[λ818] | 991 |
| h3 | 1456 | E[λ818] | 1454 |

| row | R needed h0 | R needed h1 | R needed h2 | R needed h3 |
|---|---|---|---|---|
| E[λ1486] | 13 | 43 | 150 | 733 |
| E[λ1493] | 13 | 44 | 153 | 748 |
| E[λ651] | 12 | 43 | 148 | 719 |
| E[λ818] | 1024 | 946 | 991 | 1454 |
| P(shed) | 14 | 62 | 257 | 1181 |

| n | n_h | worst se(E)/E | worst se(sigma)/sigma | solves | wall h |
|---|---|---|---|---|---|
| 2000 | [199, 342, 507, 952] | 1.91% | 4.78% | 6.04e+06 | 1.82 |
| 3000 | [298, 513, 760, 1429] | 1.56% | 3.90% | 9.07e+06 | 2.69 |
| 4000 | [398, 683, 1014, 1905] | 1.35% | 3.38% | 1.21e+07 | 3.56 |

| row | se(E)/E | se(sigma)/sigma |
|---|---|---|
| E[λ1486] | 0.20% | 4.65% |
| E[λ1493] | 0.20% | 4.67% |
| E[λ651] | 0.19% | 4.64% |
| E[λ818] | 0.06% | 2.01% |
| P(shed) | 1.91% | 4.78% |
| T(λ1486>32.49) | 0.68% | 2.15% |
| T(λ1493>31.50) | 0.73% | 2.24% |
| T(λ651>33.38) | 0.82% | 2.45% |
| T(λ818>22.82) | 0.03% | 4.31% |
