# Stratum sizing for texas2k, from results/texas2k_nested/mixbus_T_B2000_ml

Rule (experiments/size_strata.py; TX 12-09 design A): K = 4 equal-probability strata on s = u.z; R_h = largest over the E[λ] and P(shed) rows of the size where the median inner sd is 0.1 sigma_dist, at least 50, rounded up to a multiple of 4; n = smallest of [2000, 3000, 4000] with cost-aware Neyman n_h and predicted se(E)/|E| <= 2% and se(sigma_dist)/sigma_dist <= 5% on every row of u. Plain run: nominal R0 = 600, 2.5 solves per unit R.

**Chosen: R_h [52, 52, 112, 520], n 2000, n_h [168, 409, 596, 827], about 1.32e+06 nested solves; targets met; predicted wall 2.66 h (157 solves/s from results/texas2k_nested/mixbus_T_B2000_ml.log, plus 1200 s setup; strata timeout 12600 s, limit 0.8 of it).**

| stratum | R_h | driving row | R needed |
|---|---|---|---|
| h0 | 52 | E[λ7293] | 9 |
| h1 | 52 | E[λ7293] | 29 |
| h2 | 112 | P(shed) | 109 |
| h3 | 520 | P(shed) | 517 |

| row | R needed h0 | R needed h1 | R needed h2 | R needed h3 |
|---|---|---|---|---|
| E[λ7293] | 9 | 29 | 106 | 504 |
| E[λ7049] | 6 | 19 | 73 | 425 |
| E[λ7337] | 7 | 24 | 95 | 498 |
| E[λ6320] | 7 | 25 | 98 | 474 |
| P(shed) | 7 | 28 | 109 | 517 |

| n | n_h | worst se(E)/E | worst se(sigma)/sigma | solves | wall h |
|---|---|---|---|---|---|
| 2000 | [168, 409, 596, 827] | 1.55% | 2.77% | 1.32e+06 | 2.66 |
| 3000 | [252, 613, 894, 1241] | 1.26% | 2.26% | 1.98e+06 | 3.83 |
| 4000 | [336, 817, 1192, 1655] | 1.10% | 1.96% | 2.64e+06 | 4.99 |

| row | se(E)/E | se(sigma)/sigma |
|---|---|---|
| E[λ7293] | 0.76% | 2.49% |
| E[λ7049] | 1.34% | 2.77% |
| E[λ7337] | 1.20% | 2.58% |
| E[λ6320] | 1.31% | 2.56% |
| P(shed) | 1.55% | 2.50% |
| T(λ7293>235.42) | 1.28% | 1.40% |
| T(λ7049>38.53) | 1.02% | 1.69% |
| T(λ7337>65.05) | 1.03% | 1.68% |
| T(λ6320>44.24) | 1.30% | 1.43% |
