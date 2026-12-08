

## Stage 2: OPF run of the stratified design

3 strata, cuts at N(0,1) quantiles [0.3, 0.6], Neyman allocation on the offline sd(V): n_h = [2, 4, 12], R = 50. z = s u + orthogonal part, s by inverse CDF within the stratum (seed [20263000, 11, 3]); weights W_h / n_h, se: bootstrap within strata (200). Reference: 1000 plain draws (from the summary of outer_is). Floor shares per stratum: 1.00, 1.00, 0.58.

| method | draws | solves | E[V] | sigma_dist | P(V>60) | q95(V) |
|---|---|---|---|---|---|---|
| plain (all) | 1000 | 250000 | 44.68 +- 0.75 | 15.25 +- 1.6 | 0.209 +- 0.014 | 98.4 +- 7.6 |
| stratified | 18 | 900 | 33.79 +- 0.74 (z -10.3) | 1.787 +- 0.56 (z -7.8) | 0 +- 0 (z -15.1) | 46.34 +- 5.3 (z -5.6) |

Variance ratio (se of plain first 200 / se)^2: E[V] 4.30, sigma_dist 12.90, P(V>60) inf, q95(V) 4.23.

Wall time of the OPF run 3 s, total 22 s, 900 OPF solves, workers 4.
