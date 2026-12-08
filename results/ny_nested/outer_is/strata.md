# Strata and density reweighting on s = u.z (offline, no new solves)

1000 plain draws of outer_is (seed 20263000), s = u_proj (mean -0.03, sd 1.02; N(0,1) under the parameter distribution). Floor: V < 32.01 (share 0.263). V in $/day per MWh. Corr(s, V) = 0.46.

## Strata (cuts at N(0,1) quantiles)

| design | stratum | W | plain n | floor share | sd V | sd 1(V>60) | Neyman n_h (V; indicator) |
|---|---|---|---|---|---|---|---|
| 2 strata @0.2 | 0 | 0.20 | 203 | 0.60 | 7.6 | 0.18 | 14; 19 |
| 2 strata @0.2 | 1 | 0.80 | 797 | 0.18 | 25.0 | 0.44 | 186; 181 |
| 2 strata @0.3 | 0 | 0.30 | 308 | 0.52 | 8.5 | 0.22 | 24; 34 |
| 2 strata @0.3 | 1 | 0.70 | 692 | 0.15 | 26.1 | 0.45 | 176; 166 |
| 2 strata @0.4 | 0 | 0.40 | 416 | 0.49 | 10.0 | 0.23 | 39; 49 |
| 2 strata @0.4 | 1 | 0.60 | 584 | 0.10 | 27.3 | 0.47 | 161; 151 |
| 2 strata @0.5 | 0 | 0.50 | 513 | 0.44 | 11.0 | 0.25 | 55; 69 |
| 2 strata @0.5 | 1 | 0.50 | 487 | 0.08 | 28.6 | 0.48 | 145; 131 |
| 3 strata @0.15,0.4 | 0 | 0.15 | 161 | 0.65 | 8.0 | 0.19 | 12; 15 |
| 3 strata @0.15,0.4 | 1 | 0.25 | 255 | 0.39 | 11.0 | 0.25 | 27; 34 |
| 3 strata @0.15,0.4 | 2 | 0.60 | 584 | 0.10 | 27.3 | 0.47 | 161; 151 |
| 3 strata @0.2,0.5 | 0 | 0.20 | 203 | 0.60 | 7.6 | 0.18 | 16; 20 |
| 3 strata @0.2,0.5 | 1 | 0.30 | 310 | 0.34 | 12.5 | 0.29 | 38; 48 |
| 3 strata @0.2,0.5 | 2 | 0.50 | 487 | 0.08 | 28.6 | 0.48 | 146; 132 |
| 3 strata @0.25,0.5 | 0 | 0.25 | 241 | 0.58 | 7.5 | 0.18 | 19; 25 |
| 3 strata @0.25,0.5 | 1 | 0.25 | 272 | 0.32 | 13.0 | 0.30 | 34; 42 |
| 3 strata @0.25,0.5 | 2 | 0.50 | 487 | 0.08 | 28.6 | 0.48 | 147; 133 |
| 3 strata @0.3,0.6 | 0 | 0.30 | 308 | 0.52 | 8.5 | 0.22 | 27; 36 |
| 3 strata @0.3,0.6 | 1 | 0.30 | 299 | 0.26 | 14.6 | 0.34 | 46; 57 |
| 3 strata @0.3,0.6 | 2 | 0.40 | 393 | 0.06 | 30.3 | 0.49 | 127; 107 |
| 3 strata @0.3,0.7 | 0 | 0.30 | 308 | 0.52 | 8.5 | 0.22 | 27; 35 |
| 3 strata @0.3,0.7 | 1 | 0.40 | 405 | 0.22 | 16.5 | 0.38 | 70; 83 |
| 3 strata @0.3,0.7 | 2 | 0.30 | 287 | 0.05 | 32.4 | 0.50 | 103; 82 |

## Variance gain at equal draws (n = 200): var(plain) / var(design)

Resampling the 1000 plain draws (3000 resamples); +- is the sd over 100 bootstrap datasets of the plain draws. Neyman is on sd(V) for E[V] and sigma_dist, on sd(1(V>60)) for P. sigma_dist as the sd of the estimate.

| design | E[V] | sigma_dist | P(V>60) |
|---|---|---|---|
| 2 strata @0.2 | 1.20 +- 0.11 | 1.20 +- 0.12 | 1.06 +- 0.09 |
| 2 strata @0.3 | 1.18 +- 0.10 | 1.24 +- 0.10 | 1.17 +- 0.10 |
| 2 strata @0.4 | 1.35 +- 0.11 | 1.46 +- 0.13 | 1.20 +- 0.12 |
| 2 strata @0.5 | 1.42 +- 0.15 | 1.48 +- 0.15 | 1.18 +- 0.12 |
| 3 strata @0.15,0.4 | 1.36 +- 0.13 | 1.36 +- 0.12 | 1.20 +- 0.11 |
| 3 strata @0.2,0.5 | 1.37 +- 0.16 | 1.43 +- 0.13 | 1.22 +- 0.12 |
| 3 strata @0.25,0.5 | 1.43 +- 0.14 | 1.44 +- 0.13 | 1.29 +- 0.13 |
| 3 strata @0.3,0.6 | 1.44 +- 0.15 | 1.65 +- 0.17 | 1.22 +- 0.14 |
| 3 strata @0.3,0.7 | 1.42 +- 0.17 | 1.67 +- 0.21 | 1.13 +- 0.12 |
| reweight t=Phi^-1(0.3) a=0.3 | 1.08 +- 0.09 | 1.29 +- 0.11 | 0.99 +- 0.09 |
| reweight t=Phi^-1(0.3) a=0.5 | 1.04 +- 0.08 | 1.14 +- 0.10 | 1.06 +- 0.08 |
| reweight t=Phi^-1(0.4) a=0.3 | 0.98 +- 0.10 | 1.28 +- 0.10 | 0.93 +- 0.09 |
| reweight t=Phi^-1(0.4) a=0.5 | 1.09 +- 0.09 | 1.33 +- 0.12 | 1.03 +- 0.09 |
| reweight t=Phi^-1(0.5) a=0.3 | 1.10 +- 0.10 | 1.53 +- 0.13 | 1.01 +- 0.10 |
| reweight t=Phi^-1(0.5) a=0.5 | 1.23 +- 0.12 | 1.40 +- 0.13 | 1.16 +- 0.11 |

## Toy check, V = 32 + exp(0.7 s), 1000 toy draws, level 36

| design | resampling gain (E, sd, P) | direct simulation gain |
|---|---|---|
| 2 strata @0.3 | 1.93, 1.40, 1.41 | 1.71, 1.20, 1.29 |
| 3 strata @0.25,0.5 | 2.97, 1.79, 1.74 | 2.78, 1.66, 1.78 |
| reweight t=Phi^-1(0.4) a=0.3 | 0.86, 1.37, 1.42 | 0.91, 1.24, 1.30 |

## Stage 2: OPF run of the stratified design

3 strata, cuts at N(0,1) quantiles [0.3, 0.6], Neyman allocation on the offline sd(V): n_h = [27, 46, 127], R = 250. z = s u + orthogonal part, s by inverse CDF within the stratum (seed [20263000, 11, 3]); weights W_h / n_h, se: bootstrap within strata (1000). Reference: 1000 plain draws (from the summary of outer_is). Floor shares per stratum: 0.56, 0.35, 0.09.

| method | draws | solves | E[V] | sigma_dist | P(V>60) | q95(V) |
|---|---|---|---|---|---|---|
| plain (all) | 1000 | 250000 | 44.68 +- 0.74 | 15.25 +- 1.5 | 0.209 +- 0.013 | 98.4 +- 6.9 |
| stratified | 200 | 50000 | 42.99 +- 1 (z -1.3) | 13.42 +- 1.5 (z -0.8) | 0.1894 +- 0.02 (z -0.8) | 98.65 +- 8.4 (z +0.0) |

Variance ratio (se of plain first 200 / se)^2: E[V] 2.29, sigma_dist 1.81, P(V>60) 2.04, q95(V) 2.02.

Wall time of the OPF run 73 s, total 97 s, 50000 OPF solves, workers 4.
