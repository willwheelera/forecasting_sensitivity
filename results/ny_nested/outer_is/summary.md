# Importance sampling of the outer draws (NY nested, battery payoff V at bus 1486)

V = R(c0), $/day per MWh (1 MWh, N = 4 hours, base 32 $/MWh, c0 the theta0 best threshold). Latent dimension D = 45 (11 zones x bias, spread, tail, skew, plus rho; nug uniform, left at its prior; NY has no rejection step, clip_shape is part of the map). Seeds: SEED = 20263000 (see experiments/outer_is.py docstring).

Replication check: zone_theta default path (seed [20261900, 11, 4]) vs the stored parameters of nested_all_T_corr3: max |difference| 0.

## Step 1: direction of high V

Pooled draws of nested_all_T_corr3 and nested_all_T_corr3_s2 (200 draws; floor draws V < 32.01: 15). Coefficients per pooled sd of the parameter (total bias MW, mean log s, mean 1/nu, mean g, Fisher z of rho; zone means of the changes from theta0); se bootstrap over draws (1000). The log fits use log(V - 31.9); the V fits are in $/day per MWh. cos: cosine of the bootstrapped latent direction u with the point u (mean, 5-95%). Linear map z -> parameters, R^2 on 300 draws: total bias 1.000, log s 1.000, 1/nu 0.968, g 1.000, rho 1.000.

| fit | B | R^2 | total bias | log s | 1/nu | g | rho | cos |
|---|---|---|---|---|---|---|---|---|
| log all draws | 200 | 0.58 | 1.023 +- 0.096 | 0.805 +- 0.095 | 0.674 +- 0.098 | 0.423 +- 0.087 | 0.454 +- 0.110 | 0.99 (0.98 to 1.00) |
| V all draws | 200 | 0.41 | 9.087 +- 1.367 | 6.631 +- 1.315 | 4.862 +- 1.292 | 5.273 +- 1.231 | 3.303 +- 1.421 | 0.98 (0.96 to 1.00) |
| log no floor | 185 | 0.53 | 0.979 +- 0.097 | 0.731 +- 0.099 | 0.650 +- 0.102 | 0.372 +- 0.085 | 0.402 +- 0.116 | 0.99 (0.98 to 1.00) |
| V no floor | 185 | 0.42 | 9.994 +- 1.519 | 7.707 +- 1.488 | 5.561 +- 1.399 | 5.765 +- 1.327 | 3.574 +- 1.504 | 0.99 (0.96 to 1.00) |

Cosine between the latent directions of the four fits (log all, V all, log no floor, V no floor): 1.00 0.99 1.00 0.99; 0.99 1.00 0.98 1.00; 1.00 0.98 1.00 0.99; 0.99 1.00 0.99 1.00.

Proposal direction u = log fit without the floor draws, g = sum_j (beta_j / sd_j) dparam_j / dz, u = g / |g|. Squared weight of u by group: bias 0.45, spread 0.17, tail 0.22, skew 0.08, rho 0.08. Largest |u| components: bias z2 +0.44, bias z0 +0.38, tail z0 +0.33, rho z0 +0.29, bias z5 +0.22, tail z1 +0.20.

## Step 2: proposals

(a) mixture 0.5 N(0, I) + 0.5 N(delta u, I + (kappa^2 - 1) u u^T), delta = 1, kappa = 1.5. (b) N(0, kappa^2 I) in D = 45: E_q[w^2] = (kappa / sqrt(2 - 1 / kappa^2))^D, so ESS/n collapses quickly; kappa = largest of the grid with overall ESS/n >= 0.25 (100000 draws of z, no OPF). Surrogate: log(V - 31.9) = a + 1.415 (u.z) + noise (sd 1.273, floor draws excluded); its P(V > 60) under q over p is the tail column.

| kappa | ESS/n | max weight share | surrogate P(V>60) q / p |
|---|---|---|---|
| 1.05 | 0.822 | 3.8e-05 | 1.11 |
| 1.10 | 0.503 | 0.00013 | 1.22 |
| 1.15 | 0.249 | 0.00042 | 1.34 |
| 1.20 | 0.106 | 0.0022 | 1.46 |
| 1.25 | 0.039 | 0.0054 | 1.58 |
| 1.30 | 0.018 | 0.0078 | 1.71 |
| 1.35 | 0.007 | 0.015 | 1.83 |
| 1.40 | 0.003 | 0.031 | 1.97 |
| 1.45 | 0.001 | 0.065 | 2.10 |
| 1.50 | 0.000 | 0.17 | 2.23 |

Chosen kappa = 1.1.

At the drawn z (before any OPF): mixture ESS/n 0.835, max weight share 0.007; inflated ESS/n 0.572, max weight share 0.022. The mixture's density at the plain draws: share of the 1000 plain draws with u.z > 1: 0.158 vs mixture draws 0.360, inflated 0.205.

## Step 3: toy validation (no OPF)

V = 32 + exp(0.7 u.z) with the real u and D = 45 (u.z ~ N(0,1) under p), 40000 draws per proposal, bootstrap se (200). Exact: lognormal mean, variance, P(V > 36), 95% quantile; sigma_dist here is the variance (inner se = 0). The weights are self-normalized, so a rejection region (zero weight) is covered; tests/test_outer_is.py checks a truncated nominal.

| proposal | ESS/n | target | estimate | se | exact | z |
|---|---|---|---|---|---|---|
| mixture | 0.852 | E[V] | 33.28 | 0.0043 | 33.28 | +0.3 |
| mixture | 0.852 | var(V) | 1.028 | 0.0077 | 1.032 | -0.5 |
| mixture | 0.852 | P(V>36) | 0.02383 | 0.00043 | 0.02383 | +0.0 |
| mixture | 0.852 | q95(V) | 35.15 | 0.017 | 35.16 | -0.9 |
| inflated | 0.499 | E[V] | 33.28 | 0.0064 | 33.28 | +0.6 |
| inflated | 0.499 | var(V) | 1.046 | 0.026 | 1.032 | +0.5 |
| inflated | 0.499 | P(V>36) | 0.02432 | 0.00093 | 0.02383 | +0.5 |
| inflated | 0.499 | q95(V) | 35.19 | 0.024 | 35.16 | +1.2 |

## Step 4: OPF runs

R = 250 inner samples per draw, one OPF solve per sample; 1000 plain, 200 mixture, 200 inflated draws (c0 = 34.99 $/MWh). V in $/day per MWh; sigma_dist = sqrt(weighted var(V) - weighted mean of V_se^2) (V_se: bootstrap over the inner samples, 200). se: weighted bootstrap over draws (1000, self-normalized within each resample). z = (estimate - reference) / sqrt(se^2 + se_ref^2); the reference is the 1000-draw plain run; for plain (first 200), which is a subset of it, the reference is the other 800 plain draws, so z is independent.

| method | draws | solves | E[V] | sigma_dist | P(V>60) | q95(V) |
|---|---|---|---|---|---|---|
| plain (all) | 1000 | 250000 | 44.68 +- 0.71 | 15.25 +- 1.5 | 0.209 +- 0.013 | 98.4 +- 6.8 |
| plain (first 200) | 200 | 50000 | 43.41 +- 1.5 (z -0.9) | 13.61 +- 2.1 (z -0.7) | 0.185 +- 0.027 (z -1.0) | 98.61 +- 11 (z +0.1) |
| plain (rest) | 800 | 200000 | 45 +- 0.85 | 15.64 +- 1.9 | 0.215 +- 0.015 | 97.18 +- 8 |
| mixture | 200 | 50000 | 43.81 +- 1.3 (z -0.6) | 15.18 +- 2.8 (z -0.0) | 0.2112 +- 0.029 (z +0.1) | 80.01 +- 5.1 (z -2.2) |
| inflated | 200 | 50000 | 44.84 +- 1.9 (z +0.1) | 17.86 +- 4.6 (z +0.5) | 0.2015 +- 0.037 (z -0.2) | 86.71 +- 12 (z -0.9) |

Variance ratio (se of plain first 200 / se)^2, equal solves: mixture E[V] 1.30, sigma_dist 0.54, P(V>60) 0.86, q95(V) 4.88; inflated E[V] 0.62, sigma_dist 0.21, P(V>60) 0.53, q95(V) 0.95.

| method | ESS/n | max weight share | rho draws clipped | V > 60 draws | wall s |
|---|---|---|---|---|---|
| plain | 1.000 | 0.001 | 3 | 209 | 811 |
| mixture | 0.835 | 0.007 | 0 | 67 | 187 |
| inflated | 0.572 | 0.022 | 1 | 49 | 215 |

Total wall time 1275 s, 350000 OPF solves, workers 4.
