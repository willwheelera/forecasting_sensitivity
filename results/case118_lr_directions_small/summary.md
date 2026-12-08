# Additive parameter band by one-direction likelihood-ratio reweighting, 118-bus Gaussian model

N = 2000 load-error samples at theta0 (seed 20272000); errors in MW, prices $/MWh. Quantities: E[lambda_49] ($/MWh), P(lambda_49 > 35). Parameter covariances: bias Delta_b^2 C (Delta_b 0.23); log s Delta_s^2 ((1 - r) I + r 11^T) (0.14, r 0.30); Fisher z_ij D ((1 - c) I + c 11^T) D, D = diag(Delta_z a_i a_j) (0.118, c 0.328, rho = tanh z). Groups independent. Eigen-directions of each covariance (the 98 non-common spread directions are degenerate, so their basis is arbitrary; the additive band depends on it through the interactions it leaves out).

Seeds: base sample 20272000; common spread mode direct sets 20273000 + node index (0..4); top bias direction direct sets 20274000 + node index; bootstrap 20275000 (10 replicates over the base samples). Nodes z = -2.8570, -1.3556, 0.0000, 1.3556, 2.8570 (probabilists' Gauss-Hermite, weights 0.0113, 0.2221, 0.5333, 0.2221, 0.0113).

Additive band = sqrt(sum_k V_k corrected), V_k = Var over z_k of f along direction k, minus tr(A Cov) of the node estimates (delta-method influence of the self-normalised means). Groups added in variance. The common spread mode uses the direct values; correlation directions beyond the top K enter linearly (sum of noise-corrected linear contributions of the rest; E: 1.41e-05, P: 1.55e-07). Correlation K (99% of linear B^2): 4 for E, 1 for P; 4 directions used for both. Interaction terms are not in the additive band. se of the additive band: bootstrap over the base samples with the correction recomputed in each replicate (direct values and the linear remainder held fixed).

## E[lambda_49] ($/MWh)

| group | additive band | se | linear band (B) | additive^2 - linear^2 | min ESS (direction, node z) |
|---|---|---|---|---|---|
| bias | 0.659 | 0.022 | 0.6651 | -0.00798 | 1212 (bias 52, z -2.86) |
| spread | 0.08158 | 0.031 | 0 | +0.014 | 1282 (spread 97, z -2.86) |
| rho | 0.04592 | 0.0091 | 0.04588 | +3.45e-06 | 1883 (rho 0, z -2.86) |
| **total** | 0.6657 | 0.024 | 0.6611 | +0.00603 | |
| nested sigma_I | 0.6914 | 0.016 | | | |
| delta B (case118_nested) | 0.68 | 0.0026 | | | |

## P(lambda_49 > 35)

| group | additive band | se | linear band (B) | additive^2 - linear^2 | min ESS (direction, node z) |
|---|---|---|---|---|---|
| bias | 0.02533 | 0.0033 | 0.0238 | +7.52e-05 | 1212 (bias 52, z -2.86) |
| spread | 0.01478 | 0.00058 | 0.0162 | -4.38e-05 | 1282 (spread 97, z -2.86) |
| rho | 0.00718 | 0.0011 | 0.007223 | -6.24e-07 | 1883 (rho 0, z -2.86) |
| **total** | 0.03019 | 0.0031 | 0.02968 | +3.08e-05 | |
| nested sigma_I | 0.02716 | 0.00084 | | | |
| delta B (case118_nested) | 0.0248 | 0.00043 | | | |

Nested sigma_I: results/case118_nested/allbus_gauss_B1000/compare.parquet (variant 'all', sigI; also quoted in results/case118_lr_reweight/summary.md). Delta B: results/case118_nested/allbus_gauss_B1000/delta.parquet (group 'all', B). The linear band column here is recomputed on this run's base sample (`case118_nested.group_band`, noise corrected; total = sqrt of the sum of group B^2).

Raw (uncorrected) additive band, E / P: 0.695 / 0.03041 (reweighted directions only, no direct mode, no remainder); subtracted noise 0.0477 / 0.000216 (variance units).

## Direct sampling against reweighting

F = mean of f at node z (raw, not differences). se_rw: delta-method se of the self-normalised mean; se_dir: sample se of N = 2000 fresh samples. Bias direction k = 0; common spread mode lam = 0.5958.

| check | q | z | F reweight | se_rw | F direct | se_dir | ESS |
|---|---|---|---|---|---|---|---|
| spread_common | E[lambda_49] ($/MWh) | -2.857 | 28.441 | 0.42 | 28.883 | 0.069 | 24 |
| spread_common | E[lambda_49] ($/MWh) | -1.356 | 28.948 | 0.15 | 28.84 | 0.071 | 390 |
| spread_common | E[lambda_49] ($/MWh) | +0.000 | 29.021 | 0.075 | 29.089 | 0.074 | 2000 |
| spread_common | E[lambda_49] ($/MWh) | +1.356 | 29.317 | 0.27 | 29.08 | 0.078 | 218 |
| spread_common | E[lambda_49] ($/MWh) | +2.857 | 30.126 | 0.84 | 29.236 | 0.08 | 25 |
| spread_common | P(lambda_49 > 35) | -2.857 | 0.0031631 | 0.0013 | 0.013 | 0.0025 | 24 |
| spread_common | P(lambda_49 > 35) | -1.356 | 0.023101 | 0.004 | 0.0255 | 0.0035 | 390 |
| spread_common | P(lambda_49 > 35) | +0.000 | 0.0485 | 0.0048 | 0.04 | 0.0044 | 2000 |
| spread_common | P(lambda_49 > 35) | +1.356 | 0.095501 | 0.028 | 0.0665 | 0.0056 | 218 |
| spread_common | P(lambda_49 > 35) | +2.857 | 0.18284 | 0.098 | 0.072 | 0.0058 | 25 |
| bias_top | E[lambda_49] ($/MWh) | -2.857 | 27.462 | 0.055 | 27.323 | 0.057 | 1338 |
| bias_top | E[lambda_49] ($/MWh) | -1.356 | 28.217 | 0.065 | 28.138 | 0.067 | 1825 |
| bias_top | E[lambda_49] ($/MWh) | +0.000 | 29.021 | 0.075 | 28.795 | 0.073 | 2000 |
| bias_top | E[lambda_49] ($/MWh) | +1.356 | 29.911 | 0.086 | 29.85 | 0.078 | 1821 |
| bias_top | E[lambda_49] ($/MWh) | +2.857 | 30.951 | 0.1 | 30.874 | 0.077 | 1306 |
| bias_top | P(lambda_49 > 35) | -2.857 | 0.010907 | 0.0012 | 0.007 | 0.0019 | 1338 |
| bias_top | P(lambda_49 > 35) | -1.356 | 0.02494 | 0.0026 | 0.016 | 0.0028 | 1825 |
| bias_top | P(lambda_49 > 35) | +0.000 | 0.0485 | 0.0048 | 0.0355 | 0.0041 | 2000 |
| bias_top | P(lambda_49 > 35) | +1.356 | 0.087357 | 0.0084 | 0.078 | 0.006 | 1821 |
| bias_top | P(lambda_49 > 35) | +2.857 | 0.15354 | 0.014 | 0.1145 | 0.0071 | 1306 |

## ESS by group (min over the 5 nodes of each direction)

| group | directions | min | median | direction at min |
|---|---|---|---|---|
| bias | 99 | 1212 | 1279 | 52 (lam 0.0507) |
| spread | 99 | 24 | 1566 | 0 (lam 0.596) |
| rho | 4 | 1883 | 1994 | 0 (lam 0.115) |

Directions whose correlation matrix at a node was not positive definite: 0.

## Run

OPF solves: base 65; direct sets 677 (spread common 372, bias top 305); total 742. The reweighting and bootstrap need no further solves. Wall time 391 s (bootstrap 0 s). The linear algebra (eigh, matrix products) ran multi-threaded.

Files: directions.parquet (per direction and statistic: lam, linear g and c, V_raw, V_noise, V_corr, ESS, node differences), direct_check.parquet, bootstrap.parquet.
