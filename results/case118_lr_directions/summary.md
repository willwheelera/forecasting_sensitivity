# Additive parameter band by one-direction likelihood-ratio reweighting, 118-bus Gaussian model

N = 10000 load-error samples at theta0 (seed 20272000); errors in MW, prices $/MWh. Quantities: E[lambda_49] ($/MWh), P(lambda_49 > 35). Parameter covariances: bias Delta_b^2 C (Delta_b 0.2988); log s Delta_s^2 ((1 - r) I + r 11^T) (0.1793, r 0.0738); Fisher z_ij D ((1 - c) I + c 11^T) D, D = diag(Delta_z a_i a_j) (0.1126, c 0.2912, rho = tanh z; cn.grid_reference_changes()). Groups independent. Eigen-directions of each covariance (the 98 non-common spread directions are degenerate, so their basis is arbitrary; the additive band depends on it through the interactions it leaves out).

Seeds: base sample 20272000; common spread mode direct sets 20273000 + node index (0..4); top bias direction direct sets 20274000 + node index; bootstrap 20275000 (100 replicates over the base samples). Nodes z = -2.8570, -1.3556, 0.0000, 1.3556, 2.8570 (probabilists' Gauss-Hermite, weights 0.0113, 0.2221, 0.5333, 0.2221, 0.0113).

Additive band = sqrt(sum_k V_k corrected), V_k = Var over z_k of f along direction k, minus tr(A Cov) of the node estimates (delta-method influence of the self-normalised means). Groups added in variance. The common spread mode uses the direct values; correlation directions beyond the top K enter linearly (sum of noise-corrected linear contributions of the rest; E: -4.24e-07, P: 7.18e-08). Correlation K (99% of linear B^2): 1 for E, 1 for P; 1 directions used for both. Interaction terms are not in the additive band. se of the additive band: bootstrap over the base samples with the correction recomputed in each replicate (each direct set resampled independently; the linear remainder held fixed).

## E[lambda_49] ($/MWh)

| group | additive band | se | linear band (B) | additive^2 - linear^2 | min ESS (direction, node z) |
|---|---|---|---|---|---|
| bias | 0.8708 | 0.0095 | 0.8863 | -0.0271 | 4407 (bias 66, z -2.86) |
| spread | 0.06561 | 0.014 | 0.03673 | +0.00296 | 3039 (spread 75, z -2.86) |
| rho | 0.03536 | 0.0029 | 0.0353 | +3.83e-06 | 9655 (rho 0, z -2.86) |
| **total** | 0.874 | 0.0095 | 0.8877 | -0.0242 | |
| nested sigma_I | 0.6914 | 0.016 | | | |
| delta B (case118_nested) | 0.68 | 0.0026 | | | |

## P(lambda_49 > 35)

| group | additive band | se | linear band (B) | additive^2 - linear^2 | min ESS (direction, node z) |
|---|---|---|---|---|---|
| bias | 0.03357 | 0.0015 | 0.03027 | +0.000211 | 4407 (bias 66, z -2.86) |
| spread | 0.01029 | 0.00085 | 0.008819 | +2.81e-05 | 3039 (spread 75, z -2.86) |
| rho | 0.005628 | 0.00032 | 0.005646 | -2.06e-07 | 9655 (rho 0, z -2.86) |
| **total** | 0.03556 | 0.0015 | 0.03203 | +0.000239 | |
| nested sigma_I | 0.02716 | 0.00084 | | | |
| delta B (case118_nested) | 0.0248 | 0.00043 | | | |

The spread gap between the additive and linear bands is within noise: the linear slope along the common spread mode is estimated with large relative se (about 0.047 +- 0.037 for E on the reference run), so additive^2 - linear^2 is not evidence of curvature.

Nested sigma_I: results/case118_nested/allbus_gauss_B1000/compare.parquet (variant 'all', sigI; also quoted in results/case118_lr_reweight/summary.md). Delta B: results/case118_nested/allbus_gauss_B1000/delta.parquet (group 'all', B). The linear band column here is recomputed on this run's base sample (`case118_nested.group_band`, noise corrected; total = sqrt of the sum of group B^2).

Raw (uncorrected) additive band, E / P: 0.8828 / 0.03561 (reweighted directions only, no direct mode, no remainder); subtracted noise 0.0189 / 8.09e-05 (variance units).

## Direct sampling against reweighting

F = mean of f at node z (raw, not differences). se_rw: delta-method se of the self-normalised mean; se_dir: sample se of N = 10000 fresh samples. Bias direction k = 0; common spread mode lam = 0.2648.

| check | q | z | F reweight | se_rw | F direct | se_dir | ESS |
|---|---|---|---|---|---|---|---|
| spread_common | E[lambda_49] ($/MWh) | -2.857 | 28.691 | 0.11 | 28.894 | 0.032 | 549 |
| spread_common | E[lambda_49] ($/MWh) | -1.356 | 28.975 | 0.048 | 28.949 | 0.033 | 4425 |
| spread_common | E[lambda_49] ($/MWh) | +0.000 | 29.065 | 0.034 | 29.074 | 0.034 | 10000 |
| spread_common | E[lambda_49] ($/MWh) | +1.356 | 29.128 | 0.068 | 29.128 | 0.035 | 3203 |
| spread_common | E[lambda_49] ($/MWh) | +2.857 | 29.574 | 0.38 | 29.14 | 0.035 | 182 |
| spread_common | P(lambda_49 > 35) | -2.857 | 0.020338 | 0.0028 | 0.0272 | 0.0016 | 549 |
| spread_common | P(lambda_49 > 35) | -1.356 | 0.037252 | 0.0023 | 0.0366 | 0.0019 | 4425 |
| spread_common | P(lambda_49 > 35) | +0.000 | 0.0489 | 0.0022 | 0.048 | 0.0021 | 10000 |
| spread_common | P(lambda_49 > 35) | +1.356 | 0.062882 | 0.0061 | 0.0617 | 0.0024 | 3203 |
| spread_common | P(lambda_49 > 35) | +2.857 | 0.12752 | 0.046 | 0.0692 | 0.0025 | 182 |
| bias_top | E[lambda_49] ($/MWh) | -2.857 | 27.092 | 0.022 | 27.024 | 0.024 | 4940 |
| bias_top | E[lambda_49] ($/MWh) | -1.356 | 28.011 | 0.028 | 27.988 | 0.03 | 8529 |
| bias_top | E[lambda_49] ($/MWh) | +0.000 | 29.065 | 0.034 | 29.035 | 0.034 | 10000 |
| bias_top | E[lambda_49] ($/MWh) | +1.356 | 30.26 | 0.04 | 30.214 | 0.036 | 8504 |
| bias_top | E[lambda_49] ($/MWh) | +2.857 | 31.623 | 0.05 | 31.606 | 0.034 | 4846 |
| bias_top | P(lambda_49 > 35) | -2.857 | 0.006827 | 0.00034 | 0.0062 | 0.00078 | 4940 |
| bias_top | P(lambda_49 > 35) | -1.356 | 0.020612 | 0.00095 | 0.019 | 0.0014 | 8529 |
| bias_top | P(lambda_49 > 35) | +0.000 | 0.0489 | 0.0022 | 0.0465 | 0.0021 | 10000 |
| bias_top | P(lambda_49 > 35) | +1.356 | 0.1024 | 0.0044 | 0.1031 | 0.003 | 8504 |
| bias_top | P(lambda_49 > 35) | +2.857 | 0.20133 | 0.0083 | 0.1937 | 0.004 | 4846 |

## ESS by group (min over the 5 nodes of each direction)

| group | directions | min | median | direction at min |
|---|---|---|---|---|
| bias | 99 | 4407 | 4770 | 66 (lam 0.0849) |
| spread | 99 | 182 | 5737 | 0 (lam 0.265) |
| rho | 1 | 9655 | 9655 | 0 (lam 0.0588) |

Directions whose correlation matrix at a node was not positive definite: 0.

## Run

OPF solves: base 163; direct sets 1797 (spread common 965, bias top 832); total 1960. The reweighting and bootstrap need no further solves. Wall time 36 s (bootstrap 14 s). The linear algebra (eigh, matrix products) ran multi-threaded.

Files: directions.parquet (per direction and statistic: lam, linear g and c, V_raw, V_noise, V_corr, ESS, node differences), direct_check.parquet, bootstrap.parquet, samples_f.parquet (per-sample prices of the base and direct sets).
