# Likelihood-ratio reweighting from one proposal, 118-bus Gaussian model

Proposal N(0, s^2 C0), C0 the base covariance (MW^2), N = 10000 load samples per s, errors in MW, prices $/MWh. Targets: the 1000 theta draws of results/case118_nested/allbus_gauss_B1000 (variant 'all'; regenerated from theta seed 20268100, checked equal to its draws.parquet in the bias columns). Error dimension d = 99 (loaded buses). Seeds: proposal samples 20272000 + index of s in (1.0, 1.1, 1.2, 1.3); weight-only check 20272100 + index.

## ESS of the reweighting, over the 1000 theta draws (ESS = (sum w)^2 / sum w^2, of N)

| s | ESS median | ESS p5 | ESS min | max normalised weight (max over draws) | median max weight | OPF solves |
|---|---|---|---|---|---|---|
| 1.0 | 11.2 | 1.9 | 1.03 | 0.987 | 0.235 | 163 |
| 1.1 | 10.8 | 1.9 | 1.03 | 0.986 | 0.237 | 255 |
| 1.2 | 7.4 | 1.5 | 1.01 | 0.996 | 0.292 | 415 |
| 1.3 | 4.8 | 1.3 | 1.00 | 0.998 | 0.389 | 596 |

OPF solves: Walk solves for this s on a region table shared across s (regions found at smaller s are reused; count includes the forecast solve).

## Weight-only check: E_q[w^2], target = base, proposal N(0, s^2 C0)

N = 1000000 samples; se is the sample se of w^2 (heavy right tail, so the observed value runs low once E[w^4] is large). Prediction (s^2 / sqrt(2 s^2 - 1))^d.

| s | observed E[w^2] | se | predicted d = 99 | predicted d = 118 | N / E[w^2] observed |
|---|---|---|---|---|---|
| 1.0 | 1 | 0 | 1 | 1 | 1000000 |
| 1.05 | 1.539 | 0.0028 | 1.537 | 1.669 | 649841 |
| 1.1 | 4.535 | 0.042 | 4.544 | 6.077 | 220524 |
| 1.15 | 20.04 | 0.81 | 20.8 | 37.23 | 49900 |
| 1.2 | 114.7 | 14 | 128 | 324.7 | 8717 |
| 1.25 | 533.6 | 1.1e+02 | 963.6 | 3602 | 1874 |
| 1.3 | 1585 | 3.5e+02 | 8322 | 4.705e+04 | 631 |

## Band over theta draws: sd of the reweighted estimate over k

raw = sd_k(Qhat_k); corrected = sqrt(var_k(Qhat_k) - mean_k(noise_k)) with noise_k = sum_i wn_i^2 (f_i - Qhat_k)^2 (delta-method variance of the self-normalised mean, ignores the weight-estimation bias). se of raw by sqrt(1/(2(K-1))) approximation, K = 1000. Nested and delta: results/case118_nested/allbus_gauss_B1000 (nested sigma_I, N = 1000 x 1000 = 1e6 samples; delta B, 1e5 samples), same seeds as that run.

| quantity | s | raw sd | corrected sd | mean noise var | median ESS |
|---|---|---|---|---|---|
| E[lambda_49] ($/MWh) | 1.0 | 1.509 +- 0.034 | 1.258 | 0.694 | 11.2 |
| E[lambda_49] ($/MWh) | 1.1 | 1.529 +- 0.034 | 1.287 | 0.682 | 10.8 |
| E[lambda_49] ($/MWh) | 1.2 | 1.608 +- 0.036 | 1.35 | 0.761 | 7.4 |
| E[lambda_49] ($/MWh) | 1.3 | 1.98 +- 0.044 | 1.71 | 0.996 | 4.8 |
| E[lambda_49] ($/MWh) | nested sigma_I | 0.8948 +- 0.02 | | | |
| E[lambda_49] ($/MWh) | delta B | 0.8967 +- 0.0032 | | | |
| P(lambda_49 > 35) | 1.0 | 0.1054 +- 0.0024 | 0.08811 | 0.00334 | 11.2 |
| P(lambda_49 > 35) | 1.1 | 0.09037 +- 0.002 | 0.06869 | 0.00345 | 10.8 |
| P(lambda_49 > 35) | 1.2 | 0.09853 +- 0.0022 | 0.08074 | 0.00319 | 7.4 |
| P(lambda_49 > 35) | 1.3 | 0.1204 +- 0.0027 | 0.1037 | 0.00374 | 4.8 |
| P(lambda_49 > 35) | nested sigma_I | 0.03726 +- 0.0013 | | | |
| P(lambda_49 > 35) | delta B | 0.03227 +- 0.00046 | | | |

## Run

| s | seed | OPF solves | regions visited | time (s) |
|---|---|---|---|---|
| 1.0 | 20272000 | 163 | 112 | 5 |
| 1.1 | 20272001 | 255 | 174 | 5 |
| 1.2 | 20272002 | 415 | 290 | 5 |
| 1.3 | 20272003 | 596 | 417 | 6 |

Files: draws.parquet (s, draw, ess, ess_frac, max_w, E_hat, P_hat, E_noise, P_noise), weight_check.parquet.
