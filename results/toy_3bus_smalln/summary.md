# 3-bus toy: where do the estimators break at small N?

Seed 20261028; 1000 replications; n = first n of 1000 draws per replication, 43 values of n from 10 to 1000. Prices from the tabulated map (identical to the LP, checked in toy_3bus). FD steps: 3.0 MW (std), 0.2 (nu). Intervals: estimate ± 1.96 se.

P(error > 80 MW, the VOLL region) under each sampler:
- Gaussian 30: 0.0038
- t4 std 30: 0.0098
- t3 scale 35: 0.0532

Reweighting pairs, chi^2(target || proposal) and the population ESS fraction 1 / (1 + chi^2):
- Gaussian 15 from t3 scale 35: chi^2 = 0.905, ESS/n = 0.525
- Gaussian 30 from t3 scale 35: chi^2 = 0.155, ESS/n = 0.866
- Gaussian 45 from t3 scale 35: chi^2 = 0.062, ESS/n = 0.942
- t4 std 30 from t3 scale 35: chi^2 = 0.259, ESS/n = 0.795
- t4 std 30 from Gaussian 30: chi^2 = inf, ESS/n = 0.000

Shift when no sample lands in the VOLL region R. Given a miss, plain or importance-sampling estimates are unbiased for E_p[lam] - Delta_R, Delta_R = E_p[lam] - (E_p[lam] - lam_R p(R)) / (1 - q(R)), and their se does not see Delta_R. P(miss) = (1 - q(R))^n:
- Gaussian 30 sampled from Gaussian 30: E = 68.37, Delta_R = 3.58 $/MWh (5%); P(miss) at n = 10, 100, 1000: 0.96, 0.68, 0.02
- t4 std 30 sampled from t4 std 30: E = 77.01, Delta_R = 9.13 $/MWh (12%); P(miss) at n = 10, 100, 1000: 0.91, 0.37, 0.00
- Gaussian 15 sampled from t3 scale 35: E = 74.53, Delta_R = -4.19 $/MWh (-6%); P(miss) at n = 10, 100, 1000: 0.58, 0.00, 0.00
- Gaussian 30 sampled from t3 scale 35: E = 68.37, Delta_R = 0.20 $/MWh (0%); P(miss) at n = 10, 100, 1000: 0.58, 0.00, 0.00
- Gaussian 45 sampled from t3 scale 35: E = 94.99, Delta_R = 34.50 $/MWh (36%); P(miss) at n = 10, 100, 1000: 0.58, 0.00, 0.00
- t4 std 30 sampled from t3 scale 35: E = 77.01, Delta_R = 6.02 $/MWh (8%); P(miss) at n = 10, 100, 1000: 0.58, 0.00, 0.00
- t4 std 30 sampled from Gaussian 30: E = 77.01, Delta_R = 9.53 $/MWh (12%); P(miss) at n = 10, 100, 1000: 0.96, 0.68, 0.02

## Relative RMSE and coverage (± binomial se ~ 0.007 near 0.95)

| case | method | n=10 | n=30 | n=100 | n=300 | n=1000 |
|---|---|---|---|---|---|---|
| E, Gaussian 15 | IS from t3 scale 35 | 0.33 / 0.92 | 0.19 / 0.94 | 0.11 / 0.94 | 0.06 / 0.94 | 0.03 / 0.96 |
| E, Gaussian 15 | SNIS from t3 scale 35 | 0.09 / 0.71 | 0.04 / 0.89 | 0.02 / 0.93 | 0.01 / 0.94 | 0.01 / 0.94 |
| E, Gaussian 30 | IS from t3 scale 35 | 0.19 / 0.93 | 0.11 / 0.93 | 0.06 / 0.95 | 0.04 / 0.95 | 0.02 / 0.94 |
| E, Gaussian 30 | SNIS from t3 scale 35 | 0.18 / 0.90 | 0.09 / 0.94 | 0.05 / 0.94 | 0.03 / 0.95 | 0.02 / 0.94 |
| E, Gaussian 30 | direct | 0.28 / 0.93 | 0.17 / 0.93 | 0.10 / 0.83 | 0.05 / 0.80 | 0.03 / 0.92 |
| E, Gaussian 45 | IS from t3 scale 35 | 0.59 / 0.31 | 0.35 / 0.65 | 0.19 / 0.88 | 0.11 / 0.93 | 0.06 / 0.95 |
| E, Gaussian 45 | SNIS from t3 scale 35 | 0.60 / 0.30 | 0.35 / 0.66 | 0.19 / 0.88 | 0.11 / 0.93 | 0.06 / 0.94 |
| E, t4 std 30 | IS from Gaussian 30 | 0.50 / 0.89 | 0.30 / 0.73 | 0.31 / 0.43 | 0.35 / 0.69 | 0.17 / 0.71 |
| E, t4 std 30 | IS from t3 scale 35 | 0.23 / 0.93 | 0.14 / 0.93 | 0.07 / 0.94 | 0.04 / 0.94 | 0.02 / 0.94 |
| E, t4 std 30 | SNIS from Gaussian 30 | 0.38 / 0.83 | 0.27 / 0.44 | 0.24 / 0.31 | 0.23 / 0.69 | 0.14 / 0.72 |
| E, t4 std 30 | SNIS from t3 scale 35 | 0.21 / 0.91 | 0.11 / 0.84 | 0.06 / 0.93 | 0.04 / 0.95 | 0.02 / 0.94 |
| E, t4 std 30 | direct | 0.40 / 0.80 | 0.23 / 0.58 | 0.12 / 0.63 | 0.07 / 0.89 | 0.04 / 0.93 |
| dE/dnu, t4 std 30 | FD + CRN | 9.34 / 0.08 | 4.18 / 0.24 | 2.12 / 0.58 | 1.20 / 0.71 | 0.62 / 0.78 |
| dE/dnu, t4 std 30 | LR + baseline | 3.45 / 0.78 | 2.10 / 0.86 | 1.10 / 0.84 | 0.66 / 0.73 | 0.35 / 0.84 |
| dE/dnu, t4 std 30 | LR, no baseline | 3.66 / 0.92 | 2.33 / 0.96 | 1.22 / 0.94 | 0.74 / 0.87 | 0.40 / 0.89 |
| dE/dstd, Gaussian 30 | FD + CRN | 7.13 / 0.38 | 4.36 / 0.15 | 2.42 / 0.43 | 1.37 / 0.83 | 0.77 / 0.93 |
| dE/dstd, Gaussian 30 | LR + baseline | 8.73 / 0.21 | 5.46 / 0.10 | 3.24 / 0.31 | 1.84 / 0.69 | 0.97 / 0.89 |
| dE/dstd, Gaussian 30 | LR, no baseline | 9.38 / 0.57 | 5.98 / 0.46 | 3.47 / 0.35 | 1.98 / 0.70 | 1.05 / 0.89 |

Cells: relative RMSE / coverage. Columns are samples n; FD + CRN spends 2n price evaluations, the others n.

## Diagnostics for reweighting: median ESS/n, median Pareto k-hat, P(no VOLL sample)

| case | proposal | n=10 | n=30 | n=100 | n=300 | n=1000 |
|---|---|---|---|---|---|---|
| E, Gaussian 15 | t3 scale 35 | 0.54 / nan / 0.63 | 0.53 / -0.20 / 0.23 | 0.53 / -0.95 / 0.01 | 0.53 / -1.39 / 0.00 | 0.53 / -1.56 / 0.00 |
| E, Gaussian 30 | t3 scale 35 | 0.88 / nan / 0.63 | 0.87 / -0.36 / 0.23 | 0.87 / -1.19 / 0.01 | 0.87 / -1.61 / 0.00 | 0.87 / -1.65 / 0.00 |
| E, Gaussian 45 | t3 scale 35 | 0.97 / nan / 0.63 | 0.95 / -0.13 / 0.23 | 0.94 / -0.82 / 0.01 | 0.94 / -1.28 / 0.00 | 0.94 / -1.53 / 0.00 |
| E, t4 std 30 | Gaussian 30 | 0.94 / nan / 0.97 | 0.94 / -0.15 / 0.90 | 0.94 / -0.76 / 0.69 | 0.94 / 0.24 / 0.30 | 0.93 / 0.54 / 0.03 |
| E, t4 std 30 | t3 scale 35 | 0.81 / nan / 0.63 | 0.80 / -0.20 / 0.23 | 0.80 / -0.95 / 0.01 | 0.80 / -1.39 / 0.00 | 0.79 / -1.56 / 0.00 |

k-hat is undefined (nan) below n = 25, where the Pareto tail has fewer than 5 points.

## Normalised error bar sqrt(n)*se: median over replications, and its population value

If se is trustworthy, sqrt(n)*se is already near its population value. While it is still drifting, the samples have not yet seen the regions that set the variance. w_max = sup p/q bounds every weight (1 for direct sampling, inf for a lighter proposal).

| case | method | w_max | population | n=10 | n=30 | n=100 | n=300 | n=1000 |
|---|---|---|---|---|---|---|---|---|
| E, Gaussian 30 | direct | 1.00 | 63.4 | 25.3 | 27.0 | 27.1 | 60.0 | 64.3 |
| E, t4 std 30 | direct | 1.00 | 94.9 | 25.3 | 25.8 | 96.0 | 95.7 | 95.6 |
| E, Gaussian 15 | IS from t3 scale 35 | 2.53 | 78.8 | 79.8 | 78.9 | 78.8 | 78.9 | 78.8 |
| E, Gaussian 15 | SNIS from t3 scale 35 | 2.53 | 16.4 | 13.6 | 16.1 | 16.1 | 16.3 | 16.4 |
| E, Gaussian 30 | IS from t3 scale 35 | 1.27 | 42.1 | 40.6 | 40.3 | 41.4 | 41.9 | 42.0 |
| E, Gaussian 30 | SNIS from t3 scale 35 | 1.27 | 36.1 | 27.9 | 30.2 | 34.8 | 35.6 | 35.8 |
| E, Gaussian 45 | IS from t3 scale 35 | 1.38 | 183.1 | 31.9 | 159.6 | 176.4 | 183.2 | 181.6 |
| E, Gaussian 45 | SNIS from t3 scale 35 | 1.38 | 183.4 | 30.3 | 161.2 | 176.5 | 182.7 | 182.0 |
| E, t4 std 30 | IS from t3 scale 35 | 1.68 | 56.1 | 51.6 | 54.0 | 55.4 | 56.0 | 56.0 |
| E, t4 std 30 | SNIS from t3 scale 35 | 1.68 | 47.7 | 27.3 | 43.4 | 46.2 | 47.6 | 47.4 |
| E, t4 std 30 | IS from Gaussian 30 | inf | inf | 35.2 | 35.1 | 35.5 | 91.3 | 110.3 |
| E, t4 std 30 | SNIS from Gaussian 30 | inf | inf | 22.1 | 22.6 | 23.8 | 85.6 | 105.7 |

## Smallest n with coverage >= 0.90 at that n and every larger n on the grid

| case | method | n* | expected VOLL samples at n* |
|---|---|---|---|
| E, Gaussian 15 | IS from t3 scale 35 | 10 | 0.5 |
| E, Gaussian 15 | SNIS from t3 scale 35 | 50 | 2.7 |
| E, Gaussian 30 | IS from t3 scale 35 | 10 | 0.5 |
| E, Gaussian 30 | SNIS from t3 scale 35 | 10 | 0.5 |
| E, Gaussian 30 | direct | 794 | 3.0 |
| E, Gaussian 45 | IS from t3 scale 35 | 141 | 7.5 |
| E, Gaussian 45 | SNIS from t3 scale 35 | 141 | 7.5 |
| E, t4 std 30 | IS from Gaussian 30 | > 1000 | - |
| E, t4 std 30 | IS from t3 scale 35 | 10 | 0.5 |
| E, t4 std 30 | SNIS from Gaussian 30 | > 1000 | - |
| E, t4 std 30 | SNIS from t3 scale 35 | 50 | 2.7 |
| E, t4 std 30 | direct | 447 | 4.4 |
| dE/dnu, t4 std 30 | FD + CRN | > 1000 | - |
| dE/dnu, t4 std 30 | LR + baseline | > 1000 | - |
| dE/dnu, t4 std 30 | LR, no baseline | > 1000 | - |
| dE/dstd, Gaussian 30 | FD + CRN | 708 | 2.7 |
| dE/dstd, Gaussian 30 | LR + baseline | > 1000 | - |
| dE/dstd, Gaussian 30 | LR, no baseline | > 1000 | - |

Local method for reference: with the three breakpoints known, Eq. (1) is exact at any n; locating them by bisection costs about 30 solves each at 1e-9 MW tolerance.
