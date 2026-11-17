# 3-bus toy: distributional sensitivity of the bus-3 LMP

Net load at bus 3 = 200 MW + xi; error std 30 MW.
Breakpoints in net load (MW): 0.0000, 50.0000, 180.0000, 280.0000
Bus-3 LMP on each region ($/MWh): -1000, 0, 20, 80, 1000

## A. Exact expectations and gradients

| error model | E[LMP3] | P(LMP3 = VOLL) | dE/dmu | dE/dstd | dE/dnu (fixed std) |
|---|---|---|---|---|---|
| Gaussian(0, 30) | 68.374 | 0.00383 | 0.9884 | 0.5060 | n/a |
| Student-t nu=4, std 30 | 76.660 | 0.00979 | 1.0167 | 0.5029 | -1.3835 |

All sensitivity is probability flux across the three breakpoints weighted by the price jump; the VOLL jump (920 $/MWh at 280 MW) dominates.

## B. Estimators on real LP solves (N = 2000, Gaussian error model)

| parameter | exact | likelihood ratio | pathwise (IPA) | FD + CRN (h = 3 MW) |
|---|---|---|---|---|
| mu | 0.9884 | 1.0247 ± 0.1346 | 0.0000 | 0.9217 ± 0.1618 |
| std | 0.5060 | 0.5874 ± 0.3768 | 0.0000 | 0.7500 ± 0.2999 |

Pathwise: dLMP/dxi was nonzero on 0 of 2000 samples, so the pathwise gradient is identically zero although the true sensitivity is not.
LP solves used: 2000 for the likelihood ratio (all parameters at once), 8000 for pathwise, 8000 for finite differences.

## C. Relative RMSE vs sample size (300 replications, tabulated price map)

| target | method | N=100 | N=300 | N=1000 | N=3000 | N=10000 | N=30000 |
|---|---|---|---|---|---|---|---|
| Gaussian: dE/dstd | LR + baseline | 2.857 | 1.627 | 0.960 | 0.552 | 0.301 | 0.167 |
| Gaussian: dE/dstd | LR, no baseline | 3.077 | 1.801 | 1.041 | 0.594 | 0.326 | 0.185 |
| Gaussian: dE/dstd | FD + CRN | 2.237 | 1.303 | 0.775 | 0.440 | 0.230 | 0.134 |
| Gaussian: dE/dstd | pathwise | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| Student-t nu=4: dE/dnu at fixed std | LR + baseline | 1.768 | 0.876 | 0.527 | 0.296 | 0.182 | 0.097 |
| Student-t nu=4: dE/dnu at fixed std | LR, no baseline | 1.828 | 0.923 | 0.547 | 0.313 | 0.184 | 0.106 |
| Student-t nu=4: dE/dnu at fixed std | FD + CRN | 3.322 | 1.420 | 0.955 | 0.524 | 0.306 | 0.175 |
| Student-t nu=4: dE/dnu at fixed std | pathwise | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |

FD step: 3.0 MW for std, 0.2 for nu. Columns are samples N: the likelihood ratio uses N OPF solves for all parameters together, central FD uses 2N per parameter. Per solve, FD with common random numbers is competitive for a single smooth location/scale parameter here, but it is biased (O(h^2)), its variance grows like 1/h, it needs a reparameterization of the sampler (inverse CDF for nu), and its cost scales with the number of parameters.

Baseline choice. Var[(lam - b) s] is quadratic in b, minimised at b* = E[lam s^2] / E[s^2]. Per-sample sd of the LR term:

| target | b* ($/MWh) | E[lam] | sd, b = 0 | sd, b = E[lam] | sd, b = b* |
|---|---|---|---|---|---|
| Gaussian: dE/dstd | 172.5 | 68.4 | 17.00 | 15.72 | 14.93 |
| Student-t nu=4: dE/dnu at fixed std | 73.2 | 76.7 | 24.54 | 23.42 | 23.42 |

## D. Solve once, reweight many

20000 OPF solves from a Student-t(nu=3, scale 35) proposal evaluate 38 error models with no further solves.
Gaussian std sweep 10-60 MW: max |error|/se = 1.04, ESS 7221-18929.
Student-t nu sweep 2.5-50 (std 30): max |error|/se = 0.15, ESS 11935-17292.

Direction matters. 300 replications of N = 20000, target t(nu=4, std 30):

| proposal | RMSE of estimate | median reported se | coverage of ±2 se | median ESS |
|---|---|---|---|---|
| t(nu=3, scale 35), heavier | 0.414 | 0.401 | 0.95 | 15892 |
| Gaussian(0, 30), lighter | 4.528 | 1.324 | 0.72 | 17721 |

From a lighter-tailed proposal the weights p/q are unbounded, the variance is infinite, and both the se and the ESS look healthy while the intervals under-cover. Always sample from the heavier-tailed model and reweight toward lighter tails.

## E. KL robustness band around the Gaussian error model

KL(t nu=4 || Gaussian), same variance: 0.0838.
At eta = 0.0838: band = [53.72, 112.57]; small-eta approximation mean ± sqrt(2 eta Var) = [42.44, 94.31]; E under t = 76.66 (inside the band, as it must be).
eta = 0.01: E[LMP3] in [61.82, 79.74] (Gaussian value 68.37)
eta = 0.05: E[LMP3] in [56.48, 99.64] (Gaussian value 68.37)
eta = 0.1: E[LMP3] in [52.60, 118.27] (Gaussian value 68.37)

## F. LMP uncertainty from estimating the error model

Fit (mu, std) of a Gaussian error model from n historical errors; Cov = diag(std^2/n, std^2/(2n)).

| n errors | sd of E[LMP3], delta method | sd, parametric bootstrap |
|---|---|---|
| 30 | 5.757 | 6.786 |
| 90 | 3.324 | 3.584 |
| 365 | 1.651 | 1.625 |

For comparison: sd of the LMP itself = 63.4 $/MWh, and switching the error model from Gaussian to a same-variance t(nu=4) moves E[LMP3] by +8.29 $/MWh.
