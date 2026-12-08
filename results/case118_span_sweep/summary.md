# Delta band against the distance scale of the load-error correlation (118-bus, Gaussian)

n = 100,000 samples per span, common random numbers (seed 20268000); prices $/MWh, loads MW. Model as `case118_nested.py --buses all` (tracked bias Delta_b 0.299 (zones pooled, single hour: Cov(b) = Delta_b^2 C), spread Delta_s 0.179 (per zone) with between-zone r 0.074, rho Fisher z 0.113 scaled); only the span (largest load-bus distance, km) changes, d0 = 326 km. B = total band, n* = (sigma_Q / B)^2. Total-load sd ratio is against independent buses.

## E[λ49]

| span (km) | mean off-diag rho | total sd (MW) | ratio | Q0 | sigma_Q | B ± se | B bias | B spread | B rho | n* | dQ/dlog span (LR) | dQ/dlog span (three-point FD) | solves | wall (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 0.038 | 144.5 | 2.31 | 29.11 ± 0.011 | 3.482 | 0.9235 ± 0.0033 | 0.9216 | 0.05091 | 0.02885 | 14 | -0.07807 ± 0.0033 | - | 438 | 46 |
| 330 | 0.035 | 140.2 | 2.24 | 29.08 ± 0.011 | 3.448 | 0.9143 ± 0.0033 | 0.9124 | 0.05102 | 0.02998 | 14 | -0.09938 ± 0.0039 | -0.107 ± 0.0046 | 444 | 46 |
| 502 | 0.030 | 131.7 | 2.11 | 29.03 ± 0.011 | 3.384 | 0.8967 ± 0.0032 | 0.8946 | 0.05027 | 0.03256 | 14 | -0.1391 ± 0.005 | -0.1384 ± 0.0046 | 449 | 45 |
| 730 | 0.024 | 122.1 | 1.95 | 28.97 ± 0.01 | 3.305 | 0.8744 ± 0.0032 | 0.8723 | 0.04807 | 0.03551 | 14 | -0.1785 ± 0.0059 | -0.1776 ± 0.0055 | 442 | 45 |
| 1000 | 0.019 | 112.6 | 1.80 | 28.91 ± 0.01 | 3.227 | 0.8519 ± 0.0031 | 0.8498 | 0.04623 | 0.03953 | 14 | -0.2127 ± 0.0066 | - | 445 | 45 |

## P(λ49>35)

| span (km) | mean off-diag rho | total sd (MW) | ratio | Q0 | sigma_Q | B ± se | B bias | B spread | B rho | n* | dQ/dlog span (LR) | dQ/dlog span (three-point FD) | solves | wall (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 0.038 | 144.5 | 2.31 | 0.06167 ± 0.00076 | 0.2406 | 0.03862 ± 0.00048 | 0.03646 | 0.01161 | 0.00529 | 39 | -0.0144 ± 0.00033 | - | 438 | 46 |
| 330 | 0.035 | 140.2 | 2.24 | 0.05696 ± 0.00073 | 0.2318 | 0.03643 ± 0.00048 | 0.03425 | 0.01118 | 0.005365 | 40 | -0.01786 ± 0.00039 | -0.01837 ± 0.00056 | 444 | 46 |
| 502 | 0.030 | 131.7 | 2.11 | 0.04836 ± 0.00068 | 0.2145 | 0.03227 ± 0.00046 | 0.03007 | 0.01034 | 0.005494 | 44 | -0.02355 ± 0.00051 | -0.02409 ± 0.00056 | 449 | 45 |
| 730 | 0.024 | 122.1 | 1.95 | 0.03814 ± 0.00061 | 0.1915 | 0.02698 ± 0.00044 | 0.02481 | 0.00906 | 0.005472 | 50 | -0.02742 ± 0.00061 | -0.02714 ± 0.00064 | 442 | 45 |
| 1000 | 0.019 | 112.6 | 1.80 | 0.02964 ± 0.00054 | 0.1696 | 0.02228 ± 0.00042 | 0.02017 | 0.00772 | 0.005442 | 58 | -0.02913 ± 0.00068 | - | 445 | 45 |

## Comparison with the earlier reference run results/case118_nested/allbus_gauss_B1000

That run used the older hard-coded parameter model (Delta_b 0.23, spread 0.14 r 0.30), so differences are expected and this is not a reproduction check.

| Q | this run B (502.049 km) | earlier reference B | z |
|---|---|---|---|
| E[λ49] | 0.8967 ± 0.0032 | 0.8967 ± 0.0032 | 0.00 |
| P(λ49>35) | 0.0323 ± 0.00046 | 0.0323 ± 0.00046 | 0.00 |

## Derivative check

dQ/dlog span (LR) is the likelihood-ratio derivative from the per-pair correlation scores, dQ/dlog d0 is minus it. The finite-difference column is the three-point formula for uneven spacing in log span, applied per sample to the same draws, so its se is from paired differences; it carries curvature error as the spans differ by a factor 1.3 to 1.5. Over the 6 interior (span, statistic) pairs, the largest |z| between the two, with se combined as sqrt(se_LR^2 + se_FD^2) (conservative, the two share draws), is 1.27 (E[λ49] at 330 km).

## Cost

Region look-ups in calls of 10,000 samples, a fresh region table per span. OPF solves per span: 250 km 438, 330 km 444, 502 km 449, 730 km 442, 1000 km 445 (total 2218). Wall time per span (s, in the parquet): 46, 46, 45, 45, 45.
