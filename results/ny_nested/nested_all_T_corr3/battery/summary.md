# Battery threshold strategy, NY bus 1486 (nested_all_T_corr3)

1 MWh battery, N = 4 hours, sells in the first hour with lambda > c, else at the end at b = 32 $/MWh. Hours are treated as independent draws of the one-hour price (approximation). R(c) = q T + (1 - q) b in $/day per MWh, q = 1 - (1 - P(lambda > c))^N, T = E[lambda | lambda > c]; inner-IS weights applied. Thresholds: the 306 distinct theta0 price levels between the median and 0.999 quantile (32.30 to 239.49 $/MWh), strict exceedance.
Bootstrap of the inner samples: 200 resamples per draw, seed 20261540.
Prices capped at VOLL = 2000 $/MWh (min(lambda, VOLL) of the saved raw samples, recomputed 2026-12-09, 0 solves).

- theta0: best c = 34.62 $/MWh, R = 39.776 $/day. R at c_alt = 33.22: 39.770.
- 100 draws: best c quantiles (5, 50, 95%): [32.3  33.22 40.37] $/MWh; R at own best c: mean 45.304, sd 21.547.
- Share of draws whose best c differs from the theta0 best: 1.000 +- 0.000.
- Compared pair: c0 = 34.62 (theta0 best) vs c_alt = 33.22 (the median draw's best, or the most frequent differing best if that equals c0). theta0 prefers c0 by 0.006 $/day.
- Share of draws where the order flips (R_d(c_alt) > R_d(c0)): 0.420 +- 0.049.
- Median inner se of R_d(c_alt) - R_d(c0): 0.017 $/day; median |difference| 0.017.
- Draws whose difference exceeds 2 inner se (not inner noise): 0.070 +- 0.026; of the flips, 40 of 42 are within 2 inner se.

## Commit at K $/day vs keep (hours 16-19, threshold strategy at c0)

c0 = 34.62 $/MWh (best at theta0). Keep pays V(theta) = R_theta(c0); commit pays K. theta0: V0 = 39.78 +- 0.63 (bootstrap over 100000 theta0 samples). Draw average of V over B = 100 draws: 45.09 +- 2.13; draw sd 21.26, q05/q50/q95 [32.0, 36.0, 92.8]. Inner noise: median se of V_d 2.21 (bootstrap over inner samples).
- Flip point at theta0: K0 = V0 = 39.78. Share of draws with V_d > K0 (keep preferred): 0.440 +- 0.050; of these, 10 exceed K0 by more than 2 inner se.
- K_mid = (V0 + draw average) / 2 = 42.43: theta0 says commit; share of draws with V_d > K_mid (keep preferred): 0.360 +- 0.048 (binomial se; ignores that K_mid depends on the draw average); more than 2 inner se above: 8 of 36.

With and without the method (all in $/day per MWh):

- Single assumed distribution (theta0): V0 = 39.78; sampling se of V0 with n = 100000 samples is 0.63. Per-day payoff sd (one day of the N-hour strategy, not an hour-pooled sample): 106.7 +- 5.6.
- Nested, parameter uncertainty (outer sd of V over draws, inner noise subtracted): sigma_dist = 19.32 +- 2.97 (bootstrap over draws).
- n* = n0 V0_se^2 / sigma_dist^2 = 108 hour-pooled samples (5-95% bootstrap interval 72 to 206; sqrt(n*) = 10.4). With n* hour-pooled theta0 samples the sampling se of V0 equals sigma_dist.
Bootstrap seed 20261541, 1000 resamples of draws; theta0 resamples 200; n* interval from the sigma_dist bootstrap only.
