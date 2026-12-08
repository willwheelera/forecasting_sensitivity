# Battery threshold strategy, NY bus 1486 (nested_all_T_corr3)

1 MWh battery, N = 4 hours, sells in the first hour with lambda > c, else at the end at b = 32 $/MWh. Hours are treated as independent draws of the one-hour price (approximation). R(c) = q T + (1 - q) b in $/day per MWh, q = 1 - (1 - P(lambda > c))^N, T = E[lambda | lambda > c]; inner-IS weights applied. Thresholds: the 306 distinct theta0 price levels between the median and 0.999 quantile (32.30 to 239.49 $/MWh), strict exceedance.
Bootstrap of the inner samples: 200 resamples per draw, seed 20261540.

- theta0: best c = 34.99 $/MWh, R = 40.169 $/day. R at c_alt = 33.22: 40.161.
- 100 draws: best c quantiles (5, 50, 95%): [32.3  33.22 43.61] $/MWh; R at own best c: mean 46.025, sd 22.876.
- Share of draws whose best c differs from the theta0 best: 1.000 +- 0.000.
- Compared pair: c0 = 34.99 (theta0 best) vs c_alt = 33.22 (the median draw's best, or the most frequent differing best if that equals c0). theta0 prefers c0 by 0.008 $/day.
- Share of draws where the order flips (R_d(c_alt) > R_d(c0)): 0.420 +- 0.049.
- Median inner se of R_d(c_alt) - R_d(c0): 0.018 $/day; median |difference| 0.018.
- Draws whose difference exceeds 2 inner se (not inner noise): 0.080 +- 0.027; of the flips, 39 of 42 are within 2 inner se.

## Commit at K $/day vs keep (hours 16-19, threshold strategy at c0)

c0 = 34.99 $/MWh (best at theta0). Keep pays V(theta) = R_theta(c0); commit pays K. theta0: V0 = 40.17 +- 0.68 (bootstrap over 100000 theta0 samples). Draw average of V over B = 100 draws: 45.80 +- 2.26; draw sd 22.56, q05/q50/q95 [32.0, 36.0, 96.4]. Inner noise: median se of V_d 2.21 (bootstrap over inner samples).
- Flip point at theta0: K0 = V0 = 40.17. Share of draws with V_d > K0 (keep preferred): 0.440 +- 0.050; of these, 10 exceed K0 by more than 2 inner se.
- K_mid = (V0 + draw average) / 2 = 42.98: theta0 says commit; share of draws with V_d > K_mid (keep preferred): 0.360 +- 0.048 (binomial se; ignores that K_mid depends on the draw average); more than 2 inner se above: 7 of 36.

With and without the method (all in $/day per MWh):

- Single assumed distribution (theta0): V0 = 40.17; sampling se of V0 with n = 100000 samples is 0.68. Per-day payoff sd (one day of the N-hour strategy, not an hour-pooled sample): 113.9 +- 6.1.
- Nested, parameter uncertainty (outer sd of V over draws, inner noise subtracted): sigma_dist = 20.48 +- 3.15 (bootstrap over draws).
- n* = n0 V0_se^2 / sigma_dist^2 = 110 hour-pooled samples (5-95% bootstrap interval 74 to 212; sqrt(n*) = 10.5). With n* hour-pooled theta0 samples the sampling se of V0 equals sigma_dist.
Bootstrap seed 20261541, 1000 resamples of draws; theta0 resamples 200; n* interval from the sigma_dist bootstrap only.
