# Battery threshold strategy, NY bus 1486 (nested_all_IS_inner)

1 MWh battery, N = 4 hours, sells in the first hour with lambda > c, else at the end at b = 32 $/MWh. Hours are treated as independent draws of the one-hour price (approximation). R(c) = q T + (1 - q) b in $/day per MWh, q = 1 - (1 - P(lambda > c))^N, T = E[lambda | lambda > c]; inner-IS weights applied. Thresholds: the 306 distinct theta0 price levels between the median and 0.999 quantile (32.30 to 239.49 $/MWh), strict exceedance.
Bootstrap of the inner samples: 200 resamples per draw, seed 20261540.

- theta0: best c = 34.99 $/MWh, R = 40.169 $/day. R at c_alt = 33.06: 40.136.
- 100 draws: best c quantiles (5, 50, 95%): [32.3  33.06 49.89] $/MWh; R at own best c: mean 48.091, sd 30.176.
- Share of draws whose best c differs from the theta0 best: 1.000 +- 0.000.
- Compared pair: c0 = 34.99 (theta0 best) vs c_alt = 33.06 (the median draw's best, or the most frequent differing best if that equals c0). theta0 prefers c0 by 0.032 $/day.
- Share of draws where the order flips (R_d(c_alt) > R_d(c0)): 0.470 +- 0.050.
- Median inner se of R_d(c_alt) - R_d(c0): 0.034 $/day; median |difference| 0.031.
- Draws whose difference exceeds 2 inner se (not inner noise): 0.080 +- 0.027; of the flips, 42 of 47 are within 2 inner se.
