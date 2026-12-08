# Cost of the 118-bus parameter-error band: linear response against nested simulation

Each method run at N = 9,856 and N = 99,792 (the same N for every method; multiples of 308 so R = 14 and 44 divide it), after one discarded warm-up, fresh region table and cache per run, serial single thread, method order reversed on the second pass (order column = run sequence). Wall time = a + b N fitted through the two runs (a: setup, region discovery, band batches; b: per sample). Model as `case118_span_sweep.py` (base span, tracked bias Delta_b 0.299 (zones pooled, single hour: Cov(b) = Delta_b^2 C), spread Delta_s 0.179 (per zone) with between-zone r 0.074, rho Fisher z 0.113 scaled). Band = B (linear) or sigma_I (nested, noise-corrected, se by bootstrap over draws, 1000 resamples). N_target = N (rel se / target)^2 from the rel se at the large N (se ~ 1/sqrt(N) at fixed R); time = a + b N_target. Prices $/MWh. Nested rows are at R = n* of the statistic (14 for E, 44 for P, from case118_span_sweep); the other R is for reference.

| method | statistic | order (small, large) | wall small / large (s) | a (s) | b (s per 1000) | OPF solves (large) | rejected theta | band ± se | rel se (large) | N(5%) | t(5%) (s) | N(1%) | t(1%) (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| linear | E[λ49] | 1, 6 | 3.0 / 25.7 | 0.53 | 0.252 | 447 | 0 | 0.8938 ± 0.0032 | 0.004 | 512 | 0.7 | 12,811 | 3.8 |
| linear | P(λ49>35) | 1, 6 | 3.0 / 25.7 | 0.53 | 0.252 | 447 | 0 | 0.03166 ± 0.00046 | 0.015 | 8,458 | 2.7 | 211,460 | 53.8 |
| nested R=14 | E[λ49] | 2, 5 | 1.7 / 7.1 | 1.08 | 0.060 | 967 | 0 | 0.8514 ± 0.016 | 0.018 | 13,349 | 1.9 | 333,732 | 21.1 |
| nested R=14 (not n*) | P(λ49>35) | 2, 5 | 1.7 / 7.1 | 1.08 | 0.060 | 967 | 0 | 0.03451 ± 0.0014 | 0.042 | 68,918 | 5.2 | 1,722,939 | 104.3 |
| nested R=44 (not n*) | E[λ49] | 3, 4 | 1.3 / 5.4 | 0.82 | 0.045 | 936 | 0 | 0.858 ± 0.017 | 0.020 | 15,613 | 1.5 | 390,329 | 18.6 |
| nested R=44 | P(λ49>35) | 3, 4 | 1.3 / 5.4 | 0.82 | 0.045 | 936 | 0 | 0.0334 ± 0.0014 | 0.043 | 72,164 | 4.1 | 1,804,088 | 82.8 |

N_target outside [9,856, 99,792] is an extrapolation of the fit and of se ~ 1/sqrt(N).

Ratio nested / linear time (nested at R = n*):

- E[λ49]: 5%: 1.9 / 0.7 = 2.9; 1%: 21.1 / 3.8 = 5.6
- P(λ49>35): 5%: 4.1 / 2.7 = 1.5; 1%: 82.8 / 53.8 = 1.5

Seeds: linear 20268100; nested theta 20268200 + R; nested x 20268300 + R; bootstrap 20268400 + R.
