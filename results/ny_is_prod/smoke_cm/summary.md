# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based, no sampled data): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1482 solves; 6 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 1.93 sd (13 solves). Scan time 8 s.
IS set S (lowest thresholds, at most 11): 242 (20.16 sd), 1502 (20.62 sd), 904 (22.50 sd), 250 (26.25 sd), 903 (27.66 sd), 596 (29.53 sd)
Proposal: mixture (1 - alpha) q_prod + alpha q_c. q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by s_thr + t_4, z - E[z | s] kept, so the shift pattern is E[z | s] = R v s; s_thr = s at the scan's common shift: t 3.58 (alpha 0.5), skewt 3.53 (alpha 0.5). alpha = 0.5 when the scan finds a common shift, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w |
|---|---|---|---|---|---|---|---|
| IS t | 0.00144 ± 0.00016 | 2000 | 20261901 | 0.485 | 667 (666) | 79.6 | 4.57 |
| IS skewt | 0.00327 ± 0.0008 | 2000 | 20261902 | 0.491 | 658 (652) | 16.7 | 6.51 |
| plain skewt | 0.00235 ± 0.00034 | 20000 | 20261904 | 1 | 47 | 47 | 1 |
