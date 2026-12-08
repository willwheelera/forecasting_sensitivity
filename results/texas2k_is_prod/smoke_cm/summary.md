# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based, no sampled data): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1933 solves; 128 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.557 sd (13 solves). Scan time 36 s.
IS set S (lowest thresholds, at most 11): 7124 (3.75 sd), 5373 (5.62 sd), 6224 (6.56 sd), 3051 (7.03 sd), 6238 (7.03 sd), 5181 (8.91 sd), 7177 (9.84 sd), 8026 (9.84 sd), 7049 (10.31 sd), 7241 (10.31 sd), 7173 (10.31 sd)
Proposal: mixture (1 - alpha) q_prod + alpha q_c. q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by s_thr + t_4, z - E[z | s] kept, so the shift pattern is E[z | s] = R v s; s_thr = s at the scan's common shift: t 1.86 (alpha 0.5), skewt 1.84 (alpha 0.5). alpha = 0.5 when the scan finds a common shift, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w |
|---|---|---|---|---|---|---|---|
| IS t | 0.053 ± 0.0027 | 2000 | 20261951 | 0.648 | 602 (539) | 329 | 5.08 |
| IS skewt | 0.0498 ± 0.0024 | 2000 | 20261952 | 0.631 | 605 (557) | 361 | 4.94 |
| plain skewt | 0.0521 ± 0.0016 | 20000 | 20261954 | 1 | 1042 | 1.04e+03 | 1 |
