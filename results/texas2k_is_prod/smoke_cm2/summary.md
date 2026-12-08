# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based, no sampled data): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1933 solves; 128 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.557 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.07, 1.5: 0.10, 1.75: 0.67, 2: 1.00, 2.25: 1.00, 2.5: 1.00, 2.75: 1.00, 3: 1.00, 3.25: 1.00, 3.5: 1.00, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Ideal s-marginal phi(s) P(shed | s): mode 1.75, sd 0.425. Scan time 48 s (conditional 13 s). Scan solves total 2516.
IS set S (lowest thresholds, at most 11): 7124 (3.75 sd), 5373 (5.62 sd), 6224 (6.56 sd), 3051 (7.03 sd), 6238 (7.03 sd), 5181 (8.91 sd), 7177 (9.84 sd), 8026 (9.84 sd), 7049 (10.31 sd), 7241 (10.31 sd), 7173 (10.31 sd)
Proposal: mixture (1 - alpha) q_prod + alpha q_c. q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_4 with loc 1.75, scale 0.425 (mode and sd above, both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 1.86 (alpha 0.5), skewt 1.84 (alpha 0.5). alpha = 0.5 when P(shed | s) > 0 somewhere on the grid, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|
| IS t | 0.0533 ± 0.0021 | 2000 | 20261951 | 0.566 | 618 (555) | 479 | 6.55 | 0.0145 |
| IS skewt | 0.0482 ± 0.0017 | 2000 | 20261952 | 0.537 | 606 (558) | 564 | 7.12 | 0.00613 |
| plain skewt | 0.0521 ± 0.0016 | 20000 | 20261954 | 1 | 1042 | 1.04e+03 | 1 | 0.00096 |
