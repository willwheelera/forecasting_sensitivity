# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based, no sampled data): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1933 solves; 128 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.557 sd (13 solves). Scan time 33 s.
IS set S (lowest thresholds, at most 11): 7124 (3.75 sd), 5373 (5.62 sd), 6224 (6.56 sd), 3051 (7.03 sd), 6238 (7.03 sd), 5181 (8.91 sd), 7177 (9.84 sd), 8026 (9.84 sd), 7049 (10.31 sd), 7241 (10.31 sd), 7173 (10.31 sd)
Proposal: prod, 1/nu = max(1/nu_i, 1/4) at S. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | sampling solves | seed | ESS frac | hits | max w |
|---|---|---|---|---|---|---|
| IS t | 0.0514 ± 0.013 | 300 | 20261951 | 0.872 | 17 | 2.64 |
| IS skewt | 0.0542 ± 0.014 | 300 | 20261952 | 0.859 | 18 | 2.37 |
| plain skewt | 0.0533 ± 0.013 | 300 | 20261954 | 1 | 16 | 1 |
