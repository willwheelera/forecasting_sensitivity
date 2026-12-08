# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based, no sampled data): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 5461 solves; 716 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.139 sd (13 solves). Scan time 99 s.
IS set S (lowest thresholds, at most 11): 7124 (1.41 sd), 5373 (1.88 sd), 6224 (2.34 sd), 6238 (2.81 sd), 8026 (2.81 sd), 5181 (3.28 sd), 7362 (3.28 sd), 7241 (3.28 sd), 7217 (3.28 sd), 1029 (3.28 sd), 7173 (3.75 sd)
Proposal: prod, 1/nu = max(1/nu_i, 1/4) at S. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | sampling solves | seed | ESS frac | hits | max w |
|---|---|---|---|---|---|---|
| IS t | 0.372 ± 0.013 | 1500 | 20261951 | 0.921 | 559 | 2.54 |
| IS skewt | 0.347 ± 0.013 | 1500 | 20261952 | 0.919 | 519 | 2.22 |
| plain skewt | 0.37 ± 0.0088 | 3000 | 20261954 | 1 | 1110 | 1 |
