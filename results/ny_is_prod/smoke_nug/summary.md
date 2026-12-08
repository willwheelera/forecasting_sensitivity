# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based, no sampled data): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1482 solves; 6 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 1.93 sd (13 solves). Scan time 7 s.
IS set S (lowest thresholds, at most 11): 242 (20.16 sd), 1502 (20.62 sd), 904 (22.50 sd), 250 (26.25 sd), 903 (27.66 sd), 596 (29.53 sd)
Proposal: prod, 1/nu = max(1/nu_i, 1/4) at S. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | sampling solves | seed | ESS frac | hits | max w |
|---|---|---|---|---|---|---|
| IS t | 0 ± 0 | 300 | 20261901 | 0.876 | 0 | 2.54 |
| IS skewt | 0 ± 0 | 300 | 20261902 | 0.833 | 0 | 3.46 |
| plain skewt | 0.00667 ± 0.0047 | 300 | 20261904 | 1 | 2 | 1 |
