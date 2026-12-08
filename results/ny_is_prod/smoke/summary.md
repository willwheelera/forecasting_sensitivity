# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based, no sampled data): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 2592 solves; 191 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.571 sd (13 solves). Scan time 14 s.
IS set S (lowest thresholds, at most 11): 242 (6.56 sd), 250 (7.50 sd), 886 (8.44 sd), 1211 (8.44 sd), 1212 (8.44 sd), 1408 (9.84 sd), 731 (9.84 sd), 129 (9.84 sd), 1409 (10.31 sd), 885 (10.31 sd), 519 (10.31 sd)
Proposal: prod, 1/nu = max(1/nu_i, 1/4) at S. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | sampling solves | seed | ESS frac | hits | max w |
|---|---|---|---|---|---|---|
| IS t | 0.0222 ± 0.0049 | 1500 | 20261901 | 0.776 | 25 | 4.78 |
| IS skewt | 0.0191 ± 0.0045 | 1500 | 20261902 | 0.773 | 30 | 4.55 |
| plain skewt | 0.0167 ± 0.0023 | 3000 | 20261904 | 1 | 50 | 1 |
