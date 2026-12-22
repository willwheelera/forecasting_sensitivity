# Family scope: family spread vs nested sd, all price buses

Family spread = max minus min over the three fitted families (skew-t, JSU, NIG) of the estimate at the fitted parameters, paired runs with common random numbers (same samples across arms); its se is the sd of the spread over 300 bootstrap resamples of whole samples (resampled jointly across arms, seed 20261221). The spread is a max-min of noisy estimates, so it is biased upward when the true differences are small. Nested sd = sigma_dist from the error_table.parquet of the reserve-curve (tracker) nested run, 2000 theta draws, inner noise removed, with its bootstrap se. Ratio = spread / nested sd; ratio se by first-order propagation of the two se (spread se / spread and sd se / sd). No new OPF solves. Prices capped at VOLL (NY 2000, TX 5000 $/MWh), thresholds c from thresholds.parquet (same as in the nested statistic names).

- New York: family run arms ['jsu', 'nig', 'skewt'], samples per arm {'jsu': 100000, 'nig': 100000, 'skewt': 100000}.
- Texas: family run arms ['jsu', 'nig', 'skewt'], samples per arm {'jsu': 100000, 'nig': 100000, 'skewt': 100000}.
- Units: E, E+, T and spreads in $/MWh; P unitless. Statistics not computed from saved prices: P(shed) per bus is not a bus quantity (family run has shed_mw; see figure); T = c + E+/P.


## New York

| bus | stat | c ($/MWh) | family spread ± se | nested sd ± se | ratio ± se |
|---|---|---|---|---|---|
| 1486 | E | 32.52 | 0.298 ± 0.026 | 16.9 ± 0.26 | 0.018 ± 0.002 |
| 1486 | P | 32.52 | 0.0004 ± 9.3e-05 | 0.0397 ± 0.00059 | 0.010 ± 0.002 |
| 1486 | E+ | 32.52 | 0.297 ± 0.026 | 16.9 ± 0.26 | 0.018 ± 0.002 |
| 1486 | T | 32.52 | 3.72 ± 0.35 | 67.4 ± 1.3 | 0.055 ± 0.005 |
| 1493 | E | 31.50 | 0.29 ± 0.026 | 16.9 ± 0.27 | 0.017 ± 0.002 |
| 1493 | P | 31.50 | 0.00018 ± 6.2e-05 | 0.041 ± 0.0006 | 0.004 ± 0.002 |
| 1493 | E+ | 31.50 | 0.29 ± 0.026 | 16.9 ± 0.27 | 0.017 ± 0.002 |
| 1493 | T | 31.50 | 2.89 ± 0.32 | 62.4 ± 1.2 | 0.046 ± 0.005 |
| 651 | E | 33.49 | 0.302 ± 0.027 | 17 ± 0.28 | 0.018 ± 0.002 |
| 651 | P | 33.49 | 0.00038 ± 9e-05 | 0.0394 ± 0.00057 | 0.010 ± 0.002 |
| 651 | E+ | 33.49 | 0.301 ± 0.027 | 17 ± 0.27 | 0.018 ± 0.002 |
| 651 | T | 33.49 | 3.69 ± 0.35 | 68.2 ± 1.3 | 0.054 ± 0.005 |
| 818 | E | 24.57 | 0.16 ± 0.022 | 15.2 ± 0.22 | 0.011 ± 0.001 |
| 818 | P | 24.57 | 0.0003 ± 7.3e-05 | 0.043 ± 0.00062 | 0.007 ± 0.002 |
| 818 | E+ | 24.57 | 0.159 ± 0.022 | 15 ± 0.23 | 0.011 ± 0.001 |
| 818 | T | 24.57 | 2.01 ± 0.29 | 48.6 ± 1 | 0.041 ± 0.006 |

Ratio range per statistic: E 0.011 to 0.018; P 0.004 to 0.010; E+ 0.011 to 0.018; T 0.041 to 0.055

## Texas

| bus | stat | c ($/MWh) | family spread ± se | nested sd ± se | ratio ± se |
|---|---|---|---|---|---|
| 7293 | E | 231.18 | 1.34 ± 0.065 | 14.3 ± 0.61 | 0.094 ± 0.006 |
| 7293 | P | 231.18 | 0.00283 ± 0.00026 | 0.0594 ± 0.0013 | 0.048 ± 0.005 |
| 7293 | E+ | 231.18 | 0.641 ± 0.094 | 14.1 ± 0.63 | 0.045 ± 0.007 |
| 7293 | T | 231.18 | 5.72 ± 0.91 | 85 ± 5.4 | 0.067 ± 0.012 |
| 7049 | E | 35.71 | 0.518 ± 0.089 | 13 ± 0.58 | 0.040 ± 0.007 |
| 7049 | P | 35.71 | 0.0008 ± 0.00014 | 0.0917 ± 0.0016 | 0.009 ± 0.002 |
| 7049 | E+ | 35.71 | 0.526 ± 0.089 | 12.9 ± 0.61 | 0.041 ± 0.007 |
| 7049 | T | 35.71 | 6.17 ± 1.1 | 53.8 ± 1.9 | 0.115 ± 0.020 |
| 7337 | E | 60.77 | 0.466 ± 0.06 | 12.2 ± 0.58 | 0.038 ± 0.005 |
| 7337 | P | 60.77 | 0.0003 ± 0.00012 | 0.0602 ± 0.00096 | 0.005 ± 0.002 |
| 7337 | E+ | 60.77 | 0.484 ± 0.089 | 12.3 ± 0.57 | 0.039 ± 0.007 |
| 7337 | T | 60.77 | 4.78 ± 0.88 | 60.4 ± 2.3 | 0.079 ± 0.015 |
| 6320 | E | 41.60 | 0.6 ± 0.091 | 14.2 ± 0.63 | 0.042 ± 0.007 |
| 6320 | P | 41.60 | 0.00044 ± 0.00012 | 0.0606 ± 0.00097 | 0.007 ± 0.002 |
| 6320 | E+ | 41.60 | 0.607 ± 0.091 | 13.9 ± 0.66 | 0.044 ± 0.007 |
| 6320 | T | 41.60 | 5.88 ± 0.91 | 72.6 ± 2.4 | 0.081 ± 0.013 |

Ratio range per statistic: E 0.038 to 0.094; P 0.005 to 0.048; E+ 0.039 to 0.045; T 0.067 to 0.115
