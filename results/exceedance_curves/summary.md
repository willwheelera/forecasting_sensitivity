# Exceedance curves P(lambda > c) at theta0 and nested 5-95% (variant all, raw ISO forecast errors)

Exceedance curves P(lam > c) over a grid of thresholds c at theta0 and as a nested 5-95% interval (no OPF solves).

From the saved per-sample prices: samples.parquet (theta0, n = 100000) and nested_samples.parquet (variant all, B = 100 draws x
R = 1000 samples; lmp0, lmp1 the prices at the two test buses in the order of nested.parquet). Raw ISO forecast errors; c in $/MWh,
P unitless. c grid: theta0 sample quantiles 0.50 to 0.995 (the saved 0.9-quantile threshold is one of the points).
Per (case, bus, c): P0 and its binomial se (theta0), per-draw P_b = mean(lam_b > c), the mean, q05 and q95 over the draws (with bootstrap
se over the draws, seed [SEED, case index]), and the deconvolved nested sd sqrt(Var_b(P_b) - mean(P_b (1 - P_b) / (R - 1)))
(NaN where that is <= 0). q05 and q95 include the inner binomial noise.

Selected thresholds (all 27 per bus in exceedance.parquet):

| case | bus | theta0 quantile | c ($/MWh) | P0 ± se | nested mean | nested 5-95% (se of ends) | nested sd (deconv.) |
|---|---|---|---|---|---|---|---|
| ny | 1486 | 0.500 | 32.3 | 0.498 ± 0.00158 | 0.506 | 0.345 (0.0186) – 0.672 (0.0333) | 0.105 |
| ny | 1486 | 0.800 | 32.3 | 0.174 ± 0.0012 | 0.19 | 0.101 (0.0146) – 0.328 (0.0207) | 0.0741 |
| ny | 1486 | 0.900 | 32.5 | 0.0998 ± 0.000948 | 0.114 | 0.0536 (0.00832) – 0.193 (0.0156) | 0.0505 |
| ny | 1486 | 0.980 | 32.9 | 0.0164 ± 0.000401 | 0.0225 | 0.0049 (0.00114) – 0.0592 (0.00904) | 0.0172 |
| ny | 1486 | 0.995 | 36.9 | 0.00498 ± 0.000223 | 0.00729 | 0 (4.25e-05) – 0.025 (0.00482) | 0.00831 |
| ny | 1493 | 0.500 | 31.5 | 0.488 ± 0.00158 | 0.477 | 0.286 (0.0221) – 0.637 (0.0169) | 0.113 |
| ny | 1493 | 0.800 | 31.5 | 0.17 ± 0.00119 | 0.178 | 0.0739 (0.0052) – 0.304 (0.0232) | 0.076 |
| ny | 1493 | 0.900 | 31.5 | 0.0922 ± 0.000915 | 0.103 | 0.033 (0.00353) – 0.202 (0.0252) | 0.0605 |
| ny | 1493 | 0.980 | 31.9 | 0.0187 ± 0.000429 | 0.0245 | 0.002 (0.000972) – 0.0693 (0.011) | 0.0214 |
| ny | 1493 | 0.995 | 35.5 | 0.00498 ± 0.000223 | 0.00729 | 0 (9.61e-05) – 0.025 (0.00502) | 0.00831 |
| texas2k | 7293 | 0.500 | 189 | 0.5 ± 0.00158 | 0.528 | 0.333 (0.0161) – 0.709 (0.0195) | 0.115 |
| texas2k | 7293 | 0.800 | 207 | 0.2 ± 0.00126 | 0.211 | 0.0569 (0.00906) – 0.414 (0.0312) | 0.109 |
| texas2k | 7293 | 0.900 | 235 | 0.0994 ± 0.000946 | 0.117 | 0.019 (0.00316) – 0.329 (0.0393) | 0.0871 |
| texas2k | 7293 | 0.980 | 260 | 0.02 ± 0.000443 | 0.0494 | 0 (0.000596) – 0.201 (0.04) | 0.0669 |
| texas2k | 7293 | 0.995 | 9.13e+03 | 0.00499 ± 0.000223 | 0.0103 | 0 (0) – 0.0382 (0.0043) | 0.0131 |
| texas2k | 7049 | 0.500 | 34.4 | 0.5 ± 0.00158 | 0.494 | 0.164 (0.0256) – 0.842 (0.0198) | 0.214 |
| texas2k | 7049 | 0.800 | 36.1 | 0.2 ± 0.00126 | 0.249 | 0.0299 (0.00869) – 0.596 (0.0231) | 0.19 |
| texas2k | 7049 | 0.900 | 38.3 | 0.0996 ± 0.000947 | 0.153 | 0.0079 (0.00392) – 0.464 (0.0298) | 0.147 |
| texas2k | 7049 | 0.980 | 50 | 0.02 ± 0.000442 | 0.0482 | 0 (0.000584) – 0.192 (0.0386) | 0.0658 |
| texas2k | 7049 | 0.995 | 3.57e+03 | 0.00499 ± 0.000223 | 0.0179 | 0 (0) – 0.0712 (0.0302) | 0.0308 |
