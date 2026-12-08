# Tail shape cells (ercot)

Raw ISO forecast errors (actual - forecast, MW), standardised per zone, season-year, season, 4-h block. Jones-Faddy skew-t u = 1/nu and g by cell, pooled over years; se from week-cluster bootstrap (B = 400, seed 20261130). Runtime 121 s.

## Summer 16-19 (u, g, se)

| zone | u | se(u) | g | se(g) |
|---|---|---|---|---|
| ALL | 0.160 | 0.014 | -0.073 | 0.005 |
| COAST | 0.190 | 0.018 | -0.137 | 0.013 |
| EAST | 0.211 | 0.024 | -0.075 | 0.014 |
| FWEST | 0.025 | 0.020 | -0.010 | 0.008 |
| NCENT | 0.224 | 0.025 | -0.095 | 0.012 |
| NORTH | 0.092 | 0.031 | -0.048 | 0.011 |
| SCENT | 0.196 | 0.025 | -0.092 | 0.015 |
| SOUTH | 0.134 | 0.029 | -0.097 | 0.014 |
| WEST | 0.074 | 0.031 | -0.012 | 0.010 |

## Wald test, shape equal across zones at summer 16-19

| group | param | W | df | p |
|---|---|---|---|---|
| all zones | inv_nu | 35.6 | 6 | 3.3e-06 |
| all zones | g | 84.8 | 6 | 3.7e-16 |

## At-edge cells (excluded from the Wald tests)

A (zone, cell) is at the edge if its estimate sits at the lowest or highest feasible u grid point for its g (u in [0.005, 0.485], u + |g|/2 < 0.5 for finite variance) or at |g| = 0.4, or if more than 10% of the week-bootstrap draws do. 115 of 972 cells.

| zone | cell | u | g | share of draws at edge |
|---|---|---|---|---|
| WEST | spring|all | 0.038 | -0.011 | 0.17 |
| WEST | spring|4-7 | 0.030 | -0.006 | 0.22 |
| WEST | spring|8-11 | 0.030 | -0.007 | 0.25 |
| WEST | spring|12-15 | 0.015 | -0.010 | 0.45 |
| SOUTH | spring|16-19 | 0.035 | -0.030 | 0.14 |
| WEST | spring|16-19 | 0.015 | -0.010 | 0.32 |
| WEST | spring|20-23 | 0.033 | -0.008 | 0.29 |
| WEST | summer|8-11 | 0.050 | -0.015 | 0.15 |
| FWEST | summer|16-19 | 0.025 | -0.010 | 0.20 |
| WEST | summer|20-23 | 0.052 | -0.005 | 0.11 |
| EAST | m01|0-3 | 0.065 | 0.005 | 0.12 |
| NCENT | m01|0-3 | 0.065 | 0.029 | 0.18 |
| WEST | m02|0-3 | 0.077 | -0.009 | 0.15 |
| EAST | m03|0-3 | 0.075 | -0.026 | 0.11 |
| WEST | m04|0-3 | 0.025 | -0.010 | 0.48 |
| FWEST | m05|0-3 | 0.025 | -0.007 | 0.32 |
| WEST | m05|0-3 | 0.070 | -0.007 | 0.20 |
| FWEST | m06|0-3 | 0.055 | -0.040 | 0.29 |
| NORTH | m06|0-3 | 0.015 | -0.010 | 0.67 |
| WEST | m06|0-3 | 0.025 | -0.010 | 0.69 |
| NORTH | m07|0-3 | 0.093 | -0.059 | 0.20 |
| FWEST | m08|0-3 | 0.036 | -0.017 | 0.28 |
| SOUTH | m08|0-3 | 0.085 | -0.067 | 0.13 |
| COAST | m09|0-3 | 0.045 | -0.013 | 0.33 |
| EAST | m09|0-3 | 0.015 | 0.000 | 0.41 |
| SOUTH | m09|0-3 | 0.015 | -0.020 | 0.57 |
| WEST | m10|0-3 | 0.015 | 0.010 | 0.63 |
| COAST | m11|0-3 | 0.056 | -0.004 | 0.24 |
| NORTH | m12|0-3 | 0.111 | -0.029 | 0.23 |
| EAST | m01|4-7 | 0.057 | -0.007 | 0.12 |
| WEST | m03|4-7 | 0.066 | -0.008 | 0.13 |
| WEST | m04|4-7 | 0.005 | 0.000 | 0.70 |
| WEST | m05|4-7 | 0.086 | -0.014 | 0.23 |
| NCENT | m06|4-7 | 0.063 | -0.038 | 0.12 |
| WEST | m06|4-7 | 0.015 | -0.010 | 0.69 |
| FWEST | m08|4-7 | 0.061 | -0.007 | 0.14 |
| FWEST | m09|4-7 | 0.055 | 0.006 | 0.28 |
| FWEST | m10|4-7 | 0.050 | 0.006 | 0.24 |
| WEST | m10|4-7 | 0.069 | 0.011 | 0.28 |
| COAST | m11|4-7 | 0.015 | 0.000 | 0.46 |
| FWEST | m11|4-7 | 0.084 | 0.007 | 0.13 |
| WEST | m11|4-7 | 0.078 | 0.002 | 0.11 |
| NORTH | m12|4-7 | 0.055 | -0.024 | 0.20 |
| COAST | m01|8-11 | 0.033 | 0.011 | 0.30 |
| EAST | m01|8-11 | 0.051 | -0.014 | 0.26 |
| WEST | m01|8-11 | 0.015 | -0.020 | 0.61 |
| FWEST | m03|8-11 | 0.109 | -0.008 | 0.13 |
| WEST | m03|8-11 | 0.025 | 0.010 | 0.51 |
| WEST | m04|8-11 | 0.077 | -0.033 | 0.12 |
| WEST | m05|8-11 | 0.015 | -0.010 | 0.50 |
| FWEST | m06|8-11 | 0.048 | 0.002 | 0.20 |
| NORTH | m06|8-11 | 0.085 | -0.054 | 0.12 |
| SCENT | m06|8-11 | 0.069 | -0.061 | 0.14 |
| WEST | m06|8-11 | 0.015 | -0.010 | 0.87 |
| FWEST | m08|8-11 | 0.015 | -0.010 | 0.45 |
| WEST | m08|8-11 | 0.025 | -0.010 | 0.43 |
| FWEST | m09|8-11 | 0.053 | -0.003 | 0.33 |
| NCENT | m09|8-11 | 0.025 | -0.020 | 0.27 |
| WEST | m09|8-11 | 0.101 | -0.011 | 0.17 |
| FWEST | m10|8-11 | 0.048 | 0.012 | 0.20 |
| SOUTH | m10|8-11 | 0.065 | -0.043 | 0.14 |
| WEST | m10|8-11 | 0.005 | 0.000 | 0.84 |
| COAST | m11|8-11 | 0.066 | -0.033 | 0.25 |
| FWEST | m03|12-15 | 0.101 | 0.014 | 0.13 |
| WEST | m03|12-15 | 0.045 | -0.013 | 0.30 |
| SOUTH | m04|12-15 | 0.095 | -0.067 | 0.20 |
| WEST | m04|12-15 | 0.025 | -0.020 | 0.49 |
| NORTH | m05|12-15 | 0.045 | -0.015 | 0.14 |
| SOUTH | m05|12-15 | 0.073 | -0.070 | 0.12 |
| WEST | m05|12-15 | 0.015 | -0.010 | 0.64 |
| WEST | m06|12-15 | 0.045 | -0.004 | 0.18 |
| FWEST | m08|12-15 | 0.015 | -0.010 | 0.66 |
| WEST | m08|12-15 | 0.134 | -0.035 | 0.12 |
| COAST | m09|12-15 | 0.053 | -0.061 | 0.31 |
| SOUTH | m09|12-15 | 0.055 | -0.070 | 0.34 |
| WEST | m09|12-15 | 0.116 | 0.007 | 0.16 |
| FWEST | m10|12-15 | 0.005 | 0.000 | 0.58 |
| WEST | m10|12-15 | 0.025 | 0.007 | 0.29 |
| WEST | m11|12-15 | 0.025 | -0.020 | 0.42 |
| WEST | m02|16-19 | 0.091 | -0.010 | 0.11 |
| FWEST | m03|16-19 | 0.071 | 0.010 | 0.18 |
| SOUTH | m03|16-19 | 0.055 | -0.040 | 0.27 |
| WEST | m03|16-19 | 0.059 | -0.022 | 0.28 |
| SOUTH | m04|16-19 | 0.073 | -0.019 | 0.27 |
| WEST | m04|16-19 | 0.015 | -0.010 | 0.56 |
| FWEST | m05|16-19 | 0.025 | -0.020 | 0.28 |
| SOUTH | m05|16-19 | 0.045 | -0.040 | 0.16 |
| WEST | m05|16-19 | 0.017 | -0.008 | 0.48 |
| FWEST | m06|16-19 | 0.066 | -0.031 | 0.16 |
| NORTH | m06|16-19 | 0.075 | -0.033 | 0.14 |
| SOUTH | m06|16-19 | 0.077 | -0.087 | 0.18 |
| WEST | m06|16-19 | 0.046 | -0.002 | 0.16 |
| FWEST | m07|16-19 | 0.056 | -0.012 | 0.15 |
| NORTH | m07|16-19 | 0.064 | -0.042 | 0.20 |
| FWEST | m08|16-19 | 0.005 | 0.000 | 0.67 |
| WEST | m08|16-19 | 0.035 | -0.020 | 0.43 |
| COAST | m09|16-19 | 0.055 | -0.050 | 0.22 |
| WEST | m09|16-19 | 0.019 | -0.001 | 0.36 |
| FWEST | m10|16-19 | 0.081 | 0.010 | 0.18 |
| WEST | m11|16-19 | 0.025 | -0.007 | 0.32 |
| WEST | m03|20-23 | 0.058 | -0.027 | 0.28 |
| WEST | m04|20-23 | 0.015 | 0.000 | 0.53 |
| FWEST | m05|20-23 | 0.035 | -0.020 | 0.32 |
| SOUTH | m05|20-23 | 0.025 | -0.020 | 0.30 |
| WEST | m05|20-23 | 0.005 | 0.000 | 0.52 |
| FWEST | m06|20-23 | 0.005 | 0.000 | 0.92 |
| NORTH | m06|20-23 | 0.070 | -0.036 | 0.16 |
| SOUTH | m06|20-23 | 0.085 | -0.093 | 0.21 |
| WEST | m06|20-23 | 0.025 | -0.010 | 0.47 |
| WEST | m07|20-23 | 0.087 | -0.006 | 0.13 |
| SOUTH | m08|20-23 | 0.092 | -0.079 | 0.17 |
| WEST | m08|20-23 | 0.115 | 0.016 | 0.15 |
| COAST | m09|20-23 | 0.035 | -0.021 | 0.29 |
| SOUTH | m09|20-23 | 0.074 | -0.076 | 0.36 |
| FWEST | m10|20-23 | 0.025 | 0.020 | 0.35 |

Wald statistics use the pseudo-inverse of the bootstrap covariance (relative singular-value cutoff 1e-10, df = rank); condition number, rank and cells kept / dropped are in tail_wald.parquet.
CV: the held-out season-year is standardised with its own mean and sd, so held-out log-likelihoods assume a known scale.

## Held-out log-likelihood on summer 16-19 relative to own-zone summer|16-19 fit (sum over zones)

| estimator | d_loglik | se |
|---|---|---|
| all / own | -276.0 | 73.4 |
| all / all zones | -342.0 | 66.9 |
| all|16-19 / own | -213.0 | 67.7 |
| all|16-19 / all zones | -308.7 | 63.8 |
| summer|all / own | -33.2 | 22.6 |
| summer|all / all zones | -182.4 | 53.5 |
| summer|16-19 / own | 0.0 | 0.0 |
| summer|16-19 / all zones | -174.0 | 52.1 |
| summer|12-23 / own | -0.1 | 10.3 |
| summer|12-23 / all zones | -165.5 | 53.5 |
| month|16-19 / own | -107.6 | 43.9 |

## Regions sharing a shape (ERCOT, summer|16-19, greedy merge of adjacent zones)

Zones adjacent if a Texas2k branch joins them; at each step the adjacent pair of regions with the smallest 2-df Wald statistic for equal (1/nu, g) (week bootstrap, B = 400) is merged and refitted. CV: leave-one-year-out held-out log-lik over 9 season-years, difference from per-zone (positive = better), se paired by year. The path is chosen from the same data, so the CV is optimistic.

| step | merged | Wald p | regions | CV vs per-zone | se |
|---|---|---|---|---|---|
| 0 | per-zone |  | 8 | 0.0 | 0.0 |
| 1 | NCENT + SCENT | 0.639 | 7 | 8.2 | 7.3 |
| 2 | EAST + NCENT+SCENT | 0.546 | 6 | 16.7 | 14.7 |
| 3 | FWEST + WEST | 0.387 | 5 | 17.1 | 15.7 |
| 4 | COAST + SOUTH | 0.060 | 4 | 14.2 | 24.2 |
| 5 | NORTH + FWEST+WEST | 0.014 | 3 | 5.7 | 21.0 |
| 6 | EAST+NCENT+SCENT + COAST+SOUTH | 0.001 | 2 | -15.1 | 12.7 |
| 7 | FWEST+NORTH+WEST + COAST+EAST+NCENT+SCENT+SOUTH | 0.000 | 1 | -174.0 | 52.1 |
