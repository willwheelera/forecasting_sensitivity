# Tail shape cells (nyiso)

Raw ISO forecast errors (actual - forecast, MW), standardised per zone, season-year, season, 4-h block. Jones-Faddy skew-t u = 1/nu and g by cell, pooled over years; se from week-cluster bootstrap (B = 400, seed 20261130). Runtime 336 s.

## Summer 16-19 (u, g, se)

| zone | u | se(u) | g | se(g) |
|---|---|---|---|---|
| ALL | 0.101 | 0.009 | -0.032 | 0.004 |
| CAPITL | 0.095 | 0.018 | -0.030 | 0.008 |
| CENTRL | 0.071 | 0.017 | -0.023 | 0.006 |
| DUNWOD | 0.132 | 0.019 | -0.040 | 0.007 |
| GENESE | 0.078 | 0.019 | -0.028 | 0.006 |
| HUDVL | 0.119 | 0.020 | -0.038 | 0.008 |
| LONGIL | 0.121 | 0.020 | -0.043 | 0.008 |
| MHKVL | 0.045 | 0.017 | -0.010 | 0.005 |
| MILLWD | 0.098 | 0.022 | -0.032 | 0.008 |
| NORTH | 0.128 | 0.019 | -0.050 | 0.011 |
| NYC | 0.106 | 0.020 | -0.022 | 0.007 |
| WEST | 0.094 | 0.017 | -0.037 | 0.008 |

## Wald test, shape equal across zones at summer 16-19

| group | param | W | df | p |
|---|---|---|---|---|
| all zones | inv_nu | 27.7 | 10 | 0.002 |
| all zones | g | 30.7 | 10 | 0.00066 |
| upstate A-F | inv_nu | 14.4 | 5 | 0.013 |
| upstate A-F | g | 18.8 | 5 | 0.0021 |
| downstate G-K | inv_nu | 3.0 | 4 | 0.55 |
| downstate G-K | g | 8.8 | 4 | 0.066 |
| NYC,LONGIL | inv_nu | 0.5 | 1 | 0.49 |
| NYC,LONGIL | g | 6.7 | 1 | 0.0097 |

## At-edge cells (excluded from the Wald tests)

A (zone, cell) is at the edge if its estimate sits at the lowest or highest feasible u grid point for its g (u in [0.005, 0.485], u + |g|/2 < 0.5 for finite variance) or at |g| = 0.4, or if more than 10% of the week-bootstrap draws do. 91 of 1296 cells.

| zone | cell | u | g | share of draws at edge |
|---|---|---|---|---|
| CENTRL | spring|12-15 | 0.045 | 0.028 | 0.13 |
| MHKVL | autumn|12-15 | 0.025 | 0.010 | 0.32 |
| MHKVL | autumn|20-23 | 0.035 | 0.012 | 0.17 |
| MHKVL | m01|0-3 | 0.015 | 0.010 | 0.68 |
| HUDVL | m02|0-3 | 0.058 | 0.013 | 0.21 |
| CENTRL | m03|0-3 | 0.005 | 0.000 | 0.91 |
| MHKVL | m03|0-3 | 0.057 | -0.008 | 0.18 |
| CENTRL | m04|0-3 | 0.005 | 0.000 | 0.59 |
| MHKVL | m04|0-3 | 0.015 | 0.010 | 0.89 |
| MHKVL | m08|0-3 | 0.025 | 0.020 | 0.35 |
| MHKVL | m09|0-3 | 0.055 | 0.032 | 0.10 |
| CAPITL | m11|0-3 | 0.081 | 0.003 | 0.13 |
| MHKVL | m11|0-3 | 0.067 | -0.010 | 0.10 |
| MHKVL | m01|4-7 | 0.034 | 0.008 | 0.21 |
| MHKVL | m03|4-7 | 0.043 | 0.011 | 0.11 |
| CENTRL | m04|4-7 | 0.025 | -0.010 | 0.21 |
| MHKVL | m04|4-7 | 0.015 | 0.010 | 0.74 |
| WEST | m05|4-7 | 0.053 | -0.000 | 0.12 |
| MHKVL | m07|4-7 | 0.035 | 0.017 | 0.25 |
| NYC | m07|4-7 | 0.005 | 0.000 | 0.50 |
| CAPITL | m09|4-7 | 0.015 | 0.004 | 0.23 |
| CENTRL | m09|4-7 | 0.041 | 0.009 | 0.22 |
| MILLWD | m01|8-11 | 0.042 | 0.011 | 0.17 |
| MHKVL | m02|8-11 | 0.045 | -0.030 | 0.14 |
| CAPITL | m03|8-11 | 0.025 | 0.010 | 0.44 |
| CENTRL | m03|8-11 | 0.029 | 0.007 | 0.29 |
| CENTRL | m04|8-11 | 0.005 | 0.000 | 0.64 |
| HUDVL | m04|8-11 | 0.041 | 0.009 | 0.14 |
| LONGIL | m04|8-11 | 0.025 | 0.030 | 0.48 |
| MHKVL | m04|8-11 | 0.017 | -0.003 | 0.37 |
| CAPITL | m06|8-11 | 0.041 | -0.001 | 0.20 |
| MHKVL | m06|8-11 | 0.025 | 0.010 | 0.28 |
| NYC | m07|8-11 | 0.035 | -0.013 | 0.21 |
| MHKVL | m08|8-11 | 0.045 | -0.003 | 0.10 |
| CAPITL | m09|8-11 | 0.040 | 0.005 | 0.14 |
| CENTRL | m11|8-11 | 0.025 | 0.000 | 0.35 |
| MHKVL | m11|8-11 | 0.015 | 0.000 | 0.58 |
| DUNWOD | m01|12-15 | 0.025 | -0.003 | 0.39 |
| HUDVL | m01|12-15 | 0.015 | 0.010 | 0.57 |
| LONGIL | m01|12-15 | 0.051 | 0.027 | 0.19 |
| MHKVL | m01|12-15 | 0.055 | -0.014 | 0.14 |
| WEST | m01|12-15 | 0.005 | 0.000 | 0.55 |
| CENTRL | m02|12-15 | 0.044 | -0.009 | 0.19 |
| MILLWD | m02|12-15 | 0.035 | 0.020 | 0.30 |
| CAPITL | m03|12-15 | 0.025 | 0.020 | 0.58 |
| CENTRL | m03|12-15 | 0.025 | 0.020 | 0.68 |
| GENESE | m03|12-15 | 0.079 | 0.003 | 0.11 |
| MHKVL | m03|12-15 | 0.015 | 0.000 | 0.49 |
| CENTRL | m04|12-15 | 0.015 | 0.010 | 0.58 |
| MHKVL | m04|12-15 | 0.030 | 0.000 | 0.23 |
| CAPITL | m06|12-15 | 0.060 | -0.016 | 0.14 |
| MHKVL | m06|12-15 | 0.059 | -0.002 | 0.18 |
| GENESE | m07|12-15 | 0.046 | -0.027 | 0.12 |
| LONGIL | m07|12-15 | 0.045 | -0.040 | 0.34 |
| NYC | m07|12-15 | 0.035 | -0.024 | 0.20 |
| MHKVL | m08|12-15 | 0.025 | -0.002 | 0.35 |
| CAPITL | m09|12-15 | 0.046 | 0.002 | 0.12 |
| MHKVL | m10|12-15 | 0.015 | 0.010 | 0.56 |
| CENTRL | m11|12-15 | 0.045 | -0.003 | 0.15 |
| MHKVL | m11|12-15 | 0.005 | 0.000 | 0.57 |
| MHKVL | m12|12-15 | 0.035 | -0.004 | 0.16 |
| GENESE | m01|16-19 | 0.088 | 0.034 | 0.12 |
| HUDVL | m01|16-19 | 0.045 | 0.014 | 0.22 |
| MILLWD | m01|16-19 | 0.015 | 0.010 | 0.51 |
| WEST | m01|16-19 | 0.055 | -0.001 | 0.10 |
| CENTRL | m03|16-19 | 0.015 | -0.000 | 0.44 |
| CENTRL | m04|16-19 | 0.028 | 0.009 | 0.21 |
| MHKVL | m04|16-19 | 0.030 | 0.002 | 0.20 |
| MHKVL | m06|16-19 | 0.038 | -0.008 | 0.17 |
| DUNWOD | m07|16-19 | 0.055 | -0.039 | 0.12 |
| GENESE | m07|16-19 | 0.025 | -0.020 | 0.46 |
| LONGIL | m07|16-19 | 0.047 | -0.036 | 0.15 |
| MHKVL | m07|16-19 | 0.033 | -0.008 | 0.17 |
| MILLWD | m07|16-19 | 0.035 | -0.020 | 0.24 |
| WEST | m07|16-19 | 0.051 | -0.037 | 0.21 |
| MHKVL | m11|16-19 | 0.025 | -0.010 | 0.35 |
| GENESE | m01|20-23 | 0.058 | 0.036 | 0.13 |
| HUDVL | m01|20-23 | 0.015 | 0.010 | 0.74 |
| MHKVL | m01|20-23 | 0.005 | 0.000 | 0.69 |
| MILLWD | m01|20-23 | 0.049 | 0.016 | 0.14 |
| MHKVL | m02|20-23 | 0.043 | 0.011 | 0.16 |
| CENTRL | m03|20-23 | 0.015 | -0.000 | 0.47 |
| MHKVL | m03|20-23 | 0.045 | -0.010 | 0.15 |
| CENTRL | m04|20-23 | 0.023 | 0.001 | 0.33 |
| MHKVL | m04|20-23 | 0.015 | 0.010 | 0.87 |
| DUNWOD | m07|20-23 | 0.036 | -0.017 | 0.15 |
| LONGIL | m07|20-23 | 0.025 | -0.016 | 0.29 |
| MHKVL | m07|20-23 | 0.005 | 0.000 | 0.48 |
| NYC | m07|20-23 | 0.015 | -0.010 | 0.34 |
| MHKVL | m09|20-23 | 0.062 | 0.038 | 0.11 |
| MHKVL | m11|20-23 | 0.025 | -0.010 | 0.56 |

Wald statistics use the pseudo-inverse of the bootstrap covariance (relative singular-value cutoff 1e-10, df = rank); condition number, rank and cells kept / dropped are in tail_wald.parquet.
CV: the held-out season-year is standardised with its own mean and sd, so held-out log-likelihoods assume a known scale.

## Held-out log-likelihood on summer 16-19 relative to own-zone summer|16-19 fit (sum over zones)

| estimator | d_loglik | se |
|---|---|---|
| all / own | -644.3 | 123.4 |
| all / up/down | -627.8 | 125.7 |
| all / up/GHI/NYC+LI | -590.1 | 119.0 |
| all / all zones | -681.1 | 127.9 |
| all|16-19 / own | -494.1 | 111.3 |
| all|16-19 / up/down | -477.4 | 105.7 |
| all|16-19 / up/GHI/NYC+LI | -506.0 | 108.2 |
| all|16-19 / all zones | -426.5 | 100.9 |
| summer|all / own | -235.2 | 85.5 |
| summer|all / up/down | -180.4 | 81.3 |
| summer|all / up/GHI/NYC+LI | -193.9 | 79.1 |
| summer|all / all zones | -181.9 | 80.3 |
| summer|16-19 / own | 0.0 | 0.0 |
| summer|16-19 / up/down | -12.1 | 32.3 |
| summer|16-19 / up/GHI/NYC+LI | 6.4 | 32.0 |
| summer|16-19 / all zones | 32.5 | 31.6 |
| summer|12-23 / own | -57.6 | 37.1 |
| summer|12-23 / up/down | -8.4 | 47.0 |
| summer|12-23 / up/GHI/NYC+LI | -17.3 | 46.4 |
| summer|12-23 / all zones | -64.4 | 47.6 |
| month|16-19 / own | -44.5 | 71.2 |

## P(NYC + LONGIL error > t MW), 100000 draws, seed 20262200

| variant | P>1686 | P>1924 | P>2161 | P>2399 |
|---|---|---|---|---|
| current (pooled nu, g=0; ny_bootstrap) | 0.00530 (0.00023) | 0.00228 (0.00015) | 0.00087 (0.00009) | 0.00040 (0.00006) |
| pooled nu, pooled g | 0.00767 (0.00028) | 0.00420 (0.00020) | 0.00221 (0.00015) | 0.00115 (0.00011) |
| summer16-19 u, g=0 | 0.00543 (0.00023) | 0.00241 (0.00016) | 0.00093 (0.00010) | 0.00040 (0.00006) |
| summer16-19 u, g | 0.00337 (0.00018) | 0.00122 (0.00011) | 0.00041 (0.00006) | 0.00011 (0.00003) |
