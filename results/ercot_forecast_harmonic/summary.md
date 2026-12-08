# Daily-cycle (Fourier) forecasts of raw ERCOT day-ahead load-forecast errors vs hour blocks

Raw ISO forecast errors e = actual - forecast (MW). Zones: 8 (all); test season-years 2022..2025 (4); 278784 test zone-hours. Hyperparameters chosen per test year Y on season-years 2018..Y-1 (pooled mean log density). Information rule: day D uses errors through the end of D-2. Tail 1/nu = default block cell in every variant. Method: experiments/forecast_harmonic.py docstring. No randomness. OPF solves: 0. Run time 238 s.

Score = mean log predictive density per zone-hour (per MW), zones pooled, mean over test years; diff = variant minus reference (positive = better), paired by year; se_years = sd over years / sqrt(n years) (headline: days within a year are strongly autocorrelated and zones co-move); se_batch28 = batch-means se of the pooled daily difference over 28-day blocks of the test days (check).

## Variants and parameters

Mean/sd coefficients per fit (tail: 6 block values of 1/nu per zone and season in every variant). block: 12 per (zone, season, Y-1) = (b, log_s) x 6 blocks. harm_season: (2Km+1) + (2Ks+1) per (zone, season, Y-1). harm_window / harm_ewma: (2Km+1) + (2Ks+1) per (zone, day), refitted daily. harm_blend: both sets + w.

| variant | mean logscore | rmse MW | cover90 | fallback zone-hours | selected (per year: mode, range) |
|---|---|---|---|---|---|
| block | -7.1566 | 483.8 | 0.860 | 0 | - |
| harm_season | -7.1315 | 485.4 | 0.912 | 0 | (1, 0) (2 distinct) |
| harm_window | -6.9889 | 459.8 | 0.898 | 0 | (28, 4, 0) (3 distinct) |
| harm_ewma | -6.9680 | 454.0 | 0.907 | 0 | (14, 9, 2) (2 distinct) |
| harm_blend | -6.9619 | 452.5 | 0.900 | 0 | w 0.25 (recent: harm_ewma (14, 9, 2)) |
| block_recent | -6.9725 | 454.9 | 0.897 | 0 | ('ewma', 14) (1 distinct) |

cover90 at c = 1 (before the sd scale factor), mean over test years: block_recent 0.884, harm_blend 0.887, harm_ewma 0.881, harm_season 0.848, harm_window 0.857. Selected c per year is in the selected table (columns c_*).

Config keys: harm_season (Km, Ks); harm_window (W days, Km, Ks); harm_ewma (H days, Km, Ks); config_scores keys are ((config), c).

## Difference vs block

| variant      |   diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|-------:|-----------:|---------------:|----------:|-------------:|
| block        | 0      |     0      |              0 |         4 |       0      |
| harm_season  | 0.0251 |     0.009  |              4 |         4 |       0.0087 |
| harm_window  | 0.1677 |     0.0323 |              4 |         4 |       0.0166 |
| harm_ewma    | 0.1886 |     0.0309 |              4 |         4 |       0.016  |
| harm_blend   | 0.1947 |     0.0281 |              4 |         4 |       0.0143 |
| block_recent | 0.1841 |     0.0314 |              4 |         4 |       0.0158 |

## Difference vs block_recent

| variant     |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:------------|--------:|-----------:|---------------:|----------:|-------------:|
| block       | -0.1841 |     0.0314 |              0 |         4 |       0.0158 |
| harm_season | -0.159  |     0.0252 |              0 |         4 |       0.0132 |
| harm_window | -0.0164 |     0.0011 |              0 |         4 |       0.0027 |
| harm_ewma   |  0.0044 |     0.0006 |              4 |         4 |       0.0009 |
| harm_blend  |  0.0106 |     0.0036 |              4 |         4 |       0.0023 |

harm_ewma and harm_window minus block_recent isolate the Fourier cycle shape (same recent weights, lag, tail and selection). harm_blend minus block_recent does not: it also adds the season profile and the tuned w.

## Difference vs gas_both

| variant      |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|--------:|-----------:|---------------:|----------:|-------------:|
| block        | -0.1688 |     0.0276 |              0 |         4 |          nan |
| harm_season  | -0.1437 |     0.0203 |              0 |         4 |          nan |
| harm_window  | -0.0011 |     0.008  |              3 |         4 |          nan |
| harm_ewma    |  0.0198 |     0.0072 |              3 |         4 |          nan |
| harm_blend   |  0.0259 |     0.006  |              4 |         4 |          nan |
| block_recent |  0.0153 |     0.0076 |              3 |         4 |          nan |

## Difference vs gas_both_kalman

| variant      |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|--------:|-----------:|---------------:|----------:|-------------:|
| block        | -0.184  |     0.0296 |              0 |         4 |          nan |
| harm_season  | -0.1588 |     0.0224 |              0 |         4 |          nan |
| harm_window  | -0.0162 |     0.0071 |              0 |         4 |          nan |
| harm_ewma    |  0.0046 |     0.0066 |              3 |         4 |          nan |
| harm_blend   |  0.0108 |     0.0064 |              3 |         4 |          nan |
| block_recent |  0.0002 |     0.0071 |              2 |         4 |          nan |

## Difference vs k25h

| variant      |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|--------:|-----------:|---------------:|----------:|-------------:|
| block        | -0.1559 |     0.0284 |              0 |         4 |          nan |
| harm_season  | -0.1308 |     0.0211 |              0 |         4 |          nan |
| harm_window  |  0.0118 |     0.0077 |              3 |         4 |          nan |
| harm_ewma    |  0.0327 |     0.0071 |              4 |         4 |          nan |
| harm_blend   |  0.0388 |     0.0063 |              4 |         4 |          nan |
| block_recent |  0.0282 |     0.0076 |              4 |         4 |          nan |

Baseline check: max |block - forecast_gas default| per-year logscore = 0.00e+00.

Row check (k25h from forecast_lag): max |block - forecast_lag default_logscore| per-year = 8.88e-16; max |zone-hours per year - forecast_lag n_hours| = 0. (k25h is scored on the same rows if both are ~0.)

se_batch28 is NaN for gas/lag references: forecast_gas and forecast_lag save only yearly scores, no daily scores.

Years: 4 test years, so se_years has 3 dof (95% t multiplier 3.18) and years_better = 4/4 is the maximum possible (ERCOT has only 4 test years).

## Selected settings on a grid boundary (min or max of the grid; K = 0 is the lower edge of the K grids; K = 12 is saturated, a free value per hour, so the natural top rather than a truncation)

| variant     | param   |   years at edge |
|:------------|:--------|----------------:|
| harm_season | Ks 0    |               4 |
| harm_window | Ks 0    |               3 |

## Diff vs block by hour of day (mean over years, se over years)

|   hour | block_recent    | harm_blend      | harm_ewma       | harm_season     | harm_window     |
|-------:|:----------------|:----------------|:----------------|:----------------|:----------------|
|      0 | 0.1897 (0.0226) | 0.2076 (0.0182) | 0.2032 (0.0191) | 0.0115 (0.0056) | 0.1821 (0.0184) |
|      1 | 0.1988 (0.0262) | 0.2047 (0.0242) | 0.1985 (0.026)  | 0.0172 (0.0068) | 0.1808 (0.0259) |
|      2 | 0.2019 (0.0283) | 0.208 (0.0263)  | 0.2018 (0.0276) | 0.0333 (0.0081) | 0.1831 (0.03)   |
|      3 | 0.2082 (0.0271) | 0.2204 (0.0256) | 0.2132 (0.0263) | 0.0427 (0.0078) | 0.1961 (0.0283) |
|      4 | 0.1881 (0.0216) | 0.1988 (0.0187) | 0.1908 (0.02)   | 0.0175 (0.0114) | 0.176 (0.022)   |
|      5 | 0.2014 (0.0264) | 0.2054 (0.0226) | 0.1994 (0.025)  | 0.0156 (0.0088) | 0.1851 (0.0268) |
|      6 | 0.1993 (0.0233) | 0.205 (0.0199)  | 0.1994 (0.0223) | 0.0119 (0.0107) | 0.1831 (0.0241) |
|      7 | 0.1881 (0.0192) | 0.1992 (0.0169) | 0.195 (0.0189)  | 0.0082 (0.0135) | 0.1745 (0.0216) |
|      8 | 0.2155 (0.057)  | 0.2434 (0.0523) | 0.2372 (0.0552) | 0.0526 (0.0344) | 0.2152 (0.0546) |
|      9 | 0.2391 (0.0518) | 0.2475 (0.0497) | 0.2456 (0.0544) | 0.0364 (0.0234) | 0.2231 (0.0543) |
|     10 | 0.2144 (0.047)  | 0.2173 (0.0432) | 0.2154 (0.0474) | 0.021 (0.0212)  | 0.1938 (0.049)  |
|     11 | 0.1911 (0.0451) | 0.2005 (0.0419) | 0.1976 (0.0453) | 0.0211 (0.0274) | 0.1737 (0.0468) |
|     12 | 0.1799 (0.0405) | 0.1929 (0.0357) | 0.1885 (0.0405) | 0.0239 (0.0087) | 0.1671 (0.0421) |
|     13 | 0.1757 (0.0388) | 0.1813 (0.0349) | 0.1759 (0.0393) | 0.0235 (0.0078) | 0.156 (0.0408)  |
|     14 | 0.1801 (0.0428) | 0.1836 (0.0386) | 0.1782 (0.0434) | 0.0343 (0.0093) | 0.1571 (0.0447) |
|     15 | 0.1706 (0.0448) | 0.1857 (0.0392) | 0.1785 (0.0438) | 0.0486 (0.0099) | 0.1521 (0.0432) |
|     16 | 0.1392 (0.0342) | 0.1507 (0.0302) | 0.1431 (0.0352) | 0.016 (0.006)   | 0.1141 (0.0315) |
|     17 | 0.1469 (0.0313) | 0.1535 (0.028)  | 0.1453 (0.0317) | 0.0197 (0.0033) | 0.118 (0.0307)  |
|     18 | 0.1537 (0.0233) | 0.1604 (0.02)   | 0.1512 (0.0227) | 0.0231 (0.002)  | 0.1304 (0.0252) |
|     19 | 0.1604 (0.0211) | 0.1785 (0.0184) | 0.1697 (0.0199) | 0.0299 (0.002)  | 0.1508 (0.0244) |
|     20 | 0.1776 (0.032)  | 0.1919 (0.0295) | 0.1849 (0.0314) | 0.031 (0.0168)  | 0.1609 (0.0352) |
|     21 | 0.1695 (0.0313) | 0.1791 (0.0298) | 0.1714 (0.0314) | 0.0248 (0.0185) | 0.1473 (0.0324) |
|     22 | 0.1672 (0.0327) | 0.1774 (0.0314) | 0.1688 (0.0327) | 0.02 (0.0167)   | 0.15 (0.0344)   |
|     23 | 0.1633 (0.0384) | 0.1812 (0.0373) | 0.1731 (0.04)   | 0.0192 (0.017)  | 0.1553 (0.0416) |

## Diff vs block by season (mean over years, se over years)

| season   | block_recent    | harm_blend      | harm_ewma       | harm_season      | harm_window     |
|:---------|:----------------|:----------------|:----------------|:-----------------|:----------------|
| winter   | 0.1157 (0.0429) | 0.1287 (0.0388) | 0.1191 (0.0415) | -0.0039 (0.0233) | 0.0935 (0.0434) |
| spring   | 0.1312 (0.012)  | 0.1437 (0.0105) | 0.134 (0.0112)  | 0.0075 (0.0045)  | 0.1167 (0.0117) |
| summer   | 0.2162 (0.0276) | 0.2249 (0.0259) | 0.2185 (0.0268) | 0.032 (0.024)    | 0.1951 (0.022)  |
| autumn   | 0.2737 (0.0556) | 0.2818 (0.0501) | 0.2829 (0.057)  | 0.065 (0.0372)   | 0.2659 (0.0589) |

## Selected hyperparameters per test year

|   year | harm_season   | harm_window   | harm_ewma   | block_recent   | blend_recent   | blend_recent_cfg   |   blend_w |   c_harm_season |   c_harm_window |   c_harm_ewma |   c_block_recent |   c_harm_blend |
|-------:|:--------------|:--------------|:------------|:---------------|:---------------|:-------------------|----------:|----------------:|----------------:|--------------:|-----------------:|---------------:|
|   2022 | (1, 0)        | (28, 4, 1)    | (14, 8, 2)  | ('ewma', 14)   | harm_ewma      | (14, 8, 2)         |      0.25 |            1.25 |            1.15 |           1.1 |             1.05 |           1.05 |
|   2023 | (2, 0)        | (28, 4, 0)    | (14, 9, 2)  | ('ewma', 14)   | harm_ewma      | (14, 9, 2)         |      0.25 |            1.25 |            1.15 |           1.1 |             1.05 |           1.05 |
|   2024 | (1, 0)        | (28, 4, 0)    | (14, 9, 2)  | ('ewma', 14)   | harm_ewma      | (14, 9, 2)         |      0.25 |            1.25 |            1.15 |           1.1 |             1.05 |           1.05 |
|   2025 | (1, 0)        | (28, 5, 0)    | (14, 9, 2)  | ('ewma', 14)   | harm_ewma      | (14, 9, 2)         |      0.25 |            1.25 |            1.15 |           1.1 |             1.05 |           1.05 |

Files: scores_hourly.parquet (variant, year, zone, date, hour, season, logscore, sqerr, cover90 per test zone-hour), scores.parquet (per variant and year), selected.parquet, config_scores.parquet (every grid config, every year), baseline_pred.parquet (harm_blend and harm_ewma predictive law on every row of every season-year, for forecast_gas).
