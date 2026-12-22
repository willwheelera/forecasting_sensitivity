# Fit tail check: production error model vs observed load-forecast errors

Script: experiments/fit_tail_check.py (--case ny|texas2k), seed 20262300 (bootstrap), model draws seed 20262301 (SEED + 1), data in stats.parquet per case.
Errors are raw ISO forecast errors (actual - ISO forecast, MW), summer (June-August) hours 16-19, scaled to the case's zone loads as in
ny_bootstrap (error / season-year-cell mean actual load x case zone load). Model: skew-t theta0 (grid_cases.build_model), 1,000,000 draws
of the bus-level copula summed to zones (ny_bootstrap.model_zone_sums). Data: NY 7728 hours / 1932 days / 21 season-years; TX 3308 hours / 827 days / 9 season-years.
Data se: bootstrap of whole days (B = 1000, the 4 hours of a day kept together); se by whole season-years is in the parquet (se_year) and agrees
for the totals. Model se: sd over 10 blocks of the draws; it is at most 0.17 (NY) and 0.22 (TX) of the data se in every row, so model MC error is small
but not zero for the 0.1 % quantile. "z" columns give the percentile in data sd units, (q - data mean) / data sd, for data and model alike.
"in data se" = (model - data) / day-bootstrap se. Grids are never pooled.

## Verdict

- Both grids: the far upper tail (99 and 99.9 %) of the grid total is reproduced within 1.4 data se (NY total q99 +0.4, q99.9 -1.0 se; TX total q99 -0.7, q99.9 +0.4 se). All TX total statistics are within 2 se. NY total: skew (2.2 se) and the 1 % quantile (2.2 se) are just outside.
- Zones within 2 data se : NY q0.1 9/13, q1 3/13, q99 9/13, q99.9 8/13, skew 10/13; TX q0.1 5/9, q1 4/9, q99 5/9, q99.9 4/9, skew 6/9. (NY series: 11 zones, TOTAL, DOWNSTATE.)
- Largest discrepancies are small zones: NY NORTH (q99.9 101.99 vs model 57.4 MW, -18 se; skew -1.97 vs -0.57; sd 29.7 vs 17.7), NY MHKVL (q99.9 -4.3 se); TX NORTH (q1 -1283 vs -839 MW, 10.7 se), TX WEST, FWEST (q99.9 943 vs 721 MW, -4.6 se), EAST. The model is too narrow in these zones.
- Skewness mismatch is general in NY: model |skew| is smaller than data in 12 of 13 series (downstate -0.30 vs -0.55, total -0.24 vs -0.44). In TX it is mixed: smaller in 5 of 9 (NORTH, SOUTH, EAST, FWEST, TOTAL), larger in COAST (-1.97 vs -1.37, -2.4 se); the large zones NCENT, SCENT match.
- Model sd is below data sd in every NY series (by 3-6 % for the big zones, TOTAL 1037 vs 1084 MW, -2.2 se; NORTH 40 % low) and in TX for the small zones (NORTH 160 vs 261 MW), but TX TOTAL, COAST, NCENT, SCENT match within 1 se.

## Inferences (not tested here)

- The sd deficit in NY (all zones) is consistent with the model being built from per-summer standardised fits: the model sd is exp(mean log_s) times the load, so the spread of log_s across season-years (heteroscedasticity) removes variance and mean-of-log < log-of-mean-square. The pooled data mix years of different spread, which raises both sd and the far tails and (through the heavier tail of a variance mixture) skew. Testing: compare to a raw pooled fit (build_model raw_pool=True).
- The skew deficit would then come from the same source plus the copula aggregation: the sum of many bus errors with the zone's per-bus skew-t shape is closer to symmetric than the zone fit, since skewness of a sum of correlated terms shrinks unless the dependence is tail-coupled. Zones with one-sided outliers (NORTH, TX NORTH/FWEST, tiny sd) are not captured by a single Jones-Faddy shape at 4 hours x 92 days x years. These are alternative explanations; the data here do not separate them.
- Small zones carry small load and little of the grid total, which is reproduced; the zone-level misfit of NORTH/FWEST therefore matters little for the total.


## New York (ny): model vs data, MW (z in data sd units)

| zone | stat | data | se (day) | model | model - data | in data se | data z | model z |
|---|---|---|---|---|---|---|---|---|
| CAPITL | sd | 105.7 | 1.9 | 100 | -5.64 | -3.0 |  |  |
| CAPITL | skew | -0.409 | 0.074 | -0.2975 | 0.112 | 1.5 |  |  |
| CAPITL | q0.1 | -399.4 | 16 | -348.5 | 50.9 | 3.1 | -4.19 | -3.71 |
| CAPITL | q1 | -252.2 | 11 | -216.4 | 35.8 | 3.3 | -2.80 | -2.46 |
| CAPITL | q99 | 273.3 | 6.3 | 270 | -3.3 | -0.5 | 2.17 | 2.14 |
| CAPITL | q99.9 | 387.5 | 31 | 355.7 | -31.8 | -1.0 | 3.25 | 2.95 |
| CENTRL | sd | 107.6 | 1.9 | 103.1 | -4.52 | -2.4 |  |  |
| CENTRL | skew | -0.2714 | 0.073 | -0.2394 | 0.032 | 0.4 |  |  |
| CENTRL | q0.1 | -311 | 34 | -299.1 | 11.9 | 0.3 | -3.69 | -3.58 |
| CENTRL | q1 | -208.2 | 10 | -177.1 | 31 | 3.1 | -2.74 | -2.45 |
| CENTRL | q99 | 337.4 | 9.1 | 318.6 | -18.8 | -2.1 | 2.33 | 2.16 |
| CENTRL | q99.9 | 427.2 | 10 | 403.9 | -23.3 | -2.3 | 3.17 | 2.95 |
| DUNWOD | sd | 84.05 | 1.6 | 80.51 | -3.54 | -2.2 |  |  |
| DUNWOD | skew | -0.5392 | 0.082 | -0.5044 | 0.0348 | 0.4 |  |  |
| DUNWOD | q0.1 | -357.9 | 22 | -358 | -0.0887 | -0.0 | -4.38 | -4.38 |
| DUNWOD | q1 | -239.8 | 13 | -212.4 | 27.4 | 2.2 | -2.97 | -2.64 |
| DUNWOD | q99 | 193.3 | 5.8 | 192.3 | -0.983 | -0.2 | 2.18 | 2.17 |
| DUNWOD | q99.9 | 259.1 | 9.8 | 279 | 19.9 | 2.0 | 2.97 | 3.20 |
| GENESE | sd | 92.79 | 1.6 | 87.09 | -5.7 | -3.5 |  |  |
| GENESE | skew | -0.2693 | 0.062 | -0.3093 | -0.0399 | -0.6 |  |  |
| GENESE | q0.1 | -314.8 | 16 | -306.9 | 7.89 | 0.5 | -3.77 | -3.69 |
| GENESE | q1 | -210.4 | 8.4 | -192.3 | 18.1 | 2.1 | -2.65 | -2.45 |
| GENESE | q99 | 246.7 | 5.7 | 229 | -17.7 | -3.1 | 2.28 | 2.09 |
| GENESE | q99.9 | 333.8 | 21 | 299.7 | -34.1 | -1.6 | 3.22 | 2.85 |
| HUDVL | sd | 128.4 | 2.5 | 122.8 | -5.64 | -2.2 |  |  |
| HUDVL | skew | -0.5338 | 0.099 | -0.3984 | 0.135 | 1.4 |  |  |
| HUDVL | q0.1 | -529.6 | 51 | -440.1 | 89.5 | 1.7 | -4.73 | -4.03 |
| HUDVL | q1 | -297.1 | 20 | -250.4 | 46.6 | 2.4 | -2.92 | -2.56 |
| HUDVL | q99 | 364.3 | 7.1 | 354.9 | -9.37 | -1.3 | 2.23 | 2.16 |
| HUDVL | q99.9 | 460.1 | 19 | 467.3 | 7.26 | 0.4 | 2.97 | 3.03 |
| LONGIL | sd | 331.6 | 7.7 | 319.7 | -11.9 | -1.6 |  |  |
| LONGIL | skew | -0.6957 | 0.17 | -0.4726 | 0.223 | 1.3 |  |  |
| LONGIL | q0.1 | -1913 | 3.5e+02 | -1415 | 499 | 1.4 | -5.69 | -4.18 |
| LONGIL | q1 | -1008 | 39 | -900.9 | 107 | 2.7 | -2.96 | -2.63 |
| LONGIL | q99 | 712.9 | 22 | 677.8 | -35.1 | -1.6 | 2.23 | 2.13 |
| LONGIL | q99.9 | 901.5 | 56 | 964 | 62.5 | 1.1 | 2.80 | 2.99 |
| MHKVL | sd | 72.47 | 1.3 | 62.31 | -10.2 | -8.1 |  |  |
| MHKVL | skew | -0.2174 | 0.069 | -0.0969 | 0.12 | 1.7 |  |  |
| MHKVL | q0.1 | -122.2 | 16 | -51.91 | 70.3 | 4.4 | -3.81 | -2.84 |
| MHKVL | q1 | -35.13 | 7.2 | 5.664 | 40.8 | 5.7 | -2.60 | -2.04 |
| MHKVL | q99 | 325.8 | 7.2 | 300.1 | -25.8 | -3.6 | 2.38 | 2.02 |
| MHKVL | q99.9 | 388.4 | 9 | 349.8 | -38.6 | -4.3 | 3.24 | 2.71 |
| MILLWD | sd | 50.93 | 1.1 | 49.06 | -1.87 | -1.7 |  |  |
| MILLWD | skew | -0.5907 | 0.17 | -0.3608 | 0.23 | 1.3 |  |  |
| MILLWD | q0.1 | -288.3 | 68 | -187.9 | 100 | 1.5 | -5.95 | -3.98 |
| MILLWD | q1 | -123.8 | 5.6 | -115.6 | 8.25 | 1.5 | -2.73 | -2.56 |
| MILLWD | q99 | 127.9 | 2.8 | 125.5 | -2.34 | -0.8 | 2.22 | 2.17 |
| MILLWD | q99.9 | 162.3 | 7.9 | 169.5 | 7.25 | 0.9 | 2.89 | 3.03 |
| NORTH | sd | 29.7 | 1.1 | 17.74 | -12 | -10.5 |  |  |
| NORTH | skew | -1.966 | 0.21 | -0.5679 | 1.4 | 6.6 |  |  |
| NORTH | q0.1 | -201 | 7.1 | -77.9 | 123 | 17.3 | -6.78 | -2.64 |
| NORTH | q1 | -127.2 | 15 | -46.28 | 80.9 | 5.6 | -4.30 | -1.57 |
| NORTH | q99 | 63.48 | 6.3 | 41.75 | -21.7 | -3.4 | 2.12 | 1.39 |
| NORTH | q99.9 | 102 | 2.4 | 57.41 | -44.6 | -18.5 | 3.42 | 1.92 |
| NYC | sd | 439.3 | 8.8 | 418.5 | -20.8 | -2.4 |  |  |
| NYC | skew | -0.3263 | 0.094 | -0.2561 | 0.0702 | 0.7 |  |  |
| NYC | q0.1 | -1995 | 1.6e+02 | -1735 | 260 | 1.6 | -4.40 | -3.81 |
| NYC | q1 | -1261 | 58 | -1147 | 113 | 1.9 | -2.73 | -2.48 |
| NYC | q99 | 939.7 | 38 | 913.6 | -26.1 | -0.7 | 2.28 | 2.22 |
| NYC | q99.9 | 1489 | 1.6e+02 | 1342 | -147 | -0.9 | 3.53 | 3.19 |
| WEST | sd | 111.2 | 2.5 | 104.6 | -6.67 | -2.6 |  |  |
| WEST | skew | -0.5772 | 0.16 | -0.3882 | 0.189 | 1.2 |  |  |
| WEST | q0.1 | -574.7 | 96 | -390.6 | 184 | 1.9 | -5.51 | -3.85 |
| WEST | q1 | -262.2 | 16 | -241.8 | 20.4 | 1.3 | -2.70 | -2.51 |
| WEST | q99 | 280.8 | 10 | 266.5 | -14.3 | -1.4 | 2.19 | 2.06 |
| WEST | q99.9 | 401 | 20 | 352.1 | -48.9 | -2.4 | 3.27 | 2.83 |
| TOTAL | sd | 1084 | 21 | 1037 | -46.5 | -2.2 |  |  |
| TOTAL | skew | -0.4414 | 0.091 | -0.2436 | 0.198 | 2.2 |  |  |
| TOTAL | q0.1 | -4327 | 3.9e+02 | -3579 | 748 | 1.9 | -4.34 | -3.65 |
| TOTAL | q1 | -2636 | 1.6e+02 | -2269 | 367 | 2.2 | -2.77 | -2.44 |
| TOTAL | q99 | 2702 | 85 | 2739 | 36.4 | 0.4 | 2.15 | 2.18 |
| TOTAL | q99.9 | 3798 | 1.6e+02 | 3631 | -167 | -1.0 | 3.16 | 3.01 |
| DOWNSTATE | sd | 712.2 | 15 | 671.5 | -40.7 | -2.7 |  |  |
| DOWNSTATE | skew | -0.5527 | 0.098 | -0.3005 | 0.252 | 2.6 |  |  |
| DOWNSTATE | q0.1 | -3354 | 1.9e+02 | -2776 | 578 | 3.0 | -4.59 | -3.77 |
| DOWNSTATE | q1 | -2138 | 1.4e+02 | -1845 | 293 | 2.2 | -2.88 | -2.47 |
| DOWNSTATE | q99 | 1537 | 70 | 1442 | -95.1 | -1.4 | 2.28 | 2.15 |
| DOWNSTATE | q99.9 | 2003 | 1.1e+02 | 2065 | 62.1 | 0.6 | 2.94 | 3.02 |

## Texas (texas2k): model vs data, MW (z in data sd units)

| zone | stat | data | se (day) | model | model - data | in data se | data z | model z |
|---|---|---|---|---|---|---|---|---|
| COAST | sd | 1341 | 56 | 1394 | 53.3 | 0.9 |  |  |
| COAST | skew | -1.369 | 0.25 | -1.972 | -0.603 | -2.4 |  |  |
| COAST | q0.1 | -8215 | 1.5e+03 | -8696 | -481 | -0.3 | -6.30 | -6.66 |
| COAST | q1 | -4071 | 2.6e+02 | -4374 | -303 | -1.2 | -3.21 | -3.44 |
| COAST | q99 | 2589 | 1.3e+02 | 2627 | 37.7 | 0.3 | 1.75 | 1.78 |
| COAST | q99.9 | 4551 | 5.4e+02 | 3445 | -1.11e+03 | -2.0 | 3.22 | 2.39 |
| EAST | sd | 240.5 | 10 | 185.5 | -55 | -5.4 |  |  |
| EAST | skew | -1.076 | 0.39 | -0.6051 | 0.471 | 1.2 |  |  |
| EAST | q0.1 | -1395 | 3.8e+02 | -1003 | 393 | 1.0 | -5.15 | -3.52 |
| EAST | q1 | -815.6 | 69 | -678 | 138 | 2.0 | -2.74 | -2.17 |
| EAST | q99 | 315.9 | 34 | 244.4 | -71.5 | -2.1 | 1.96 | 1.67 |
| EAST | q99.9 | 482.4 | 34 | 406.5 | -75.9 | -2.2 | 2.66 | 2.34 |
| FWEST | sd | 299.5 | 7.3 | 228.1 | -71.3 | -9.7 |  |  |
| FWEST | skew | 0.001086 | 0.082 | -0.113 | -0.114 | -1.4 |  |  |
| FWEST | q0.1 | -997 | 61 | -721.6 | 275 | 4.5 | -3.43 | -2.51 |
| FWEST | q1 | -718.4 | 32 | -518.7 | 200 | 6.3 | -2.50 | -1.83 |
| FWEST | q99 | 742.6 | 38 | 551.7 | -191 | -5.1 | 2.38 | 1.74 |
| FWEST | q99.9 | 943.2 | 48 | 721.2 | -222 | -4.6 | 3.05 | 2.31 |
| NCENT | sd | 1586 | 61 | 1534 | -52 | -0.8 |  |  |
| NCENT | skew | -1.176 | 0.15 | -1.182 | -0.00557 | -0.0 |  |  |
| NCENT | q0.1 | -7965 | 4.6e+02 | -9077 | -1.11e+03 | -2.4 | -4.76 | -5.46 |
| NCENT | q1 | -6222 | 5.1e+02 | -5101 | 1.12e+03 | 2.2 | -3.66 | -2.96 |
| NCENT | q99 | 2879 | 1.5e+02 | 2670 | -209 | -1.4 | 2.08 | 1.95 |
| NCENT | q99.9 | 3618 | 1.4e+02 | 4097 | 479 | 3.3 | 2.54 | 2.85 |
| NORTH | sd | 261.2 | 11 | 159.6 | -102 | -9.4 |  |  |
| NORTH | skew | -1.583 | 0.22 | -0.3292 | 1.25 | 5.7 |  |  |
| NORTH | q0.1 | -2062 | 3.2e+02 | -1032 | 1.03e+03 | 3.2 | -6.23 | -2.29 |
| NORTH | q1 | -1283 | 42 | -838.8 | 444 | 10.6 | -3.25 | -1.55 |
| NORTH | q99 | -13.56 | 17 | -77.9 | -64.3 | -3.9 | 1.61 | 1.37 |
| NORTH | q99.9 | 115 | 29 | 32.03 | -83 | -2.8 | 2.10 | 1.79 |
| SCENT | sd | 781.8 | 27 | 784.2 | 2.46 | 0.1 |  |  |
| SCENT | skew | -0.921 | 0.15 | -0.9498 | -0.0288 | -0.2 |  |  |
| SCENT | q0.1 | -3806 | 4.5e+02 | -4292 | -486 | -1.1 | -4.59 | -5.21 |
| SCENT | q1 | -2822 | 1.6e+02 | -2562 | 260 | 1.6 | -3.33 | -3.00 |
| SCENT | q99 | 1448 | 97 | 1360 | -88.8 | -0.9 | 2.13 | 2.02 |
| SCENT | q99.9 | 2319 | 3.1e+02 | 1997 | -322 | -1.0 | 3.24 | 2.83 |
| SOUTH | sd | 271.4 | 9.6 | 255.5 | -15.9 | -1.7 |  |  |
| SOUTH | skew | -1.072 | 0.13 | -0.7263 | 0.346 | 2.6 |  |  |
| SOUTH | q0.1 | -1377 | 1.3e+02 | -1176 | 201 | 1.5 | -4.99 | -4.25 |
| SOUTH | q1 | -897.4 | 42 | -753 | 144 | 3.5 | -3.22 | -2.69 |
| SOUTH | q99 | 510.2 | 28 | 487.3 | -22.9 | -0.8 | 1.96 | 1.88 |
| SOUTH | q99.9 | 662.2 | 23 | 638.8 | -23.4 | -1.0 | 2.52 | 2.44 |
| WEST | sd | 152.7 | 4.1 | 120.5 | -32.2 | -7.8 |  |  |
| WEST | skew | -0.1273 | 0.094 | -0.086 | 0.0413 | 0.4 |  |  |
| WEST | q0.1 | -651.7 | 16 | -549.3 | 102 | 6.3 | -3.32 | -2.65 |
| WEST | q1 | -530.5 | 14 | -433.5 | 97 | 6.9 | -2.53 | -1.90 |
| WEST | q99 | 203.8 | 25 | 137 | -66.8 | -2.7 | 2.28 | 1.84 |
| WEST | q99.9 | 332.3 | 65 | 236.6 | -95.6 | -1.5 | 3.12 | 2.49 |
| TOTAL | sd | 2733 | 97 | 2768 | 34.5 | 0.4 |  |  |
| TOTAL | skew | -0.9773 | 0.14 | -0.8193 | 0.158 | 1.1 |  |  |
| TOTAL | q0.1 | -1.392e+04 | 1.1e+03 | -1.46e+04 | -673 | -0.6 | -4.68 | -4.93 |
| TOTAL | q1 | -1.006e+04 | 5.6e+02 | -9116 | 939 | 1.7 | -3.27 | -2.93 |
| TOTAL | q99 | 4676 | 3.4e+02 | 4428 | -248 | -0.7 | 2.12 | 2.03 |
| TOTAL | q99.9 | 6017 | 7.6e+02 | 6351 | 333 | 0.4 | 2.61 | 2.73 |
