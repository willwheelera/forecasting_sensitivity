# Daily-cycle (Fourier) forecasts of raw NYISO day-ahead load-forecast errors vs hour blocks

Raw ISO forecast errors e = actual - forecast (MW). Zones: 11 (all); test season-years 2010..2025 (16); 1534300 test zone-hours. Hyperparameters chosen per test year Y on season-years 2006..Y-1 (pooled mean log density). Information rule: day D uses errors through the end of D-2. Tail 1/nu = default block cell in every variant. Method: experiments/forecast_harmonic.py docstring. No randomness. OPF solves: 0. Run time 1058 s.

Score = mean log predictive density per zone-hour (per MW), zones pooled, mean over test years; diff = variant minus reference (positive = better), paired by year; se_years = sd over years / sqrt(n years) (headline: days within a year are strongly autocorrelated and zones co-move); se_batch28 = batch-means se of the pooled daily difference over 28-day blocks of the test days (check).

## Variants and parameters

Mean/sd coefficients per fit (tail: 6 block values of 1/nu per zone and season in every variant). block: 12 per (zone, season, Y-1) = (b, log_s) x 6 blocks. harm_season: (2Km+1) + (2Ks+1) per (zone, season, Y-1). harm_window / harm_ewma: (2Km+1) + (2Ks+1) per (zone, day), refitted daily. harm_blend: both sets + w.

| variant | mean logscore | rmse MW | cover90 | fallback zone-hours | selected (per year: mode, range) |
|---|---|---|---|---|---|
| block | -5.3694 | 83.5 | 0.865 | 0 | - |
| harm_season | -5.3521 | 83.4 | 0.901 | 0 | (5, 2) (4 distinct) |
| harm_window | -5.2762 | 81.6 | 0.903 | 0 | (56, 12, 2) (4 distinct) |
| harm_ewma | -5.2620 | 81.5 | 0.906 | 0 | (14, 12, 2) (3 distinct) |
| harm_blend | -5.2539 | 81.0 | 0.897 | 0 | w 0.25 (recent: harm_ewma (14, 12, 2)) |
| block_recent | -5.2694 | 81.7 | 0.904 | 0 | ('ewma', 14) (1 distinct) |

cover90 at c = 1 (before the sd scale factor), mean over test years: block_recent 0.881, harm_blend 0.882, harm_ewma 0.878, harm_season 0.860, harm_window 0.873. Selected c per year is in the selected table (columns c_*).

Config keys: harm_season (Km, Ks); harm_window (W days, Km, Ks); harm_ewma (H days, Km, Ks); config_scores keys are ((config), c).

## Difference vs block

| variant      |   diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|-------:|-----------:|---------------:|----------:|-------------:|
| block        | 0      |     0      |              0 |        16 |       0      |
| harm_season  | 0.0174 |     0.0038 |             13 |        16 |       0.0027 |
| harm_window  | 0.0932 |     0.0128 |             16 |        16 |       0.0076 |
| harm_ewma    | 0.1075 |     0.0137 |             16 |        16 |       0.0078 |
| harm_blend   | 0.1155 |     0.0124 |             16 |        16 |       0.0068 |
| block_recent | 0.1001 |     0.0134 |             16 |        16 |       0.0077 |

## Difference vs block_recent

| variant     |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:------------|--------:|-----------:|---------------:|----------:|-------------:|
| block       | -0.1001 |     0.0134 |              0 |        16 |       0.0077 |
| harm_season | -0.0827 |     0.0126 |              0 |        16 |       0.0074 |
| harm_window | -0.0069 |     0.0017 |              2 |        16 |       0.0015 |
| harm_ewma   |  0.0074 |     0.0006 |             16 |        16 |       0.0005 |
| harm_blend  |  0.0155 |     0.0017 |             15 |        16 |       0.0013 |

harm_ewma and harm_window minus block_recent isolate the Fourier cycle shape (same recent weights, lag, tail and selection). harm_blend minus block_recent does not: it also adds the season profile and the tuned w.

## Difference vs gas_both

| variant      |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|--------:|-----------:|---------------:|----------:|-------------:|
| block        | -0.0833 |     0.0135 |              0 |        16 |          nan |
| harm_season  | -0.0659 |     0.0122 |              0 |        16 |          nan |
| harm_window  |  0.0099 |     0.0051 |             12 |        16 |          nan |
| harm_ewma    |  0.0242 |     0.0053 |             16 |        16 |          nan |
| harm_blend   |  0.0322 |     0.0051 |             16 |        16 |          nan |
| block_recent |  0.0168 |     0.0053 |             11 |        16 |          nan |

## Difference vs gas_both_kalman

| variant      |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|--------:|-----------:|---------------:|----------:|-------------:|
| block        | -0.1039 |     0.0145 |              0 |        16 |          nan |
| harm_season  | -0.0866 |     0.0128 |              0 |        16 |          nan |
| harm_window  | -0.0107 |     0.0053 |              4 |        16 |          nan |
| harm_ewma    |  0.0035 |     0.0054 |              8 |        16 |          nan |
| harm_blend   |  0.0116 |     0.0055 |             14 |        16 |          nan |
| block_recent | -0.0039 |     0.0052 |              6 |        16 |          nan |

## Difference vs k25h

| variant      |    diff |   se_years |   years_better |   n_years |   se_batch28 |
|:-------------|--------:|-----------:|---------------:|----------:|-------------:|
| block        | -0.0762 |     0.0124 |              0 |        16 |          nan |
| harm_season  | -0.0588 |     0.0108 |              0 |        16 |          nan |
| harm_window  |  0.0171 |     0.0048 |             13 |        16 |          nan |
| harm_ewma    |  0.0313 |     0.0049 |             16 |        16 |          nan |
| harm_blend   |  0.0394 |     0.0042 |             16 |        16 |          nan |
| block_recent |  0.0239 |     0.0048 |             16 |        16 |          nan |

Baseline check: max |block - forecast_gas default| per-year logscore = 8.88e-16.

Row check (k25h from forecast_lag): max |block - forecast_lag default_logscore| per-year = 1.78e-15; max |zone-hours per year - forecast_lag n_hours| = 0. (k25h is scored on the same rows if both are ~0.)

se_batch28 is NaN for gas/lag references: forecast_gas and forecast_lag save only yearly scores, no daily scores.

Years: 16 test years, so se_years has 15 dof (95% t multiplier 2.13) and years_better = 16/16 is the maximum possible.

## Selected settings on a grid boundary (min or max of the grid; K = 0 is the lower edge of the K grids; K = 12 is saturated, a free value per hour, so the natural top rather than a truncation)

| variant     | param             |   years at edge |
|:------------|:------------------|----------------:|
| harm_ewma   | Km 12 (saturated) |              16 |
| harm_window | Km 12 (saturated) |              14 |
| harm_window | Ks 0              |               1 |

## Diff vs block by hour of day (mean over years, se over years)

|   hour | block_recent    | harm_blend      | harm_ewma       | harm_season     | harm_window     |
|-------:|:----------------|:----------------|:----------------|:----------------|:----------------|
|      0 | 0.0799 (0.0112) | 0.1066 (0.0085) | 0.0982 (0.0093) | 0.013 (0.0058)  | 0.0836 (0.0085) |
|      1 | 0.0947 (0.0111) | 0.1044 (0.0093) | 0.0952 (0.0106) | 0.0078 (0.0058) | 0.0803 (0.01)   |
|      2 | 0.1066 (0.0121) | 0.1103 (0.0104) | 0.1029 (0.0124) | 0.0022 (0.008)  | 0.0892 (0.0114) |
|      3 | 0.1119 (0.012)  | 0.1167 (0.0112) | 0.1107 (0.0139) | 0.004 (0.0118)  | 0.0974 (0.0129) |
|      4 | 0.1177 (0.0218) | 0.1368 (0.0216) | 0.1318 (0.0243) | 0.0171 (0.011)  | 0.1167 (0.0239) |
|      5 | 0.1091 (0.0187) | 0.1148 (0.0168) | 0.1095 (0.0193) | 0.0006 (0.0073) | 0.0973 (0.019)  |
|      6 | 0.1083 (0.0209) | 0.1205 (0.0182) | 0.1136 (0.0208) | 0.0083 (0.0067) | 0.0988 (0.0198) |
|      7 | 0.0964 (0.0236) | 0.1228 (0.0201) | 0.1137 (0.0221) | 0.0223 (0.0103) | 0.0987 (0.0201) |
|      8 | 0.0748 (0.0187) | 0.1105 (0.0146) | 0.1014 (0.0162) | 0.016 (0.0081)  | 0.0885 (0.016)  |
|      9 | 0.1006 (0.0161) | 0.1079 (0.0147) | 0.101 (0.0161)  | 0.0132 (0.0059) | 0.0878 (0.0153) |
|     10 | 0.1204 (0.0163) | 0.126 (0.015)   | 0.12 (0.0163)   | 0.0309 (0.0069) | 0.1077 (0.0152) |
|     11 | 0.1303 (0.0173) | 0.1473 (0.0159) | 0.1407 (0.017)  | 0.0524 (0.0098) | 0.1299 (0.0157) |
|     12 | 0.098 (0.0155)  | 0.1095 (0.0145) | 0.1031 (0.016)  | 0.0144 (0.0048) | 0.0925 (0.015)  |
|     13 | 0.0975 (0.0146) | 0.1054 (0.0137) | 0.0973 (0.0149) | 0.0175 (0.0045) | 0.0858 (0.0138) |
|     14 | 0.091 (0.0144)  | 0.0989 (0.0135) | 0.0892 (0.0147) | 0.0203 (0.004)  | 0.0773 (0.0137) |
|     15 | 0.0797 (0.0139) | 0.0963 (0.013)  | 0.0866 (0.014)  | 0.0192 (0.0032) | 0.0722 (0.0132) |
|     16 | 0.0927 (0.0171) | 0.1217 (0.0157) | 0.1115 (0.0166) | 0.045 (0.0077)  | 0.0953 (0.0156) |
|     17 | 0.086 (0.0149)  | 0.0982 (0.0145) | 0.0858 (0.0151) | 0.0171 (0.0048) | 0.068 (0.0139)  |
|     18 | 0.0844 (0.0155) | 0.101 (0.0146)  | 0.0905 (0.0156) | 0.0102 (0.004)  | 0.0724 (0.014)  |
|     19 | 0.0841 (0.0158) | 0.1144 (0.0152) | 0.104 (0.0162)  | 0.0148 (0.0048) | 0.085 (0.0148)  |
|     20 | 0.1092 (0.0158) | 0.1383 (0.0158) | 0.1297 (0.0169) | 0.0287 (0.007)  | 0.1121 (0.0162) |
|     21 | 0.1086 (0.0159) | 0.1182 (0.0146) | 0.11 (0.0158)   | 0.0091 (0.0056) | 0.0944 (0.015)  |
|     22 | 0.1089 (0.0171) | 0.119 (0.0157)  | 0.112 (0.0173)  | 0.0087 (0.0051) | 0.0983 (0.0161) |
|     23 | 0.1112 (0.0198) | 0.1272 (0.0192) | 0.1211 (0.0207) | 0.0244 (0.009)  | 0.1083 (0.0192) |

## Diff vs block by season (mean over years, se over years)

| season   | block_recent    | harm_blend      | harm_ewma       | harm_season     | harm_window     |
|:---------|:----------------|:----------------|:----------------|:----------------|:----------------|
| winter   | 0.0682 (0.0202) | 0.0908 (0.017)  | 0.0763 (0.0205) | 0.0157 (0.01)   | 0.0659 (0.0194) |
| spring   | 0.1145 (0.0209) | 0.1266 (0.0186) | 0.1237 (0.0211) | 0.0197 (0.0052) | 0.1096 (0.0197) |
| summer   | 0.0997 (0.0262) | 0.1121 (0.0232) | 0.106 (0.0266)  | 0.0173 (0.0067) | 0.0935 (0.0261) |
| autumn   | 0.1179 (0.0263) | 0.1326 (0.0246) | 0.1239 (0.0265) | 0.0168 (0.0052) | 0.1038 (0.0257) |

## Selected hyperparameters per test year

|   year | harm_season   | harm_window   | harm_ewma   | block_recent   | blend_recent   | blend_recent_cfg   |   blend_w |   c_harm_season |   c_harm_window |   c_harm_ewma |   c_block_recent |   c_harm_blend |
|-------:|:--------------|:--------------|:------------|:---------------|:---------------|:-------------------|----------:|----------------:|----------------:|--------------:|-----------------:|---------------:|
|   2010 | (7, 2)        | (56, 12, 3)   | (14, 12, 3) | ('ewma', 14)   | harm_ewma      | (14, 12, 3)        |      0.25 |            1.1  |            1.1  |           1.1 |             1.05 |           1.05 |
|   2011 | (7, 2)        | (56, 12, 3)   | (14, 12, 3) | ('ewma', 14)   | harm_ewma      | (14, 12, 3)        |      0.25 |            1.1  |            1.1  |           1.1 |             1.05 |           1.05 |
|   2012 | (7, 1)        | (28, 11, 1)   | (14, 12, 3) | ('ewma', 14)   | harm_ewma      | (14, 12, 3)        |      0.25 |            1.15 |            1.15 |           1.1 |             1.05 |           1.05 |
|   2013 | (5, 1)        | (28, 11, 0)   | (14, 12, 3) | ('ewma', 14)   | harm_ewma      | (14, 12, 3)        |      0.25 |            1.15 |            1.15 |           1.1 |             1.05 |           1.05 |
|   2014 | (5, 1)        | (56, 12, 2)   | (14, 12, 3) | ('ewma', 14)   | harm_ewma      | (14, 12, 3)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.05 |           1.05 |
|   2015 | (7, 1)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.05 |           1.05 |
|   2016 | (7, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2017 | (7, 2)        | (56, 12, 2)   | (14, 12, 4) | ('ewma', 14)   | harm_ewma      | (14, 12, 4)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2018 | (5, 1)        | (56, 12, 2)   | (14, 12, 4) | ('ewma', 14)   | harm_ewma      | (14, 12, 4)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2019 | (5, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2020 | (5, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2021 | (5, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2022 | (5, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2023 | (5, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2024 | (5, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |
|   2025 | (5, 2)        | (56, 12, 2)   | (14, 12, 2) | ('ewma', 14)   | harm_ewma      | (14, 12, 2)        |      0.25 |            1.15 |            1.1  |           1.1 |             1.1  |           1.05 |

Files: scores_hourly.parquet (variant, year, zone, date, hour, season, logscore, sqerr, cover90 per test zone-hour), scores.parquet (per variant and year), selected.parquet, config_scores.parquet (every grid config, every year), baseline_pred.parquet (harm_blend and harm_ewma predictive law on every row of every season-year, for forecast_gas).
