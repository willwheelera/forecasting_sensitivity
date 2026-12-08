# Rolling-origin hold-out of error-model groupings (ERCOT)

Test years 2022..2025 (4 scored, 0 dropped for NaN), seed 20261123, circular 4-day block-bootstrap resamples 200. Each year predicted from parameters of years <= Y-1 and the day-ahead load of Y. Score = mean log predictive density per zone-hour (per MW), all zones pooled; diff = grouping minus default (positive = better), paired by year; se_years = sd of the paired differences / sqrt(n years). OPF solves: 0. Cells using the most recent earlier year (cell missing from the memory window), summed over targets none and all levels/specs: 0.

| variant    |   mean_logscore |   mean_diff |   se_years |   wins_vs_default |   best_in_years |   mean_day_boot_se_diff |
|:-----------|----------------:|------------:|-----------:|------------------:|----------------:|------------------------:|
| year       |         -7.0968 |      0.0598 |     0.0212 |                 4 |               3 |                  0.0157 |
| allhours   |         -7.132  |      0.0246 |     0.0035 |                 4 |               1 |                  0.0064 |
| default    |         -7.1566 |      0      |     0      |                 0 |               0 |                  0      |
| mem3       |         -7.1844 |     -0.0278 |     0.0157 |                 0 |               0 |                  0.0148 |
| memall     |         -7.204  |     -0.0474 |     0.0166 |                 0 |               0 |                  0.0167 |
| month      |         -7.2785 |     -0.1219 |     0.0123 |                 0 |               0 |                  0.0201 |
| zones_nyca |         -7.3643 |     -0.2077 |     0.066  |                 0 |               0 |                  0.0209 |

Per-year paired diff:

|   year |   allhours |   default |    mem3 |   memall |   month |   year |   zones_nyca |
|-------:|-----------:|----------:|--------:|---------:|--------:|-------:|-------------:|
|   2022 |     0.0185 |         0 | -0.0231 |  -0.0277 | -0.1239 | 0.0035 |      -0.2981 |
|   2023 |     0.0206 |         0 | -0.0089 |  -0.011  | -0.1085 | 0.0629 |      -0.101  |
|   2024 |     0.025  |         0 | -0.0735 |  -0.0741 | -0.0995 | 0.1063 |      -0.0882 |
|   2025 |     0.0343 |         0 | -0.0057 |  -0.0768 | -0.1555 | 0.0663 |      -0.3436 |
