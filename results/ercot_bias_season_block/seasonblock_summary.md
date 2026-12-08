# Bias tracking error per season x 4-hour block (estimator (c) block c+e 30, zones)

Script experiments/bias_season_block.py; test season-years 2020-2025. Delta_own = Delta in the cell's own error sd units (block-month sd of the hourly errors; the cell's target days only enter the MSE and the lag products). se_boot: bootstrap over season-years (n = 200, seed 20261223); se_jack: leave-one-season-year-out jackknife. With 6 test years both se are rough. sd ratio = cell total sd of the hourly errors over the whole-record total sd (all hours, all seasons, the sd the bus sds use), rms over the 8 zones, 2020-2025. Seasons as nyiso_period.SEASON (winter = Dec-Feb, spring = Mar-May, summer = Jun-Aug, autumn = Sep-Nov). 'all blocks' = rms of Delta_own over blocks.

## Delta_own, boot se / jackknife se

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all blocks |
|---|---|---|---|---|---|---|---|
| winter | 0.372 (0.024/0.026) | 0.356 (0.021/0.023) | 0.374 (0.038/0.041) | 0.347 (0.036/0.041) | 0.294 (0.057/0.077) | 0.324 (0.028/0.036) | 0.346 |
| spring | 0.467 (0.073/0.082) | 0.463 (0.076/0.087) | 0.459 (0.077/0.093) | 0.445 (0.080/0.097) | 0.452 (0.074/0.088) | 0.451 (0.079/0.092) | 0.456 |
| summer | 0.465 (0.057/0.062) | 0.500 (0.056/0.060) | 0.349 (0.066/0.069) | 0.342 (0.052/0.055) | 0.342 (0.042/0.045) | 0.376 (0.052/0.054) | 0.401 |
| autumn | 0.370 (0.047/0.047) | 0.328 (0.064/0.063) | 0.390 (0.077/0.092) | 0.350 (0.046/0.048) | 0.298 (0.066/0.069) | 0.309 (0.068/0.071) | 0.342 |
| all | 0.423 (0.020/0.024) | 0.421 (0.022/0.026) | 0.395 (0.031/0.042) | 0.373 (0.030/0.038) | 0.353 (0.031/0.042) | 0.370 (0.031/0.039) | 0.390 |

## Error sd relative to the all-hours whole-record sd

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 1.012 | 1.095 | 1.067 | 1.157 | 1.207 | 1.095 |
| spring | 0.731 | 0.770 | 0.881 | 1.058 | 1.097 | 0.914 |
| summer | 0.769 | 0.717 | 0.869 | 1.200 | 1.280 | 1.017 |
| autumn | 0.727 | 0.757 | 0.879 | 1.022 | 1.058 | 0.861 |
| all | 0.827 | 0.855 | 0.933 | 1.129 | 1.178 | 0.986 |

## Check: season 'all' against hourblock_delta.parquet (delta in block-month sd units)

| block | here | hourblock_delta |
|---|---|---|
| 0-3 | 0.4228 | 0.4228 |
| 4-7 | 0.4209 | 0.4209 |
| 8-11 | 0.3946 | 0.3946 |
| 12-15 | 0.3730 | 0.3730 |
| 16-19 | 0.3527 | 0.3527 |
| 20-23 | 0.3697 | 0.3697 |

Wall time 5 s.
