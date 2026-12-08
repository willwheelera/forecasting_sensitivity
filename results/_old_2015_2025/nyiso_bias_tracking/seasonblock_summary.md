# Bias tracking error per season x 4-hour block (estimator (c) block c+e 30, zones)

Script experiments/bias_season_block.py; test years 2018-2025. Delta_own = Delta in the cell's own error sd units (block-month sd of the hourly errors; the cell's target days only enter the MSE and the lag products). se_boot: bootstrap over years (n = 1000, seed 20261223); se_jack: leave-one-year-out jackknife. With only 8 years both se are rough. sd ratio = cell total sd of the hourly errors over the whole-record total sd (all hours, all seasons, the sd the bus sds use), rms over the 11 zones, 2018-2025. Seasons as nyiso_errors.SEASON (winter = Jan-Mar, spring = Apr-Jun, summer = Jul-Sep, autumn = Oct-Dec). 'all blocks' = rms of Delta_own over blocks.

## Delta_own, boot se / jackknife se

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all blocks |
|---|---|---|---|---|---|---|---|
| winter | 0.274 (0.041/0.044) | 0.269 (0.044/0.046) | 0.299 (0.064/0.068) | 0.268 (0.037/0.042) | 0.264 (0.054/0.063) | 0.245 (0.055/0.063) | 0.270 |
| spring | 0.238 (0.029/0.030) | 0.318 (0.074/0.085) | 0.244 (0.050/0.054) | 0.230 (0.020/0.022) | 0.265 (0.024/0.024) | 0.255 (0.035/0.039) | 0.260 |
| summer | 0.243 (0.033/0.038) | 0.241 (0.035/0.040) | 0.229 (0.039/0.042) | 0.229 (0.062/0.066) | 0.226 (0.037/0.037) | 0.253 (0.048/0.051) | 0.237 |
| autumn | 0.310 (0.028/0.030) | 0.292 (0.023/0.024) | 0.201 (0.034/0.034) | 0.194 (0.021/0.022) | 0.256 (0.024/0.024) | 0.256 (0.019/0.021) | 0.255 |
| all | 0.268 (0.019/0.020) | 0.281 (0.031/0.034) | 0.244 (0.025/0.025) | 0.230 (0.018/0.019) | 0.253 (0.021/0.023) | 0.252 (0.022/0.023) | 0.255 |

## Error sd relative to the all-hours whole-record sd

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.706 | 0.762 | 1.044 | 1.145 | 0.923 | 0.804 |
| spring | 0.683 | 0.713 | 1.045 | 1.263 | 1.210 | 0.914 |
| summer | 0.861 | 0.805 | 1.073 | 1.450 | 1.535 | 1.178 |
| autumn | 0.645 | 0.690 | 0.933 | 1.014 | 0.817 | 0.729 |
| all | 0.735 | 0.750 | 1.034 | 1.241 | 1.169 | 0.934 |

## Check: season 'all' against hourblock_delta.parquet (delta in block-month sd units)

| block | here | hourblock_delta |
|---|---|---|
| 0-3 | 0.2675 | 0.2675 |
| 4-7 | 0.2808 | 0.2808 |
| 8-11 | 0.2443 | 0.2443 |
| 12-15 | 0.2304 | 0.2304 |
| 16-19 | 0.2527 | 0.2527 |
| 20-23 | 0.2523 | 0.2523 |

Wall time 36 s.
