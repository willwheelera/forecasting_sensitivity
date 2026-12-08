# Bias tracking error per season x 4-hour block (estimator (c) block c+e 30, zones)

Script experiments/bias_season_block.py; test season-years 2008-2025. Delta_own = Delta in the cell's own error sd units (block-month sd of the hourly errors; the cell's target days only enter the MSE and the lag products). se_boot: bootstrap over season-years (n = 200, seed 20261223); se_jack: leave-one-season-year-out jackknife. With 18 test years both se are rough. sd ratio = cell total sd of the hourly errors over the whole-record total sd (all hours, all seasons, the sd the bus sds use), rms over the 11 zones, 2008-2025. Seasons as nyiso_period.SEASON (winter = Dec-Feb, spring = Mar-May, summer = Jun-Aug, autumn = Sep-Nov). 'all blocks' = rms of Delta_own over blocks.

## Delta_own, boot se / jackknife se

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all blocks |
|---|---|---|---|---|---|---|---|
| winter | 0.228 (0.026/0.026) | 0.222 (0.029/0.031) | 0.236 (0.034/0.034) | 0.223 (0.038/0.036) | 0.273 (0.025/0.027) | 0.254 (0.026/0.026) | 0.240 |
| spring | 0.329 (0.038/0.041) | 0.300 (0.054/0.051) | 0.284 (0.040/0.041) | 0.276 (0.037/0.039) | 0.325 (0.032/0.033) | 0.303 (0.033/0.033) | 0.303 |
| summer | 0.228 (0.040/0.043) | 0.282 (0.035/0.036) | 0.305 (0.040/0.040) | 0.238 (0.034/0.033) | 0.254 (0.034/0.033) | 0.259 (0.050/0.049) | 0.262 |
| autumn | 0.232 (0.020/0.021) | 0.234 (0.026/0.031) | 0.223 (0.030/0.031) | 0.226 (0.022/0.025) | 0.241 (0.022/0.025) | 0.227 (0.027/0.031) | 0.231 |
| all | 0.257 (0.018/0.022) | 0.261 (0.021/0.025) | 0.264 (0.021/0.021) | 0.241 (0.019/0.019) | 0.275 (0.019/0.020) | 0.262 (0.022/0.022) | 0.260 |

## Error sd relative to the all-hours whole-record sd

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.710 | 0.761 | 0.947 | 1.045 | 0.901 | 0.804 |
| spring | 0.658 | 0.740 | 0.955 | 1.082 | 1.040 | 0.831 |
| summer | 0.897 | 0.869 | 1.146 | 1.456 | 1.543 | 1.276 |
| autumn | 0.693 | 0.755 | 0.914 | 1.043 | 0.993 | 0.868 |
| all | 0.753 | 0.791 | 1.004 | 1.180 | 1.162 | 0.975 |

## Check: season 'all' against hourblock_delta.parquet (delta in block-month sd units)

| block | here | hourblock_delta |
|---|---|---|
| 0-3 | 0.2571 | 0.2571 |
| 4-7 | 0.2611 | 0.2611 |
| 8-11 | 0.2640 | 0.2640 |
| 12-15 | 0.2409 | 0.2409 |
| 16-19 | 0.2746 | 0.2746 |
| 20-23 | 0.2616 | 0.2616 |

Wall time 18 s.
