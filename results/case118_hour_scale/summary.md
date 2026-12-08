# Hour/season scaling of the 118-bus delta-method band (linear response)

Delta method only, n = 100,000 samples per case at the forecast, seed 20268000 (same normal draws as allbus_gauss, so each case's errors are the base errors times f_sd). Prices $/MWh. Configuration of results/case118_nested/allbus_gauss_B1000 (bias Delta_b 0.2988, spread Delta_s 0.1793 / r 0.0738, rho Fisher z 0.1126; thresholds from its thresholds.parquet). Script experiments/case118_hour_scale.py.

## Factors

f_sd: bus sds x f_sd (cell error sd over the all-hours whole-record sd). Delta_own: bias tracking error in the cell's own error sd units. Delta_b (model, units of the bus sd) = 0.2988 Delta_own / 0.2601, where 0.2601 is Delta_own pooled over all hours and seasons (rms over the six blocks of the 'all' season row). f_D = f_sd Delta_b / 0.2988 is the MW bias error relative to all hours. se = the larger of the year-bootstrap and year-jackknife se (8 test years, so rough); the base case is the reference and has no range.

| case | cell | f_sd | Delta_own ± se | Delta_b | f_D |
|---|---|---|---|---|---|
| base | all hours, all seasons | 1.000 | 0.260 ± 0.000 | 0.299 | 1.000 |
| low | spring 0-3 | 0.658 | 0.329 ± 0.041 | 0.378 | 0.832 |
| evening | 16-19, all seasons | 1.162 | 0.275 ± 0.020 | 0.315 | 1.227 |
| peak | summer 16-19 | 1.543 | 0.254 ± 0.034 | 0.291 | 1.504 |

Low and peak are the cells with the lowest and highest sd ratio among the 24 season x block cells. (By Delta_own instead the extremes are winter 4-7, 0.222, and spring 0-3, 0.329; not run.) Evening is block 16-19 pooled over seasons.

### Bias tracking error Delta_own (boot se / jackknife se) (cell's own error sd units), zones, tracker (c) block c+e 30

Test years 2018-2025; se = bootstrap / jackknife over years (8 years, so the cell se's are rough). Seasons as nyiso_errors.SEASON (winter Jan-Mar, spring Apr-Jun, summer Jul-Sep, autumn Oct-Dec). Source: results/nyiso_bias_season_block/seasonblock_delta.parquet.

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all blocks |
|---|---|---|---|---|---|---|---|
| winter | 0.228 (0.026/0.026) | 0.222 (0.029/0.031) | 0.236 (0.034/0.034) | 0.223 (0.038/0.036) | 0.273 (0.025/0.027) | 0.254 (0.026/0.026) | 0.240 |
| spring | 0.329 (0.038/0.041) | 0.300 (0.054/0.051) | 0.284 (0.040/0.041) | 0.276 (0.037/0.039) | 0.325 (0.032/0.033) | 0.303 (0.033/0.033) | 0.303 |
| summer | 0.228 (0.040/0.043) | 0.282 (0.035/0.036) | 0.305 (0.040/0.040) | 0.238 (0.034/0.033) | 0.254 (0.034/0.033) | 0.259 (0.050/0.049) | 0.262 |
| autumn | 0.232 (0.020/0.021) | 0.234 (0.026/0.031) | 0.223 (0.030/0.031) | 0.226 (0.022/0.025) | 0.241 (0.022/0.025) | 0.227 (0.027/0.031) | 0.231 |
| all | 0.257 (0.018/0.022) | 0.261 (0.021/0.025) | 0.264 (0.021/0.021) | 0.241 (0.019/0.019) | 0.275 (0.019/0.020) | 0.262 (0.022/0.022) | 0.260 |

### Error sd relative to the all-hours whole-record sd (f_sd)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.710 | 0.761 | 0.947 | 1.045 | 0.901 | 0.804 |
| spring | 0.658 | 0.740 | 0.955 | 1.082 | 1.040 | 0.831 |
| summer | 0.897 | 0.869 | 1.146 | 1.456 | 1.543 | 1.276 |
| autumn | 0.693 | 0.755 | 0.914 | 1.043 | 0.993 | 0.868 |
| all | 0.753 | 0.791 | 1.004 | 1.180 | 1.162 | 0.975 |

## Results

n* = (sigma_Q / B)^2 with B the total band (bias + spread + rho), se by delta method from se(B^2); bias share = B_bias^2 / B^2.

n* range: n* at Delta_own + se (smaller n*) to Delta_own - se (larger n*), only the bias band changing.

| case | statistic | value | sigma_Q | B ± se | bias share | n* | n* range from Delta ± se |
|---|---|---|---|---|---|---|---|
| base | E[λ49] | 29.0319 | 3.3843 | 0.8967 ± 0.0032 | 0.996 | 14 | 14 to 14 |
| base | P(λ49>35) | 0.0484 | 0.2145 | 0.0323 ± 0.0004 | 0.868 | 44 | 44 to 44 |
| low | E[λ49] | 28.6596 | 2.8918 | 0.9482 ± 0.0035 | 0.997 | 9 | 7 to 12 |
| low | P(λ49>35) | 0.0054 | 0.0734 | 0.0065 ± 0.0002 | 0.820 | 127 | 104 to 157 |
| evening | E[λ49] | 29.1843 | 3.5776 | 1.0035 ± 0.0035 | 0.996 | 13 | 11 to 15 |
| evening | P(λ49>35) | 0.0766 | 0.2659 | 0.0477 ± 0.0005 | 0.911 | 31 | 27 to 36 |
| peak | E[λ49] | 29.4837 | 3.9330 | 1.0167 ± 0.0033 | 0.996 | 15 | 12 to 20 |
| peak | P(λ49>35) | 0.1422 | 0.3492 | 0.0678 ± 0.0005 | 0.941 | 27 | 21 to 35 |

The n* ratios to base inherit the uncertainty of Delta_own. Where the bias band dominates, n* goes as Delta^2, so the relative se of n* is about twice that of Delta: low 12% on Delta, about 25% on n*, evening 7% on Delta, about 15% on n*, peak 14% on Delta, about 27% on n*. Only the cell's Delta_own is varied, not the base Delta (itself uncertain).

## n* relative to base, E[lambda_i] at the 117 buses whose price moves in all four cases

| case | median ratio | min | max |
|---|---|---|---|
| base | 1.000 | 1.000 | 1.000 |
| low | 0.651 | 0.439 | 2.411 |
| evening | 0.893 | 0.850 | 1.251 |
| peak | 1.055 | 0.843 | 2.647 |

## Cost

| case | OPF solves | regions visited | wall time (s) |
|---|---|---|---|
| base | 449 | 289 | 216 |
| low | 72 | 43 | 195 |
| evening | 1059 | 669 | 227 |
| peak | 6543 | 4006 | 264 |
