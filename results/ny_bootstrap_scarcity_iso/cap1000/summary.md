# Data-sampling error model, ny (raw ISO forecast errors, actual - forecast)

Data: 1932 summer (Jun-Aug) days x hours 16-19 = 7728 hours, season-years 2005-2025 (21 years, 92-92 days each), complete days only, hours pooled raw. Zone error scaled by L_z / mean actual load of the zone's season-year cell (the parametric convention). Bus draw: Gaussian base-model covariance (nug 0.12) conditioned on the zone sums; seed 20262100. Bootstrap: B = 2000 replicates, seeds 20262101 (two-level), 20262102 (predictive). Costs: shed 2000 $/MWh, spill 30 $/MWh. Solver: MonitoredOPF (seed 20263100 pilot).

Prices: every statistic uses the capped price min(lmp, VOLL = 1000 $/MWh) (lmpsens.dcopf.capped_lmp, grid_cases.capped_statistics); samples.parquet holds the raw solver LMP. Parametric reference: results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso (capped). Recomputed from the saved samples on 2026-12-24 (--recap, 0 new solves; the solve counts and times below are of the original run).

OPF solves: 7728 (bootstrap, one per historical hour) vs 100000 (parametric theta0 samples, results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso). LP solves of the bootstrap: 7745 (42 s, 5.43 ms per hour; data 0.9 s, spreading 0.6 s); reweighting is free. Sample shed > 0 in 1 hours, spill > 0 in 38.

What the intervals mean. The parametric B uses the tracking Deltas: how far next period's parameters move from the ones fitted now (delta method on the theta0 samples). The two-level bootstrap is the sampling uncertainty of the 21-year pooled mean (year weights, then day weights within year). They answer different questions, so their widths are not expected to agree. The predictive column draws one year uniformly and Dirichlet day weights within it: the spread of a single future year's mean, if years are exchangeable.

Plain mean: equal weights over hours; se clustered by year (headline: years are the top bootstrap level; the sd of the Y year means over sqrt(Y)) and by day (sd of the D day means over sqrt(D)). Bootstrap: mean and 5-95% interval of E_w. Parametric: Q0 (equal-weight mean of the nested run, se in brackets) and Q0 -/+ 1.645 B. B = sqrt(B2_bias + B2_spread + B2_rho), B2 clipped at 0: the nug, tail and skew rows are left out by choice. B+ = sqrt(rho B2 + max(0, signed sum of the bias, spread, tail and skew B2 plus the cross terms of the correlated pairs; clipped after the sum) + the larger of the nug_up / nug_dn B2) (tail and skew present in this nested run).

| quantity | plain mean ± se (year; day) | bootstrap mean [5%, 95%] | predictive [5%, 95%] | parametric Q0 ± se [B interval] | [B+ interval] | B_bias / B_spread / B_rho |
|---|---|---|---|---|---|---|
| E[λ1486] | 58.47 ± 3.7; 2.6 | 58.53 [51.2, 67.13] | [35.32, 96.94] | 58.28 ± 0.41 [25.53, 91.03] | [25.47, 91.09] | 16.8 / 9.65 / 4.56 |
| E[λ1493] | 57.65 ± 3.7; 2.6 | 57.71 [50.39, 66.31] | [34.56, 96.18] | 57.45 ± 0.41 [24.77, 90.12] | [24.75, 90.14] | 16.8 / 9.6 / 4.53 |
| P(λ1486>32.52) | 0.1145 ± 0.0086; 0.0065 | 0.115 [0.09651, 0.1356] | [0.04614, 0.2034] | 0.09993 ± 0.00095 [0.01319, 0.1867] | [-0.04061, 0.2405] | 0.0435 / 0.0274 / 0.0117 |
| P(λ1493>31.50) | 0.1087 ± 0.0091; 0.0064 | 0.1092 [0.09026, 0.1303] | [0.0398, 0.2007] | 0.09877 ± 0.00094 [0.003548, 0.194] | [-0.05929, 0.2568] | 0.0495 / 0.0281 / 0.0105 |
| P(shed) | 0.0001294 ± 0.00013; 0.00013 | 0.0001304 [1.433e-06, 0.0005027] | [0, 0.000346] | 0.00054 ± 7.3e-05 [-0.0005914, 0.001671] | [-0.002688, 0.003768] | 0.000526 / 0.000438 / 6.66e-05 |
| E[λ_up 1486] | 58.47 ± 3.7; 2.6 | 58.53 [51.2, 67.13] | [35.32, 96.94] | 58.28 ± 0.41 [25.53, 91.03] | [25.47, 91.09] | 16.8 / 9.65 / 4.56 |
| E[λ_dn 1486] | 58.47 ± 3.7; 2.6 | 58.53 [51.2, 67.13] | [35.32, 96.94] | 58.28 ± 0.41 [25.53, 91.03] | [25.47, 91.09] | 16.8 / 9.65 / 4.56 |
| E[λ_up−λ_dn 1486] | 0 ± 0; 0 | 0 [0, 0] | [0, 0] | 0 ± 0 [0, 0] | [0, 0] | 0 / 0 / 0 |
| E[(λ1486−32.52)+] | 26.2 ± 3.7; 2.6 | 26.26 [18.93, 34.87] | [3.087, 64.64] | 26 ± 0.41 [-6.75, 58.75] | [-6.805, 58.8] | 16.8 / 9.65 / 4.56 |
| E[(λ1493−31.50)+] | 26.17 ± 3.7; 2.6 | 26.23 [18.9, 34.83] | [3.095, 64.68] | 25.96 ± 0.41 [-6.719, 58.63] | [-6.733, 58.65] | 16.8 / 9.61 / 4.53 |

Thresholds ($/MWh, 0.9 quantile of the nested samples): 1486: 32.52, 1493: 31.50. E[lambda] in $/MWh, P unitless. Mean of E_w over replicates is the year-balanced mean (equal to the plain mean only for equal days per year).

## Shifted-log and logit intervals of the data sampling statistics

Plain mean Q0 with the two-level bootstrap sd B of each statistic: log interval floor 0 for E and the excess (lmpsens.transform.log_interval, sd of log Q = B / Q0), logit interval for P (lmpsens.transform.logit_interval); 5-95%, $/MWh or probability. Beside them the bootstrap 5-95% interval (the percentile interval, which needs no transform) and the linear Q0 -/+ 1.645 B.

| quantity | Q0 | B (bootstrap sd) | linear | shifted log / logit | bootstrap percentile |
|---|---|---|---|---|---|
| E[λ1486] | 58.47 | 4.92 | [50.37, 66.57] | [50.9, 67.15] | [51.2, 67.13] |
| E[λ1493] | 57.65 | 4.92 | [49.56, 65.74] | [50.1, 66.33] | [50.39, 66.31] |
| P(λ1486>32.52) | 0.1145 | 0.0119 | [0.09492, 0.1341] | [0.09633, 0.1356] | [0.09651, 0.1356] |
| P(λ1493>31.50) | 0.1087 | 0.0123 | [0.08853, 0.1289] | [0.09011, 0.1306] | [0.09026, 0.1303] |
| P(shed) | 0.0001294 | 0.000208 | [-0.0002131, 0.0004719] | [9.169e-06, 0.001823] | [1.433e-06, 0.0005027] |
| E[(λ1486−32.52)+] | 26.2 | 4.92 | [18.1, 34.3] | [19.23, 35.69] | [18.93, 34.87] |
| E[(λ1493−31.50)+] | 26.17 | 4.92 | [18.08, 34.26] | [19.21, 35.65] | [18.9, 34.83] |

## Tail mean (data-sampling bar)

Excess E[(lambda - c)+] ($/MWh), P(lambda > c) and T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh) with c the threshold above (as grid_cases). Plain: equal weights over hours. Two-level bootstrap: mean, sd and 5-95% interval of the B replicates (T computed per replicate from that replicate's excess and P); predictive: sd and interval of a single future year. Replicates with P = 0 have T undefined and are dropped from the T statistics (counts in the last row per bus).

| bus | statistic | plain | bootstrap mean | bootstrap sd | bootstrap [5%, 95%] | predictive sd [5%, 95%] |
|---|---|---|---|---|---|---|
| 1486 | E[(lambda-c)+] | 26.2 | 26.26 | 4.92 | [18.93, 34.87] | 19.7 [3.087, 64.64] |
| 1486 | P(lambda>c) | 0.1145 | 0.115 | 0.0119 | [0.09651, 0.1356] | 0.0482 [0.04614, 0.2034] |
| 1486 | T | 261.3 | 260.2 | 30.5 | [210.1, 311.5] | 116 [77.52, 438.6] |
| 1486 | T undefined (P = 0) | | 0 of 2000 | | | 0 |
| 1493 | E[(lambda-c)+] | 26.17 | 26.23 | 4.92 | [18.9, 34.83] | 19.7 [3.095, 64.68] |
| 1493 | P(lambda>c) | 0.1087 | 0.1092 | 0.0123 | [0.09026, 0.1303] | 0.0498 [0.0398, 0.2007] |
| 1493 | T | 272.3 | 271.2 | 32 | [219.2, 327.8] | 125 [79.98, 483.6] |
| 1493 | T undefined (P = 0) | | 0 of 2000 | | | 0 |
