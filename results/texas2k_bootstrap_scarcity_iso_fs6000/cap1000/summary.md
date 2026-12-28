# Data-sampling error model, texas2k (raw ISO forecast errors, actual - forecast)

Data: 827 summer (Jun-Aug) days x hours 16-19 = 3308 hours, season-years 2017-2025 (9 years, 91-92 days each), complete days only, hours pooled raw. Zone error scaled by L_z / mean actual load of the zone's season-year cell (the parametric convention). Bus draw: Gaussian base-model covariance (nug 0.5) conditioned on the zone sums; seed 20262100. Bootstrap: B = 2000 replicates, seeds 20262101 (two-level), 20262102 (predictive). Costs: shed 5000 $/MWh, spill 30 $/MWh. Solver: MonitoredOPF (seed 20263100 pilot).

Prices: every statistic uses the capped price min(lmp, VOLL = 1000 $/MWh) (lmpsens.dcopf.capped_lmp, grid_cases.capped_statistics); samples.parquet holds the raw solver LMP. Parametric reference: results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000 (capped). Recomputed from the saved samples on 2026-12-24 (--recap, 0 new solves; the solve counts and times below are of the original run).

OPF solves: 3308 (bootstrap, one per historical hour) vs 100000 (parametric theta0 samples, results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000). LP solves of the bootstrap: 3309 (89 s, 26.90 ms per hour; data 2.4 s, spreading 0.3 s); reweighting is free. Sample shed > 0 in 0 hours, spill > 0 in 3266.

What the intervals mean. The parametric B uses the tracking Deltas: how far next period's parameters move from the ones fitted now (delta method on the theta0 samples). The two-level bootstrap is the sampling uncertainty of the 9-year pooled mean (year weights, then day weights within year). They answer different questions, so their widths are not expected to agree. The predictive column draws one year uniformly and Dirichlet day weights within it: the spread of a single future year's mean, if years are exchangeable.

Plain mean: equal weights over hours; se clustered by year (headline: years are the top bootstrap level; the sd of the Y year means over sqrt(Y)) and by day (sd of the D day means over sqrt(D)). Bootstrap: mean and 5-95% interval of E_w. Parametric: Q0 (equal-weight mean of the nested run, se in brackets) and Q0 -/+ 1.645 B. B = sqrt(B2_bias + B2_spread + B2_rho), B2 clipped at 0: the nug, tail and skew rows are left out by choice. B+ = sqrt(rho B2 + max(0, signed sum of the bias, spread, tail and skew B2 plus the cross terms of the correlated pairs; clipped after the sum) + the larger of the nug_up / nug_dn B2) (tail and skew present in this nested run).

| quantity | plain mean ± se (year; day) | bootstrap mean [5%, 95%] | predictive [5%, 95%] | parametric Q0 ± se [B interval] | [B+ interval] | B_bias / B_spread / B_rho |
|---|---|---|---|---|---|---|
| E[λ7293] | 199.2 ± 1; 1.1 | 199.2 [196.8, 202.2] | [193.2, 206.1] | 196.1 ± 0.23 [183.9, 208.4] | [183.1, 209.2] | 6.33 / 3.71 / 1.27 |
| E[λ7049] | 36.24 ± 1; 0.97 | 36.25 [34.82, 39.09] | [33.95, 42.88] | 36.76 ± 0.21 [26.33, 47.2] | [19.49, 54.04] | 5.8 / 2.36 / 1.02 |
| P(λ7293>231.18) | 0.1273 ± 0.0093; 0.0072 | 0.1275 [0.1076, 0.1486] | [0.07544, 0.1844] | 0.09968 ± 0.00095 [0.03643, 0.1629] | [-0.2413, 0.4406] | 0.0295 / 0.0245 / 0.00225 |
| P(λ7049>35.71) | 0.0795 ± 0.011; 0.0076 | 0.07917 [0.05699, 0.1048] | [0.0295, 0.1545] | 0.08233 ± 0.00087 [-0.06829, 0.2329] | [-0.2459, 0.4105] | 0.0832 / 0.0379 / 0.0054 |
| P(shed) | 0 ± 0; 0 | 0 [0, 0] | [0, 0] | 0.0002 ± 4.5e-05 [-0.0003703, 0.0007703] | [-0.000156, 0.000556] | 0.000267 / 0.000198 / 9.71e-05 |
| E[λ_up 7293] | 199.2 ± 1; 1.1 | 199.2 [196.8, 202.2] | [193.2, 206.1] | 196.1 ± 0.23 [183.9, 208.4] | [183.1, 209.2] | 6.33 / 3.71 / 1.27 |
| E[λ_dn 7293] | 199.2 ± 1; 1.1 | 199.2 [196.8, 202.2] | [193.2, 206.1] | 196.1 ± 0.23 [183.9, 208.4] | [183.1, 209.2] | 6.33 / 3.71 / 1.27 |
| E[λ_up−λ_dn 7293] | 0 ± 0; 0 | 0 [0, 0] | [0, 0] | 0 ± 0 [0, 0] | [0, 0] | 0 / 0 / 0 |
| E[(λ7293−231.18)+] | 3.687 ± 0.9; 0.9 | 3.703 [2.127, 6.428] | [0.6771, 10.57] | 4.132 ± 0.22 [-7.446, 15.71] | [-12.77, 21.03] | 6.17 / 3.18 / 1.15 |
| E[(λ7049−35.71)+] | 2.232 ± 1; 0.96 | 2.236 [0.8443, 5.159] | [0.1232, 8.778] | 2.769 ± 0.21 [-6.656, 12.19] | [-14.38, 19.91] | 5.08 / 2.44 / 1.04 |

Thresholds ($/MWh, 0.9 quantile of the nested samples): 7293: 231.18, 7049: 35.71. E[lambda] in $/MWh, P unitless. Mean of E_w over replicates is the year-balanced mean (equal to the plain mean only for equal days per year).

## Shifted-log and logit intervals of the data sampling statistics

Plain mean Q0 with the two-level bootstrap sd B of each statistic: log interval floor 0 for E and the excess (lmpsens.transform.log_interval, sd of log Q = B / Q0), logit interval for P (lmpsens.transform.logit_interval); 5-95%, $/MWh or probability. Beside them the bootstrap 5-95% interval (the percentile interval, which needs no transform) and the linear Q0 -/+ 1.645 B.

| quantity | Q0 | B (bootstrap sd) | linear | shifted log / logit | bootstrap percentile |
|---|---|---|---|---|---|
| E[λ7293] | 199.2 | 1.68 | [196.4, 202] | [196.4, 202] | [196.8, 202.2] |
| E[λ7049] | 36.24 | 1.55 | [33.7, 38.79] | [33.78, 38.88] | [34.82, 39.09] |
| P(λ7293>231.18) | 0.1273 | 0.0126 | [0.1066, 0.1479] | [0.108, 0.1494] | [0.1076, 0.1486] |
| P(λ7049>35.71) | 0.0795 | 0.0143 | [0.05603, 0.103] | [0.05897, 0.1064] | [0.05699, 0.1048] |
| E[(λ7293−231.18)+] | 3.687 | 1.42 | [1.351, 6.024] | [1.957, 6.948] | [2.127, 6.428] |
| E[(λ7049−35.71)+] | 2.232 | 1.53 | [-0.2882, 4.753] | [0.7219, 6.904] | [0.8443, 5.159] |

## Tail mean (data-sampling bar)

Excess E[(lambda - c)+] ($/MWh), P(lambda > c) and T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh) with c the threshold above (as grid_cases). Plain: equal weights over hours. Two-level bootstrap: mean, sd and 5-95% interval of the B replicates (T computed per replicate from that replicate's excess and P); predictive: sd and interval of a single future year. Replicates with P = 0 have T undefined and are dropped from the T statistics (counts in the last row per bus).

| bus | statistic | plain | bootstrap mean | bootstrap sd | bootstrap [5%, 95%] | predictive sd [5%, 95%] |
|---|---|---|---|---|---|---|
| 7293 | E[(lambda-c)+] | 3.687 | 3.703 | 1.42 | [2.127, 6.428] | 3.84 [0.6771, 10.57] |
| 7293 | P(lambda>c) | 0.1273 | 0.1275 | 0.0126 | [0.1076, 0.1486] | 0.0337 [0.07544, 0.1844] |
| 7293 | T | 260.2 | 260.2 | 10.6 | [248.7, 280.4] | 29.4 [239.5, 311] |
| 7293 | T undefined (P = 0) | | 0 of 2000 | | | 0 |
| 7049 | E[(lambda-c)+] | 2.232 | 2.236 | 1.53 | [0.8443, 5.159] | 4.17 [0.1232, 8.778] |
| 7049 | P(lambda>c) | 0.0795 | 0.07917 | 0.0143 | [0.05699, 0.1048] | 0.0388 [0.0295, 0.1545] |
| 7049 | T | 63.79 | 63.19 | 15.8 | [47.86, 94.06] | 27.8 [38.02, 99.66] |
| 7049 | T undefined (P = 0) | | 0 of 2000 | | | 0 |
