# Direct-sampling error model, ny (raw ISO forecast errors, actual - forecast)

Data: 1932 summer (Jun-Aug) days x hours 16-19 = 7728 hours, season-years 2005-2025 (21 years, 92-92 days each), complete days only, hours pooled raw. Zone error scaled by L_z / mean actual load of the zone's season-year cell (the parametric convention). Bus draw: Gaussian base-model covariance (nug 0.12) conditioned on the zone sums; seed 20262100. Bootstrap: B = 2000 replicates, seeds 20262101 (two-level), 20262102 (predictive). Costs: shed 2000 $/MWh, spill 30 $/MWh. Solver: MonitoredOPF (seed 20263100 pilot).

Prices: every statistic uses the capped price min(lmp, VOLL = 2000 $/MWh) (lmpsens.dcopf.capped_lmp, grid_cases.capped_statistics); samples.parquet holds the raw solver LMP. Parametric reference: results/ny_nested/mixbus_T_B2000_ml (capped). Recomputed from the saved samples on 2026-12-11 (--recap, 0 new solves; the solve counts and times below are of the original run).

OPF solves: 7728 (bootstrap, one per historical hour) vs 100000 (parametric theta0 samples, results/ny_nested/mixbus_T_B2000_ml). LP solves of the bootstrap: 7746 (19 s, 2.46 ms per hour; data 0.6 s, spreading 0.5 s); reweighting is free. Sample shed > 0 in 4 hours, spill > 0 in 48.

What the intervals mean. The parametric B uses the tracking Deltas: how far next period's parameters move from the ones fitted now (delta method on the theta0 samples). The two-level bootstrap is the sampling uncertainty of the 21-year pooled mean (year weights, then day weights within year). They answer different questions, so their widths are not expected to agree. The predictive column draws one year uniformly and Dirichlet day weights within it: the spread of a single future year's mean, if years are exchangeable.

Plain mean: equal weights over hours; se clustered by year (headline: years are the top bootstrap level; the sd of the Y year means over sqrt(Y)) and by day (sd of the D day means over sqrt(D)). Bootstrap: mean and 5-95% interval of E_w. Parametric: Q0 (equal-weight mean of the nested run, se in brackets) and Q0 -/+ 1.645 B. B = sqrt(B2_bias + B2_spread + B2_rho), B2 clipped at 0: the nug, tail and skew rows are left out by choice. B+ = sqrt(rho B2 + max(0, signed sum of the bias, spread, tail and skew B2 plus the cross terms of the correlated pairs; clipped after the sum) + the larger of the nug_up / nug_dn B2) (tail and skew present in this nested run).

| quantity | plain mean ± se (year; day) | bootstrap mean [5%, 95%] | predictive [5%, 95%] | parametric Q0 ± se [B interval] | [B+ interval] | B_bias / B_spread / B_rho |
|---|---|---|---|---|---|---|
| E[λ1486] | 33.99 ± 0.77; 0.78 | 34.02 [32.8, 36.52] | [32.21, 41.48] | 34.58 ± 0.19 [30.77, 38.4] | [31.12, 38.04] | 1.69 / 1.36 / 0.823 |
| E[λ1493] | 33.16 ± 0.77; 0.77 | 33.19 [32.01, 35.67] | [31.46, 40.63] | 33.76 ± 0.18 [30.03, 37.49] | [30.42, 37.1] | 1.67 / 1.3 / 0.803 |
| P(λ1486>32.49) | 0.1062 ± 0.012; 0.0063 | 0.1062 [0.08433, 0.1306] | [0.02819, 0.223] | 0.09944 ± 0.00095 [0.03183, 0.167] | [0.03256, 0.1663] | 0.0346 / 0.02 / 0.00967 |
| P(λ1493>31.50) | 0.1003 ± 0.011; 0.0061 | 0.1005 [0.08081, 0.1225] | [0.02351, 0.2011] | 0.0966 ± 0.00093 [0.002434, 0.1908] | [0.002666, 0.1905] | 0.0515 / 0.0245 / 0.00474 |
| P(shed) | 0.0005176 ± 0.00036; 0.00037 | 0.0005329 [3.5e-05, 0.0017] | [0, 0.004219] | 0.00085 ± 9.2e-05 [-0.0004864, 0.002186] | [-0.0002659, 0.001966] | 0.000656 / 0.000352 / 0.000326 |
| E[λ_up 1486] | 33.99 ± 0.77; 0.78 | 34.02 [32.8, 36.52] | [32.21, 41.48] | 34.58 ± 0.19 [30.77, 38.4] | [31.12, 38.04] | 1.69 / 1.36 / 0.823 |
| E[λ_dn 1486] | 33.99 ± 0.77; 0.78 | 34.02 [32.8, 36.52] | [32.21, 41.48] | 34.58 ± 0.19 [30.77, 38.4] | [31.12, 38.04] | 1.69 / 1.36 / 0.823 |
| E[λ_up−λ_dn 1486] | 0 ± 0; 0 | 0 [0, 0] | [0, 0] | 0 ± 0 [0, 0] | [0, 0] | 0 / 0 / 0 |
| E[(λ1486−32.49)+] | 1.742 ± 0.78; 0.78 | 1.777 [0.5632, 4.273] | [0.003314, 9.236] | 2.326 ± 0.19 [-1.498, 6.149] | [-1.143, 5.795] | 1.69 / 1.36 / 0.826 |
| E[(λ1493−31.50)+] | 1.679 ± 0.77; 0.77 | 1.714 [0.5251, 4.201] | [0.002485, 9.143] | 2.27 ± 0.18 [-1.46, 6.001] | [-1.068, 5.609] | 1.66 / 1.31 / 0.806 |

Thresholds ($/MWh, 0.9 quantile of the nested samples): 1486: 32.49, 1493: 31.50. E[lambda] in $/MWh, P unitless. Mean of E_w over replicates is the year-balanced mean (equal to the plain mean only for equal days per year).

## Shifted-log and logit intervals of the data sampling statistics

Plain mean Q0 with the two-level bootstrap sd B of each statistic: log interval floor 0 for E and the excess (lmpsens.transform.log_interval, sd of log Q = B / Q0), logit interval for P (lmpsens.transform.logit_interval); 5-95%, $/MWh or probability. Beside them the bootstrap 5-95% interval (the percentile interval, which needs no transform) and the linear Q0 -/+ 1.645 B.

| quantity | Q0 | B (bootstrap sd) | linear | shifted log / logit | bootstrap percentile |
|---|---|---|---|---|---|
| E[λ1486] | 33.99 | 1.25 | [31.93, 36.04] | [31.99, 36.1] | [32.8, 36.52] |
| E[λ1493] | 33.16 | 1.24 | [31.12, 35.19] | [31.19, 35.25] | [32.01, 35.67] |
| P(λ1486>32.49) | 0.1062 | 0.014 | [0.08323, 0.1292] | [0.08533, 0.1315] | [0.08433, 0.1306] |
| P(λ1493>31.50) | 0.1003 | 0.0128 | [0.07923, 0.1213] | [0.0811, 0.1234] | [0.08081, 0.1225] |
| P(shed) | 0.0005176 | 0.000578 | [-0.0004327, 0.001468] | [8.251e-05, 0.00324] | [3.5e-05, 0.0017] |
| E[(λ1486−32.49)+] | 1.742 | 1.25 | [-0.3121, 3.796] | [0.5357, 5.663] | [0.5632, 4.273] |
| E[(λ1493−31.50)+] | 1.679 | 1.23 | [-0.3519, 3.711] | [0.5011, 5.629] | [0.5251, 4.201] |

## Tail mean (data-sampling bar)

Excess E[(lambda - c)+] ($/MWh), P(lambda > c) and T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh) with c the threshold above (as grid_cases). Plain: equal weights over hours. Two-level bootstrap: mean, sd and 5-95% interval of the B replicates (T computed per replicate from that replicate's excess and P); predictive: sd and interval of a single future year. Replicates with P = 0 have T undefined and are dropped from the T statistics (counts in the last row per bus).

| bus | statistic | plain | bootstrap mean | bootstrap sd | bootstrap [5%, 95%] | predictive sd [5%, 95%] |
|---|---|---|---|---|---|---|
| 1486 | E[(lambda-c)+] | 1.742 | 1.777 | 1.25 | [0.5632, 4.273] | 4.94 [0.003314, 9.236] |
| 1486 | P(lambda>c) | 0.1062 | 0.1062 | 0.014 | [0.08433, 0.1306] | 0.0595 [0.02819, 0.223] |
| 1486 | T | 48.88 | 49.35 | 11.8 | [37.88, 72.55] | 52.9 [32.55, 132.3] |
| 1486 | T undefined (P = 0) | | 0 of 2000 | | | 0 |
| 1493 | E[(lambda-c)+] | 1.679 | 1.714 | 1.23 | [0.5251, 4.201] | 4.9 [0.002485, 9.143] |
| 1493 | P(lambda>c) | 0.1003 | 0.1005 | 0.0128 | [0.08081, 0.1225] | 0.0541 [0.02351, 0.2011] |
| 1493 | T | 48.25 | 48.53 | 11.8 | [36.92, 71.63] | 39.6 [31.55, 118.9] |
| 1493 | T undefined (P = 0) | | 0 of 2000 | | | 0 |

## Tail check of the summed error (no OPF)

Total = sum of the case-scaled zone errors (MW, raw ISO forecast). Data: the 7728 bootstrap hours; model: skew-t base model at theta0, 1000000 draws, seed 20262200. Nested samples regenerated from seed 20261900 (100000 draws; shed flags from results/ny_nested/nested_all_T_corr3/samples.parquet).

| total error (MW) | data | model |
|---|---|---|
| mean | 371.8 | 399.3 |
| sd | 1084 | 1036 |
| skew | -0.4414 | -0.2511 |
| p99 | 2701 | 2716 |
| p999 | 3786 | 3567 |

Shedding onset (total, MW):

| source | shed | min total of shed | max total of non-shed | non-shed at or above the min |
|---|---|---|---|---|
| bootstrap hours | 4 | 3773 | 4214 | 7 |
| nested samples | 73 | 846 | 4268 | 33611 |

Exceedance P(total > t); data se clustered by year (day), model se binomial:

| t (MW) | data P ± se year (day) | model P ± se |
|---|---|---|
| 1666 | 0.1 ± 0.01 (0.0062) | 0.1017 ± 0.0003 |
| 1916 | 0.06535 ± 0.0079 (0.0051) | 0.06289 ± 0.00024 |
| 2166 | 0.04011 ± 0.0057 (0.004) | 0.03709 ± 0.00019 |
| 2416 | 0.0229 ± 0.0037 (0.0029) | 0.0209 ± 0.00014 |
| 2666 | 0.01087 ± 0.0022 (0.002) | 0.01134 ± 0.00011 |
| 2917 | 0.006599 ± 0.0017 (0.0016) | 0.005873 ± 7.6e-05 |
| 3167 | 0.003623 ± 0.0012 (0.0012) | 0.003 ± 5.5e-05 |
| 3417 | 0.002847 ± 0.00096 (0.001) | 0.001505 ± 3.9e-05 |
| 3667 | 0.00207 ± 0.00079 (0.00078) | 0.000752 ± 2.7e-05 |
| 3917 | 0.000647 ± 0.00042 (0.00034) | 0.0004 ± 2e-05 |
| 4167 | 0.0005176 ± 0.0004 (0.00032) | 0.000199 ± 1.4e-05 |
| 4417 | 0 ± 0 (0) | 0.0001 ± 1e-05 |

Zone composition: mean zone error (MW) of shed rows minus that of the 20 non-shed rows nearest in total to each shed row (a zone-specific cause shows as a large difference at matched total):

| zone | bootstrap hours | nested samples |
|---|---|---|
| CAPITL | -54 | -53 |
| CENTRL | -114 | -82 |
| DUNWOD | 33 | 44 |
| GENESE | -70 | -56 |
| HUDVL | -16 | -1 |
| LONGIL | 184 | 258 |
| MHKVL | 44 | -44 |
| MILLWD | 25 | 4 |
| NORTH | 6 | -8 |
| NYC | 262 | 216 |
| WEST | 14 | -62 |
| mean abs total gap | 371 | 232 |

P(shed | total bin) in the nested samples: 2720-2999 MW: 0.002, 2999-3621 MW: 0.0325, 3621-5311 MW: 0.57.

## Downstate (NYC + LONGIL) tail check (no OPF)

D = NYC + LONGIL case-scaled error (MW); same data, model draws and regenerated nested samples as above.

| D (MW) | data | model |
|---|---|---|
| mean | -87.93 | -75.76 |
| sd | 712.3 | 670 |
| skew | -0.5527 | -0.3157 |
| p99 | 1537 | 1418 |
| p999 | 1968 | 2004 |
| sd NYC | 439.3 | 417.5 |
| sd LONGIL | 331.7 | 318.4 |

Exceedance P(D > t); data se by year (day), model se binomial:

| t (MW) | data | model |
|---|---|---|
| 736 | 0.1 ± 0.0084 (0.0062) | 0.1006 ± 0.0003 |
| 902 | 0.0647 ± 0.0069 (0.0051) | 0.06121 ± 0.00024 |
| 1068 | 0.04244 ± 0.0056 (0.0042) | 0.03554 ± 0.00019 |
| 1235 | 0.02497 ± 0.0042 (0.0032) | 0.01981 ± 0.00014 |
| 1401 | 0.01462 ± 0.003 (0.0024) | 0.01064 ± 0.0001 |
| 1567 | 0.009058 ± 0.002 (0.0019) | 0.005652 ± 7.5e-05 |
| 1734 | 0.00427 ± 0.0012 (0.0012) | 0.002899 ± 5.4e-05 |
| 1900 | 0.00207 ± 0.00067 (0.00071) | 0.001537 ± 3.9e-05 |
| 2066 | 0.000647 ± 0.00042 (0.00043) | 0.000767 ± 2.8e-05 |
| 2233 | 0.0002588 ± 0.00026 (0.00026) | 0.000416 ± 2e-05 |
| 2399 | 0 ± 0 (0) | 0.000217 ± 1.5e-05 |
| 2565 | 0 ± 0 (0) | 0.0001 ± 1e-05 |

Dependence:

| quantity | data | model |
|---|---|---|
| corr(NYC, LONGIL) | 0.701 | 0.6516 |
| corr(D, rest-of-NY sum) | 0.5363 | 0.5893 |
| mean D/total, total > own p99 | 0.4958 | 0.4982 |
| se of D/total (naive) | 0.011 | 0.00089 |

Shed onset in D (MW) and best single-threshold misclassifications, total vs D:

| source | shed | min D shed | max D non-shed | non-shed >= min | errors using D | errors using total |
|---|---|---|---|---|---|---|
| bootstrap hours | 4 | 2061 | 2218 | 2 | 2 | 3 |
| nested samples | 73 | -639 | 2338 | 81439 | 28 | 38 |

P(shed | D bin) in nested samples: 1427-1612 MW: 0, 1612-2017 MW: 0.02, 2017-3322 MW: 0.62.

Lowest-total shed nested sample (index 14771): total 846 MW, D -639 MW, shed 9.2 MW. Zone errors (MW):

| CAPITL | CENTRL | DUNWOD | GENESE | HUDVL | LONGIL | MHKVL | MILLWD | NORTH | NYC | WEST |
|---|---|---|---|---|---|---|---|---|---|---|
| 20 | 234 | -54 | 452 | 53 | -90 | 198 | -16 | 26 | -548 | 572 |
