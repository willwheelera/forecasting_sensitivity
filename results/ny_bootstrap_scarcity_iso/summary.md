# Direct-sampling error model, ny (raw ISO forecast errors, actual - forecast)

Data: 1932 summer (Jun-Aug) days x hours 16-19 = 7728 hours, season-years 2005-2025 (21 years, 92-92 days each), complete days only, hours pooled raw. Zone error scaled by L_z / mean actual load of the zone's season-year cell (the parametric convention). Bus draw: Gaussian base-model covariance (nug 0.12) conditioned on the zone sums; seed 20262100. Bootstrap: B = 2000 replicates, seeds 20262101 (two-level), 20262102 (predictive). Costs: shed 2000 $/MWh, spill 30 $/MWh. Solver: MonitoredOPF (seed 20263100 pilot).

Prices: every statistic uses the capped price min(lmp, VOLL = 2000 $/MWh) (lmpsens.dcopf.capped_lmp, grid_cases.capped_statistics); samples.parquet holds the raw solver LMP. Parametric reference: results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso (capped). 

OPF solves: 7728 (bootstrap, one per historical hour) vs 100000 (parametric theta0 samples, results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso). LP solves of the bootstrap: 7745 (42 s, 5.42 ms per hour; data 0.9 s, spreading 0.6 s); reweighting is free. Sample shed > 0 in 1 hours, spill > 0 in 38.

What the intervals mean. The parametric B uses the tracking Deltas: how far next period's parameters move from the ones fitted now (delta method on the theta0 samples). The two-level bootstrap is the sampling uncertainty of the 21-year pooled mean (year weights, then day weights within year). They answer different questions, so their widths are not expected to agree. The predictive column draws one year uniformly and Dirichlet day weights within it: the spread of a single future year's mean, if years are exchangeable.

Plain mean: equal weights over hours; se clustered by year (headline: years are the top bootstrap level; the sd of the Y year means over sqrt(Y)) and by day (sd of the D day means over sqrt(D)). Bootstrap: mean and 5-95% interval of E_w. Parametric: Q0 (equal-weight mean of the nested run, se in brackets) and Q0 -/+ 1.645 B. B = sqrt(B2_bias + B2_spread + B2_rho), B2 clipped at 0: the nug, tail and skew rows are left out by choice. B+ = sqrt(rho B2 + max(0, signed sum of the bias, spread, tail and skew B2 plus the cross terms of the correlated pairs; clipped after the sum) + the larger of the nug_up / nug_dn B2) (tail and skew present in this nested run).

| quantity | plain mean ± se (year; day) | bootstrap mean [5%, 95%] | predictive [5%, 95%] | parametric Q0 ± se [B interval] | [B+ interval] | B_bias / B_spread / B_rho |
|---|---|---|---|---|---|---|
| E[λ1486] | 58.91 ± 3.8; 2.7 | 58.99 [51.46, 67.86] | [35.32, 98.48] | 58.28 ± 0.41 [25.53, 91.03] | [25.47, 91.09] | 16.8 / 9.65 / 4.56 |
| E[λ1493] | 58.06 ± 3.8; 2.7 | 58.13 [50.66, 66.99] | [34.56, 97.54] | 57.45 ± 0.41 [24.77, 90.12] | [24.75, 90.14] | 16.8 / 9.6 / 4.53 |
| P(λ1486>32.52) | 0.1145 ± 0.0086; 0.0065 | 0.115 [0.09651, 0.1356] | [0.04614, 0.2034] | 0.09993 ± 0.00095 [0.01319, 0.1867] | [-0.04061, 0.2405] | 0.0435 / 0.0274 / 0.0117 |
| P(λ1493>31.50) | 0.1087 ± 0.0091; 0.0064 | 0.1092 [0.09026, 0.1303] | [0.0398, 0.2007] | 0.09877 ± 0.00094 [0.003548, 0.194] | [-0.05929, 0.2568] | 0.0495 / 0.0281 / 0.0105 |
| P(shed) | 0.0001294 ± 0.00013; 0.00013 | 0.0001304 [1.433e-06, 0.0005027] | [0, 0.000346] | 0.00054 ± 7.3e-05 [-0.0005914, 0.001671] | [-0.002688, 0.003768] | 0.000526 / 0.000438 / 6.66e-05 |
| E[λ_up 1486] | 58.91 ± 3.8; 2.7 | 58.99 [51.46, 67.86] | [35.32, 98.48] | 58.28 ± 0.41 [25.53, 91.03] | [25.47, 91.09] | 16.8 / 9.65 / 4.56 |
| E[λ_dn 1486] | 58.91 ± 3.8; 2.7 | 58.99 [51.46, 67.86] | [35.32, 98.48] | 58.28 ± 0.41 [25.53, 91.03] | [25.47, 91.09] | 16.8 / 9.65 / 4.56 |
| E[λ_up−λ_dn 1486] | 0 ± 0; 0 | 0 [0, 0] | [0, 0] | 0 ± 0 [0, 0] | [0, 0] | 0 / 0 / 0 |
| E[(λ1486−32.52)+] | 26.64 ± 3.8; 2.7 | 26.71 [19.18, 35.58] | [3.087, 66.2] | 26 ± 0.41 [-6.75, 58.75] | [-6.805, 58.8] | 16.8 / 9.65 / 4.56 |
| E[(λ1493−31.50)+] | 26.58 ± 3.8; 2.7 | 26.66 [19.17, 35.5] | [3.095, 66.11] | 25.96 ± 0.41 [-6.719, 58.63] | [-6.733, 58.65] | 16.8 / 9.61 / 4.53 |

Thresholds ($/MWh, 0.9 quantile of the nested samples): 1486: 32.52, 1493: 31.50. E[lambda] in $/MWh, P unitless. Mean of E_w over replicates is the year-balanced mean (equal to the plain mean only for equal days per year).

## Shifted-log and logit intervals of the data sampling statistics

Plain mean Q0 with the two-level bootstrap sd B of each statistic: log interval floor 0 for E and the excess (lmpsens.transform.log_interval, sd of log Q = B / Q0), logit interval for P (lmpsens.transform.logit_interval); 5-95%, $/MWh or probability. Beside them the bootstrap 5-95% interval (the percentile interval, which needs no transform) and the linear Q0 -/+ 1.645 B.

| quantity | Q0 | B (bootstrap sd) | linear | shifted log / logit | bootstrap percentile |
|---|---|---|---|---|---|
| E[λ1486] | 58.91 | 5.08 | [50.54, 67.27] | [51.11, 67.89] | [51.46, 67.86] |
| E[λ1493] | 58.06 | 5.06 | [49.73, 66.39] | [50.3, 67.02] | [50.66, 66.99] |
| P(λ1486>32.52) | 0.1145 | 0.0119 | [0.09492, 0.1341] | [0.09633, 0.1356] | [0.09651, 0.1356] |
| P(λ1493>31.50) | 0.1087 | 0.0123 | [0.08853, 0.1289] | [0.09011, 0.1306] | [0.09026, 0.1303] |
| P(shed) | 0.0001294 | 0.000208 | [-0.0002131, 0.0004719] | [9.169e-06, 0.001823] | [1.433e-06, 0.0005027] |
| E[(λ1486−32.52)+] | 26.64 | 5.08 | [18.27, 35] | [19.46, 36.46] | [19.18, 35.58] |
| E[(λ1493−31.50)+] | 26.58 | 5.06 | [18.25, 34.91] | [19.43, 36.36] | [19.17, 35.5] |

## Tail mean (data-sampling bar)

Excess E[(lambda - c)+] ($/MWh), P(lambda > c) and T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh) with c the threshold above (as grid_cases). Plain: equal weights over hours. Two-level bootstrap: mean, sd and 5-95% interval of the B replicates (T computed per replicate from that replicate's excess and P); predictive: sd and interval of a single future year. Replicates with P = 0 have T undefined and are dropped from the T statistics (counts in the last row per bus).

| bus | statistic | plain | bootstrap mean | bootstrap sd | bootstrap [5%, 95%] | predictive sd [5%, 95%] |
|---|---|---|---|---|---|---|
| 1486 | E[(lambda-c)+] | 26.64 | 26.71 | 5.08 | [19.18, 35.58] | 20.5 [3.087, 66.2] |
| 1486 | P(lambda>c) | 0.1145 | 0.115 | 0.0119 | [0.09651, 0.1356] | 0.0482 [0.04614, 0.2034] |
| 1486 | T | 265.1 | 264.1 | 31.5 | [213.2, 318.1] | 119 [77.52, 448.9] |
| 1486 | T undefined (P = 0) | | 0 of 2000 | | | 0 |
| 1493 | E[(lambda-c)+] | 26.58 | 26.66 | 5.06 | [19.17, 35.5] | 20.4 [3.095, 66.11] |
| 1493 | P(lambda>c) | 0.1087 | 0.1092 | 0.0123 | [0.09026, 0.1303] | 0.0498 [0.0398, 0.2007] |
| 1493 | T | 276 | 275 | 32.9 | [222.5, 332.3] | 128 [79.98, 490.8] |
| 1493 | T undefined (P = 0) | | 0 of 2000 | | | 0 |

## Tail check of the summed error (no OPF)

Total = sum of the case-scaled zone errors (MW, raw ISO forecast). Data: the 7728 bootstrap hours; model: skew-t base model at theta0, 1000000 draws, seed 20262200. Nested samples regenerated from seed 20261900 (100000 draws; shed flags from results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/samples.parquet).

| total error (MW) | data | model |
|---|---|---|
| mean | 371.8 | 399.1 |
| sd | 1084 | 1038 |
| skew | -0.4414 | -0.2495 |
| p99 | 2701 | 2739 |
| p999 | 3786 | 3637 |

Shedding onset (total, MW):

| source | shed | min total of shed | max total of non-shed | non-shed at or above the min |
|---|---|---|---|---|
| bootstrap hours | 1 | 4345 | 4214 | 0 |
| nested samples | 54 | 3084 | 4351 | 396 |

Exceedance P(total > t); data se clustered by year (day), model se binomial:

| t (MW) | data P ± se year (day) | model P ± se |
|---|---|---|
| 1666 | 0.1 ± 0.01 (0.0062) | 0.1017 ± 0.0003 |
| 1927 | 0.06444 ± 0.0078 (0.005) | 0.06189 ± 0.00024 |
| 2188 | 0.03804 ± 0.0054 (0.0039) | 0.03585 ± 0.00019 |
| 2449 | 0.02083 ± 0.0034 (0.0028) | 0.01993 ± 0.00014 |
| 2711 | 0.009834 ± 0.0021 (0.002) | 0.01069 ± 0.0001 |
| 2972 | 0.005694 ± 0.0016 (0.0015) | 0.005513 ± 7.4e-05 |
| 3233 | 0.003364 ± 0.0011 (0.0011) | 0.002811 ± 5.3e-05 |
| 3494 | 0.002847 ± 0.00096 (0.001) | 0.00142 ± 3.8e-05 |
| 3755 | 0.001553 ± 0.00064 (0.00061) | 0.000727 ± 2.7e-05 |
| 4016 | 0.0005176 ± 0.0004 (0.00032) | 0.000384 ± 2e-05 |
| 4278 | 0.0001294 ± 0.00013 (0.00013) | 0.000202 ± 1.4e-05 |
| 4539 | 0 ± 0 (0) | 0.0001 ± 1e-05 |

Zone composition: mean zone error (MW) of shed rows minus that of the 20 non-shed rows nearest in total to each shed row (a zone-specific cause shows as a large difference at matched total):

| zone | bootstrap hours | nested samples |
|---|---|---|
| CAPITL | 18 | -67 |
| CENTRL | 55 | -98 |
| DUNWOD | 36 | 67 |
| GENESE | 11 | -90 |
| HUDVL | 40 | 19 |
| LONGIL | 223 | 234 |
| MHKVL | 44 | -52 |
| MILLWD | 35 | 13 |
| NORTH | 4 | -11 |
| NYC | 58 | 291 |
| WEST | 30 | -65 |
| mean abs total gap | 556 | 257 |

P(shed | total bin) in the nested samples: 2746-3032 MW: 0, 3032-3689 MW: 0.0225, 3689-5715 MW: 0.45.

## Downstate (NYC + LONGIL) tail check (no OPF)

D = NYC + LONGIL case-scaled error (MW); same data, model draws and regenerated nested samples as above.

| D (MW) | data | model |
|---|---|---|
| mean | -87.93 | -75.82 |
| sd | 712.3 | 671.9 |
| skew | -0.5527 | -0.3026 |
| p99 | 1537 | 1440 |
| p999 | 1968 | 2071 |
| sd NYC | 439.3 | 418.9 |
| sd LONGIL | 331.7 | 319.3 |

Exceedance P(D > t); data se by year (day), model se binomial:

| t (MW) | data | model |
|---|---|---|
| 736 | 0.1 ± 0.0084 (0.0062) | 0.1006 ± 0.0003 |
| 916 | 0.06276 ± 0.0069 (0.005) | 0.05927 ± 0.00024 |
| 1096 | 0.03895 ± 0.0056 (0.004) | 0.03338 ± 0.00018 |
| 1276 | 0.02174 ± 0.0039 (0.003) | 0.01812 ± 0.00013 |
| 1456 | 0.01242 ± 0.0026 (0.0022) | 0.009488 ± 9.7e-05 |
| 1636 | 0.007505 ± 0.0017 (0.0017) | 0.004969 ± 7e-05 |
| 1815 | 0.002976 ± 0.00084 (0.00088) | 0.002529 ± 5e-05 |
| 1995 | 0.001035 ± 0.00048 (0.00052) | 0.001323 ± 3.6e-05 |
| 2175 | 0.0003882 ± 0.00039 (0.00039) | 0.000684 ± 2.6e-05 |
| 2355 | 0 ± 0 (0) | 0.000357 ± 1.9e-05 |
| 2535 | 0 ± 0 (0) | 0.000197 ± 1.4e-05 |
| 2715 | 0 ± 0 (0) | 0.0001 ± 1e-05 |

Dependence:

| quantity | data | model |
|---|---|---|
| corr(NYC, LONGIL) | 0.701 | 0.6507 |
| corr(D, rest-of-NY sum) | 0.5363 | 0.5893 |
| mean D/total, total > own p99 | 0.4958 | 0.5048 |
| se of D/total (naive) | 0.011 | 0.0009 |

Shed onset in D (MW) and best single-threshold misclassifications, total vs D:

| source | shed | min D shed | max D non-shed | non-shed >= min | errors using D | errors using total |
|---|---|---|---|---|---|---|
| bootstrap hours | 1 | 2149 | 2321 | 3 | 1 | 0 |
| nested samples | 54 | 1981 | 2468 | 95 | 16 | 32 |

P(shed | D bin) in nested samples: 1448-1649 MW: 0, 1649-2083 MW: 0.015, 2083-3638 MW: 0.48.

Lowest-total shed nested sample (index 13010): total 3084 MW, D 2510 MW, shed 203.2 MW. Zone errors (MW):

| CAPITL | CENTRL | DUNWOD | GENESE | HUDVL | LONGIL | MHKVL | MILLWD | NORTH | NYC | WEST |
|---|---|---|---|---|---|---|---|---|---|---|
| 99 | -58 | 332 | -105 | 381 | 1001 | 90 | 125 | -44 | 1510 | -247 |

## Step 2: standardised days, target bias and spread put back

Each historical day is standardised per zone by its own calendar month x season-year cell (hours 16-19 pooled): z = (e - mean) / sd, e the case-scaled zone error (MW, raw ISO forecast, same scaling as step 1), mean and sd (ddof 1) of that cell. Errors of outer draw k: e_k = sd0 (b0 + db_k) + sd0 exp(dls_k) z, with b0 = zone_cell b (zone-total sd units), sd0 = exp(zone_cell log_s) L_z (MW), and (db_k, dls_k) the parameter-error draws: db ~ N(0, Delta_b^2 C) and dls ~ N(0, Delta_s^2 ((1 - r) I + r 11^T)) over zones, the covariances of the parametric delta-method interval (Delta_b 0.2988, Delta_s 0.1793, r 0.07384, C the measured zone correlation). The mean is b sd0 at the theta0 sd and dls scales the deviation at fixed mean, as in the nested run. Draw 0 has no parameter error (db = dls = 0): the shape-only interval. Bus residuals as step 1 (seed 20262100, same for all draws); the bootstrap weights (seed 20262101, B = 2000) are the step-1 weights, common to all draws; parameter-error draws seed 20262110 (the nested run is a delta method and has no outer draws, so there are no nested seeds to reuse).

**Step 2 depends on fitted parameters**: the target b and log_s (zone_cell, summer x 16-19 cell fits) and the tracking Delta sizes and correlations of the parameter-error draws (results/ny_param_table). It is therefore no longer purely nonparametric: only the shape of the standardised errors, their cross-zone dependence at the zone-sum level, and the hour/day structure come from the data. The parameter-error draws move bias and spread only; rho and nug are not perturbed, so the parametric comparison column uses sqrt(B_bias^2 + B_spread^2).

Solves: 21 draws x 7728 hours = 162288 OPF solves (162290 LPs). Time per draw: mean 23 s (min 21, max 26); total 493 s. K = 20 perturbed draws.

Columns: step 1 = bootstrap mean [5%, 95%] of results above. shape-only = draw 0 (mean of E_w [5%, 95%], se year in brackets). across draws = mean over the K perturbed draws of the year-balanced mean, sd across draws in brackets (the parameter-error part), mean within-draw se (year); pooled [5%, 95%] over the K x B replicates. parametric = Q0 -/+ 1.645 sqrt(B_bias^2 + B_spread^2) (delta method, the draws' counterpart; Q0 with se).

| quantity | step 1 | shape-only (draw 0) | across draws: mean (sd), se year | pooled [5%, 95%] | parametric Q0 ± se [interval] |
|---|---|---|---|---|---|
| E[λ1486] | 58.99 [51.46, 67.86] | 55.58 [50.1, 62.35] (1.8) | 68.86 (35.6), 2 | [37.76, 154.9] | 58.28 ± 0.41 [26.4, 90.16] |
| E[λ1493] | 58.13 [50.66, 66.99] | 54.79 [49.32, 61.54] (1.8) | 67.9 (35.3), 2 | [36.94, 153.5] | 57.45 ± 0.41 [25.63, 89.26] |
| P(λ1486>32.52) | 0.115 [0.09651, 0.1356] | 0.0999 [0.0862, 0.1156] (0.0034) | 0.128 (0.0731), 0.0041 | [0.05267, 0.3031] | 0.09993 ± 0.00095 [0.01535, 0.1845] |
| P(λ1493>31.50) | 0.1092 [0.09026, 0.1303] | 0.1008 [0.08739, 0.1162] (0.0032) | 0.1259 (0.0773), 0.0036 | [0.04651, 0.3067] | 0.09877 ± 0.00094 [0.005134, 0.1924] |
| P(shed) | 0.0001304 [1.433e-06, 0.0005027] | 0.000128 [1.436e-06, 0.000493] (0.00013) | 0.0008358 (0.00182), 0.00025 | [0, 0.005336] | 0.00054 ± 7.3e-05 [-0.0005861, 0.001666] |
| E[λ_up 1486] | 58.99 [51.46, 67.86] | 55.58 [50.1, 62.35] (1.8) | 68.86 (35.6), 2 | [37.76, 154.9] | 58.28 ± 0.41 [26.4, 90.16] |
| E[λ_dn 1486] | 58.99 [51.46, 67.86] | 55.58 [50.1, 62.35] (1.8) | 68.86 (35.6), 2 | [37.76, 154.9] | 58.28 ± 0.41 [26.4, 90.16] |
| E[λ_up−λ_dn 1486] | 0 [0, 0] | 0 [0, 0] (0) | 0 (0), 0 | [0, 0] | 0 ± 0 [0, 0] |

Interval half-widths in sd form: parametric 1.645 sqrt(B_bias^2 + B_spread^2) vs 1.645 x (sd of the 20 draw means), $/MWh for lambda, unitless for P:

| quantity | parametric | step 2 across draws |
|---|---|---|
| E[λ1486] | 31.88 | 58.59 |
| E[λ1493] | 31.82 | 58.11 |
| P(λ1486>32.52) | 0.08458 | 0.1202 |
| P(λ1493>31.50) | 0.09364 | 0.1271 |
| P(shed) | 0.001126 | 0.002996 |
| E[λ_up 1486] | 31.88 | 58.59 |
| E[λ_dn 1486] | 31.88 | 58.59 |
| E[λ_up−λ_dn 1486] | 0 | 0 |

Parameter-error draws: sd over all zone x draw entries of db 0.308, of dls 0.194 (targets 0.299, 0.179); with K = 20 the sd across draws has relative se about 0.16.
