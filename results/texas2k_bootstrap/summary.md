# Direct-sampling error model, texas2k (raw ISO forecast errors, actual - forecast)

Data: 827 summer (Jun-Aug) days x hours 16-19 = 3308 hours, season-years 2017-2025 (9 years, 91-92 days each), complete days only, hours pooled raw. Zone error scaled by L_z / mean actual load of the zone's season-year cell (the parametric convention). Bus draw: Gaussian base-model covariance (nug 0.5) conditioned on the zone sums; seed 20262100. Bootstrap: B = 2000 replicates, seeds 20262101 (two-level), 20262102 (predictive). Costs: shed 5000 $/MWh, spill 30 $/MWh. Solver: MonitoredOPF (seed 20263100 pilot).

Prices: every statistic uses the capped price min(lmp, VOLL = 5000 $/MWh) (lmpsens.dcopf.capped_lmp, grid_cases.capped_statistics); samples.parquet holds the raw solver LMP. Parametric reference: results/texas2k_nested/mixbus_T_B2000_ml (capped). Recomputed from the saved samples on 2026-12-11 (--recap, 0 new solves; the solve counts and times below are of the original run).

OPF solves: 3308 (bootstrap, one per historical hour) vs 100000 (parametric theta0 samples, results/texas2k_nested/mixbus_T_B2000_ml). LP solves of the bootstrap: 3317 (49 s, 14.81 ms per hour; data 0.4 s, spreading 0.2 s); reweighting is free. Sample shed > 0 in 63 hours, spill > 0 in 3302.

What the intervals mean. The parametric B uses the tracking Deltas: how far next period's parameters move from the ones fitted now (delta method on the theta0 samples). The two-level bootstrap is the sampling uncertainty of the 9-year pooled mean (year weights, then day weights within year). They answer different questions, so their widths are not expected to agree. The predictive column draws one year uniformly and Dirichlet day weights within it: the spread of a single future year's mean, if years are exchangeable.

Plain mean: equal weights over hours; se clustered by year (headline: years are the top bootstrap level; the sd of the Y year means over sqrt(Y)) and by day (sd of the D day means over sqrt(D)). Bootstrap: mean and 5-95% interval of E_w. Parametric: Q0 (equal-weight mean of the nested run, se in brackets) and Q0 -/+ 1.645 B. B = sqrt(B2_bias + B2_spread + B2_rho), B2 clipped at 0: the nug, tail and skew rows are left out by choice. B+ = sqrt(rho B2 + max(0, signed sum of the bias, spread, tail and skew B2 plus the cross terms of the correlated pairs; clipped after the sum) + the larger of the nug_up / nug_dn B2) (tail and skew present in this nested run).

| quantity | plain mean ± se (year; day) | bootstrap mean [5%, 95%] | predictive [5%, 95%] | parametric Q0 ± se [B interval] | [B+ interval] | B_bias / B_spread / B_rho |
|---|---|---|---|---|---|---|
| E[λ7293] | 291.3 ± 22; 21 | 292 [247, 348.9] | [201.7, 484.2] | 283.8 ± 2 [57.33, 510.3] | [-230.1, 797.7] | 120 / 66.4 / 14.3 |
| E[λ7049] | 99.85 ± 19; 16 | 100.3 [66.59, 147.6] | [36.2, 254.2] | 95.78 ± 1.5 [-69.43, 261] | [-270.9, 462.4] | 87.2 / 48.7 / 10.8 |
| P(λ7293>235.42) | 0.1415 ± 0.013; 0.0074 | 0.142 [0.118, 0.1659] | [0.07068, 0.2113] | 0.09982 ± 0.00095 [0.01514, 0.1845] | [-0.2667, 0.4664] | 0.0444 / 0.0259 / 0.00226 |
| P(λ7049>38.53) | 0.08495 ± 0.0094; 0.0082 | 0.08479 [0.06282, 0.1082] | [0.02896, 0.1491] | 0.09994 ± 0.00095 [-0.07624, 0.2761] | [-0.283, 0.4829] | 0.0983 / 0.042 / 0.00717 |
| P(shed) | 0.01904 ± 0.0047; 0.0043 | 0.01919 [0.009874, 0.03088] | [0.0009766, 0.06026] | 0.01815 ± 0.00042 [-0.02783, 0.06413] | [-0.08566, 0.122] | 0.0243 / 0.0136 / 0.00288 |
| E[λ_up 7293] | 291.3 ± 22; 21 | 292 [247, 348.9] | [201.7, 484.2] | 283.8 ± 2 [57.33, 510.3] | [-230.1, 797.7] | 120 / 66.4 / 14.3 |
| E[λ_dn 7293] | 291.3 ± 22; 21 | 292 [247, 348.9] | [201.7, 484.2] | 283.8 ± 2 [57.33, 510.3] | [-230.1, 797.7] | 120 / 66.4 / 14.3 |
| E[λ_up−λ_dn 7293] | 5.474e-06 ± 1.7e-06; 1.5e-06 | 5.522e-06 [2.472e-06, 1.021e-05] | [9.906e-08, 1.94e-05] | 0 ± 0 [0, 0] | [0, 0] | 0 / 0 / 0 |
| E[(λ7293−235.42)+] | 92.52 ± 22; 21 | 93.21 [48.44, 150] | [6.098, 287.2] | 88.8 ± 2 [-134.3, 311.9] | [-408.6, 586.2] | 118 / 65.2 / 14.1 |
| E[(λ7049−38.53)+] | 65.39 ± 19; 16 | 65.87 [32.09, 113] | [2.081, 220.1] | 61.3 ± 1.5 [-102.3, 224.9] | [-303.9, 426.5] | 86.1 / 48.6 / 10.8 |

Thresholds ($/MWh, 0.9 quantile of the nested samples): 7293: 235.42, 7049: 38.53. E[lambda] in $/MWh, P unitless. Mean of E_w over replicates is the year-balanced mean (equal to the plain mean only for equal days per year).

## Shifted-log and logit intervals of the data sampling statistics

Plain mean Q0 with the two-level bootstrap sd B of each statistic: log interval floor 0 for E and the excess (lmpsens.transform.log_interval, sd of log Q = B / Q0), logit interval for P (lmpsens.transform.logit_interval); 5-95%, $/MWh or probability. Beside them the bootstrap 5-95% interval (the percentile interval, which needs no transform) and the linear Q0 -/+ 1.645 B.

| quantity | Q0 | B (bootstrap sd) | linear | shifted log / logit | bootstrap percentile |
|---|---|---|---|---|---|
| E[λ7293] | 291.3 | 33.4 | [236.4, 346.2] | [241.3, 351.7] | [247, 348.9] |
| E[λ7049] | 99.85 | 26.3 | [56.56, 143.1] | [64.73, 154] | [66.59, 147.6] |
| P(λ7293>235.42) | 0.1415 | 0.0147 | [0.1173, 0.1657] | [0.119, 0.1674] | [0.118, 0.1659] |
| P(λ7049>38.53) | 0.08495 | 0.0138 | [0.06225, 0.1076] | [0.06483, 0.1106] | [0.06282, 0.1082] |
| P(shed) | 0.01904 | 0.00695 | [0.00761, 0.03048] | [0.01042, 0.03456] | [0.009874, 0.03088] |
| E[(λ7293−235.42)+] | 92.52 | 33.2 | [37.85, 147.2] | [51.24, 167] | [48.44, 150] |
| E[(λ7049−38.53)+] | 65.39 | 26.3 | [22.13, 108.6] | [33.75, 126.7] | [32.09, 113] |

## Tail mean (data-sampling bar)

Excess E[(lambda - c)+] ($/MWh), P(lambda > c) and T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh) with c the threshold above (as grid_cases). Plain: equal weights over hours. Two-level bootstrap: mean, sd and 5-95% interval of the B replicates (T computed per replicate from that replicate's excess and P); predictive: sd and interval of a single future year. Replicates with P = 0 have T undefined and are dropped from the T statistics (counts in the last row per bus).

| bus | statistic | plain | bootstrap mean | bootstrap sd | bootstrap [5%, 95%] | predictive sd [5%, 95%] |
|---|---|---|---|---|---|---|
| 7293 | E[(lambda-c)+] | 92.52 | 93.21 | 33.2 | [48.44, 150] | 91.1 [6.098, 287.2] |
| 7293 | P(lambda>c) | 0.1415 | 0.142 | 0.0147 | [0.118, 0.1659] | 0.0426 [0.07068, 0.2113] |
| 7293 | T | 889.4 | 891.4 | 220 | [585.8, 1279] | 634 [290.6, 2308] |
| 7293 | T undefined (P = 0) | | 0 of 2000 | | | 0 |
| 7049 | E[(lambda-c)+] | 65.39 | 65.87 | 26.3 | [32.09, 113] | 73 [2.081, 220.1] |
| 7049 | P(lambda>c) | 0.08495 | 0.08479 | 0.0138 | [0.06282, 0.1082] | 0.0365 [0.02896, 0.1491] |
| 7049 | T | 808.3 | 805.1 | 238 | [475.6, 1233] | 578 [93.31, 1876] |
| 7049 | T undefined (P = 0) | | 0 of 2000 | | | 0 |

## Tail check and shed decomposition (no OPF), bus 7293

Same steps as the NY tail check, no new solves: shed flags and prices from samples.parquet here (3308 hours) and results/texas2k_nested/nested_all_T2 (100000 theta0 samples, zone errors regenerated from seed 20261950, skew-t base model). Model tail draws: 1000000 at seed 20262200. c = 234.97 $/MWh. Bootstrap: two-level, B = 2000, seed 20262101; logistic subsample seed 0. Z = 8 zones; errors in MW, raw ISO forecast, case-scaled.

### 1. Shed direction

Logistic fit of shed on zone errors in the nested samples (1484 shed of 100000). Weights per MW, divided by the largest |weight|:

| zone | COAST | EAST | FWEST | NCENT | NORTH | SCENT | SOUTH | WEST |
|---|---|---|---|---|---|---|---|---|
| w | 0.82 | 0.86 | 0.85 | 0.92 | 0.99 | 1.00 | 0.80 | 0.97 |

Fewest misclassified rows of a single-threshold rule on the score:

| score | nested (n=100000, shed 1484) | data (n=3308, shed 63) |
|---|---|---|
| total | 147 | 3 |
| best single zone (NCENT) | 1339 | 62 |
| w | 92 | 5 |

### 2. Exceedance along the total and along w

Exceedance P(total > t), MW; data se by year (day), model se binomial:

| t | data | model |
|---|---|---|
| 1764 | 0.1001 ± 0.014 (0.0092) | 0.1172 ± 0.00032 |
| 2397 | 0.05865 ± 0.0083 (0.0072) | 0.06912 ± 0.00025 |
| 3031 | 0.03748 ± 0.0068 (0.0059) | 0.03785 ± 0.00019 |
| 3664 | 0.02237 ± 0.0052 (0.0047) | 0.01909 ± 0.00014 |
| 4298 | 0.01239 ± 0.0041 (0.0035) | 0.009067 ± 9.5e-05 |
| 4931 | 0.007557 ± 0.0032 (0.0025) | 0.004025 ± 6.3e-05 |
| 5565 | 0.002721 ± 0.0014 (0.0015) | 0.001734 ± 4.2e-05 |
| 6199 | 0.0009069 ± 0.00091 (0.00091) | 0.000715 ± 2.7e-05 |
| 6832 | 0.0009069 ± 0.00091 (0.00091) | 0.000278 ± 1.7e-05 |
| 7466 | 0.0006046 ± 0.0006 (0.0006) | 0.0001 ± 1e-05 |

Exceedance P(w > t), w-score (logit units per MW x MW); data se by year (day), model se binomial:

| t | data | model |
|---|---|---|
| 33.32 | 0.1001 ± 0.013 (0.0091) | 0.1138 ± 0.00032 |
| 45.77 | 0.05865 ± 0.0084 (0.0071) | 0.06679 ± 0.00025 |
| 58.22 | 0.03718 ± 0.0064 (0.0059) | 0.03644 ± 0.00019 |
| 70.67 | 0.02086 ± 0.0052 (0.0044) | 0.01842 ± 0.00013 |
| 83.11 | 0.0127 ± 0.0043 (0.0035) | 0.008719 ± 9.3e-05 |
| 95.56 | 0.007255 ± 0.003 (0.0024) | 0.003913 ± 6.2e-05 |
| 108 | 0.003023 ± 0.0014 (0.0015) | 0.00167 ± 4.1e-05 |
| 120.5 | 0.0009069 ± 0.00091 (0.00091) | 0.000696 ± 2.6e-05 |
| 132.9 | 0.0006046 ± 0.0006 (0.0006) | 0.000273 ± 1.7e-05 |
| 145.3 | 0 ± 0 (0) | 0.0001 ± 1e-05 |

Moments (data | model):

| quantity | data | model |
|---|---|---|
| total mean | -1121 | -1086 |
| total sd | 2734 | 2554 |
| total skew | -0.9773 | -0.55 |
| total p99 | 4676 | 4216 |
| total p999 | 5993 | 5972 |
| w (per MW score) mean | -23.97 | -23.31 |
| w (per MW score) sd | 53.65 | 50.01 |
| w (per MW score) skew | -0.9714 | -0.536 |
| w (per MW score) p99 | 90.76 | 80.87 |
| w (per MW score) p999 | 113.2 | 115.7 |

Zone sd (MW) and correlations among the 5 zones of largest |w| (data | model):

| zone | w | sd data | sd model |
|---|---|---|---|
| SCENT | 1.00 | 782 | 738 |
| NORTH | 0.99 | 261 | 159 |
| WEST | 0.97 | 153 | 120 |
| NCENT | 0.92 | 1586 | 1423 |
| EAST | 0.86 | 241 | 183 |

| pair | data | model |
|---|---|---|
| SCENT-NORTH | 0.042 | 0.034 |
| SCENT-WEST | 0.177 | 0.254 |
| SCENT-NCENT | 0.189 | 0.197 |
| SCENT-EAST | 0.205 | 0.149 |
| NORTH-WEST | 0.225 | 0.090 |
| NORTH-NCENT | 0.256 | 0.290 |
| NORTH-EAST | 0.076 | 0.104 |
| WEST-NCENT | 0.224 | 0.241 |
| WEST-EAST | 0.110 | 0.076 |
| NCENT-EAST | 0.273 | 0.398 |

### 3. Decomposition of T(lambda_7293 > c) into shed and non-shed hours

Shed share = share of P(lambda>c) (or of E[(lambda-c)+]) from hours with shed > 0. T_nonshed = c + E_nonshed/P_nonshed with the shed hours' contributions set to zero (they stay in the denominator of the average). Model se by 10 blocks of the nested samples; data: plain value, bootstrap mean ± sd.

| quantity | model | data plain | data bootstrap mean ± sd |
|---|---|---|---|
| P(lambda>c) | 0.09937 ± 0.0009176 | 0.1442 | 0.1447 ± 0.01466 |
| E[(lambda-c)+] | 111.6 ± 2.178 | 132.5 | 133.4 ± 47.48 |
| T | 1358 ± 19.83 | 1154 | 1156 ± 307.4 |
| P(shed) | 0.01484 ± 0.0002482 | 0.01904 | 0.01919 ± 0.006949 |
| shed share of P(lambda>c) | 0.1493 ± 0.002348 | 0.1321 | 0.1325 ± 0.04543 |
| shed share of excess | 0.9781 ± 0.002096 | 0.9856 | 0.9842 ± 0.005813 |
| P(lambda>c), shed removed | 0.08453 ± 0.000851 | 0.1252 | 0.1255 ± 0.01428 |
| E excess, shed removed | 2.445 ± 0.2269 | 1.912 | 1.916 ± 0.5296 |
| T, shed removed | 263.9 ± 2.57 | 250.2 | 250.3 ± 4.471 |
| T given shed hours only | 7588 ± 65.44 | 7090 | 7107 ± 492.4 |

Shed hours in the data record: observed 63 of 3308 (22 days); expected under the model P(shed) = 0.01484 ± 0.00038: 49.1 ± 1.3. Data P(shed) = 0.01904 ± 0.0047 (year), 0.0043 (day).

## Plain-sampling check with the summer 16-19 zone correlation (texas2k, bus 7293, c = 235.42 $/MWh)

experiments/texas_corr_check.py: theta0 plain sampling, 20000 solves per arm, seed 20262300, skew-t base model, nug 0.5; arms differ only in the zone correlation fit (results/texas2k_buscorr_frac pooled vs results/texas2k_buscorr_frac_s1619, matern52_sharez_nug, ell 367.4 vs 201.1 km). se by 10 blocks. Raw ISO forecast errors, MW; prices $/MWh. The free-nug s1619 fit puts nug at 0 (chi2 101.8/22; at nug 0.5, 102.1/22), the fixed nug 0.5 stays a choice. The pairz arm (free per-pair B) was not run: B is not PSD (min eigenvalue -10.4; NORTH|SOUTH B = -10.9, FWEST|SOUTH 2.01, COAST|SOUTH 1.22).

| quantity | pooled C (same seed) | s1619 C | nested pooled (100000) | data |
|---|---|---|---|---|
| P(lambda>c) | 0.1019 ± 0.00089 | 0.0983 ± 0.0025 | 0.100 | 0.141 ± 0.012 |
| P(shed) | 0.02315 ± 0.0011 | 0.01525 ± 0.001 | 0.0216 | 0.019 ± 0.007 |
| P(lambda>c), shed removed | 0.0788 ± 0.00092 | 0.08305 ± 0.0021 | 0.078 | 0.122 ± 0.014 |
| T | 1904 ± 71 | 1399 ± 73 | 1839 | 1147 ± 303 |
| T, shed removed | 265.8 ± 4.5 | 264.5 ± 4.8 | 272 | 253 ± 6 |
