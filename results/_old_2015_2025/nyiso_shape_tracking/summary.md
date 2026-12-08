# Tracking the current skew-t shape (1/nu, g) of the NYISO day-ahead load-forecast error

Hourly errors (actual - forecast, MW) standardised per (series, season-year, 4-h block) by the cell's mean and sd, as nyiso_skew_years (11 zones; NYCA = sum of the zones' hourly errors, standardised the same way); 2015-2025, hours with every zone present; days with < 20 hours missing. Reference theta_0: the SkewT maximum-likelihood fit of the series on all hours (zones: fits_families.parquet; NYCA fitted here, nu = 7.79, g = +0.0213). Daily observation y_d = p_0 + mean over the day's hours of the influence N H^-1 s_h(theta_0) (p = 1/nu or g; mu and sigma projected out): a weighted mean of y over a set of days is the one-step Newton update of the SkewT fit on those hours. Parameters are dimensionless, at fixed mean and sd. Lag 2 (data through t-2), test years 2018-2025, rolling origin, year bootstrap (1000 replicates, seeds [20261221, param 0/1, noise method 0-3]), as nyiso_bias_tracking.

Targets: (ii) the parameter of days t..t+29 (E of the 30-day mean of y; the one-step 30-day fit), the primary one, and (i) the parameter of day t. Delta^2 = MSE - noise + 2 Cov(estimate, target noise). Noise: autocovariance of y about its centred 61-day mean at lags <= 14, corrected for the centring (local_gamma). The slow part is removed locally instead of by the bias study's quadratic over lags 15-90: the daily noise variance is 100-300 times the slow variance, and 61 days is the shortest window that covers the 14-day noise memory on both sides (L >= 57), so the least slow variation is counted as noise. The robustness table gives the other choices; target (i) depends on them much more than (ii).

## One-step observation against refits

p_0 + mean of y over a calendar year (one-step from the all-years fit) against that year's maximum-likelihood refit (skew_years.parquet), 11 zones x 11 years.

| parameter | rms (one-step - refit) | rms se of refit | corr(one-step, refit) | sd of refits | mean (one-step - refit) |
|---|---|---|---|---|---|
| 1/nu | 0.0084 | 0.0326 | 0.993 | 0.0603 | +0.0040 |
| g | 0.0031 | 0.0141 | 0.994 | 0.0272 | -0.0000 |

## Noise of the daily observation

From the locally centred y (window 61 days, test years): noise variance gamma(0), autocorrelations, tau_int = 1 + 2 sum_(k<=14) r_k, noise variance of the 30-day target, and the excess kurtosis of y (median over zones). Zones: mean over the 11.

| parameter | series | gamma(0) | r_1 | r_2 | r_7 | tau_int | 30-day noise var | kurtosis of y |
|---|---|---|---|---|---|---|---|---|
| 1/nu | zones | 0.2377 | 0.211 | 0.018 | -0.001 | 1.52 | 0.01176 | 639 |
| 1/nu | NYCA | 0.2608 | 0.201 | -0.007 | -0.040 | 1.20 | 0.01076 | 319 |
| g | zones | 0.0489 | 0.276 | 0.028 | -0.007 | 1.59 | 0.00258 | 37 |
| g | NYCA | 0.0497 | 0.281 | -0.021 | 0.010 | 1.65 | 0.00265 | 33 |

## Delta for 1/nu

Delta ± se (1/nu units); best (ii) per column in bold. 'vs long-run': Delta^2 minus the long-run estimator's Delta^2 (zones; negative = better than the long-run value), paired over the same bootstrap replicates. rbar: between-zone correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2 over the 11 zones; se: half the 16-84% range of the bootstrap, the ratio being heavy-tailed). MSE, noise, cov: zones pooled. all-years is the fit on all 11 years (uses the future): its Delta is the sd of the 30-day parameter about the all-years value, the parameter's own spread on this time scale.

| estimator | (ii) zones | (ii) NYCA | (ii) Delta^2 vs long-run | (ii) rbar | (i) zones | (i) NYCA | (i) Delta^2 vs long-run | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| all-years | 0.0444 ± 0.0097 | 0.0142 ± 0.0193 | -0.00028 ± 0.00007 | 0.23 ± 0.21 | 0.0521 ± 0.0107 | 0.0938 ± 0.0537 | -0.00026 ± 0.00007 | 0.01374 | 0.01176 | 0.000000 |
| long-run | 0.0475 ± 0.0090 | **0.0193 ± 0.0205** | +0.00000 ± 0.00000 | 0.21 ± 0.17 | 0.0546 ± 0.0103 | 0.0947 ± 0.0533 | +0.00000 ± 0.00000 | 0.01401 | 0.01176 | 0.000002 |
| curve | 0.0548 ± 0.0092 | 0.0267 ± 0.0225 | +0.00075 ± 0.00045 | 0.28 ± 0.18 | 0.0617 ± 0.0076 | 0.0969 ± 0.0506 | +0.00083 ± 0.00051 | 0.01477 | 0.01176 | 0.000000 |
| season last yr | 0.0813 ± 0.0069 | 0.0538 ± 0.0187 | +0.00435 ± 0.00119 | 0.27 ± 0.11 | 0.0888 ± 0.0074 | 0.1073 ± 0.0457 | +0.00491 ± 0.00149 | 0.01837 | 0.01176 | 0.000000 |
| trail 90 | 0.0733 ± 0.0061 | 0.0562 ± 0.0193 | +0.00312 ± 0.00087 | 0.11 ± 0.05 | 0.0733 ± 0.0056 | 0.1082 ± 0.0455 | +0.00240 ± 0.00094 | 0.01709 | 0.01176 | 0.000042 |
| trail 180 | 0.0606 ± 0.0059 | 0.0419 ± 0.0235 | +0.00142 ± 0.00067 | 0.26 ± 0.08 | 0.0647 ± 0.0069 | 0.1015 ± 0.0524 | +0.00121 ± 0.00072 | 0.01541 | 0.01176 | 0.000021 |
| trail 365 | 0.0481 ± 0.0063 | 0.0228 ± 0.0220 | +0.00006 ± 0.00030 | 0.20 ± 0.18 | 0.0549 ± 0.0073 | 0.0960 ± 0.0520 | +0.00004 ± 0.00034 | 0.01407 | 0.01176 | 0.000010 |
| ewma 30 | 0.0675 ± 0.0049 | 0.0556 ± 0.0156 | +0.00230 ± 0.00078 | 0.10 ± 0.05 | 0.0717 ± 0.0062 | 0.1105 ± 0.0449 | +0.00216 ± 0.00096 | 0.01624 | 0.01176 | 0.000078 |
| ewma 60 | 0.0552 ± 0.0056 | 0.0383 ± 0.0214 | +0.00079 ± 0.00055 | 0.14 ± 0.09 | 0.0594 ± 0.0067 | 0.1012 ± 0.0520 | +0.00056 ± 0.00064 | 0.01477 | 0.01176 | 0.000041 |
| ewma 90 | 0.0508 ± 0.0061 | 0.0312 ± 0.0214 | +0.00033 ± 0.00043 | 0.17 ± 0.12 | 0.0556 ± 0.0072 | 0.0982 ± 0.0529 | +0.00012 ± 0.00049 | 0.01431 | 0.01176 | 0.000028 |
| ewma 180 | 0.0471 ± 0.0074 | 0.0236 ± 0.0211 | -0.00003 ± 0.00025 | 0.22 ± 0.17 | 0.0530 ± 0.0084 | 0.0957 ± 0.0532 | -0.00016 ± 0.00029 | 0.01397 | 0.01176 | 0.000014 |
| ewma 365 | **0.0464 ± 0.0086** | 0.0212 ± 0.0209 | -0.00010 ± 0.00012 | 0.24 ± 0.18 | 0.0530 ± 0.0097 | 0.0951 ± 0.0535 | -0.00017 ± 0.00015 | 0.01391 | 0.01176 | 0.000007 |
| curve+ewma 30 | 0.0709 ± 0.0073 | 0.0608 ± 0.0139 | +0.00278 ± 0.00104 | 0.16 ± 0.07 | 0.0738 ± 0.0061 | 0.1127 ± 0.0426 | +0.00247 ± 0.00105 | 0.01672 | 0.01176 | 0.000078 |
| curve+ewma 60 | 0.0605 ± 0.0084 | 0.0445 ± 0.0211 | +0.00141 ± 0.00086 | 0.22 ± 0.12 | 0.0635 ± 0.0060 | 0.1037 ± 0.0485 | +0.00106 ± 0.00081 | 0.01538 | 0.01176 | 0.000041 |
| curve+ewma 90 | 0.0569 ± 0.0088 | 0.0377 ± 0.0226 | +0.00099 ± 0.00077 | 0.26 ± 0.14 | 0.0607 ± 0.0060 | 0.1007 ± 0.0502 | +0.00071 ± 0.00074 | 0.01497 | 0.01176 | 0.000028 |
| curve+ewma 180 | 0.0538 ± 0.0093 | 0.0304 ± 0.0226 | +0.00064 ± 0.00064 | 0.30 ± 0.17 | 0.0590 ± 0.0064 | 0.0980 ± 0.0510 | +0.00051 ± 0.00065 | 0.01464 | 0.01176 | 0.000014 |
| curve+ewma 365 | 0.0532 ± 0.0096 | 0.0276 ± 0.0225 | +0.00057 ± 0.00055 | 0.31 ± 0.18 | 0.0593 ± 0.0071 | 0.0972 ± 0.0512 | +0.00054 ± 0.00058 | 0.01458 | 0.01176 | 0.000007 |

**Best tracker (ii, zones): ewma 365**, Delta 0.0464 ± 0.0086 against 0.0475 for the long-run value: Delta^2 -0.00010 ± 0.00012 (-0.8 se). The all-years value (hindsight) has Delta 0.0444 (-0.00028 ± 0.00007 against the long-run value). Target (i): best ewma 365, Delta 0.0530 ± 0.0097 (-0.00017 ± 0.00015 against the long-run value). Between-zone correlation of the errors (ii): 0.24 ± 0.18.

Year-to-year references (skew_steps.parquet, pooled over zones): one-year change sd sigma_D, the sd of cell values across years sigma_yr, and the se of one cell.

| cell | sigma_D ± se | separable from noise | 95% bound | sigma_yr | se of one cell |
|---|---|---|---|---|---|
| year | 0.0382 ± 0.0110 | no | 0.0522 | 0.0305 | 0.0326 |
| season | 0.0576 ± 0.0143 | yes | 0.0764 | 0.0422 | 0.0563 |

**Delta per zone** (± se), 1/nu, target ii; zones pooled without MHKVL in the last row.

| zone | all-years | long-run | ewma 365 |
|---|---|---|---|
| WEST | 0.0461 ± 0.0243 | 0.0477 ± 0.0252 | 0.0444 ± 0.0246 |
| GENESE | 0.0219 ± 0.0160 | 0.0333 ± 0.0176 | 0.0354 ± 0.0179 |
| CENTRL | 0.0000 ± 0.0153 | 0.0000 ± 0.0159 | 0.0000 ± 0.0172 |
| NORTH | 0.0862 ± 0.0216 | 0.0879 ± 0.0262 | 0.0771 ± 0.0236 |
| MHKVL | 0.0378 ± 0.0229 | 0.0399 ± 0.0245 | 0.0074 ± 0.0170 |
| CAPITL | 0.0000 ± 0.0141 | 0.0000 ± 0.0147 | 0.0000 ± 0.0152 |
| HUDVL | 0.0639 ± 0.0156 | 0.0657 ± 0.0161 | 0.0666 ± 0.0140 |
| MILLWD | 0.0616 ± 0.0319 | 0.0650 ± 0.0323 | 0.0703 ± 0.0351 |
| DUNWOD | 0.0000 ± 0.0121 | 0.0000 ± 0.0152 | 0.0000 ± 0.0159 |
| NYC | 0.0766 ± 0.0198 | 0.0786 ± 0.0195 | 0.0811 ± 0.0183 |
| LONGIL | 0.0000 ± 0.0124 | 0.0000 ± 0.0136 | 0.0000 ± 0.0173 |
| NYCA | 0.0142 ± 0.0193 | 0.0193 ± 0.0205 | 0.0212 ± 0.0209 |
| zones ex MHKVL | 0.0451 | 0.0482 | 0.0487 |

## Delta for g

Delta ± se (g units); best (ii) per column in bold. 'vs long-run': Delta^2 minus the long-run estimator's Delta^2 (zones; negative = better than the long-run value), paired over the same bootstrap replicates. rbar: between-zone correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2 over the 11 zones; se: half the 16-84% range of the bootstrap, the ratio being heavy-tailed). MSE, noise, cov: zones pooled. all-years is the fit on all 11 years (uses the future): its Delta is the sd of the 30-day parameter about the all-years value, the parameter's own spread on this time scale.

| estimator | (ii) zones | (ii) NYCA | (ii) Delta^2 vs long-run | (ii) rbar | (i) zones | (i) NYCA | (i) Delta^2 vs long-run | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| all-years | 0.0290 ± 0.0041 | 0.0310 ± 0.0079 | -0.00012 ± 0.00006 | 0.43 ± 0.14 | 0.0361 ± 0.0079 | 0.0615 ± 0.0239 | -0.00011 ± 0.00005 | 0.00342 | 0.00258 | 0.000000 |
| long-run | 0.0310 ± 0.0036 | 0.0320 ± 0.0074 | +0.00000 ± 0.00000 | 0.43 ± 0.14 | 0.0376 ± 0.0073 | 0.0619 ± 0.0236 | +0.00000 ± 0.00000 | 0.00354 | 0.00258 | -0.000000 |
| curve | 0.0320 ± 0.0033 | **0.0317 ± 0.0071** | +0.00007 ± 0.00007 | 0.31 ± 0.10 | 0.0383 ± 0.0074 | 0.0617 ± 0.0242 | +0.00006 ± 0.00006 | 0.00360 | 0.00258 | 0.000000 |
| season last yr | 0.0424 ± 0.0026 | 0.0429 ± 0.0069 | +0.00084 ± 0.00016 | 0.18 ± 0.04 | 0.0472 ± 0.0055 | 0.0672 ± 0.0204 | +0.00081 ± 0.00015 | 0.00438 | 0.00258 | 0.000000 |
| trail 90 | 0.0406 ± 0.0027 | 0.0474 ± 0.0092 | +0.00069 ± 0.00019 | 0.38 ± 0.06 | 0.0434 ± 0.0055 | 0.0689 ± 0.0212 | +0.00047 ± 0.00023 | 0.00423 | 0.00258 | -0.000007 |
| trail 180 | 0.0348 ± 0.0032 | 0.0414 ± 0.0086 | +0.00025 ± 0.00010 | 0.41 ± 0.07 | 0.0395 ± 0.0065 | 0.0669 ± 0.0217 | +0.00015 ± 0.00011 | 0.00379 | 0.00258 | -0.000003 |
| trail 365 | 0.0315 ± 0.0035 | 0.0353 ± 0.0083 | +0.00003 ± 0.00007 | 0.38 ± 0.10 | 0.0375 ± 0.0069 | 0.0630 ± 0.0230 | -0.00000 ± 0.00008 | 0.00357 | 0.00258 | -0.000002 |
| ewma 30 | 0.0382 ± 0.0028 | 0.0444 ± 0.0080 | +0.00050 ± 0.00016 | 0.36 ± 0.05 | 0.0408 ± 0.0053 | 0.0659 ± 0.0221 | +0.00026 ± 0.00022 | 0.00405 | 0.00258 | -0.000012 |
| ewma 60 | 0.0329 ± 0.0034 | 0.0389 ± 0.0087 | +0.00012 ± 0.00012 | 0.43 ± 0.08 | 0.0370 ± 0.0066 | 0.0636 ± 0.0232 | -0.00004 ± 0.00014 | 0.00367 | 0.00258 | -0.000006 |
| ewma 90 | 0.0311 ± 0.0037 | 0.0366 ± 0.0086 | +0.00000 ± 0.00010 | 0.46 ± 0.11 | 0.0360 ± 0.0071 | 0.0628 ± 0.0234 | -0.00011 ± 0.00010 | 0.00355 | 0.00258 | -0.000004 |
| ewma 180 | 0.0293 ± 0.0042 | 0.0338 ± 0.0081 | -0.00010 ± 0.00007 | 0.48 ± 0.15 | 0.0353 ± 0.0077 | 0.0619 ± 0.0233 | -0.00016 ± 0.00007 | 0.00344 | 0.00258 | -0.000002 |
| ewma 365 | **0.0289 ± 0.0043** | 0.0326 ± 0.0075 | -0.00012 ± 0.00006 | 0.48 ± 0.17 | 0.0355 ± 0.0079 | 0.0617 ± 0.0232 | -0.00015 ± 0.00005 | 0.00342 | 0.00258 | -0.000001 |
| curve+ewma 30 | 0.0379 ± 0.0028 | 0.0443 ± 0.0075 | +0.00048 ± 0.00017 | 0.29 ± 0.04 | 0.0406 ± 0.0057 | 0.0659 ± 0.0221 | +0.00024 ± 0.00023 | 0.00403 | 0.00258 | -0.000012 |
| curve+ewma 60 | 0.0329 ± 0.0034 | 0.0388 ± 0.0080 | +0.00012 ± 0.00015 | 0.32 ± 0.06 | 0.0369 ± 0.0070 | 0.0635 ± 0.0233 | -0.00005 ± 0.00016 | 0.00367 | 0.00258 | -0.000006 |
| curve+ewma 90 | 0.0313 ± 0.0037 | 0.0364 ± 0.0080 | +0.00002 ± 0.00014 | 0.33 ± 0.08 | 0.0360 ± 0.0075 | 0.0626 ± 0.0236 | -0.00011 ± 0.00013 | 0.00356 | 0.00258 | -0.000004 |
| curve+ewma 180 | 0.0298 ± 0.0040 | 0.0337 ± 0.0075 | -0.00007 ± 0.00011 | 0.34 ± 0.10 | 0.0355 ± 0.0081 | 0.0618 ± 0.0237 | -0.00015 ± 0.00011 | 0.00347 | 0.00258 | -0.000002 |
| curve+ewma 365 | 0.0294 ± 0.0040 | 0.0325 ± 0.0072 | -0.00009 ± 0.00010 | 0.34 ± 0.12 | 0.0357 ± 0.0082 | 0.0615 ± 0.0237 | -0.00014 ± 0.00009 | 0.00345 | 0.00258 | -0.000001 |

**Best tracker (ii, zones): ewma 365**, Delta 0.0289 ± 0.0043 against 0.0310 for the long-run value: Delta^2 -0.00012 ± 0.00006 (-2.1 se). The all-years value (hindsight) has Delta 0.0290 (-0.00012 ± 0.00006 against the long-run value). Target (i): best ewma 180, Delta 0.0353 ± 0.0077 (-0.00016 ± 0.00007 against the long-run value). Between-zone correlation of the errors (ii): 0.48 ± 0.17.

Year-to-year references (skew_steps.parquet, pooled over zones): one-year change sd sigma_D, the sd of cell values across years sigma_yr, and the se of one cell.

| cell | sigma_D ± se | separable from noise | 95% bound | sigma_yr | se of one cell |
|---|---|---|---|---|---|
| year | 0.0130 ± 0.0052 | no | 0.0193 | 0.0153 | 0.0141 |
| season | 0.0301 ± 0.0109 | no | 0.0437 | 0.0237 | 0.0281 |

**Delta per zone** (± se), g, target ii; zones pooled without MHKVL in the last row.

| zone | all-years | long-run | ewma 365 |
|---|---|---|---|
| WEST | 0.0221 ± 0.0047 | 0.0237 ± 0.0049 | 0.0210 ± 0.0068 |
| GENESE | 0.0207 ± 0.0051 | 0.0224 ± 0.0047 | 0.0240 ± 0.0044 |
| CENTRL | 0.0187 ± 0.0053 | 0.0248 ± 0.0036 | 0.0218 ± 0.0043 |
| NORTH | 0.0573 ± 0.0137 | 0.0607 ± 0.0144 | 0.0528 ± 0.0187 |
| MHKVL | 0.0144 ± 0.0067 | 0.0150 ± 0.0063 | 0.0118 ± 0.0072 |
| CAPITL | 0.0111 ± 0.0065 | 0.0122 ± 0.0064 | 0.0131 ± 0.0061 |
| HUDVL | 0.0157 ± 0.0104 | 0.0182 ± 0.0103 | 0.0192 ± 0.0104 |
| MILLWD | 0.0000 ± 0.0088 | 0.0000 ± 0.0099 | 0.0000 ± 0.0098 |
| DUNWOD | 0.0278 ± 0.0107 | 0.0293 ± 0.0104 | 0.0312 ± 0.0103 |
| NYC | 0.0376 ± 0.0131 | 0.0388 ± 0.0135 | 0.0347 ± 0.0142 |
| LONGIL | 0.0454 ± 0.0088 | 0.0462 ± 0.0088 | 0.0462 ± 0.0079 |
| NYCA | 0.0310 ± 0.0079 | 0.0320 ± 0.0074 | 0.0326 ± 0.0075 |
| zones ex MHKVL | 0.0301 | 0.0321 | 0.0301 |

## Robustness to the noise estimate

Delta (zones / NYCA) by noise method: local centring with windows of 61, 121 and 241 days (a longer window leaves more slow variation in the 'noise', lowering Delta), and the bias study's quadratic slow part over lags 15-90. Target ii unless marked.

| parameter | noise method | all-years | long-run | ewma 365 | long-run, target i |
|---|---|---|---|---|---|
| 1/nu | local 61 | 0.0444 ± 0.0097 / 0.0142 | 0.0475 ± 0.0090 / 0.0193 | 0.0464 ± 0.0086 / 0.0212 | 0.0546 ± 0.0103 / 0.0947 |
| 1/nu | local 121 | 0.0503 ± 0.0060 / 0.0301 | 0.0530 ± 0.0058 / 0.0327 | 0.0520 ± 0.0054 / 0.0338 | 0.0551 ± 0.0066 / 0.0993 |
| 1/nu | local 241 | 0.0367 ± 0.0056 / 0.0258 | 0.0404 ± 0.0053 / 0.0289 | 0.0392 ± 0.0047 / 0.0301 | 0.0000 ± 0.0189 / 0.0829 |
| 1/nu | quadratic | 0.0286 ± 0.0163 / 0.0000 | 0.0332 ± 0.0160 / 0.0000 | 0.0319 ± 0.0156 / 0.0000 | 0.0000 ± 0.0177 / 0.0000 |
| g | local 61 | 0.0290 ± 0.0041 / 0.0310 | 0.0310 ± 0.0036 / 0.0320 | 0.0289 ± 0.0043 / 0.0326 | 0.0376 ± 0.0073 / 0.0619 |
| g | local 121 | 0.0247 ± 0.0033 / 0.0224 | 0.0270 ± 0.0034 / 0.0238 | 0.0247 ± 0.0035 / 0.0246 | 0.0311 ± 0.0055 / 0.0564 |
| g | local 241 | 0.0213 ± 0.0038 / 0.0178 | 0.0240 ± 0.0037 / 0.0196 | 0.0214 ± 0.0037 / 0.0206 | 0.0213 ± 0.0052 / 0.0508 |
| g | quadratic | 0.0351 ± 0.0045 / 0.0400 | 0.0367 ± 0.0041 / 0.0408 | 0.0350 ± 0.0045 / 0.0411 | 0.0426 ± 0.0057 / 0.0509 |

## Synthetic check

30 replicates (seeds 20261222..20261251), 11 series, 2015-2025 hourly SkewT(0, 1, nu_t, g_t): 1/nu_t = 0.13 + 0.025 cos(season) + AR(1) (time constant 180 days, sd 0.03), g_t = 0.01 + AR(1) (365 days, sd 0.015), slow parts correlated 0.4 across series; Gaussian copula with a daily common AR(1) part (weight 0.4, phi 0.5) and hourly AR(1) (0.9), innovations correlated 0.3 across series. Not standardised (so the truth is exactly the generating parameter; standardising per season-year cell, as the data are, shrinks the variation of the observable 1/nu to about 0.6-0.7 of the generating one). Reference = the true time-average parameters. Recovered: the noise-corrected Delta^2 (local, 61 days; no access to the truth), pooled over series; exact: mean (estimate - true parameter)^2 on the same days. Mean over replicates ± se of the mean; boot se: rms of the year-bootstrap se (100 replicates each) against the sd of the recovered Delta^2 over replicates.

| parameter | estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | sd over replicates | rms boot se | exact rbar | recovered rbar (median) |
|---|---|---|---|---|---|---|---|---|---|
| 1/nu | all-years | i | 0.0362 | 0.0355 | -0.000049 ± 0.000426 | 0.002304 | 0.002055 | 0.510 | 0.196 |
| 1/nu | all-years | ii | 0.0354 | 0.0392 | +0.000287 ± 0.000267 | 0.001465 | 0.001171 | 0.511 | 0.356 |
| 1/nu | long-run | i | 0.0387 | 0.0405 | +0.000148 ± 0.000431 | 0.002337 | 0.002052 | 0.473 | 0.302 |
| 1/nu | long-run | ii | 0.0382 | 0.0441 | +0.000488 ± 0.000273 | 0.001499 | 0.001186 | 0.473 | 0.443 |
| 1/nu | curve | i | 0.0476 | 0.0483 | +0.000065 ± 0.000434 | 0.002358 | 0.002133 | 0.215 | 0.174 |
| 1/nu | curve | ii | 0.0467 | 0.0510 | +0.000414 ± 0.000267 | 0.001536 | 0.001264 | 0.215 | 0.229 |
| 1/nu | trail 90 | i | 0.0746 | 0.0720 | -0.000380 ± 0.000414 | 0.002398 | 0.002010 | 0.071 | 0.092 |
| 1/nu | trail 90 | ii | 0.0758 | 0.0759 | +0.000015 ± 0.000254 | 0.001823 | 0.001355 | 0.096 | 0.120 |
| 1/nu | ewma 60 | i | 0.0568 | 0.0544 | -0.000259 ± 0.000398 | 0.002185 | 0.001912 | 0.121 | 0.148 |
| 1/nu | ewma 60 | ii | 0.0579 | 0.0592 | +0.000148 ± 0.000239 | 0.001483 | 0.001134 | 0.149 | 0.174 |
| 1/nu | ewma 365 | i | 0.0389 | 0.0397 | +0.000061 ± 0.000414 | 0.002246 | 0.002011 | 0.407 | 0.236 |
| 1/nu | ewma 365 | ii | 0.0390 | 0.0440 | +0.000416 ± 0.000256 | 0.001443 | 0.001143 | 0.412 | 0.388 |
| g | all-years | i | 0.0138 | 0.0120 | -0.000047 ± 0.000050 | 0.000271 | 0.000263 | 0.338 | 0.183 |
| g | all-years | ii | 0.0136 | 0.0121 | -0.000039 ± 0.000025 | 0.000140 | 0.000140 | 0.336 | 0.278 |
| g | long-run | i | 0.0150 | 0.0147 | -0.000008 ± 0.000050 | 0.000272 | 0.000262 | 0.323 | 0.262 |
| g | long-run | ii | 0.0149 | 0.0149 | +0.000000 ± 0.000026 | 0.000149 | 0.000142 | 0.321 | 0.268 |
| g | curve | i | 0.0203 | 0.0203 | -0.000000 ± 0.000051 | 0.000279 | 0.000268 | 0.235 | 0.226 |
| g | curve | ii | 0.0200 | 0.0202 | +0.000008 ± 0.000028 | 0.000171 | 0.000150 | 0.235 | 0.194 |
| g | trail 90 | i | 0.0295 | 0.0295 | -0.000002 ± 0.000048 | 0.000276 | 0.000250 | 0.071 | 0.079 |
| g | trail 90 | ii | 0.0297 | 0.0297 | +0.000001 ± 0.000024 | 0.000149 | 0.000150 | 0.075 | 0.076 |
| g | ewma 60 | i | 0.0219 | 0.0218 | -0.000006 ± 0.000047 | 0.000260 | 0.000241 | 0.088 | 0.097 |
| g | ewma 60 | ii | 0.0221 | 0.0221 | +0.000000 ± 0.000023 | 0.000123 | 0.000126 | 0.093 | 0.088 |
| g | ewma 365 | i | 0.0142 | 0.0140 | -0.000005 ± 0.000049 | 0.000267 | 0.000260 | 0.267 | 0.265 |
| g | ewma 365 | ii | 0.0142 | 0.0143 | +0.000003 ± 0.000025 | 0.000134 | 0.000138 | 0.266 | 0.190 |

Run time: 112 s (synthetic check 105 s).
