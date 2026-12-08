# Tracking the current skew-t shape (1/nu, g) of the NYISO day-ahead load-forecast error

Hourly errors (actual - forecast, MW) standardised per (series, season-year, 4-h block) by the cell's mean and sd, as nyiso_skew_years (all zones; total = sum of the zones' hourly errors, standardised the same way); season-years 2017-2025, hours with every zone present; days with < 20 hours missing. Reference theta_0: the SkewT maximum-likelihood fit of the series on all hours (zones: fits_families.parquet; total fitted here, nu = 5.75, g = -0.0348). Daily observation y_d = p_0 + mean over the day's hours of the influence N H^-1 s_h(theta_0) (p = 1/nu or g; mu and sigma projected out): a weighted mean of y over a set of days is the one-step Newton update of the SkewT fit on those hours. Parameters are dimensionless, at fixed mean and sd. Lag 2 (data through t-2), test years 2020-2025, rolling origin, year bootstrap (1000 replicates, seeds [20261221, param 0/1, noise method 0-3]), as nyiso_bias_tracking.

Targets: (ii) the parameter of days t..t+29 (E of the 30-day mean of y; the one-step 30-day fit), the primary one, and (i) the parameter of day t. Delta^2 = MSE - noise + 2 Cov(estimate, target noise). Noise: autocovariance of y about its centred 61-day mean at lags <= 14, corrected for the centring (local_gamma). The slow part is removed locally instead of by the bias study's quadratic over lags 15-90: the daily noise variance is 100-300 times the slow variance, and 61 days is the shortest window that covers the 14-day noise memory on both sides (L >= 57), so the least slow variation is counted as noise. The robustness table gives the other choices; target (i) depends on them much more than (ii).

## One-step observation against refits

p_0 + mean of y over a season-year (one-step from the all-years fit) against that year's maximum-likelihood refit (skew_years.parquet), all zones x 9 season-years.

| parameter | rms (one-step - refit) | rms se of refit | corr(one-step, refit) | sd of refits | mean (one-step - refit) |
|---|---|---|---|---|---|
| 1/nu | 0.0098 | 0.0364 | 0.992 | 0.0642 | +0.0052 |
| g | 0.0053 | 0.0201 | 0.984 | 0.0296 | -0.0010 |

## Noise of the daily observation

From the locally centred y (window 61 days, test years): noise variance gamma(0), autocorrelations, tau_int = 1 + 2 sum_(k<=14) r_k, noise variance of the 30-day target, and the excess kurtosis of y (median over zones). Zones: mean over the 8.

| parameter | series | gamma(0) | r_1 | r_2 | r_7 | tau_int | 30-day noise var | kurtosis of y |
|---|---|---|---|---|---|---|---|---|
| 1/nu | zones | 0.3896 | 0.126 | 0.017 | 0.006 | 1.41 | 0.01779 | 108 |
| 1/nu | total | 0.3343 | 0.138 | 0.012 | -0.005 | 1.02 | 0.01189 | 136 |
| g | zones | 0.0959 | 0.197 | 0.025 | 0.025 | 1.70 | 0.00518 | 37 |
| g | total | 0.0827 | 0.208 | -0.042 | 0.015 | 1.25 | 0.00343 | 25 |

## Delta for 1/nu

Delta ± se (1/nu units); best (ii) per column in bold. 'vs long-run': Delta^2 minus the long-run estimator's Delta^2 (zones; negative = better than the long-run value), paired over the same bootstrap replicates. rbar: between-zone correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2 over the all zones; se: half the 16-84% range of the bootstrap, the ratio being heavy-tailed). MSE, noise, cov: zones pooled. all-years is the fit on all 9 season-years (uses the future): its Delta is the sd of the 30-day parameter about the all-years value, the parameter's own spread on this time scale.

| estimator | (ii) zones | (ii) total | (ii) Delta^2 vs long-run | (ii) rbar | (i) zones | (i) total | (i) Delta^2 vs long-run | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| all-years | 0.0727 ± 0.0071 | 0.0477 ± 0.0181 | -0.00056 ± 0.00027 | 0.03 ± 0.10 | 0.1067 ± 0.0413 | 0.0632 ± 0.0353 | -0.00050 ± 0.00023 | 0.02308 | 0.01779 | 0.000000 |
| long-run | 0.0765 ± 0.0082 | 0.0524 ± 0.0156 | +0.00000 ± 0.00000 | 0.03 ± 0.09 | 0.1090 ± 0.0390 | 0.0666 ± 0.0337 | +0.00000 ± 0.00000 | 0.02364 | 0.01779 | 0.000005 |
| curve | 0.0727 ± 0.0090 | 0.0538 ± 0.0158 | -0.00056 ± 0.00062 | -0.13 ± 0.11 | 0.1071 ± 0.0413 | 0.0682 ± 0.0343 | -0.00042 ± 0.00065 | 0.02308 | 0.01779 | 0.000000 |
| season last yr | 0.1048 ± 0.0097 | 0.0793 ± 0.0128 | +0.00513 ± 0.00099 | -0.06 ± 0.05 | 0.1296 ± 0.0272 | 0.0864 ± 0.0258 | +0.00491 ± 0.00108 | 0.02877 | 0.01779 | 0.000000 |
| trail 90 | 0.1050 ± 0.0064 | 0.0847 ± 0.0206 | +0.00518 ± 0.00119 | 0.13 ± 0.08 | 0.1256 ± 0.0315 | 0.0936 ± 0.0285 | +0.00389 ± 0.00132 | 0.02871 | 0.01779 | 0.000109 |
| trail 180 | 0.0911 ± 0.0055 | 0.0773 ± 0.0202 | +0.00246 ± 0.00129 | 0.14 ± 0.07 | 0.1172 ± 0.0350 | 0.0843 ± 0.0306 | +0.00184 ± 0.00133 | 0.02605 | 0.01779 | 0.000054 |
| trail 365 | 0.0786 ± 0.0056 | **0.0516 ± 0.0186** | +0.00033 ± 0.00057 | 0.04 ± 0.06 | 0.1100 ± 0.0401 | 0.0658 ± 0.0356 | +0.00022 ± 0.00070 | 0.02394 | 0.01779 | 0.000027 |
| ewma 30 | 0.1027 ± 0.0051 | 0.0827 ± 0.0167 | +0.00470 ± 0.00128 | 0.12 ± 0.05 | 0.1224 ± 0.0344 | 0.0846 ± 0.0289 | +0.00309 ± 0.00141 | 0.02813 | 0.01779 | 0.000208 |
| ewma 60 | 0.0869 ± 0.0052 | 0.0691 ± 0.0184 | +0.00170 ± 0.00102 | 0.12 ± 0.06 | 0.1124 ± 0.0387 | 0.0753 ± 0.0326 | +0.00073 ± 0.00112 | 0.02523 | 0.01779 | 0.000109 |
| ewma 90 | 0.0812 ± 0.0053 | 0.0631 ± 0.0186 | +0.00074 ± 0.00088 | 0.11 ± 0.07 | 0.1094 ± 0.0403 | 0.0718 ± 0.0338 | +0.00007 ± 0.00095 | 0.02431 | 0.01779 | 0.000073 |
| ewma 180 | 0.0761 ± 0.0059 | 0.0556 ± 0.0183 | -0.00005 ± 0.00058 | 0.08 ± 0.08 | 0.1072 ± 0.0407 | 0.0676 ± 0.0348 | -0.00039 ± 0.00063 | 0.02355 | 0.01779 | 0.000037 |
| ewma 365 | 0.0751 ± 0.0069 | 0.0517 ± 0.0175 | -0.00021 ± 0.00030 | 0.06 ± 0.09 | 0.1073 ± 0.0400 | 0.0655 ± 0.0347 | -0.00038 ± 0.00033 | 0.02341 | 0.01779 | 0.000018 |
| curve+ewma 30 | 0.0992 ± 0.0067 | 0.0824 ± 0.0166 | +0.00400 ± 0.00152 | 0.06 ± 0.04 | 0.1211 ± 0.0353 | 0.0847 ± 0.0300 | +0.00277 ± 0.00145 | 0.02743 | 0.01779 | 0.000208 |
| curve+ewma 60 | 0.0817 ± 0.0071 | 0.0694 ± 0.0182 | +0.00083 ± 0.00131 | 0.01 ± 0.06 | 0.1098 ± 0.0415 | 0.0758 ± 0.0339 | +0.00017 ± 0.00128 | 0.02436 | 0.01779 | 0.000109 |
| curve+ewma 90 | 0.0754 ± 0.0071 | 0.0638 ± 0.0187 | -0.00016 ± 0.00118 | -0.02 ± 0.07 | 0.1064 ± 0.0433 | 0.0726 ± 0.0351 | -0.00058 ± 0.00117 | 0.02341 | 0.01779 | 0.000073 |
| curve+ewma 180 | 0.0703 ± 0.0072 | 0.0569 ± 0.0187 | -0.00091 ± 0.00092 | -0.07 ± 0.09 | 0.1040 ± 0.0439 | 0.0688 ± 0.0358 | -0.00108 ± 0.00092 | 0.02270 | 0.01779 | 0.000037 |
| curve+ewma 365 | **0.0696 ± 0.0077** | 0.0532 ± 0.0181 | -0.00100 ± 0.00072 | -0.10 ± 0.11 | 0.1041 ± 0.0432 | 0.0668 ± 0.0356 | -0.00105 ± 0.00072 | 0.02263 | 0.01779 | 0.000018 |

**Best tracker (ii, zones): curve+ewma 365**, Delta 0.0696 ± 0.0077 against 0.0765 for the long-run value: Delta^2 -0.00100 ± 0.00072 (-1.4 se). The all-years value (hindsight) has Delta 0.0727 (-0.00056 ± 0.00027 against the long-run value). Target (i): best curve+ewma 180, Delta 0.1040 ± 0.0439 (-0.00108 ± 0.00092 against the long-run value). Between-zone correlation of the errors (ii): -0.10 ± 0.11.

Year-to-year references (skew_steps.parquet, pooled over zones): one-year change sd sigma_D, the sd of cell values across years sigma_yr, and the se of one cell.

| cell | sigma_D ± se | separable from noise | 95% bound | sigma_yr | se of one cell |
|---|---|---|---|---|---|
| year | 0.0410 ± 0.0158 | no | 0.0605 | 0.0341 | 0.0364 |
| season | 0.0546 ± 0.0217 | no | 0.0804 | 0.0457 | 0.0658 |

**Delta per zone** (± se), 1/nu, target ii.

| zone | all-years | long-run | ewma 365 |
|---|---|---|---|
| COAST | 0.0863 ± 0.0172 | 0.0906 ± 0.0194 | 0.0858 ± 0.0157 |
| EAST | 0.0835 ± 0.0503 | 0.0914 ± 0.0527 | 0.0815 ± 0.0485 |
| FWEST | 0.0804 ± 0.0265 | 0.0832 ± 0.0244 | 0.0852 ± 0.0224 |
| NCENT | 0.0000 ± 0.0000 | 0.0000 ± 0.0010 | 0.0000 ± 0.0012 |
| NORTH | 0.1287 ± 0.0225 | 0.1305 ± 0.0228 | 0.1277 ± 0.0199 |
| SCENT | 0.0451 ± 0.0218 | 0.0500 ± 0.0204 | 0.0541 ± 0.0193 |
| SOUTH | 0.0000 ± 0.0197 | 0.0000 ± 0.0202 | 0.0000 ± 0.0219 |
| WEST | 0.0718 ± 0.0238 | 0.0740 ± 0.0249 | 0.0772 ± 0.0232 |
| total | 0.0477 ± 0.0181 | 0.0524 ± 0.0156 | 0.0517 ± 0.0175 |

## Delta for g

Delta ± se (g units); best (ii) per column in bold. 'vs long-run': Delta^2 minus the long-run estimator's Delta^2 (zones; negative = better than the long-run value), paired over the same bootstrap replicates. rbar: between-zone correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2 over the all zones; se: half the 16-84% range of the bootstrap, the ratio being heavy-tailed). MSE, noise, cov: zones pooled. all-years is the fit on all 9 season-years (uses the future): its Delta is the sd of the 30-day parameter about the all-years value, the parameter's own spread on this time scale.

| estimator | (ii) zones | (ii) total | (ii) Delta^2 vs long-run | (ii) rbar | (i) zones | (i) total | (i) Delta^2 vs long-run | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| all-years | 0.0387 ± 0.0070 | 0.0344 ± 0.0134 | -0.00018 ± 0.00004 | 0.14 ± 0.09 | 0.0461 ± 0.0136 | 0.0366 ± 0.0160 | -0.00018 ± 0.00005 | 0.00668 | 0.00518 | 0.000000 |
| long-run | 0.0410 ± 0.0063 | **0.0355 ± 0.0129** | +0.00000 ± 0.00000 | 0.14 ± 0.08 | 0.0480 ± 0.0129 | 0.0375 ± 0.0157 | +0.00000 ± 0.00000 | 0.00685 | 0.00518 | 0.000003 |
| curve | **0.0376 ± 0.0048** | 0.0372 ± 0.0104 | -0.00027 ± 0.00047 | -0.01 ± 0.17 | 0.0452 ± 0.0107 | 0.0380 ± 0.0131 | -0.00027 ± 0.00047 | 0.00659 | 0.00518 | 0.000000 |
| season last yr | 0.0570 ± 0.0073 | 0.0462 ± 0.0096 | +0.00158 ± 0.00052 | -0.07 ± 0.09 | 0.0613 ± 0.0084 | 0.0453 ± 0.0077 | +0.00145 ± 0.00052 | 0.00843 | 0.00518 | 0.000000 |
| trail 90 | 0.0535 ± 0.0043 | 0.0512 ± 0.0122 | +0.00119 ± 0.00022 | 0.17 ± 0.07 | 0.0549 ± 0.0106 | 0.0441 ± 0.0132 | +0.00070 ± 0.00021 | 0.00798 | 0.00518 | 0.000059 |
| trail 180 | 0.0565 ± 0.0059 | 0.0548 ± 0.0110 | +0.00152 ± 0.00031 | 0.25 ± 0.08 | 0.0581 ± 0.0122 | 0.0517 ± 0.0147 | +0.00106 ± 0.00024 | 0.00834 | 0.00518 | 0.000029 |
| trail 365 | 0.0469 ± 0.0067 | 0.0416 ± 0.0104 | +0.00052 ± 0.00020 | 0.09 ± 0.08 | 0.0526 ± 0.0111 | 0.0427 ± 0.0138 | +0.00046 ± 0.00017 | 0.00736 | 0.00518 | 0.000014 |
| ewma 30 | 0.0519 ± 0.0033 | 0.0469 ± 0.0089 | +0.00101 ± 0.00021 | 0.12 ± 0.06 | 0.0533 ± 0.0105 | 0.0422 ± 0.0127 | +0.00054 ± 0.00030 | 0.00776 | 0.00518 | 0.000111 |
| ewma 60 | 0.0472 ± 0.0048 | 0.0445 ± 0.0098 | +0.00055 ± 0.00016 | 0.16 ± 0.07 | 0.0495 ± 0.0125 | 0.0409 ± 0.0142 | +0.00014 ± 0.00018 | 0.00735 | 0.00518 | 0.000058 |
| ewma 90 | 0.0456 ± 0.0054 | 0.0430 ± 0.0102 | +0.00041 ± 0.00014 | 0.16 ± 0.08 | 0.0489 ± 0.0130 | 0.0407 ± 0.0146 | +0.00009 ± 0.00014 | 0.00722 | 0.00518 | 0.000039 |
| ewma 180 | 0.0433 ± 0.0062 | 0.0400 ± 0.0111 | +0.00020 ± 0.00011 | 0.14 ± 0.09 | 0.0483 ± 0.0132 | 0.0397 ± 0.0149 | +0.00003 ± 0.00010 | 0.00703 | 0.00518 | 0.000020 |
| ewma 365 | 0.0416 ± 0.0065 | 0.0377 ± 0.0120 | +0.00006 ± 0.00007 | 0.13 ± 0.09 | 0.0478 ± 0.0134 | 0.0386 ± 0.0151 | -0.00002 ± 0.00006 | 0.00690 | 0.00518 | 0.000010 |
| curve+ewma 30 | 0.0497 ± 0.0016 | 0.0466 ± 0.0049 | +0.00080 ± 0.00043 | 0.07 ± 0.06 | 0.0522 ± 0.0099 | 0.0419 ± 0.0102 | +0.00042 ± 0.00043 | 0.00754 | 0.00518 | 0.000111 |
| curve+ewma 60 | 0.0434 ± 0.0028 | 0.0439 ± 0.0065 | +0.00021 ± 0.00044 | 0.07 ± 0.09 | 0.0469 ± 0.0112 | 0.0400 ± 0.0099 | -0.00011 ± 0.00044 | 0.00700 | 0.00518 | 0.000058 |
| curve+ewma 90 | 0.0416 ± 0.0035 | 0.0429 ± 0.0074 | +0.00005 ± 0.00045 | 0.06 ± 0.11 | 0.0459 ± 0.0113 | 0.0400 ± 0.0101 | -0.00020 ± 0.00045 | 0.00687 | 0.00518 | 0.000039 |
| curve+ewma 180 | 0.0395 ± 0.0043 | 0.0408 ± 0.0085 | -0.00012 ± 0.00045 | 0.03 ± 0.13 | 0.0451 ± 0.0112 | 0.0396 ± 0.0111 | -0.00027 ± 0.00046 | 0.00671 | 0.00518 | 0.000020 |
| curve+ewma 365 | 0.0380 ± 0.0047 | 0.0391 ± 0.0092 | -0.00024 ± 0.00046 | -0.00 ± 0.15 | 0.0446 ± 0.0111 | 0.0388 ± 0.0120 | -0.00032 ± 0.00046 | 0.00661 | 0.00518 | 0.000010 |

**Best tracker (ii, zones): curve**, Delta 0.0376 ± 0.0048 against 0.0410 for the long-run value: Delta^2 -0.00027 ± 0.00047 (-0.6 se). The all-years value (hindsight) has Delta 0.0387 (-0.00018 ± 0.00004 against the long-run value). Target (i): best curve+ewma 365, Delta 0.0446 ± 0.0111 (-0.00032 ± 0.00046 against the long-run value). Between-zone correlation of the errors (ii): -0.01 ± 0.17.

Year-to-year references (skew_steps.parquet, pooled over zones): one-year change sd sigma_D, the sd of cell values across years sigma_yr, and the se of one cell.

| cell | sigma_D ± se | separable from noise | 95% bound | sigma_yr | se of one cell |
|---|---|---|---|---|---|
| year | 0.0193 ± 0.0105 | no | 0.0319 | 0.0155 | 0.0201 |
| season | 0.0354 ± 0.0172 | no | 0.0562 | 0.0279 | 0.0404 |

**Delta per zone** (± se), g, target ii.

| zone | all-years | long-run | ewma 365 |
|---|---|---|---|
| COAST | 0.0504 ± 0.0185 | 0.0517 ± 0.0181 | 0.0554 ± 0.0163 |
| EAST | 0.0197 ± 0.0088 | 0.0233 ± 0.0090 | 0.0250 ± 0.0102 |
| FWEST | 0.0452 ± 0.0096 | 0.0491 ± 0.0083 | 0.0482 ± 0.0100 |
| NCENT | 0.0348 ± 0.0116 | 0.0362 ± 0.0111 | 0.0382 ± 0.0109 |
| NORTH | 0.0431 ± 0.0199 | 0.0455 ± 0.0198 | 0.0433 ± 0.0194 |
| SCENT | 0.0370 ± 0.0088 | 0.0385 ± 0.0078 | 0.0400 ± 0.0072 |
| SOUTH | 0.0388 ± 0.0056 | 0.0415 ± 0.0062 | 0.0407 ± 0.0031 |
| WEST | 0.0329 ± 0.0145 | 0.0347 ± 0.0139 | 0.0356 ± 0.0146 |
| total | 0.0344 ± 0.0134 | 0.0355 ± 0.0129 | 0.0377 ± 0.0120 |

## Robustness to the noise estimate

Delta (zones / total) by noise method: local centring with windows of 61, 121 and 241 days (a longer window leaves more slow variation in the 'noise', lowering Delta), and the bias study's quadratic slow part over lags 15-90. Target ii unless marked.

| parameter | noise method | all-years | long-run | ewma 365 | long-run, target i |
|---|---|---|---|---|---|
| 1/nu | local 61 | 0.0727 ± 0.0071 / 0.0477 | 0.0765 ± 0.0082 / 0.0524 | 0.0751 ± 0.0069 / 0.0517 | 0.1090 ± 0.0390 / 0.0666 |
| 1/nu | local 121 | 0.0542 ± 0.0089 / 0.0352 | 0.0593 ± 0.0101 / 0.0415 | 0.0580 ± 0.0081 / 0.0408 | 0.0000 ± 0.0261 / 0.0000 |
| 1/nu | local 241 | 0.0471 ± 0.0096 / 0.0268 | 0.0528 ± 0.0108 / 0.0347 | 0.0515 ± 0.0086 / 0.0339 | 0.0000 ± 0.0251 / 0.0000 |
| 1/nu | quadratic | 0.0744 ± 0.0146 / 0.0268 | 0.0781 ± 0.0154 / 0.0347 | 0.0770 ± 0.0143 / 0.0339 | 0.0860 ± 0.0185 / 0.0124 |
| g | local 61 | 0.0387 ± 0.0070 / 0.0344 | 0.0410 ± 0.0063 / 0.0355 | 0.0416 ± 0.0065 / 0.0377 | 0.0480 ± 0.0129 / 0.0375 |
| g | local 121 | 0.0354 ± 0.0061 / 0.0341 | 0.0382 ± 0.0052 / 0.0352 | 0.0388 ± 0.0055 / 0.0373 | 0.0286 ± 0.0150 / 0.0276 |
| g | local 241 | 0.0310 ± 0.0060 / 0.0246 | 0.0341 ± 0.0049 / 0.0261 | 0.0349 ± 0.0053 / 0.0291 | 0.0000 ± 0.0176 / 0.0000 |
| g | quadratic | 0.0376 ± 0.0094 / 0.0393 | 0.0402 ± 0.0079 / 0.0402 | 0.0408 ± 0.0082 / 0.0421 | 0.0427 ± 0.0071 / 0.0445 |

## Synthetic check

30 replicates (seeds 20261222..20261251), 8 series, season-years 2017-2025 hourly SkewT(0, 1, nu_t, g_t): 1/nu_t = 0.13 + 0.025 cos(season) + AR(1) (time constant 180 days, sd 0.03), g_t = 0.01 + AR(1) (365 days, sd 0.015), slow parts correlated 0.4 across series; Gaussian copula with a daily common AR(1) part (weight 0.4, phi 0.5) and hourly AR(1) (0.9), innovations correlated 0.3 across series. Not standardised (so the truth is exactly the generating parameter; standardising per season-year cell, as the data are, shrinks the variation of the observable 1/nu to about 0.6-0.7 of the generating one). Reference = the true time-average parameters. Recovered: the noise-corrected Delta^2 (local, 61 days; no access to the truth), pooled over series; exact: mean (estimate - true parameter)^2 on the same days. Mean over replicates ± se of the mean; boot se: rms of the year-bootstrap se (100 replicates each) against the sd of the recovered Delta^2 over replicates.

| parameter | estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | sd over replicates | rms boot se | exact rbar | recovered rbar (median) |
|---|---|---|---|---|---|---|---|---|---|
| 1/nu | all-years | i | 0.0372 | 0.0469 | +0.000813 ± 0.002817 | 0.015317 | 0.012165 | 0.480 | 0.052 |
| 1/nu | all-years | ii | 0.0365 | 0.0368 | +0.000023 ± 0.000338 | 0.001676 | 0.002760 | 0.481 | 0.334 |
| 1/nu | long-run | i | 0.0400 | 0.0545 | +0.001378 ± 0.002799 | 0.015312 | 0.012085 | 0.444 | 0.097 |
| 1/nu | long-run | ii | 0.0396 | 0.0465 | +0.000598 ± 0.000339 | 0.001746 | 0.002553 | 0.445 | 0.434 |
| 1/nu | curve | i | 0.0529 | 0.0635 | +0.001235 ± 0.002824 | 0.015558 | 0.012167 | 0.189 | 0.091 |
| 1/nu | curve | ii | 0.0520 | 0.0560 | +0.000435 ± 0.000343 | 0.002271 | 0.002518 | 0.189 | 0.121 |
| 1/nu | trail 90 | i | 0.0900 | 0.0912 | +0.000202 ± 0.002771 | 0.015225 | 0.012028 | 0.064 | 0.084 |
| 1/nu | trail 90 | ii | 0.0915 | 0.0868 | -0.000821 ± 0.000501 | 0.004851 | 0.002852 | 0.088 | 0.078 |
| 1/nu | ewma 60 | i | 0.0684 | 0.0710 | +0.000362 ± 0.002772 | 0.014931 | 0.012060 | 0.114 | 0.232 |
| 1/nu | ewma 60 | ii | 0.0697 | 0.0662 | -0.000468 ± 0.000378 | 0.002606 | 0.002312 | 0.138 | 0.135 |
| 1/nu | ewma 365 | i | 0.0433 | 0.0527 | +0.000900 ± 0.002822 | 0.015260 | 0.012127 | 0.364 | 0.034 |
| 1/nu | ewma 365 | ii | 0.0435 | 0.0449 | +0.000126 ± 0.000347 | 0.001645 | 0.002623 | 0.370 | 0.391 |
| g | all-years | i | 0.0140 | 0.0123 | -0.000047 ± 0.000085 | 0.000462 | 0.000385 | 0.343 | 0.264 |
| g | all-years | ii | 0.0138 | 0.0147 | +0.000024 ± 0.000036 | 0.000196 | 0.000183 | 0.341 | 0.412 |
| g | long-run | i | 0.0157 | 0.0157 | -0.000001 ± 0.000084 | 0.000458 | 0.000387 | 0.308 | 0.189 |
| g | long-run | ii | 0.0156 | 0.0177 | +0.000070 ± 0.000037 | 0.000206 | 0.000190 | 0.306 | 0.349 |
| g | curve | i | 0.0217 | 0.0219 | +0.000011 ± 0.000084 | 0.000462 | 0.000400 | 0.225 | 0.251 |
| g | curve | ii | 0.0213 | 0.0232 | +0.000081 ± 0.000038 | 0.000225 | 0.000203 | 0.225 | 0.231 |
| g | trail 90 | i | 0.0307 | 0.0292 | -0.000091 ± 0.000069 | 0.000388 | 0.000348 | 0.080 | 0.118 |
| g | trail 90 | ii | 0.0309 | 0.0307 | -0.000012 ± 0.000032 | 0.000230 | 0.000189 | 0.083 | 0.101 |
| g | ewma 60 | i | 0.0229 | 0.0213 | -0.000068 ± 0.000071 | 0.000388 | 0.000347 | 0.092 | 0.138 |
| g | ewma 60 | ii | 0.0231 | 0.0233 | +0.000010 ± 0.000030 | 0.000173 | 0.000158 | 0.097 | 0.132 |
| g | ewma 365 | i | 0.0148 | 0.0140 | -0.000025 ± 0.000080 | 0.000443 | 0.000382 | 0.261 | 0.228 |
| g | ewma 365 | ii | 0.0149 | 0.0164 | +0.000048 ± 0.000033 | 0.000186 | 0.000181 | 0.260 | 0.331 |

Run time: 73 s (synthetic check 68 s).
