# Tracking the current skew-t shape (1/nu, g) of the NYISO day-ahead load-forecast error

Hourly errors (actual - forecast, MW) standardised per (series, season-year, 4-h block) by the cell's mean and sd, as skew_years (all zones; total = sum of the zones' hourly errors, standardised the same way); season-years 2005-2025, hours with every zone present; days with < 20 hours missing. Reference theta_0: the SkewT maximum-likelihood fit of the series on all hours (zones: fits_families.parquet; total fitted here, nu = 6.80, g = +0.0210). Daily observation y_d = p_0 + mean over the day's hours of the influence N H^-1 s_h(theta_0) (p = 1/nu or g; mu and sigma projected out): a weighted mean of y over a set of days is the one-step Newton update of the SkewT fit on those hours. Parameters are dimensionless, at fixed mean and sd. Lag 2 (data through t-2), test years 2008-2025, rolling origin, year bootstrap (1000 replicates, seeds [20261221, param 0/1, noise method 0-3]), as bias_tracking.

Targets: (ii) the parameter of days t..t+29 (E of the 30-day mean of y; the one-step 30-day fit), the primary one, and (i) the parameter of day t. Delta^2 = MSE - noise + 2 Cov(estimate, target noise). Noise: autocovariance of y about its centred 61-day mean at lags <= 14, corrected for the centring (local_gamma). The slow part is removed locally instead of by the bias study's quadratic over lags 15-90: the daily noise variance is 100-300 times the slow variance, and 61 days is the shortest window that covers the 14-day noise memory on both sides (L >= 57), so the least slow variation is counted as noise. The robustness table gives the other choices; target (i) depends on them much more than (ii).

## One-step observation against refits

p_0 + mean of y over a season-year (one-step from the all-years fit) against that year's maximum-likelihood refit (skew_years.parquet), all zones x 21 season-years.

| parameter | rms (one-step - refit) | rms se of refit | corr(one-step, refit) | sd of refits | mean (one-step - refit) |
|---|---|---|---|---|---|
| 1/nu | 0.0085 | 0.0316 | 0.993 | 0.0611 | +0.0046 |
| g | 0.0026 | 0.0145 | 0.995 | 0.0247 | -0.0000 |

## Noise of the daily observation

From the locally centred y (window 61 days, test years): noise variance gamma(0), autocorrelations, tau_int = 1 + 2 sum_(k<=14) r_k, noise variance of the 30-day target, and the excess kurtosis of y (median over zones). Zones: mean over the 11.

| parameter | series | gamma(0) | r_1 | r_2 | r_7 | tau_int | 30-day noise var | kurtosis of y |
|---|---|---|---|---|---|---|---|---|
| 1/nu | zones | 0.3097 | 0.184 | 0.015 | -0.002 | 1.33 | 0.01383 | 380 |
| 1/nu | total | 0.3706 | 0.215 | 0.011 | -0.029 | 1.22 | 0.01570 | 291 |
| g | zones | 0.0540 | 0.274 | 0.041 | -0.007 | 1.70 | 0.00298 | 45 |
| g | total | 0.0621 | 0.284 | 0.014 | -0.005 | 1.50 | 0.00306 | 46 |

## Delta for 1/nu

Delta ± se (1/nu units); best (ii) per column in bold. 'vs long-run': Delta^2 minus the long-run estimator's Delta^2 (zones; negative = better than the long-run value), paired over the same bootstrap replicates. rbar: between-zone correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2 over the all zones; se: half the 16-84% range of the bootstrap, the ratio being heavy-tailed). MSE, noise, cov: zones pooled. all-years is the fit on all 21 season-years (uses the future): its Delta is the sd of the 30-day parameter about the all-years value, the parameter's own spread on this time scale.

| estimator | (ii) zones | (ii) total | (ii) Delta^2 vs long-run | (ii) rbar | (i) zones | (i) total | (i) Delta^2 vs long-run | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| all-years | 0.0604 ± 0.0084 | 0.0772 ± 0.0202 | -0.00034 ± 0.00010 | 0.30 ± 0.10 | 0.0571 ± 0.0096 | 0.0752 ± 0.0219 | -0.00031 ± 0.00011 | 0.01748 | 0.01383 | 0.000000 |
| long-run | 0.0631 ± 0.0075 | 0.0788 ± 0.0174 | +0.00000 ± 0.00000 | 0.29 ± 0.09 | 0.0598 ± 0.0088 | 0.0765 ± 0.0189 | +0.00000 ± 0.00000 | 0.01782 | 0.01383 | -0.000002 |
| curve | 0.0625 ± 0.0069 | 0.0722 ± 0.0150 | -0.00008 ± 0.00040 | 0.29 ± 0.09 | 0.0591 ± 0.0075 | 0.0698 ± 0.0174 | -0.00008 ± 0.00040 | 0.01774 | 0.01383 | 0.000000 |
| season last yr | 0.0969 ± 0.0090 | 0.1037 ± 0.0194 | +0.00540 ± 0.00163 | 0.33 ± 0.10 | 0.0952 ± 0.0103 | 0.1027 ± 0.0215 | +0.00548 ± 0.00162 | 0.02322 | 0.01383 | 0.000000 |
| trail 90 | 0.0893 ± 0.0099 | 0.1061 ± 0.0264 | +0.00399 ± 0.00106 | 0.22 ± 0.07 | 0.0802 ± 0.0101 | 0.0970 ± 0.0244 | +0.00286 ± 0.00076 | 0.02186 | 0.01383 | -0.000057 |
| trail 180 | 0.0778 ± 0.0079 | 0.0940 ± 0.0176 | +0.00206 ± 0.00074 | 0.28 ± 0.06 | 0.0727 ± 0.0090 | 0.0880 ± 0.0164 | +0.00171 ± 0.00062 | 0.01991 | 0.01383 | -0.000028 |
| trail 365 | 0.0669 ± 0.0077 | 0.0779 ± 0.0185 | +0.00048 ± 0.00050 | 0.28 ± 0.10 | 0.0626 ± 0.0092 | 0.0749 ± 0.0182 | +0.00035 ± 0.00043 | 0.01832 | 0.01383 | -0.000014 |
| ewma 30 | 0.0841 ± 0.0084 | 0.0969 ± 0.0223 | +0.00308 ± 0.00067 | 0.21 ± 0.06 | 0.0755 ± 0.0077 | 0.0862 ± 0.0184 | +0.00213 ± 0.00054 | 0.02101 | 0.01383 | -0.000106 |
| ewma 60 | 0.0719 ± 0.0082 | 0.0856 ± 0.0212 | +0.00119 ± 0.00052 | 0.22 ± 0.07 | 0.0639 ± 0.0087 | 0.0768 ± 0.0190 | +0.00051 ± 0.00034 | 0.01906 | 0.01383 | -0.000056 |
| ewma 90 | 0.0677 ± 0.0080 | 0.0814 ± 0.0202 | +0.00059 ± 0.00045 | 0.24 ± 0.08 | 0.0605 ± 0.0093 | 0.0741 ± 0.0190 | +0.00009 ± 0.00032 | 0.01845 | 0.01383 | -0.000038 |
| ewma 180 | 0.0636 ± 0.0079 | 0.0770 ± 0.0187 | +0.00006 ± 0.00031 | 0.27 ± 0.09 | 0.0579 ± 0.0095 | 0.0719 ± 0.0189 | -0.00022 ± 0.00027 | 0.01790 | 0.01383 | -0.000019 |
| ewma 365 | 0.0621 ± 0.0080 | 0.0754 ± 0.0180 | -0.00013 ± 0.00021 | 0.30 ± 0.09 | 0.0575 ± 0.0093 | 0.0717 ± 0.0191 | -0.00027 ± 0.00021 | 0.01770 | 0.01383 | -0.000010 |
| curve+ewma 30 | 0.0819 ± 0.0073 | 0.0910 ± 0.0190 | +0.00272 ± 0.00058 | 0.21 ± 0.05 | 0.0739 ± 0.0069 | 0.0821 ± 0.0162 | +0.00189 ± 0.00058 | 0.02065 | 0.01383 | -0.000106 |
| curve+ewma 60 | 0.0694 ± 0.0068 | 0.0775 ± 0.0179 | +0.00082 ± 0.00050 | 0.21 ± 0.07 | 0.0615 ± 0.0076 | 0.0697 ± 0.0167 | +0.00021 ± 0.00047 | 0.01870 | 0.01383 | -0.000056 |
| curve+ewma 90 | 0.0652 ± 0.0068 | 0.0726 ± 0.0172 | +0.00026 ± 0.00050 | 0.23 ± 0.08 | 0.0579 ± 0.0082 | 0.0658 ± 0.0170 | -0.00022 ± 0.00049 | 0.01811 | 0.01383 | -0.000038 |
| curve+ewma 180 | 0.0614 ± 0.0071 | 0.0680 ± 0.0163 | -0.00022 ± 0.00050 | 0.26 ± 0.09 | 0.0555 ± 0.0085 | 0.0628 ± 0.0176 | -0.00050 ± 0.00052 | 0.01762 | 0.01383 | -0.000019 |
| curve+ewma 365 | **0.0601 ± 0.0076** | **0.0666 ± 0.0159** | -0.00037 ± 0.00050 | 0.29 ± 0.10 | 0.0552 ± 0.0084 | 0.0625 ± 0.0182 | -0.00052 ± 0.00052 | 0.01745 | 0.01383 | -0.000010 |

**Best tracker (ii, zones): curve+ewma 365**, Delta 0.0601 ± 0.0076 against 0.0631 for the long-run value: Delta^2 -0.00037 ± 0.00050 (-0.8 se). The all-years value (hindsight) has Delta 0.0604 (-0.00034 ± 0.00010 against the long-run value). Target (i): best curve+ewma 365, Delta 0.0552 ± 0.0084 (-0.00052 ± 0.00052 against the long-run value). Between-zone correlation of the errors (ii): 0.29 ± 0.10.

Year-to-year references (skew_steps.parquet, pooled over zones): one-year change sd sigma_D, the sd of cell values across years sigma_yr, and the se of one cell.

| cell | sigma_D ± se | separable from noise | 95% bound | sigma_yr | se of one cell |
|---|---|---|---|---|---|
| year | 0.0419 ± 0.0086 | yes | 0.0537 | 0.0342 | 0.0316 |
| season | 0.0692 ± 0.0072 | yes | 0.0803 | 0.0520 | 0.0552 |

**Delta per zone** (± se), 1/nu, target ii; zones pooled without MHKVL in the last row.

| zone | all-years | long-run | ewma 365 |
|---|---|---|---|
| CAPITL | 0.0375 ± 0.0167 | 0.0419 ± 0.0117 | 0.0395 ± 0.0152 |
| CENTRL | 0.0000 ± 0.0133 | 0.0000 ± 0.0141 | 0.0141 ± 0.0157 |
| DUNWOD | 0.0559 ± 0.0128 | 0.0573 ± 0.0143 | 0.0564 ± 0.0143 |
| GENESE | 0.0576 ± 0.0346 | 0.0598 ± 0.0351 | 0.0578 ± 0.0298 |
| HUDVL | 0.0813 ± 0.0147 | 0.0826 ± 0.0130 | 0.0803 ± 0.0146 |
| LONGIL | 0.0743 ± 0.0220 | 0.0762 ± 0.0208 | 0.0776 ± 0.0179 |
| MHKVL | 0.0553 ± 0.0156 | 0.0571 ± 0.0153 | 0.0550 ± 0.0138 |
| MILLWD | 0.0648 ± 0.0172 | 0.0695 ± 0.0144 | 0.0670 ± 0.0188 |
| NORTH | 0.0662 ± 0.0106 | 0.0684 ± 0.0103 | 0.0665 ± 0.0098 |
| NYC | 0.0832 ± 0.0209 | 0.0848 ± 0.0204 | 0.0866 ± 0.0182 |
| WEST | 0.0420 ± 0.0114 | 0.0523 ± 0.0079 | 0.0472 ± 0.0118 |
| total | 0.0772 ± 0.0202 | 0.0788 ± 0.0174 | 0.0754 ± 0.0180 |
| zones ex MHKVL | 0.0609 | 0.0637 | 0.0628 |

## Delta for g

Delta ± se (g units); best (ii) per column in bold. 'vs long-run': Delta^2 minus the long-run estimator's Delta^2 (zones; negative = better than the long-run value), paired over the same bootstrap replicates. rbar: between-zone correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2 over the all zones; se: half the 16-84% range of the bootstrap, the ratio being heavy-tailed). MSE, noise, cov: zones pooled. all-years is the fit on all 21 season-years (uses the future): its Delta is the sd of the 30-day parameter about the all-years value, the parameter's own spread on this time scale.

| estimator | (ii) zones | (ii) total | (ii) Delta^2 vs long-run | (ii) rbar | (i) zones | (i) total | (i) Delta^2 vs long-run | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| all-years | 0.0236 ± 0.0030 | 0.0263 ± 0.0098 | -0.00007 ± 0.00003 | 0.32 ± 0.08 | 0.0238 ± 0.0034 | 0.0288 ± 0.0095 | -0.00007 ± 0.00003 | 0.00354 | 0.00298 | 0.000000 |
| long-run | 0.0251 ± 0.0028 | **0.0275 ± 0.0095** | +0.00000 ± 0.00000 | 0.31 ± 0.08 | 0.0251 ± 0.0031 | 0.0298 ± 0.0091 | +0.00000 ± 0.00000 | 0.00361 | 0.00298 | 0.000000 |
| curve | 0.0265 ± 0.0027 | 0.0283 ± 0.0086 | +0.00008 ± 0.00005 | 0.27 ± 0.07 | 0.0268 ± 0.0030 | 0.0307 ± 0.0079 | +0.00008 ± 0.00005 | 0.00368 | 0.00298 | 0.000000 |
| season last yr | 0.0365 ± 0.0018 | 0.0362 ± 0.0060 | +0.00071 ± 0.00012 | 0.10 ± 0.04 | 0.0364 ± 0.0021 | 0.0376 ± 0.0060 | +0.00069 ± 0.00012 | 0.00431 | 0.00298 | 0.000000 |
| trail 90 | 0.0392 ± 0.0026 | 0.0484 ± 0.0079 | +0.00090 ± 0.00014 | 0.28 ± 0.06 | 0.0383 ± 0.0028 | 0.0484 ± 0.0071 | +0.00083 ± 0.00014 | 0.00450 | 0.00298 | 0.000011 |
| trail 180 | 0.0331 ± 0.0025 | 0.0406 ± 0.0075 | +0.00047 ± 0.00008 | 0.28 ± 0.06 | 0.0317 ± 0.0027 | 0.0409 ± 0.0069 | +0.00037 ± 0.00008 | 0.00407 | 0.00298 | 0.000006 |
| trail 365 | 0.0268 ± 0.0023 | 0.0301 ± 0.0085 | +0.00009 ± 0.00005 | 0.26 ± 0.07 | 0.0268 ± 0.0027 | 0.0321 ± 0.0077 | +0.00009 ± 0.00006 | 0.00369 | 0.00298 | 0.000003 |
| ewma 30 | 0.0385 ± 0.0023 | 0.0464 ± 0.0070 | +0.00086 ± 0.00012 | 0.26 ± 0.05 | 0.0360 ± 0.0019 | 0.0427 ± 0.0050 | +0.00067 ± 0.00010 | 0.00444 | 0.00298 | 0.000021 |
| ewma 60 | 0.0314 ± 0.0024 | 0.0390 ± 0.0075 | +0.00036 ± 0.00008 | 0.30 ± 0.06 | 0.0295 ± 0.0024 | 0.0375 ± 0.0062 | +0.00024 ± 0.00007 | 0.00395 | 0.00298 | 0.000011 |
| ewma 90 | 0.0286 ± 0.0025 | 0.0356 ± 0.0078 | +0.00019 ± 0.00007 | 0.32 ± 0.07 | 0.0272 ± 0.0027 | 0.0352 ± 0.0068 | +0.00011 ± 0.00007 | 0.00379 | 0.00298 | 0.000008 |
| ewma 180 | 0.0255 ± 0.0026 | 0.0314 ± 0.0084 | +0.00002 ± 0.00005 | 0.34 ± 0.08 | 0.0247 ± 0.0030 | 0.0324 ± 0.0077 | -0.00002 ± 0.00006 | 0.00362 | 0.00298 | 0.000004 |
| ewma 365 | **0.0239 ± 0.0028** | 0.0291 ± 0.0090 | -0.00006 ± 0.00004 | 0.35 ± 0.09 | 0.0235 ± 0.0033 | 0.0308 ± 0.0083 | -0.00008 ± 0.00005 | 0.00355 | 0.00298 | 0.000002 |
| curve+ewma 30 | 0.0392 ± 0.0023 | 0.0470 ± 0.0068 | +0.00090 ± 0.00013 | 0.25 ± 0.05 | 0.0365 ± 0.0019 | 0.0431 ± 0.0048 | +0.00070 ± 0.00011 | 0.00449 | 0.00298 | 0.000021 |
| curve+ewma 60 | 0.0323 ± 0.0025 | 0.0398 ± 0.0070 | +0.00041 ± 0.00010 | 0.28 ± 0.05 | 0.0303 ± 0.0024 | 0.0382 ± 0.0057 | +0.00029 ± 0.00009 | 0.00401 | 0.00298 | 0.000011 |
| curve+ewma 90 | 0.0296 ± 0.0025 | 0.0365 ± 0.0072 | +0.00025 ± 0.00009 | 0.29 ± 0.06 | 0.0281 ± 0.0026 | 0.0361 ± 0.0062 | +0.00016 ± 0.00008 | 0.00385 | 0.00298 | 0.000008 |
| curve+ewma 180 | 0.0267 ± 0.0027 | 0.0324 ± 0.0078 | +0.00008 ± 0.00008 | 0.30 ± 0.06 | 0.0259 ± 0.0029 | 0.0333 ± 0.0069 | +0.00004 ± 0.00008 | 0.00369 | 0.00298 | 0.000004 |
| curve+ewma 365 | 0.0252 ± 0.0028 | 0.0301 ± 0.0081 | +0.00001 ± 0.00007 | 0.31 ± 0.07 | 0.0248 ± 0.0031 | 0.0318 ± 0.0073 | -0.00001 ± 0.00007 | 0.00361 | 0.00298 | 0.000002 |

**Best tracker (ii, zones): ewma 365**, Delta 0.0239 ± 0.0028 against 0.0251 for the long-run value: Delta^2 -0.00006 ± 0.00004 (-1.3 se). The all-years value (hindsight) has Delta 0.0236 (-0.00007 ± 0.00003 against the long-run value). Target (i): best ewma 365, Delta 0.0235 ± 0.0033 (-0.00008 ± 0.00005 against the long-run value). Between-zone correlation of the errors (ii): 0.35 ± 0.09.

Year-to-year references (skew_steps.parquet, pooled over zones): one-year change sd sigma_D, the sd of cell values across years sigma_yr, and the se of one cell.

| cell | sigma_D ± se | separable from noise | 95% bound | sigma_yr | se of one cell |
|---|---|---|---|---|---|
| year | 0.0155 ± 0.0042 | no | 0.0211 | 0.0157 | 0.0145 |
| season | 0.0285 ± 0.0093 | no | 0.0406 | 0.0247 | 0.0290 |

**Delta per zone** (± se), g, target ii; zones pooled without MHKVL in the last row.

| zone | all-years | long-run | ewma 365 |
|---|---|---|---|
| CAPITL | 0.0086 ± 0.0064 | 0.0101 ± 0.0064 | 0.0085 ± 0.0062 |
| CENTRL | 0.0201 ± 0.0033 | 0.0205 ± 0.0030 | 0.0180 ± 0.0027 |
| DUNWOD | 0.0303 ± 0.0062 | 0.0311 ± 0.0062 | 0.0314 ± 0.0068 |
| GENESE | 0.0282 ± 0.0038 | 0.0287 ± 0.0035 | 0.0293 ± 0.0031 |
| HUDVL | 0.0284 ± 0.0066 | 0.0307 ± 0.0059 | 0.0302 ± 0.0060 |
| LONGIL | 0.0361 ± 0.0077 | 0.0368 ± 0.0075 | 0.0371 ± 0.0075 |
| MHKVL | 0.0000 ± 0.0051 | 0.0000 ± 0.0053 | 0.0000 ± 0.0049 |
| MILLWD | 0.0000 ± 0.0049 | 0.0000 ± 0.0071 | 0.0000 ± 0.0052 |
| NORTH | 0.0397 ± 0.0085 | 0.0419 ± 0.0086 | 0.0370 ± 0.0079 |
| NYC | 0.0187 ± 0.0109 | 0.0202 ± 0.0106 | 0.0207 ± 0.0112 |
| WEST | 0.0170 ± 0.0064 | 0.0178 ± 0.0063 | 0.0160 ± 0.0073 |
| total | 0.0263 ± 0.0098 | 0.0275 ± 0.0095 | 0.0291 ± 0.0090 |
| zones ex MHKVL | 0.0249 | 0.0264 | 0.0252 |

## Robustness to the noise estimate

Delta (zones / total) by noise method: local centring with windows of 61, 121 and 241 days (a longer window leaves more slow variation in the 'noise', lowering Delta), and the bias study's quadratic slow part over lags 15-90. Target ii unless marked.

| parameter | noise method | all-years | long-run | ewma 365 | long-run, target i |
|---|---|---|---|---|---|
| 1/nu | local 61 | 0.0604 ± 0.0084 / 0.0772 | 0.0631 ± 0.0075 / 0.0788 | 0.0621 ± 0.0080 / 0.0754 | 0.0598 ± 0.0088 / 0.0765 |
| 1/nu | local 121 | 0.0563 ± 0.0081 / 0.0706 | 0.0593 ± 0.0071 / 0.0723 | 0.0582 ± 0.0078 / 0.0688 | 0.0477 ± 0.0122 / 0.0563 |
| 1/nu | local 241 | 0.0458 ± 0.0079 / 0.0555 | 0.0495 ± 0.0067 / 0.0577 | 0.0483 ± 0.0074 / 0.0534 | 0.0086 ± 0.0200 / 0.0000 |
| 1/nu | quadratic | 0.0600 ± 0.0101 / 0.0795 | 0.0628 ± 0.0091 / 0.0810 | 0.0617 ± 0.0095 / 0.0778 | 0.0620 ± 0.0119 / 0.0823 |
| g | local 61 | 0.0236 ± 0.0030 / 0.0263 | 0.0251 ± 0.0028 / 0.0275 | 0.0239 ± 0.0028 / 0.0291 | 0.0251 ± 0.0031 / 0.0298 |
| g | local 121 | 0.0183 ± 0.0021 / 0.0090 | 0.0201 ± 0.0021 / 0.0121 | 0.0188 ± 0.0020 / 0.0156 | 0.0164 ± 0.0032 / 0.0000 |
| g | local 241 | 0.0182 ± 0.0028 / 0.0029 | 0.0200 ± 0.0027 / 0.0087 | 0.0187 ± 0.0023 / 0.0131 | 0.0145 ± 0.0053 / 0.0000 |
| g | quadratic | 0.0271 ± 0.0049 / 0.0354 | 0.0283 ± 0.0045 / 0.0363 | 0.0273 ± 0.0046 / 0.0375 | 0.0319 ± 0.0064 / 0.0449 |

## Synthetic check

30 replicates (seeds 20261222..20261251), 11 series, season-years 2005-2025 hourly SkewT(0, 1, nu_t, g_t): 1/nu_t = 0.13 + 0.025 cos(season) + AR(1) (time constant 180 days, sd 0.03), g_t = 0.01 + AR(1) (365 days, sd 0.015), slow parts correlated 0.4 across series; Gaussian copula with a daily common AR(1) part (weight 0.4, phi 0.5) and hourly AR(1) (0.9), innovations correlated 0.3 across series. Not standardised (so the truth is exactly the generating parameter; standardising per season-year cell, as the data are, shrinks the variation of the observable 1/nu to about 0.6-0.7 of the generating one). Reference = the true time-average parameters. Recovered: the noise-corrected Delta^2 (local, 61 days; no access to the truth), pooled over series; exact: mean (estimate - true parameter)^2 on the same days. Mean over replicates ± se of the mean; boot se: rms of the year-bootstrap se (100 replicates each) against the sd of the recovered Delta^2 over replicates.

| parameter | estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | sd over replicates | rms boot se | exact rbar | recovered rbar (median) |
|---|---|---|---|---|---|---|---|---|---|
| 1/nu | all-years | i | 0.0358 | 0.0368 | +0.000067 ± 0.000244 | 0.001362 | 0.001290 | 0.537 | 0.722 |
| 1/nu | all-years | ii | 0.0351 | 0.0360 | +0.000065 ± 0.000099 | 0.000588 | 0.000681 | 0.540 | 0.582 |
| 1/nu | long-run | i | 0.0376 | 0.0398 | +0.000168 ± 0.000242 | 0.001366 | 0.001293 | 0.500 | 0.629 |
| 1/nu | long-run | ii | 0.0370 | 0.0392 | +0.000166 ± 0.000094 | 0.000597 | 0.000696 | 0.501 | 0.500 |
| 1/nu | curve | i | 0.0422 | 0.0437 | +0.000131 ± 0.000239 | 0.001402 | 0.001304 | 0.258 | 0.306 |
| 1/nu | curve | ii | 0.0413 | 0.0429 | +0.000133 ± 0.000099 | 0.000648 | 0.000709 | 0.259 | 0.285 |
| 1/nu | trail 90 | i | 0.0726 | 0.0719 | -0.000109 ± 0.000228 | 0.001545 | 0.001283 | 0.076 | 0.082 |
| 1/nu | trail 90 | ii | 0.0739 | 0.0732 | -0.000114 ± 0.000093 | 0.001014 | 0.000740 | 0.099 | 0.097 |
| 1/nu | ewma 60 | i | 0.0554 | 0.0549 | -0.000055 ± 0.000225 | 0.001356 | 0.001221 | 0.135 | 0.146 |
| 1/nu | ewma 60 | ii | 0.0566 | 0.0560 | -0.000071 ± 0.000079 | 0.000677 | 0.000588 | 0.160 | 0.162 |
| 1/nu | ewma 365 | i | 0.0384 | 0.0393 | +0.000071 ± 0.000243 | 0.001356 | 0.001265 | 0.420 | 0.549 |
| 1/nu | ewma 365 | ii | 0.0385 | 0.0394 | +0.000070 ± 0.000091 | 0.000577 | 0.000654 | 0.424 | 0.436 |
| g | all-years | i | 0.0148 | 0.0153 | +0.000014 ± 0.000030 | 0.000158 | 0.000149 | 0.386 | 0.280 |
| g | all-years | ii | 0.0146 | 0.0148 | +0.000005 ± 0.000016 | 0.000091 | 0.000092 | 0.386 | 0.403 |
| g | long-run | i | 0.0158 | 0.0168 | +0.000031 ± 0.000030 | 0.000162 | 0.000150 | 0.366 | 0.267 |
| g | long-run | ii | 0.0157 | 0.0164 | +0.000023 ± 0.000017 | 0.000094 | 0.000095 | 0.366 | 0.311 |
| g | curve | i | 0.0194 | 0.0201 | +0.000031 ± 0.000030 | 0.000169 | 0.000155 | 0.284 | 0.222 |
| g | curve | ii | 0.0191 | 0.0197 | +0.000022 ± 0.000017 | 0.000100 | 0.000101 | 0.286 | 0.217 |
| g | trail 90 | i | 0.0298 | 0.0302 | +0.000023 ± 0.000026 | 0.000159 | 0.000140 | 0.073 | 0.061 |
| g | trail 90 | ii | 0.0299 | 0.0304 | +0.000029 ± 0.000012 | 0.000099 | 0.000094 | 0.077 | 0.077 |
| g | ewma 60 | i | 0.0220 | 0.0226 | +0.000025 ± 0.000025 | 0.000146 | 0.000130 | 0.089 | 0.078 |
| g | ewma 60 | ii | 0.0222 | 0.0227 | +0.000023 ± 0.000009 | 0.000073 | 0.000078 | 0.094 | 0.089 |
| g | ewma 365 | i | 0.0144 | 0.0155 | +0.000032 ± 0.000029 | 0.000160 | 0.000143 | 0.280 | 0.136 |
| g | ewma 365 | ii | 0.0145 | 0.0153 | +0.000024 ± 0.000014 | 0.000085 | 0.000086 | 0.280 | 0.173 |

Run time: 432 s (synthetic check 404 s).
