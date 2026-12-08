# Year-to-year uncertainty of the error-model parameters (NYISO zones)

Day-ahead errors from results/nyiso_errors (2015-01-01 to 2025-12-31, 4007 days, 11 zones). Parameters per (zone, period, year, hour block). se: 200 Poisson bootstrap replicates over single days (seed 20261131) times sqrt of the variance factor from the day-to-day autocorrelation (next section). tau: sd of the parameter across years for the same period and block; dsd: sd of its change from one year to the next; both net of sampling noise. se: rms sampling se of one period-year. b = bias/sd; log_s = log(sd/load); inv_nu = 1/nu of the Student-t by maximum likelihood (errors standardised per cell); inv_nu_k = 1/nu of the Student-t with the measured excess kurtosis; rho per zone pair. Pooled over zones (55 pairs for rho) unless stated.

## Sampling se from the day-to-day autocorrelation

Each estimate is, to first order, a mean over its days of a daily influence value (nyiso_params.influence: the daily mean of z for b, of (z^2 - 1)/2 for log_s, z^3 and z^4 terms for skew and exkurt, z_i z_j for rho, the day's log-likelihood slope in 1/nu at the cell's MLE for inv_nu; inv_nu_sum is that slope summed over zones, used for 1/nu pooled over zones; inv_nu_k uses exkurt's). Its autocorrelation r_k at day lags k is pooled over all years and zones (pairs), from series centred within season-year cells, with the seasonal shape shared by all years (3 harmonics of the day of year) removed. tau_int = 1 + 2 sum_(k<=M) r_k, with Sokal's window: M is the smallest lag with M >= 5 tau_int(M), capped at 30 days. se of tau_int: 200 resamples of the 11 calendar years.

The se of a cell of n days is the 1-day bootstrap se times sqrt(f(n) / (1 - f(n)/n)), f(n) = 1 + 2 sum_(k<=min(M, n-1)) (1 - k/n) r_k: f(n)/n is the variance of a mean of n correlated days in units of one day's, and 1 - f(n)/n corrects the 1-day bootstrap, which resamples days centred on the cell's own mean. The same r_k serve month cells (~30 days), which are too short to estimate r_k in.

Centring within cells of n days biases each r_k by about -f/n (the variance of the cell mean). tau_int uses r_k corrected to first order, r_k = r_raw (1 - f/n) + f/n; 'raw' is without the correction, 'first r <= 0' sums up to the first non-positive r_k instead of Sokal's window. 'bias per lag' is f/n for season-year cells (n = mean days per cell).

| parameter | tau_int | se | M (days) | raw | first r <= 0 | bias per lag f/n | r_1 | r_2 | r_3 | r_5 | r_7 | r_14 | r_21 | r_30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | 2.09 | 0.21 | 11 | 1.67 | 2.16 | 0.023 | 0.405 | 0.101 | 0.034 | 0.018 | -0.023 | 0.031 | 0.021 | -0.009 |
| log_s | 2.34 | 0.42 | 12 | 1.79 | 2.58 | 0.025 | 0.289 | 0.093 | 0.058 | 0.036 | 0.032 | 0.016 | 0.002 | 0.001 |
| skew | 1.18 | 0.14 | 6 | 1.03 | 1.22 | 0.013 | 0.109 | -0.001 | -0.018 | 0.007 | 0.002 | 0.004 | -0.004 | -0.001 |
| exkurt | 1.57 | 0.43 | 8 | 1.29 | 1.48 | 0.017 | 0.043 | 0.080 | 0.060 | 0.014 | 0.019 | 0.045 | 0.001 | 0.018 |
| rho | 1.61 | 0.09 | 9 | 1.39 | 1.63 | 0.018 | 0.232 | 0.031 | 0.012 | 0.015 | 0.013 | 0.010 | 0.003 | 0.003 |
| inv_nu | 3.12 | 0.32 | 16 | 2.12 | 3.60 | 0.033 | 0.271 | 0.111 | 0.091 | 0.069 | 0.060 | 0.038 | 0.012 | 0.019 |
| inv_nu_sum | 6.27 | 0.75 | 30 (cap) | 2.98 | 6.27 | 0.062 | 0.393 | 0.207 | 0.183 | 0.149 | 0.117 | 0.078 | 0.065 | 0.007 |

**tau_int by 4-h block** (± se)

| parameter | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| b | 1.82 ± 0.09 | 2.06 ± 0.22 | 1.92 ± 0.12 | 1.71 ± 0.12 | 1.72 ± 0.16 | 1.84 ± 0.12 | 2.09 ± 0.21 |
| log_s | 1.87 ± 0.46 | 1.91 ± 0.42 | 2.04 ± 0.13 | 1.87 ± 0.21 | 1.79 ± 0.16 | 1.76 ± 0.13 | 2.34 ± 0.42 |
| skew | 1.13 ± 0.16 | 1.08 ± 0.14 | 1.10 ± 0.08 | 1.02 ± 0.09 | 1.14 ± 0.16 | 1.09 ± 0.14 | 1.18 ± 0.14 |
| exkurt | 1.89 ± 0.64 | 1.73 ± 0.37 | 1.66 ± 0.44 | 1.56 ± 0.32 | 1.57 ± 0.25 | 1.56 ± 0.31 | 1.57 ± 0.43 |
| rho | 1.32 ± 0.11 | 1.43 ± 0.10 | 1.33 ± 0.07 | 1.30 ± 0.05 | 1.30 ± 0.08 | 1.37 ± 0.06 | 1.61 ± 0.09 |
| inv_nu | 2.38 ± 0.43 | 2.33 ± 0.36 | 1.67 ± 0.09 | 1.58 ± 0.11 | 2.00 ± 0.14 | 1.98 ± 0.17 | 3.12 ± 0.32 |
| inv_nu_sum | 6.24 ± 2.14 | 3.57 ± 1.43 | 1.78 ± 0.29 | 1.74 ± 0.33 | 2.76 ± 0.23 | 2.73 ± 0.35 | 6.27 ± 0.75 |

**rms se of one cell, whole day**: 1-day bootstrap; autocorrelation-based (used throughout); 7-day block bootstrap (previously used). In month cells the 7-day bootstrap has only 4-5 blocks.

| parameter | season 1-day | season ACF | season 7-day | month 1-day | month ACF | month 7-day |
|---|---|---|---|---|---|---|
| b | 0.1008 | 0.1469 | 0.1429 | 0.1674 | 0.2480 | 0.2645 |
| log_s | 0.0731 | 0.1121 | 0.0977 | 0.1007 | 0.1547 | 0.1406 |
| skew | 0.3941 | 0.4309 | 0.4424 | 0.3879 | 0.4296 | 0.4359 |
| exkurt | 2.8222 | 3.5380 | 3.0266 | 1.8428 | 2.3177 | 2.0211 |
| inv_nu_k | 0.0293 | 0.0367 | 0.0343 | 0.0378 | 0.0475 | 0.0416 |
| inv_nu | 0.0381 | 0.0669 | 0.0482 | 0.0596 | 0.1032 | 0.0693 |
| rho | 0.0639 | 0.0815 | 0.0788 | 0.0978 | 0.1261 | 0.1193 |

## Parameter uncertainty by season, whole day

Per parameter and season: median over zones of the mean value; raw (rms over zones), tau and dsd pooled over zones (sqrt of the mean unclipped variance); median se. Years per cell in the last column.

| parameter | season | mean | raw | tau | dsd | se (one year) | years |
|---|---|---|---|---|---|---|---|
| b | winter | 0.903 | 0.463 | 0.439 | 0.352 | 0.129 | 11 |
| b | spring | 0.591 | 0.383 | 0.359 | 0.303 | 0.123 | 11 |
| b | summer | 0.503 | 0.379 | 0.353 | 0.222 | 0.128 | 11 |
| b | autumn | 0.990 | 0.374 | 0.335 | 0.311 | 0.149 | 11 |
| log_s | winter | -3.356 | 0.180 | 0.154 | 0.132 | 0.084 | 11 |
| log_s | spring | -3.082 | 0.139 | 0.101 | 0.069 | 0.093 | 11 |
| log_s | summer | -3.155 | 0.151 | 0.110 | 0.073 | 0.100 | 11 |
| log_s | autumn | -3.314 | 0.173 | 0.091 | 0.114 | 0.137 | 11 |
| skew | winter | -0.057 | 0.509 | 0.414 | 0.565 | 0.259 | 11 |
| skew | spring | 0.002 | 0.526 | 0.369 | 0.454 | 0.327 | 11 |
| skew | summer | -0.328 | 0.721 | 0.611 | 0.736 | 0.329 | 11 |
| skew | autumn | 0.280 | 1.123 | 0.945 | 1.349 | 0.511 | 11 |
| exkurt | winter | 1.457 | 2.738 | 2.043 | 3.239 | 0.715 | 11 |
| exkurt | spring | 2.419 | 1.921 | 0.514 | 0.687 | 1.070 | 11 |
| exkurt | summer | 2.881 | 3.622 | 2.685 | 3.712 | 1.901 | 11 |
| exkurt | autumn | 4.591 | 10.386 | 8.394 | 12.477 | 5.304 | 11 |
| inv_nu_k | winter | 0.101 | 0.057 | 0.044 | 0.042 | 0.032 | 11 |
| inv_nu_k | spring | 0.139 | 0.044 | 0.030 | 0.029 | 0.030 | 11 |
| inv_nu_k | summer | 0.142 | 0.040 | 0.019 | 0.000 | 0.035 | 11 |
| inv_nu_k | autumn | 0.143 | 0.057 | 0.039 | 0.058 | 0.042 | 11 |
| inv_nu | winter | 0.124 | 0.081 | 0.045 | 0.000 | 0.065 | 11 |
| inv_nu | spring | 0.186 | 0.068 | 0.013 | 0.000 | 0.066 | 11 |
| inv_nu | summer | 0.192 | 0.072 | 0.024 | 0.000 | 0.066 | 11 |
| inv_nu | autumn | 0.187 | 0.090 | 0.061 | 0.093 | 0.067 | 11 |
| rho | winter | 0.337 | 0.118 | 0.089 | 0.100 | 0.080 | 11 |
| rho | spring | 0.232 | 0.108 | 0.071 | 0.094 | 0.081 | 11 |
| rho | summer | 0.229 | 0.118 | 0.089 | 0.080 | 0.078 | 11 |
| rho | autumn | 0.279 | 0.135 | 0.101 | 0.149 | 0.089 | 11 |

## Spread over zones of tau (seasons pooled, whole day)

tau per zone, pooled over the four seasons. Shows whether one tau serves all zones.

| zone | b | log_s | skew | exkurt | inv_nu_k | inv_nu |
|---|---|---|---|---|---|---|
| WEST | 0.260 | 0.045 | 0.543 | 5.685 | 0.039 | 0.031 |
| GENESE | 0.238 | 0.110 | 0.910 | 7.518 | 0.033 | 0.059 |
| CENTRL | 0.314 | 0.145 | 0.839 | 7.531 | 0.031 | 0.040 |
| NORTH | 0.355 | 0.216 | 0.788 | 5.321 | 0.033 | 0.075 |
| MHKVL | 0.942 | 0.106 | 0.287 | 1.228 | 0.055 | 0.064 |
| CAPITL | 0.320 | 0.090 | 0.279 | 1.992 | 0.035 | 0.040 |
| HUDVL | 0.197 | 0.081 | 0.708 | 4.353 | 0.035 | 0.055 |
| MILLWD | 0.147 | 0.125 | 0.515 | 2.962 | 0.040 | 0.019 |
| DUNWOD | 0.203 | 0.117 | 0.556 | 2.384 | 0.021 | 0.000 |
| NYC | 0.262 | 0.107 | 0.513 | 1.092 | 0.000 | 0.000 |
| LONGIL | 0.165 | 0.022 | 0.616 | 3.439 | 0.028 | 0.037 |

## Hour of day

Median over zones of the parameter's mean over years, by season and 4-h block (local time, hour beginning), and tau pooled over zones. Differences between blocks larger than tau mean the distribution depends on the hour.

**b** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 1.038 (0.451) | 1.174 (0.434) | 0.851 (0.572) | 0.711 (0.531) | 1.239 (0.404) | 1.106 (0.473) |
| spring | 0.941 (0.443) | 1.024 (0.429) | 0.547 (0.420) | 0.505 (0.434) | 0.558 (0.348) | 0.613 (0.356) |
| summer | 0.625 (0.390) | 0.744 (0.416) | 0.513 (0.450) | 0.410 (0.377) | 0.473 (0.339) | 0.442 (0.336) |
| autumn | 0.948 (0.440) | 1.093 (0.397) | 0.965 (0.381) | 0.907 (0.378) | 1.186 (0.309) | 1.010 (0.387) |

**log_s** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | -3.597 (0.154) | -3.570 (0.145) | -3.272 (0.227) | -3.148 (0.229) | -3.450 (0.156) | -3.564 (0.142) |
| spring | -3.404 (0.125) | -3.387 (0.090) | -3.084 (0.168) | -2.952 (0.169) | -3.012 (0.091) | -3.267 (0.122) |
| summer | -3.388 (0.155) | -3.368 (0.128) | -3.233 (0.172) | -3.047 (0.141) | -3.055 (0.119) | -3.226 (0.133) |
| autumn | -3.549 (0.189) | -3.527 (0.164) | -3.246 (0.185) | -3.113 (0.156) | -3.533 (0.092) | -3.563 (0.112) |

**skew** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.144 (0.491) | -0.058 (0.493) | -0.092 (0.445) | -0.064 (0.377) | -0.091 (0.505) | 0.144 (0.548) |
| spring | 0.139 (0.577) | 0.084 (0.582) | 0.006 (0.425) | 0.025 (0.403) | 0.003 (0.364) | 0.039 (0.550) |
| summer | 0.048 (0.536) | 0.086 (0.541) | -0.091 (0.468) | -0.313 (0.609) | -0.476 (0.476) | -0.379 (0.578) |
| autumn | 0.466 (1.411) | 0.484 (1.240) | 0.093 (0.801) | 0.160 (0.787) | 0.119 (0.942) | 0.016 (0.939) |

**exkurt** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.366 (4.132) | 1.067 (2.120) | 0.691 (1.668) | 0.158 (0.906) | 0.653 (1.584) | 0.696 (3.182) |
| spring | 1.826 (1.989) | 1.251 (2.486) | 0.940 (1.808) | 0.789 (0.897) | 1.341 (0.970) | 2.007 (1.495) |
| summer | 0.997 (1.654) | 1.285 (2.599) | 1.204 (1.965) | 1.283 (3.071) | 1.792 (1.781) | 1.495 (2.411) |
| autumn | 4.600 (9.893) | 4.637 (9.585) | 1.693 (5.327) | 1.737 (4.957) | 2.923 (4.560) | 2.632 (5.068) |

**inv_nu_k** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.042 (0.018) | 0.066 (0.040) | 0.068 (0.030) | 0.031 (0.029) | 0.063 (0.045) | 0.057 (0.047) |
| spring | 0.107 (0.022) | 0.095 (0.023) | 0.078 (0.014) | 0.079 (0.000) | 0.096 (0.030) | 0.108 (0.038) |
| summer | 0.083 (0.000) | 0.066 (0.022) | 0.081 (0.017) | 0.085 (0.032) | 0.095 (0.032) | 0.088 (0.039) |
| autumn | 0.105 (0.043) | 0.116 (0.050) | 0.083 (0.032) | 0.069 (0.048) | 0.102 (0.038) | 0.116 (0.041) |

**inv_nu** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.064 (0.000) | 0.069 (0.029) | 0.085 (0.025) | 0.036 (0.000) | 0.078 (0.041) | 0.067 (0.024) |
| spring | 0.152 (0.000) | 0.127 (0.000) | 0.098 (0.014) | 0.088 (0.000) | 0.137 (0.019) | 0.150 (0.041) |
| summer | 0.120 (0.000) | 0.088 (0.000) | 0.095 (0.000) | 0.112 (0.046) | 0.144 (0.042) | 0.128 (0.051) |
| autumn | 0.148 (0.075) | 0.137 (0.081) | 0.112 (0.050) | 0.091 (0.064) | 0.138 (0.060) | 0.151 (0.063) |

**rho** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.340 (0.091) | 0.364 (0.125) | 0.285 (0.097) | 0.330 (0.084) | 0.365 (0.105) | 0.378 (0.113) |
| spring | 0.192 (0.068) | 0.228 (0.080) | 0.221 (0.079) | 0.241 (0.079) | 0.255 (0.080) | 0.200 (0.084) |
| summer | 0.252 (0.118) | 0.260 (0.094) | 0.205 (0.082) | 0.185 (0.093) | 0.249 (0.085) | 0.277 (0.087) |
| autumn | 0.235 (0.159) | 0.276 (0.130) | 0.232 (0.116) | 0.269 (0.114) | 0.341 (0.125) | 0.288 (0.122) |

## By calendar month, whole day

tau pooled over zones (pairs for rho), and the median mean in brackets.

| month | years | b | log_s | skew | exkurt | inv_nu_k | inv_nu | rho |
|---|---|---|---|---|---|---|---|---|
| 1 | 11 | 0.376 (1.202) | 0.154 (-3.470) | 0.408 (0.091) | 3.351 (1.199) | 0.046 (0.067) | 0.000 (0.083) | 0.105 (0.377) |
| 2 | 11 | 0.452 (1.022) | 0.191 (-3.428) | 0.365 (-0.049) | 0.817 (0.948) | 0.043 (0.073) | 0.000 (0.102) | 0.096 (0.371) |
| 3 | 11 | 0.511 (0.664) | 0.164 (-3.271) | 0.410 (0.046) | 0.865 (1.194) | 0.039 (0.094) | 0.000 (0.116) | 0.085 (0.313) |
| 4 | 11 | 0.444 (0.725) | 0.134 (-3.191) | 0.368 (0.097) | 2.017 (1.280) | 0.040 (0.079) | 0.000 (0.127) | 0.064 (0.294) |
| 5 | 11 | 0.384 (0.648) | 0.125 (-3.070) | 0.576 (0.023) | 1.651 (1.783) | 0.028 (0.122) | 0.000 (0.143) | 0.064 (0.243) |
| 6 | 11 | 0.430 (0.558) | 0.128 (-3.085) | 0.383 (-0.032) | 0.971 (1.211) | 0.024 (0.090) | 0.000 (0.140) | 0.088 (0.184) |
| 7 | 11 | 0.294 (0.419) | 0.132 (-3.055) | 0.373 (-0.389) | 1.687 (1.592) | 0.023 (0.108) | 0.000 (0.154) | 0.102 (0.247) |
| 8 | 11 | 0.407 (0.473) | 0.122 (-3.231) | 0.649 (-0.475) | 3.287 (2.287) | 0.035 (0.115) | 0.000 (0.171) | 0.061 (0.218) |
| 9 | 11 | 0.416 (0.663) | 0.182 (-3.235) | 0.414 (0.212) | 1.589 (1.167) | 0.026 (0.095) | 0.000 (0.119) | 0.127 (0.273) |
| 10 | 11 | 0.375 (0.891) | 0.125 (-3.328) | 0.332 (0.284) | 1.331 (1.835) | 0.035 (0.107) | 0.000 (0.154) | 0.075 (0.239) |
| 11 | 11 | 0.407 (1.121) | 0.137 (-3.453) | 0.229 (0.166) | 1.101 (1.457) | 0.037 (0.093) | 0.000 (0.127) | 0.074 (0.268) |
| 12 | 11 | 0.434 (1.041) | 0.145 (-3.324) | 0.813 (0.196) | 4.760 (2.842) | 0.043 (0.115) | 0.040 (0.164) | 0.132 (0.355) |

## Neighbouring months

Per zone and month, the mean over the 11 years of the month-year values (whole day); its se is raw/sqrt(years). Distance between month m and m+1: rms over zones of (difference / combined se); about 1 means the two months cannot be distinguished. 'mean' rows: median over zones of the monthly mean.

| parameter | 1-2 | 2-3 | 3-4 | 4-5 | 5-6 | 6-7 | 7-8 | 8-9 | 9-10 | 10-11 | 11-12 | 12-1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b distance | 1.4 | 1.2 | 0.5 | 1.0 | 1.0 | 1.1 | 0.8 | 1.2 | 2.0 | 1.4 | 0.9 | 1.5 |
| b mean (month m) | 1.202 | 1.022 | 0.664 | 0.725 | 0.648 | 0.558 | 0.419 | 0.473 | 0.663 | 0.891 | 1.121 | 1.041 |
| log_s distance | 1.2 | 1.7 | 1.4 | 1.5 | 1.3 | 0.7 | 1.8 | 0.7 | 2.4 | 2.0 | 1.9 | 1.4 |
| log_s mean (month m) | -3.470 | -3.428 | -3.271 | -3.191 | -3.070 | -3.085 | -3.055 | -3.231 | -3.235 | -3.328 | -3.453 | -3.324 |
| inv_nu distance | 0.8 | 0.8 | 0.8 | 1.5 | 1.3 | 0.9 | 0.5 | 1.4 | 1.3 | 1.1 | 1.1 | 1.7 |
| inv_nu mean (month m) | 0.083 | 0.102 | 0.116 | 0.127 | 0.143 | 0.140 | 0.154 | 0.171 | 0.119 | 0.154 | 0.127 | 0.164 |
| rho distance | 0.8 | 1.5 | 0.9 | 1.4 | 1.2 | 1.2 | 1.0 | 0.9 | 1.5 | 1.0 | 1.6 | 0.9 |
| rho mean (month m) | 0.377 | 0.371 | 0.313 | 0.294 | 0.243 | 0.184 | 0.247 | 0.218 | 0.273 | 0.239 | 0.268 | 0.355 |

## Sampling error against year-to-year variation

rms se over rms tau (zones and seasons pooled, whole day); below 1: one season of data is more precise than the parameter is stable.

| parameter | se / tau |
|---|---|
| b | 0.39 |
| log_s | 0.96 |
| skew | 0.69 |
| exkurt | 0.78 |
| inv_nu_k | 1.07 |
| inv_nu | 1.65 |
| rho | 0.92 |

## Reblocking: se against bootstrap block length (comparison)

rms bootstrap se (whole day) by the length L of the resampled runs of consecutive days, against the autocorrelation-based se (last row). The block bootstrap agrees with it up to L of about a week; for longer blocks it also picks up drift within the season, and season-year cells (~90 days) hold few blocks.

| L (days) | b (one season-year) | log_s (one season-year) | skew (one season-year) | exkurt (one season-year) | inv_nu_k (one season-year) | inv_nu (one season-year) | rho (one season-year) | inv_nu (pooled over years, per zone) | inv_nu (pooled over years and zones) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.0993 | 0.0711 | 0.3903 | 2.8426 | 0.0292 | 0.0382 | 0.0634 | 0.0130 | 0.0066 |
| 2 | 0.1189 | 0.0816 | 0.4210 | 2.9450 | 0.0313 | 0.0424 | 0.0708 | 0.0145 | 0.0076 |
| 3 | 0.1269 | 0.0861 | 0.4243 | 2.9807 | 0.0322 | 0.0440 | 0.0732 | 0.0151 | 0.0077 |
| 5 | 0.1382 | 0.0917 | 0.4342 | 3.0090 | 0.0332 | 0.0465 | 0.0764 | 0.0163 | 0.0088 |
| 7 | 0.1429 | 0.0977 | 0.4424 | 3.0266 | 0.0343 | 0.0482 | 0.0788 | 0.0169 | 0.0093 |
| 10 | 0.1540 | 0.1021 | 0.4457 | 3.0180 | 0.0351 | 0.0498 | 0.0814 | 0.0179 | 0.0102 |
| 14 | 0.1612 | 0.1095 | 0.4462 | 3.0776 | 0.0360 | 0.0523 | 0.0850 | 0.0187 | 0.0109 |
| 21 | 0.1879 | 0.1172 | 0.4399 | 2.9577 | 0.0369 | 0.0545 | 0.0873 | 0.0203 | 0.0124 |
| 30 | 0.2085 | 0.1276 | 0.4328 | 2.9035 | 0.0382 | 0.0559 | 0.0918 | 0.0213 | 0.0134 |
| 45 | 0.2274 | 0.1340 | 0.4361 | 2.9037 | 0.0379 | 0.0553 | 0.0961 | 0.0229 | 0.0146 |
| 60 | 0.2188 | 0.1258 | 0.4151 | 2.8720 | 0.0361 | 0.0528 | 0.0881 | 0.0227 | 0.0144 |
| ACF | 0.1469 | 0.1121 | 0.4309 | 3.5380 | 0.0367 | 0.0669 | 0.0815 | 0.0223 | 0.0154 |

## Seasonal curve and year-to-year departures

Per (zone, parameter, block): a harmonic regression theta(m) = c + sum_(h<=H) a_h cos(h t) + b_h sin(h t), t = 2 pi (m - 0.5)/12, through the month-year estimates of all 11 years (132 values), weighted by 1/(se^2 + sigma_yr^2) with the autocorrelation-based se, sigma_yr re-estimated each iteration. Departure d = month-year value - curve. sigma_yr^2 = sum d^2 / (n - p) - mean se^2: the variance of the departures net of sampling noise. The curve's se is a jackknife over years (a year's months are left out together, as their departures are correlated).

**Number of harmonics.** For each H the curve is refitted leaving out one year at a time and that year's 12 months predicted. H is the smallest whose mean squared prediction error (over zones and left-out years) is within one se of the best H's (one-se rule; se of the mean over zones of the paired difference). Q = sum_m dbar_m^2 / var(dbar_m), dbar_m the mean departure of month m over years and var(dbar_m) = (sigma_yr^2 + mean se_m^2)/years, summed over zones, is a second check: about chi2 with zones x (12 - p) df if the curve fits. Correlation between a year's months, and between zones, makes Q more variable than that, so its p-value is only a guide. Columns H = h: mean over zones of the leave-one-year-out error minus the best H's (its se). Whole day:

| parameter | H=0: cv − best (se) | H=1: cv − best (se) | H=2: cv − best (se) | H=3: cv − best (se) | H=4: cv − best (se) | chosen H | Q/df at chosen H | p |
|---|---|---|---|---|---|---|---|---|
| b | 0.042 (0.01) | 0.0088 (0.007) | 0.00041 (0.001) | 0 (0) | 0.0015 (0.001) | 2 | 0.83 | 0.85 |
| log_s | 0.023 (0.007) | 0.0011 (0.001) | 0.0009 (0.0006) | 0.00071 (0.0003) | 0 (0) | 1 | 1.61 | 0.0001 |
| skew | 0.046 (0.02) | 0.028 (0.009) | 0.0071 (0.004) | 0 (0) | 1.6e-05 (0.003) | 3 | 1.49 | 0.01 |
| exkurt | 0.072 (0.04) | 0.0029 (0.02) | 0 (0) | 0.015 (0.02) | 0.077 (0.06) | 1 | 1.21 | 0.075 |
| inv_nu_k | 0.0001 (9e-05) | 0 (0) | 5.4e-05 (2e-05) | 8.1e-05 (3e-05) | 0.00017 (4e-05) | 1 | 1.56 | 0.00028 |
| inv_nu | 0 (0) | 0.00023 (9e-05) | 0.00028 (0.0001) | 0.00038 (0.0002) | 0.00066 (0.0002) | 0 | 2.03 | 1.6e-10 |
| rho | 0.0028 (0.0006) | 0.00049 (0.0002) | 0 (0) | 0.00019 (5e-05) | 0.00056 (7e-05) | 2 | 1.21 | 0.0027 |

**Chosen H by block**

| parameter | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| b | 2 | 2 | 2 | 2 | 3 | 2 | 2 |
| log_s | 2 | 4 | 2 | 2 | 1 | 4 | 1 |
| skew | 0 | 0 | 0 | 3 | 3 | 3 | 3 |
| exkurt | 3 | 3 | 1 | 1 | 0 | 0 | 1 |
| inv_nu_k | 3 | 3 | 1 | 1 | 1 | 0 | 1 |
| inv_nu | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| rho | 2 | 2 | 0 | 1 | 1 | 2 | 2 |

**Year-to-year variation around the curve, whole day.** Pooled over zones (pairs for rho): sigma_yr = sqrt(mean s2); raw = rms departure; se = rms se of one month-year; curve se = rms over months of the curve's se. Persistence: correlation of the departures of months k apart in the same year, net of sampling noise, sum over zones of mean(d_m d_(m+k)) / sum of sigma_yr^2 (sampling errors of different months are taken as independent). Near 1 at every k: a year's offset is one number for the year; falling with k: it changes from month to month. '—': sigma_yr^2 <= 0, the departures are no larger than the sampling noise.

| parameter | sigma_yr | raw | se (one month) | curve se | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|---|---|---|---|---|
| b | 0.408 | 0.477 | 0.248 | 0.133 | 0.84 | 0.77 | 0.73 | 0.69 | 0.69 | 0.66 |
| log_s | 0.155 | 0.219 | 0.155 | 0.044 | 0.59 | 0.37 | 0.36 | 0.36 | 0.51 | 0.33 |
| skew | 0.482 | 0.646 | 0.430 | 0.119 | 0.27 | 0.08 | 0.17 | 0.01 | -0.08 | 0.15 |
| exkurt | 2.439 | 3.365 | 2.318 | 0.217 | 0.26 | 0.09 | 0.10 | 0.01 | 0.07 | 0.20 |
| inv_nu_k | 0.038 | 0.061 | 0.048 | 0.013 | 0.46 | 0.44 | 0.42 | 0.19 | 0.50 | 0.56 |
| inv_nu | 0.000 | 0.097 | 0.103 | 0.022 | — | — | — | — | — | — |
| rho | 0.094 | 0.157 | 0.126 | 0.036 | 0.52 | 0.41 | 0.29 | 0.16 | 0.15 | 0.17 |

**sigma_yr by block** (curve-based, pooled over zones)

| parameter | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| b | 0.466 | 0.463 | 0.511 | 0.471 | 0.406 | 0.447 | 0.408 |
| log_s | 0.182 | 0.166 | 0.209 | 0.196 | 0.163 | 0.175 | 0.155 |
| skew | 0.579 | 0.579 | 0.464 | 0.477 | 0.458 | 0.514 | 0.482 |
| exkurt | 2.249 | 2.239 | 1.604 | 1.921 | 1.380 | 1.991 | 2.439 |
| inv_nu_k | 0.035 | 0.039 | 0.034 | 0.034 | 0.038 | 0.042 | 0.038 |
| inv_nu | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| rho | 0.118 | 0.113 | 0.105 | 0.107 | 0.118 | 0.119 | 0.094 |

**Curve-based against season-based year-to-year sd, whole day.** Season tau (the 'Parameter uncertainty by season' table, seasons and zones pooled) with the 7-day block-bootstrap se used before and with the autocorrelation-based se; month tau: the same per calendar month; sigma_yr: departures from the seasonal curve. A season value averages 3 months, so the sd of its departure implied by the month model is sigma_yr sqrt((3 + 4 c_1 + 2 c_2)/9), c_k the persistence above: equal to sigma_yr if a year's offset is one number, sigma_yr/sqrt(3) if months are independent.

| parameter | season tau, 7-day se | season tau, ACF se | month tau, ACF se | sigma_yr (curve) | implied season sd | c_1 |
|---|---|---|---|---|---|---|
| b | 0.375 | 0.374 | 0.414 | 0.408 | 0.382 | 0.84 |
| log_s | 0.129 | 0.117 | 0.147 | 0.155 | 0.127 | 0.59 |
| skew | 0.619 | 0.627 | 0.469 | 0.482 | 0.331 | 0.27 |
| exkurt | 4.887 | 4.530 | 2.277 | 2.439 | 1.668 | 0.26 |
| inv_nu_k | 0.037 | 0.034 | 0.036 | 0.038 | 0.031 | 0.46 |
| inv_nu | 0.062 | 0.040 | 0.000 | 0.000 | — | — |
| rho | 0.091 | 0.088 | 0.092 | 0.094 | 0.076 | 0.52 |

## Tail weight 1/nu pooled over years

Maximum-likelihood 1/nu from all years of a period together (errors standardised per period-year, so year-to-year changes in bias and spread do not fatten the tails), ± se: 1-day bootstrap times sqrt(f(n)) from the ACF of inv_nu (per zone) or inv_nu_sum (all zones), n = days in one period's run (91 for a season, 30 for a month, 365 for 'year'). Pooling assumes nu does not change from year to year (tau of inv_nu above). 'all zones' assumes one nu for every zone; 'year' pools all four seasons.

**All zones, by season and 4-h block**

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| winter | 0.074 ± 0.025 | 0.102 ± 0.017 | 0.089 ± 0.011 | 0.041 ± 0.010 | 0.092 ± 0.015 | 0.086 ± 0.018 | 0.130 ± 0.013 |
| spring | 0.162 ± 0.019 | 0.139 ± 0.014 | 0.122 ± 0.010 | 0.115 ± 0.012 | 0.143 ± 0.015 | 0.183 ± 0.015 | 0.193 ± 0.013 |
| summer | 0.121 ± 0.028 | 0.109 ± 0.021 | 0.122 ± 0.013 | 0.126 ± 0.013 | 0.158 ± 0.016 | 0.147 ± 0.017 | 0.191 ± 0.016 |
| autumn | 0.185 ± 0.029 | 0.178 ± 0.021 | 0.130 ± 0.016 | 0.108 ± 0.018 | 0.158 ± 0.019 | 0.166 ± 0.017 | 0.188 ± 0.019 |
| year | 0.137 ± 0.015 | 0.133 ± 0.011 | 0.116 ± 0.007 | 0.099 ± 0.007 | 0.139 ± 0.009 | 0.146 ± 0.009 | 0.176 ± 0.009 |

**By zone and season, whole day**; Q = sum ((x - x_w)/se)^2 over zones, 10 df (95% point 18.3)

| zone | winter | spring | summer | autumn | year |
|---|---|---|---|---|---|
| WEST | 0.044 ± 0.021 | 0.143 ± 0.023 | 0.165 ± 0.024 | 0.134 ± 0.033 | 0.125 ± 0.015 |
| GENESE | 0.205 ± 0.019 | 0.222 ± 0.019 | 0.212 ± 0.019 | 0.234 ± 0.019 | 0.218 ± 0.010 |
| CENTRL | 0.091 ± 0.022 | 0.110 ± 0.022 | 0.170 ± 0.022 | 0.188 ± 0.025 | 0.143 ± 0.014 |
| NORTH | 0.144 ± 0.027 | 0.170 ± 0.019 | 0.214 ± 0.017 | 0.212 ± 0.027 | 0.186 ± 0.012 |
| MHKVL | 0.066 ± 0.024 | 0.066 ± 0.021 | 0.071 ± 0.024 | 0.102 ± 0.028 | 0.077 ± 0.013 |
| CAPITL | 0.140 ± 0.020 | 0.136 ± 0.021 | 0.163 ± 0.022 | 0.184 ± 0.021 | 0.157 ± 0.011 |
| HUDVL | 0.154 ± 0.019 | 0.227 ± 0.018 | 0.222 ± 0.017 | 0.214 ± 0.020 | 0.205 ± 0.010 |
| MILLWD | 0.066 ± 0.026 | 0.194 ± 0.021 | 0.207 ± 0.023 | 0.108 ± 0.027 | 0.149 ± 0.013 |
| DUNWOD | 0.124 ± 0.024 | 0.218 ± 0.021 | 0.233 ± 0.020 | 0.197 ± 0.023 | 0.196 ± 0.011 |
| NYC | 0.155 ± 0.025 | 0.273 ± 0.021 | 0.171 ± 0.029 | 0.220 ± 0.022 | 0.207 ± 0.013 |
| LONGIL | 0.211 ± 0.018 | 0.295 ± 0.014 | 0.235 ± 0.023 | 0.242 ± 0.017 | 0.248 ± 0.009 |
| Q | 69.9 | 139.4 | 44.0 | 39.3 | 168.9 |

**All zones, by calendar month, whole day** (standardised per month-year)

| month | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1/nu | 0.087 ± 0.020 | 0.114 ± 0.022 | 0.132 ± 0.017 | 0.127 ± 0.020 | 0.176 ± 0.019 | 0.150 ± 0.021 | 0.161 ± 0.023 | 0.171 ± 0.021 | 0.126 ± 0.020 | 0.157 ± 0.019 | 0.122 ± 0.017 | 0.176 ± 0.031 |

## Check on synthetic data

### Autocorrelation-based se

nyiso_params.synthetic with day-to-day persistence: unit-variance Gaussian x = sqrt(1 - w) (hourly AR(1), 0.9) + sqrt(w) d, d constant within a day and AR(1) across days (0.7), w = 0.5; 12 years, 11 independent zones; b = 0, log s = log 0.05, skew, kurtosis and rho 0, all constant. The influence values are then Hermite polynomials of x (z, z^2 - 1, z^3 - 3z, z^4 - 6z^2 + 3; z_i z_j for rho), whose daily-mean autocovariances are exact (synthetic_daily_acov), giving the exact tau_int and the exact sd of a cell's estimate to first order. Empirical sd: spread of the estimates over all cells (the true values are constant), ± its se sd/sqrt(2 cells). Same pipeline and seeds as above.

| parameter | tau_int | se | M | exact |
|---|---|---|---|---|
| b | 4.02 | 0.16 | 21 | 4.29 |
| log_s | 2.00 | 0.06 | 11 | 2.03 |
| skew | 1.15 | 0.03 | 6 | 1.44 |
| exkurt | 1.03 | 0.04 | 6 | 1.22 |
| rho | 1.90 | 0.04 | 10 | 2.03 |

rms se of one cell (whole day) against the exact and empirical sd of the estimates

| parameter | cells | days | ACF se | 1-day bootstrap | 7-day bootstrap | exact sd | empirical sd |
|---|---|---|---|---|---|---|---|
| b | month-year (1584) | 30 | 0.3405 | 0.1642 | 0.3148 | 0.3124 | 0.3417 ± 0.0061 |
| log_s | month-year (1584) | 30 | 0.1315 | 0.0911 | 0.1252 | 0.1372 | 0.1319 ± 0.0023 |
| skew | month-year (1584) | 30 | 0.2443 | 0.2231 | 0.2431 | 0.3607 | 0.2717 ± 0.0048 |
| exkurt | month-year (1584) | 30 | 0.3819 | 0.3707 | 0.3774 | 0.6015 | 0.4208 ± 0.0075 |
| rho | month-year (7920) | 30 | 0.1747 | 0.1241 | 0.1556 | 0.1940 | 0.1759 ± 0.0014 |
| b | season-year (528) | 91 | 0.1871 | 0.0922 | 0.1588 | 0.1855 | 0.1981 ± 0.0061 |
| log_s | season-year (528) | 91 | 0.0789 | 0.0554 | 0.0714 | 0.0800 | 0.0819 ± 0.0025 |
| skew | season-year (528) | 91 | 0.1668 | 0.1543 | 0.1707 | 0.2091 | 0.1954 ± 0.0060 |
| exkurt | season-year (528) | 91 | 0.2687 | 0.2635 | 0.2791 | 0.3480 | 0.3192 ± 0.0098 |
| rho | season-year (2640) | 91 | 0.1058 | 0.0762 | 0.0982 | 0.1131 | 0.1105 ± 0.0015 |

Empirical sd of log_s is about its mean (E log s_hat is slightly below log s); the others are rms about the true value.

### Year-to-year variation

nyiso_params.synthetic: Gaussian AR(1) hourly errors (autocorrelation 0.9), 12 calendar years, 11 zones; per year and zone b ~ N(0.5, 0.3) and log s ~ N(log 0.05, 0.15); skew, kurtosis and rho constant 0. Month cells, whole day, autocorrelation-based se. 'true' is the realised sd of the drawn values across years. For the constant parameters tau should be 0; its value is the smallest tau that can be distinguished from 0.

| parameter | tau | true | se (one month) |
|---|---|---|---|
| b | 0.282 | 0.279 | 0.172 |
| log_s | 0.141 | 0.139 | 0.079 |
| skew | 0.066 | 0.000 | 0.191 |
| exkurt | 0.143 | 0.000 | 0.294 |
| inv_nu_k | 0.011 | 0.000 | 0.021 |
| inv_nu | 0.000 | 0.000 | 0.043 |
| rho | 0.028 | 0.000 | 0.110 |

### Tail weight

nyiso_params.synthetic with nu = 8 (1/nu = 0.125) in every year and zone, b and log s constant; each zone-day's errors share one chi-square scale, so heavy hours come in whole days. Per cell: mean of the estimates, raw sd across years (across seasons for the last row), rms se (autocorrelation-based) and tau (true 0). Pooled: all years of a season together, per zone (mean and sd over zones, mean se) and over all zones.

| estimator | cell | mean | raw | se | tau |
|---|---|---|---|---|---|
| inv_nu | month-year | 0.095 | 0.073 | 0.064 | 0.036 |
| inv_nu_k | month-year | 0.074 | 0.054 | 0.038 | 0.038 |
| inv_nu | season-year | 0.112 | 0.049 | 0.042 | 0.025 |
| inv_nu_k | season-year | 0.098 | 0.043 | 0.033 | 0.028 |
| inv_nu | season, pooled over years, per zone | 0.117 | 0.015 | 0.013 | |
| inv_nu | season, pooled over years and zones | 0.117 | 0.006 | 0.004 | |

## Choice of skewed family (experiments/families.py)

Each zone's hourly errors (actual - forecast), standardised per (season-year, 4-h block) as in qq.parquet, pooled over blocks and years (n = 96156 hours per zone, 4007 days), fitted by maximum likelihood with free location and scale: Student-t (loc, scale, nu); Jones-Faddy skew-t (mean mu, sd sigma, nu, g; 1/nu_L = 1/nu - g/2 is the lower tail, 1/nu_R = 1/nu + g/2 the upper tail, i.e. actual above forecast); sinh-arcsinh (xi, eta, eps, delta; x = xi + eta sinh((asinh Z + eps)/delta), delta < 1 heavier tails than Gaussian, eps > 0 right skew). Log-likelihoods treat the hours as independent; they are correlated within days, so the AIC differences rank the families but overstate the evidence.

**Fitted parameters and implied skewness**

| zone | t: nu | t: scale | skew-t: nu | skew-t: g | skew-t: 1/nu_L | skew-t: 1/nu_R | skew-t: skewness | shash: eps | shash: delta | shash: skewness |
|---|---|---|---|---|---|---|---|---|---|---|
| WEST | 11.71 | 0.909 | 11.80 | -0.009 | 0.089 | 0.080 | -0.118 | -0.038 | 0.829 | -0.102 |
| GENESE | 6.73 | 0.838 | 6.75 | +0.013 | 0.141 | 0.155 | +0.187 | +0.036 | 0.735 | +0.133 |
| CENTRL | 10.88 | 0.902 | 10.97 | +0.005 | 0.089 | 0.094 | +0.061 | +0.019 | 0.818 | +0.054 |
| NORTH | 5.61 | 0.794 | 6.13 | -0.048 | 0.187 | 0.139 | -0.719 | -0.119 | 0.715 | -0.458 |
| MHKVL | 20.53 | 0.949 | 21.17 | +0.006 | 0.044 | 0.050 | +0.088 | +0.037 | 0.903 | +0.079 |
| CAPITL | 10.88 | 0.903 | 10.88 | -0.001 | 0.092 | 0.092 | -0.011 | -0.003 | 0.816 | -0.008 |
| HUDVL | 7.72 | 0.859 | 7.71 | +0.019 | 0.120 | 0.139 | +0.256 | +0.054 | 0.761 | +0.180 |
| MILLWD | 8.79 | 0.878 | 8.67 | +0.010 | 0.110 | 0.120 | +0.126 | +0.030 | 0.781 | +0.095 |
| DUNWOD | 6.23 | 0.824 | 6.22 | +0.009 | 0.156 | 0.166 | +0.139 | +0.022 | 0.720 | +0.085 |
| NYC | 5.25 | 0.796 | 5.29 | +0.018 | 0.180 | 0.198 | +0.304 | +0.038 | 0.691 | +0.165 |
| LONGIL | 6.18 | 0.825 | 6.22 | +0.025 | 0.148 | 0.173 | +0.362 | +0.060 | 0.720 | +0.229 |

**Log-likelihood relative to the Student-t, and AIC difference to the best family** (lower AIC better; k = 3, 4, 4 parameters)

| zone | Δloglik skew-t | Δloglik shash | ΔAIC t | ΔAIC skew-t | ΔAIC shash | best |
|---|---|---|---|---|---|---|
| WEST | +47.2 | -142.8 | 92.4 | 0.0 | 380.0 | skewt |
| GENESE | +51.8 | -188.4 | 101.6 | 0.0 | 480.3 | skewt |
| CENTRL | +11.8 | -181.2 | 21.5 | 0.0 | 386.0 | skewt |
| NORTH | +552.3 | -183.9 | 1102.6 | 0.0 | 1472.4 | skewt |
| MHKVL | +39.4 | -49.9 | 76.7 | 0.0 | 178.4 | skewt |
| CAPITL | +0.4 | -112.9 | 0.0 | 1.3 | 227.8 | student |
| HUDVL | +124.0 | -190.6 | 246.1 | 0.0 | 629.2 | skewt |
| MILLWD | +36.9 | -129.0 | 71.7 | 0.0 | 331.8 | skewt |
| DUNWOD | +23.4 | -239.7 | 44.8 | 0.0 | 526.2 | skewt |
| NYC | +68.8 | +74.9 | 147.8 | 12.1 | 0.0 | shash |
| LONGIL | +158.6 | +45.8 | 315.3 | 0.0 | 225.7 | skewt |

**Tail quantiles**: empirical (± 7-day block-bootstrap se, 200 replicates, seed 20261112) and fitted minus empirical, in sd units. p = 0.001 and 0.999 are one hour in a thousand (about 3 sd).

| zone | p | empirical | t − emp | skew-t − emp | shash − emp |
|---|---|---|---|---|---|
| WEST | 0.0001 | -5.59 ± 0.99 | +0.76 | +0.47 | +1.19 |
| WEST | 0.001 | -3.79 ± 0.19 | +0.20 | +0.03 | +0.26 |
| WEST | 0.01 | -2.50 ± 0.05 | +0.06 | -0.01 | -0.02 |
| WEST | 0.99 | +2.38 ± 0.05 | +0.07 | -0.01 | +0.01 |
| WEST | 0.999 | +3.45 ± 0.09 | +0.15 | -0.02 | -0.14 |
| WEST | 0.9999 | +5.09 ± 1.52 | -0.25 | -0.55 | -0.98 |
| GENESE | 0.0001 | -6.13 ± 0.72 | +0.02 | +0.49 | +1.60 |
| GENESE | 0.001 | -3.89 ± 0.25 | -0.21 | +0.03 | +0.34 |
| GENESE | 0.01 | -2.48 ± 0.07 | -0.07 | +0.03 | +0.01 |
| GENESE | 0.99 | +2.58 ± 0.05 | -0.05 | +0.05 | +0.05 |
| GENESE | 0.999 | +4.01 ± 0.36 | +0.07 | +0.31 | -0.19 |
| GENESE | 0.9999 | +8.67 ± 1.81 | -2.58 | -2.11 | -3.78 |
| CENTRL | 0.0001 | -4.52 ± 0.24 | -0.43 | -0.26 | +0.29 |
| CENTRL | 0.001 | -3.48 ± 0.10 | -0.16 | -0.07 | +0.10 |
| CENTRL | 0.01 | -2.42 ± 0.05 | -0.04 | +0.01 | -0.01 |
| CENTRL | 0.99 | +2.48 ± 0.05 | -0.03 | +0.01 | +0.02 |
| CENTRL | 0.999 | +3.66 ± 0.24 | -0.03 | +0.06 | -0.16 |
| CENTRL | 0.9999 | +8.10 ± 2.04 | -3.17 | -3.02 | -3.73 |
| NORTH | 0.0001 | -9.21 ± 0.57 | +2.45 | +0.97 | +3.80 |
| NORTH | 0.001 | -5.56 ± 0.25 | +1.29 | +0.52 | +1.38 |
| NORTH | 0.01 | -2.85 ± 0.13 | +0.34 | +0.01 | +0.04 |
| NORTH | 0.99 | +2.19 ± 0.05 | +0.41 | +0.04 | +0.09 |
| NORTH | 0.999 | +3.52 ± 0.13 | +0.84 | -0.11 | -0.25 |
| NORTH | 0.9999 | +5.36 ± 0.28 | +1.47 | -0.48 | -1.21 |
| MHKVL | 0.0001 | -4.56 ± 0.76 | +0.27 | +0.50 | +0.69 |
| MHKVL | 0.001 | -3.10 ± 0.09 | -0.26 | -0.13 | -0.07 |
| MHKVL | 0.01 | -2.32 ± 0.03 | -0.08 | -0.01 | -0.02 |
| MHKVL | 0.99 | +2.42 ± 0.05 | -0.03 | +0.03 | +0.02 |
| MHKVL | 0.999 | +3.58 ± 0.13 | -0.23 | -0.11 | -0.24 |
| MHKVL | 0.9999 | +5.10 ± 0.68 | -0.82 | -0.62 | -1.00 |
| CAPITL | 0.0001 | -5.49 ± 0.85 | +0.54 | +0.51 | +1.17 |
| CAPITL | 0.001 | -3.53 ± 0.12 | -0.12 | -0.13 | +0.07 |
| CAPITL | 0.01 | -2.45 ± 0.04 | -0.00 | -0.01 | -0.02 |
| CAPITL | 0.99 | +2.44 ± 0.04 | +0.02 | +0.02 | +0.03 |
| CAPITL | 0.999 | +3.66 ± 0.14 | -0.01 | -0.03 | -0.22 |
| CAPITL | 0.9999 | +5.31 ± 0.77 | -0.36 | -0.39 | -1.01 |
| HUDVL | 0.0001 | -6.94 ± 0.79 | +1.26 | +1.87 | +2.63 |
| HUDVL | 0.001 | -4.09 ± 0.31 | +0.15 | +0.48 | +0.67 |
| HUDVL | 0.01 | -2.34 ± 0.05 | -0.18 | -0.04 | -0.07 |
| HUDVL | 0.99 | +2.60 ± 0.06 | -0.11 | +0.05 | +0.03 |
| HUDVL | 0.999 | +3.97 ± 0.14 | -0.06 | +0.30 | -0.18 |
| HUDVL | 0.9999 | +5.74 ± 0.51 | -0.09 | +0.59 | -0.93 |
| MILLWD | 0.0001 | -6.82 ± 0.53 | +1.46 | +1.74 | +2.48 |
| MILLWD | 0.001 | -4.20 ± 0.39 | +0.39 | +0.55 | +0.75 |
| MILLWD | 0.01 | -2.42 ± 0.05 | -0.08 | -0.00 | -0.03 |
| MILLWD | 0.99 | +2.53 ± 0.04 | -0.05 | +0.04 | +0.03 |
| MILLWD | 0.999 | +3.47 ± 0.07 | +0.33 | +0.53 | +0.18 |
| MILLWD | 0.9999 | +5.27 ± 0.61 | +0.07 | +0.43 | -0.67 |
| DUNWOD | 0.0001 | -7.26 ± 0.57 | +0.85 | +1.18 | +2.58 |
| DUNWOD | 0.001 | -4.22 ± 0.25 | +0.02 | +0.18 | +0.57 |
| DUNWOD | 0.01 | -2.52 ± 0.07 | -0.05 | +0.02 | -0.00 |
| DUNWOD | 0.99 | +2.58 ± 0.05 | -0.03 | +0.04 | +0.03 |
| DUNWOD | 0.999 | +4.08 ± 0.20 | +0.11 | +0.29 | -0.26 |
| DUNWOD | 0.9999 | +6.49 ± 0.73 | -0.10 | +0.26 | -1.58 |
| NYC | 0.0001 | -5.46 ± 0.31 | -1.85 | -1.12 | +0.69 |
| NYC | 0.001 | -3.94 ± 0.23 | -0.60 | -0.25 | +0.25 |
| NYC | 0.01 | -2.55 ± 0.08 | -0.09 | +0.05 | +0.04 |
| NYC | 0.99 | +2.73 ± 0.09 | -0.12 | +0.01 | -0.03 |
| NYC | 0.999 | +4.25 ± 0.15 | +0.25 | +0.59 | -0.24 |
| NYC | 0.9999 | +5.54 ± 0.71 | +1.73 | +2.43 | -0.33 |
| LONGIL | 0.0001 | -6.36 ± 0.70 | -0.11 | +0.77 | +1.88 |
| LONGIL | 0.001 | -3.71 ± 0.20 | -0.53 | -0.09 | +0.20 |
| LONGIL | 0.01 | -2.46 ± 0.06 | -0.13 | +0.06 | +0.03 |
| LONGIL | 0.99 | +2.67 ± 0.07 | -0.13 | +0.06 | +0.03 |
| LONGIL | 0.999 | +4.21 ± 0.16 | -0.01 | +0.45 | -0.24 |
| LONGIL | 0.9999 | +5.86 ± 0.61 | +0.57 | +1.49 | -0.75 |

## Year-to-year departures: distribution and correlation (experiments/departures.py)

Whole day; departures d of the month-year estimates from the seasonal curve (departures.parquet), 11 years. sigma_yr^2 per zone (pair) = mean d^2 - mean se^2. Statistics are averaged over zones (pairs) with equal weight. se: bootstrap over whole years (1000 replicates, seed 20261114) unless stated. Sampling-error correlations between estimates of the same month-year: 1-day Poisson bootstrap of each cell (200 replicates, seed 20261113; its sd of b is 1.00 times nyiso_params' se_iid), taken to be unchanged by the day-to-day autocorrelation. rho (zone mean) = mean of a zone's 10 pair correlations. inv_nu_k has sigma_yr below its one-month se, so its rows are mostly noise; 1/nu by maximum likelihood is left out (no year-to-year variation above noise at month level).

**Shape of the year-to-year change.** t = d / sqrt(se^2 + sigma_yr^2), pooled over zones (pairs), months and years; Gaussian: excess kurtosis 0 and 1.24% of |t| > 2.5. 'True change': the excess kurtosis of t divided by mean(w^2), w = sigma_yr^2 / (sigma_yr^2 + se^2) the share of a row's variance that is true change (Gaussian sampling noise assumed). sigma_yr: rms over zones (median zone).

| parameter | sigma_yr (median zone) | se (one month) | excess kurtosis of t | excess kurtosis of true change | fraction abs(t) > 2.5 | rows |
|---|---|---|---|---|---|---|
| b | 0.397 (0.264) | 0.248 | +0.00 ± 0.14 | +0.01 ± 0.37 | 1.52% ± 0.27% | 1452 |
| log_s | 0.151 (0.136) | 0.155 | +0.19 ± 0.18 | +0.64 ± 0.71 | 1.52% ± 0.38% | 1452 |
| rho | 0.089 (0.083) | 0.126 | +0.43 ± 0.13 | +2.99 ± 1.14 | 2.01% ± 0.21% | 7260 |
| inv_nu_k | 0.037 (0.038) | 0.048 | +0.06 ± 14.20 | +0.24 ± 61.59 | 2.13% ± 0.66% | 1452 |

**Correlation of a zone's annual-mean departure between years k apart** (55 pairs for rho). Raw: centred per zone, correlation per zone averaged over zones (noise included; the simulations include it too). With 11 years the raw value is biased low (centring alone gives about -1/11, more with persistence), so the table also gives the raw value expected from the same estimator on simulated data with the measured spreads, noise and between-zone correlation (parametric bootstrap, 1000 replicates, seed 20261115): years independent; AR(1) with phi_hat; a random walk over the years. phi_hat: the AR(1) coefficient whose expected raw lag-1 value equals the observed one (the bias-corrected lag-1 correlation; implied lag 2 = phi_hat^2), in brackets the phi for raw -/+ se; 1.00 = at or beyond a random walk. se of raw: sd under the fitted AR(1).

| parameter | k=1 raw ± se | k=1 if independent / random walk | k=2 raw ± se | k=2 if independent / fitted AR(1) / random walk | k=3 raw ± se | phi_hat [range] | between-zone corr of annual means |
|---|---|---|---|---|---|---|---|
| b | +0.42 ± 0.10 | -0.10 / +0.44 | +0.10 ± 0.10 | -0.11 / +0.13 / +0.16 | -0.02 ± 0.10 | 0.94 [0.71, 1.00] | +0.24 |
| b without MHKVL | +0.39 ± 0.10 | -0.11 / +0.44 | +0.06 ± 0.10 | -0.10 / +0.09 / +0.16 | -0.03 ± 0.10 | 0.84 [0.64, 1.00] | +0.15 |
| log_s | +0.39 ± 0.10 | -0.10 / +0.34 | +0.26 ± 0.10 | -0.10 / +0.12 / +0.12 | -0.18 ± 0.09 | 1.00 [0.80, 1.00] | +0.23 |
| rho | +0.30 ± 0.12 | -0.10 / +0.25 | +0.10 ± 0.11 | -0.10 / +0.08 / +0.08 | -0.10 ± 0.09 | 1.00 [0.71, 1.00] | +0.60 |
| rho (zone mean) | +0.50 ± 0.23 | -0.10 / +0.34 | +0.22 ± 0.22 | -0.11 / +0.11 / +0.11 | -0.05 ± 0.19 | 1.00 [0.75, 1.00] | +0.96 |
| inv_nu_k | +0.40 ± 0.17 | -0.10 / +0.27 | +0.23 ± 0.17 | -0.11 / +0.08 / +0.08 | +0.13 ± 0.14 | 1.00 [0.82, 1.00] | +0.81 |

**Between zones, same month-year**: mean over the 55 zone pairs of the correlation of the true departures, net of the correlated sampling errors; 'ignoring' leaves the sampling correlation in.

| parameter | net ± se | ignoring sampling corr | mean sampling-error corr |
|---|---|---|---|
| b | +0.15 ± 0.07 | +0.34 | +0.23 |
| log_s | +0.34 ± 0.06 | +0.67 | +0.19 |
| inv_nu_k | +0.05 ± 0.20 | +0.76 | +0.47 |

**Between parameters, same zone-month-year**, mean over zones, net of the sampling-error correlation between the two estimates; annual means: correlation over years of the two annual-mean departures, centred per zone, mean over zones (noise mostly averaged out, not netted).

| pair | net ± se | ignoring sampling corr | mean sampling-error corr | annual means ± se |
|---|---|---|---|---|
| b – log_s | -0.46 ± 0.10 | -0.88 | -0.43 | -0.50 ± 0.10 |
| b – rho (zone mean) | +0.06 ± 0.15 | +0.01 | -0.04 | +0.13 ± 0.12 |
| log_s – rho (zone mean) | +0.23 ± 0.14 | +0.24 | -0.05 | +0.01 ± 0.16 |
| b – inv_nu_k | -0.38 ± 0.10 | -0.44 | -0.08 | -0.33 ± 0.08 |
| log_s – inv_nu_k | +0.28 ± 0.19 | +0.65 | +0.30 | +0.27 ± 0.08 |
| rho (zone mean) – inv_nu_k | -0.13 ± 0.15 | -0.18 | -0.05 | -0.20 ± 0.10 |

## Reference step: sd of the one-year change (experiments/departures.py)

sigma_D = sd of the change of a parameter from one year to the next, same zone (pair for rho) and same calendar month (or season), net of sampling noise: sigma_D^2 = mean over (period, year pair) of (v_y - v_(y-1))^2 - se_y^2 - se_(y-1)^2, se the autocorrelation-based se of each period-year (params.parquet). 10 year pairs. Pooled: sigma_D^2 averaged over zones (pairs) with equal weight; median: the median zone. se: bootstrap over year pairs (all zones the same pairs) and, for pooled, also over zones (pairs for rho) (1000 replicates, seed 20261116; overlapping pairs share a year, so resampling pairs as independent slightly understates the se). sigma_yr: sd of the departures over years (month: from the seasonal curve, as in the section above; season: from each zone-season's mean over years), net of noise. If years were independent sigma_D = sqrt(2) sigma_yr; a ratio below 1.41 means the parameter drifts slowly, so last year's value is a better guide than the long-run mean. Physical units use each zone's typical error sd (rms of the within-cell sd, MW) and mean load: bias change in MW = sigma_D(b) x sd and as % of load; log s: sd changes by exp(sigma_D) - 1 (about sigma_D), in MW = sigma_D x sd; pooled conversions weight zones by their sigma_D^2. 1/ν: ν range = 1/(1/ν0 ± sigma_D) around the zone's 1/ν0 pooled over all years (tail_pooled.parquet; pooled row: all zones). 'not separable': sigma_D^2 < 2 se(sigma_D^2); then the bound is the one-sided 95% upper bound sqrt(sigma_D^2 + 1.645 se(sigma_D^2)).

**Whole day.** Month and season rows, pooled over zones (median zone in brackets).

| parameter | period | sigma_D ± se (median zone) | sigma_yr | sigma_D / sigma_yr | se of one period-year | physical units (pooled) |
|---|---|---|---|---|---|---|
| b (bias/sd) | month | 0.340 ± 0.051 (0.278) | 0.397 | 0.86 | 0.248 | 22 ± 3 MW; 1.49 ± 0.22% of load |
| b (bias/sd) without MHKVL | month | 0.290 ± 0.029 (0.278) | 0.269 | 1.08 | 0.248 | 21 ± 2 MW; 1.20 ± 0.12% of load |
| b (bias/sd) | season | 0.300 ± 0.037 (0.262) | 0.374 | 0.80 | 0.147 | 19 ± 2 MW; 1.36 ± 0.17% of load |
| b (bias/sd) without MHKVL | season | 0.268 ± 0.026 (0.262) | 0.255 | 1.05 | 0.147 | 19 ± 2 MW; 1.15 ± 0.11% of load |
| log s | month | 0.146 ± 0.031 (0.099) | 0.151 | 0.96 | 0.155 | sd changes 15.7% ± 3.1%; 7 ± 2 MW of sd |
| log s | season | not separable: ≤ 0.147 (estimate 0.101 ± 0.038) | 0.117 | 0.86 | 0.112 |  |
| rho | month | 0.112 ± 0.012 (0.104) | 0.089 | 1.26 | 0.126 | 0.112 (absolute correlation) |
| rho | season | 0.109 ± 0.011 (0.105) | 0.088 | 1.23 | 0.081 | 0.109 (absolute correlation) |
| 1/ν (kurtosis) | month | 0.035 ± 0.007 (0.035) | 0.037 | 0.94 | 0.048 | 0.035 in 1/ν; ν 5.7 → 4.7 to 7.1 |
| 1/ν (kurtosis) | season | 0.038 ± 0.008 (0.036) | 0.034 | 1.11 | 0.037 | 0.038 in 1/ν; ν 5.7 → 4.7 to 7.2 |
| 1/ν (MLE) | season | not separable: ≤ 0.062 (estimate 0.027 ± 0.023) | 0.040 | 0.66 | 0.067 | 0.027 in 1/ν; ν 5.7 → 4.9 to 6.7 |

1/ν (MLE) at month level is left out: its sigma_D^2 = -0.0084 ± 0.0014 is below zero, i.e. the month-year se (MLE near the boundary 1/ν = 0) exceeds the observed spread; the season rows use season-year MLEs, whose se may be overstated for the same reason (a lower bound of 0 is then all the data give).

**Per 4-h block** (month rows; 1/ν MLE season rows), pooled over zones: sigma_D ± se (sigma_yr); '≤' marks an upper bound where sigma_D is not separable from noise.

| parameter | all | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|---|
| b (bias/sd) | 0.340 ± 0.051 (0.397) | 0.491 ± 0.065 (0.451) | 0.482 ± 0.072 (0.448) | 0.426 ± 0.075 (0.496) | 0.396 ± 0.065 (0.458) | 0.363 ± 0.051 (0.387) | 0.425 ± 0.048 (0.433) |
| log s | 0.146 ± 0.031 (0.151) | 0.218 ± 0.037 (0.174) | 0.192 ± 0.030 (0.152) | ≤ 0.202 (0.201) | ≤ 0.165 (0.189) | ≤ 0.218 (0.158) | 0.206 ± 0.029 (0.161) |
| rho | 0.112 ± 0.012 (0.089) | 0.138 ± 0.020 (0.110) | 0.143 ± 0.015 (0.106) | 0.117 ± 0.019 (0.104) | 0.119 ± 0.016 (0.102) | 0.139 ± 0.014 (0.114) | 0.145 ± 0.013 (0.111) |
| 1/ν (kurtosis) | 0.035 ± 0.007 (0.037) | ≤ 0.033 (0.031) | 0.035 ± 0.009 (0.035) | ≤ 0.042 (0.033) | 0.032 ± 0.007 (0.033) | 0.041 ± 0.007 (0.037) | 0.048 ± 0.006 (0.041) |
| 1/ν (MLE) | ≤ 0.062 (0.040) | ≤ 0.054 (0.000) | ≤ 0.079 (0.032) | ≤ 0.054 (0.029) | ≤ 0.078 (0.034) | ≤ 0.085 (0.043) | ≤ 0.091 (0.047) |

**Bias per zone, whole day, month rows**: sigma_D(b) ± se (year pairs), sigma_yr, and in MW and % of load.

| zone | sigma_D | sigma_yr | MW | % of load |
|---|---|---|---|---|
| WEST | 0.388 ± 0.042 | 0.304 | 23 ± 2 | 1.31 ± 0.14 |
| GENESE | 0.218 ± 0.058 | 0.254 | 9 ± 2 | 0.84 ± 0.22 |
| CENTRL | 0.298 ± 0.044 | 0.336 | 19 ± 3 | 1.06 ± 0.16 |
| NORTH | 0.350 ± 0.056 | 0.357 | 9 ± 1 | 1.51 ± 0.24 |
| MHKVL | 0.656 ± 0.064 | 1.006 | 27 ± 3 | 3.16 ± 0.31 |
| CAPITL | 0.391 ± 0.045 | 0.336 | 21 ± 2 | 1.56 ± 0.18 |
| HUDVL | 0.243 ± 0.047 | 0.225 | 12 ± 2 | 1.13 ± 0.22 |
| MILLWD | 0.182 ± 0.049 | 0.144 | 4 ± 1 | 1.28 ± 0.35 |
| DUNWOD | 0.278 ± 0.042 | 0.211 | 9 ± 1 | 1.28 ± 0.19 |
| NYC | 0.262 ± 0.055 | 0.264 | 46 ± 10 | 0.80 ± 0.17 |
| LONGIL | 0.202 ± 0.048 | 0.163 | 23 ± 5 | 0.99 ± 0.23 |

## Is the one-year change the same across zones, hours, months and seasons? (experiments/departures.py)

sigma_D per level of each partition, as in the section above: zone (rho: zone pair) = whole day, month cells of that unit; block = month cells of that 4-h block; month = whole day, that calendar month; season = season-year cells of that season; pooled levels average sigma_D^2 over zones with equal weight. b in blocks: bias / block sd times sd_block / sd_day of the same zone-period-year (hourly errors), i.e. bias in units of the whole-day sd, so blocks share one scale; this is the version tested. Its se is the block se times sd_block / sd_day times the ratio of 1-day-bootstrap se of bias_block / sd_day to that of the rescaled own-sd b (400 replicates per cell, seeds 20261118 month, 20261119 season): the block's own sd is noisier than sd_day, and without this the se was about 20% too large. 'b (block's own sd)' is shown for comparison only. se of sigma_D: bootstrap over the 10 year pairs (and zones for pooled levels), 1000 replicates, seed 20261117. Test of equal sigma_D across the levels: one-year changes standardised by sqrt(sigma_D^2 + se_y^2 + se_(y-1)^2) with a common sigma_D (per zone for pooled levels), T = spread of the levels' mean z^2, null by permuting level labels within each year pair (all zones together, as zones of one year move together). Consecutive year pairs share a year and their noise is correlated, which makes that permutation liberal (simulation: 8-10% rejections at 5%), so the test is run on non-overlapping pairs: p (even: 2015-16, 2017-18, ...) and p (odd: 2016-17, ...); both halves are calibrated in simulation (5-6% at 5%). between sd: sd of the level sigma_D net of their bootstrap se (0 = no spread beyond noise). Zone x season: interaction of the mean z^2 table, season labels permuted within each zone and year pair.

**Tests.** range: smallest to largest level sigma_D (noise included; 0 = net variance below zero).

| parameter | partition | pooled sigma_D | range | between sd | p even / odd | without MHKVL: between sd | p even / odd |
|---|---|---|---|---|---|---|---|
| b (whole-day sd units) | zone | 0.340 | 0.182–0.656 | 0.123 | 0.009 / 0.005 | 0.057 | 0.497 / 0.023 |
| b (whole-day sd units) | block | 0.406 | 0.361–0.481 | 0.000 | 0.567 / 0.071 | 0.000 | 0.581 / 0.085 |
| b (whole-day sd units) | month | 0.340 | 0.063–0.478 | 0.000 | 0.745 / 0.255 | 0.000 | 0.631 / 0.240 |
| b (whole-day sd units) | season | 0.300 | 0.222–0.352 | 0.000 | 0.646 / 0.155 | 0.004 | 0.609 / 0.114 |
| b (whole-day sd units) | zone x season | | | | 0.370 / 0.930 | | 0.320 / 0.922 |
| b (block's own sd) | block | 0.433 | 0.363–0.491 | 0.000 | 0.674 / 0.645 | 0.000 | 0.716 / 0.702 |
| log s | zone | 0.146 | 0.000–0.267 | 0.074 | 0.025 / 0.081 | 0.078 | 0.052 / 0.081 |
| log s | block | 0.175 | 0.103–0.218 | 0.018 | 0.001 / 0.111 | 0.015 | 0.005 / 0.195 |
| log s | month | 0.146 | 0.000–0.209 | 0.000 | 0.435 / 0.810 | 0.015 | 0.184 / 0.913 |
| log s | season | 0.101 | 0.069–0.132 | 0.000 | 0.799 / 0.768 | 0.000 | 0.643 / 0.919 |
| log s | zone x season | | | | 0.659 / 0.047 | | 0.593 / 0.055 |
| rho | pair | 0.112 | 0.000–0.277 | 0.046 | 0.001 / 0.001 | 0.045 | 0.001 / 0.001 |
| rho | block | 0.134 | 0.117–0.145 | 0.000 | 0.409 / 0.404 | 0.000 | 0.384 / 0.166 |
| rho | month | 0.112 | 0.039–0.207 | 0.020 | 0.006 / 0.486 | 0.000 | 0.009 / 0.465 |
| rho | season | 0.109 | 0.080–0.149 | 0.019 | 0.098 / 0.207 | 0.015 | 0.076 / 0.396 |
| 1/ν (kurtosis) | zone | 0.035 | 0.000–0.054 | 0.009 | 0.341 / 0.418 | 0.010 | 0.534 / 0.322 |
| 1/ν (kurtosis) | block | 0.035 | 0.019–0.048 | 0.004 | 0.072 / 0.103 | 0.003 | 0.079 / 0.105 |
| 1/ν (kurtosis) | month | 0.035 | 0.009–0.050 | 0.000 | 0.761 / 0.600 | 0.000 | 0.815 / 0.388 |
| 1/ν (kurtosis) | season | 0.038 | 0.000–0.058 | 0.019 | 0.659 / 0.159 | 0.018 | 0.641 / 0.101 |
| 1/ν (kurtosis) | zone x season | | | | 0.630 / 0.137 | | 0.551 / 0.163 |

**b (whole-day sd units), per level** (with MHKVL): sigma_D ± se; rms se of one month-year and one season-year estimate; sigma_D / se (season-year); excess kurtosis of the one-year changes standardised by the level's sigma_D, ± se (bootstrap over year pairs; Gaussian 0, noise included).

| partition | level | sigma_D ± se | se month-year | se season-year | sigma_D / se season-year | excess kurtosis |
|---|---|---|---|---|---|---|
| zone | WEST | 0.388 ± 0.043 | 0.253 | 0.148 | 2.63 | +0.14 ± 0.71 |
| zone | GENESE | 0.218 ± 0.059 | 0.219 | 0.140 | 1.55 | +1.40 ± 0.88 |
| zone | CENTRL | 0.298 ± 0.045 | 0.266 | 0.167 | 1.78 | +0.24 ± 0.28 |
| zone | NORTH | 0.350 ± 0.056 | 0.211 | 0.122 | 2.87 | -0.60 ± 0.31 |
| zone | MHKVL | 0.656 ± 0.066 | 0.418 | 0.244 | 2.69 | -0.51 ± 0.22 |
| zone | CAPITL | 0.391 ± 0.046 | 0.218 | 0.130 | 3.01 | -0.20 ± 0.33 |
| zone | HUDVL | 0.243 ± 0.048 | 0.210 | 0.130 | 1.87 | -0.12 ± 0.25 |
| zone | MILLWD | 0.182 ± 0.047 | 0.231 | 0.135 | 1.35 | +0.12 ± 0.30 |
| zone | DUNWOD | 0.278 ± 0.042 | 0.221 | 0.128 | 2.18 | +0.19 ± 0.54 |
| zone | NYC | 0.262 ± 0.054 | 0.218 | 0.119 | 2.20 | -0.26 ± 0.28 |
| zone | LONGIL | 0.202 ± 0.048 | 0.182 | 0.106 | 1.90 | -0.14 ± 0.38 |
| block | 0-3 | 0.362 ± 0.056 | 0.222 | 0.127 | 2.85 | +0.30 ± 0.16 |
| block | 4-7 | 0.361 ± 0.058 | 0.242 | 0.139 | 2.59 | +0.67 ± 0.29 |
| block | 8-11 | 0.416 ± 0.068 | 0.289 | 0.167 | 2.49 | +0.44 ± 0.18 |
| block | 12-15 | 0.481 ± 0.077 | 0.314 | 0.181 | 2.65 | +0.56 ± 0.28 |
| block | 16-19 | 0.414 ± 0.056 | 0.301 | 0.180 | 2.30 | +0.15 ± 0.16 |
| block | 20-23 | 0.391 ± 0.057 | 0.263 | 0.156 | 2.52 | +0.43 ± 0.30 |
| month | 1 | 0.363 ± 0.109 | 0.261 | 0.149 | 2.44 | -0.13 ± 0.25 |
| month | 2 | 0.338 ± 0.105 | 0.261 | 0.149 | 2.27 | -0.28 ± 0.22 |
| month | 3 | 0.364 ± 0.075 | 0.249 | 0.149 | 2.45 | -0.43 ± 0.27 |
| month | 4 | 0.449 ± 0.116 | 0.233 | 0.134 | 3.35 | +0.43 ± 0.60 |
| month | 5 | 0.285 ± 0.075 | 0.240 | 0.134 | 2.13 | -0.64 ± 0.13 |
| month | 6 | 0.350 ± 0.152 | 0.247 | 0.134 | 2.61 | -0.08 ± 0.37 |
| month | 7 | 0.063 ± 0.105 | 0.239 | 0.138 | 0.46 | +2.17 ± 0.92 |
| month | 8 | 0.308 ± 0.093 | 0.244 | 0.138 | 2.23 | -0.58 ± 0.23 |
| month | 9 | 0.311 ± 0.100 | 0.229 | 0.138 | 2.26 | -0.15 ± 0.26 |
| month | 10 | 0.289 ± 0.121 | 0.232 | 0.165 | 1.75 | -0.39 ± 0.31 |
| month | 11 | 0.308 ± 0.087 | 0.243 | 0.165 | 1.86 | +0.12 ± 0.31 |
| month | 12 | 0.478 ± 0.133 | 0.290 | 0.165 | 2.90 | -0.21 ± 0.31 |
| season | winter | 0.352 ± 0.063 | 0.149 | 0.149 | 2.36 | -0.22 ± 0.29 |
| season | spring | 0.303 ± 0.052 | 0.134 | 0.134 | 2.26 | -0.15 ± 0.24 |
| season | summer | 0.222 ± 0.063 | 0.138 | 0.138 | 1.61 | -0.16 ± 0.31 |
| season | autumn | 0.311 ± 0.067 | 0.165 | 0.165 | 1.89 | -0.39 ± 0.20 |

**log s, per level** (with MHKVL): sigma_D ± se; rms se of one month-year and one season-year estimate; sigma_D / se (season-year); excess kurtosis of the one-year changes standardised by the level's sigma_D, ± se (bootstrap over year pairs; Gaussian 0, noise included).

| partition | level | sigma_D ± se | se month-year | se season-year | sigma_D / se season-year | excess kurtosis |
|---|---|---|---|---|---|---|
| zone | WEST | 0.131 ± 0.034 | 0.150 | 0.110 | 1.20 | +0.63 ± 0.51 |
| zone | GENESE | 0.079 ± 0.042 | 0.160 | 0.133 | 0.60 | +0.98 ± 0.82 |
| zone | CENTRL | 0.000 ± 0.024 | 0.151 | 0.118 | 0.00 | -0.39 ± 0.31 |
| zone | NORTH | 0.267 ± 0.058 | 0.175 | 0.128 | 2.08 | +0.60 ± 0.37 |
| zone | MHKVL | 0.097 ± 0.035 | 0.132 | 0.085 | 1.14 | +0.62 ± 0.54 |
| zone | CAPITL | 0.060 ± 0.042 | 0.133 | 0.089 | 0.67 | +0.16 ± 0.38 |
| zone | HUDVL | 0.133 ± 0.034 | 0.143 | 0.104 | 1.27 | +0.17 ± 0.29 |
| zone | MILLWD | 0.238 ± 0.018 | 0.150 | 0.108 | 2.21 | -0.35 ± 0.15 |
| zone | DUNWOD | 0.213 ± 0.041 | 0.171 | 0.117 | 1.81 | +1.08 ± 0.73 |
| zone | NYC | 0.099 ± 0.045 | 0.177 | 0.121 | 0.82 | +0.69 ± 0.60 |
| zone | LONGIL | 0.045 ± 0.042 | 0.152 | 0.109 | 0.42 | +1.14 ± 1.11 |
| block | 0-3 | 0.218 ± 0.038 | 0.206 | 0.146 | 1.49 | +0.46 ± 0.32 |
| block | 4-7 | 0.192 ± 0.028 | 0.192 | 0.138 | 1.39 | +0.43 ± 0.29 |
| block | 8-11 | 0.145 ± 0.044 | 0.189 | 0.125 | 1.16 | +0.44 ± 0.26 |
| block | 12-15 | 0.103 ± 0.048 | 0.189 | 0.121 | 0.85 | +0.34 ± 0.27 |
| block | 16-19 | 0.161 ± 0.044 | 0.189 | 0.126 | 1.27 | +0.09 ± 0.11 |
| block | 20-23 | 0.206 ± 0.029 | 0.189 | 0.128 | 1.61 | -0.11 ± 0.13 |
| month | 1 | 0.160 ± 0.052 | 0.136 | 0.094 | 1.70 | -0.70 ± 0.15 |
| month | 2 | 0.202 ± 0.062 | 0.146 | 0.094 | 2.16 | -0.35 ± 0.23 |
| month | 3 | 0.150 ± 0.058 | 0.140 | 0.094 | 1.60 | +0.01 ± 0.17 |
| month | 4 | 0.147 ± 0.065 | 0.141 | 0.095 | 1.56 | +2.33 ± 1.04 |
| month | 5 | 0.000 ± 0.059 | 0.160 | 0.095 | 0.00 | +0.89 ± 0.50 |
| month | 6 | 0.128 ± 0.063 | 0.141 | 0.095 | 1.36 | +0.54 ± 0.62 |
| month | 7 | 0.064 ± 0.058 | 0.146 | 0.104 | 0.62 | -0.40 ± 0.28 |
| month | 8 | 0.106 ± 0.064 | 0.163 | 0.104 | 1.03 | -0.73 ± 0.16 |
| month | 9 | 0.190 ± 0.073 | 0.141 | 0.104 | 1.83 | +0.60 ± 0.49 |
| month | 10 | 0.074 ± 0.062 | 0.153 | 0.148 | 0.50 | +1.51 ± 1.18 |
| month | 11 | 0.175 ± 0.067 | 0.143 | 0.148 | 1.18 | +0.15 ± 0.38 |
| month | 12 | 0.209 ± 0.101 | 0.225 | 0.148 | 1.42 | +0.36 ± 0.73 |
| season | winter | 0.132 ± 0.046 | 0.094 | 0.094 | 1.41 | -0.44 ± 0.32 |
| season | spring | 0.069 ± 0.048 | 0.095 | 0.095 | 0.73 | +1.25 ± 1.04 |
| season | summer | 0.073 ± 0.040 | 0.104 | 0.104 | 0.71 | -0.11 ± 0.40 |
| season | autumn | 0.114 ± 0.077 | 0.148 | 0.148 | 0.77 | +0.96 ± 0.63 |

**rho, per level** (with MHKVL): sigma_D ± se; rms se of one month-year and one season-year estimate; sigma_D / se (season-year); excess kurtosis of the one-year changes standardised by the level's sigma_D, ± se (bootstrap over year pairs; Gaussian 0, noise included).

| partition | level | sigma_D ± se | se month-year | se season-year | sigma_D / se season-year | excess kurtosis |
|---|---|---|---|---|---|---|
| block | 0-3 | 0.138 ± 0.019 | 0.185 | 0.116 | 1.19 | +0.13 ± 0.06 |
| block | 4-7 | 0.143 ± 0.014 | 0.172 | 0.109 | 1.31 | +0.06 ± 0.08 |
| block | 8-11 | 0.117 ± 0.018 | 0.169 | 0.104 | 1.13 | +0.34 ± 0.08 |
| block | 12-15 | 0.119 ± 0.016 | 0.171 | 0.104 | 1.14 | +0.13 ± 0.09 |
| block | 16-19 | 0.139 ± 0.013 | 0.167 | 0.107 | 1.31 | +0.34 ± 0.09 |
| block | 20-23 | 0.145 ± 0.012 | 0.175 | 0.113 | 1.28 | +0.31 ± 0.15 |
| month | 1 | 0.114 ± 0.041 | 0.121 | 0.078 | 1.47 | -0.19 ± 0.22 |
| month | 2 | 0.122 ± 0.037 | 0.124 | 0.078 | 1.57 | -0.13 ± 0.20 |
| month | 3 | 0.127 ± 0.028 | 0.122 | 0.078 | 1.63 | +0.08 ± 0.18 |
| month | 4 | 0.039 ± 0.034 | 0.125 | 0.081 | 0.48 | +0.14 ± 0.19 |
| month | 5 | 0.072 ± 0.038 | 0.129 | 0.081 | 0.89 | +0.11 ± 0.15 |
| month | 6 | 0.122 ± 0.029 | 0.131 | 0.081 | 1.50 | +0.11 ± 0.17 |
| month | 7 | 0.096 ± 0.044 | 0.120 | 0.077 | 1.25 | +0.31 ± 0.30 |
| month | 8 | 0.061 ± 0.038 | 0.125 | 0.077 | 0.79 | +0.23 ± 0.27 |
| month | 9 | 0.105 ± 0.048 | 0.123 | 0.077 | 1.36 | +0.05 ± 0.24 |
| month | 10 | 0.108 ± 0.028 | 0.131 | 0.090 | 1.21 | +0.23 ± 0.23 |
| month | 11 | 0.081 ± 0.047 | 0.128 | 0.090 | 0.90 | +1.00 ± 0.24 |
| month | 12 | 0.207 ± 0.030 | 0.133 | 0.090 | 2.32 | -0.37 ± 0.17 |
| season | winter | 0.100 ± 0.023 | 0.078 | 0.078 | 1.28 | +0.07 ± 0.21 |
| season | spring | 0.094 ± 0.023 | 0.081 | 0.081 | 1.15 | +0.13 ± 0.25 |
| season | summer | 0.080 ± 0.027 | 0.077 | 0.077 | 1.05 | +0.09 ± 0.22 |
| season | autumn | 0.149 ± 0.020 | 0.090 | 0.090 | 1.67 | -0.50 ± 0.16 |
| pair | 55 pairs: median (range) | 0.104 (0.000–0.277) | 0.128 | 0.082 | 1.25 | |

## Year-to-year change of the skew-t shape (experiments/skew_years.py)

Jones-Faddy skew-t (mu, sigma, nu, g) fitted by maximum likelihood to each zone's standardised errors (as in the family section above), whole day, per calendar year and per season-year. g = 1/nu_R - 1/nu_L (g > 0: heavier tail on the actual-above-forecast side). se: 1-day bootstrap with refits (200 per cell, whole days resampled, seeds [20261113, cell, zone]) times sqrt(f(n)/(1 - f(n)/n)) from the day-to-day ACF of the daily influence sums (sandwich influence; pooled over zones and season-years, centring-corrected, Sokal window, as nyiso_params). The sandwich se alone is not used: in cells at the boundary 1/nu_L or 1/nu_R -> 0 it collapses to ~0.
tau_int of the daily influence: g 1.46 (M = 8 days), 1/nu 1.55 (M = 8 days).

**g per zone and calendar year** (± ACF-aware se)

| zone | 2015 | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 | mean | rms se |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| WEST | +0.001 ± 0.008 | +0.011 ± 0.014 | -0.002 ± 0.008 | +0.004 ± 0.005 | +0.002 ± 0.008 | -0.015 ± 0.009 | -0.007 ± 0.007 | -0.031 ± 0.012 | -0.037 ± 0.014 | -0.020 ± 0.017 | -0.001 ± 0.016 | -0.009 | 0.011 |
| GENESE | +0.015 ± 0.009 | +0.056 ± 0.028 | -0.004 ± 0.019 | +0.022 ± 0.011 | +0.005 ± 0.010 | -0.001 ± 0.013 | +0.010 ± 0.011 | +0.015 ± 0.014 | -0.002 ± 0.014 | +0.010 ± 0.014 | +0.026 ± 0.013 | +0.014 | 0.015 |
| CENTRL | +0.016 ± 0.009 | +0.043 ± 0.023 | +0.020 ± 0.011 | -0.005 ± 0.009 | +0.002 ± 0.011 | -0.012 ± 0.012 | -0.002 ± 0.005 | -0.006 ± 0.012 | -0.001 ± 0.013 | -0.003 ± 0.009 | -0.004 ± 0.011 | +0.004 | 0.012 |
| NORTH | -0.014 ± 0.019 | -0.038 ± 0.018 | -0.009 ± 0.011 | -0.041 ± 0.017 | -0.034 ± 0.010 | -0.015 ± 0.012 | -0.013 ± 0.014 | -0.082 ± 0.027 | -0.101 ± 0.024 | -0.096 ± 0.021 | -0.074 ± 0.014 | -0.047 | 0.018 |
| MHKVL | +0.014 ± 0.009 | +0.008 ± 0.010 | +0.001 ± 0.002 | -0.000 ± 0.001 | -0.002 ± 0.003 | -0.001 ± 0.004 | +0.000 ± 0.003 | +0.002 ± 0.006 | +0.001 ± 0.007 | +0.047 ± 0.016 | +0.017 ± 0.016 | +0.008 | 0.009 |
| CAPITL | +0.012 ± 0.008 | -0.007 ± 0.011 | +0.003 ± 0.009 | -0.004 ± 0.009 | -0.013 ± 0.009 | -0.005 ± 0.012 | +0.007 ± 0.006 | -0.010 ± 0.009 | -0.006 ± 0.011 | +0.005 ± 0.013 | +0.004 ± 0.009 | -0.001 | 0.010 |
| HUDVL | +0.008 ± 0.006 | +0.031 ± 0.015 | +0.054 ± 0.015 | -0.000 ± 0.011 | +0.011 ± 0.017 | +0.011 ± 0.018 | +0.022 ± 0.010 | +0.009 ± 0.009 | -0.002 ± 0.014 | +0.039 ± 0.011 | +0.028 ± 0.013 | +0.019 | 0.013 |
| MILLWD | +0.037 ± 0.012 | +0.022 ± 0.019 | +0.018 ± 0.011 | -0.015 ± 0.014 | +0.001 ± 0.007 | +0.003 ± 0.018 | +0.021 ± 0.011 | +0.010 ± 0.015 | -0.008 ± 0.012 | +0.011 ± 0.013 | +0.014 ± 0.013 | +0.010 | 0.013 |
| DUNWOD | +0.013 ± 0.013 | +0.003 ± 0.014 | +0.036 ± 0.016 | -0.017 ± 0.015 | +0.028 ± 0.023 | -0.022 ± 0.018 | -0.005 ± 0.016 | +0.014 ± 0.014 | -0.010 ± 0.019 | +0.030 ± 0.015 | +0.026 ± 0.012 | +0.009 | 0.016 |
| NYC | -0.021 ± 0.016 | +0.034 ± 0.024 | +0.017 ± 0.021 | -0.000 ± 0.024 | -0.003 ± 0.021 | -0.033 ± 0.018 | -0.002 ± 0.012 | +0.051 ± 0.018 | +0.031 ± 0.018 | +0.068 ± 0.018 | +0.044 ± 0.023 | +0.017 | 0.019 |
| LONGIL | +0.017 ± 0.014 | +0.021 ± 0.013 | +0.046 ± 0.018 | +0.038 ± 0.015 | +0.025 ± 0.018 | -0.035 ± 0.018 | +0.017 ± 0.013 | +0.018 ± 0.013 | +0.021 ± 0.014 | +0.037 ± 0.011 | +0.059 ± 0.018 | +0.024 | 0.015 |

**sd of the one-year change sigma_D** (same zone and period, consecutive years, net of sampling noise). se: 1000 resamples of year pairs and zones (seed 20261113). 'not separable': sigma_D^2 < 2 se; bound = one-sided 95%. Skewness step: half the change in skewness over g_bar ± sigma_D (or the bound) at the zone's all-years nu (pooled / median rows: median nu and g_bar).

| period | parameter | pooled sigma_D ± se | median zone | sigma_yr | se of one cell | skewness step |
|---|---|---|---|---|---|---|
| year | g | not separable: ≤ 0.0193 (estimate 0.0130 ± 0.0052) | 0.0146 | 0.0153 | 0.0141 | 0.254 |
| year | 1/ν | not separable: ≤ 0.0522 (estimate 0.0382 ± 0.0110) | 0.0345 | 0.0305 | 0.0326 |  |
| season | g | not separable: ≤ 0.0437 (estimate 0.0301 ± 0.0109) | 0.0179 | 0.0237 | 0.0281 | 0.582 |
| season | 1/ν | 0.0576 ± 0.0143 | 0.0566 | 0.0422 | 0.0563 |  |

**Per zone, calendar year, g**: sigma_D ± se (year pairs) or the 95% bound, and the skewness step.

| zone | sigma_D(g) | sigma_yr | skewness step |
|---|---|---|---|
| WEST | ≤ 0.0068 | 0.0103 | 0.086 |
| GENESE | ≤ 0.0264 | 0.0082 | 0.370 |
| CENTRL | ≤ 0.0043 | 0.0102 | 0.054 |
| NORTH | ≤ 0.0298 | 0.0303 | 0.473 |
| MHKVL | ≤ 0.0214 | 0.0115 | 0.301 |
| CAPITL | ≤ 0.0000 | 0.0000 | 0.000 |
| HUDVL | ≤ 0.0278 | 0.0116 | 0.370 |
| MILLWD | ≤ 0.0085 | 0.0055 | 0.109 |
| DUNWOD | 0.0243 ± 0.0067 | 0.0122 | 0.358 |
| NYC | ≤ 0.0294 | 0.0248 | 0.513 |
| LONGIL | ≤ 0.0312 | 0.0186 | 0.467 |
