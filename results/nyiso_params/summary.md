# Year-to-year uncertainty of the error-model parameters (nyiso zones)

Day-ahead errors, nyiso (2005-03-01 to 2026-02-28, 7627 days, 183,048 hours, 2,013,518 zone-hours, 11 zones). Parameters per (zone, period, year, hour block). se: 200 Poisson bootstrap replicates over single days (seed 20261131) times sqrt of the variance factor from the day-to-day autocorrelation (next section). tau: sd of the parameter across years for the same period and block; dsd: sd of its change from one year to the next; both net of sampling noise. se: rms sampling se of one period-year. b = bias/sd; log_s = log(sd/load); inv_nu = 1/nu of the Student-t by maximum likelihood (errors standardised per cell); inv_nu_k = 1/nu of the Student-t with the measured excess kurtosis; rho per zone pair. Pooled over zones (55 pairs for rho) unless stated.

## Sampling se from the day-to-day autocorrelation

Each estimate is, to first order, a mean over its days of a daily influence value (params.influence: the daily mean of z for b, of (z^2 - 1)/2 for log_s, z^3 and z^4 terms for skew and exkurt, z_i z_j for rho, the day's log-likelihood slope in 1/nu at the cell's MLE for inv_nu; inv_nu_sum is that slope summed over zones, used for 1/nu pooled over zones; inv_nu_k uses exkurt's). Its autocorrelation r_k at day lags k is pooled over all years and zones (pairs), from series centred within season-year cells, with the seasonal shape shared by all years (3 harmonics of the day of year) removed. tau_int = 1 + 2 sum_(k<=M) r_k, with Sokal's window: M is the smallest lag with M >= 5 tau_int(M), capped at 30 days. se of tau_int: 200 resamples of the 21 season-years.

The se of a cell of n days is the 1-day bootstrap se times sqrt(f(n) / (1 - f(n)/n)), f(n) = 1 + 2 sum_(k<=min(M, n-1)) (1 - k/n) r_k: f(n)/n is the variance of a mean of n correlated days in units of one day's, and 1 - f(n)/n corrects the 1-day bootstrap, which resamples days centred on the cell's own mean. The same r_k serve month cells (~30 days), which are too short to estimate r_k in.

Centring within cells of n days biases each r_k by about -f/n (the variance of the cell mean). tau_int uses r_k corrected to first order, r_k = r_raw (1 - f/n) + f/n; 'raw' is without the correction, 'first r <= 0' sums up to the first non-positive r_k instead of Sokal's window. 'bias per lag' is f/n for season-year cells (n = mean days per cell).

| parameter | tau_int | se | M (days) | raw | first r <= 0 | bias per lag f/n | r_1 | r_2 | r_3 | r_5 | r_7 | r_14 | r_21 | r_30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | 2.33 | 0.31 | 12 | 1.80 | 2.37 | 0.025 | 0.431 | 0.138 | 0.058 | 0.021 | -0.000 | 0.029 | 0.024 | -0.003 |
| log_s | 2.53 | 0.29 | 13 | 1.95 | 2.55 | 0.027 | 0.339 | 0.118 | 0.063 | 0.031 | 0.041 | 0.006 | -0.003 | -0.016 |
| skew | 1.34 | 0.16 | 7 | 1.16 | 1.34 | 0.015 | 0.094 | 0.022 | 0.010 | 0.015 | 0.002 | -0.002 | -0.020 | 0.009 |
| exkurt | 2.23 | 0.56 | 12 | 1.75 | 2.23 | 0.024 | 0.140 | 0.109 | 0.067 | 0.040 | 0.055 | -0.003 | -0.046 | -0.008 |
| rho | 1.65 | 0.05 | 9 | 1.38 | 1.66 | 0.018 | 0.237 | 0.036 | 0.020 | 0.013 | 0.003 | 0.001 | -0.006 | -0.003 |
| inv_nu | 3.78 | 0.47 | 19 | 2.60 | 3.78 | 0.040 | 0.310 | 0.158 | 0.124 | 0.094 | 0.092 | 0.038 | -0.007 | 0.003 |
| inv_nu_sum | 4.86 | 0.83 | 25 | 3.19 | 4.90 | 0.051 | 0.388 | 0.217 | 0.170 | 0.128 | 0.113 | 0.071 | 0.020 | 0.002 |

**tau_int by 4-h block** (± se)

| parameter | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| b | 1.82 ± 0.06 | 2.06 ± 0.15 | 2.06 ± 0.22 | 1.71 ± 0.06 | 1.87 ± 0.19 | 2.19 ± 0.28 | 2.33 ± 0.31 |
| log_s | 1.90 ± 0.28 | 2.01 ± 0.32 | 2.24 ± 0.25 | 1.82 ± 0.13 | 1.90 ± 0.23 | 2.26 ± 0.24 | 2.53 ± 0.29 |
| skew | 1.53 ± 0.20 | 1.27 ± 0.11 | 1.80 ± 0.40 | 1.17 ± 0.06 | 1.15 ± 0.10 | 1.38 ± 0.23 | 1.34 ± 0.16 |
| exkurt | 2.05 ± 0.66 | 2.32 ± 0.60 | 2.75 ± 0.73 | 1.99 ± 0.31 | 2.03 ± 0.40 | 2.34 ± 0.46 | 2.23 ± 0.56 |
| rho | 1.35 ± 0.06 | 1.46 ± 0.09 | 1.37 ± 0.05 | 1.34 ± 0.04 | 1.34 ± 0.05 | 1.45 ± 0.05 | 1.65 ± 0.05 |
| inv_nu | 3.19 ± 0.43 | 2.69 ± 0.42 | 2.53 ± 0.43 | 2.19 ± 0.29 | 2.50 ± 0.41 | 2.87 ± 0.32 | 3.78 ± 0.47 |
| inv_nu_sum | 5.78 ± 1.71 | 3.30 ± 1.02 | 2.31 ± 0.34 | 2.15 ± 0.40 | 3.15 ± 0.37 | 4.34 ± 1.17 | 4.86 ± 0.83 |

**rms se of one cell, whole day**: 1-day bootstrap; autocorrelation-based (used throughout); 7-day block bootstrap (previously used). In month cells the 7-day bootstrap has only 4-5 blocks.

| parameter | season 1-day | season ACF | season 7-day | month 1-day | month ACF | month 7-day |
|---|---|---|---|---|---|---|
| b | 0.0983 | 0.1513 | 0.1409 | 0.1638 | 0.2562 | 0.2615 |
| log_s | 0.0726 | 0.1158 | 0.0976 | 0.1029 | 0.1648 | 0.1422 |
| skew | 0.5189 | 0.6030 | 0.5550 | 0.5186 | 0.6080 | 0.5458 |
| exkurt | 7.4759 | 11.1615 | 8.1036 | 6.0449 | 8.9904 | 6.0055 |
| inv_nu_k | 0.0318 | 0.0474 | 0.0358 | 0.0393 | 0.0584 | 0.0426 |
| inv_nu | 0.0392 | 0.0760 | 0.0491 | 0.0598 | 0.1145 | 0.0699 |
| rho | 0.0630 | 0.0814 | 0.0770 | 0.0974 | 0.1273 | 0.1201 |

## Parameter uncertainty by season, whole day

Per parameter and season: median over zones of the mean value; raw (rms over zones), tau and dsd pooled over zones (sqrt of the mean unclipped variance); median se. Years per cell in the last column.

| parameter | season | mean | raw | tau | dsd | se (one year) | years |
|---|---|---|---|---|---|---|---|
| b | winter | 0.895 | 0.408 | 0.370 | 0.354 | 0.143 | 21 |
| b | spring | 0.751 | 0.372 | 0.344 | 0.291 | 0.131 | 21 |
| b | summer | 0.481 | 0.407 | 0.381 | 0.367 | 0.134 | 21 |
| b | autumn | 0.766 | 0.388 | 0.359 | 0.349 | 0.138 | 21 |
| log_s | winter | -3.398 | 0.206 | 0.158 | 0.128 | 0.129 | 21 |
| log_s | spring | -3.224 | 0.189 | 0.153 | 0.125 | 0.107 | 21 |
| log_s | summer | -3.066 | 0.177 | 0.143 | 0.108 | 0.096 | 21 |
| log_s | autumn | -3.299 | 0.225 | 0.193 | 0.220 | 0.121 | 21 |
| skew | winter | 0.301 | 1.231 | 0.968 | 1.062 | 0.550 | 21 |
| skew | spring | 0.211 | 0.739 | 0.524 | 0.551 | 0.405 | 21 |
| skew | summer | -0.233 | 1.161 | 0.963 | 1.288 | 0.320 | 21 |
| skew | autumn | 0.172 | 0.707 | 0.563 | 0.756 | 0.433 | 21 |
| exkurt | winter | 3.517 | 18.076 | 9.976 | 11.006 | 6.324 | 21 |
| exkurt | spring | 2.343 | 6.424 | 0.000 | 0.000 | 2.333 | 21 |
| exkurt | summer | 1.910 | 20.758 | 14.539 | 21.819 | 1.569 | 21 |
| exkurt | autumn | 3.076 | 3.066 | 0.619 | 0.685 | 2.476 | 21 |
| inv_nu_k | winter | 0.112 | 0.068 | 0.042 | 0.031 | 0.052 | 21 |
| inv_nu_k | spring | 0.128 | 0.055 | 0.026 | 0.013 | 0.048 | 21 |
| inv_nu_k | summer | 0.121 | 0.044 | 0.000 | 0.000 | 0.044 | 21 |
| inv_nu_k | autumn | 0.128 | 0.048 | 0.021 | 0.026 | 0.043 | 21 |
| inv_nu | winter | 0.137 | 0.094 | 0.058 | 0.045 | 0.076 | 21 |
| inv_nu | spring | 0.168 | 0.077 | 0.011 | 0.000 | 0.077 | 21 |
| inv_nu | summer | 0.164 | 0.069 | 0.000 | 0.000 | 0.079 | 21 |
| inv_nu | autumn | 0.157 | 0.072 | 0.000 | 0.000 | 0.077 | 21 |
| rho | winter | 0.382 | 0.134 | 0.105 | 0.106 | 0.082 | 21 |
| rho | spring | 0.303 | 0.116 | 0.081 | 0.071 | 0.084 | 21 |
| rho | summer | 0.278 | 0.112 | 0.081 | 0.058 | 0.078 | 21 |
| rho | autumn | 0.270 | 0.130 | 0.101 | 0.115 | 0.082 | 21 |

## Spread over zones of tau (seasons pooled, whole day)

tau per zone, pooled over the four seasons. Shows whether one tau serves all zones.

| zone | b | log_s | skew | exkurt | inv_nu_k | inv_nu |
|---|---|---|---|---|---|---|
| CAPITL | 0.298 | 0.098 | 0.633 | 5.355 | 0.016 | 0.000 |
| CENTRL | 0.301 | 0.110 | 0.596 | 4.167 | 0.016 | 0.000 |
| DUNWOD | 0.215 | 0.169 | 0.426 | 0.398 | 0.021 | 0.000 |
| GENESE | 0.333 | 0.097 | 0.699 | 4.688 | 0.031 | 0.051 |
| HUDVL | 0.205 | 0.127 | 0.620 | 0.950 | 0.029 | 0.046 |
| LONGIL | 0.133 | 0.150 | 0.565 | 1.753 | 0.020 | 0.007 |
| MHKVL | 0.797 | 0.103 | 0.190 | 0.000 | 0.048 | 0.045 |
| MILLWD | 0.176 | 0.226 | 0.735 | 10.113 | 0.037 | 0.000 |
| NORTH | 0.523 | 0.318 | 1.847 | 25.757 | 0.028 | 0.060 |
| NYC | 0.216 | 0.154 | 0.623 | 1.411 | 0.000 | 0.000 |
| WEST | 0.273 | 0.084 | 0.497 | 3.664 | 0.017 | 0.000 |

## Hour of day

Median over zones of the parameter's mean over years, by season and 4-h block (local time, hour beginning), and tau pooled over zones. Differences between blocks larger than tau mean the distribution depends on the hour.

**b** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.752 (0.431) | 1.041 (0.366) | 1.047 (0.506) | 0.914 (0.471) | 1.079 (0.381) | 0.739 (0.411) |
| spring | 0.756 (0.422) | 0.964 (0.386) | 0.820 (0.490) | 0.686 (0.459) | 0.830 (0.337) | 0.743 (0.348) |
| summer | 0.528 (0.476) | 0.785 (0.508) | 0.699 (0.522) | 0.481 (0.379) | 0.362 (0.384) | 0.351 (0.436) |
| autumn | 0.681 (0.395) | 0.931 (0.396) | 0.923 (0.461) | 0.794 (0.427) | 0.832 (0.368) | 0.620 (0.413) |

**log_s** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | -3.555 (0.203) | -3.494 (0.198) | -3.373 (0.231) | -3.237 (0.206) | -3.547 (0.180) | -3.569 (0.162) |
| spring | -3.466 (0.185) | -3.445 (0.198) | -3.273 (0.237) | -3.027 (0.237) | -3.147 (0.124) | -3.432 (0.149) |
| summer | -3.239 (0.198) | -3.301 (0.197) | -3.208 (0.161) | -3.031 (0.143) | -2.989 (0.149) | -3.083 (0.159) |
| autumn | -3.437 (0.265) | -3.401 (0.259) | -3.323 (0.233) | -3.188 (0.212) | -3.377 (0.182) | -3.452 (0.223) |

**skew** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.349 (0.994) | 0.281 (1.147) | -0.090 (0.684) | -0.007 (0.872) | 0.073 (0.853) | 0.061 (0.629) |
| spring | 0.034 (0.684) | 0.092 (0.774) | 0.154 (0.393) | 0.238 (0.619) | 0.198 (0.631) | 0.140 (0.507) |
| summer | -0.037 (0.391) | 0.182 (0.694) | 0.006 (0.479) | -0.327 (1.015) | -0.397 (0.310) | -0.171 (0.405) |
| autumn | 0.055 (0.617) | 0.027 (0.671) | 0.037 (0.640) | 0.150 (0.594) | 0.134 (0.589) | 0.150 (0.630) |

**exkurt** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 3.164 (6.715) | 3.985 (8.539) | 2.475 (3.877) | 1.921 (8.720) | 2.025 (5.910) | 1.693 (3.257) |
| spring | 3.145 (4.611) | 1.380 (7.267) | 1.426 (0.000) | 1.680 (3.051) | 1.742 (3.885) | 2.212 (1.170) |
| summer | 1.301 (1.458) | 1.128 (7.406) | 0.993 (2.781) | 0.956 (8.621) | 1.073 (1.299) | 0.823 (1.514) |
| autumn | 2.938 (3.669) | 2.419 (3.963) | 2.865 (1.683) | 1.918 (1.744) | 1.858 (0.993) | 2.122 (0.791) |

**inv_nu_k** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.084 (0.036) | 0.092 (0.034) | 0.085 (0.000) | 0.064 (0.035) | 0.077 (0.036) | 0.083 (0.032) |
| spring | 0.113 (0.022) | 0.088 (0.013) | 0.085 (0.000) | 0.086 (0.037) | 0.096 (0.030) | 0.113 (0.011) |
| summer | 0.092 (0.000) | 0.081 (0.000) | 0.080 (0.000) | 0.071 (0.012) | 0.076 (0.014) | 0.075 (0.008) |
| autumn | 0.104 (0.028) | 0.096 (0.024) | 0.081 (0.000) | 0.103 (0.028) | 0.100 (0.019) | 0.111 (0.000) |

**inv_nu** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.111 (0.000) | 0.117 (0.058) | 0.106 (0.028) | 0.086 (0.032) | 0.099 (0.034) | 0.105 (0.000) |
| spring | 0.145 (0.000) | 0.115 (0.000) | 0.102 (0.000) | 0.110 (0.042) | 0.133 (0.022) | 0.149 (0.000) |
| summer | 0.126 (0.000) | 0.108 (0.000) | 0.106 (0.000) | 0.094 (0.000) | 0.099 (0.000) | 0.105 (0.000) |
| autumn | 0.145 (0.000) | 0.128 (0.031) | 0.115 (0.000) | 0.132 (0.031) | 0.137 (0.000) | 0.152 (0.000) |

**rho** (mean; tau in brackets)

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 |
|---|---|---|---|---|---|---|
| winter | 0.339 (0.138) | 0.364 (0.126) | 0.299 (0.118) | 0.353 (0.110) | 0.413 (0.119) | 0.397 (0.124) |
| spring | 0.189 (0.089) | 0.316 (0.122) | 0.258 (0.093) | 0.301 (0.081) | 0.312 (0.074) | 0.269 (0.093) |
| summer | 0.274 (0.081) | 0.300 (0.082) | 0.246 (0.083) | 0.247 (0.079) | 0.287 (0.080) | 0.295 (0.074) |
| autumn | 0.203 (0.107) | 0.302 (0.104) | 0.201 (0.104) | 0.242 (0.113) | 0.296 (0.099) | 0.271 (0.107) |

## By calendar month, whole day

tau pooled over zones (pairs for rho), and the median mean in brackets.

| month | years | b | log_s | skew | exkurt | inv_nu_k | inv_nu | rho |
|---|---|---|---|---|---|---|---|---|
| 1 | 21 | 0.355 (1.015) | 0.158 (-3.481) | 1.069 (0.226) | 16.899 (1.159) | 0.029 (0.068) | 0.000 (0.088) | 0.115 (0.406) |
| 2 | 21 | 0.449 (0.959) | 0.197 (-3.445) | 0.436 (-0.031) | 2.596 (0.821) | 0.036 (0.063) | 0.000 (0.088) | 0.098 (0.381) |
| 3 | 21 | 0.419 (0.805) | 0.172 (-3.350) | 0.486 (0.182) | 0.915 (1.611) | 0.029 (0.085) | 0.000 (0.130) | 0.093 (0.349) |
| 4 | 21 | 0.377 (0.839) | 0.164 (-3.291) | 0.791 (0.134) | 12.857 (1.329) | 0.028 (0.083) | 0.000 (0.118) | 0.095 (0.331) |
| 5 | 21 | 0.469 (0.719) | 0.145 (-3.126) | 0.836 (0.232) | 8.003 (1.840) | 0.000 (0.111) | 0.000 (0.141) | 0.080 (0.267) |
| 6 | 21 | 0.466 (0.575) | 0.117 (-3.066) | 0.983 (-0.075) | 11.942 (1.329) | 0.000 (0.100) | 0.000 (0.138) | 0.086 (0.266) |
| 7 | 21 | 0.325 (0.427) | 0.130 (-3.013) | 0.447 (-0.364) | 3.048 (1.181) | 0.006 (0.086) | 0.000 (0.122) | 0.094 (0.292) |
| 8 | 21 | 0.448 (0.438) | 0.168 (-3.180) | 0.697 (-0.219) | 9.224 (1.720) | 0.000 (0.100) | 0.000 (0.152) | 0.083 (0.286) |
| 9 | 21 | 0.421 (0.606) | 0.165 (-3.234) | 0.365 (0.182) | 0.000 (0.921) | 0.000 (0.071) | 0.000 (0.104) | 0.113 (0.317) |
| 10 | 21 | 0.425 (0.894) | 0.262 (-3.358) | 0.614 (0.169) | 0.000 (1.859) | 0.026 (0.089) | 0.000 (0.126) | 0.104 (0.257) |
| 11 | 21 | 0.400 (1.009) | 0.204 (-3.510) | 0.413 (0.153) | 1.209 (1.035) | 0.031 (0.076) | 0.000 (0.100) | 0.106 (0.283) |
| 12 | 21 | 0.386 (0.893) | 0.162 (-3.366) | 0.997 (0.143) | 9.600 (2.578) | 0.030 (0.102) | 0.000 (0.140) | 0.114 (0.383) |

## Neighbouring months

Per zone and month, the mean over the 21 season-years of the month-year values (whole day); its se is raw/sqrt(years). Distance between month m and m+1: rms over zones of (difference / combined se); about 1 means the two months cannot be distinguished. 'mean' rows: median over zones of the monthly mean.

| parameter | 1-2 | 2-3 | 3-4 | 4-5 | 5-6 | 6-7 | 7-8 | 8-9 | 9-10 | 10-11 | 11-12 | 12-1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b distance | 1.4 | 1.4 | 0.7 | 1.1 | 1.8 | 1.1 | 0.8 | 1.4 | 2.2 | 1.5 | 1.1 | 1.9 |
| b mean (month m) | 1.015 | 0.959 | 0.805 | 0.839 | 0.719 | 0.575 | 0.427 | 0.438 | 0.606 | 0.894 | 1.009 | 0.893 |
| log_s distance | 0.7 | 2.0 | 2.0 | 2.0 | 2.2 | 1.0 | 1.8 | 0.7 | 2.3 | 1.6 | 1.5 | 1.5 |
| log_s mean (month m) | -3.481 | -3.445 | -3.350 | -3.291 | -3.126 | -3.066 | -3.013 | -3.180 | -3.234 | -3.358 | -3.510 | -3.366 |
| inv_nu distance | 0.6 | 1.1 | 0.8 | 1.8 | 1.2 | 1.1 | 0.9 | 1.4 | 1.1 | 1.3 | 1.5 | 1.6 |
| inv_nu mean (month m) | 0.088 | 0.088 | 0.130 | 0.118 | 0.141 | 0.138 | 0.122 | 0.152 | 0.104 | 0.126 | 0.100 | 0.140 |
| rho distance | 0.8 | 1.2 | 0.9 | 1.6 | 1.6 | 1.4 | 1.0 | 1.1 | 1.6 | 1.4 | 1.9 | 0.9 |
| rho mean (month m) | 0.406 | 0.381 | 0.349 | 0.331 | 0.267 | 0.266 | 0.292 | 0.286 | 0.317 | 0.257 | 0.283 | 0.383 |

## Sampling error against year-to-year variation

rms se over rms tau (zones and seasons pooled, whole day); below 1: one season of data is more precise than the parameter is stable.

| parameter | se / tau |
|---|---|
| b | 0.42 |
| log_s | 0.71 |
| skew | 0.77 |
| exkurt | 1.27 |
| inv_nu_k | 1.81 |
| inv_nu | 3.86 |
| rho | 0.88 |

## Reblocking: se against bootstrap block length (comparison)

rms bootstrap se (whole day) by the length L of the resampled runs of consecutive days, against the autocorrelation-based se (last row). The block bootstrap agrees with it up to L of about a week; for longer blocks it also picks up drift within the season, and season-year cells (~90 days) hold few blocks.

| L (days) | b (one season-year) | log_s (one season-year) | skew (one season-year) | exkurt (one season-year) | inv_nu_k (one season-year) | inv_nu (one season-year) | rho (one season-year) | inv_nu (pooled over years, per zone) | inv_nu (pooled over years and zones) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.0975 | 0.0718 | 0.5103 | 7.2471 | 0.0319 | 0.0391 | 0.0629 | 0.0096 | 0.0050 |
| 2 | 0.1164 | 0.0815 | 0.5338 | 7.4501 | 0.0336 | 0.0431 | 0.0696 | 0.0110 | 0.0059 |
| 3 | 0.1258 | 0.0872 | 0.5448 | 7.5989 | 0.0345 | 0.0453 | 0.0718 | 0.0114 | 0.0061 |
| 5 | 0.1365 | 0.0943 | 0.5567 | 7.7926 | 0.0359 | 0.0476 | 0.0755 | 0.0122 | 0.0066 |
| 7 | 0.1409 | 0.0976 | 0.5550 | 8.1036 | 0.0358 | 0.0491 | 0.0770 | 0.0128 | 0.0069 |
| 10 | 0.1489 | 0.1061 | 0.5548 | 7.8929 | 0.0374 | 0.0512 | 0.0789 | 0.0130 | 0.0073 |
| 14 | 0.1577 | 0.1116 | 0.5790 | 8.5662 | 0.0384 | 0.0535 | 0.0824 | 0.0137 | 0.0077 |
| 21 | 0.1729 | 0.1201 | 0.5744 | 8.6786 | 0.0393 | 0.0554 | 0.0854 | 0.0148 | 0.0086 |
| 30 | 0.2023 | 0.1346 | 0.5715 | 8.3985 | 0.0410 | 0.0580 | 0.0905 | 0.0159 | 0.0097 |
| 45 | 0.2317 | 0.1388 | 0.5452 | 7.5293 | 0.0411 | 0.0571 | 0.0920 | 0.0166 | 0.0102 |
| 60 | 0.2222 | 0.1365 | 0.5213 | 6.6882 | 0.0391 | 0.0560 | 0.0882 | 0.0173 | 0.0107 |
| ACF | 0.1513 | 0.1158 | 0.6030 | 11.1615 | 0.0474 | 0.0760 | 0.0814 | 0.0184 | 0.0103 |

## Seasonal curve and year-to-year departures

Per (zone, parameter, block): a harmonic regression theta(m) = c + sum_(h<=H) a_h cos(h t) + b_h sin(h t), t = 2 pi (m - 0.5)/12, through the month-year estimates of all 21 season-years (252 values), weighted by 1/(se^2 + sigma_yr^2) with the autocorrelation-based se, sigma_yr re-estimated each iteration. Departure d = month-year value - curve. sigma_yr^2 = sum d^2 / (n - p) - mean se^2: the variance of the departures net of sampling noise. The curve's se is a jackknife over years (a year's months are left out together, as their departures are correlated).

**Number of harmonics.** For each H the curve is refitted leaving out one year at a time and that year's 12 months predicted. H is the smallest whose mean squared prediction error (over zones and left-out years) is within one se of the best H's (one-se rule; se of the mean over zones of the paired difference). Q = sum_m dbar_m^2 / var(dbar_m), dbar_m the mean departure of month m over years and var(dbar_m) = (sigma_yr^2 + mean se_m^2)/years, summed over zones, is a second check: about chi2 with zones x (12 - p) df if the curve fits. Correlation between a year's months, and between zones, makes Q more variable than that, so its p-value is only a guide. Columns H = h: mean over zones of the leave-one-year-out error minus the best H's (its se). Whole day:

| parameter | H=0: cv − best (se) | H=1: cv − best (se) | H=2: cv − best (se) | H=3: cv − best (se) | H=4: cv − best (se) | chosen H | Q/df at chosen H | p |
|---|---|---|---|---|---|---|---|---|
| b | 0.038 (0.01) | 0.006 (0.003) | 0.0016 (0.001) | 0.00048 (0.0003) | 0 (0) | 4 | 0.98 | 0.5 |
| log_s | 0.024 (0.007) | 0.0017 (0.0009) | 0.00094 (0.0006) | 0.00063 (0.0002) | 0 (0) | 4 | 1.84 | 0.0022 |
| skew | 0.038 (0.01) | 0.02 (0.006) | 0.0038 (0.003) | 0 (0) | 0.0018 (0.001) | 3 | 1.36 | 0.041 |
| exkurt | 0.077 (0.2) | 0.025 (0.09) | 0.1 (0.1) | 0 (0) | 0.1 (0.1) | 0 | 1.66 | 6.4e-06 |
| inv_nu_k | 2.6e-05 (3e-05) | 0 (0) | 5.3e-07 (2e-05) | 1.7e-05 (3e-05) | 4.1e-05 (3e-05) | 1 | 3.97 | 1.1e-36 |
| inv_nu | 0 (0) | 0.00013 (0.0002) | 0.00019 (0.0002) | 0.00037 (0.0002) | 0.00065 (0.0003) | 0 | 3.56 | 2.4e-36 |
| rho | 0.0033 (0.0009) | 0.00073 (0.0002) | 0 (0) | 1.7e-05 (3e-05) | 0.00011 (4e-05) | 2 | 1.68 | 1.2e-15 |

**Chosen H by block**

| parameter | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| b | 2 | 2 | 2 | 2 | 4 | 4 | 4 |
| log_s | 4 | 4 | 2 | 4 | 4 | 4 | 4 |
| skew | 0 | 0 | 3 | 3 | 3 | 3 | 3 |
| exkurt | 3 | 4 | 4 | 3 | 0 | 3 | 0 |
| inv_nu_k | 3 | 3 | 3 | 3 | 2 | 4 | 1 |
| inv_nu | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| rho | 2 | 2 | 2 | 2 | 2 | 2 | 2 |

**Year-to-year variation around the curve, whole day.** Pooled over zones (pairs for rho): sigma_yr = sqrt(mean s2); raw = rms departure; se = rms se of one month-year; curve se = rms over months of the curve's se. Persistence: correlation of the departures of months k apart in the same year, net of sampling noise, sum over zones of mean(d_m d_(m+k)) / sum of sigma_yr^2 (sampling errors of different months are taken as independent). Near 1 at every k: a year's offset is one number for the year; falling with k: it changes from month to month. '—': sigma_yr^2 <= 0, the departures are no larger than the sampling noise.

| parameter | sigma_yr | raw | se (one month) | curve se | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|---|---|---|---|---|
| b | 0.413 | 0.486 | 0.256 | 0.101 | 0.84 | 0.77 | 0.72 | 0.64 | 0.64 | 0.55 |
| log_s | 0.176 | 0.241 | 0.165 | 0.046 | 0.79 | 0.64 | 0.56 | 0.53 | 0.56 | 0.46 |
| skew | 0.728 | 0.949 | 0.608 | 0.088 | 0.24 | 0.08 | 0.14 | 0.06 | 0.06 | 0.11 |
| exkurt | 8.679 | 12.496 | 8.990 | 0.151 | 0.26 | 0.19 | 0.17 | 0.03 | 0.08 | 0.24 |
| inv_nu_k | 0.032 | 0.067 | 0.058 | 0.011 | 1.02 | 0.89 | 0.67 | 0.59 | 0.75 | 0.93 |
| inv_nu | 0.000 | 0.101 | 0.115 | 0.021 | — | — | — | — | — | — |
| rho | 0.101 | 0.163 | 0.127 | 0.028 | 0.65 | 0.53 | 0.38 | 0.29 | 0.31 | 0.29 |

**sigma_yr by block** (curve-based, pooled over zones)

| parameter | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| b | 0.493 | 0.488 | 0.564 | 0.523 | 0.440 | 0.492 | 0.413 |
| log_s | 0.230 | 0.227 | 0.228 | 0.223 | 0.171 | 0.192 | 0.176 |
| skew | 0.537 | 0.608 | 0.437 | 0.615 | 0.506 | 0.477 | 0.728 |
| exkurt | 2.378 | 2.627 | 1.909 | 3.471 | 1.779 | 1.490 | 8.679 |
| inv_nu_k | 0.034 | 0.031 | 0.000 | 0.031 | 0.031 | 0.028 | 0.032 |
| inv_nu | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| rho | 0.120 | 0.126 | 0.108 | 0.110 | 0.111 | 0.119 | 0.101 |

**Curve-based against season-based year-to-year sd, whole day.** Season tau (the 'Parameter uncertainty by season' table, seasons and zones pooled) with the 7-day block-bootstrap se used before and with the autocorrelation-based se; month tau: the same per calendar month; sigma_yr: departures from the seasonal curve. A season value averages 3 months, so the sd of its departure implied by the month model is sigma_yr sqrt((3 + 4 c_1 + 2 c_2)/9), c_k the persistence above: equal to sigma_yr if a year's offset is one number, sigma_yr/sqrt(3) if months are independent.

| parameter | season tau, 7-day se | season tau, ACF se | month tau, ACF se | sigma_yr (curve) | implied season sd | c_1 |
|---|---|---|---|---|---|---|
| b | 0.368 | 0.364 | 0.414 | 0.413 | 0.387 | 0.84 |
| log_s | 0.174 | 0.163 | 0.174 | 0.176 | 0.160 | 0.79 |
| skew | 0.818 | 0.784 | 0.720 | 0.728 | 0.492 | 0.24 |
| exkurt | 11.679 | 8.803 | 8.421 | 8.679 | 6.082 | 0.26 |
| inv_nu_k | 0.041 | 0.026 | 0.022 | 0.032 | 0.032 | 1.02 |
| inv_nu | 0.061 | 0.020 | 0.000 | 0.000 | — | — |
| rho | 0.096 | 0.093 | 0.099 | 0.101 | 0.087 | 0.65 |

## Tail weight 1/nu pooled over years

Maximum-likelihood 1/nu from all years of a period together (errors standardised per period-year, so year-to-year changes in bias and spread do not fatten the tails), ± se: 1-day bootstrap times sqrt(f(n)) from the ACF of inv_nu (per zone) or inv_nu_sum (all zones), n = days in one period's run (91 for a season, 30 for a month, 365 for 'year'). Pooling assumes nu does not change from year to year (tau of inv_nu above). 'all zones' assumes one nu for every zone; 'year' pools all four seasons.

**All zones, by season and 4-h block**

| season | 0-3 | 4-7 | 8-11 | 12-15 | 16-19 | 20-23 | all |
|---|---|---|---|---|---|---|---|
| winter | 0.129 ± 0.023 | 0.133 ± 0.015 | 0.131 ± 0.011 | 0.103 ± 0.013 | 0.121 ± 0.017 | 0.119 ± 0.020 | 0.150 ± 0.013 |
| spring | 0.149 ± 0.014 | 0.126 ± 0.009 | 0.123 ± 0.010 | 0.125 ± 0.010 | 0.133 ± 0.012 | 0.154 ± 0.012 | 0.169 ± 0.008 |
| summer | 0.130 ± 0.017 | 0.112 ± 0.013 | 0.119 ± 0.009 | 0.116 ± 0.010 | 0.111 ± 0.012 | 0.111 ± 0.014 | 0.167 ± 0.010 |
| autumn | 0.185 ± 0.014 | 0.149 ± 0.010 | 0.145 ± 0.010 | 0.147 ± 0.011 | 0.171 ± 0.011 | 0.182 ± 0.015 | 0.185 ± 0.010 |
| year | 0.149 ± 0.009 | 0.130 ± 0.006 | 0.130 ± 0.005 | 0.123 ± 0.005 | 0.134 ± 0.007 | 0.142 ± 0.008 | 0.168 ± 0.005 |

**By zone and season, whole day**; Q = sum ((x - x_w)/se)^2 over zones, 10 df (95% point 18.3)

| zone | winter | spring | summer | autumn | year |
|---|---|---|---|---|---|
| CAPITL | 0.165 ± 0.018 | 0.144 ± 0.016 | 0.150 ± 0.017 | 0.137 ± 0.018 | 0.149 ± 0.008 |
| CENTRL | 0.155 ± 0.022 | 0.108 ± 0.018 | 0.145 ± 0.017 | 0.121 ± 0.018 | 0.133 ± 0.010 |
| DUNWOD | 0.139 ± 0.018 | 0.195 ± 0.017 | 0.196 ± 0.019 | 0.214 ± 0.019 | 0.187 ± 0.010 |
| GENESE | 0.173 ± 0.018 | 0.179 ± 0.017 | 0.174 ± 0.018 | 0.174 ± 0.015 | 0.175 ± 0.008 |
| HUDVL | 0.144 ± 0.019 | 0.215 ± 0.016 | 0.203 ± 0.015 | 0.219 ± 0.015 | 0.196 ± 0.008 |
| LONGIL | 0.185 ± 0.016 | 0.226 ± 0.014 | 0.222 ± 0.017 | 0.298 ± 0.013 | 0.236 ± 0.008 |
| MHKVL | 0.081 ± 0.022 | 0.070 ± 0.019 | 0.068 ± 0.016 | 0.062 ± 0.022 | 0.071 ± 0.011 |
| MILLWD | 0.119 ± 0.023 | 0.164 ± 0.019 | 0.176 ± 0.018 | 0.165 ± 0.019 | 0.157 ± 0.010 |
| NORTH | 0.174 ± 0.022 | 0.182 ± 0.018 | 0.201 ± 0.016 | 0.159 ± 0.017 | 0.179 ± 0.010 |
| NYC | 0.177 ± 0.019 | 0.226 ± 0.016 | 0.130 ± 0.023 | 0.273 ± 0.017 | 0.205 ± 0.010 |
| WEST | 0.126 ± 0.024 | 0.121 ± 0.021 | 0.143 ± 0.019 | 0.150 ± 0.021 | 0.135 ± 0.011 |
| Q | 23.4 | 84.3 | 66.6 | 166.1 | 215.3 |

**All zones, by calendar month, whole day** (standardised per month-year)

| month | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1/nu | 0.099 ± 0.014 | 0.099 ± 0.014 | 0.127 ± 0.012 | 0.126 ± 0.013 | 0.168 ± 0.015 | 0.149 ± 0.017 | 0.131 ± 0.016 | 0.151 ± 0.016 | 0.119 ± 0.013 | 0.147 ± 0.013 | 0.103 ± 0.013 | 0.155 ± 0.020 |

## Check on synthetic data

### Autocorrelation-based se

params.synthetic with day-to-day persistence: unit-variance Gaussian x = sqrt(1 - w) (hourly AR(1), 0.9) + sqrt(w) d, d constant within a day and AR(1) across days (0.7), w = 0.5; 12 years, 11 independent zones; b = 0, log s = log 0.05, skew, kurtosis and rho 0, all constant. The influence values are then Hermite polynomials of x (z, z^2 - 1, z^3 - 3z, z^4 - 6z^2 + 3; z_i z_j for rho), whose daily-mean autocovariances are exact (synthetic_daily_acov), giving the exact tau_int and the exact sd of a cell's estimate to first order. Empirical sd: spread of the estimates over all cells (the true values are constant), ± its se sd/sqrt(2 cells). Same pipeline and seeds as above.

| parameter | tau_int | se | M | exact |
|---|---|---|---|---|
| b | 3.99 | 0.18 | 21 | 4.29 |
| log_s | 2.00 | 0.05 | 11 | 2.03 |
| skew | 1.16 | 0.03 | 6 | 1.44 |
| exkurt | 1.03 | 0.04 | 6 | 1.22 |
| rho | 1.90 | 0.04 | 10 | 2.03 |

rms se of one cell (whole day) against the exact and empirical sd of the estimates

| parameter | cells | days | ACF se | 1-day bootstrap | 7-day bootstrap | exact sd | empirical sd |
|---|---|---|---|---|---|---|---|
| b | month-year (1584) | 30 | 0.3396 | 0.1641 | 0.3147 | 0.3124 | 0.3433 ± 0.0061 |
| log_s | month-year (1584) | 30 | 0.1313 | 0.0909 | 0.1256 | 0.1372 | 0.1323 ± 0.0024 |
| skew | month-year (1584) | 30 | 0.2452 | 0.2237 | 0.2437 | 0.3607 | 0.2727 ± 0.0048 |
| exkurt | month-year (1584) | 30 | 0.3835 | 0.3724 | 0.3805 | 0.6015 | 0.4201 ± 0.0075 |
| rho | month-year (7920) | 30 | 0.1747 | 0.1241 | 0.1558 | 0.1940 | 0.1755 ± 0.0014 |
| b | season-year (528) | 91 | 0.1863 | 0.0921 | 0.1584 | 0.1855 | 0.1982 ± 0.0061 |
| log_s | season-year (528) | 91 | 0.0789 | 0.0554 | 0.0715 | 0.0800 | 0.0813 ± 0.0025 |
| skew | season-year (528) | 91 | 0.1667 | 0.1540 | 0.1700 | 0.2091 | 0.1951 ± 0.0060 |
| exkurt | season-year (528) | 91 | 0.2677 | 0.2627 | 0.2789 | 0.3480 | 0.3156 ± 0.0097 |
| rho | season-year (2640) | 91 | 0.1058 | 0.0762 | 0.0981 | 0.1131 | 0.1106 ± 0.0015 |

Empirical sd of log_s is about its mean (E log s_hat is slightly below log s); the others are rms about the true value.

### Year-to-year variation

params.synthetic: Gaussian AR(1) hourly errors (autocorrelation 0.9), 12 season-years, 11 zones; per year and zone b ~ N(0.5, 0.3) and log s ~ N(log 0.05, 0.15); skew, kurtosis and rho constant 0. Month cells, whole day, autocorrelation-based se. 'true' is the realised sd of the drawn values across years. For the constant parameters tau should be 0; its value is the smallest tau that can be distinguished from 0.

| parameter | tau | true | se (one month) |
|---|---|---|---|
| b | 0.282 | 0.279 | 0.171 |
| log_s | 0.143 | 0.139 | 0.078 |
| skew | 0.064 | 0.000 | 0.192 |
| exkurt | 0.167 | 0.000 | 0.294 |
| inv_nu_k | 0.013 | 0.000 | 0.020 |
| inv_nu | 0.000 | 0.000 | 0.044 |
| rho | 0.027 | 0.000 | 0.110 |

### Tail weight

params.synthetic with nu = 8 (1/nu = 0.125) in every year and zone, b and log s constant; each zone-day's errors share one chi-square scale, so heavy hours come in whole days. Per cell: mean of the estimates, raw sd across years (across seasons for the last row), rms se (autocorrelation-based) and tau (true 0). Pooled: all years of a season together, per zone (mean and sd over zones, mean se) and over all zones.

| estimator | cell | mean | raw | se | tau |
|---|---|---|---|---|---|
| inv_nu | month-year | 0.095 | 0.073 | 0.064 | 0.036 |
| inv_nu_k | month-year | 0.074 | 0.054 | 0.038 | 0.038 |
| inv_nu | season-year | 0.112 | 0.049 | 0.042 | 0.025 |
| inv_nu_k | season-year | 0.098 | 0.043 | 0.033 | 0.028 |
| inv_nu | season, pooled over years, per zone | 0.116 | 0.015 | 0.013 | |
| inv_nu | season, pooled over years and zones | 0.117 | 0.006 | 0.004 | |

