# Tracking the current spread (log s) of the NYISO day-ahead load-forecast error

Daily y = log(mean over the day's hours of (x_h - beta_hat_t)^2) / 2, x_h = error_h / sd(series, calendar month) (MW/MW; total = sum of the zones' errors in its own sd), beta_hat_t = the tracked bias (bias_tracking's curve + ewma 30, data through t-2; max difference from that study's estimate on the test years 0.0e+00). y = log s + noise, s the sd of the day's errors about the bias relative to the calendar month's sd (fixed scale); the noise has a constant negative mean (about -0.2), absorbed by every estimator's level. So Delta_s is the sd of the error in log s, i.e. the relative error of the sd. (The influence value (z^2 - 1)/2 of params is a comparison below; it is unusable here because of the daily tails.) Same estimators, targets ((i) day t, (ii) days t..t+29), test years 2020-2025, lag 2, rolling origin, noise correction (slow part a quadratic over lags 15-90 days, noise for lags <= 14) and bootstrap over test years (1000 replicates, seed 20261211) as bias_tracking. Reference: sigma_D = 0.165 (one-year change sd of log s, season cells, pooled; used now in case118).

## Noise of the daily observation

Zones pooled: noise variance 0.2794, slow variance at lag 0 0.0365 (slow sd 0.191), total 0.3158; tau_int = 3.21 (params, log_s whole day: 2.35 ± 0.22). total: noise 0.2803, slow 0.0036.

| lag k | 1 | 2 | 3 | 5 | 7 | 10 | 14 |
|---|---|---|---|---|---|---|---|
| r_k here, zones | 0.324 | 0.158 | 0.116 | 0.078 | 0.065 | 0.044 | 0.027 |
| r_k params (log_s) | 0.267 | 0.118 | 0.078 | 0.057 | 0.026 | 0.011 | -0.010 |
| r_k here, total | 0.356 | 0.164 | 0.125 | 0.116 | 0.049 | 0.014 | 0.003 |

## Delta_s by estimator

Delta_s ± se (tracked-bias centring); best per column in bold. MSE, noise and cov for the zones pooled.

| estimator | (i) zones | (i) total | (ii) zones | (ii) total | (i) MSE | (i) noise | (i) cov | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 0.250 ± 0.026 | 0.178 ± 0.025 | 0.246 ± 0.023 | 0.181 ± 0.022 | 0.3421 | 0.2794 | 0.0000 | 0.0874 | 0.0270 | 0.0000 |
| trail 7 | 0.289 ± 0.011 | 0.293 ± 0.014 | 0.307 ± 0.007 | 0.296 ± 0.008 | 0.3130 | 0.2794 | 0.0497 | 0.1130 | 0.0270 | 0.0084 |
| trail 30 | 0.191 ± 0.007 | 0.162 ± 0.015 | 0.212 ± 0.016 | 0.158 ± 0.019 | 0.3011 | 0.2794 | 0.0146 | 0.0695 | 0.0270 | 0.0023 |
| trail 90 | 0.166 ± 0.025 | 0.088 ± 0.035 | 0.180 ± 0.021 | 0.111 ± 0.033 | 0.3022 | 0.2794 | 0.0049 | 0.0587 | 0.0270 | 0.0008 |
| trail 365 | 0.179 ± 0.031 | 0.076 ± 0.040 | 0.177 ± 0.025 | 0.082 ± 0.042 | 0.3101 | 0.2794 | 0.0012 | 0.0582 | 0.0270 | 0.0002 |
| month last year | 0.277 ± 0.030 | 0.171 ± 0.024 | 0.281 ± 0.025 | 0.186 ± 0.027 | 0.3559 | 0.2794 | 0.0000 | 0.1058 | 0.0270 | 0.0000 |
| curve | 0.238 ± 0.032 | 0.096 ± 0.046 | 0.237 ± 0.026 | 0.112 ± 0.044 | 0.3360 | 0.2794 | 0.0000 | 0.0831 | 0.0270 | 0.0000 |
| ewma 3 | 0.259 ± 0.011 | 0.259 ± 0.015 | 0.280 ± 0.007 | 0.263 ± 0.009 | 0.2973 | 0.2794 | 0.0493 | 0.0970 | 0.0270 | 0.0083 |
| ewma 7 | 0.196 ± 0.005 | 0.183 ± 0.015 | 0.221 ± 0.011 | 0.187 ± 0.011 | 0.2875 | 0.2794 | 0.0302 | 0.0709 | 0.0270 | 0.0049 |
| ewma 14 | 0.162 ± 0.009 | 0.130 ± 0.014 | 0.187 ± 0.016 | 0.137 ± 0.018 | 0.2877 | 0.2794 | 0.0179 | 0.0592 | 0.0270 | 0.0028 |
| ewma 30 | **0.147 ± 0.020** | 0.088 ± 0.025 | 0.167 ± 0.020 | 0.102 ± 0.031 | 0.2918 | 0.2794 | 0.0092 | 0.0535 | 0.0270 | 0.0014 |
| ewma 60 | 0.151 ± 0.026 | 0.069 ± 0.034 | **0.163 ± 0.021** | 0.085 ± 0.038 | 0.2972 | 0.2794 | 0.0048 | 0.0527 | 0.0270 | 0.0008 |
| ewma 90 | 0.156 ± 0.028 | **0.065 ± 0.037** | 0.164 ± 0.022 | 0.080 ± 0.040 | 0.3005 | 0.2794 | 0.0033 | 0.0533 | 0.0270 | 0.0005 |
| ewma 180 | 0.168 ± 0.030 | 0.065 ± 0.040 | 0.170 ± 0.024 | **0.079 ± 0.042** | 0.3061 | 0.2794 | 0.0017 | 0.0557 | 0.0270 | 0.0003 |
| ewma 365 | 0.183 ± 0.033 | 0.070 ± 0.040 | 0.181 ± 0.026 | 0.082 ± 0.041 | 0.3119 | 0.2794 | 0.0008 | 0.0598 | 0.0270 | 0.0001 |
| curve+ewma 3 | 0.260 ± 0.011 | 0.260 ± 0.015 | 0.282 ± 0.008 | 0.265 ± 0.009 | 0.2975 | 0.2794 | 0.0493 | 0.0983 | 0.0270 | 0.0083 |
| curve+ewma 7 | 0.197 ± 0.006 | 0.184 ± 0.015 | 0.225 ± 0.011 | 0.192 ± 0.013 | 0.2879 | 0.2794 | 0.0302 | 0.0729 | 0.0270 | 0.0049 |
| curve+ewma 14 | 0.166 ± 0.009 | 0.134 ± 0.014 | 0.195 ± 0.016 | 0.148 ± 0.023 | 0.2889 | 0.2794 | 0.0179 | 0.0621 | 0.0270 | 0.0028 |
| curve+ewma 30 | 0.155 ± 0.020 | 0.100 ± 0.027 | 0.179 ± 0.020 | 0.123 ± 0.038 | 0.2942 | 0.2794 | 0.0092 | 0.0577 | 0.0270 | 0.0014 |
| curve+ewma 60 | 0.162 ± 0.025 | 0.089 ± 0.038 | 0.178 ± 0.022 | 0.114 ± 0.042 | 0.3007 | 0.2794 | 0.0048 | 0.0578 | 0.0270 | 0.0008 |
| curve+ewma 90 | 0.169 ± 0.027 | 0.088 ± 0.041 | 0.180 ± 0.022 | 0.111 ± 0.043 | 0.3045 | 0.2794 | 0.0033 | 0.0589 | 0.0270 | 0.0005 |
| curve+ewma 180 | 0.181 ± 0.028 | 0.087 ± 0.044 | 0.187 ± 0.022 | 0.108 ± 0.045 | 0.3106 | 0.2794 | 0.0017 | 0.0617 | 0.0270 | 0.0003 |
| curve+ewma 365 | 0.194 ± 0.031 | 0.089 ± 0.045 | 0.197 ± 0.024 | 0.108 ± 0.044 | 0.3164 | 0.2794 | 0.0008 | 0.0655 | 0.0270 | 0.0001 |
| shrink | 0.173 ± 0.010 | 0.118 ± 0.015 | 0.178 ± 0.021 | 0.094 ± 0.044 | 0.2887 | 0.2794 | 0.0206 | 0.0578 | 0.0270 | 0.0008 |
| reg30 | 0.157 ± 0.019 | 0.086 ± 0.029 | 0.183 ± 0.022 | 0.094 ± 0.041 | 0.2967 | 0.2794 | 0.0074 | 0.0596 | 0.0270 | 0.0008 |
| reg3 | 0.157 ± 0.022 | 0.099 ± 0.027 | 0.185 ± 0.022 | 0.115 ± 0.032 | 0.2975 | 0.2794 | 0.0066 | 0.0605 | 0.0270 | 0.0005 |
| blup | 0.153 ± 0.028 | 0.082 ± 0.041 | 0.171 ± 0.023 | 0.098 ± 0.042 | 0.2958 | 0.2794 | 0.0070 | 0.0555 | 0.0270 | 0.0008 |
| kalman | 0.153 ± 0.017 | 0.095 ± 0.023 | 0.177 ± 0.021 | 0.100 ± 0.040 | 0.2876 | 0.2794 | 0.0150 | 0.0568 | 0.0270 | 0.0016 |

**Recommended: ewma 60** (lowest Delta^2 summed over the four columns; then ewma 90, ewma 180, ewma 30).

**Paired differences in Delta^2 against the best of each column** (bootstrap se):

| estimator | (i) zones | (i) total | (ii) zones | (ii) total |
|---|---|---|---|---|
| ewma 60 | +0.0010 ± 0.0020 | +0.0006 ± 0.0008 | +0.0000 ± 0.0000 | +0.0011 ± 0.0013 |
| ewma 90 | +0.0027 ± 0.0031 | +0.0000 ± 0.0000 | +0.0004 ± 0.0010 | +0.0002 ± 0.0007 |
| ewma 180 | +0.0067 ± 0.0047 | +0.0000 ± 0.0010 | +0.0026 ± 0.0025 | +0.0000 ± 0.0000 |
| ewma 30 | +0.0000 ± 0.0000 | +0.0036 ± 0.0026 | +0.0015 ± 0.0016 | +0.0043 ± 0.0027 |
| blup | +0.0018 ± 0.0028 | +0.0025 ± 0.0041 | +0.0029 ± 0.0037 | +0.0034 ± 0.0036 |
| kalman | +0.0016 ± 0.0019 | +0.0048 ± 0.0029 | +0.0050 ± 0.0051 | +0.0039 ± 0.0033 |
| reg30 | +0.0030 ± 0.0018 | +0.0031 ± 0.0025 | +0.0069 ± 0.0042 | +0.0027 ± 0.0033 |
| trail 365 | +0.0103 ± 0.0054 | +0.0016 ± 0.0017 | +0.0050 ± 0.0027 | +0.0005 ± 0.0013 |

**Delta_s per zone** (± se), leading estimators; zones pooled without MHKVL in the last row.

| zone | ewma 60 (i) | ewma 60 (ii) | kalman (i) | kalman (ii) | blup (i) | blup (ii) | reg3 (i) | reg3 (ii) |
|---|---|---|---|---|---|---|---|---|
| COAST | 0.084 ± 0.050 | 0.096 ± 0.043 | 0.119 ± 0.021 | 0.100 ± 0.045 | 0.094 ± 0.059 | 0.103 ± 0.051 | 0.113 ± 0.047 | 0.128 ± 0.048 |
| EAST | 0.072 ± 0.057 | 0.109 ± 0.040 | 0.128 ± 0.041 | 0.147 ± 0.022 | 0.107 ± 0.052 | 0.139 ± 0.026 | 0.111 ± 0.049 | 0.152 ± 0.025 |
| FWEST | 0.218 ± 0.022 | 0.227 ± 0.021 | 0.209 ± 0.016 | 0.271 ± 0.033 | 0.222 ± 0.023 | 0.233 ± 0.024 | 0.213 ± 0.019 | 0.256 ± 0.031 |
| NCENT | 0.063 ± 0.029 | 0.105 ± 0.025 | 0.100 ± 0.028 | 0.121 ± 0.032 | 0.076 ± 0.046 | 0.114 ± 0.043 | 0.096 ± 0.034 | 0.128 ± 0.043 |
| NORTH | 0.256 ± 0.026 | 0.268 ± 0.026 | 0.216 ± 0.011 | 0.252 ± 0.020 | 0.237 ± 0.021 | 0.262 ± 0.021 | 0.234 ± 0.015 | 0.277 ± 0.023 |
| SCENT | 0.095 ± 0.057 | 0.119 ± 0.056 | 0.121 ± 0.047 | 0.151 ± 0.056 | 0.135 ± 0.076 | 0.159 ± 0.074 | 0.149 ± 0.047 | 0.170 ± 0.063 |
| SOUTH | 0.068 ± 0.054 | 0.078 ± 0.051 | 0.098 ± 0.042 | 0.117 ± 0.038 | 0.080 ± 0.047 | 0.099 ± 0.041 | 0.086 ± 0.048 | 0.092 ± 0.045 |
| WEST | 0.197 ± 0.037 | 0.189 ± 0.031 | 0.176 ± 0.034 | 0.178 ± 0.029 | 0.178 ± 0.032 | 0.183 ± 0.032 | 0.185 ± 0.039 | 0.193 ± 0.033 |
| total | 0.069 ± 0.034 | 0.085 ± 0.038 | 0.095 ± 0.023 | 0.100 ± 0.040 | 0.082 ± 0.041 | 0.098 ± 0.042 | 0.099 ± 0.027 | 0.115 ± 0.032 |
| zones ex MHKVL | 0.151 | 0.163 | 0.153 | 0.177 | 0.153 | 0.171 | 0.157 | 0.185 |

**Pooled between-zone correlation rbar** (mean off-diagonal / mean diagonal Delta^2 over zones; se half the 16-84% range of the bootstrap):

| estimator | (i) | (ii) |
|---|---|---|
| ewma 60 | 0.145 ± 0.173 | 0.189 ± 0.106 |
| ewma 90 | 0.162 ± 0.170 | 0.205 ± 0.111 |
| ewma 180 | 0.213 ± 0.164 | 0.254 ± 0.112 |
| ewma 30 | 0.157 ± 0.126 | 0.190 ± 0.100 |
| blup | 0.262 ± 0.111 | 0.382 ± 0.085 |
| kalman | 0.181 ± 0.091 | 0.288 ± 0.091 |
| reg30 | 0.299 ± 0.101 | 0.393 ± 0.086 |
| trail 365 | 0.222 ± 0.147 | 0.254 ± 0.100 |

## Does the centring matter?

Delta_s (zones pooled / total) with y centred on the tracked bias (operational), on the month-year mean of x (as params; uses the month's future days) and not centred. Same seeds.

| centring | ewma 60 (i) | ewma 60 (ii) | kalman (i) | kalman (ii) | trail 30 (i) | trail 30 (ii) | curve (i) | curve (ii) | zero (i) | zero (ii) |
|---|---|---|---|---|---|---|---|---|---|---|
| tracked bias | 0.151 / 0.069 | 0.163 / 0.085 | 0.153 / 0.095 | 0.177 / 0.100 | 0.191 / 0.162 | 0.212 / 0.158 | 0.238 / 0.096 | 0.237 / 0.112 | 0.250 / 0.178 | 0.246 / 0.181 |
| month-year mean | 0.139 / 0.039 | 0.156 / 0.064 | 0.142 / 0.100 | 0.173 / 0.090 | 0.188 / 0.174 | 0.209 / 0.162 | 0.231 / 0.069 | 0.234 / 0.097 | 0.249 / 0.192 | 0.248 / 0.198 |
| none | 0.166 / 0.000 | 0.181 / 0.034 | 0.175 / 0.062 | 0.210 / 0.073 | 0.197 / 0.167 | 0.219 / 0.152 | 0.290 / 0.000 | 0.289 / 0.086 | 0.400 / 0.142 | 0.398 / 0.159 |

Mean y over zones and test days: tracked bias -0.0702, month-year mean -0.1187, none +0.1117.

## Comparison: the influence value (z^2 - 1)/2

Mean excess kurtosis of the daily observation over zones: influence 427, log 0.20. Delta (zones / total) with the influence value (tracked-bias centring, 200 replicates); nan where the Kalman fit failed. The few days with sd 5-10 times the month's (e.g. 2016-12-26) dominate.

| observation | ewma 60 (i) | ewma 60 (ii) | kalman (i) | kalman (ii) | trail 30 (i) | trail 30 (ii) | curve (i) | curve (ii) | zero (i) | zero (ii) |
|---|---|---|---|---|---|---|---|---|---|---|
| log (main) | 0.151 / 0.069 | 0.163 / 0.085 | 0.153 / 0.095 | 0.177 / 0.100 | 0.191 / 0.162 | 0.212 / 0.158 | 0.238 / 0.096 | 0.237 / 0.112 | 0.250 / 0.178 | 0.246 / 0.181 |
| influence | 1.168 / 0.136 | 0.502 / 0.077 | nan / 0.189 | nan / 0.069 | 1.339 / 0.364 | 0.834 / 0.294 | 1.212 / 0.082 | 0.581 / 0.037 | 1.284 / 0.145 | 0.720 / 0.119 |

## Kalman model: fit and calibration

Medians over test years, mean over zones. Persistence of log s is lower than of b (month-to-month 0.59 against 0.84), so phi_a and the realised/predicted ratio are the checks.

| series | phi_a | time constant (days) | slow sd | noise var (model) | noise var (nonparam.) |
|---|---|---|---|---|---|
| zones | 0.9737 | 37 | 28.310 | 0.2631 | 0.2794 |
| total | 0.9837 | 61 | 0.161 | 0.2890 | 0.2803 |

| target | series | realised MSE | predicted MSE | ratio | model Delta^2 | nonparametric Delta^2 |
|---|---|---|---|---|---|---|
| i | zones | 0.2832 | 0.2803 | 1.010 | 0.0254 | 0.0233 |
| i | total | 0.2743 | 0.2957 | 0.928 | 0.0231 | 0.0090 |
| ii | zones | 0.0567 | 0.0405 | 1.399 | 0.0237 | 0.0314 |
| ii | total | 0.0366 | 0.0360 | 1.019 | 0.0169 | 0.0100 |
Per-pair correlation section skipped: size-attenuation model fitted for NYISO only (needs results/<dataset>_distance pairs, zone_load, shapes; distance.py).

Note: the scale of x is the trailing monthly sd (earlier season-years only); the diagnostics here that use the hourly error covariance cov_m (gap weights, noise-correction composite) use all years.


## Tracking the between-zone correlation

Daily observation per zone pair: Fisher z of the day's correlation of the hourly z = x - beta_hat (tracked bias, as for the spread), r = mean_h z_i z_j / sqrt(mean_h z_i^2 mean_h z_j^2). Estimators ewma and curve + ewma (half-lives [30, 60, 90]), same targets, test years, lag, noise correction and year bootstrap (200 replicates, seed 20261216). Delta_z: pooled over the 55 pairs (mean Delta^2, then sqrt), Fisher units; Delta_rho: in correlation units, each pair's Delta_z times (1 - rho^2) with rho the pair's hourly correlation (mean over calendar months). rbar: mean between-pair correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2; se half the 16-84% range). References: one-year change sd of rho 0.082 (season cells, params); between-pair correlation of annual departures 0.32.

Mean daily Fisher z over pairs and test days 0.218 (tanh: 0.215); mean hourly rho over pairs 0.165. Noise variance of the daily Fisher z (pairs pooled) 0.531.

| estimator | target | Delta_z ± se | Delta_rho ± se | rbar ± se |
|---|---|---|---|---|
| ewma 30 | i | 0.134 ± 0.006 | 0.127 ± 0.005 | 0.035 ± 0.057 |
| curve+ewma 30 | i | 0.137 ± 0.005 | 0.130 ± 0.005 | 0.038 ± 0.053 |
| ewma 60 | i | 0.120 ± 0.007 | 0.113 ± 0.006 | 0.015 ± 0.095 |
| curve+ewma 60 | i | 0.126 ± 0.006 | 0.120 ± 0.006 | 0.021 ± 0.082 |
| ewma 90 | i | 0.116 ± 0.007 | 0.110 ± 0.007 | 0.007 ± 0.115 |
| curve+ewma 90 | i | 0.124 ± 0.007 | 0.117 ± 0.006 | 0.015 ± 0.090 |
| ewma 30 | ii | 0.138 ± 0.006 | 0.131 ± 0.005 | 0.060 ± 0.047 |
| curve+ewma 30 | ii | 0.143 ± 0.005 | 0.137 ± 0.004 | 0.063 ± 0.040 |
| ewma 60 | ii | 0.119 ± 0.006 | 0.113 ± 0.006 | 0.058 ± 0.071 |
| curve+ewma 60 | ii | 0.127 ± 0.005 | 0.121 ± 0.004 | 0.061 ± 0.052 |
| ewma 90 | ii | 0.112 ± 0.006 | 0.107 ± 0.006 | 0.056 ± 0.082 |
| curve+ewma 90 | ii | 0.122 ± 0.005 | 0.116 ± 0.004 | 0.059 ± 0.059 |

**Synthetic check** (20 realisations, seeds 20261312..): 4 series, hourly u_i = l_i f + sqrt(1 - l_i^2) e_i, loadings 0.55 + AR(1) (time constant 60 days, sd 0.12), so rho_ij = l_i l_j varies slowly; f, e the unit shapes of the spread check. Truth: E[daily Fisher z | rho] from a 20000-day lookup on a grid of rho (the daily Fisher z is biased for atanh rho). Pooled over the 6 pairs; recovered - exact ± se over realisations.

| estimator | target | exact Delta_z | recovered Delta_z | recovered - exact Delta^2 | z | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|
| ewma 30 | i | 0.127 | 0.129 | +0.00040 ± 0.00081 | +0.5 | 0.313 | 0.310 |
| curve+ewma 30 | i | 0.133 | 0.135 | +0.00052 ± 0.00078 | +0.7 | 0.313 | 0.302 |
| ewma 60 | i | 0.122 | 0.125 | +0.00073 ± 0.00107 | +0.7 | 0.356 | 0.318 |
| curve+ewma 60 | i | 0.131 | 0.135 | +0.00085 ± 0.00103 | +0.8 | 0.345 | 0.313 |
| ewma 90 | i | 0.122 | 0.126 | +0.00088 ± 0.00118 | +0.7 | 0.372 | 0.246 |
| curve+ewma 90 | i | 0.133 | 0.137 | +0.00098 ± 0.00114 | +0.9 | 0.356 | 0.305 |
| ewma 30 | ii | 0.133 | 0.135 | +0.00048 ± 0.00079 | +0.6 | 0.324 | 0.313 |
| curve+ewma 30 | ii | 0.143 | 0.145 | +0.00064 ± 0.00077 | +0.8 | 0.319 | 0.301 |
| ewma 60 | ii | 0.123 | 0.126 | +0.00065 ± 0.00087 | +0.7 | 0.360 | 0.327 |
| curve+ewma 60 | ii | 0.136 | 0.139 | +0.00079 ± 0.00084 | +0.9 | 0.344 | 0.312 |
| ewma 90 | ii | 0.121 | 0.124 | +0.00074 ± 0.00092 | +0.8 | 0.374 | 0.319 |
| curve+ewma 90 | ii | 0.134 | 0.137 | +0.00086 ± 0.00089 | +1.0 | 0.353 | 0.312 |

## Closing the total spread gap

Linearised: d log sd_T = sum_i w_i d log s_i + sum_(i<j) (sd_i sd_j / sd_T^2) d rho_ij, w_i = sum_j Cov_ij / Var_T (hourly error covariance of the calendar month), d rho = (1 - rho^2) d z. Delta_T^2 = mean over months of a' Sigma a, Sigma the joint covariance of the tracking errors (net of noise, target i) of the 11 spreads (ewma 60), the 55 Fisher z (ewma 90) and the total spread (ewma 60), from one bootstrap (200 replicates, seed 20261217). Parts: spreads only (a' Sigma_ss a), correlations only, and twice the spread-correlation cross term.

| quantity | Delta (sqrt of Delta^2) ± se | Delta^2 |
|---|---|---|
| total own (measured) | 0.072 ± 0.046 | 0.00523 |
| implied, total | 0.078 ± 0.046 | 0.00610 |
| part: spread | 0.028 ± 0.040 | +0.00078 |
| part: rho | 0.052 ± 0.031 | +0.00267 |
| part: cross | 0.051 ± 0.051 | +0.00265 |
| direct: implied total log sd from the tracked s_i and rho_ij | 0.066 ± 0.048 | 0.00438 |

Own minus linearised implied Delta: -0.006 ± 0.021; own minus direct: 0.006 ± 0.012 (the direct estimate's replicates use the same year draws). Direct: each day sd_T,hat^2 = sum_ij sd_i sd_j s_i,hat s_j,hat rho_ij,hat (sd_i the month's sd, MW; s_hat = exp of the tracked log s; rho_hat = tanh of the tracked Fisher z), minus log of the total month sd; its constant offset to the total observation (both observations have Jensen offsets) is removed with the mean over the training years (the second season-year to the year before), as an operator would; noise correction through the linear composites of the inputs.


## Delta with each test year left out

Recommended estimators: bias curve+ewma 30 (bias_tracking), spread ewma 60. Delta zones pooled / total, with the noise autocovariance re-estimated without the year. Last rows: all years, and the jackknife se over years.

| left out | bias curve+ewma 30 (i) | bias curve+ewma 30 (ii) | spread ewma 60 (i) | spread ewma 60 (ii) |
|---|---|---|---|---|
| 2020 | 0.369 / 0.186 | 0.433 / 0.242 | 0.152 / 0.082 | 0.161 / 0.110 |
| 2021 | 0.419 / 0.242 | 0.451 / 0.239 | 0.124 / 0.064 | 0.142 / 0.064 |
| 2022 | 0.404 / 0.215 | 0.463 / 0.249 | 0.155 / 0.073 | 0.167 / 0.086 |
| 2023 | 0.431 / 0.221 | 0.487 / 0.261 | 0.168 / 0.059 | 0.178 / 0.080 |
| 2024 | 0.418 / 0.215 | 0.472 / 0.244 | 0.153 / 0.033 | 0.166 / 0.065 |
| 2025 | 0.405 / 0.211 | 0.457 / 0.232 | 0.149 / 0.091 | 0.160 / 0.096 |
| none | 0.408 / 0.216 | 0.461 / 0.244 | 0.151 / 0.069 | 0.163 / 0.085 |
| jackknife se | 0.044 / 0.037 | 0.038 / 0.020 | 0.029 / 0.041 | 0.024 / 0.037 |

## Synthetic check (known spread)

spread_tracking.synthetic, 30 realisations (seeds 20261212..20261241): 4 series, season-years 2017-2025, hourly errors with zero bias, log s = 0.08 cos(season) + AR(1) (time constant 60 days, sd 0.15, correlated 0.3 across series); unit-variance shape: daily common part (40% of variance, AR(1) 0.5 across days) + hourly AR(1) 0.9, correlated 0.3 across series. y = log(mean_h x^2)/2 centred on the true bias 0; truth log s + c, c = E log(mean_h u^2)/2 from a separate 20000-day simulation. Pooled over the first 3 series; recovered - exact ± se over realisations; sd over realisations of the recovered Delta against the mean bootstrap se (200 replicates each); rbar.

| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|---|---|
| zero | i | 0.256 | 0.252 | -0.0022 ± 0.0012 | -1.9 | 0.027 | 0.018 | 0.750 | 0.778 |
| trail 30 | i | 0.125 | 0.123 | -0.0004 ± 0.0003 | -1.6 | 0.007 | 0.006 | 0.186 | 0.192 |
| curve | i | 0.165 | 0.157 | -0.0025 ± 0.0007 | -3.5 | 0.016 | 0.017 | 0.311 | 0.336 |
| ewma 14 | i | 0.114 | 0.111 | -0.0005 ± 0.0003 | -2.0 | 0.007 | 0.006 | 0.210 | 0.223 |
| curve+ewma 14 | i | 0.114 | 0.112 | -0.0006 ± 0.0003 | -2.2 | 0.006 | 0.006 | 0.196 | 0.205 |
| curve+ewma 30 | i | 0.119 | 0.113 | -0.0013 ± 0.0004 | -3.0 | 0.011 | 0.010 | 0.259 | 0.287 |
| curve+ewma 60 | i | 0.131 | 0.124 | -0.0018 ± 0.0005 | -3.3 | 0.013 | 0.013 | 0.286 | 0.323 |
| reg3 | i | 0.121 | 0.114 | -0.0015 ± 0.0005 | -3.2 | 0.012 | 0.012 | 0.249 | 0.274 |
| blup | i | 0.121 | 0.115 | -0.0013 ± 0.0004 | -3.5 | 0.016 | 0.010 | 0.210 | 0.217 |
| kalman | i | 0.114 | 0.109 | -0.0012 ± 0.0004 | -3.1 | 0.011 | 0.010 | 0.228 | 0.241 |
| zero | ii | 0.249 | 0.247 | -0.0011 ± 0.0010 | -1.2 | 0.027 | 0.018 | 0.774 | 0.789 |
| trail 30 | ii | 0.141 | 0.140 | -0.0004 ± 0.0003 | -1.2 | 0.010 | 0.008 | 0.234 | 0.238 |
| curve | ii | 0.154 | 0.150 | -0.0015 ± 0.0005 | -3.0 | 0.014 | 0.015 | 0.314 | 0.326 |
| ewma 14 | ii | 0.130 | 0.129 | -0.0004 ± 0.0003 | -1.3 | 0.010 | 0.008 | 0.261 | 0.268 |
| curve+ewma 14 | ii | 0.132 | 0.130 | -0.0005 ± 0.0003 | -1.5 | 0.008 | 0.008 | 0.228 | 0.233 |
| curve+ewma 30 | ii | 0.130 | 0.127 | -0.0009 ± 0.0004 | -2.1 | 0.010 | 0.011 | 0.270 | 0.288 |
| curve+ewma 60 | ii | 0.136 | 0.132 | -0.0011 ± 0.0004 | -2.6 | 0.012 | 0.012 | 0.290 | 0.311 |
| reg3 | ii | 0.130 | 0.126 | -0.0012 ± 0.0004 | -2.8 | 0.012 | 0.013 | 0.264 | 0.280 |
| blup | ii | 0.123 | 0.118 | -0.0011 ± 0.0004 | -2.9 | 0.011 | 0.010 | 0.263 | 0.273 |
| kalman | ii | 0.123 | 0.119 | -0.0010 ± 0.0004 | -2.6 | 0.011 | 0.011 | 0.256 | 0.268 |

All 56 rows: max |z| = 3.9; recovered - exact Delta^2 from -0.0027 to +0.0010 (mean -0.0011); mean boot se / sd over realisations = 0.90 (median over rows).

Run time: 60 s. No OPF solves.
