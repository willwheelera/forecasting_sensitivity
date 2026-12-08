# Tracking the current spread (log s) of the NYISO day-ahead load-forecast error

Daily y = log(mean over the day's hours of (x_h - beta_hat_t)^2) / 2, x_h = error_h / sd(series, calendar month) (MW/MW; NYCA = sum of the zones' errors in its own sd), beta_hat_t = the tracked bias (nyiso_bias_tracking's curve + ewma 30, data through t-2; max difference from that study's estimate on the test years 0.0e+00). y = log s + noise, s the sd of the day's errors about the bias relative to the calendar month's sd (fixed scale); the noise has a constant negative mean (about -0.2), absorbed by every estimator's level. So Delta_s is the sd of the error in log s, i.e. the relative error of the sd. (The influence value (z^2 - 1)/2 of nyiso_params is a comparison below; it is unusable here because of the daily tails.) Same estimators, targets ((i) day t, (ii) days t..t+29), test years 2018-2025, lag 2, rolling origin, noise correction (slow part a quadratic over lags 15-90 days, noise for lags <= 14) and bootstrap over test years (1000 replicates, seed 20261211) as nyiso_bias_tracking. Reference: sigma_D = 0.146 (one-year change sd of log s, month cells, pooled; used now in case118).

## Noise of the daily observation

Zones pooled: noise variance 0.2230, slow variance at lag 0 0.0216 (slow sd 0.147), total 0.2447; tau_int = 2.15 (nyiso_params, log_s whole day: 2.34 ± 0.42). NYCA: noise 0.2266, slow 0.0200.

| lag k | 1 | 2 | 3 | 5 | 7 | 10 | 14 |
|---|---|---|---|---|---|---|---|
| r_k here, zones | 0.276 | 0.107 | 0.060 | 0.033 | 0.035 | -0.010 | -0.004 |
| r_k nyiso_params (log_s) | 0.289 | 0.093 | 0.058 | 0.036 | 0.032 | 0.005 | 0.016 |
| r_k here, NYCA | 0.238 | 0.104 | 0.076 | 0.026 | 0.036 | -0.052 | -0.052 |

## Delta_s by estimator

Delta_s ± se (tracked-bias centring); best per column in bold. MSE, noise and cov for the zones pooled.

| estimator | (i) zones | (i) NYCA | (ii) zones | (ii) NYCA | (i) MSE | (i) noise | (i) cov | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 0.278 ± 0.014 | 0.298 ± 0.020 | 0.274 ± 0.013 | 0.291 ± 0.018 | 0.3004 | 0.2230 | 0.0000 | 0.0904 | 0.0153 | 0.0000 |
| trail 7 | 0.241 ± 0.006 | 0.241 ± 0.007 | 0.248 ± 0.004 | 0.249 ± 0.010 | 0.2602 | 0.2230 | 0.0210 | 0.0751 | 0.0153 | 0.0016 |
| trail 30 | 0.142 ± 0.008 | 0.139 ± 0.020 | 0.150 ± 0.011 | 0.144 ± 0.030 | 0.2389 | 0.2230 | 0.0044 | 0.0374 | 0.0153 | 0.0003 |
| trail 90 | 0.125 ± 0.015 | 0.129 ± 0.039 | 0.126 ± 0.012 | 0.127 ± 0.032 | 0.2373 | 0.2230 | 0.0015 | 0.0312 | 0.0153 | 0.0001 |
| trail 365 | 0.125 ± 0.021 | 0.137 ± 0.032 | 0.116 ± 0.016 | 0.125 ± 0.023 | 0.2382 | 0.2230 | 0.0004 | 0.0288 | 0.0153 | 0.0000 |
| month last year | 0.190 ± 0.015 | 0.169 ± 0.029 | 0.186 ± 0.012 | 0.163 ± 0.026 | 0.2592 | 0.2230 | 0.0000 | 0.0500 | 0.0153 | 0.0000 |
| curve | 0.180 ± 0.024 | 0.178 ± 0.025 | 0.173 ± 0.020 | 0.167 ± 0.020 | 0.2555 | 0.2230 | 0.0000 | 0.0453 | 0.0153 | 0.0000 |
| ewma 3 | 0.215 ± 0.005 | 0.213 ± 0.006 | 0.222 ± 0.004 | 0.221 ± 0.011 | 0.2487 | 0.2230 | 0.0205 | 0.0627 | 0.0153 | 0.0018 |
| ewma 7 | 0.157 ± 0.005 | 0.155 ± 0.008 | 0.164 ± 0.007 | 0.161 ± 0.020 | 0.2366 | 0.2230 | 0.0110 | 0.0413 | 0.0153 | 0.0009 |
| ewma 14 | 0.127 ± 0.007 | 0.128 ± 0.018 | 0.134 ± 0.010 | 0.132 ± 0.027 | 0.2332 | 0.2230 | 0.0060 | 0.0328 | 0.0153 | 0.0005 |
| ewma 30 | 0.113 ± 0.013 | **0.119 ± 0.030** | 0.116 ± 0.012 | 0.119 ± 0.029 | 0.2328 | 0.2230 | 0.0029 | 0.0285 | 0.0153 | 0.0002 |
| ewma 60 | **0.111 ± 0.018** | 0.123 ± 0.033 | 0.109 ± 0.014 | **0.118 ± 0.026** | 0.2339 | 0.2230 | 0.0015 | 0.0271 | 0.0153 | 0.0001 |
| ewma 90 | 0.113 ± 0.019 | 0.126 ± 0.033 | **0.108 ± 0.014** | 0.119 ± 0.024 | 0.2347 | 0.2230 | 0.0010 | 0.0269 | 0.0153 | 0.0001 |
| ewma 180 | 0.119 ± 0.021 | 0.131 ± 0.031 | 0.111 ± 0.015 | 0.120 ± 0.022 | 0.2366 | 0.2230 | 0.0005 | 0.0277 | 0.0153 | 0.0000 |
| ewma 365 | 0.130 ± 0.022 | 0.138 ± 0.031 | 0.121 ± 0.017 | 0.125 ± 0.021 | 0.2395 | 0.2230 | 0.0003 | 0.0301 | 0.0153 | 0.0000 |
| curve+ewma 3 | 0.215 ± 0.005 | 0.213 ± 0.006 | 0.223 ± 0.005 | 0.222 ± 0.011 | 0.2487 | 0.2230 | 0.0205 | 0.0633 | 0.0153 | 0.0018 |
| curve+ewma 7 | 0.157 ± 0.004 | 0.156 ± 0.008 | 0.167 ± 0.007 | 0.163 ± 0.019 | 0.2368 | 0.2230 | 0.0110 | 0.0423 | 0.0153 | 0.0009 |
| curve+ewma 14 | 0.129 ± 0.008 | 0.129 ± 0.018 | 0.139 ± 0.010 | 0.135 ± 0.026 | 0.2337 | 0.2230 | 0.0060 | 0.0341 | 0.0153 | 0.0005 |
| curve+ewma 30 | 0.118 ± 0.013 | 0.121 ± 0.029 | 0.123 ± 0.012 | 0.122 ± 0.027 | 0.2339 | 0.2230 | 0.0029 | 0.0303 | 0.0153 | 0.0002 |
| curve+ewma 60 | 0.118 ± 0.017 | 0.125 ± 0.031 | 0.118 ± 0.013 | 0.121 ± 0.025 | 0.2355 | 0.2230 | 0.0015 | 0.0292 | 0.0153 | 0.0001 |
| curve+ewma 90 | 0.121 ± 0.018 | 0.128 ± 0.031 | 0.118 ± 0.013 | 0.122 ± 0.023 | 0.2366 | 0.2230 | 0.0010 | 0.0292 | 0.0153 | 0.0001 |
| curve+ewma 180 | 0.128 ± 0.019 | 0.134 ± 0.030 | 0.121 ± 0.014 | 0.123 ± 0.021 | 0.2388 | 0.2230 | 0.0005 | 0.0300 | 0.0153 | 0.0000 |
| curve+ewma 365 | 0.138 ± 0.020 | 0.141 ± 0.029 | 0.131 ± 0.015 | 0.129 ± 0.021 | 0.2418 | 0.2230 | 0.0003 | 0.0324 | 0.0153 | 0.0000 |
| shrink | 0.141 ± 0.011 | 0.150 ± 0.015 | 0.131 ± 0.013 | 0.141 ± 0.025 | 0.2361 | 0.2230 | 0.0068 | 0.0325 | 0.0153 | 0.0001 |
| reg30 | 0.128 ± 0.014 | 0.136 ± 0.023 | 0.135 ± 0.013 | 0.143 ± 0.023 | 0.2371 | 0.2230 | 0.0022 | 0.0333 | 0.0153 | 0.0002 |
| reg3 | 0.128 ± 0.017 | 0.134 ± 0.028 | 0.133 ± 0.015 | 0.133 ± 0.026 | 0.2377 | 0.2230 | 0.0017 | 0.0329 | 0.0153 | 0.0001 |
| blup | 0.155 ± 0.023 | 0.161 ± 0.026 | 0.134 ± 0.014 | 0.138 ± 0.025 | 0.2414 | 0.2230 | 0.0057 | 0.0329 | 0.0153 | 0.0003 |
| kalman | 0.124 ± 0.013 | 0.131 ± 0.025 | 0.128 ± 0.012 | 0.137 ± 0.023 | 0.2341 | 0.2230 | 0.0043 | 0.0314 | 0.0153 | 0.0003 |

**Recommended: ewma 60** (lowest Delta^2 summed over the four columns; then ewma 90, ewma 30, curve+ewma 60).

**Paired differences in Delta^2 against the best of each column** (bootstrap se):

| estimator | (i) zones | (i) NYCA | (ii) zones | (ii) NYCA |
|---|---|---|---|---|
| ewma 60 | +0.0000 ± 0.0000 | +0.0009 ± 0.0011 | +0.0002 ± 0.0004 | +0.0000 ± 0.0000 |
| ewma 90 | +0.0004 ± 0.0005 | +0.0017 ± 0.0015 | +0.0000 ± 0.0000 | +0.0002 ± 0.0007 |
| ewma 30 | +0.0004 ± 0.0010 | +0.0000 ± 0.0000 | +0.0017 ± 0.0009 | +0.0003 ± 0.0011 |
| curve+ewma 60 | +0.0016 ± 0.0004 | +0.0014 ± 0.0011 | +0.0023 ± 0.0007 | +0.0008 ± 0.0009 |
| ewma 180 | +0.0018 ± 0.0013 | +0.0031 ± 0.0021 | +0.0008 ± 0.0007 | +0.0006 ± 0.0018 |
| curve+ewma 30 | +0.0015 ± 0.0010 | +0.0005 ± 0.0004 | +0.0036 ± 0.0011 | +0.0011 ± 0.0014 |
| curve+ewma 90 | +0.0022 ± 0.0006 | +0.0023 ± 0.0015 | +0.0022 ± 0.0005 | +0.0009 ± 0.0013 |
| trail 365 | +0.0032 ± 0.0017 | +0.0046 ± 0.0029 | +0.0018 ± 0.0010 | +0.0017 ± 0.0027 |

**Delta_s per zone** (± se), leading estimators; zones pooled without MHKVL in the last row.

| zone | ewma 60 (i) | ewma 60 (ii) | kalman (i) | kalman (ii) | blup (i) | blup (ii) | reg3 (i) | reg3 (ii) |
|---|---|---|---|---|---|---|---|---|
| WEST | 0.103 ± 0.032 | 0.101 ± 0.024 | 0.112 ± 0.032 | 0.113 ± 0.027 | 0.149 ± 0.040 | 0.117 ± 0.031 | 0.128 ± 0.029 | 0.126 ± 0.026 |
| GENESE | 0.112 ± 0.029 | 0.108 ± 0.024 | 0.129 ± 0.018 | 0.138 ± 0.021 | 0.167 ± 0.029 | 0.149 ± 0.024 | 0.146 ± 0.024 | 0.148 ± 0.022 |
| CENTRL | 0.093 ± 0.011 | 0.085 ± 0.014 | 0.116 ± 0.012 | 0.116 ± 0.017 | 0.143 ± 0.019 | 0.134 ± 0.022 | 0.126 ± 0.018 | 0.126 ± 0.021 |
| NORTH | 0.106 ± 0.064 | 0.121 ± 0.050 | 0.115 ± 0.058 | 0.136 ± 0.051 | 0.177 ± 0.033 | 0.171 ± 0.038 | 0.121 ± 0.061 | 0.152 ± 0.051 |
| MHKVL | 0.064 ± 0.029 | 0.066 ± 0.020 | 0.079 ± 0.023 | 0.080 ± 0.021 | 0.105 ± 0.023 | 0.078 ± 0.021 | 0.080 ± 0.028 | 0.085 ± 0.024 |
| CAPITL | 0.061 ± 0.037 | 0.062 ± 0.033 | 0.071 ± 0.038 | 0.074 ± 0.034 | 0.094 ± 0.041 | 0.089 ± 0.033 | 0.086 ± 0.041 | 0.086 ± 0.035 |
| HUDVL | 0.099 ± 0.024 | 0.102 ± 0.017 | 0.109 ± 0.022 | 0.121 ± 0.022 | 0.148 ± 0.032 | 0.127 ± 0.022 | 0.116 ± 0.030 | 0.134 ± 0.032 |
| MILLWD | 0.138 ± 0.019 | 0.128 ± 0.014 | 0.155 ± 0.014 | 0.156 ± 0.015 | 0.180 ± 0.026 | 0.145 ± 0.014 | 0.148 ± 0.023 | 0.158 ± 0.018 |
| DUNWOD | 0.147 ± 0.022 | 0.148 ± 0.013 | 0.152 ± 0.014 | 0.152 ± 0.012 | 0.175 ± 0.016 | 0.153 ± 0.009 | 0.145 ± 0.018 | 0.156 ± 0.012 |
| NYC | 0.129 ± 0.051 | 0.119 ± 0.043 | 0.157 ± 0.030 | 0.160 ± 0.024 | 0.178 ± 0.050 | 0.143 ± 0.038 | 0.138 ± 0.049 | 0.134 ± 0.040 |
| LONGIL | 0.133 ± 0.040 | 0.124 ± 0.031 | 0.134 ± 0.033 | 0.129 ± 0.026 | 0.164 ± 0.036 | 0.134 ± 0.027 | 0.151 ± 0.036 | 0.133 ± 0.029 |
| NYCA | 0.123 ± 0.033 | 0.118 ± 0.026 | 0.131 ± 0.025 | 0.137 ± 0.023 | 0.161 ± 0.026 | 0.138 ± 0.025 | 0.134 ± 0.028 | 0.133 ± 0.026 |
| zones ex MHKVL | 0.115 | 0.112 | 0.128 | 0.132 | 0.159 | 0.138 | 0.132 | 0.137 |

**Pooled between-zone correlation rbar** (mean off-diagonal / mean diagonal Delta^2 over zones; se half the 16-84% range of the bootstrap):

| estimator | (i) | (ii) |
|---|---|---|
| ewma 60 | 0.308 ± 0.151 | 0.282 ± 0.126 |
| ewma 90 | 0.313 ± 0.161 | 0.292 ± 0.132 |
| ewma 30 | 0.305 ± 0.109 | 0.271 ± 0.104 |
| curve+ewma 60 | 0.312 ± 0.127 | 0.289 ± 0.099 |
| ewma 180 | 0.319 ± 0.162 | 0.302 ± 0.132 |
| curve+ewma 30 | 0.311 ± 0.094 | 0.282 ± 0.084 |
| curve+ewma 90 | 0.315 ± 0.132 | 0.295 ± 0.103 |
| trail 365 | 0.320 ± 0.156 | 0.302 ± 0.132 |

## Does the centring matter?

Delta_s (zones pooled / NYCA) with y centred on the tracked bias (operational), on the month-year mean of x (as nyiso_params; uses the month's future days) and not centred. Same seeds.

| centring | ewma 60 (i) | ewma 60 (ii) | kalman (i) | kalman (ii) | trail 30 (i) | trail 30 (ii) | curve (i) | curve (ii) | zero (i) | zero (ii) |
|---|---|---|---|---|---|---|---|---|---|---|
| tracked bias | 0.111 / 0.123 | 0.109 / 0.118 | 0.124 / 0.131 | 0.128 / 0.137 | 0.142 / 0.139 | 0.150 / 0.144 | 0.180 / 0.178 | 0.173 / 0.167 | 0.278 / 0.298 | 0.274 / 0.291 |
| month-year mean | 0.122 / 0.117 | 0.118 / 0.115 | 0.131 / 0.132 | 0.136 / 0.144 | 0.145 / 0.136 | 0.156 / 0.143 | 0.189 / 0.175 | 0.180 / 0.166 | 0.307 / 0.323 | 0.301 / 0.319 |
| none | 0.157 / 0.229 | 0.162 / 0.247 | 0.170 / 0.140 | 0.178 / 0.135 | 0.158 / 0.180 | 0.178 / 0.223 | 0.234 / 0.215 | 0.226 / 0.203 | 0.374 / 0.315 | 0.366 / 0.300 |

Mean y over zones and test days: tracked bias -0.2291, month-year mean -0.2573, none +0.0390.

## Comparison: the influence value (z^2 - 1)/2

Mean excess kurtosis of the daily observation over zones: influence 449, log 0.06. Delta (zones / NYCA) with the influence value (tracked-bias centring, 200 replicates); nan where the Kalman fit failed. The few days with sd 5-10 times the month's (e.g. 2016-12-26) dominate.

| observation | ewma 60 (i) | ewma 60 (ii) | kalman (i) | kalman (ii) | trail 30 (i) | trail 30 (ii) | curve (i) | curve (ii) | zero (i) | zero (ii) |
|---|---|---|---|---|---|---|---|---|---|---|
| log (main) | 0.111 / 0.123 | 0.109 / 0.118 | 0.124 / 0.131 | 0.128 / 0.137 | 0.142 / 0.139 | 0.150 / 0.144 | 0.180 / 0.178 | 0.173 / 0.167 | 0.278 / 0.298 | 0.274 / 0.291 |
| influence | 0.158 / 0.112 | 0.150 / 0.110 | nan / 0.143 | nan / 0.142 | 0.223 / 0.195 | 0.228 / 0.205 | 0.225 / 0.166 | 0.212 / 0.161 | 0.196 / 0.100 | 0.179 / 0.090 |

## Kalman model: fit and calibration

Medians over test years, mean over zones. Persistence of log s is lower than of b (month-to-month 0.59 against 0.84), so phi_a and the realised/predicted ratio are the checks.

| series | phi_a | time constant (days) | slow sd | noise var (model) | noise var (nonparam.) |
|---|---|---|---|---|---|
| zones | 0.9693 | 32 | 44.643 | 0.2129 | 0.2230 |
| NYCA | 0.9916 | 119 | 0.141 | 0.2200 | 0.2266 |

| target | series | realised MSE | predicted MSE | ratio | model Delta^2 | nonparametric Delta^2 |
|---|---|---|---|---|---|---|
| i | zones | 0.2313 | 0.2229 | 1.038 | 0.0164 | 0.0154 |
| i | NYCA | 0.2385 | 0.2239 | 1.065 | 0.0130 | 0.0171 |
| ii | zones | 0.0314 | 0.0230 | 1.361 | 0.0101 | 0.0164 |
| ii | NYCA | 0.0316 | 0.0222 | 1.422 | 0.0095 | 0.0186 |

## Between-zone correlation of the spread estimation errors (target i)

As for the bias (nyiso_bias_tracking): per pair corr = Delta_zw / sqrt(Delta_zz Delta_ww), net of the noise cross-covariances; se half the 16-84% range of the year bootstrap; pairs with se > 0.5 or no estimate left out of the fits; 1/se^2 weights; jackknife over zones; R^2 weighted, in sample and leave-one-zone-out. Size model exp(-d/d0) a_i a_j, a_i^2 = 1/(1 + kappa/L_i).

Mean over the 55 pairs: ewma 60 0.338, kalman 0.334; hourly rho 0.284, rho^2 0.111; daily y (total) 0.209, daily y noise part 0.203; pooled rbar (ewma 60) 0.308.

| estimator | MHKVL | model | pairs | c0 | d0 (km) | kappa (MW) | R^2 | R^2 LOZO |
|---|---|---|---|---|---|---|---|---|
| ewma 60 | in | c0 exp(-d/d0) | 49 | 0.52 ± 0.16 | 1708 ± 89092 | - | 0.02 | -0.24 |
| ewma 60 | in | size, kappa free | 49 | 1 | 830 ± 1393 | 717 ± 376 | 0.03 | -0.25 |
| ewma 60 | in | size, kappa 522 | 49 | 1 | 650 ± 456 | 522 (fixed) | 0.02 | -0.22 |
| ewma 60 | out | c0 exp(-d/d0) | 43 | 0.51 ± 0.15 | 1807 ± 88080 | - | 0.02 | -0.26 |
| ewma 60 | out | size, kappa free | 43 | 1 | 840 ± 1449 | 729 ± 379 | 0.02 | -0.28 |
| ewma 60 | out | size, kappa 522 | 43 | 1 | 653 ± 487 | 522 (fixed) | 0.01 | -0.26 |
| kalman | in | c0 exp(-d/d0) | 55 | 0.47 ± 0.14 | 1591 ± 6344 | - | 0.03 | -0.33 |
| kalman | in | size, kappa free | 55 | 1 | 991 ± 1170 | 944 ± 434 | 0.15 | -0.17 |
| kalman | in | size, kappa 522 | 55 | 1 | 571 ± 333 | 522 (fixed) | 0.07 | -0.21 |
| kalman | out | c0 exp(-d/d0) | 45 | 0.46 ± 0.13 | 1756 ± 13173 | - | 0.03 | -0.37 |
| kalman | out | size, kappa free | 45 | 1 | 1042 ± 1289 | 969 ± 429 | 0.14 | -0.22 |
| kalman | out | size, kappa 522 | 45 | 1 | 588 ± 377 | 522 (fixed) | 0.05 | -0.28 |

**Ratio to the forecast-error correlation**: y = c x through the origin, weights 1/se_y^2, jackknife se over zones; chi2/df of the residuals; weighted R^2 of y = c x (1 - SSR/SST about the weighted mean; negative: worse than a constant); correlation over pairs. x: hourly rho; rho^2; the hourly size model C (d0 263 km, kappa 522 MW) and C o C; corr of the daily y series (total, and its noise part).

| estimator | x | c ± se | chi2/df | R^2 | corr(y, x) | median ratio | mean x |
|---|---|---|---|---|---|---|---|
| ewma 60 | rho | 1.21 ± 0.21 | 1.53 | -0.34 | 0.23 | 0.98 | 0.295 |
| ewma 60 | rho2 | 2.13 ± 0.43 | 2.38 | -1.09 | 0.26 | 3.85 | 0.118 |
| ewma 60 | C | 1.30 ± 0.24 | 1.56 | -0.37 | 0.30 | 1.30 | 0.290 |
| ewma 60 | CC | 2.35 ± 0.83 | 2.52 | -1.22 | 0.30 | 4.67 | 0.110 |
| ewma 60 | daily | 1.63 ± 0.27 | 1.30 | -0.15 | 0.36 | 1.59 | 0.220 |
| ewma 60 | daily_noise | 1.63 ± 0.26 | 1.64 | -0.44 | 0.17 | 1.55 | 0.211 |
| kalman | rho | 1.12 ± 0.16 | 2.09 | -0.10 | 0.44 | 1.09 | 0.284 |
| kalman | rho2 | 1.99 ± 0.22 | 3.38 | -0.77 | 0.43 | 4.01 | 0.111 |
| kalman | C | 1.15 ± 0.24 | 2.46 | -0.29 | 0.37 | 1.09 | 0.286 |
| kalman | CC | 2.02 ± 0.86 | 3.94 | -1.07 | 0.38 | 3.74 | 0.106 |
| kalman | daily | 1.52 ± 0.23 | 1.80 | 0.06 | 0.52 | 1.49 | 0.209 |
| kalman | daily_noise | 1.52 ± 0.21 | 2.42 | -0.27 | 0.33 | 1.54 | 0.203 |

**Consistency: NYCA Delta_s from the 11 zones.** To first order, with the error correlation fixed, d log s_N = sum_z v_z d log s_z, v_z = sum_w Cov_zw / Var_N (hourly error covariance of the calendar month, MW^2); Delta_N^2 = mean over months of sum_zw v_z v_w Delta_z Delta_w corr_zw. corr: measured per pair (cross Delta^2 directly), fitted models (MHKVL in), the hourly C and C o C (not fitted), 0, 1. v_z: mean over months WEST 0.06, GENESE 0.05, CENTRL 0.10, NORTH 0.01, MHKVL 0.06, CAPITL 0.08, HUDVL 0.09, MILLWD 0.03, DUNWOD 0.04, NYC 0.30, LONGIL 0.19.

| estimator | NYCA own Delta | measured corr | c0 exp(-d/d0) | size, kappa free | size, kappa 522 | C hourly | C o C hourly | corr 0 | corr 1 |
|---|---|---|---|---|---|---|---|---|---|
| ewma 60 | 0.123 ± 0.033 | 0.080 ± 0.034 | 0.085 | 0.091 | 0.091 | 0.082 | 0.069 | 0.050 | 0.113 |
| kalman | 0.131 ± 0.025 | 0.092 ± 0.023 | 0.094 | 0.102 | 0.103 | 0.093 | 0.078 | 0.058 | 0.128 |

Reading (ewma 60): the pair correlations show no distance or size dependence (R^2 of every distance fit near 0, leave-one-zone-out R^2 negative), and y = c x is worse than a constant for every x (weighted R^2 < 0). rho fits better than rho^2 (chi2/df 1.53 against 2.38; C 1.56 against C o C 2.52), so C o C is not supported; an equicorrelation at the pooled rbar describes the pairs as well as anything here. The zones understate the NYCA's own Delta_s even at corr 1: d log s_N also moves with the between-zone correlations of the errors, which this first-order formula holds fixed (a likely reason, not tested here; case118 carries rho as its own parameter group).


## Tracking the between-zone correlation

Daily observation per zone pair: Fisher z of the day's correlation of the hourly z = x - beta_hat (tracked bias, as for the spread), r = mean_h z_i z_j / sqrt(mean_h z_i^2 mean_h z_j^2). Estimators ewma and curve + ewma (half-lives [30, 60, 90]), same targets, test years, lag, noise correction and year bootstrap (200 replicates, seed 20261216). Delta_z: pooled over the 55 pairs (mean Delta^2, then sqrt), Fisher units; Delta_rho: in correlation units, each pair's Delta_z times (1 - rho^2) with rho the pair's hourly correlation (mean over calendar months). rbar: mean between-pair correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2; se half the 16-84% range). References: one-year change sd of rho 0.112 (month cells, nyiso_params); between-pair correlation of annual departures 0.60.

Mean daily Fisher z over pairs and test days 0.361 (tanh: 0.346); mean hourly rho over pairs 0.298. Noise variance of the daily Fisher z (pairs pooled) 0.442.

| estimator | target | Delta_z ± se | Delta_rho ± se | rbar ± se |
|---|---|---|---|---|
| ewma 30 | i | 0.134 ± 0.008 | 0.116 ± 0.007 | 0.262 ± 0.048 |
| curve+ewma 30 | i | 0.127 ± 0.009 | 0.110 ± 0.007 | 0.270 ± 0.055 |
| ewma 60 | i | 0.132 ± 0.009 | 0.113 ± 0.008 | 0.291 ± 0.050 |
| curve+ewma 60 | i | 0.120 ± 0.010 | 0.103 ± 0.009 | 0.311 ± 0.065 |
| ewma 90 | i | 0.132 ± 0.009 | 0.113 ± 0.008 | 0.302 ± 0.051 |
| curve+ewma 90 | i | 0.118 ± 0.011 | 0.102 ± 0.010 | 0.328 ± 0.071 |
| ewma 30 | ii | 0.143 ± 0.007 | 0.122 ± 0.006 | 0.260 ± 0.042 |
| curve+ewma 30 | ii | 0.131 ± 0.008 | 0.114 ± 0.007 | 0.273 ± 0.051 |
| ewma 60 | ii | 0.134 ± 0.007 | 0.114 ± 0.006 | 0.282 ± 0.044 |
| curve+ewma 60 | ii | 0.119 ± 0.009 | 0.103 ± 0.008 | 0.305 ± 0.058 |
| ewma 90 | ii | 0.131 ± 0.007 | 0.111 ± 0.006 | 0.293 ± 0.046 |
| curve+ewma 90 | ii | 0.115 ± 0.009 | 0.099 ± 0.008 | 0.320 ± 0.062 |

**Synthetic check** (20 realisations, seeds 20261312..): 4 series, hourly u_i = l_i f + sqrt(1 - l_i^2) e_i, loadings 0.55 + AR(1) (time constant 60 days, sd 0.12), so rho_ij = l_i l_j varies slowly; f, e the unit shapes of the spread check. Truth: E[daily Fisher z | rho] from a 20000-day lookup on a grid of rho (the daily Fisher z is biased for atanh rho). Pooled over the 6 pairs; recovered - exact ± se over realisations.

| estimator | target | exact Delta_z | recovered Delta_z | recovered - exact Delta^2 | z | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|
| ewma 30 | i | 0.126 | 0.123 | -0.00077 ± 0.00051 | -1.5 | 0.308 | 0.277 |
| curve+ewma 30 | i | 0.131 | 0.128 | -0.00064 ± 0.00054 | -1.2 | 0.298 | 0.275 |
| ewma 60 | i | 0.121 | 0.118 | -0.00083 ± 0.00066 | -1.2 | 0.353 | 0.310 |
| curve+ewma 60 | i | 0.128 | 0.125 | -0.00079 ± 0.00069 | -1.2 | 0.336 | 0.302 |
| ewma 90 | i | 0.122 | 0.118 | -0.00085 ± 0.00072 | -1.2 | 0.370 | 0.327 |
| curve+ewma 90 | i | 0.130 | 0.127 | -0.00088 ± 0.00074 | -1.2 | 0.351 | 0.317 |
| ewma 30 | ii | 0.132 | 0.132 | -0.00018 ± 0.00049 | -0.4 | 0.316 | 0.291 |
| curve+ewma 30 | ii | 0.139 | 0.139 | -0.00005 ± 0.00053 | -0.1 | 0.303 | 0.287 |
| ewma 60 | ii | 0.123 | 0.122 | -0.00019 ± 0.00054 | -0.3 | 0.356 | 0.319 |
| curve+ewma 60 | ii | 0.132 | 0.131 | -0.00018 ± 0.00057 | -0.3 | 0.336 | 0.310 |
| ewma 90 | ii | 0.121 | 0.120 | -0.00020 ± 0.00055 | -0.4 | 0.373 | 0.334 |
| curve+ewma 90 | ii | 0.131 | 0.130 | -0.00025 ± 0.00058 | -0.4 | 0.350 | 0.322 |

## Closing the NYCA spread gap

Linearised: d log sd_T = sum_i w_i d log s_i + sum_(i<j) (sd_i sd_j / sd_T^2) d rho_ij, w_i = sum_j Cov_ij / Var_T (hourly error covariance of the calendar month), d rho = (1 - rho^2) d z. Delta_T^2 = mean over months of a' Sigma a, Sigma the joint covariance of the tracking errors (net of noise, target i) of the 11 spreads (ewma 60), the 55 Fisher z (curve+ewma 90) and the NYCA spread (ewma 60), from one bootstrap (200 replicates, seed 20261217). Parts: spreads only (a' Sigma_ss a), correlations only, and twice the spread-correlation cross term.

| quantity | Delta (sqrt of Delta^2) ± se | Delta^2 |
|---|---|---|
| NYCA own (measured) | 0.123 ± 0.034 | 0.01502 |
| implied, total | 0.108 ± 0.037 | 0.01157 |
| part: spread | 0.080 ± 0.034 | +0.00642 |
| part: rho | 0.051 ± 0.010 | +0.00261 |
| part: cross | 0.050 ± 0.025 | +0.00255 |
| direct: implied NYCA log sd from the tracked s_i and rho_ij | 0.126 ± 0.039 | 0.01579 |

Own minus linearised implied Delta: 0.015 ± 0.011; own minus direct: -0.003 ± 0.021 (the direct estimate's replicates use the same year draws). Direct: each day sd_T,hat^2 = sum_ij sd_i sd_j s_i,hat s_j,hat rho_ij,hat (sd_i the month's sd, MW; s_hat = exp of the tracked log s; rho_hat = tanh of the tracked Fisher z), minus log of the NYCA month sd; its constant offset to the NYCA observation (both observations have Jensen offsets) is removed with the mean over the training years (2016 to the year before), as an operator would; noise correction through the linear composites of the inputs.


## Delta with each test year left out

Recommended estimators: bias curve+ewma 30 (nyiso_bias_tracking), spread ewma 60. Delta zones pooled / NYCA, with the noise autocovariance re-estimated without the year. Last rows: all years, and the jackknife se over years.

| left out | bias curve+ewma 30 (i) | bias curve+ewma 30 (ii) | spread ewma 60 (i) | spread ewma 60 (ii) |
|---|---|---|---|---|
| 2018 | 0.201 / 0.126 | 0.220 / 0.146 | 0.113 / 0.126 | 0.110 / 0.121 |
| 2019 | 0.205 / 0.152 | 0.229 / 0.176 | 0.112 / 0.131 | 0.110 / 0.126 |
| 2020 | 0.197 / 0.141 | 0.215 / 0.155 | 0.102 / 0.090 | 0.102 / 0.093 |
| 2021 | 0.203 / 0.151 | 0.223 / 0.171 | 0.115 / 0.128 | 0.113 / 0.125 |
| 2022 | 0.206 / 0.156 | 0.227 / 0.182 | 0.118 / 0.132 | 0.115 / 0.127 |
| 2023 | 0.202 / 0.155 | 0.223 / 0.175 | 0.119 / 0.131 | 0.114 / 0.122 |
| 2024 | 0.204 / 0.153 | 0.223 / 0.176 | 0.112 / 0.126 | 0.107 / 0.119 |
| 2025 | 0.183 / 0.129 | 0.209 / 0.158 | 0.097 / 0.110 | 0.098 / 0.106 |
| none | 0.200 / 0.146 | 0.221 / 0.168 | 0.111 / 0.123 | 0.109 / 0.118 |
| jackknife se | 0.018 / 0.030 | 0.016 / 0.031 | 0.019 / 0.037 | 0.015 / 0.029 |

## Synthetic check (known spread)

nyiso_spread_tracking.synthetic, 30 realisations (seeds 20261212..20261241): 4 series, 2015-2025, hourly errors with zero bias, log s = 0.08 cos(season) + AR(1) (time constant 60 days, sd 0.15, correlated 0.3 across series); unit-variance shape: daily common part (40% of variance, AR(1) 0.5 across days) + hourly AR(1) 0.9, correlated 0.3 across series. y = log(mean_h x^2)/2 centred on the true bias 0; truth log s + c, c = E log(mean_h u^2)/2 from a separate 20000-day simulation. Pooled over the first 3 series; recovered - exact ± se over realisations; sd over realisations of the recovered Delta against the mean bootstrap se (200 replicates each); rbar.

| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|---|---|
| zero | i | 0.253 | 0.250 | -0.0017 ± 0.0007 | -2.5 | 0.019 | 0.018 | 0.746 | 0.753 |
| trail 30 | i | 0.125 | 0.123 | -0.0006 ± 0.0002 | -2.9 | 0.006 | 0.005 | 0.173 | 0.166 |
| curve | i | 0.163 | 0.159 | -0.0013 ± 0.0005 | -2.4 | 0.013 | 0.013 | 0.291 | 0.282 |
| ewma 14 | i | 0.114 | 0.112 | -0.0005 ± 0.0002 | -2.4 | 0.005 | 0.005 | 0.200 | 0.189 |
| curve+ewma 14 | i | 0.114 | 0.112 | -0.0004 ± 0.0002 | -2.2 | 0.006 | 0.005 | 0.176 | 0.163 |
| curve+ewma 30 | i | 0.118 | 0.115 | -0.0008 ± 0.0003 | -2.4 | 0.010 | 0.008 | 0.232 | 0.218 |
| curve+ewma 60 | i | 0.130 | 0.126 | -0.0010 ± 0.0004 | -2.4 | 0.012 | 0.010 | 0.259 | 0.246 |
| reg3 | i | 0.120 | 0.117 | -0.0008 ± 0.0003 | -2.5 | 0.010 | 0.010 | 0.229 | 0.215 |
| blup | i | 0.123 | 0.120 | -0.0007 ± 0.0002 | -2.9 | 0.017 | 0.010 | 0.187 | 0.164 |
| kalman | i | 0.113 | 0.111 | -0.0005 ± 0.0003 | -1.8 | 0.010 | 0.007 | 0.214 | 0.206 |
| zero | ii | 0.247 | 0.245 | -0.0011 ± 0.0006 | -1.7 | 0.019 | 0.017 | 0.771 | 0.773 |
| trail 30 | ii | 0.142 | 0.141 | -0.0004 ± 0.0003 | -1.4 | 0.007 | 0.007 | 0.214 | 0.214 |
| curve | ii | 0.153 | 0.151 | -0.0006 ± 0.0004 | -1.4 | 0.011 | 0.012 | 0.291 | 0.283 |
| ewma 14 | ii | 0.131 | 0.130 | -0.0004 ± 0.0002 | -1.5 | 0.007 | 0.007 | 0.242 | 0.241 |
| curve+ewma 14 | ii | 0.131 | 0.130 | -0.0003 ± 0.0002 | -1.3 | 0.008 | 0.007 | 0.192 | 0.189 |
| curve+ewma 30 | ii | 0.129 | 0.127 | -0.0004 ± 0.0003 | -1.4 | 0.010 | 0.008 | 0.233 | 0.224 |
| curve+ewma 60 | ii | 0.134 | 0.132 | -0.0005 ± 0.0003 | -1.4 | 0.010 | 0.010 | 0.256 | 0.246 |
| reg3 | ii | 0.129 | 0.128 | -0.0003 ± 0.0003 | -1.0 | 0.010 | 0.010 | 0.243 | 0.232 |
| blup | ii | 0.122 | 0.120 | -0.0004 ± 0.0003 | -1.4 | 0.010 | 0.009 | 0.239 | 0.229 |
| kalman | ii | 0.121 | 0.120 | -0.0003 ± 0.0003 | -1.1 | 0.010 | 0.008 | 0.230 | 0.228 |

All 56 rows: max |z| = 2.9; recovered - exact Delta^2 from -0.0017 to +0.0005 (mean -0.0006); mean boot se / sd over realisations = 0.94 (median over rows).

Run time: 72 s. No OPF solves.
