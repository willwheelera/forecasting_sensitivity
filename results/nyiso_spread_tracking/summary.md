# Tracking the current spread (log s) of the NYISO day-ahead load-forecast error

Daily y = log(mean over the day's hours of (x_h - beta_hat_t)^2) / 2, x_h = error_h / sd(series, calendar month) (MW/MW; total = sum of the zones' errors in its own sd), beta_hat_t = the tracked bias (bias_tracking's curve + ewma 30, data through t-2; max difference from that study's estimate on the test years 0.0e+00). y = log s + noise, s the sd of the day's errors about the bias relative to the calendar month's sd (fixed scale); the noise has a constant negative mean (about -0.2), absorbed by every estimator's level. So Delta_s is the sd of the error in log s, i.e. the relative error of the sd. (The influence value (z^2 - 1)/2 of params is a comparison below; it is unusable here because of the daily tails.) Same estimators, targets ((i) day t, (ii) days t..t+29), test years 2008-2025, lag 2, rolling origin, noise correction (slow part a quadratic over lags 15-90 days, noise for lags <= 14) and bootstrap over test years (1000 replicates, seed 20261211) as bias_tracking. Reference: sigma_D = 0.152 (one-year change sd of log s, season cells, pooled; used now in case118).

## Noise of the daily observation

Zones pooled: noise variance 0.2280, slow variance at lag 0 0.0213 (slow sd 0.146), total 0.2493; tau_int = 3.20 (params, log_s whole day: 2.53 ± 0.29). total: noise 0.2300, slow 0.0112.

| lag k | 1 | 2 | 3 | 5 | 7 | 10 | 14 |
|---|---|---|---|---|---|---|---|
| r_k here, zones | 0.341 | 0.156 | 0.098 | 0.069 | 0.075 | 0.029 | 0.020 |
| r_k params (log_s) | 0.339 | 0.118 | 0.063 | 0.031 | 0.041 | 0.008 | 0.006 |
| r_k here, total | 0.350 | 0.187 | 0.139 | 0.089 | 0.098 | 0.034 | 0.012 |

## Delta_s by estimator

Delta_s ± se (tracked-bias centring); best per column in bold. MSE, noise and cov for the zones pooled.

| estimator | (i) zones | (i) total | (ii) zones | (ii) total | (i) MSE | (i) noise | (i) cov | (ii) MSE | (ii) noise | (ii) cov |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 0.351 ± 0.014 | 0.356 ± 0.031 | 0.350 ± 0.013 | 0.359 ± 0.028 | 0.3509 | 0.2280 | 0.0000 | 0.1443 | 0.0219 | 0.0000 |
| trail 7 | 0.259 ± 0.008 | 0.266 ± 0.011 | 0.267 ± 0.005 | 0.267 ± 0.010 | 0.2559 | 0.2280 | 0.0394 | 0.0864 | 0.0219 | 0.0068 |
| trail 30 | 0.158 ± 0.004 | 0.153 ± 0.010 | 0.176 ± 0.005 | 0.164 ± 0.014 | 0.2415 | 0.2280 | 0.0116 | 0.0511 | 0.0219 | 0.0018 |
| trail 90 | 0.148 ± 0.011 | 0.124 ± 0.028 | 0.164 ± 0.009 | 0.143 ± 0.021 | 0.2459 | 0.2280 | 0.0039 | 0.0484 | 0.0219 | 0.0006 |
| trail 365 | 0.155 ± 0.012 | 0.127 ± 0.036 | 0.155 ± 0.009 | 0.131 ± 0.025 | 0.2510 | 0.2280 | 0.0009 | 0.0458 | 0.0219 | 0.0002 |
| month last year | 0.209 ± 0.013 | 0.136 ± 0.041 | 0.216 ± 0.012 | 0.156 ± 0.026 | 0.2717 | 0.2280 | 0.0000 | 0.0686 | 0.0219 | 0.0000 |
| curve | 0.167 ± 0.018 | 0.136 ± 0.039 | 0.165 ± 0.014 | 0.141 ± 0.027 | 0.2557 | 0.2280 | 0.0000 | 0.0491 | 0.0219 | 0.0000 |
| ewma 3 | 0.233 ± 0.007 | 0.239 ± 0.011 | 0.242 ± 0.005 | 0.241 ± 0.010 | 0.2442 | 0.2280 | 0.0381 | 0.0738 | 0.0219 | 0.0067 |
| ewma 7 | 0.173 ± 0.005 | 0.176 ± 0.008 | 0.187 ± 0.004 | 0.181 ± 0.010 | 0.2343 | 0.2280 | 0.0237 | 0.0529 | 0.0219 | 0.0040 |
| ewma 14 | 0.140 ± 0.004 | 0.134 ± 0.010 | 0.158 ± 0.005 | 0.146 ± 0.013 | 0.2335 | 0.2280 | 0.0141 | 0.0447 | 0.0219 | 0.0023 |
| ewma 30 | 0.127 ± 0.009 | 0.111 ± 0.022 | 0.146 ± 0.008 | 0.130 ± 0.018 | 0.2369 | 0.2280 | 0.0073 | 0.0421 | 0.0219 | 0.0012 |
| ewma 60 | 0.132 ± 0.012 | 0.112 ± 0.032 | 0.145 ± 0.009 | 0.130 ± 0.022 | 0.2417 | 0.2280 | 0.0038 | 0.0425 | 0.0219 | 0.0006 |
| ewma 90 | 0.137 ± 0.013 | 0.115 ± 0.035 | 0.146 ± 0.010 | 0.130 ± 0.023 | 0.2442 | 0.2280 | 0.0026 | 0.0429 | 0.0219 | 0.0004 |
| ewma 180 | 0.144 ± 0.014 | 0.119 ± 0.037 | 0.148 ± 0.010 | 0.129 ± 0.025 | 0.2475 | 0.2280 | 0.0013 | 0.0437 | 0.0219 | 0.0002 |
| ewma 365 | 0.151 ± 0.015 | 0.123 ± 0.039 | 0.152 ± 0.011 | 0.129 ± 0.026 | 0.2501 | 0.2280 | 0.0007 | 0.0448 | 0.0219 | 0.0001 |
| curve+ewma 3 | 0.233 ± 0.007 | 0.239 ± 0.011 | 0.240 ± 0.005 | 0.239 ± 0.010 | 0.2441 | 0.2280 | 0.0381 | 0.0727 | 0.0219 | 0.0067 |
| curve+ewma 7 | 0.172 ± 0.005 | 0.175 ± 0.009 | 0.182 ± 0.004 | 0.176 ± 0.010 | 0.2339 | 0.2280 | 0.0237 | 0.0513 | 0.0219 | 0.0040 |
| curve+ewma 14 | 0.136 ± 0.004 | 0.130 ± 0.010 | 0.150 ± 0.005 | 0.135 ± 0.013 | 0.2324 | 0.2280 | 0.0141 | 0.0421 | 0.0219 | 0.0023 |
| curve+ewma 30 | 0.117 ± 0.009 | 0.095 ± 0.025 | 0.132 ± 0.007 | 0.108 ± 0.018 | 0.2345 | 0.2280 | 0.0073 | 0.0381 | 0.0219 | 0.0012 |
| curve+ewma 60 | 0.117 ± 0.012 | 0.084 ± 0.036 | 0.128 ± 0.009 | 0.098 ± 0.024 | 0.2379 | 0.2280 | 0.0038 | 0.0377 | 0.0219 | 0.0006 |
| curve+ewma 90 | 0.121 ± 0.013 | **0.082 ± 0.039** | 0.129 ± 0.009 | 0.096 ± 0.026 | 0.2400 | 0.2280 | 0.0026 | 0.0381 | 0.0219 | 0.0004 |
| curve+ewma 180 | 0.128 ± 0.014 | 0.083 ± 0.041 | 0.132 ± 0.010 | **0.094 ± 0.028** | 0.2430 | 0.2280 | 0.0013 | 0.0391 | 0.0219 | 0.0002 |
| curve+ewma 365 | 0.135 ± 0.015 | 0.087 ± 0.042 | 0.136 ± 0.011 | 0.096 ± 0.029 | 0.2455 | 0.2280 | 0.0007 | 0.0404 | 0.0219 | 0.0001 |
| shrink | 0.146 ± 0.006 | 0.136 ± 0.012 | 0.133 ± 0.011 | 0.104 ± 0.025 | 0.2334 | 0.2280 | 0.0159 | 0.0391 | 0.0219 | 0.0006 |
| reg30 | 0.117 ± 0.012 | 0.097 ± 0.033 | 0.132 ± 0.012 | 0.115 ± 0.025 | 0.2365 | 0.2280 | 0.0053 | 0.0389 | 0.0219 | 0.0005 |
| reg3 | **0.116 ± 0.012** | 0.092 ± 0.034 | 0.132 ± 0.012 | 0.104 ± 0.029 | 0.2364 | 0.2280 | 0.0050 | 0.0389 | 0.0219 | 0.0003 |
| blup | 0.125 ± 0.016 | 0.092 ± 0.037 | **0.126 ± 0.011** | 0.100 ± 0.026 | 0.2390 | 0.2280 | 0.0046 | 0.0373 | 0.0219 | 0.0006 |
| kalman | 0.130 ± 0.007 | 0.123 ± 0.015 | 0.130 ± 0.011 | 0.117 ± 0.025 | 0.2300 | 0.2280 | 0.0148 | 0.0379 | 0.0219 | 0.0011 |

**Recommended: curve+ewma 60** (lowest Delta^2 summed over the four columns; then curve+ewma 90, curve+ewma 180, blup).

**Paired differences in Delta^2 against the best of each column** (bootstrap se):

| estimator | (i) zones | (i) total | (ii) zones | (ii) total |
|---|---|---|---|---|
| curve+ewma 60 | +0.0003 ± 0.0008 | +0.0002 ± 0.0006 | +0.0005 ± 0.0012 | +0.0007 ± 0.0012 |
| curve+ewma 90 | +0.0011 ± 0.0009 | +0.0000 ± 0.0000 | +0.0006 ± 0.0011 | +0.0003 ± 0.0007 |
| curve+ewma 180 | +0.0029 ± 0.0013 | +0.0001 ± 0.0009 | +0.0014 ± 0.0009 | +0.0000 ± 0.0000 |
| blup | +0.0022 ± 0.0016 | +0.0016 ± 0.0014 | +0.0000 ± 0.0000 | +0.0011 ± 0.0012 |
| reg3 | +0.0000 ± 0.0000 | +0.0018 ± 0.0019 | +0.0014 ± 0.0009 | +0.0018 ± 0.0022 |
| curve+ewma 30 | +0.0003 ± 0.0011 | +0.0023 ± 0.0021 | +0.0014 ± 0.0015 | +0.0026 ± 0.0020 |
| curve+ewma 365 | +0.0048 ± 0.0017 | +0.0008 ± 0.0016 | +0.0026 ± 0.0009 | +0.0003 ± 0.0006 |
| reg30 | +0.0003 ± 0.0005 | +0.0027 ± 0.0017 | +0.0015 ± 0.0004 | +0.0042 ± 0.0020 |

**Delta_s per zone** (± se), leading estimators; zones pooled without MHKVL in the last row.

| zone | curve+ewma 60 (i) | curve+ewma 60 (ii) | kalman (i) | kalman (ii) | blup (i) | blup (ii) | reg3 (i) | reg3 (ii) |
|---|---|---|---|---|---|---|---|---|
| CAPITL | 0.091 ± 0.031 | 0.097 ± 0.024 | 0.112 ± 0.014 | 0.110 ± 0.023 | 0.102 ± 0.035 | 0.102 ± 0.026 | 0.103 ± 0.030 | 0.116 ± 0.033 |
| CENTRL | 0.063 ± 0.032 | 0.076 ± 0.026 | 0.094 ± 0.020 | 0.094 ± 0.028 | 0.076 ± 0.037 | 0.085 ± 0.029 | 0.077 ± 0.035 | 0.095 ± 0.032 |
| DUNWOD | 0.136 ± 0.028 | 0.147 ± 0.020 | 0.134 ± 0.014 | 0.140 ± 0.017 | 0.146 ± 0.030 | 0.141 ± 0.020 | 0.133 ± 0.022 | 0.146 ± 0.021 |
| GENESE | 0.088 ± 0.031 | 0.102 ± 0.021 | 0.107 ± 0.015 | 0.108 ± 0.023 | 0.085 ± 0.034 | 0.097 ± 0.025 | 0.082 ± 0.031 | 0.094 ± 0.027 |
| HUDVL | 0.106 ± 0.017 | 0.117 ± 0.013 | 0.104 ± 0.013 | 0.113 ± 0.013 | 0.119 ± 0.020 | 0.115 ± 0.014 | 0.111 ± 0.015 | 0.125 ± 0.018 |
| LONGIL | 0.152 ± 0.024 | 0.163 ± 0.018 | 0.163 ± 0.009 | 0.156 ± 0.019 | 0.154 ± 0.028 | 0.156 ± 0.021 | 0.142 ± 0.022 | 0.158 ± 0.023 |
| MHKVL | 0.093 ± 0.010 | 0.098 ± 0.009 | 0.100 ± 0.012 | 0.107 ± 0.013 | 0.110 ± 0.014 | 0.106 ± 0.012 | 0.097 ± 0.012 | 0.103 ± 0.012 |
| MILLWD | 0.095 ± 0.024 | 0.110 ± 0.014 | 0.133 ± 0.009 | 0.106 ± 0.020 | 0.111 ± 0.039 | 0.098 ± 0.021 | 0.097 ± 0.024 | 0.111 ± 0.019 |
| NORTH | 0.195 ± 0.041 | 0.213 ± 0.037 | 0.175 ± 0.027 | 0.210 ± 0.042 | 0.202 ± 0.048 | 0.212 ± 0.043 | 0.176 ± 0.031 | 0.207 ± 0.035 |
| NYC | 0.117 ± 0.028 | 0.121 ± 0.021 | 0.152 ± 0.014 | 0.145 ± 0.022 | 0.118 ± 0.034 | 0.119 ± 0.025 | 0.118 ± 0.027 | 0.127 ± 0.025 |
| WEST | 0.093 ± 0.028 | 0.108 ± 0.018 | 0.124 ± 0.010 | 0.098 ± 0.025 | 0.096 ± 0.037 | 0.106 ± 0.027 | 0.102 ± 0.025 | 0.125 ± 0.034 |
| total | 0.084 ± 0.036 | 0.098 ± 0.024 | 0.123 ± 0.015 | 0.117 ± 0.025 | 0.092 ± 0.037 | 0.100 ± 0.026 | 0.092 ± 0.034 | 0.104 ± 0.029 |
| zones ex MHKVL | 0.119 | 0.131 | 0.132 | 0.132 | 0.126 | 0.128 | 0.117 | 0.134 |

**Pooled between-zone correlation rbar** (mean off-diagonal / mean diagonal Delta^2 over zones; se half the 16-84% range of the bootstrap):

| estimator | (i) | (ii) |
|---|---|---|
| curve+ewma 60 | -0.048 ± 0.175 | 0.040 ± 0.102 |
| curve+ewma 90 | -0.065 ± 0.185 | 0.033 ± 0.110 |
| curve+ewma 180 | -0.059 ± 0.186 | 0.037 ± 0.114 |
| blup | -0.050 ± 0.170 | 0.029 ± 0.118 |
| reg3 | 0.017 ± 0.143 | 0.054 ± 0.111 |
| curve+ewma 30 | 0.048 ± 0.113 | 0.080 ± 0.083 |
| curve+ewma 365 | -0.034 ± 0.172 | 0.054 ± 0.112 |
| reg30 | 0.015 ± 0.136 | 0.049 ± 0.106 |

## Does the centring matter?

Delta_s (zones pooled / total) with y centred on the tracked bias (operational), on the month-year mean of x (as params; uses the month's future days) and not centred. Same seeds.

| centring | curve+ewma 60 (i) | curve+ewma 60 (ii) | kalman (i) | kalman (ii) | trail 30 (i) | trail 30 (ii) | curve (i) | curve (ii) | zero (i) | zero (ii) |
|---|---|---|---|---|---|---|---|---|---|---|
| tracked bias | 0.117 / 0.084 | 0.128 / 0.098 | 0.130 / 0.123 | 0.130 / 0.117 | 0.158 / 0.153 | 0.176 / 0.164 | 0.167 / 0.136 | 0.165 / 0.141 | 0.351 / 0.356 | 0.350 / 0.359 |
| month-year mean | 0.122 / 0.082 | 0.131 / 0.100 | 0.129 / 0.114 | 0.133 / 0.115 | 0.159 / 0.144 | 0.178 / 0.156 | 0.171 / 0.134 | 0.168 / 0.140 | 0.374 / 0.380 | 0.372 / 0.383 |
| none | 0.155 / 0.113 | 0.163 / 0.117 | 0.167 / 0.128 | 0.175 / 0.128 | 0.172 / 0.170 | 0.199 / 0.203 | 0.229 / 0.154 | 0.222 / 0.149 | 0.436 / 0.269 | 0.432 / 0.264 |

Mean y over zones and test days: tracked bias -0.2844, month-year mean -0.3135, none -0.0019.

## Comparison: the influence value (z^2 - 1)/2

Mean excess kurtosis of the daily observation over zones: influence 1112, log 0.20. Delta (zones / total) with the influence value (tracked-bias centring, 200 replicates); nan where the Kalman fit failed. The few days with sd 5-10 times the month's (e.g. 2016-12-26) dominate.

| observation | curve+ewma 60 (i) | curve+ewma 60 (ii) | kalman (i) | kalman (ii) | trail 30 (i) | trail 30 (ii) | curve (i) | curve (ii) | zero (i) | zero (ii) |
|---|---|---|---|---|---|---|---|---|---|---|
| log (main) | 0.117 / 0.084 | 0.128 / 0.098 | 0.130 / 0.123 | 0.130 / 0.117 | 0.158 / 0.153 | 0.176 / 0.164 | 0.167 / 0.136 | 0.165 / 0.141 | 0.351 / 0.356 | 0.350 / 0.359 |
| influence | 0.000 / 0.201 | 0.294 / 0.234 | nan / 0.329 | nan / 0.193 | 0.400 / 0.426 | 0.520 / 0.451 | 0.000 / 0.152 | 0.258 / 0.184 | 0.000 / 0.095 | 0.240 / 0.141 |

## Kalman model: fit and calibration

Medians over test years, mean over zones. Persistence of log s is lower than of b (month-to-month 0.59 against 0.84), so phi_a and the realised/predicted ratio are the checks.

| series | phi_a | time constant (days) | slow sd | noise var (model) | noise var (nonparam.) |
|---|---|---|---|---|---|
| zones | 0.9302 | 14 | 0.224 | 0.1992 | 0.2280 |
| total | 0.8956 | 9 | 0.232 | 0.1688 | 0.2300 |

| target | series | realised MSE | predicted MSE | ratio | model Delta^2 | nonparametric Delta^2 |
|---|---|---|---|---|---|---|
| i | zones | 0.2283 | 0.2248 | 1.016 | 0.0346 | 0.0168 |
| i | total | 0.2235 | 0.2041 | 1.095 | 0.0347 | 0.0150 |
| ii | zones | 0.0378 | 0.0325 | 1.162 | 0.0203 | 0.0170 |
| ii | total | 0.0376 | 0.0290 | 1.296 | 0.0185 | 0.0137 |
Note: the hourly error covariance cov_m used in this section (weights v_z, correlations rho) is fit on all years; the scale of x is the trailing monthly sd (earlier season-years only).


## Between-zone correlation of the spread estimation errors (target i)

As for the bias (bias_tracking): per pair corr = Delta_zw / sqrt(Delta_zz Delta_ww), net of the noise cross-covariances; se half the 16-84% range of the year bootstrap; pairs with se > 0.5 or no estimate left out of the fits; 1/se^2 weights; jackknife over zones; R^2 weighted, in sample and leave-one-zone-out. Size model exp(-d/d0) a_i a_j, a_i^2 = 1/(1 + kappa/L_i).

Mean over the 55 pairs: curve+ewma 60 -0.083, kalman 0.104; hourly rho 0.304, rho^2 0.119; daily y (total) 0.218, daily y noise part 0.241; pooled rbar (curve+ewma 60) -0.048.

| estimator | MHKVL | model | pairs | c0 | d0 (km) | kappa (MW) | R^2 | R^2 LOZO |
|---|---|---|---|---|---|---|---|---|
| curve+ewma 60 | in | c0 exp(-d/d0) | 47 | 0.50 ± 0.64 | 100 ± 96 | - | 0.33 | 0.05 |
| curve+ewma 60 | in | size, kappa free | 47 | 1 | 127 ± 41 | 2065 ± 3768 | 0.47 | 0.37 |
| curve+ewma 60 | in | size, kappa fixed | 47 | 1 | 70 ± 58 | 672 (fixed) | 0.42 | 0.21 |
| curve+ewma 60 | out | c0 exp(-d/d0) | 37 | 0.59 ± 0.56 | 66 ± 58 | - | 0.37 | -0.04 |
| curve+ewma 60 | out | size, kappa free | 37 | 1 | 107 ± 116 | 2068 ± 2577 | 0.53 | 0.02 |
| curve+ewma 60 | out | size, kappa fixed | 37 | 1 | 61 ± 56 | 672 (fixed) | 0.48 | 0.11 |
| kalman | in | c0 exp(-d/d0) | 55 | 0.48 ± 0.41 | 113 ± 207 | - | 0.32 | 0.14 |
| kalman | in | size, kappa free | 55 | 1 | 147 ± 237 | 1679 ± 2124 | 0.38 | 0.24 |
| kalman | in | size, kappa fixed | 55 | 1 | 77 ± 32 | 672 (fixed) | 0.36 | 0.31 |
| kalman | out | c0 exp(-d/d0) | 45 | 0.57 ± 0.52 | 80 ± 148 | - | 0.36 | 0.19 |
| kalman | out | size, kappa free | 45 | 1 | 96 ± 241 | 1105 ± 2192 | 0.41 | 0.29 |
| kalman | out | size, kappa fixed | 45 | 1 | 73 ± 25 | 672 (fixed) | 0.41 | 0.37 |

**Ratio to the forecast-error correlation**: y = c x through the origin, weights 1/se_y^2, jackknife se over zones; chi2/df of the residuals; weighted R^2 of y = c x (1 - SSR/SST about the weighted mean; negative: worse than a constant); correlation over pairs. x: hourly rho; rho^2; the hourly size model C (d0 326 km, kappa 672 MW) and C o C; corr of the daily y series (total, and its noise part).

| estimator | x | c ± se | chi2/df | R^2 | corr(y, x) | median ratio | mean x |
|---|---|---|---|---|---|---|---|
| curve+ewma 60 | rho | 0.46 ± 0.40 | 0.69 | 0.27 | 0.26 | 0.09 | 0.302 |
| curve+ewma 60 | rho2 | 0.90 ± 0.78 | 0.59 | 0.37 | 0.28 | 0.23 | 0.121 |
| curve+ewma 60 | C | 0.45 ± 0.34 | 0.65 | 0.31 | 0.37 | 0.09 | 0.308 |
| curve+ewma 60 | CC | 0.89 ± 0.49 | 0.50 | 0.47 | 0.41 | 0.25 | 0.117 |
| curve+ewma 60 | daily | 0.63 ± 0.52 | 0.65 | 0.30 | 0.29 | 0.15 | 0.222 |
| curve+ewma 60 | daily_noise | 0.56 ± 0.55 | 0.73 | 0.22 | 0.16 | 0.13 | 0.240 |
| kalman | rho | 0.51 ± 0.16 | 1.47 | 0.37 | 0.45 | 0.38 | 0.304 |
| kalman | rho2 | 1.02 ± 0.20 | 1.45 | 0.38 | 0.48 | 0.91 | 0.119 |
| kalman | C | 0.48 ± 0.14 | 1.59 | 0.31 | 0.42 | 0.37 | 0.306 |
| kalman | CC | 0.97 ± 0.19 | 1.47 | 0.37 | 0.47 | 0.98 | 0.113 |
| kalman | daily | 0.72 ± 0.17 | 1.17 | 0.50 | 0.58 | 0.71 | 0.218 |
| kalman | daily_noise | 0.63 ± 0.19 | 1.51 | 0.35 | 0.43 | 0.55 | 0.241 |

**Consistency: total Delta_s from the all zones.** To first order, with the error correlation fixed, d log s_N = sum_z v_z d log s_z, v_z = sum_w Cov_zw / Var_N (hourly error covariance of the calendar month, MW^2); Delta_N^2 = mean over months of sum_zw v_z v_w Delta_z Delta_w corr_zw. corr: measured per pair (cross Delta^2 directly), fitted models (MHKVL in), the hourly C and C o C (not fitted), 0, 1. v_z: mean over months CAPITL 0.07, CENTRL 0.09, DUNWOD 0.04, GENESE 0.05, HUDVL 0.08, LONGIL 0.19, MHKVL 0.05, MILLWD 0.03, NORTH 0.01, NYC 0.31, WEST 0.06.

| estimator | total own Delta | measured corr | c0 exp(-d/d0) | size, kappa free | size, kappa fixed | C hourly | C o C hourly | corr 0 | corr 1 |
|---|---|---|---|---|---|---|---|---|---|
| curve+ewma 60 | 0.084 ± 0.036 | 0.055 ± 0.028 | 0.064 | 0.066 | 0.065 | 0.083 | 0.069 | 0.050 | 0.112 |
| kalman | 0.123 ± 0.015 | 0.080 ± 0.012 | 0.077 | 0.082 | 0.079 | 0.099 | 0.083 | 0.061 | 0.134 |

Reading (curve+ewma 60), computed from the tables above: in-sample R^2 of the distance/size fits 0.33 to 0.47, leave-one-zone-out R^2 0.05 to 0.37. Weighted R^2 of y = c x ranges +0.22 to +0.47 over x (all positive). chi2/df (lower is a better fit): rho 0.69, rho^2 0.59 (rho2 fits better); C 0.65, C o C 0.50 (CC fits better); lowest overall: CC (0.50). The zones' first-order total is compared with the total's own Delta_s in the consistency table; any gap there is not attributed to a cause here.

Note: the scale of x is the trailing monthly sd (earlier season-years only); the diagnostics here that use the hourly error covariance cov_m (gap weights, noise-correction composite) use all years.


## Tracking the between-zone correlation

Daily observation per zone pair: Fisher z of the day's correlation of the hourly z = x - beta_hat (tracked bias, as for the spread), r = mean_h z_i z_j / sqrt(mean_h z_i^2 mean_h z_j^2). Estimators ewma and curve + ewma (half-lives [30, 60, 90]), same targets, test years, lag, noise correction and year bootstrap (200 replicates, seed 20261216). Delta_z: pooled over the 55 pairs (mean Delta^2, then sqrt), Fisher units; Delta_rho: in correlation units, each pair's Delta_z times (1 - rho^2) with rho the pair's hourly correlation (mean over calendar months). rbar: mean between-pair correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2; se half the 16-84% range). References: one-year change sd of rho 0.091 (season cells, params); between-pair correlation of annual departures 0.55.

Mean daily Fisher z over pairs and test days 0.437 (tanh: 0.411); mean hourly rho over pairs 0.325. Noise variance of the daily Fisher z (pairs pooled) 0.448.

| estimator | target | Delta_z ± se | Delta_rho ± se | rbar ± se |
|---|---|---|---|---|
| ewma 30 | i | 0.134 ± 0.005 | 0.114 ± 0.005 | 0.247 ± 0.032 |
| curve+ewma 30 | i | 0.124 ± 0.006 | 0.107 ± 0.005 | 0.239 ± 0.039 |
| ewma 60 | i | 0.130 ± 0.007 | 0.110 ± 0.006 | 0.274 ± 0.040 |
| curve+ewma 60 | i | 0.115 ± 0.008 | 0.098 ± 0.007 | 0.275 ± 0.052 |
| ewma 90 | i | 0.130 ± 0.007 | 0.109 ± 0.007 | 0.283 ± 0.042 |
| curve+ewma 90 | i | 0.113 ± 0.009 | 0.097 ± 0.008 | 0.291 ± 0.059 |
| ewma 30 | ii | 0.145 ± 0.005 | 0.123 ± 0.005 | 0.248 ± 0.028 |
| curve+ewma 30 | ii | 0.130 ± 0.006 | 0.112 ± 0.005 | 0.237 ± 0.034 |
| ewma 60 | ii | 0.135 ± 0.006 | 0.114 ± 0.005 | 0.263 ± 0.032 |
| curve+ewma 60 | ii | 0.116 ± 0.007 | 0.100 ± 0.006 | 0.266 ± 0.044 |
| ewma 90 | ii | 0.131 ± 0.006 | 0.111 ± 0.006 | 0.270 ± 0.035 |
| curve+ewma 90 | ii | 0.111 ± 0.007 | 0.096 ± 0.007 | 0.279 ± 0.050 |

**Synthetic check** (20 realisations, seeds 20261312..): 4 series, hourly u_i = l_i f + sqrt(1 - l_i^2) e_i, loadings 0.55 + AR(1) (time constant 60 days, sd 0.12), so rho_ij = l_i l_j varies slowly; f, e the unit shapes of the spread check. Truth: E[daily Fisher z | rho] from a 20000-day lookup on a grid of rho (the daily Fisher z is biased for atanh rho). Pooled over the 6 pairs; recovered - exact ± se over realisations.

| estimator | target | exact Delta_z | recovered Delta_z | recovered - exact Delta^2 | z | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|
| ewma 30 | i | 0.126 | 0.121 | -0.00111 ± 0.00060 | -1.9 | 0.301 | 0.302 |
| curve+ewma 30 | i | 0.128 | 0.124 | -0.00103 ± 0.00059 | -1.7 | 0.296 | 0.299 |
| ewma 60 | i | 0.120 | 0.114 | -0.00132 ± 0.00071 | -1.9 | 0.340 | 0.347 |
| curve+ewma 60 | i | 0.124 | 0.119 | -0.00120 ± 0.00069 | -1.7 | 0.331 | 0.337 |
| ewma 90 | i | 0.120 | 0.114 | -0.00141 ± 0.00074 | -1.9 | 0.356 | 0.367 |
| curve+ewma 90 | i | 0.125 | 0.120 | -0.00126 ± 0.00072 | -1.8 | 0.345 | 0.353 |
| ewma 30 | ii | 0.132 | 0.129 | -0.00072 ± 0.00054 | -1.3 | 0.314 | 0.316 |
| curve+ewma 30 | ii | 0.136 | 0.133 | -0.00063 ± 0.00053 | -1.2 | 0.308 | 0.311 |
| ewma 60 | ii | 0.121 | 0.118 | -0.00070 ± 0.00055 | -1.3 | 0.346 | 0.352 |
| curve+ewma 60 | ii | 0.126 | 0.124 | -0.00056 ± 0.00052 | -1.1 | 0.335 | 0.340 |
| ewma 90 | ii | 0.118 | 0.115 | -0.00071 ± 0.00054 | -1.3 | 0.359 | 0.368 |
| curve+ewma 90 | ii | 0.124 | 0.122 | -0.00056 ± 0.00051 | -1.1 | 0.347 | 0.353 |

## Closing the total spread gap

Linearised: d log sd_T = sum_i w_i d log s_i + sum_(i<j) (sd_i sd_j / sd_T^2) d rho_ij, w_i = sum_j Cov_ij / Var_T (hourly error covariance of the calendar month), d rho = (1 - rho^2) d z. Delta_T^2 = mean over months of a' Sigma a, Sigma the joint covariance of the tracking errors (net of noise, target i) of the 11 spreads (ewma 60), the 55 Fisher z (curve+ewma 90) and the total spread (ewma 60), from one bootstrap (200 replicates, seed 20261217). Parts: spreads only (a' Sigma_ss a), correlations only, and twice the spread-correlation cross term.

| quantity | Delta (sqrt of Delta^2) ± se | Delta^2 |
|---|---|---|
| total own (measured) | 0.112 ± 0.032 | 0.01265 |
| implied, total | 0.108 ± 0.036 | 0.01171 |
| part: spread | 0.091 ± 0.023 | +0.00829 |
| part: rho | 0.047 ± 0.011 | +0.00217 |
| part: cross | 0.035 ± 0.030 | +0.00125 |
| direct: implied total log sd from the tracked s_i and rho_ij | 0.102 ± 0.036 | 0.01037 |

Own minus linearised implied Delta: 0.004 ± 0.014; own minus direct: 0.011 ± 0.016 (the direct estimate's replicates use the same year draws). Direct: each day sd_T,hat^2 = sum_ij sd_i sd_j s_i,hat s_j,hat rho_ij,hat (sd_i the month's sd, MW; s_hat = exp of the tracked log s; rho_hat = tanh of the tracked Fisher z), minus log of the total month sd; its constant offset to the total observation (both observations have Jensen offsets) is removed with the mean over the training years (the second season-year to the year before), as an operator would; noise correction through the linear composites of the inputs.


## Delta with each test year left out

Recommended estimators: bias curve+ewma 30 (bias_tracking), spread curve+ewma 60. Delta zones pooled / total, with the noise autocovariance re-estimated without the year. Last rows: all years, and the jackknife se over years.

| left out | bias curve+ewma 30 (i) | bias curve+ewma 30 (ii) | spread curve+ewma 60 (i) | spread curve+ewma 60 (ii) |
|---|---|---|---|---|
| 2008 | 0.225 / 0.130 | 0.254 / 0.147 | 0.117 / 0.091 | 0.128 / 0.103 |
| 2009 | 0.216 / 0.133 | 0.243 / 0.147 | 0.112 / 0.080 | 0.124 / 0.097 |
| 2010 | 0.230 / 0.141 | 0.258 / 0.159 | 0.118 / 0.085 | 0.129 / 0.099 |
| 2011 | 0.209 / 0.144 | 0.232 / 0.159 | 0.116 / 0.088 | 0.127 / 0.102 |
| 2012 | 0.229 / 0.142 | 0.258 / 0.159 | 0.121 / 0.089 | 0.130 / 0.101 |
| 2013 | 0.230 / 0.139 | 0.257 / 0.155 | 0.121 / 0.088 | 0.131 / 0.100 |
| 2014 | 0.228 / 0.132 | 0.257 / 0.150 | 0.115 / 0.085 | 0.126 / 0.099 |
| 2015 | 0.231 / 0.135 | 0.260 / 0.154 | 0.121 / 0.100 | 0.131 / 0.109 |
| 2016 | 0.226 / 0.123 | 0.253 / 0.137 | 0.115 / 0.069 | 0.127 / 0.089 |
| 2017 | 0.230 / 0.139 | 0.258 / 0.156 | 0.118 / 0.089 | 0.129 / 0.102 |
| 2018 | 0.229 / 0.131 | 0.259 / 0.149 | 0.118 / 0.085 | 0.130 / 0.101 |
| 2019 | 0.230 / 0.139 | 0.258 / 0.152 | 0.113 / 0.076 | 0.126 / 0.094 |
| 2020 | 0.225 / 0.129 | 0.253 / 0.145 | 0.115 / 0.064 | 0.127 / 0.085 |
| 2021 | 0.228 / 0.135 | 0.257 / 0.153 | 0.117 / 0.082 | 0.129 / 0.099 |
| 2022 | 0.229 / 0.137 | 0.256 / 0.153 | 0.120 / 0.087 | 0.131 / 0.100 |
| 2023 | 0.228 / 0.138 | 0.257 / 0.155 | 0.119 / 0.083 | 0.130 / 0.098 |
| 2024 | 0.225 / 0.136 | 0.253 / 0.150 | 0.115 / 0.083 | 0.126 / 0.097 |
| 2025 | 0.225 / 0.137 | 0.253 / 0.157 | 0.115 / 0.076 | 0.126 / 0.094 |
| none | 0.226 / 0.136 | 0.254 / 0.152 | 0.117 / 0.084 | 0.128 / 0.098 |
| jackknife se | 0.022 / 0.021 | 0.027 / 0.023 | 0.012 / 0.033 | 0.009 / 0.021 |

## Synthetic check (known spread)

spread_tracking.synthetic, 30 realisations (seeds 20261212..20261241): 4 series, season-years 2005-2025, hourly errors with zero bias, log s = 0.08 cos(season) + AR(1) (time constant 60 days, sd 0.15, correlated 0.3 across series); unit-variance shape: daily common part (40% of variance, AR(1) 0.5 across days) + hourly AR(1) 0.9, correlated 0.3 across series. y = log(mean_h x^2)/2 centred on the true bias 0; truth log s + c, c = E log(mean_h u^2)/2 from a separate 20000-day simulation. Pooled over the first 3 series; recovered - exact ± se over realisations; sd over realisations of the recovered Delta against the mean bootstrap se (200 replicates each); rbar.

| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |
|---|---|---|---|---|---|---|---|---|---|
| zero | i | 0.256 | 0.253 | -0.0014 ± 0.0005 | -2.6 | 0.013 | 0.013 | 0.759 | 0.765 |
| trail 30 | i | 0.127 | 0.124 | -0.0006 ± 0.0002 | -3.7 | 0.005 | 0.004 | 0.195 | 0.191 |
| curve | i | 0.159 | 0.156 | -0.0011 ± 0.0003 | -3.3 | 0.008 | 0.009 | 0.320 | 0.317 |
| ewma 14 | i | 0.115 | 0.113 | -0.0004 ± 0.0001 | -2.8 | 0.004 | 0.003 | 0.216 | 0.214 |
| curve+ewma 14 | i | 0.115 | 0.113 | -0.0004 ± 0.0002 | -2.6 | 0.004 | 0.004 | 0.196 | 0.193 |
| curve+ewma 30 | i | 0.117 | 0.115 | -0.0006 ± 0.0002 | -2.6 | 0.006 | 0.006 | 0.266 | 0.257 |
| curve+ewma 60 | i | 0.128 | 0.125 | -0.0008 ± 0.0003 | -2.9 | 0.007 | 0.007 | 0.301 | 0.292 |
| reg3 | i | 0.115 | 0.112 | -0.0009 ± 0.0002 | -3.9 | 0.006 | 0.006 | 0.260 | 0.252 |
| blup | i | 0.115 | 0.112 | -0.0006 ± 0.0002 | -3.3 | 0.008 | 0.006 | 0.219 | 0.212 |
| kalman | i | 0.110 | 0.107 | -0.0005 ± 0.0002 | -2.9 | 0.006 | 0.005 | 0.239 | 0.231 |
| zero | ii | 0.249 | 0.247 | -0.0009 ± 0.0005 | -1.8 | 0.014 | 0.013 | 0.784 | 0.786 |
| trail 30 | ii | 0.143 | 0.142 | -0.0001 ± 0.0002 | -0.6 | 0.006 | 0.005 | 0.241 | 0.241 |
| curve | ii | 0.149 | 0.147 | -0.0006 ± 0.0002 | -2.5 | 0.007 | 0.008 | 0.321 | 0.318 |
| ewma 14 | ii | 0.132 | 0.131 | -0.0002 ± 0.0002 | -1.0 | 0.005 | 0.005 | 0.268 | 0.265 |
| curve+ewma 14 | ii | 0.131 | 0.130 | -0.0002 ± 0.0002 | -0.9 | 0.006 | 0.005 | 0.226 | 0.223 |
| curve+ewma 30 | ii | 0.127 | 0.126 | -0.0003 ± 0.0002 | -1.3 | 0.006 | 0.006 | 0.276 | 0.269 |
| curve+ewma 60 | ii | 0.131 | 0.130 | -0.0004 ± 0.0002 | -1.9 | 0.006 | 0.007 | 0.305 | 0.296 |
| reg3 | ii | 0.122 | 0.121 | -0.0004 ± 0.0002 | -1.9 | 0.007 | 0.007 | 0.282 | 0.276 |
| blup | ii | 0.118 | 0.116 | -0.0004 ± 0.0002 | -2.0 | 0.006 | 0.006 | 0.273 | 0.269 |
| kalman | ii | 0.117 | 0.115 | -0.0003 ± 0.0002 | -1.5 | 0.006 | 0.006 | 0.269 | 0.262 |

All 56 rows: max |z| = 3.9; recovered - exact Delta^2 from -0.0014 to +0.0003 (mean -0.0005); mean boot se / sd over realisations = 1.03 (median over rows).

Run time: 198 s. No OPF solves.
