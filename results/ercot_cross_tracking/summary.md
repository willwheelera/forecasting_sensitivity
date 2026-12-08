# Correlation between the tracking errors of different error-model parameters (NYISO, same zone)

Daily observations (season-years 2017-2025, all zones + total): bias x = daily mean of error / sd(series, calendar month); log s y = log(mean_h (x_h - beta_hat)^2) / 2 (results/nyiso_spread_tracking/daily.parquet); 1/nu and g: one-step SkewT influence means, hours standardised per (series, season-year, 4-h block) (results/nyiso_shape_tracking/daily.parquet). Trackers (whole-day, as the notes recommend): bias curve+ewma 30, log s ewma 60, 1/nu ewma 365, g ewma 365. Lag 2, test years 2020-2025, rolling origin. Targets: (i) the parameter of day t, (ii) of days t..t+29.

Delta_pq = cross MSE - noise cross-covariance of the targets + sum_k w_p(k) gamma_pq(k) + sum_k w_q(k) gamma_qp(k) (the between-zone construction of nyiso_bias_tracking, with p, q different parameters). The four parameters' observations are columns of one matrix, so the noise cross-covariance gamma_pq(d) = Cov(eps_p(s), eps_q(s + d)), d = 0..14 (both signs of the lag, through gamma_qp), is estimated as each study estimates its own: 'quadratic' = lag products of y about the all-years seasonal curve, minus a quadratic in d fitted over d = 15-90 to the symmetrised cross-covariance (bias and spread studies); 'local' = lag products about the centred 61-day mean, deconvolved for the centring (shape study). Primary: quadratic for bias-log s, local for pairs with a shape parameter. Correlation: zones pooled, mean_z Delta_pq / sqrt(mean_z Delta_pp mean_z Delta_qq); total its own ratio. se: half the 16-84% range of the year bootstrap (1000 replicates, seed 20261231), which resamples the 6 test years 2020-2025 with replacement; the noise is re-estimated in each replicate. 'n/a': undefined, a recovered diagonal Delta^2 <= 0.

## Own Delta, against the single-parameter studies (zones pooled, sqrt of mean Delta^2)

| parameter | tracker | noise | (i) | (ii) |
|---|---|---|---|---|
| bias | curve+ewma 30 | quadratic | 0.3116 | 0.3471 |
| bias | curve+ewma 30 | local | 0.2554 | 0.3259 |
| log s | ewma 60 | quadratic | 0.1343 | 0.1415 |
| log s | ewma 60 | local | 0.1212 | 0.1367 |
| 1/nu | ewma 365 | quadratic | 0.0839 | 0.0770 |
| 1/nu | ewma 365 | local | 0.0821 | 0.0740 |
| g | ewma 365 | quadratic | 0.0425 | 0.0408 |
| g | ewma 365 | local | 0.0407 | 0.0413 |

Single-parameter studies: bias curve+ewma 30 0.200 (i) / 0.221 (ii) (quadratic); log s ewma 60 0.111 (i) (quadratic); 1/nu ewma 365 0.0530 (i) / 0.0464 (ii) (local); g ewma 365 0.0289 (ii) (local).

## Same-zone correlation of the tracking errors

Headline, bias - log s (target ii, quadratic noise): zones pooled +0.21 ± 0.14, total +0.66 ± 0.57.

The band's r = -0.46 (results/nyiso_params/summary.md, b - log_s net) is the correlation of the slow month-to-year movements of the two parameters, after the sampling noise of the monthly fits is removed. The trackers follow those slow movements; the tracking errors are what they leave. The band's Delta_b and Delta_s are tracking errors, so their correlation is the one in this table (about 0 for the zones), not -0.46.

Primary noise method per pair in bold. 'noise corr': lag-0 correlation of the two observations' noise (zones pooled, point estimate), i.e. how much the correction removes.

| pair | noise | (i) zones | (i) total | (ii) zones | (ii) total | noise corr |
|---|---|---|---|---|---|---|
| bias - log s | quadratic | **+0.20 ± 0.18** | +0.77 ± 0.53 | **+0.21 ± 0.14** | +0.66 ± 0.57 | -0.142 |
| bias - log s | local | +0.15 ± 0.13 | +0.96 ± 0.52 | +0.18 ± 0.10 | +0.59 ± 0.40 | -0.127 |
| bias - 1/nu | quadratic | +0.17 ± 0.17 | +4.62 ± 0.71 | +0.15 ± 0.14 | +0.87 ± 0.50 | -0.073 |
| bias - 1/nu | local | **+0.06 ± 0.13** | n/a | **+0.10 ± 0.10** | +0.46 ± 0.46 | -0.064 |
| log s - 1/nu | quadratic | -0.54 ± 0.32 | -8.70 ± 3.65 | -0.50 ± 0.22 | -1.06 ± 1.76 | +0.031 |
| log s - 1/nu | local | **-0.38 ± 0.30** | n/a | **-0.38 ± 0.13** | -0.48 ± 0.60 | +0.023 |
| bias - g | quadratic | +0.04 ± 0.09 | +0.31 ± 0.19 | +0.00 ± 0.08 | +0.10 ± 0.17 | +0.456 |
| bias - g | local | **-0.15 ± 0.05** | n/a | **-0.01 ± 0.06** | -0.18 ± 0.23 | +0.451 |
| log s - g | quadratic | -0.40 ± 0.37 | -0.58 ± 1.46 | -0.28 ± 0.25 | -0.21 ± 0.85 | -0.087 |
| log s - g | local | **-0.41 ± 0.32** | n/a | **-0.22 ± 0.19** | +0.05 ± 0.54 | -0.089 |

## Between-zone bias - log s correlation against distance

Zone i bias with zone j log s, both orders averaged, pooled over the zone pairs in each distance tercile (load-centre great-circle km, results/nyiso_distance): mean Delta_b(i),s(j) / sqrt(mean_z Delta_b mean_z Delta_s). Same zone (0 km) from the table above.

| distance (km) | pairs | noise | (i) | (ii) |
|---|---|---|---|---|
| 0 | 8 | quadratic | +0.20 ± 0.18 | +0.21 ± 0.14 |
| 135-326 | 9 | quadratic | -0.14 ± 0.14 | -0.13 ± 0.12 |
| 327-456 | 9 | quadratic | +0.01 ± 0.14 | +0.05 ± 0.10 |
| 471-765 | 10 | quadratic | -0.05 ± 0.11 | -0.02 ± 0.10 |
| 0 | 8 | local | +0.15 ± 0.13 | +0.18 ± 0.10 |
| 135-326 | 9 | local | -0.07 ± 0.11 | -0.10 ± 0.11 |
| 327-456 | 9 | local | +0.11 ± 0.08 | +0.08 ± 0.07 |
| 471-765 | 10 | local | +0.01 ± 0.08 | +0.00 ± 0.08 |

## Synthetic check

30 replicates of synthetic_cross (11 series, season-years 2017-2025; seeds 20261232 + k, bootstrap seeds [20261232, k], 200 replicates resampling the 6 test years): observations = slow truth (AR(1) + seasonal) + AR(2) noise, one block per parameter-like series (bias: noise variance 0.5, slow sd 0.35, log s: noise variance 0.22, slow sd 0.15, 1/nu: noise variance 0.24, slow sd 0.03, g: noise variance 0.049, slow sd 0.02). Slow innovations correlated bias-log s -0.50, bias-1/nu +0.30, bias-g +0.30, log s-1/nu +0.30, log s-g -0.20, 1/nu-g +0.10; noise innovations bias-log s +0.40, bias-1/nu +0.20, bias-g +0.30, log s-1/nu -0.20, log s-g -0.05, 1/nu-g +0.00 between the parameters of a series; noise AR(2) differs by parameter, so the noise cross-covariance is lag-asymmetric. Trackers as on the data. Exact: the same pooled correlation with the errors taken against the truth. The 1/nu- and g-like Delta^2 are small against their noise (as on the data), so their recovered value can be <= 0 and the correlation undefined ('n/a': share of such replicates). cross error: (recovered - exact cross Delta^2_pq) / sqrt(exact Delta^2_pp Delta^2_qq), i.e. the error of the numerator in correlation units, mean ± se over replicates. corr error: recovered - exact correlation over the defined replicates, mean ± se, and its rms; mean boot se of the recovered correlation.

| pair | target | noise | exact corr | median recovered | n/a | cross error | corr error | rms | mean boot se |
|---|---|---|---|---|---|---|---|---|---|
| bias - log s | i | quadratic | -0.300 | -0.282 | 0.00 | +0.032 ± 0.018 | +0.006 ± 0.027 | 0.144 | 0.117 |
| bias - 1/nu | i | quadratic | +0.116 | +0.176 | 0.37 | -0.025 ± 0.060 | +0.028 ± 0.065 | 0.278 | 0.271 |
| bias - g | i | quadratic | +0.112 | -0.034 | 0.17 | -0.079 ± 0.060 | -0.059 ± 0.066 | 0.331 | 0.272 |
| log s - 1/nu | i | quadratic | +0.209 | +0.169 | 0.37 | -0.043 ± 0.051 | -0.036 ± 0.077 | 0.330 | 0.398 |
| log s - g | i | quadratic | -0.016 | -0.040 | 0.17 | -0.069 ± 0.055 | -0.082 ± 0.080 | 0.400 | 0.292 |
| 1/nu - g | i | quadratic | +0.191 | +0.027 | 0.47 | +0.132 ± 0.272 | +0.150 ± 0.342 | 1.334 | 1.274 |
| bias - log s | ii | quadratic | -0.309 | -0.308 | 0.00 | +0.011 ± 0.013 | -0.001 ± 0.018 | 0.095 | 0.096 |
| bias - 1/nu | ii | quadratic | +0.106 | +0.130 | 0.30 | -0.026 ± 0.047 | +0.052 ± 0.062 | 0.283 | 0.280 |
| bias - g | ii | quadratic | +0.098 | -0.015 | 0.10 | -0.058 ± 0.044 | -0.075 ± 0.049 | 0.259 | 0.222 |
| log s - 1/nu | ii | quadratic | +0.221 | +0.176 | 0.30 | -0.060 ± 0.040 | -0.057 ± 0.060 | 0.276 | 0.373 |
| log s - g | ii | quadratic | -0.001 | +0.021 | 0.10 | -0.058 ± 0.046 | -0.030 ± 0.048 | 0.248 | 0.250 |
| 1/nu - g | ii | quadratic | +0.192 | -0.008 | 0.33 | +0.079 ± 0.194 | +0.011 ± 0.229 | 0.999 | 1.255 |
| bias - log s | i | local | -0.300 | -0.260 | 0.00 | +0.110 ± 0.010 | +0.053 ± 0.013 | 0.089 | 0.085 |
| bias - 1/nu | i | local | +0.116 | +0.075 | 0.27 | -0.063 ± 0.031 | -0.020 ± 0.032 | 0.147 | 0.199 |
| bias - g | i | local | +0.112 | +0.033 | 0.03 | -0.052 ± 0.032 | -0.086 ± 0.061 | 0.334 | 0.194 |
| log s - 1/nu | i | local | +0.209 | +0.154 | 0.27 | -0.098 ± 0.031 | -0.084 ± 0.044 | 0.219 | 0.325 |
| log s - g | i | local | -0.016 | -0.035 | 0.03 | -0.012 ± 0.036 | -0.021 ± 0.057 | 0.302 | 0.257 |
| 1/nu - g | i | local | +0.191 | +0.189 | 0.30 | +0.030 ± 0.138 | +0.125 ± 0.238 | 1.071 | 1.023 |
| bias - log s | ii | local | -0.309 | -0.315 | 0.00 | +0.049 ± 0.009 | +0.014 ± 0.012 | 0.068 | 0.085 |
| bias - 1/nu | ii | local | +0.106 | +0.068 | 0.20 | -0.039 ± 0.036 | -0.002 ± 0.037 | 0.176 | 0.202 |
| bias - g | ii | local | +0.098 | +0.028 | 0.03 | -0.050 ± 0.031 | -0.073 ± 0.037 | 0.209 | 0.187 |
| log s - 1/nu | ii | local | +0.221 | +0.187 | 0.20 | -0.086 ± 0.031 | +0.006 ± 0.081 | 0.388 | 0.297 |
| log s - g | ii | local | -0.001 | -0.015 | 0.03 | -0.031 ± 0.039 | -0.034 ± 0.048 | 0.254 | 0.221 |
| 1/nu - g | ii | local | +0.192 | +0.352 | 0.23 | +0.073 ± 0.136 | +0.062 ± 0.316 | 1.483 | 0.869 |

Run time 26 s.
