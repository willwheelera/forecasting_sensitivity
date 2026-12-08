# Correlation between the tracking errors of different error-model parameters (NYISO, same zone)

Daily observations (2015-2025, 11 zones + NYCA): bias x = daily mean of error / sd(series, calendar month); log s y = log(mean_h (x_h - beta_hat)^2) / 2 (results/nyiso_spread_tracking/daily.parquet); 1/nu and g: one-step SkewT influence means, hours standardised per (series, season-year, 4-h block) (results/nyiso_shape_tracking/daily.parquet). Trackers (whole-day, as the notes recommend): bias curve+ewma 30, log s ewma 60, 1/nu ewma 365, g ewma 365. Lag 2, test years 2018-2025, rolling origin. Targets: (i) the parameter of day t, (ii) of days t..t+29.

Delta_pq = cross MSE - noise cross-covariance of the targets + sum_k w_p(k) gamma_pq(k) + sum_k w_q(k) gamma_qp(k) (the between-zone construction of nyiso_bias_tracking, with p, q different parameters). The four parameters' observations are columns of one matrix, so the noise cross-covariance gamma_pq(d) = Cov(eps_p(s), eps_q(s + d)), d = 0..14 (both signs of the lag, through gamma_qp), is estimated as each study estimates its own: 'quadratic' = lag products of y about the all-years seasonal curve, minus a quadratic in d fitted over d = 15-90 to the symmetrised cross-covariance (bias and spread studies); 'local' = lag products about the centred 61-day mean, deconvolved for the centring (shape study). Primary: quadratic for bias-log s, local for pairs with a shape parameter. Correlation: zones pooled, mean_z Delta_pq / sqrt(mean_z Delta_pp mean_z Delta_qq); NYCA its own ratio. se: half the 16-84% range of the year bootstrap (1000 replicates, seed 20261231), which resamples the 8 test years 2018-2025 with replacement; the noise is re-estimated in each replicate. 'n/a': undefined, a recovered diagonal Delta^2 <= 0.

## Own Delta, against the single-parameter studies (zones pooled, sqrt of mean Delta^2)

| parameter | tracker | noise | (i) | (ii) |
|---|---|---|---|---|
| bias | curve+ewma 30 | quadratic | 0.2003 | 0.2211 |
| bias | curve+ewma 30 | local | 0.1865 | 0.2114 |
| log s | ewma 60 | quadratic | 0.1111 | 0.1088 |
| log s | ewma 60 | local | 0.0953 | 0.1000 |
| 1/nu | ewma 365 | quadratic | nan | 0.0319 |
| 1/nu | ewma 365 | local | 0.0530 | 0.0464 |
| g | ewma 365 | quadratic | 0.0406 | 0.0350 |
| g | ewma 365 | local | 0.0355 | 0.0289 |

Single-parameter studies: bias curve+ewma 30 0.200 (i) / 0.221 (ii) (quadratic); log s ewma 60 0.111 (i) (quadratic); 1/nu ewma 365 0.0530 (i) / 0.0464 (ii) (local); g ewma 365 0.0289 (ii) (local).

## Same-zone correlation of the tracking errors

Headline, bias - log s (target ii, quadratic noise): zones pooled -0.05 ± 0.07, NYCA -0.36 ± 0.25.

The band's r = -0.46 (results/nyiso_params/summary.md, b - log_s net) is the correlation of the slow month-to-year movements of the two parameters, after the sampling noise of the monthly fits is removed. The trackers follow those slow movements; the tracking errors are what they leave. The band's Delta_b and Delta_s are tracking errors, so their correlation is the one in this table (about 0 for the zones), not -0.46.

Primary noise method per pair in bold. 'noise corr': lag-0 correlation of the two observations' noise (zones pooled, point estimate), i.e. how much the correction removes.

| pair | noise | (i) zones | (i) NYCA | (ii) zones | (ii) NYCA | noise corr |
|---|---|---|---|---|---|---|
| bias - log s | quadratic | **-0.02 ± 0.11** | -0.38 ± 0.36 | **-0.05 ± 0.07** | -0.36 ± 0.25 | +0.003 |
| bias - log s | local | +0.03 ± 0.06 | -0.10 ± 0.24 | -0.05 ± 0.04 | -0.31 ± 0.19 | -0.000 |
| bias - 1/nu | quadratic | n/a | n/a | +0.31 ± 0.31 | n/a | -0.097 |
| bias - 1/nu | local | **+0.17 ± 0.17** | +0.38 ± 0.23 | **+0.04 ± 0.12** | -0.52 ± 0.21 | -0.090 |
| log s - 1/nu | quadratic | n/a | n/a | -0.57 ± 0.27 | n/a | -0.052 |
| log s - 1/nu | local | **-0.10 ± 0.12** | +0.28 ± 0.17 | **-0.34 ± 0.11** | -0.67 ± 0.69 | -0.060 |
| bias - g | quadratic | +0.09 ± 0.10 | +0.11 ± 0.12 | +0.13 ± 0.11 | +0.19 ± 0.15 | +0.321 |
| bias - g | local | **+0.28 ± 0.12** | +0.49 ± 0.17 | **+0.18 ± 0.11** | +0.29 ± 0.18 | +0.311 |
| log s - g | quadratic | -0.11 ± 0.20 | -0.39 ± 0.30 | -0.06 ± 0.16 | -0.21 ± 0.29 | -0.041 |
| log s - g | local | **+0.17 ± 0.14** | +0.31 ± 0.26 | **+0.04 ± 0.12** | +0.07 ± 0.25 | -0.051 |

## Between-zone bias - log s correlation against distance

Zone i bias with zone j log s, both orders averaged, pooled over the zone pairs in each distance tercile (load-centre great-circle km, results/nyiso_distance): mean Delta_b(i),s(j) / sqrt(mean_z Delta_b mean_z Delta_s). Same zone (0 km) from the table above.

| distance (km) | pairs | noise | (i) | (ii) |
|---|---|---|---|---|
| 0 | 11 | quadratic | -0.02 ± 0.11 | -0.05 ± 0.07 |
| 26-192 | 18 | quadratic | +0.08 ± 0.15 | +0.06 ± 0.11 |
| 193-319 | 18 | quadratic | -0.03 ± 0.14 | -0.03 ± 0.10 |
| 334-502 | 19 | quadratic | +0.07 ± 0.12 | +0.05 ± 0.10 |
| 0 | 11 | local | +0.03 ± 0.06 | -0.05 ± 0.04 |
| 26-192 | 18 | local | +0.13 ± 0.09 | +0.05 ± 0.07 |
| 193-319 | 18 | local | +0.05 ± 0.07 | -0.01 ± 0.07 |
| 334-502 | 19 | local | +0.02 ± 0.05 | +0.02 ± 0.07 |

## Synthetic check

30 replicates of synthetic_cross (11 series, 2015-2025; seeds 20261232 + k, bootstrap seeds [20261232, k], 200 replicates resampling the 8 test years): observations = slow truth (AR(1) + seasonal) + AR(2) noise, one block per parameter-like series (bias: noise variance 0.5, slow sd 0.35, log s: noise variance 0.22, slow sd 0.15, 1/nu: noise variance 0.24, slow sd 0.03, g: noise variance 0.049, slow sd 0.02). Slow innovations correlated bias-log s -0.50, bias-1/nu +0.30, bias-g +0.30, log s-1/nu +0.30, log s-g -0.20, 1/nu-g +0.10; noise innovations bias-log s +0.40, bias-1/nu +0.20, bias-g +0.30, log s-1/nu -0.20, log s-g -0.05, 1/nu-g +0.00 between the parameters of a series; noise AR(2) differs by parameter, so the noise cross-covariance is lag-asymmetric. Trackers as on the data. Exact: the same pooled correlation with the errors taken against the truth. The 1/nu- and g-like Delta^2 are small against their noise (as on the data), so their recovered value can be <= 0 and the correlation undefined ('n/a': share of such replicates). cross error: (recovered - exact cross Delta^2_pq) / sqrt(exact Delta^2_pp Delta^2_qq), i.e. the error of the numerator in correlation units, mean ± se over replicates. corr error: recovered - exact correlation over the defined replicates, mean ± se, and its rms; mean boot se of the recovered correlation.

| pair | target | noise | exact corr | median recovered | n/a | cross error | corr error | rms | mean boot se |
|---|---|---|---|---|---|---|---|---|---|
| bias - log s | i | quadratic | -0.287 | -0.290 | 0.00 | +0.006 ± 0.014 | -0.017 ± 0.018 | 0.096 | 0.104 |
| bias - 1/nu | i | quadratic | +0.113 | +0.109 | 0.20 | -0.017 ± 0.044 | +0.002 ± 0.064 | 0.306 | 0.280 |
| bias - g | i | quadratic | +0.105 | +0.138 | 0.33 | +0.002 ± 0.047 | -0.064 ± 0.109 | 0.481 | 0.226 |
| log s - 1/nu | i | quadratic | +0.219 | +0.148 | 0.20 | -0.048 ± 0.046 | -0.067 ± 0.053 | 0.263 | 0.316 |
| log s - g | i | quadratic | +0.013 | +0.076 | 0.33 | +0.072 ± 0.061 | +0.089 ± 0.184 | 0.808 | 0.301 |
| 1/nu - g | i | quadratic | +0.162 | +0.213 | 0.33 | -0.200 ± 0.217 | +0.274 ± 0.283 | 1.262 | 1.067 |
| bias - log s | ii | quadratic | -0.292 | -0.299 | 0.00 | -0.006 ± 0.011 | -0.020 ± 0.013 | 0.074 | 0.086 |
| bias - 1/nu | ii | quadratic | +0.107 | +0.087 | 0.03 | -0.010 ± 0.035 | -0.028 ± 0.040 | 0.213 | 0.219 |
| bias - g | ii | quadratic | +0.092 | +0.078 | 0.03 | -0.004 ± 0.038 | -0.033 ± 0.049 | 0.259 | 0.192 |
| log s - 1/nu | ii | quadratic | +0.233 | +0.225 | 0.03 | -0.038 ± 0.033 | +0.001 ± 0.049 | 0.258 | 0.268 |
| log s - g | ii | quadratic | +0.032 | +0.084 | 0.03 | +0.051 ± 0.043 | +0.072 ± 0.087 | 0.466 | 0.247 |
| 1/nu - g | ii | quadratic | +0.163 | +0.143 | 0.07 | -0.141 ± 0.147 | +0.191 ± 0.405 | 2.111 | 0.851 |
| bias - log s | i | local | -0.287 | -0.242 | 0.00 | +0.105 ± 0.008 | +0.047 ± 0.011 | 0.074 | 0.072 |
| bias - 1/nu | i | local | +0.113 | +0.061 | 0.03 | -0.048 ± 0.025 | -0.039 ± 0.031 | 0.169 | 0.170 |
| bias - g | i | local | +0.105 | +0.058 | 0.03 | -0.040 ± 0.030 | -0.063 ± 0.032 | 0.181 | 0.152 |
| log s - 1/nu | i | local | +0.219 | +0.177 | 0.03 | -0.063 ± 0.025 | +0.002 ± 0.040 | 0.213 | 0.218 |
| log s - g | i | local | +0.013 | +0.062 | 0.03 | +0.054 ± 0.030 | +0.075 ± 0.042 | 0.234 | 0.207 |
| 1/nu - g | i | local | +0.162 | -0.062 | 0.07 | -0.086 ± 0.097 | -0.012 ± 0.140 | 0.729 | 0.573 |
| bias - log s | ii | local | -0.292 | -0.282 | 0.00 | +0.042 ± 0.009 | +0.006 ± 0.010 | 0.056 | 0.076 |
| bias - 1/nu | ii | local | +0.107 | +0.086 | 0.03 | -0.024 ± 0.027 | -0.023 ± 0.028 | 0.150 | 0.175 |
| bias - g | ii | local | +0.092 | +0.036 | 0.00 | -0.024 ± 0.030 | -0.035 ± 0.032 | 0.174 | 0.156 |
| log s - 1/nu | ii | local | +0.233 | +0.239 | 0.03 | -0.041 ± 0.026 | -0.005 ± 0.036 | 0.189 | 0.214 |
| log s - g | ii | local | +0.032 | +0.074 | 0.00 | +0.047 ± 0.027 | +0.055 ± 0.034 | 0.190 | 0.189 |
| 1/nu - g | ii | local | +0.163 | +0.121 | 0.03 | -0.103 ± 0.089 | -0.053 ± 0.127 | 0.673 | 0.480 |

Run time 68 s.
