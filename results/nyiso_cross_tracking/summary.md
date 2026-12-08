# Correlation between the tracking errors of different error-model parameters (NYISO, same zone)

Daily observations (season-years 2005-2025, 11 zones + NYCA): bias x = daily mean of error / sd(series, calendar month); log s y = log(mean_h (x_h - beta_hat)^2) / 2 (results/nyiso_spread_tracking/daily.parquet); 1/nu and g: one-step SkewT influence means, hours standardised per (series, season-year, 4-h block) (results/nyiso_shape_tracking/daily.parquet). Trackers (whole-day, as the notes recommend): bias curve+ewma 30, log s ewma 60, 1/nu ewma 365, g ewma 365. Lag 2, test years 2008-2025, rolling origin. Targets: (i) the parameter of day t, (ii) of days t..t+29.

Delta_pq = cross MSE - noise cross-covariance of the targets + sum_k w_p(k) gamma_pq(k) + sum_k w_q(k) gamma_qp(k) (the between-zone construction of nyiso_bias_tracking, with p, q different parameters). The four parameters' observations are columns of one matrix, so the noise cross-covariance gamma_pq(d) = Cov(eps_p(s), eps_q(s + d)), d = 0..14 (both signs of the lag, through gamma_qp), is estimated as each study estimates its own: 'quadratic' = lag products of y about the all-years seasonal curve, minus a quadratic in d fitted over d = 15-90 to the symmetrised cross-covariance (bias and spread studies); 'local' = lag products about the centred 61-day mean, deconvolved for the centring (shape study). Primary: quadratic for bias-log s, local for pairs with a shape parameter. Correlation: zones pooled, mean_z Delta_pq / sqrt(mean_z Delta_pp mean_z Delta_qq); NYCA its own ratio. se: half the 16-84% range of the year bootstrap (1000 replicates, seed 20261231), which resamples the 18 test years 2008-2025 with replacement; the noise is re-estimated in each replicate. 'n/a': undefined, a recovered diagonal Delta^2 <= 0.

## Own Delta, against the single-parameter studies (zones pooled, sqrt of mean Delta^2)

| parameter | tracker | noise | (i) | (ii) |
|---|---|---|---|---|
| bias | curve+ewma 30 | quadratic | 0.2141 | 0.2402 |
| bias | curve+ewma 30 | local | 0.1976 | 0.2301 |
| log s | ewma 60 | quadratic | 0.1130 | 0.1230 |
| log s | ewma 60 | local | 0.1118 | 0.1219 |
| 1/nu | ewma 365 | quadratic | 0.0599 | 0.0617 |
| 1/nu | ewma 365 | local | 0.0575 | 0.0621 |
| g | ewma 365 | quadratic | 0.0306 | 0.0273 |
| g | ewma 365 | local | 0.0235 | 0.0239 |

Single-parameter studies: bias curve+ewma 30 0.200 (i) / 0.221 (ii) (quadratic); log s ewma 60 0.111 (i) (quadratic); 1/nu ewma 365 0.0530 (i) / 0.0464 (ii) (local); g ewma 365 0.0289 (ii) (local).

## Same-zone correlation of the tracking errors

Headline, bias - log s (target ii, quadratic noise): zones pooled +0.05 ± 0.08, NYCA -0.38 ± 0.24.

The band's r = -0.46 (results/nyiso_params/summary.md, b - log_s net) is the correlation of the slow month-to-year movements of the two parameters, after the sampling noise of the monthly fits is removed. The trackers follow those slow movements; the tracking errors are what they leave. The band's Delta_b and Delta_s are tracking errors, so their correlation is the one in this table (about 0 for the zones), not -0.46.

Primary noise method per pair in bold. 'noise corr': lag-0 correlation of the two observations' noise (zones pooled, point estimate), i.e. how much the correction removes.

| pair | noise | (i) zones | (i) NYCA | (ii) zones | (ii) NYCA | noise corr |
|---|---|---|---|---|---|---|
| bias - log s | quadratic | **+0.04 ± 0.08** | -0.42 ± 0.32 | **+0.05 ± 0.08** | -0.38 ± 0.24 | +0.027 |
| bias - log s | local | +0.03 ± 0.08 | -0.28 ± 0.11 | +0.06 ± 0.08 | -0.28 ± 0.15 | +0.027 |
| bias - 1/nu | quadratic | -0.15 ± 0.18 | -0.28 ± 0.54 | -0.19 ± 0.13 | -0.33 ± 0.35 | -0.076 |
| bias - 1/nu | local | **-0.21 ± 0.09** | -0.27 ± 0.15 | **-0.20 ± 0.09** | -0.31 ± 0.18 | -0.074 |
| log s - 1/nu | quadratic | -0.69 ± 0.28 | -0.57 ± 0.33 | -0.56 ± 0.17 | -0.44 ± 0.29 | -0.012 |
| log s - 1/nu | local | **-0.42 ± 0.13** | -0.21 ± 0.19 | **-0.46 ± 0.10** | -0.31 ± 0.19 | -0.021 |
| bias - g | quadratic | -0.20 ± 0.12 | -0.84 ± 0.49 | -0.14 ± 0.10 | -0.69 ± 0.38 | +0.358 |
| bias - g | local | **-0.03 ± 0.09** | -0.30 ± 0.20 | **-0.05 ± 0.09** | -0.49 ± 0.25 | +0.345 |
| log s - g | quadratic | -0.21 ± 0.18 | -0.71 ± 0.39 | -0.18 ± 0.14 | -0.57 ± 0.31 | -0.026 |
| log s - g | local | **-0.20 ± 0.14** | -0.46 ± 0.26 | **-0.13 ± 0.10** | -0.43 ± 0.24 | -0.028 |

## Between-zone bias - log s correlation against distance

Zone i bias with zone j log s, both orders averaged, pooled over the zone pairs in each distance tercile (load-centre great-circle km, results/nyiso_distance): mean Delta_b(i),s(j) / sqrt(mean_z Delta_b mean_z Delta_s). Same zone (0 km) from the table above.

| distance (km) | pairs | noise | (i) | (ii) |
|---|---|---|---|---|
| 0 | 11 | quadratic | +0.04 ± 0.08 | +0.05 ± 0.08 |
| 26-192 | 18 | quadratic | +0.02 ± 0.07 | +0.01 ± 0.05 |
| 193-319 | 18 | quadratic | -0.09 ± 0.09 | -0.06 ± 0.07 |
| 334-502 | 19 | quadratic | -0.02 ± 0.08 | -0.01 ± 0.06 |
| 0 | 11 | local | +0.03 ± 0.08 | +0.06 ± 0.08 |
| 26-192 | 18 | local | +0.01 ± 0.04 | +0.02 ± 0.04 |
| 193-319 | 18 | local | -0.04 ± 0.05 | -0.04 ± 0.05 |
| 334-502 | 19 | local | -0.03 ± 0.04 | -0.01 ± 0.04 |

## Synthetic check

30 replicates of synthetic_cross (11 series, season-years 2005-2025; seeds 20261232 + k, bootstrap seeds [20261232, k], 200 replicates resampling the 18 test years): observations = slow truth (AR(1) + seasonal) + AR(2) noise, one block per parameter-like series (bias: noise variance 0.5, slow sd 0.35, log s: noise variance 0.22, slow sd 0.15, 1/nu: noise variance 0.24, slow sd 0.03, g: noise variance 0.049, slow sd 0.02). Slow innovations correlated bias-log s -0.50, bias-1/nu +0.30, bias-g +0.30, log s-1/nu +0.30, log s-g -0.20, 1/nu-g +0.10; noise innovations bias-log s +0.40, bias-1/nu +0.20, bias-g +0.30, log s-1/nu -0.20, log s-g -0.05, 1/nu-g +0.00 between the parameters of a series; noise AR(2) differs by parameter, so the noise cross-covariance is lag-asymmetric. Trackers as on the data. Exact: the same pooled correlation with the errors taken against the truth. The 1/nu- and g-like Delta^2 are small against their noise (as on the data), so their recovered value can be <= 0 and the correlation undefined ('n/a': share of such replicates). cross error: (recovered - exact cross Delta^2_pq) / sqrt(exact Delta^2_pp Delta^2_qq), i.e. the error of the numerator in correlation units, mean ± se over replicates. corr error: recovered - exact correlation over the defined replicates, mean ± se, and its rms; mean boot se of the recovered correlation.

| pair | target | noise | exact corr | median recovered | n/a | cross error | corr error | rms | mean boot se |
|---|---|---|---|---|---|---|---|---|---|
| bias - log s | i | quadratic | -0.288 | -0.263 | 0.00 | +0.027 ± 0.008 | +0.015 ± 0.009 | 0.053 | 0.067 |
| bias - 1/nu | i | quadratic | +0.140 | +0.227 | 0.13 | +0.042 ± 0.035 | +0.080 ± 0.042 | 0.223 | 0.186 |
| bias - g | i | quadratic | +0.117 | +0.094 | 0.17 | -0.011 ± 0.025 | -0.001 ± 0.029 | 0.141 | 0.184 |
| log s - 1/nu | i | quadratic | +0.222 | +0.332 | 0.13 | +0.051 ± 0.034 | +0.083 ± 0.043 | 0.231 | 0.288 |
| log s - g | i | quadratic | -0.003 | -0.083 | 0.17 | -0.009 ± 0.034 | -0.022 ± 0.041 | 0.200 | 0.238 |
| 1/nu - g | i | quadratic | +0.147 | -0.230 | 0.30 | -0.085 ± 0.156 | -0.255 ± 0.183 | 0.855 | 0.820 |
| bias - log s | ii | quadratic | -0.296 | -0.290 | 0.00 | +0.012 ± 0.006 | +0.006 ± 0.007 | 0.040 | 0.058 |
| bias - 1/nu | ii | quadratic | +0.133 | +0.187 | 0.10 | +0.038 ± 0.027 | +0.056 ± 0.029 | 0.160 | 0.142 |
| bias - g | ii | quadratic | +0.106 | +0.086 | 0.10 | -0.008 ± 0.021 | +0.009 ± 0.034 | 0.172 | 0.150 |
| log s - 1/nu | ii | quadratic | +0.235 | +0.315 | 0.10 | +0.031 ± 0.026 | +0.040 ± 0.027 | 0.145 | 0.204 |
| log s - g | ii | quadratic | +0.013 | +0.008 | 0.10 | -0.008 ± 0.026 | +0.011 ± 0.035 | 0.180 | 0.187 |
| 1/nu - g | ii | quadratic | +0.149 | +0.037 | 0.20 | -0.049 ± 0.104 | -0.010 ± 0.145 | 0.694 | 0.601 |
| bias - log s | i | local | -0.288 | -0.232 | 0.00 | +0.111 ± 0.005 | +0.055 ± 0.007 | 0.068 | 0.050 |
| bias - 1/nu | i | local | +0.140 | +0.148 | 0.07 | -0.011 ± 0.019 | +0.016 ± 0.022 | 0.115 | 0.113 |
| bias - g | i | local | +0.117 | +0.094 | 0.00 | -0.040 ± 0.016 | -0.024 ± 0.018 | 0.102 | 0.115 |
| log s - 1/nu | i | local | +0.222 | +0.231 | 0.07 | -0.013 ± 0.019 | +0.035 ± 0.027 | 0.145 | 0.165 |
| log s - g | i | local | -0.003 | +0.028 | 0.00 | +0.016 ± 0.019 | +0.022 ± 0.024 | 0.130 | 0.139 |
| 1/nu - g | i | local | +0.147 | +0.111 | 0.07 | +0.001 ± 0.069 | +0.087 ± 0.094 | 0.497 | 0.410 |
| bias - log s | ii | local | -0.296 | -0.280 | 0.00 | +0.054 ± 0.005 | +0.022 ± 0.006 | 0.041 | 0.053 |
| bias - 1/nu | ii | local | +0.133 | +0.139 | 0.03 | +0.010 ± 0.020 | +0.023 ± 0.021 | 0.115 | 0.108 |
| bias - g | ii | local | +0.106 | +0.103 | 0.00 | -0.020 ± 0.018 | -0.007 ± 0.020 | 0.109 | 0.113 |
| log s - 1/nu | ii | local | +0.235 | +0.259 | 0.03 | -0.006 ± 0.019 | +0.020 ± 0.022 | 0.120 | 0.150 |
| log s - g | ii | local | +0.013 | +0.038 | 0.00 | +0.007 ± 0.020 | +0.019 ± 0.023 | 0.125 | 0.135 |
| 1/nu - g | ii | local | +0.149 | +0.158 | 0.03 | -0.026 ± 0.064 | +0.076 ± 0.088 | 0.472 | 0.356 |

Run time 87 s.
