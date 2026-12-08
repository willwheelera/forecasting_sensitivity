# ercot load-forecast error parameters, season-years 2017/18 to 2025/26 (8 zones)

Data: ercot errors (day-ahead forecast vs actual, MW, hourly; 3268 days, 78,432 hours, 627,456 zone-hours, 2017-09-01 to 2026-08-31; season-year = Sep-Aug). Seeds: acf_se 20261137, skew-t day bootstrap 20261113, trend bootstrap 20261147. Settings: acf_se 200 bootstrap resamples, skew-t 100 1-day refits per zone-year (with --reuse, the values the saved estimates were made with).

## Coverage (days with forecast and actual, per zone) and error sd (% of zone mean load)

| season-year | days min-max | sd mean over zones | sd min | sd max |
|---|---|---|---|---|
| 2017 | 363-363 | 6.94 | 4.28 | 11.00 |
| 2018 | 363-363 | 6.25 | 3.79 | 9.35 |
| 2019 | 364-364 | 5.78 | 4.16 | 8.68 |
| 2020 | 363-363 | 7.28 | 4.56 | 17.68 |
| 2021 | 363-363 | 7.51 | 4.45 | 14.99 |
| 2022 | 362-362 | 7.82 | 5.45 | 14.26 |
| 2023 | 364-364 | 6.91 | 4.98 | 9.26 |
| 2024 | 363-363 | 6.36 | 4.73 | 9.43 |
| 2025 | 363-363 | 6.43 | 4.10 | 10.26 |

## Per-year parameters (mean over zones, or pairs for rho, of the cell estimates; se = rms cell se / sqrt(cells), a lower bound because zones are correlated)

| season-year | b | log_s | rho | inv_nu | inv_nu_k | g | inv_nu_jf |
|---|---|---|---|---|---|---|---|
| 2017 | -0.434 ± 0.033 | -2.780 ± 0.021 | 0.151 ± 0.008 | 0.182 ± 0.011 | 0.145 ± 0.006 | -0.021 ± 0.008 | 0.164 ± 0.015 |
| 2018 | -0.577 ± 0.033 | -2.844 ± 0.021 | 0.219 ± 0.008 | 0.186 ± 0.011 | 0.140 ± 0.007 | -0.014 ± 0.009 | 0.179 ± 0.017 |
| 2019 | -0.551 ± 0.029 | -2.958 ± 0.019 | 0.190 ± 0.008 | 0.156 ± 0.011 | 0.121 ± 0.007 | -0.019 ± 0.008 | 0.136 ± 0.015 |
| 2020 | -0.354 ± 0.033 | -2.811 ± 0.023 | 0.164 ± 0.009 | 0.176 ± 0.013 | 0.130 ± 0.007 | -0.034 ± 0.008 | 0.149 ± 0.016 |
| 2021 | -0.277 ± 0.031 | -2.742 ± 0.023 | 0.160 ± 0.008 | 0.180 ± 0.012 | 0.130 ± 0.007 | -0.031 ± 0.010 | 0.170 ± 0.017 |
| 2022 | -0.425 ± 0.032 | -2.691 ± 0.032 | 0.145 ± 0.008 | 0.184 ± 0.012 | 0.143 ± 0.008 | -0.038 ± 0.010 | 0.176 ± 0.018 |
| 2023 | -0.415 ± 0.027 | -2.761 ± 0.026 | 0.166 ± 0.009 | 0.199 ± 0.010 | 0.144 ± 0.006 | -0.032 ± 0.010 | 0.187 ± 0.017 |
| 2024 | -0.347 ± 0.026 | -2.836 ± 0.023 | 0.159 ± 0.008 | 0.197 ± 0.011 | 0.149 ± 0.007 | -0.028 ± 0.009 | 0.180 ± 0.018 |
| 2025 | -0.189 ± 0.028 | -2.861 ± 0.022 | 0.147 ± 0.008 | 0.176 ± 0.012 | 0.134 ± 0.007 | -0.040 ± 0.009 | 0.158 ± 0.017 |

## Trend models

Per parameter: cells (zone or pair x season; zone for g and 1/nu_jf) with unit x period fixed effects plus a year term. excess sd = sqrt(RSS/(N-p) - mean se^2): the scatter of cells around the model that sampling noise does not explain (parameter units). const = fixed effects only. polyk = polynomial of degree k in year. step = linear year plus a step at the best break year (chosen by smallest RSS from 2019-2023, so it has an extra free parameter that the polynomials do not). cell se = rms se of one cell. ± = cluster bootstrap over the 9 season-years (500 resamples, seed 20261147, best step re-chosen in each resample).

Excess sd, parameter units (± bootstrap se):

| parameter | cell se | const | poly2 | poly4 | best step (year) | step - poly2 | step 2020 |
|---|---|---|---|---|---|---|---|
| b | 0.169 | 0.496 ± 0.047 | 0.490 ± 0.045 | 0.487 ± 0.045 | 0.488 ± 0.045 (2022) | -0.002 ± 0.003 | 0.489 ± 0.045 |
| log_s | 0.133 | 0.138 ± 0.019 | 0.135 ± 0.022 | 0.121 ± 0.018 | 0.121 ± 0.018 (2020) | -0.014 ± 0.010 | 0.121 ± 0.018 |
| rho | 0.085 | 0.068 ± 0.008 | 0.067 ± 0.010 | 0.065 ± 0.009 | 0.067 ± 0.010 (2021) | -0.000 ± 0.001 | 0.067 ± 0.010 |
| inv_nu | 0.064 | 0.036 ± 0.011 | 0.036 ± 0.011 | 0.035 ± 0.011 | 0.035 ± 0.011 (2019) | -0.001 ± 0.001 | 0.036 ± 0.011 |
| inv_nu_k | 0.038 | 0.032 ± 0.004 | 0.032 ± 0.004 | 0.032 ± 0.004 | 0.032 ± 0.004 (2022) | -0.000 ± 0.000 | 0.033 ± 0.004 |
| g | 0.025 | 0.003 ± 0.003 | 0.000 ± 0.003 | 0.000 ± 0.003 | 0.000 ± 0.002 (2019) | +0.000 ± 0.001 | 0.000 ± 0.002 |
| inv_nu_jf | 0.048 | 0.014 ± 0.009 | 0.016 ± 0.009 | 0.014 ± 0.008 | 0.013 ± 0.008 (2021) | -0.003 ± 0.003 | 0.016 ± 0.009 |

Likelihood comparison: AIC = -2 log L + 2 x (year parameters), difference from poly2 (negative = better than poly2). Gaussian cells with variance se^2 + tau^2, known cell se, tau common within a parameter; step counts 2 year parameters plus the break year.

| parameter | const | poly1 | poly3 | poly4 | poly6 | best step |
|---|---|---|---|---|---|---|
| b | +2.6 | -1.6 | +1.8 | -1.8 | +0.3 | -0.7 |
| log_s | -2.1 | +0.4 | -15.0 | -25.4 | -26.3 | -28.6 |
| rho | +6.7 | -1.0 | -8.9 | -23.0 | -21.9 | -2.4 |
| inv_nu | -2.2 | -2.0 | -3.1 | -0.8 | +1.8 | -0.5 |
| inv_nu_k | -1.3 | +0.7 | -4.6 | -2.1 | +0.9 | +0.6 |
| g | -2.2 | -1.7 | +2.1 | +3.2 | +7.9 | +1.9 |
| inv_nu_jf | -3.8 | -1.9 | -0.2 | +0.6 | +3.4 | +1.7 |

## Year-to-year variation (params.variation: tau between years, dsd one-year change, net of noise)

Season cells, block all, rms over zones (pairs). dsd < sqrt(2) tau means slow drift, dsd ~ sqrt(2) tau means independent years.

| parameter | years | tau | dsd | se | tau 2017-2025 | dsd 2017-2025 |
|---|---|---|---|---|---|---|
| b | 2017/18 to 2025/26 | 0.497 | 0.459 | 0.169 | 0.497 | 0.459 |
| log_s | 2017/18 to 2025/26 | 0.140 | 0.167 | 0.133 | 0.140 | 0.167 |
| rho | 2017/18 to 2025/26 | 0.074 | 0.093 | 0.086 | 0.074 | 0.093 |
| inv_nu | 2017/18 to 2025/26 | 0.047 | 0.065 | 0.064 | 0.047 | 0.065 |
| inv_nu_k | 2017/18 to 2025/26 | 0.036 | 0.046 | 0.038 | 0.036 | 0.046 |

## Year-to-year change of the skew-t shape (experiments/skew_years.py)

Jones-Faddy skew-t (mu, sigma, nu, g) fitted by maximum likelihood to each zone's standardised errors (as in the family section above), whole day, per season-year (Sep-Aug) and per season x season-year. g = 1/nu_R - 1/nu_L (g > 0: heavier tail on the actual-above-forecast side). se: 1-day bootstrap with refits (200 per cell, whole days resampled, seeds [20261113, cell, zone]) times sqrt(f(n)/(1 - f(n)/n)) from the day-to-day ACF of the daily influence sums (sandwich influence; pooled over zones and season cells, centring-corrected, Sokal window, as nyiso_params). The sandwich se alone is not used: in cells at the boundary 1/nu_L or 1/nu_R -> 0 it collapses to ~0.
tau_int of the daily influence: g 1.55 (M = 8 days), 1/nu 1.43 (M = 8 days).
Cells with nan sandwich influence, left out of the pooled ACF (bootstrap se only): season: 19 at the gap edge 2/nu - |g| < 0.0001, 0 at the variance edge 1/2 - 1/nu - |g|/2 < 0.0001 (of 288); year: 2 at the gap edge 2/nu - |g| < 0.0001, 0 at the variance edge 1/2 - 1/nu - |g|/2 < 0.0001 (of 72).

**g per zone and season-year** (± ACF-aware se; key = year of the March)

| zone | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 | mean | rms se |
|---|---|---|---|---|---|---|---|---|---|---|---|
| COAST | -0.034 ± 0.015 | -0.026 ± 0.015 | -0.067 ± 0.018 | -0.036 ± 0.016 | -0.037 ± 0.022 | -0.024 ± 0.017 | -0.055 ± 0.029 | -0.016 ± 0.021 | -0.039 ± 0.023 | -0.037 | 0.020 |
| EAST | -0.003 ± 0.016 | -0.047 ± 0.022 | -0.040 ± 0.017 | -0.033 ± 0.017 | -0.060 ± 0.027 | -0.083 ± 0.039 | -0.068 ± 0.028 | -0.015 ± 0.020 | -0.035 ± 0.014 | -0.043 | 0.023 |
| FWEST | +0.013 ± 0.015 | +0.045 ± 0.021 | +0.033 ± 0.016 | -0.039 ± 0.025 | +0.008 ± 0.011 | +0.001 ± 0.017 | +0.055 ± 0.021 | -0.041 ± 0.022 | -0.034 ± 0.023 | +0.005 | 0.020 |
| NCENT | -0.043 ± 0.022 | -0.014 ± 0.024 | -0.007 ± 0.020 | -0.032 ± 0.016 | -0.031 ± 0.021 | -0.021 ± 0.016 | -0.044 ± 0.019 | -0.004 ± 0.018 | -0.052 ± 0.019 | -0.028 | 0.020 |
| NORTH | -0.029 ± 0.018 | -0.048 ± 0.024 | -0.008 ± 0.014 | -0.037 ± 0.020 | -0.032 ± 0.035 | -0.100 ± 0.029 | -0.006 ± 0.008 | -0.042 ± 0.019 | -0.099 ± 0.022 | -0.045 | 0.022 |
| SCENT | -0.075 ± 0.025 | -0.022 ± 0.020 | -0.008 ± 0.020 | -0.033 ± 0.021 | -0.052 ± 0.021 | -0.021 ± 0.015 | -0.015 ± 0.023 | -0.017 ± 0.017 | -0.029 ± 0.023 | -0.030 | 0.021 |
| SOUTH | -0.028 ± 0.015 | +0.002 ± 0.024 | -0.051 ± 0.019 | -0.053 ± 0.020 | -0.033 ± 0.017 | -0.052 ± 0.020 | -0.095 ± 0.022 | -0.058 ± 0.019 | -0.031 ± 0.015 | -0.044 | 0.019 |
| WEST | +0.034 ± 0.018 | -0.004 ± 0.007 | -0.008 ± 0.013 | -0.007 ± 0.008 | -0.013 ± 0.013 | -0.003 ± 0.011 | -0.032 ± 0.015 | -0.029 ± 0.021 | -0.001 ± 0.008 | -0.007 | 0.014 |

**sd of the one-year change sigma_D** (same zone and period, consecutive years, net of sampling noise). se: 1000 resamples of year pairs and zones (seed 20261113). 'not separable': sigma_D^2 < 2 se; bound = one-sided 95%. Skewness step: half the change in skewness over g_bar ± sigma_D (or the bound) at the zone's all-years nu (pooled / median rows: median nu and g_bar).

| period | parameter | pooled sigma_D ± se | median zone | sigma_yr | se of one cell | skewness step |
|---|---|---|---|---|---|---|
| year | g | not separable: ≤ 0.0320 (estimate 0.0196 ± 0.0105) | 0.0030 | 0.0156 | 0.0200 | 0.550 |
| year | 1/ν | not separable: ≤ 0.0605 (estimate 0.0412 ± 0.0158) | 0.0428 | 0.0342 | 0.0363 |  |
| season | g | not separable: ≤ 0.0565 (estimate 0.0358 ± 0.0170) | 0.0217 | 0.0282 | 0.0401 | 0.997 |
| season | 1/ν | not separable: ≤ 0.0805 (estimate 0.0548 ± 0.0216) | 0.0462 | 0.0458 | 0.0657 |  |

**Per zone, season-year, g**: sigma_D ± se (year pairs) or the 95% bound, and the skewness step.

| zone | sigma_D(g) | sigma_yr | skewness step |
|---|---|---|---|
| COAST | ≤ 0.0156 | 0.0000 | 0.280 |
| EAST | ≤ 0.0195 | 0.0097 | 0.367 |
| FWEST | ≤ 0.0598 | 0.0306 | 0.849 |
| NCENT | ≤ 0.0206 | 0.0000 | 0.399 |
| NORTH | ≤ 0.0560 | 0.0256 | 0.981 |
| SCENT | ≤ 0.0162 | 0.0021 | 0.367 |
| SOUTH | ≤ 0.0263 | 0.0182 | 0.440 |
| WEST | ≤ 0.0185 | 0.0134 | 0.234 |

