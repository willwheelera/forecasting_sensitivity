# Spread tracking by 4-hour block and single hour (sibling of nyiso_spread_tracking)

Observations: block y = log(mean over the block's hours of z^2)/2, hour y = log(z^2)/2 (z floored at 0.001 sd; 0.096% of hours), z = error / (block or hour month sd) minus the tracked bias of the same resolution (block: block curve + block ewma 30; hour: hour curve + kernel ewma 30, bandwidth 1 h). Target (i), day t. Lag 2, test years 2008-2025, noise correction per target, year bootstrap (1000 replicates, seed 20261241; same draws for all targets) plus a row without season-year 2020. Offsets of the calibrated estimators fitted on the second season-year to the year before the test year. Delta_s in log s (relative error of the sd); see the docstring for the estimators.

## Noise of the observations (zones, pooled over targets)

| observation | noise variance | slow variance (lag 0) | noise / slow | excess kurtosis | skewness |
|---|---|---|---|---|---|
| day | 0.228 | 0.0213 | 11 | 0.19 | 0.14 |
| block | 0.545 | 0.0295 | 19 | 0.14 | -0.32 |
| hour | 1.291 | 0.0282 | 46 | 2.73 | -1.27 |

Gaussian reference for one hour: noise variance pi^2/8 = 1.234, skewness -1.5, excess kurtosis 4 (log chi^2_1 / 2).

## Block targets: Delta_s pooled over the 6 blocks

Delta_s ± se; paired Delta^2 difference against the whole-day tracker (day ewma60) ± se; without 2020; rbar (between-zone correlation of the tracking errors) ± se.

| estimator | zones | total | Delta^2 - day, zones | Delta^2 - day, total | zones / total without 2020 | rbar |
|---|---|---|---|---|---|---|
| block ewma 60 | 0.157 ± 0.011 | 0.137 ± 0.025 | -0.0075 ± 0.0026 | -0.0046 ± 0.0019 | 0.155 / 0.127 | 0.078 ± 0.111 |
| block ewma 90 | 0.159 ± 0.013 | 0.136 ± 0.029 | -0.0069 ± 0.0024 | -0.0048 ± 0.0014 | 0.157 / 0.126 | 0.070 ± 0.121 |
| block ewma 180 | 0.163 ± 0.014 | 0.136 ± 0.033 | -0.0055 ± 0.0024 | -0.0049 ± 0.0016 | 0.162 / 0.126 | 0.068 ± 0.126 |
| block ewma 30 | 0.159 ± 0.008 | 0.145 ± 0.016 | -0.0068 ± 0.0033 | -0.0024 ± 0.0039 | 0.158 / 0.137 | 0.114 ± 0.077 |
| day ewma60 | 0.179 ± 0.014 | 0.153 ± 0.027 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | 0.178 / 0.144 | 0.220 ± 0.106 |
| block var-ewma 60 | 0.189 ± 0.007 | 0.177 ± 0.021 | +0.0035 ± 0.0038 | +0.0079 ± 0.0044 | 0.187 / 0.169 | 0.140 ± 0.078 |
| block var-ewma 180 | 0.193 ± 0.010 | 0.173 ± 0.028 | +0.0049 ± 0.0040 | +0.0065 ± 0.0057 | 0.192 / 0.165 | 0.119 ± 0.087 |
| block var-ewma 90 | 0.190 ± 0.008 | 0.176 ± 0.023 | +0.0040 ± 0.0038 | +0.0077 ± 0.0047 | 0.189 / 0.169 | 0.126 ± 0.084 |
| block var-ewma 30 | 0.191 ± 0.007 | 0.181 ± 0.018 | +0.0045 ± 0.0045 | +0.0095 ± 0.0057 | 0.189 / 0.175 | 0.180 ± 0.060 |

**Best: block ewma 60.** Range over the 6 blocks (zones pooled / total), and the target with the largest gain over the whole-day tracker:

| estimator | min | max |
|---|---|---|
| block ewma 60 | 0.138 (4) / 0.062 (4) | 0.173 (0) / 0.159 (0) |
| day ewma60 | 0.137 (4) / 0.000 (4) | 0.204 (0) / 0.190 (2) |

(target index in brackets: block 0 = hours 0-3; hour = local hour beginning.) Largest gain of block ewma 60 over the whole-day tracker: target 1 (+0.031 in Delta, zones).

## Hour targets: Delta_s pooled over the 24 hours

Delta_s ± se; paired Delta^2 difference against the whole-day tracker (day ewma60) ± se; without 2020; rbar (between-zone correlation of the tracking errors) ± se.

| estimator | zones | total | Delta^2 - day, zones | Delta^2 - day, total | zones / total without 2020 | rbar |
|---|---|---|---|---|---|---|
| kernel ewma 90 | 0.180 ± 0.015 | 0.150 ± 0.037 | -0.0015 ± 0.0019 | -0.0001 ± 0.0014 | 0.178 / 0.142 | 0.040 ± 0.121 |
| hour ewma 180 | 0.182 ± 0.017 | 0.148 ± 0.043 | -0.0007 ± 0.0019 | -0.0008 ± 0.0022 | 0.181 / 0.140 | 0.030 ± 0.134 |
| kernel ewma 180 | 0.184 ± 0.016 | 0.148 ± 0.042 | -0.0001 ± 0.0020 | -0.0008 ± 0.0021 | 0.183 / 0.140 | 0.038 ± 0.129 |
| kernel ewma 60 | 0.179 ± 0.013 | 0.154 ± 0.032 | -0.0018 ± 0.0021 | +0.0010 ± 0.0016 | 0.178 / 0.146 | 0.051 ± 0.109 |
| day ewma60 | 0.184 ± 0.017 | 0.151 ± 0.037 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | 0.183 / 0.141 | 0.092 ± 0.119 |
| block ewma 60 | 0.179 ± 0.014 | 0.157 ± 0.034 | -0.0018 ± 0.0019 | +0.0018 ± 0.0012 | 0.177 / 0.148 | 0.074 ± 0.110 |
| hour ewma 90 | 0.182 ± 0.015 | 0.154 ± 0.036 | -0.0006 ± 0.0018 | +0.0011 ± 0.0014 | 0.181 / 0.146 | 0.035 ± 0.118 |
| block ewma 90 | 0.182 ± 0.015 | 0.156 ± 0.038 | -0.0009 ± 0.0017 | +0.0016 ± 0.0012 | 0.180 / 0.146 | 0.063 ± 0.118 |
| block ewma 180 | 0.187 ± 0.017 | 0.155 ± 0.041 | +0.0009 ± 0.0018 | +0.0013 ± 0.0018 | 0.185 / 0.146 | 0.057 ± 0.121 |
| block ewma 30 | 0.181 ± 0.011 | 0.164 ± 0.024 | -0.0012 ± 0.0027 | +0.0043 ± 0.0031 | 0.179 / 0.158 | 0.114 ± 0.083 |
| hour ewma 60 | 0.185 ± 0.013 | 0.161 ± 0.029 | +0.0002 ± 0.0021 | +0.0031 ± 0.0016 | 0.183 / 0.154 | 0.046 ± 0.103 |
| kernel ewma 30 | 0.186 ± 0.009 | 0.170 ± 0.019 | +0.0006 ± 0.0032 | +0.0060 ± 0.0040 | 0.185 / 0.164 | 0.092 ± 0.071 |
| kernel var-ewma 60 | 0.194 ± 0.010 | 0.168 ± 0.030 | +0.0036 ± 0.0031 | +0.0055 ± 0.0034 | 0.192 / 0.160 | 0.076 ± 0.097 |
| kernel var-ewma 90 | 0.196 ± 0.011 | 0.169 ± 0.034 | +0.0044 ± 0.0031 | +0.0057 ± 0.0043 | 0.194 / 0.161 | 0.064 ± 0.101 |
| kernel var-ewma 30 | 0.195 ± 0.008 | 0.172 ± 0.023 | +0.0042 ± 0.0041 | +0.0067 ± 0.0045 | 0.194 / 0.165 | 0.122 ± 0.073 |
| kernel var-ewma 180 | 0.199 ± 0.012 | 0.167 ± 0.040 | +0.0058 ± 0.0033 | +0.0052 ± 0.0056 | 0.199 / 0.160 | 0.062 ± 0.106 |
| hour var-ewma 60 | 0.198 ± 0.010 | 0.176 ± 0.029 | +0.0054 ± 0.0034 | +0.0082 ± 0.0042 | 0.197 / 0.169 | 0.077 ± 0.091 |
| hour var-ewma 90 | 0.200 ± 0.010 | 0.177 ± 0.033 | +0.0060 ± 0.0034 | +0.0085 ± 0.0052 | 0.199 / 0.170 | 0.066 ± 0.097 |
| hour var-ewma 180 | 0.203 ± 0.012 | 0.174 ± 0.039 | +0.0071 ± 0.0037 | +0.0077 ± 0.0068 | 0.202 / 0.168 | 0.065 ± 0.101 |
| hour var-ewma 30 | 0.201 ± 0.008 | 0.180 ± 0.021 | +0.0066 ± 0.0044 | +0.0096 ± 0.0051 | 0.200 / 0.174 | 0.120 ± 0.068 |
| hour ewma 30 | 0.199 ± 0.008 | 0.183 ± 0.017 | +0.0055 ± 0.0032 | +0.0107 ± 0.0042 | 0.197 / 0.178 | 0.082 ± 0.062 |

**Best: kernel ewma 90.** Range over the 24 hours (zones pooled / total), and the target with the largest gain over the whole-day tracker:

| estimator | min | max |
|---|---|---|
| kernel ewma 90 | 0.148 (18) / 0.000 (7) | 0.212 (0) / 0.254 (6) |
| day ewma60 | 0.137 (16) / 0.000 (7) | 0.228 (0) / 0.257 (6) |

(target index in brackets: block 0 = hours 0-3; hour = local hour beginning.) Largest gain of kernel ewma 90 over the whole-day tracker: target 0 (+0.015 in Delta, zones).

## Synthetic check (known hour-dependent spread)

nyiso_spread_hour.synthetic, 10 realisations (seeds 20261242..20261251), 50 bootstrap replicates each: 3 series (pooled over the first 2), zero bias, x = s_h(t) u, log s_h = 0.1 cos(2 pi h/24) + 0.05 sin(2 pi h/24) cos(season) + common slow (AR(1), 60 days, sd 0.15) + block- and hour-specific slow departures (sd 0.06 each); u the unit shape of nyiso_spread_tracking (daily common part, hourly AR(1) 0.9). Observations centred on the true bias 0. Truth: hour log s_h + E log(u^2)/2; block log of the rms s over its hours + the Jensen offset of the unit shape (from a 20000-day simulation). Recovered - exact ± se over realisations.

| resolution | estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of recovered Delta | mean boot se |
|---|---|---|---|---|---|---|---|
| block | day ewma60 | 0.144 | 0.135 | -0.0027 ± 0.0009 | -3.0 | 0.010 | 0.009 |
| block | block ewma 30 | 0.136 | 0.129 | -0.0019 ± 0.0006 | -3.0 | 0.007 | 0.007 |
| block | block var-ewma 30 | 0.137 | 0.130 | -0.0018 ± 0.0007 | -2.8 | 0.007 | 0.007 |
| block | block ewma 60 | 0.142 | 0.133 | -0.0024 ± 0.0008 | -2.9 | 0.009 | 0.009 |
| block | block var-ewma 60 | 0.144 | 0.135 | -0.0024 ± 0.0009 | -2.8 | 0.009 | 0.009 |
| block | block ewma 90 | 0.147 | 0.138 | -0.0026 ± 0.0009 | -2.9 | 0.010 | 0.009 |
| block | block var-ewma 90 | 0.150 | 0.141 | -0.0026 ± 0.0009 | -2.9 | 0.009 | 0.010 |
| block | block ewma 180 | 0.156 | 0.146 | -0.0029 ± 0.0010 | -3.0 | 0.011 | 0.010 |
| block | block var-ewma 180 | 0.159 | 0.149 | -0.0029 ± 0.0010 | -2.9 | 0.011 | 0.010 |
| hour | day ewma60 | 0.154 | 0.144 | -0.0031 ± 0.0012 | -2.5 | 0.012 | 0.012 |
| hour | block ewma 30 | 0.147 | 0.139 | -0.0024 ± 0.0009 | -2.6 | 0.009 | 0.010 |
| hour | hour ewma 30 | 0.169 | 0.162 | -0.0023 ± 0.0007 | -3.1 | 0.007 | 0.007 |
| hour | hour var-ewma 30 | 0.145 | 0.137 | -0.0021 ± 0.0008 | -2.6 | 0.008 | 0.009 |
| hour | kernel ewma 30 | 0.160 | 0.152 | -0.0023 ± 0.0008 | -3.0 | 0.008 | 0.008 |
| hour | kernel var-ewma 30 | 0.146 | 0.139 | -0.0021 ± 0.0008 | -2.5 | 0.008 | 0.010 |
| hour | block ewma 60 | 0.153 | 0.143 | -0.0029 ± 0.0012 | -2.5 | 0.011 | 0.012 |
| hour | hour ewma 60 | 0.162 | 0.153 | -0.0029 ± 0.0011 | -2.7 | 0.010 | 0.010 |
| hour | hour var-ewma 60 | 0.152 | 0.142 | -0.0028 ± 0.0011 | -2.5 | 0.011 | 0.012 |
| hour | kernel ewma 60 | 0.159 | 0.149 | -0.0029 ± 0.0011 | -2.7 | 0.010 | 0.011 |
| hour | kernel var-ewma 60 | 0.153 | 0.144 | -0.0028 ± 0.0011 | -2.4 | 0.011 | 0.011 |
| hour | block ewma 90 | 0.159 | 0.148 | -0.0032 ± 0.0013 | -2.5 | 0.012 | 0.012 |
| hour | hour ewma 90 | 0.163 | 0.153 | -0.0031 ± 0.0012 | -2.7 | 0.011 | 0.011 |
| hour | hour var-ewma 90 | 0.158 | 0.148 | -0.0031 ± 0.0012 | -2.5 | 0.011 | 0.012 |
| hour | kernel ewma 90 | 0.162 | 0.152 | -0.0032 ± 0.0012 | -2.6 | 0.011 | 0.012 |
| hour | kernel var-ewma 90 | 0.159 | 0.149 | -0.0031 ± 0.0012 | -2.5 | 0.011 | 0.012 |
| hour | block ewma 180 | 0.167 | 0.157 | -0.0034 ± 0.0014 | -2.5 | 0.013 | 0.013 |
| hour | hour ewma 180 | 0.167 | 0.156 | -0.0034 ± 0.0013 | -2.6 | 0.013 | 0.012 |
| hour | hour var-ewma 180 | 0.167 | 0.157 | -0.0034 ± 0.0013 | -2.5 | 0.013 | 0.013 |
| hour | kernel ewma 180 | 0.169 | 0.158 | -0.0035 ± 0.0013 | -2.6 | 0.013 | 0.012 |
| hour | kernel var-ewma 180 | 0.168 | 0.157 | -0.0034 ± 0.0013 | -2.5 | 0.013 | 0.013 |

max |z| = 3.1 over 30 rows.

## Reading

- The single-hour log z^2/2 is usable: its noise is close to Gaussian log chi^2_1 (variance 1.29 against 1.23; the log compresses the outlier days), and the synthetic check recovers Delta^2 with a mean offset of -0.0029 ± 0.0011 (exact 0.0253, so Delta about 6% low); block -0.0025 ± 0.0008 (exact 0.0214). The variance-ewma estimators (log taken at the end) beat ewma of the logs clearly only at half-life 30; from 60 days on they are within 0.003 in Delta, so the robust alternative is not needed.
- Single-hour Delta values are individually noisy: the hour's noise variance (about 1.3) is 50 times the slow variance, so one hour's noise estimate is uncertain by about 0.01-0.02 in Delta^2 (total Delta^2 < 0, shown as 0, in 2 of 24 hours for kernel ewma 90). Use the pooled values; per-hour ranges are indicative.
- sd normalisation: z is divided by the block's or hour's month sd, which removes the seasonal and diurnal shape of the sd, so the trackers follow only departures from that climatology; the calibrated estimators' offsets absorb the Jensen offsets (one hour, 4 hours, 24 hours) and the constant differences between the whole-day and the block or hour normalisation. Delta_s is unit-free (log s). With a whole-record sd instead, the trackers would also have to follow the diurnal and seasonal sd shape.
- The bootstrap se is 1.01 (median) of the spread over synthetic realisations (8 year blocks); treat the se as about 20% low.

Run time: 237 s (synthetic 89 s). No OPF solves.
