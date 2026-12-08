# Spread tracking by 4-hour block and single hour (sibling of nyiso_spread_tracking)

Observations: block y = log(mean over the block's hours of z^2)/2, hour y = log(z^2)/2 (z floored at 0.001 sd; 0.074% of hours), z = error / (block or hour month sd) minus the tracked bias of the same resolution (block: block curve + block ewma 30; hour: hour curve + kernel ewma 30, bandwidth 1 h). Target (i), day t. Lag 2, test years 2020-2025, noise correction per target, year bootstrap (1000 replicates, seed 20261241; same draws for all targets) plus a row without season-year 2019. Offsets of the calibrated estimators fitted on the second season-year to the year before the test year. Delta_s in log s (relative error of the sd); see the docstring for the estimators.

## Noise of the observations (zones, pooled over targets)

| observation | noise variance | slow variance (lag 0) | noise / slow | excess kurtosis | skewness |
|---|---|---|---|---|---|
| day | 0.279 | 0.0365 | 8 | 0.23 | 0.16 |
| block | 0.612 | 0.0417 | 15 | 0.08 | -0.28 |
| hour | 1.307 | 0.0434 | 30 | 2.68 | -1.23 |

Gaussian reference for one hour: noise variance pi^2/8 = 1.234, skewness -1.5, excess kurtosis 4 (log chi^2_1 / 2).

## Block targets: Delta_s pooled over the 6 blocks

Delta_s ± se; paired Delta^2 difference against the whole-day tracker (day ewma60) ± se; without 2019; rbar (between-zone correlation of the tracking errors) ± se.

| estimator | zones | total | Delta^2 - day, zones | Delta^2 - day, total | zones / total without 2019 | rbar |
|---|---|---|---|---|---|---|
| block ewma 90 | 0.191 ± 0.028 | 0.079 ± 0.044 | -0.0020 ± 0.0016 | -0.0016 ± 0.0011 | 0.191 / 0.079 | 0.208 ± 0.110 |
| block ewma 60 | 0.188 ± 0.026 | 0.089 ± 0.040 | -0.0033 ± 0.0009 | +0.0001 ± 0.0009 | 0.188 / 0.089 | 0.199 ± 0.104 |
| block ewma 180 | 0.201 ± 0.031 | 0.071 ± 0.046 | +0.0017 ± 0.0032 | -0.0028 ± 0.0021 | 0.201 / 0.071 | 0.238 ± 0.118 |
| day ewma60 | 0.196 ± 0.024 | 0.089 ± 0.037 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | 0.196 / 0.089 | 0.201 ± 0.091 |
| block ewma 30 | 0.189 ± 0.021 | 0.118 ± 0.025 | -0.0028 ± 0.0017 | +0.0061 ± 0.0019 | 0.189 / 0.118 | 0.193 ± 0.084 |
| block var-ewma 90 | 0.219 ± 0.023 | 0.097 ± 0.040 | +0.0094 ± 0.0051 | +0.0015 ± 0.0017 | 0.219 / 0.097 | 0.183 ± 0.090 |
| block var-ewma 180 | 0.223 ± 0.023 | 0.091 ± 0.046 | +0.0114 ± 0.0038 | +0.0004 ± 0.0030 | 0.223 / 0.091 | 0.211 ± 0.088 |
| block var-ewma 60 | 0.219 ± 0.023 | 0.106 ± 0.034 | +0.0093 ± 0.0059 | +0.0034 ± 0.0012 | 0.219 / 0.106 | 0.175 ± 0.083 |
| block var-ewma 30 | 0.226 ± 0.019 | 0.136 ± 0.022 | +0.0124 ± 0.0072 | +0.0108 ± 0.0023 | 0.226 / 0.136 | 0.175 ± 0.067 |

**Best: block ewma 90.** Range over the 6 blocks (zones pooled / total), and the target with the largest gain over the whole-day tracker:

| estimator | min | max |
|---|---|---|
| block ewma 90 | 0.173 (5) / 0.027 (4) | 0.202 (4) / 0.121 (5) |
| day ewma60 | 0.177 (2) / 0.049 (0) | 0.220 (0) / 0.129 (5) |

(target index in brackets: block 0 = hours 0-3; hour = local hour beginning.) Largest gain of block ewma 90 over the whole-day tracker: target 0 (+0.022 in Delta, zones).

## Hour targets: Delta_s pooled over the 24 hours

Delta_s ± se; paired Delta^2 difference against the whole-day tracker (day ewma60) ± se; without 2019; rbar (between-zone correlation of the tracking errors) ± se.

| estimator | zones | total | Delta^2 - day, zones | Delta^2 - day, total | zones / total without 2019 | rbar |
|---|---|---|---|---|---|---|
| block ewma 90 | 0.208 ± 0.026 | 0.100 ± 0.057 | -0.0010 ± 0.0014 | -0.0019 ± 0.0015 | 0.208 / 0.100 | 0.174 ± 0.091 |
| hour ewma 180 | 0.213 ± 0.031 | 0.091 ± 0.059 | +0.0010 ± 0.0038 | -0.0036 ± 0.0024 | 0.213 / 0.091 | 0.197 ± 0.115 |
| block ewma 60 | 0.204 ± 0.025 | 0.109 ± 0.053 | -0.0026 ± 0.0010 | +0.0000 ± 0.0011 | 0.204 / 0.109 | 0.169 ± 0.096 |
| kernel ewma 90 | 0.208 ± 0.027 | 0.105 ± 0.056 | -0.0009 ± 0.0023 | -0.0009 ± 0.0019 | 0.208 / 0.105 | 0.169 ± 0.095 |
| hour ewma 90 | 0.208 ± 0.027 | 0.108 ± 0.055 | -0.0010 ± 0.0023 | -0.0003 ± 0.0020 | 0.208 / 0.108 | 0.165 ± 0.104 |
| kernel ewma 60 | 0.206 ± 0.025 | 0.117 ± 0.050 | -0.0018 ± 0.0016 | +0.0017 ± 0.0020 | 0.206 / 0.117 | 0.163 ± 0.096 |
| day ewma60 | 0.210 ± 0.024 | 0.109 ± 0.051 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | 0.210 / 0.109 | 0.174 ± 0.081 |
| kernel ewma 180 | 0.218 ± 0.030 | 0.094 ± 0.059 | +0.0031 ± 0.0035 | -0.0030 ± 0.0025 | 0.218 / 0.094 | 0.197 ± 0.096 |
| block ewma 180 | 0.219 ± 0.028 | 0.092 ± 0.060 | +0.0039 ± 0.0028 | -0.0035 ± 0.0025 | 0.219 / 0.092 | 0.204 ± 0.090 |
| hour ewma 60 | 0.209 ± 0.025 | 0.123 ± 0.047 | -0.0005 ± 0.0016 | +0.0032 ± 0.0022 | 0.209 / 0.123 | 0.155 ± 0.097 |
| block ewma 30 | 0.204 ± 0.021 | 0.134 ± 0.037 | -0.0025 ± 0.0019 | +0.0060 ± 0.0022 | 0.204 / 0.134 | 0.171 ± 0.079 |
| kernel var-ewma 90 | 0.226 ± 0.024 | 0.104 ± 0.056 | +0.0067 ± 0.0048 | -0.0011 ± 0.0022 | 0.226 / 0.104 | 0.169 ± 0.087 |
| kernel var-ewma 180 | 0.231 ± 0.024 | 0.097 ± 0.060 | +0.0090 ± 0.0036 | -0.0026 ± 0.0029 | 0.231 / 0.097 | 0.196 ± 0.084 |
| hour var-ewma 90 | 0.227 ± 0.024 | 0.106 ± 0.056 | +0.0075 ± 0.0048 | -0.0007 ± 0.0022 | 0.227 / 0.106 | 0.166 ± 0.087 |
| hour var-ewma 180 | 0.232 ± 0.024 | 0.098 ± 0.060 | +0.0094 ± 0.0036 | -0.0023 ± 0.0028 | 0.232 / 0.098 | 0.195 ± 0.084 |
| kernel var-ewma 60 | 0.225 ± 0.023 | 0.114 ± 0.052 | +0.0066 ± 0.0055 | +0.0010 ± 0.0024 | 0.225 / 0.114 | 0.161 ± 0.084 |
| hour var-ewma 60 | 0.228 ± 0.023 | 0.116 ± 0.051 | +0.0076 ± 0.0055 | +0.0016 ± 0.0025 | 0.228 / 0.116 | 0.157 ± 0.082 |
| kernel ewma 30 | 0.212 ± 0.020 | 0.148 ± 0.028 | +0.0007 ± 0.0020 | +0.0099 ± 0.0038 | 0.212 / 0.148 | 0.159 ± 0.069 |
| kernel var-ewma 30 | 0.232 ± 0.020 | 0.143 ± 0.033 | +0.0097 ± 0.0068 | +0.0086 ± 0.0044 | 0.232 / 0.143 | 0.160 ± 0.066 |
| hour ewma 30 | 0.222 ± 0.019 | 0.161 ± 0.026 | +0.0050 ± 0.0021 | +0.0139 ± 0.0041 | 0.222 / 0.161 | 0.144 ± 0.068 |
| hour var-ewma 30 | 0.236 ± 0.019 | 0.147 ± 0.031 | +0.0115 ± 0.0069 | +0.0097 ± 0.0046 | 0.236 / 0.147 | 0.155 ± 0.066 |

**Best: block ewma 90.** Range over the 24 hours (zones pooled / total), and the target with the largest gain over the whole-day tracker:

| estimator | min | max |
|---|---|---|
| block ewma 90 | 0.165 (22) / 0.000 (0) | 0.243 (8) / 0.213 (20) |
| day ewma60 | 0.168 (9) / 0.000 (0) | 0.244 (1) / 0.229 (20) |

(target index in brackets: block 0 = hours 0-3; hour = local hour beginning.) Largest gain of block ewma 90 over the whole-day tracker: target 0 (+0.021 in Delta, zones).

## Synthetic check (known hour-dependent spread)

nyiso_spread_hour.synthetic, 10 realisations (seeds 20261242..20261251), 50 bootstrap replicates each: 3 series (pooled over the first 2), zero bias, x = s_h(t) u, log s_h = 0.1 cos(2 pi h/24) + 0.05 sin(2 pi h/24) cos(season) + common slow (AR(1), 60 days, sd 0.15) + block- and hour-specific slow departures (sd 0.06 each); u the unit shape of nyiso_spread_tracking (daily common part, hourly AR(1) 0.9). Observations centred on the true bias 0. Truth: hour log s_h + E log(u^2)/2; block log of the rms s over its hours + the Jensen offset of the unit shape (from a 20000-day simulation). Recovered - exact ± se over realisations.

| resolution | estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of recovered Delta | mean boot se |
|---|---|---|---|---|---|---|---|
| block | day ewma60 | 0.140 | 0.137 | -0.0010 ± 0.0013 | -0.8 | 0.017 | 0.014 |
| block | block ewma 30 | 0.132 | 0.131 | -0.0002 ± 0.0010 | -0.2 | 0.012 | 0.011 |
| block | block var-ewma 30 | 0.133 | 0.132 | -0.0004 ± 0.0009 | -0.4 | 0.013 | 0.011 |
| block | block ewma 60 | 0.137 | 0.135 | -0.0006 ± 0.0012 | -0.5 | 0.016 | 0.014 |
| block | block var-ewma 60 | 0.140 | 0.137 | -0.0007 ± 0.0012 | -0.6 | 0.016 | 0.014 |
| block | block ewma 90 | 0.142 | 0.139 | -0.0008 ± 0.0013 | -0.6 | 0.018 | 0.015 |
| block | block var-ewma 90 | 0.145 | 0.142 | -0.0008 ± 0.0013 | -0.7 | 0.018 | 0.015 |
| block | block ewma 180 | 0.150 | 0.147 | -0.0010 ± 0.0014 | -0.7 | 0.019 | 0.016 |
| block | block var-ewma 180 | 0.155 | 0.152 | -0.0010 ± 0.0014 | -0.8 | 0.021 | 0.016 |
| hour | day ewma60 | 0.152 | 0.149 | -0.0009 ± 0.0017 | -0.5 | 0.018 | 0.017 |
| hour | block ewma 30 | 0.144 | 0.145 | +0.0001 ± 0.0013 | +0.1 | 0.014 | 0.013 |
| hour | hour ewma 30 | 0.165 | 0.166 | +0.0002 ± 0.0012 | +0.2 | 0.011 | 0.011 |
| hour | hour var-ewma 30 | 0.143 | 0.141 | -0.0003 ± 0.0013 | -0.3 | 0.015 | 0.014 |
| hour | kernel ewma 30 | 0.156 | 0.156 | +0.0002 ± 0.0012 | +0.1 | 0.012 | 0.012 |
| hour | kernel var-ewma 30 | 0.144 | 0.143 | -0.0003 ± 0.0013 | -0.2 | 0.015 | 0.013 |
| hour | block ewma 60 | 0.150 | 0.149 | -0.0003 ± 0.0017 | -0.2 | 0.018 | 0.016 |
| hour | hour ewma 60 | 0.157 | 0.157 | -0.0002 ± 0.0016 | -0.1 | 0.015 | 0.015 |
| hour | hour var-ewma 60 | 0.149 | 0.147 | -0.0006 ± 0.0016 | -0.4 | 0.018 | 0.017 |
| hour | kernel ewma 60 | 0.155 | 0.154 | -0.0002 ± 0.0016 | -0.1 | 0.016 | 0.015 |
| hour | kernel var-ewma 60 | 0.150 | 0.148 | -0.0006 ± 0.0016 | -0.4 | 0.018 | 0.016 |
| hour | block ewma 90 | 0.155 | 0.154 | -0.0005 ± 0.0018 | -0.3 | 0.019 | 0.017 |
| hour | hour ewma 90 | 0.158 | 0.157 | -0.0004 ± 0.0017 | -0.2 | 0.017 | 0.017 |
| hour | hour var-ewma 90 | 0.155 | 0.152 | -0.0007 ± 0.0017 | -0.4 | 0.020 | 0.017 |
| hour | kernel ewma 90 | 0.159 | 0.157 | -0.0004 ± 0.0017 | -0.2 | 0.017 | 0.017 |
| hour | kernel var-ewma 90 | 0.156 | 0.153 | -0.0007 ± 0.0017 | -0.4 | 0.019 | 0.017 |
| hour | block ewma 180 | 0.165 | 0.163 | -0.0008 ± 0.0018 | -0.4 | 0.021 | 0.018 |
| hour | hour ewma 180 | 0.162 | 0.160 | -0.0007 ± 0.0018 | -0.4 | 0.019 | 0.018 |
| hour | hour var-ewma 180 | 0.165 | 0.162 | -0.0010 ± 0.0018 | -0.5 | 0.022 | 0.018 |
| hour | kernel ewma 180 | 0.167 | 0.164 | -0.0007 ± 0.0018 | -0.4 | 0.020 | 0.018 |
| hour | kernel var-ewma 180 | 0.165 | 0.162 | -0.0009 ± 0.0018 | -0.5 | 0.022 | 0.018 |

max |z| = 0.8 over 30 rows.

## Reading

- The single-hour log z^2/2 is usable: its noise is close to Gaussian log chi^2_1 (variance 1.31 against 1.23; the log compresses the outlier days), and the synthetic check recovers Delta^2 with a mean offset of -0.0005 ± 0.0015 (exact 0.0243, so Delta about 1% low); block -0.0007 ± 0.0012 (exact 0.0201). The variance-ewma estimators (log taken at the end) beat ewma of the logs clearly only at half-life 30; from 60 days on they are within 0.003 in Delta, so the robust alternative is not needed.
- Single-hour Delta values are individually noisy: the hour's noise variance (about 1.3) is 50 times the slow variance, so one hour's noise estimate is uncertain by about 0.01-0.02 in Delta^2 (total Delta^2 < 0, shown as 0, in 9 of 24 hours for block ewma 90). Use the pooled values; per-hour ranges are indicative.
- sd normalisation: z is divided by the block's or hour's month sd, which removes the seasonal and diurnal shape of the sd, so the trackers follow only departures from that climatology; the calibrated estimators' offsets absorb the Jensen offsets (one hour, 4 hours, 24 hours) and the constant differences between the whole-day and the block or hour normalisation. Delta_s is unit-free (log s). With a whole-record sd instead, the trackers would also have to follow the diurnal and seasonal sd shape.
- The bootstrap se is 0.90 (median) of the spread over synthetic realisations (8 year blocks); treat the se as about 20% low.

Run time: 69 s (synthetic 27 s). No OPF solves.
