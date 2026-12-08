# Spread tracking by 4-hour block and single hour (sibling of nyiso_spread_tracking)

Observations: block y = log(mean over the block's hours of z^2)/2, hour y = log(z^2)/2 (z floored at 0.001 sd; 0.087% of hours), z = error / (block or hour month sd) minus the tracked bias of the same resolution (block: block curve + block ewma 30; hour: hour curve + kernel ewma 30, bandwidth 1 h). Target (i), day t. Lag 2, test years 2018-2025, noise correction per target, year bootstrap (1000 replicates, seed 20261241; same draws for all targets) plus a row without 2020. Offsets of the calibrated estimators fitted on 2016 to the year before the test year. Delta_s in log s (relative error of the sd); see the docstring for the estimators.

## Noise of the observations (zones, pooled over targets)

| observation | noise variance | slow variance (lag 0) | noise / slow | excess kurtosis | skewness |
|---|---|---|---|---|---|
| day | 0.223 | 0.0216 | 10 | 0.03 | 0.09 |
| block | 0.544 | 0.0253 | 22 | 0.06 | -0.35 |
| hour | 1.274 | 0.0248 | 51 | 2.88 | -1.32 |

Gaussian reference for one hour: noise variance pi^2/8 = 1.234, skewness -1.5, excess kurtosis 4 (log chi^2_1 / 2).

## Block targets: Delta_s pooled over the 6 blocks

Delta_s ± se; paired Delta^2 difference against the whole-day tracker (day ewma60) ± se; without 2020; rbar (between-zone correlation of the tracking errors) ± se.

| estimator | zones | NYCA | Delta^2 - day, zones | Delta^2 - day, NYCA | zones / NYCA without 2020 | rbar |
|---|---|---|---|---|---|---|
| block ewma 90 | 0.126 ± 0.021 | 0.136 ± 0.025 | -0.0066 ± 0.0027 | -0.0029 ± 0.0019 | 0.117 / 0.121 | 0.334 ± 0.126 |
| block ewma 60 | 0.127 ± 0.018 | 0.136 ± 0.024 | -0.0062 ± 0.0031 | -0.0031 ± 0.0022 | 0.119 / 0.119 | 0.317 ± 0.116 |
| block ewma 180 | 0.129 ± 0.023 | 0.139 ± 0.025 | -0.0058 ± 0.0024 | -0.0021 ± 0.0022 | 0.122 / 0.126 | 0.349 ± 0.129 |
| block ewma 30 | 0.138 ± 0.012 | 0.141 ± 0.019 | -0.0034 ± 0.0040 | -0.0017 ± 0.0031 | 0.130 / 0.126 | 0.284 ± 0.080 |
| block var-ewma 90 | 0.136 ± 0.019 | 0.143 ± 0.027 | -0.0039 ± 0.0031 | -0.0010 ± 0.0012 | 0.127 / 0.128 | 0.288 ± 0.123 |
| block var-ewma 180 | 0.135 ± 0.021 | 0.144 ± 0.026 | -0.0041 ± 0.0028 | -0.0008 ± 0.0021 | 0.128 / 0.131 | 0.316 ± 0.133 |
| block var-ewma 60 | 0.140 ± 0.017 | 0.145 ± 0.027 | -0.0028 ± 0.0035 | -0.0006 ± 0.0014 | 0.131 / 0.129 | 0.275 ± 0.111 |
| day ewma60 | 0.150 ± 0.022 | 0.147 ± 0.026 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | 0.146 / 0.135 | 0.427 ± 0.095 |
| block var-ewma 30 | 0.155 ± 0.012 | 0.155 ± 0.023 | +0.0015 ± 0.0043 | +0.0024 ± 0.0023 | 0.146 / 0.139 | 0.265 ± 0.073 |

**Best: block ewma 90.** Range over the 6 blocks (zones pooled / NYCA), and the target with the largest gain over the whole-day tracker:

| estimator | min | max |
|---|---|---|
| block ewma 90 | 0.113 (4) / 0.067 (5) | 0.140 (0) / 0.188 (1) |
| day ewma60 | 0.117 (4) / 0.050 (4) | 0.169 (0) / 0.194 (1) |

(target index in brackets: block 0 = hours 0-3; hour = local hour beginning.) Largest gain of block ewma 90 over the whole-day tracker: target 5 (+0.040 in Delta, zones).

## Hour targets: Delta_s pooled over the 24 hours

Delta_s ± se; paired Delta^2 difference against the whole-day tracker (day ewma60) ± se; without 2020; rbar (between-zone correlation of the tracking errors) ± se.

| estimator | zones | NYCA | Delta^2 - day, zones | Delta^2 - day, NYCA | zones / NYCA without 2020 | rbar |
|---|---|---|---|---|---|---|
| block ewma 60 | 0.140 ± 0.021 | 0.140 ± 0.031 | -0.0035 ± 0.0030 | -0.0011 ± 0.0027 | 0.132 / 0.134 | 0.301 ± 0.105 |
| kernel var-ewma 90 | 0.139 ± 0.023 | 0.142 ± 0.035 | -0.0037 ± 0.0030 | -0.0004 ± 0.0013 | 0.130 / 0.138 | 0.279 ± 0.129 |
| block ewma 90 | 0.140 ± 0.024 | 0.142 ± 0.034 | -0.0036 ± 0.0027 | -0.0004 ± 0.0026 | 0.131 / 0.137 | 0.315 ± 0.113 |
| hour ewma 180 | 0.140 ± 0.026 | 0.142 ± 0.035 | -0.0035 ± 0.0021 | -0.0005 ± 0.0021 | 0.133 / 0.140 | 0.311 ± 0.126 |
| kernel ewma 90 | 0.140 ± 0.023 | 0.142 ± 0.031 | -0.0035 ± 0.0027 | -0.0004 ± 0.0022 | 0.132 / 0.138 | 0.297 ± 0.116 |
| kernel var-ewma 180 | 0.139 ± 0.026 | 0.143 ± 0.038 | -0.0037 ± 0.0027 | -0.0001 ± 0.0025 | 0.132 / 0.142 | 0.305 ± 0.135 |
| hour var-ewma 180 | 0.140 ± 0.026 | 0.144 ± 0.038 | -0.0034 ± 0.0028 | +0.0002 ± 0.0025 | 0.133 / 0.143 | 0.300 ± 0.132 |
| kernel ewma 60 | 0.143 ± 0.020 | 0.142 ± 0.028 | -0.0028 ± 0.0031 | -0.0004 ± 0.0025 | 0.135 / 0.137 | 0.275 ± 0.106 |
| kernel var-ewma 60 | 0.142 ± 0.020 | 0.143 ± 0.033 | -0.0029 ± 0.0035 | -0.0002 ± 0.0016 | 0.133 / 0.137 | 0.266 ± 0.119 |
| kernel ewma 180 | 0.142 ± 0.026 | 0.144 ± 0.035 | -0.0031 ± 0.0025 | +0.0001 ± 0.0027 | 0.134 / 0.142 | 0.323 ± 0.124 |
| hour var-ewma 90 | 0.141 ± 0.022 | 0.144 ± 0.035 | -0.0031 ± 0.0031 | +0.0003 ± 0.0013 | 0.133 / 0.140 | 0.271 ± 0.125 |
| hour ewma 90 | 0.143 ± 0.022 | 0.144 ± 0.031 | -0.0028 ± 0.0025 | +0.0001 ± 0.0020 | 0.135 / 0.140 | 0.276 ± 0.116 |
| block ewma 180 | 0.143 ± 0.026 | 0.145 ± 0.036 | -0.0026 ± 0.0027 | +0.0004 ± 0.0031 | 0.135 / 0.143 | 0.329 ± 0.113 |
| hour var-ewma 60 | 0.146 ± 0.019 | 0.146 ± 0.033 | -0.0019 ± 0.0035 | +0.0007 ± 0.0016 | 0.137 / 0.141 | 0.256 ± 0.114 |
| block ewma 30 | 0.149 ± 0.015 | 0.143 ± 0.025 | -0.0010 ± 0.0040 | -0.0001 ± 0.0037 | 0.142 / 0.137 | 0.278 ± 0.075 |
| day ewma60 | 0.152 ± 0.025 | 0.143 ± 0.036 | +0.0000 ± 0.0000 | +0.0000 ± 0.0000 | 0.148 / 0.141 | 0.375 ± 0.101 |
| hour ewma 60 | 0.149 ± 0.019 | 0.148 ± 0.027 | -0.0009 ± 0.0030 | +0.0012 ± 0.0025 | 0.142 / 0.143 | 0.247 ± 0.101 |
| kernel var-ewma 30 | 0.156 ± 0.014 | 0.152 ± 0.027 | +0.0012 ± 0.0046 | +0.0025 ± 0.0034 | 0.148 / 0.145 | 0.257 ± 0.078 |
| kernel ewma 30 | 0.158 ± 0.013 | 0.153 ± 0.020 | +0.0019 ± 0.0043 | +0.0028 ± 0.0042 | 0.152 / 0.148 | 0.239 ± 0.070 |
| hour var-ewma 30 | 0.162 ± 0.014 | 0.157 ± 0.025 | +0.0030 ± 0.0046 | +0.0042 ± 0.0034 | 0.153 / 0.150 | 0.244 ± 0.073 |
| hour ewma 30 | 0.173 ± 0.012 | 0.167 ± 0.018 | +0.0067 ± 0.0042 | +0.0073 ± 0.0043 | 0.167 / 0.162 | 0.203 ± 0.062 |

**Best: block ewma 60.** Range over the 24 hours (zones pooled / NYCA), and the target with the largest gain over the whole-day tracker:

| estimator | min | max |
|---|---|---|
| block ewma 60 | 0.087 (11) / 0.000 (0) | 0.174 (6) / 0.250 (6) |
| day ewma60 | 0.111 (18) / 0.000 (0) | 0.197 (6) / 0.265 (6) |

(target index in brackets: block 0 = hours 0-3; hour = local hour beginning.) Largest gain of block ewma 60 over the whole-day tracker: target 4 (+0.028 in Delta, zones).

## Synthetic check (known hour-dependent spread)

nyiso_spread_hour.synthetic, 10 realisations (seeds 20261242..20261251), 50 bootstrap replicates each: 3 series (pooled over the first 2), zero bias, x = s_h(t) u, log s_h = 0.1 cos(2 pi h/24) + 0.05 sin(2 pi h/24) cos(season) + common slow (AR(1), 60 days, sd 0.15) + block- and hour-specific slow departures (sd 0.06 each); u the unit shape of nyiso_spread_tracking (daily common part, hourly AR(1) 0.9). Observations centred on the true bias 0. Truth: hour log s_h + E log(u^2)/2; block log of the rms s over its hours + the Jensen offset of the unit shape (from a 20000-day simulation). Recovered - exact ± se over realisations.

| resolution | estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of recovered Delta | mean boot se |
|---|---|---|---|---|---|---|---|
| block | day ewma60 | 0.146 | 0.140 | -0.0016 ± 0.0012 | -1.3 | 0.015 | 0.013 |
| block | block ewma 30 | 0.137 | 0.132 | -0.0015 ± 0.0010 | -1.4 | 0.012 | 0.010 |
| block | block var-ewma 30 | 0.139 | 0.135 | -0.0012 ± 0.0011 | -1.1 | 0.013 | 0.010 |
| block | block ewma 60 | 0.143 | 0.138 | -0.0015 ± 0.0012 | -1.2 | 0.015 | 0.013 |
| block | block var-ewma 60 | 0.147 | 0.142 | -0.0013 ± 0.0013 | -1.0 | 0.016 | 0.013 |
| block | block ewma 90 | 0.149 | 0.144 | -0.0015 ± 0.0013 | -1.1 | 0.016 | 0.014 |
| block | block var-ewma 90 | 0.153 | 0.149 | -0.0014 ± 0.0014 | -1.0 | 0.017 | 0.014 |
| block | block ewma 180 | 0.158 | 0.153 | -0.0014 ± 0.0013 | -1.1 | 0.017 | 0.014 |
| block | block var-ewma 180 | 0.163 | 0.159 | -0.0014 ± 0.0014 | -1.0 | 0.019 | 0.015 |
| hour | day ewma60 | 0.157 | 0.145 | -0.0036 ± 0.0018 | -2.0 | 0.021 | 0.018 |
| hour | block ewma 30 | 0.149 | 0.138 | -0.0033 ± 0.0015 | -2.1 | 0.018 | 0.014 |
| hour | hour ewma 30 | 0.170 | 0.162 | -0.0029 ± 0.0015 | -2.0 | 0.014 | 0.011 |
| hour | hour var-ewma 30 | 0.148 | 0.139 | -0.0027 ± 0.0015 | -1.8 | 0.017 | 0.013 |
| hour | kernel ewma 30 | 0.161 | 0.151 | -0.0031 ± 0.0015 | -2.1 | 0.015 | 0.012 |
| hour | kernel var-ewma 30 | 0.149 | 0.140 | -0.0029 ± 0.0015 | -1.9 | 0.017 | 0.013 |
| hour | block ewma 60 | 0.156 | 0.145 | -0.0034 ± 0.0018 | -1.9 | 0.021 | 0.017 |
| hour | hour ewma 60 | 0.163 | 0.153 | -0.0032 ± 0.0017 | -1.8 | 0.018 | 0.015 |
| hour | hour var-ewma 60 | 0.156 | 0.145 | -0.0031 ± 0.0018 | -1.7 | 0.021 | 0.017 |
| hour | kernel ewma 60 | 0.161 | 0.151 | -0.0033 ± 0.0018 | -1.9 | 0.019 | 0.016 |
| hour | kernel var-ewma 60 | 0.157 | 0.146 | -0.0032 ± 0.0018 | -1.7 | 0.021 | 0.017 |
| hour | block ewma 90 | 0.162 | 0.151 | -0.0034 ± 0.0019 | -1.8 | 0.022 | 0.018 |
| hour | hour ewma 90 | 0.164 | 0.154 | -0.0032 ± 0.0018 | -1.8 | 0.020 | 0.017 |
| hour | hour var-ewma 90 | 0.162 | 0.152 | -0.0032 ± 0.0019 | -1.6 | 0.022 | 0.018 |
| hour | kernel ewma 90 | 0.165 | 0.155 | -0.0033 ± 0.0019 | -1.8 | 0.021 | 0.017 |
| hour | kernel var-ewma 90 | 0.163 | 0.153 | -0.0032 ± 0.0019 | -1.7 | 0.022 | 0.018 |
| hour | block ewma 180 | 0.172 | 0.162 | -0.0033 ± 0.0019 | -1.7 | 0.023 | 0.019 |
| hour | hour ewma 180 | 0.169 | 0.159 | -0.0032 ± 0.0019 | -1.7 | 0.022 | 0.018 |
| hour | hour var-ewma 180 | 0.172 | 0.162 | -0.0033 ± 0.0020 | -1.6 | 0.023 | 0.019 |
| hour | kernel ewma 180 | 0.174 | 0.164 | -0.0033 ± 0.0019 | -1.7 | 0.022 | 0.018 |
| hour | kernel var-ewma 180 | 0.173 | 0.163 | -0.0033 ± 0.0020 | -1.7 | 0.023 | 0.019 |

max |z| = 2.1 over 30 rows.

## Reading

- The single-hour log z^2/2 is usable: its noise is close to Gaussian log chi^2_1 (variance 1.27 against 1.23; the log compresses the outlier days), and the synthetic check recovers Delta^2 with a mean offset of -0.0032 ± 0.0017 (exact 0.0263, so Delta about 6% low); block -0.0014 ± 0.0012 (exact 0.0221). The variance-ewma estimators (log taken at the end) beat ewma of the logs clearly only at half-life 30; from 60 days on they are within 0.003 in Delta, so the robust alternative is not needed.
- Single-hour Delta values are individually noisy: the hour's noise variance (about 1.3) is 50 times the slow variance, so one hour's noise estimate is uncertain by about 0.01-0.02 in Delta^2 (NYCA Delta^2 < 0, shown as 0, in 5 of 24 hours for block ewma 60). Use the pooled values; per-hour ranges are indicative.
- sd normalisation: z is divided by the block's or hour's month sd, which removes the seasonal and diurnal shape of the sd, so the trackers follow only departures from that climatology; the calibrated estimators' offsets absorb the Jensen offsets (one hour, 4 hours, 24 hours) and the constant differences between the whole-day and the block or hour normalisation. Delta_s is unit-free (log s). With a whole-record sd instead, the trackers would also have to follow the diurnal and seasonal sd shape.
- The bootstrap se is 0.82 (median) of the spread over synthetic realisations (8 year blocks); treat the se as about 20% low.

Run time: 143 s (synthetic 40 s). No OPF solves.
