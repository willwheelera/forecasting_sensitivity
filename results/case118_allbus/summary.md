# Delta-method band against nested sampling at every 118-bus price, three error models

Runs (experiments/case118_nested.py --buses all, B = 1000 θ draws × R = 1,000, delta run n = 100,000, variants all and bias): gauss results/case118_nested/allbus_gauss_B1000/, t results/case118_nested/allbus_t_B1000/, skewt results/case118_nested/allbus_skewt_B1000/; base seeds 20268000 / 20269000 / 20270000 (all seeds in each summary.md). Δ: bias Δ_b 0.299 (Cov ∝ C), spread Δ_s 0.179 on log s, r 0.074, ρ Fisher z Δ_z 0.113 scaled by a_i a_j, between-pair 0.29; t / skew-t also tail Δ(1/ν) 0.0601, r 0.29, skew Δg 0.0239, r 0.35 (nyiso_shape_tracking; t and skew-t only) (sources in each run's summary). Statistics: E[λ_i] at every bus whose price moves at θ0 and P(λ_i > c_i), c_i between price levels with the rarer side near 4% (the seven earlier thresholds fixed, the rest chosen in the Gaussian run and reused for t and skew-t); P rows kept once per distinct event (set of price regions, up to complement), buses sharing it in events.parquet. σ_I with the total-bias control variate; ratio = σ_I / B (B corrected); n* = (σ_Q / B)². Prices in $/MWh.

Moving buses: 117 of 118; distinct P events (Gaussian): 23.

## Distribution over statistics

| model | kind | count | σ_I/B 5% / 25% / 50% / 75% / 95% | median se | |z| > 2 / > 3 | n* 5% / 50% / 95% | max n* |
|---|---|---|---|---|---|---|---|
| gauss | E | 117 | 0.957 / 0.975 / 0.977 / 0.980 / 1.100 | 0.011 | 92 / 5 | 14 / 14 / 30 | 48 (E[λ103]) |
| gauss | P | 23 | 0.964 / 1.065 / 1.132 / 1.135 / 1.253 | 0.037 | 21 / 18 | 18 / 45 / 133 | 225 (P(λ22>25.7476)) |
| t | E | 117 | 0.955 / 0.963 / 0.966 / 0.971 / 1.150 | 0.010 | 105 / 83 | 14 / 14 / 37 | 59 (E[λ103]) |
| t | P | 38 | 0.946 / 1.155 / 1.163 / 1.170 / 1.318 | 0.040 | 37 / 37 | 18 / 59 / 168 | 283 (P(λ39>25.7399)) |
| skewt | E | 117 | 0.942 / 0.965 / 0.966 / 0.969 / 1.173 | 0.011 | 108 / 81 | 14 / 14 / 36 | 1284 (E[λ112]) |
| skewt | P | 34 | 0.952 / 1.097 / 1.102 / 1.103 / 1.193 | 0.041 | 34 / 7 | 18 / 58 / 143 | 264 (P(λ23>25.7499)) |

## Extremes (Gaussian): largest and smallest σ_I/B by z

| Q | buses | Q(θ0) | B | σ_I CV | σ_I/B | z | n* |
|---|---|---|---|---|---|---|---|
| P(λ92>28.2945) | 92 | 0.0134 | 0.0101 ± 0.00029 | 0.0126 ± 0.0005 | 1.253 ± 0.061 | +4.1 | 131 |
| P(λ93>27.937) | 93 | 0.0136 | 0.01 ± 0.00029 | 0.0126 ± 0.0005 | 1.252 ± 0.062 | +4.1 | 133 |
| P(λ101>28) | 101,102 | 0.0134 | 0.0101 ± 0.00029 | 0.0126 ± 0.0005 | 1.248 ± 0.061 | +4.1 | 130 |
| P(λ38>30.9357) | 12 buses | 0.0483 | 0.0323 ± 0.00046 | 0.0366 ± 0.0011 | 1.136 ± 0.037 | +3.7 | 44 |
| P(λ22>25.7476) | 22,26,29,31,39,54 | 0.996 | 0.00441 ± 0.00023 | 0.00688 ± 0.00056 | 1.560 ± 0.152 | +3.7 | 225 |
| P(λ49>35) | 10,30,49,66 | 0.0484 | 0.0323 ± 0.00046 | 0.0366 ± 0.0011 | 1.135 ± 0.037 | +3.7 | 44 |
| E[λ25] | 25 | 27.1 | 0.355 ± 0.001 | 0.343 ± 0.0034 | 0.964 ± 0.010 | -3.6 | 15 |
| P(λ25>26.5794) | 25,27,32,41,114,115 | 0.358 | 0.112 ± 0.00035 | 0.108 ± 0.0012 | 0.963 ± 0.011 | -3.3 | 18 |
| P(λ20>27.9278) | 20,40,55,56 | 0.358 | 0.112 ± 0.00035 | 0.108 ± 0.0012 | 0.963 ± 0.011 | -3.3 | 18 |

## t and skew-t against Gaussian

z = difference / combined se (independent seeds). Counts of |z| > 2 and > 3; statistics are strongly correlated across buses (most share one price structure), so the counts are not independent tests. Congestion buses: 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112.

| model | quantity | kind | matched | median difference | |z| > 2 / > 3 | congestion buses |z| > 2 | largest |z| |
|---|---|---|---|---|---|---|---|
| t | Q0 | E | 117 | -0.0005533 | 0 / 0 | 0 of 23 | E[λ100] -1.6 |
| t | Q0 | P | 14 | -0.000465 | 1 / 0 | 1 of 5 | P(λ104>26.6977) +2.0 |
| t | ratio | E | 117 | -0.0115 | 6 / 0 | 5 of 23 | E[λ112] +2.8 |
| t | ratio | P | 14 | +0.02843 | 1 / 0 | 0 of 5 | P(λ28>26.6007) -2.7 |
| t | B (relative) | E | 117 | +0.006265 | 12 / 7 | 10 of 23 | E[λ89] +7.2 |
| t | B (relative) | P | 14 | -0.03985 | 9 / 4 | 3 of 5 | P(λ104>26.6977) -3.7 |
| skewt | Q0 | E | 117 | -0.00278 | 0 / 0 | 0 of 23 | E[λ100] -1.4 |
| skewt | Q0 | P | 16 | -0.00092 | 2 / 0 | 2 of 5 | P(λ104>26.6977) +2.4 |
| skewt | ratio | E | 117 | -0.01056 | 0 / 0 | 0 of 23 | E[λ78] -1.4 |
| skewt | ratio | P | 16 | -0.02874 | 0 / 0 | 0 of 5 | P(λ104>26.6977) +1.1 |
| skewt | B (relative) | E | 117 | +0.007614 | 11 / 8 | 9 of 23 | E[λ89] +8.7 |
| skewt | B (relative) | P | 16 | -0.05416 | 15 / 6 | 4 of 5 | P(λ21>26.6111) +4.3 |

## Tail and skew bands

| model | group | median B² share | max B² share (statistic) |
|---|---|---|---|
| t | tail | 0.0000 | 0.0005 (E[λ106]) |
| skewt | tail | 0.0000 | 0.0047 (P(λ23>25.7499)) |
| skewt | skew | 0.0004 | 0.0278 (P(λ23>25.7499)) |

## Load shedding

Samples whose price reaches the load-shedding value (VOLL 1000 $/MWh) at some bus, counted from each run's regions.parquet and the saved region ids (experiments/case118_buses.py `shedding`; no OPF solves). Rate per sample with a Poisson se and, for nested runs, a se from the spread of per-draw counts (draws as clusters). Highest price below VOLL in the same samples for context.

| model | set | samples | at VOLL | draws with any (of) | rate ± se (Poisson / draw clusters) | buses at VOLL | highest other price (bus) |
|---|---|---|---|---|---|---|---|
| gauss | delta | 100,000 | 0 | - | 0 | - | 38.1 (94) |
| gauss | nested all | 1,000,000 | 0 | 0 (1000) | 0 | - | 39.6 (94) |
| gauss | nested bias | 1,000,000 | 0 | 0 (1000) | 0 | - | 39.6 (94) |
| t | delta | 100,000 | 0 | - | 0 | - | 67.5 (15) |
| t | nested all | 1,000,000 | 69 | 61 (1000) | 6.9e-05 ± 8e-06 / 9e-06 | 4,15,18,34,42,60,74,77,90,112 | 887.2 (78) |
| t | nested bias | 1,000,000 | 9 | 9 (1000) | 9e-06 ± 3e-06 / 3e-06 | 112 | 171.0 (42) |
| skewt | delta | 100,000 | 1 | - | 1e-05 ± 1e-05 | 112 | 96.2 (4) |
| skewt | nested all | 1,000,000 | 67 | 62 (1000) | 6.7e-05 ± 8e-06 / 9e-06 | 4,15,18,32,34,42,44,60,74,76,78,90,106,112 | 991.3 (114) |
| skewt | nested bias | 1,000,000 | 12 | 12 (1000) | 1.2e-05 ± 3e-06 / 3e-06 | 15,34,90,112 | 739.1 (43) |

Samples (draws) at VOLL per bus:

| model | set | bus: samples (draws) |
|---|---|---|
| t | nested all | 112: 49 (45), 15: 5 (5), 34: 4 (4), 4: 2 (2), 42: 2 (2), 18: 2 (2), 90: 2 (2), 60: 1 (1), 77: 1 (1), 74: 1 (1) |
| t | nested bias | 112: 9 (9) |
| skewt | delta | 112: 1 |
| skewt | nested all | 112: 39 (37), 34: 7 (7), 90: 5 (5), 78: 3 (3), 42: 3 (3), 74: 2 (2), 18: 1 (1), 32: 1 (1), 4: 1 (1), 15: 1 (1), 76: 1 (1), 60: 1 (1), 44: 1 (1), 106: 1 (1) |
| skewt | nested bias | 112: 9 (9), 15: 1 (1), 34: 1 (1), 90: 1 (1) |

Effect on E[λ_i] at the affected buses (nested runs): mean over draws of Q̄_b with and without the VOLL samples at that bus, and σ_I (plain / with the total-bias control variate) with and without them, against the delta-method B (whose θ0 samples rarely or never contain VOLL).

| model | variant | Q | VOLL samples | E_θ[Q] with / without | B | σ_I with | σ_I without | σ_I CV with | σ_I CV without |
|---|---|---|---|---|---|---|---|---|---|
| t | all | E[λ4] | 2 | 27.419 / 27.417 | 0.4419 | 0.4455 ± 0.0094 | 0.4454 ± 0.0094 | 0.4259 ± 0.0043 | 0.4258 ± 0.0042 |
| t | all | E[λ15] | 5 | 27.446 / 27.441 | 0.4491 | 0.4513 ± 0.0098 | 0.4555 ± 0.0096 | 0.4315 ± 0.0049 | 0.4354 ± 0.0044 |
| t | all | E[λ18] | 2 | 27.424 / 27.422 | 0.445 | 0.451 ± 0.0095 | 0.4491 ± 0.0095 | 0.4312 ± 0.0046 | 0.4293 ± 0.0043 |
| t | all | E[λ34] | 4 | 27.692 / 27.688 | 0.5165 | 0.5236 ± 0.011 | 0.5212 ± 0.011 | 0.5007 ± 0.006 | 0.4983 ± 0.005 |
| t | all | E[λ42] | 2 | 28.425 / 28.423 | 0.716 | 0.7256 ± 0.016 | 0.7248 ± 0.015 | 0.6937 ± 0.0074 | 0.6929 ± 0.007 |
| t | all | E[λ60] | 1 | 27.770 / 27.769 | 0.5417 | 0.5462 ± 0.012 | 0.5471 ± 0.012 | 0.5221 ± 0.0052 | 0.523 ± 0.0051 |
| t | all | E[λ74] | 1 | 26.084 / 26.083 | 0.08934 | 0.08931 ± 0.0023 | 0.09041 ± 0.002 | 0.08539 ± 0.0015 | 0.08644 ± 0.001 |
| t | all | E[λ77] | 1 | 26.236 / 26.235 | 0.1301 | 0.1306 ± 0.003 | 0.1317 ± 0.0028 | 0.1249 ± 0.0016 | 0.1259 ± 0.0013 |
| t | all | E[λ90] | 2 | 25.861 / 25.859 | 0.1972 | 0.2 ± 0.0046 | 0.2001 ± 0.0046 | 0.1941 ± 0.0035 | 0.1943 ± 0.0035 |
| t | all | E[λ112] | 49 | 28.178 / 28.131 | 0.08582 | 0.14 ± 0.013 | 0.1074 ± 0.0051 | 0.1376 ± 0.013 | 0.1053 ± 0.0048 |
| t | bias | E[λ112] | 9 | 28.150 / 28.141 | 0.08043 | 0.0959 ± 0.0041 | 0.09263 ± 0.0032 | 0.09605 ± 0.004 | 0.09281 ± 0.0031 |
| skewt | all | E[λ4] | 1 | 27.388 / 27.387 | 0.4426 | 0.4285 ± 0.0089 | 0.4282 ± 0.0089 | 0.428 ± 0.0045 | 0.4277 ± 0.0045 |
| skewt | all | E[λ15] | 1 | 27.412 / 27.411 | 0.4502 | 0.4355 ± 0.0091 | 0.4351 ± 0.0091 | 0.4351 ± 0.0047 | 0.4347 ± 0.0047 |
| skewt | all | E[λ18] | 1 | 27.393 / 27.392 | 0.4457 | 0.4312 ± 0.0089 | 0.4309 ± 0.0089 | 0.4307 ± 0.0046 | 0.4304 ± 0.0046 |
| skewt | all | E[λ32] | 1 | 27.225 / 27.224 | 0.403 | 0.391 ± 0.0082 | 0.3899 ± 0.0081 | 0.3906 ± 0.0043 | 0.3895 ± 0.0042 |
| skewt | all | E[λ34] | 7 | 27.658 / 27.651 | 0.5173 | 0.4992 ± 0.011 | 0.5004 ± 0.01 | 0.4987 ± 0.0063 | 0.4998 ± 0.0053 |
| skewt | all | E[λ42] | 3 | 28.373 / 28.370 | 0.717 | 0.6947 ± 0.015 | 0.6937 ± 0.014 | 0.6939 ± 0.0076 | 0.6929 ± 0.0072 |
| skewt | all | E[λ44] | 1 | 28.495 / 28.494 | 0.7515 | 0.7254 ± 0.015 | 0.7257 ± 0.015 | 0.7246 ± 0.0077 | 0.7249 ± 0.0077 |
| skewt | all | E[λ60] | 1 | 27.732 / 27.731 | 0.5424 | 0.524 ± 0.011 | 0.5243 ± 0.011 | 0.5234 ± 0.0055 | 0.5237 ± 0.0055 |
| skewt | all | E[λ74] | 2 | 26.081 / 26.079 | 0.08944 | 0.08777 ± 0.0027 | 0.08613 ± 0.002 | 0.08767 ± 0.0022 | 0.08604 ± 0.0013 |
| skewt | all | E[λ76] | 1 | 26.128 / 26.127 | 0.1032 | 0.09934 ± 0.0021 | 0.09969 ± 0.0021 | 0.09923 ± 0.0011 | 0.09958 ± 0.0011 |
| skewt | all | E[λ78] | 3 | 26.247 / 26.244 | 0.1349 | 0.1285 ± 0.003 | 0.1302 ± 0.0027 | 0.1284 ± 0.0017 | 0.13 ± 0.0014 |
| skewt | all | E[λ90] | 5 | 25.850 / 25.845 | 0.1986 | 0.1866 ± 0.0046 | 0.1861 ± 0.0042 | 0.1865 ± 0.0042 | 0.186 ± 0.0036 |
| skewt | all | E[λ106] | 1 | 27.550 / 27.549 | 0.1047 | 0.118 ± 0.0038 | 0.1171 ± 0.0037 | 0.1179 ± 0.0033 | 0.117 ± 0.0032 |
| skewt | all | E[λ112] | 39 | 28.163 / 28.126 | 0.08737 | 0.1083 ± 0.015 | 0.1074 ± 0.0047 | 0.1082 ± 0.016 | 0.1073 ± 0.0045 |
| skewt | bias | E[λ15] | 1 | 27.398 / 27.397 | 0.4489 | 0.4358 ± 0.0094 | 0.4336 ± 0.0089 | 0.435 ± 0.0053 | 0.4328 ± 0.0046 |
| skewt | bias | E[λ34] | 1 | 27.640 / 27.639 | 0.5158 | 0.498 ± 0.01 | 0.4988 ± 0.01 | 0.4971 ± 0.0054 | 0.4978 ± 0.0054 |
| skewt | bias | E[λ90] | 1 | 25.848 / 25.847 | 0.1981 | 0.1857 ± 0.0051 | 0.1831 ± 0.0041 | 0.1855 ± 0.0045 | 0.1829 ± 0.0034 |
| skewt | bias | E[λ112] | 9 | 28.150 / 28.141 | 0.08276 | 0.09146 ± 0.0058 | 0.09481 ± 0.0042 | 0.09136 ± 0.0055 | 0.09472 ± 0.004 |

These are a few dozen events in 2 million nested samples per heavy-tailed model (none under the Gaussian): the rate, about gauss 0, skewt 4e-05, t 4e-05 per sample, is too rare to estimate well from these samples, and which buses shed depends on a handful of draws. A shedding probability or its sensitivity would need targeted sampling (e.g. importance sampling toward the shedding regions), not more plain draws.

## Files

`allbus.parquet`: model, kind (E / P), q, buses (the bus, or the buses sharing a P event), group (bias, spread, rho, tail, skew, all), B, se_B; for group all also Q0, se_Q0, sigma_Q, sigma_I (plain and CV) ± se, ratio = sigma_I_cv / B ± se, n_star, n_star_cv, mean shift ± se. Every bus's price in every sample: each run's regions.parquet (region → LMP at all 118 buses) with delta_samples.parquet and nested_samples.parquet (region ids). `shedding_summary.parquet`, `shedding_buses.parquet`, `shedding_effect.parquet`: the load-shedding counts and effects above.

