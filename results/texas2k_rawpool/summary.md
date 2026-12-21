# Raw pooled skew-t per zone vs θ0, texas2k, plain sampling

Errors: raw ISO forecast error (actual - ISO forecast, MW), summer (Jun-Aug) hours 16-19, all season-years pooled; raw fit = joint ML skew-t per zone to the unstandardised errors (experiments.zone_fits --raw, results/tailfront_fits/zone_fits_raw.parquet). θ0 = the standardised per-cell fit (zone_fits.parquet) with the summer 16-19 cell bias b and sd fraction: mean = (b + fit mean) × sd, sd = fit sd × sd, sd = exp(log_s) × mean actual load (ERCOT MW).

Mapping (grid_cases.build_model raw_pool=True): b_zone = 0; sd_frac_z = raw sd / mean actual load of the zone (log_s convention), fit mean = raw mean / raw sd and fit sd = 1 (in zone sd units); nu, g from the raw fit; bus correlation structure (ell, beta, nug 0.5), loads and bus sd shares as θ0. The zone-total mean and sd on the grid are then the raw MW values times (grid zone load / ERCOT mean actual load).

|       |   raw mean MW |   raw sd MW |   raw nu |   raw g |   θ0 mean MW |   θ0 sd MW |   θ0 nu |   θ0 g |
|:------|--------------:|------------:|---------:|--------:|-------------:|-----------:|--------:|-------:|
| COAST |       189.149 |    1248.02  |    4.307 |  -0.157 |      194.433 |   1290.61  |   3.945 | -0.179 |
| EAST  |      -122.082 |     189.163 |   10.658 |  -0.052 |     -128.796 |    160.281 |   4.518 | -0.078 |
| FWEST |        14.102 |     292.475 |    4.154 |  -0.011 |       30.294 |    193.755 |  33.274 | -0.011 |
| NCENT |      -346.309 |    1324.4   |    4.677 |  -0.099 |     -359.541 |   1346.46  |   3.684 | -0.111 |
| NORTH |      -306.03  |     172.62  |    4.849 |  -0.147 |     -320.472 |    121.71  |  10.646 | -0.049 |
| SCENT |      -172.373 |     672.783 |    4.098 |  -0.108 |     -174.246 |    651.548 |   4.325 | -0.109 |
| SOUTH |       -18.046 |     249.919 |    4.792 |  -0.105 |      -15.409 |    228.42  |   6.602 | -0.109 |
| WEST  |      -121.749 |     133.896 |    8.272 |   0.007 |     -125.378 |    107.001 |  13.329 | -0.012 |

Plain sampling, n = 100000 samples, seed 20261950 (np.random.default_rng, same normals as the θ0 run: common random numbers), 100430 LP solves (MonitoredOPF), wall 765 s with 4 workers. Thresholds c = θ0 0.9 quantiles of the capped price. Prices min(LMP, VOLL), $/MWh; P unitless.

| statistic | raw pooled ± se | raw - Q0 (paired, same n) ± se | Q0 (n) ± se | Q0 (100000) ± se | nested mean ± se |
|---|---|---|---|---|---|
| E[λ7293] | 318.5 ± 2.4 | 34.7 ± 1.2 | 283.8 ± 2 | 283.8 ± 2 | 381.9 ± 3 |
| E[λ7049] | 120.7 ± 1.8 | 24.9 ± 0.69 | 95.78 ± 1.5 | 95.78 ± 1.5 | 171.1 ± 2.3 |
| E[λ7337] | 171.1 ± 2.3 | 31.8 ± 1 | 139.3 ± 1.9 | 139.3 ± 1.9 | 230.2 ± 2.9 |
| E[λ6320] | 154.6 ± 2.3 | 32.4 ± 1.1 | 122.1 ± 2 | 122.1 ± 2 | 216.7 ± 2.9 |
| P(λ7293>235.42) | 0.1113 ± 0.00099 | 0.0114 ± 0.00041 | 0.09982 ± 0.00095 | 0.09982 ± 0.00095 | 0.1216 ± 0.0018 |
| P(λ7049>38.53) | 0.1176 ± 0.001 | 0.0177 ± 0.00043 | 0.09994 ± 0.00095 | 0.09994 ± 0.00095 | 0.1485 ± 0.0015 |
| P(λ7337>65.05) | 0.1144 ± 0.001 | 0.0145 ± 0.00041 | 0.09996 ± 0.00095 | 0.09996 ± 0.00095 | 0.1287 ± 0.0013 |
| P(λ6320>44.24) | 0.1123 ± 0.001 | 0.0123 ± 0.00038 | 0.1 ± 0.00095 | 0.1 ± 0.00095 | 0.1388 ± 0.0018 |
| P(shed) | 0.02503 ± 0.00049 | 0.00688 ± 0.00026 | 0.01815 ± 0.00042 | 0.01815 ± 0.00042 | 0.03889 ± 0.00063 |

OPF solves: raw pooled 100430 (LP, 100000 samples); Q0 100000 samples (100562 LP solves); nested 1316990 solves (stratified, 2000 theta draws + the θ0 run).
