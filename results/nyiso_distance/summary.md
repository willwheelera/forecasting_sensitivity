# Error correlation against distance: nyiso zones

Feasibility check (experiments/distance.py). Errors: nyiso day-ahead zonal load forecast errors, MW, 2005-03 to 2026-02. Seeds: month bootstrap 20261113, sampling correlations 20261114, year bootstrap 20261115, Mantel permutations 20261116. Replicates: month bootstrap 400, year bootstrap 400, 1-day bootstrap 200 per month-year cell, 9999 permutations. No OPF solves.

## Zone coordinates (approximate)

Each zone is a single point, its load centre (zone_coords in experiments/dataset.py; csv in data/).

| zone | lat | lon |
|---|---|---|
| CAPITL | 42.653 | -73.756 |
| CENTRL | 43.048 | -76.147 |
| DUNWOD | 40.931 | -73.899 |
| GENESE | 43.157 | -77.616 |
| HUDVL | 41.700 | -73.921 |
| LONGIL | 40.768 | -73.525 |
| MHKVL | 43.100 | -75.233 |
| MILLWD | 41.193 | -73.794 |
| NORTH | 44.699 | -73.453 |
| NYC | 40.713 | -74.006 |
| WEST | 42.886 | -78.878 |

Great-circle distances between the 55 pairs: min 26 km (DUNWOD|NYC), median 265 km, max 502 km (LONGIL|WEST).

## 1. Pair correlation against distance

Kinds: hourly = Pearson correlation of hourly errors over the whole record (se: month bootstrap); within_month = mean over month-year cells of the within-cell correlation rho (se: over years; the within-cell sampling se is smaller still); dep_b, dep_log_s = between-zone correlation of the month-year departures of b and log_s, net of sampling noise (se: year bootstrap; fits weighted by 1/se^2).

| kind | pairs | corr: min / median / max | rms se | Mantel r (corr vs km) | permutation p |
|---|---|---|---|---|---|
| hourly | 55 | 0.02 / 0.28 / 0.68 | 0.015 | -0.78 | 0.0001 |
| within_month | 55 | 0.09 / 0.31 / 0.64 | 0.017 | -0.77 | 0.0001 |
| dep_b | 55 | -0.65 / 0.07 / 0.81 | 0.212 | -0.13 | 0.3578 |
| dep_log_s | 55 | -0.51 / 0.23 / 0.94 | 0.209 | -0.44 | 0.0086 |

within_month within-cell sampling se (rms): 0.0080.

Fits. M1: c(d) = c0 exp(-d/L); M2: c(d) = c0 + c1 exp(-d/L); d in km. se_ols treats the 55 pairs as independent with iid residuals; se_jk is the leave-one-zone-out jackknife (zones share pairs, so this is the one to use); se_boot is sampling noise only (month or year bootstrap, refitted). jk range: the 11 leave-one-zone-out estimates. R^2 = 1 - SS_res / SS_tot (weighted for departures); resid sd = rms residual against rms se, the sampling se of a pair correlation.

| kind | model | param | value | se_ols | se_jk | se_boot | jk range | R^2 | resid sd | rms se |
|---|---|---|---|---|---|---|---|---|---|---|
| hourly | M1 | c0 | 0.605 | 0.041 | 0.11 | 0.017 | 0.574 to 0.707 | 0.62 | 0.100 | 0.015 |
| hourly | M1 | L | 335 | 39 | 1.1e+02 | 16 | 289 to 434 | 0.62 | 0.100 | 0.015 |
| hourly | M2 | c0 | 1.1e-12 | 0.19 | 0.037 | 0.00045 | 4.05e-15 to 0.0365 | 0.62 | 0.100 | 0.015 |
| hourly | M2 | c1 | 0.605 | 0.15 | 0.098 | 0.017 | 0.574 to 0.684 | 0.62 | 0.100 | 0.015 |
| hourly | M2 | L | 335 | 2.1e+02 | 1.3e+02 | 16 | 256 to 434 | 0.62 | 0.100 | 0.015 |
| within_month | M1 | c0 | 0.585 | 0.037 | 0.099 | nan | 0.562 to 0.671 | 0.59 | 0.095 | 0.017 |
| within_month | M1 | L | 422 | 53 | 1.5e+02 | nan | 366 to 559 | 0.59 | 0.095 | 0.017 |
| within_month | M2 | c0 | 1.04e-15 | 0.28 | 4.3e-12 | nan | 5.59e-18 to 3.75e-12 | 0.59 | 0.095 | 0.017 |
| within_month | M2 | c1 | 0.585 | 0.25 | 0.099 | nan | 0.562 to 0.671 | 0.59 | 0.095 | 0.017 |
| within_month | M2 | L | 422 | 3.5e+02 | 1.5e+02 | nan | 366 to 559 | 0.59 | 0.095 | 0.017 |
| dep_b | M1 | c0 | 0.531 | 0.18 | 0.46 | 0.11 | 0.186 to 0.711 | 0.11 | 0.341 | 0.212 |
| dep_b | M1 | L | 255 | 1.3e+02 | 3.9e+02 | 1.2e+02 | 186 to 665 | 0.11 | 0.341 | 0.212 |
| dep_b | M2 | c0 | 9.75e-14 | 0.41 | 1.2e-12 | 0.009 | 6.45e-26 to 1.18e-12 | 0.11 | 0.341 | 0.212 |
| dep_b | M2 | c1 | 0.531 | 0.28 | 0.46 | 0.11 | 0.186 to 0.711 | 0.11 | 0.341 | 0.212 |
| dep_b | M2 | L | 255 | 4.9e+02 | 3.9e+02 | 1.2e+02 | 186 to 666 | 0.11 | 0.341 | 0.212 |
| dep_log_s | M1 | c0 | 0.872 | 0.15 | 0.23 | 0.11 | 0.704 to 0.971 | 0.41 | 0.319 | 0.209 |
| dep_log_s | M1 | L | 151 | 43 | 1.5e+02 | 45 | 122 to 291 | 0.41 | 0.319 | 0.209 |
| dep_log_s | M2 | c0 | 1.06e-14 | 0.14 | 0.2 | 0.015 | 5.88e-21 to 0.22 | 0.41 | 0.319 | 0.209 |
| dep_log_s | M2 | c1 | 0.872 | 0.16 | 0.27 | 0.11 | 0.641 to 0.971 | 0.41 | 0.319 | 0.209 |
| dep_log_s | M2 | L | 151 | 95 | 86 | 42 | 99.7 to 192 | 0.41 | 0.319 | 0.209 |

### Which pairs drive the fit (hourly, M1)

Largest residuals:

| pair | km | corr | fit | residual |
|---|---|---|---|---|
| DUNWOD|MILLWD | 30 | 0.26 | 0.55 | -0.30 |
| CENTRL|GENESE | 120 | 0.64 | 0.42 | +0.21 |
| CAPITL|NORTH | 229 | 0.13 | 0.31 | -0.17 |
| MHKVL|NORTH | 228 | 0.13 | 0.31 | -0.17 |
| CAPITL|CENTRL | 200 | 0.51 | 0.33 | +0.17 |
| HUDVL|NORTH | 336 | 0.06 | 0.22 | -0.16 |

| refit without | c0 | L (km) | R^2 |
|---|---|---|---|
| nothing | 0.605 | 335 | 0.62 |
| DUNWOD|MILLWD | 0.649 | 307 | 0.69 |
| pairs < 60 km | 0.712 | 279 | 0.63 |
| all NORTH pairs | 0.576 | 434 | 0.63 |
| all MILLWD pairs | 0.707 | 289 | 0.72 |
| all DUNWOD pairs | 0.636 | 320 | 0.62 |

rms M1 residual of each zone's 10 pairs (hourly): CAPITL 0.108, CENTRL 0.110, DUNWOD 0.112, GENESE 0.101, HUDVL 0.090, LONGIL 0.083, MHKVL 0.073, MILLWD 0.117, NORTH 0.134, NYC 0.087, WEST 0.057.

## Per-zone bias

Whole record (results/<dataset>_errors stats, day bootstrap se). b = bias / sd (dimensionless); bias % of the zone's mean load.

| zone | b = bias / sd | bias % of load |
|---|---|---|
| CAPITL | 0.72 ± 0.01 | 3.07 ± 0.03 |
| CENTRL | 1.24 ± 0.01 | 4.73 ± 0.03 |
| DUNWOD | 0.37 ± 0.01 | 1.98 ± 0.05 |
| GENESE | 0.83 ± 0.01 | 3.61 ± 0.04 |
| HUDVL | 0.83 ± 0.01 | 4.15 ± 0.04 |
| LONGIL | 0.20 ± 0.01 | 1.03 ± 0.04 |
| MHKVL | 2.00 ± 0.01 | 12.64 ± 0.06 |
| MILLWD | 0.47 ± 0.01 | 3.97 ± 0.08 |
| NORTH | 0.18 ± 0.01 | 0.79 ± 0.04 |
| NYC | 0.11 ± 0.01 | 0.37 ± 0.03 |
| WEST | 0.65 ± 0.01 | 2.36 ± 0.03 |

Between-zone sd of b: 0.55 (without MHKVL 0.36); range 0.11 to 2.00; rms se 0.01. For scale, the year-to-year sd of a zone's monthly b (sigma_yr, departure_corr.parquet) is 0.29 for the median zone, 0.40 rms over zones.
Is b spatially smooth? Mantel r between |b_i - b_j| and distance: -0.01 (p = 0.964, seed 20261117).

## 2. case118 geography

data/pglib/pglib_opf_case118_ieee.m: every bus has area 1 and zone 1 (no division), and the file carries no coordinates or bus names. Its description of the system, quoted in full: "Power flow data for IEEE 118 bus test case.", "Converted from IEEE CDF file from: http://www.ee.washington.edu/research/pstca/", and the CDF header "08/25/93 UW ARCHIVE 100.0 1961 W IEEE 118 Bus Test Case". Nothing in the file says which utility or region it represents. baseKV: 106 buses at 138 kV, 11 at 345 kV, 1 at 161 kV; 186 branches, 11 of them transformers.

Distances between the 99 load buses (4851 pairs), min / 10% / median / 90% / max:

| distance | unit | min / p10 / median / p90 / max |
|---|---|---|
| hops | branches | 1 / 3 / 6 / 10 / 14 |
| xpath | p.u. reactance | 0.00955 / 0.233 / 0.533 / 0.889 / 1.27 |
| thevenin | p.u. (Z_ii + Z_jj - 2 Z_ij) | 0.00805 / 0.106 / 0.212 / 0.333 / 0.577 |
| km_implied | km (x at 0.4 ohm/km) | 3.8 / 126 / 390 / 709 / 1.02e+03 |

Implied line lengths (175 lines, transformers excluded), km: 3.8 / 17.6 / 47.6 / 109 / 293. Rank correlation between distance measures over pairs: hops-thevenin 0.83, hops-km_implied 0.91, thevenin-km_implied 0.79.

Mappings to km. NYISO span = largest zone-centre distance = 502 km; median implied line length = 48 km. Correlation matrix over the 99 load buses from the fitted hourly and within-month decays (diagonal 1): minimum eigenvalue (must be > 0) and mean off-diagonal.

| mapping | median km | max km | decay | min eigenvalue | mean off-diagonal |
|---|---|---|---|---|---|
| A hops scaled to NYISO span | 215 | 502 | hourly M1 | 0.344 | 0.32 |
| A hops scaled to NYISO span | 215 | 502 | hourly M2 | 0.344 | 0.32 |
| A hops scaled to NYISO span | 215 | 502 | within_month M1 | 0.361 | 0.35 |
| A hops scaled to NYISO span | 215 | 502 | within_month M2 | 0.361 | 0.35 |
| B hops x median implied line | 286 | 667 | hourly M1 | 0.356 | 0.26 |
| B hops x median implied line | 286 | 667 | hourly M2 | 0.356 | 0.26 |
| B hops x median implied line | 286 | 667 | within_month M1 | 0.367 | 0.30 |
| B hops x median implied line | 286 | 667 | within_month M2 | 0.367 | 0.30 |
| C Thevenin scaled to NYISO span | 185 | 502 | hourly M1 | 0.406 | 0.35 |
| C Thevenin scaled to NYISO span | 185 | 502 | hourly M2 | 0.406 | 0.35 |
| C Thevenin scaled to NYISO span | 185 | 502 | within_month M1 | 0.423 | 0.38 |
| C Thevenin scaled to NYISO span | 185 | 502 | within_month M2 | 0.423 | 0.38 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | hourly M1 | 0.389 | 0.22 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | hourly M2 | 0.389 | 0.22 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | within_month M1 | 0.405 | 0.25 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | within_month M2 | 0.405 | 0.25 |

The kernel exp(-d/L) alone (c0 = 1, hourly M1 L), minimum eigenvalue: A -0.0843, B -0.0645, C 0.018, D -0.0102. Thevenin distance is a squared Euclidean distance (Z_ii + Z_jj - 2 Z_ij = |Z^1/2 (e_i - e_j)|^2), so exp(-d/L) of it is positive definite for every L; shortest-path distances (A, B, D) carry no such guarantee, and with c0 < 1 the nugget 1 - c0 is what keeps the matrix positive definite.

Weaknesses of each mapping:

| mapping | weakness |
|---|---|
| A hops scaled to span | assumes case118 covers an area as large as New York State (nothing says so); every branch counts the same length; exp kernel alone not positive definite |
| B hops x median line | line length rests on the assumed 0.4 ohm/km; every branch the same length; reaches beyond the fitted 502 km (extrapolation); kernel alone not positive definite |
| C Thevenin scaled to span | same arbitrary scale as A; measures network strength, not weather geography (the 345 kV backbone and parallel paths pull distant buses together); positive definite for any L |
| D implied km | rests on the assumed 0.4 ohm/km; a path along lines is longer than the straight line the NYISO fit uses; transformers 0 km; diameter about twice the fitted range (extrapolation); kernel alone not positive definite |

Common to all: the decay is fitted between zone aggregates of 300-5800 MW. A bus's error carries idiosyncratic noise that a zone sum averages out, so correlations between single buses would be lower than c(d), and c0 (the limit as d -> 0) is a zone-level number, not the correlation of two nearby buses.

## 3. Shape near d = 0 and size attenuation (hourly correlations)

Model: a zone's error = smooth part (sd proportional to load, correlation c(d) between zones) + local noise independent between zones (variance proportional to load^(2 - beta), beta = 1 baseline). Then rho_ij = c(d_ij) a_i a_j, a_i^2 = 1 / (1 + (kappa / L_i)^beta), L_i the zone's mean load (MW): CAPITL 1343, CENTRL 1828, DUNWOD 688, GENESE 1125, HUDVL 1131, LONGIL 2445, MHKVL 883, MILLWD 322, NORTH 624, NYC 5972, WEST 1769. c(d) = c0 r(d/L) with shapes exponential exp(-h), gaussian exp(-h^2), matern32 (1 + sqrt3 h) exp(-sqrt3 h), matern52 (1 + sqrt5 h + 5h^2/3) exp(-sqrt5 h); variants: dist (c0 free, no size term), size1 (c(0) = 1, kappa), size_c0 (c0 free, kappa), size_beta (c(0) = 1, kappa, beta free). Least squares over the 55 pairs. CV: leave-one-zone-out, each zone's 10 pairs predicted from a fit to the other 45; rms over the 110 held-out predictions; delta = mean over the 11 folds of the held-out sum of squares minus that of exponential/dist, ± se over folds (folds share pairs, so the se is rough). Parameter ± = jackknife se over the 11 folds.

| shape | variant | c0 | L (km) | kappa (MW) | beta | in-sample rms | CV rms | delta CV SS vs exp/dist |
|---|---|---|---|---|---|---|---|---|
| exponential | dist | 0.61 ± 0.11 | 335 ± 114 | - | - | 0.0997 | 0.1142 | +0.0000 ± 0.0000 |
| gaussian | dist | 0.49 ± 0.06 | 373 ± 77 | - | - | 0.1013 | 0.1147 | +0.0013 ± 0.0123 |
| matern32 | dist | 0.53 ± 0.08 | 294 ± 72 | - | - | 0.0983 | 0.1118 | -0.0053 ± 0.0062 |
| matern52 | dist | 0.51 ± 0.07 | 282 ± 64 | - | - | 0.0989 | 0.1123 | -0.0043 ± 0.0084 |
| exponential | size1 | 1 | 326 ± 57 | 672 ± 115 | 1 | 0.0762 | 0.0832 | -0.0611 ± 0.0189 |
| gaussian | size1 | 1 | 369 ± 53 | 1129 ± 186 | 1 | 0.0831 | 0.0918 | -0.0461 ± 0.0237 |
| matern32 | size1 | 1 | 286 ± 40 | 960 ± 128 | 1 | 0.0773 | 0.0843 | -0.0592 ± 0.0218 |
| matern52 | size1 | 1 | 276 ± 38 | 1025 ± 145 | 1 | 0.0789 | 0.0863 | -0.0558 ± 0.0225 |
| exponential | size_c0 | 1.00 ± 0.12 | 326 ± 72 | 667 ± 221 | 1 | 0.0762 | 0.0849 | -0.0582 ± 0.0180 |
| gaussian | size_c0 | 0.82 ± 0.21 | 374 ± 61 | 708 ± 481 | 1 | 0.0811 | 0.0933 | -0.0432 ± 0.0220 |
| matern32 | size_c0 | 0.87 ± 0.18 | 291 ± 50 | 685 ± 358 | 1 | 0.0762 | 0.0864 | -0.0557 ± 0.0201 |
| matern52 | size_c0 | 0.85 ± 0.19 | 281 ± 47 | 692 ± 401 | 1 | 0.0774 | 0.0882 | -0.0525 ± 0.0208 |
| exponential | size_beta | 1 | 308 ± 72 | 677 ± 135 | 1.34 ± 1.60 | 0.0749 | 0.0964 | -0.0373 ± 0.0139 |
| gaussian | size_beta | 1 | 374 ± 61 | 1170 ± 220 | 0.81 ± 0.32 | 0.0822 | 0.0938 | -0.0423 ± 0.0220 |
| matern32 | size_beta | 1 | 289 ± 51 | 968 ± 140 | 0.92 ± 0.39 | 0.0772 | 0.0877 | -0.0534 ± 0.0204 |
| matern52 | size_beta | 1 | 280 ± 47 | 1043 ± 164 | 0.87 ± 0.35 | 0.0786 | 0.0892 | -0.0507 ± 0.0210 |

Distance-only fits at d = 0 and at the nearest pair (26 km): exponential 0.61 / 0.56; gaussian 0.49 / 0.49; matern32 0.53 / 0.52; matern52 0.51 / 0.51. Sampling se of one pair correlation: about 0.02.

Residuals of the exponential distance-only fit against log L_i + log L_j: r = 0.53, permutation p = 0.045 (zone loads permuted among zones, 9999 permutations, seed 20261118). Mean residual of each zone's 10 pairs:

| zone | mean load (MW) | mean residual |
|---|---|---|
| MILLWD | 322 | -0.081 |
| NORTH | 624 | -0.124 |
| DUNWOD | 688 | -0.031 |
| MHKVL | 883 | -0.040 |
| GENESE | 1125 | +0.063 |
| HUDVL | 1131 | +0.040 |
| CAPITL | 1343 | +0.035 |
| WEST | 1769 | +0.045 |
| CENTRL | 1828 | +0.050 |
| LONGIL | 2445 | +0.026 |
| NYC | 5972 | +0.010 |

Cross-check from the zones' error sd (MW) alone: fitting sd^2 = s^2 L^2 + n^2 L (in log sd) gives kappa = n^2 / s^2 = 1370 MW. This uses no correlations, and the zones' relative sd differs for reasons other than size (MHKVL), so it is a rough check only.

Model with the smallest CV rms among the size variants: exponential / size1 (CV rms 0.0832; exponential / dist 0.1142).

exponential / size1: a at a 42.8 MW bus (case118 mean) = 0.24 (kappa ± 1 jackknife se: 0.23 to 0.27); across the 99 bus loads (2-277 MW) a = 0.05 to 0.54, median 0.22. Two buses 0 km apart at 42.8 MW would correlate at 0.06.
matern32 / size1 (flat at 0): a at a 42.8 MW bus (case118 mean) = 0.21 (kappa ± 1 jackknife se: 0.19 to 0.22); across the 99 bus loads (2-277 MW) a = 0.05 to 0.47, median 0.18. Two buses 0 km apart at 42.8 MW would correlate at 0.04.

kappa is fitted on zones of 322-5972 MW and applied to buses of 2-277 MW, an extrapolation: a^2 = 1 / (1 + kappa / L) assumes a bus's local noise per MW equals a zone's, and that the smooth part's sd stays proportional to load.

Bus correlation matrix over the 99 load buses: C_ij = c(d_ij) a_i a_j, diagonal 1, d = Thevenin distance scaled so the largest load-bus distance equals the scale; a_i from the bus's Pd (MW). The scale range comes from the statement that case118 approximates the AEP system in the US Midwest (1962, TAMU test-case page, as quoted by the user); the end points are my great-circle distances between cities in AEP's operating area, approximate and not checked against a 1962 service map. Total-error ratio = sd of the summed bus errors over its value with independent buses, equal per-bus sd (independent 1, fully correlated sqrt(99) = 9.95).

| model | scale | mean off-diagonal | min eigenvalue | total-error sd ratio |
|---|---|---|---|---|
| chosen exponential/size1 | 330 km | 0.035 | 0.754 | 2.11 |
| chosen exponential/size1 | 502 km | 0.030 | 0.767 | 1.98 |
| chosen exponential/size1 | 730 km | 0.024 | 0.781 | 1.83 |
| matern32/size1 (flat at 0) | 330 km | 0.030 | 0.794 | 1.99 |
| matern32/size1 (flat at 0) | 502 km | 0.026 | 0.800 | 1.87 |
| matern32/size1 (flat at 0) | 730 km | 0.020 | 0.808 | 1.72 |
| exponential/dist (no size term) | 330 km | 0.422 | 0.402 | 6.51 |
| exponential/dist (no size term) | 502 km | 0.353 | 0.406 | 5.97 |
| exponential/dist (no size term) | 730 km | 0.281 | 0.411 | 5.34 |

Scales: 330 km: Columbus OH - South Bend IN, if the case covers only the Ohio-Indiana core; 502 km: NYISO span; 730 km: South Bend IN - Roanoke VA, the full Indiana-to-Virginia spread.

## 4. Season-dependent c(d) (within_month correlations)

Is a separate c(d) per season worth it? Data: within-month rho (params.parquet, as kind within_month in section 1), averaged over the months of each meteorological season (DJF, MAM, JJA, SON) and then over the 21 season-years 2005..2025 (labelled as in params: DJF of year y is Dec y, Jan-Feb y+1), per pair: 55 pairs x 4 seasons. Fit in rho (not Fisher z), unweighted least squares, M1 c(d) = c0 exp(-d/L), d in km. Models: A pooled (one c0, L); B c0 per season, shared L; C (c0, L) per season. No randomness (no seed used).

In-sample fits (se: leave-one-zone-out jackknife; R^2 over all pair-season means pooled, 1 - SS_res / SS_tot about the grand mean; L at bound: 1 if the full-data fit has L at 1 or 1e5 km).

| model | season | c0 | L (km) | L at bound | R^2 |
|---|---|---|---|---|---|
| A | DJF | 0.585 +- 0.099 | 422 +- 147 | 0 | 0.507 |
| A | MAM | 0.585 +- 0.099 | 422 +- 147 | 0 | 0.507 |
| A | JJA | 0.585 +- 0.099 | 422 +- 147 | 0 | 0.507 |
| A | SON | 0.585 +- 0.099 | 422 +- 147 | 0 | 0.507 |
| B | DJF | 0.636 +- 0.124 | 422 +- 146 | 0 | 0.528 |
| B | MAM | 0.556 +- 0.116 | 422 +- 146 | 0 | 0.528 |
| B | JJA | 0.608 +- 0.065 | 422 +- 146 | 0 | 0.528 |
| B | SON | 0.541 +- 0.094 | 422 +- 146 | 0 | 0.528 |
| C | DJF | 0.558 +- 0.120 | 614 +- 378 | 0 | 0.583 |
| C | MAM | 0.511 +- 0.120 | 530 +- 276 | 0 | 0.583 |
| C | JJA | 0.761 +- 0.061 | 266 +- 42 | 0 | 0.583 |
| C | SON | 0.543 +- 0.108 | 418 +- 154 | 0 | 0.583 |

Failed fits (nan) and fits with L at a bound, over the folds: leave-one-year-out 21 folds; leave-one-zone-out 11 fits (these give the jackknife se above); per-pair fits 55. Folds where any model fails are left out of all three models' scores.

| scheme | model | failed | L at bound |
|---|---|---|---|
| year | A | 0 | 0 |
| year | B | 0 | 0 |
| year | C | 0 | 0 |
| zone_loo | A | 0 | 0 |
| zone_loo | B | 0 | 0 |
| zone_loo | C | 0 | 0 |
| zone | A | 0 | 0 |
| zone | B | 0 | 0 |
| zone | C | 0 | 0 |

Out-of-sample prediction of the pair-season cell means; MSE = mean over pairs and seasons of the squared error, units rho^2. Differences are paired over held-out units; se = sd of the paired differences / sqrt(units). '% of reducible' = change / (MSE of the second-named model - floor), negative = improvement.

leave-one-season-year-out (hold out all four seasons of one year; fit on the other years' pair-season means): 21 of 21 years scored. Floor 1 = mean sampling variance of the held-out cell means (within-cell se only). Floor 2 = floor 1 + between-year variance of a cell, max(var over years of the cell - mean sampling variance, 0), averaged over cells: real year-to-year variation of rho that no model of the mean can predict.

| model | MSE | se | MSE - floor 1 (sampling) | MSE - floor 2 (sampling + between-year) |
|---|---|---|---|---|
| A | 0.02560 | 0.00116 | 0.02019 | 0.01219 |
| B | 0.02520 | 0.00117 | 0.01980 | 0.01179 |
| C | 0.02385 | 0.00109 | 0.01845 | 0.01044 |
Floors: floor 1 (sampling) 0.00540; floor 2 (sampling + between-year) 0.01341.

| difference | MSE change | se | % of reducible, floor 1 (sampling) | % of reducible, floor 2 (sampling + between-year) |
|---|---|---|---|---|
| B - A | -0.00040 | 0.00022 | -2.0% | -3.3% |
| C - A | -0.00175 | 0.00034 | -8.7% | -14.3% |
| C - B | -0.00135 | 0.00024 | -6.8% | -11.4% |

leave-one-zone-out, scored per pair: each pair's prediction comes from a fit that drops both its zones (the average of its two leave-one-zone-out predictions if fewer than 8 pairs remain); targets are the all-year pair-season means; floor = their sampling variance; 55 of 55 pairs scored. Pairs share zones, so the se (over pairs) may still be somewhat optimistic.

| model | MSE | se | MSE - floor 1 (sampling) |
|---|---|---|---|
| A | 0.01871 | 0.00362 | 0.01845 |
| B | 0.01919 | 0.00383 | 0.01894 |
| C | 0.01765 | 0.00354 | 0.01740 |
Floors: floor 1 (sampling) 0.00026.

| difference | MSE change | se | % of reducible, floor 1 (sampling) |
|---|---|---|---|
| B - A | +0.00048 | 0.00029 | +2.6% |
| C - A | -0.00106 | 0.00037 | -5.7% |
| C - B | -0.00154 | 0.00056 | -8.1% |

### 4.1 Which seasons can share a curve?

All 15 set partitions of {DJF, MAM, JJA, SON}; the seasons in a group share one (c0, L), fitted to all their pair-season cells (M1, unweighted, as above). One group = model A, four singleton groups = model C. Same two CV schemes. Each distinct group is fitted once per fold and the partitions are assembled from those fits. A fold is dropped from every partition if any partition's fit fails there (counts below), so the unit count can differ from the three-model tables above; on the units both share, A and C reproduce those tables exactly. MSE in rho^2; differences are paired over held-out units, se = sd / sqrt(units); params = 2 x groups. 'Simplest' = fewest groups among partitions whose MSE exceeds the best's by at most 1 paired se (ties: lower MSE). Choosing the best of 15 on the same CV scores inflates the apparent gain over A, so the gain of the chosen partition is optimistic.

Scheme: leave-one-year-out: 21 of 21 units scored (0 folds dropped because some partition's fit failed there).

| rank | partition | groups | params | MSE | se | vs A (se) | vs best (se) | failed fits | L at bound | selected |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | 6 | 0.02384 | 0.00111 | -0.00175 (0.00033) | +0.00000 (0.00000) | 0 | 0 | best, simplest within 1 se |
| 2 | each (C) | 4 | 8 | 0.02385 | 0.00109 | -0.00175 (0.00034) | +0.00001 (0.00007) | 0 | 0 |  |
| 3 | DJF+MAM \| JJA \| SON | 3 | 6 | 0.02411 | 0.00106 | -0.00149 (0.00031) | +0.00027 (0.00024) | 0 | 0 |  |
| 4 | JJA \| rest | 2 | 4 | 0.02437 | 0.00107 | -0.00122 (0.00023) | +0.00053 (0.00022) | 0 | 0 |  |
| 5 | DJF+SON \| MAM \| JJA | 3 | 6 | 0.02438 | 0.00108 | -0.00122 (0.00024) | +0.00054 (0.00019) | 0 | 0 |  |
| 6 | JJA+SON \| DJF \| MAM | 3 | 6 | 0.02445 | 0.00115 | -0.00115 (0.00025) | +0.00061 (0.00018) | 0 | 0 |  |
| 7 | DJF+MAM \| JJA+SON | 2 | 4 | 0.02471 | 0.00112 | -0.00088 (0.00022) | +0.00087 (0.00030) | 0 | 0 |  |
| 8 | MAM+JJA \| DJF \| SON | 3 | 6 | 0.02477 | 0.00116 | -0.00083 (0.00024) | +0.00093 (0.00019) | 0 | 0 |  |
| 9 | DJF \| rest | 2 | 4 | 0.02486 | 0.00119 | -0.00074 (0.00021) | +0.00101 (0.00022) | 0 | 0 |  |
| 10 | DJF+JJA \| MAM+SON | 2 | 4 | 0.02505 | 0.00113 | -0.00054 (0.00021) | +0.00121 (0.00022) | 0 | 0 |  |
| 11 | DJF+JJA \| MAM \| SON | 3 | 6 | 0.02506 | 0.00112 | -0.00054 (0.00022) | +0.00122 (0.00022) | 0 | 0 |  |
| 12 | DJF+SON \| MAM+JJA | 2 | 4 | 0.02530 | 0.00116 | -0.00030 (0.00011) | +0.00146 (0.00028) | 0 | 0 |  |
| 13 | MAM \| rest | 2 | 4 | 0.02541 | 0.00114 | -0.00019 (0.00010) | +0.00157 (0.00030) | 0 | 0 |  |
| 14 | SON \| rest | 2 | 4 | 0.02543 | 0.00113 | -0.00017 (0.00016) | +0.00159 (0.00031) | 0 | 0 |  |
| 15 | all (A) | 1 | 2 | 0.02560 | 0.00116 | +0.00000 (0.00000) | +0.00175 (0.00033) | 0 | 0 |  |

Scheme: leave-both-zones-out per pair: 55 of 55 units scored (0 folds dropped because some partition's fit failed there).

| rank | partition | groups | params | MSE | se | vs A (se) | vs best (se) | failed fits | L at bound | selected |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | 6 | 0.01763 | 0.00353 | -0.00108 (0.00037) | +0.00000 (0.00000) | 0 | 0 | best, simplest within 1 se |
| 2 | each (C) | 4 | 8 | 0.01765 | 0.00354 | -0.00106 (0.00037) | +0.00002 (0.00003) | 0 | 0 |  |
| 3 | DJF+MAM \| JJA \| SON | 3 | 6 | 0.01792 | 0.00353 | -0.00079 (0.00036) | +0.00029 (0.00007) | 0 | 0 |  |
| 4 | JJA+SON \| DJF \| MAM | 3 | 6 | 0.01808 | 0.00365 | -0.00063 (0.00025) | +0.00045 (0.00022) | 0 | 0 |  |
| 5 | DJF+SON \| MAM \| JJA | 3 | 6 | 0.01809 | 0.00349 | -0.00062 (0.00037) | +0.00046 (0.00011) | 0 | 0 |  |
| 6 | MAM+JJA \| DJF \| SON | 3 | 6 | 0.01810 | 0.00366 | -0.00061 (0.00019) | +0.00047 (0.00030) | 0 | 0 |  |
| 7 | JJA \| rest | 2 | 4 | 0.01811 | 0.00349 | -0.00060 (0.00036) | +0.00048 (0.00011) | 0 | 0 |  |
| 8 | DJF \| rest | 2 | 4 | 0.01822 | 0.00368 | -0.00049 (0.00019) | +0.00058 (0.00033) | 0 | 0 |  |
| 9 | DJF+JJA \| MAM+SON | 2 | 4 | 0.01823 | 0.00355 | -0.00048 (0.00016) | +0.00059 (0.00030) | 0 | 0 |  |
| 10 | DJF+JJA \| MAM \| SON | 3 | 6 | 0.01825 | 0.00355 | -0.00046 (0.00015) | +0.00062 (0.00029) | 0 | 0 |  |
| 11 | DJF+MAM \| JJA+SON | 2 | 4 | 0.01835 | 0.00363 | -0.00036 (0.00023) | +0.00072 (0.00022) | 0 | 0 |  |
| 12 | SON \| rest | 2 | 4 | 0.01850 | 0.00361 | -0.00021 (0.00005) | +0.00087 (0.00037) | 0 | 0 |  |
| 13 | DJF+SON \| MAM+JJA | 2 | 4 | 0.01854 | 0.00361 | -0.00017 (0.00010) | +0.00091 (0.00028) | 0 | 0 |  |
| 14 | MAM \| rest | 2 | 4 | 0.01862 | 0.00358 | -0.00009 (0.00009) | +0.00099 (0.00031) | 0 | 0 |  |
| 15 | all (A) | 1 | 2 | 0.01871 | 0.00362 | +0.00000 (0.00000) | +0.00108 (0.00037) | 0 | 0 |  |

Parameters of the simplest-within-1-se partition of each scheme (full-data fit; se: leave-one-zone-out jackknife). The partition was chosen using the same data, so the jackknife se is conditional on that choice and optimistic.

| scheme | group | c0 | L (km) |
|---|---|---|---|
| year: MAM+SON \| DJF \| JJA | DJF | 0.558 +- 0.120 | 614 +- 378 |
| year: MAM+SON \| DJF \| JJA | MAM+SON | 0.526 +- 0.112 | 470 +- 204 |
| year: MAM+SON \| DJF \| JJA | JJA | 0.761 +- 0.061 | 266 +- 42 |
| zone: MAM+SON \| DJF \| JJA | DJF | 0.558 +- 0.120 | 614 +- 378 |
| zone: MAM+SON \| DJF \| JJA | MAM+SON | 0.526 +- 0.112 | 470 +- 204 |
| zone: MAM+SON \| DJF \| JJA | JJA | 0.761 +- 0.061 | 266 +- 42 |

### 4.2 Month-level scoring incl. warm/cold halves

Warm/cold halves cannot be season partitions, so every grouping is rescored on common targets: cells are pair x calendar month x season-year (rho and sampling variance V = se^2 from params.parquet; 13860 finite cells of 13860; months removed by EXCLUDE are absent, e.g. ERCOT 2021-02). A grouping maps the 12 months to groups sharing one (c0, L), fitted to the group's month cells. The 15 season partitions are the groupings with DJF = Dec-Feb etc.; W1 = Apr-Sep | Oct-Mar (centred on 1 July), W2 = May-Oct | Nov-Apr (centred on 1 August), bracketing 15 April - 15 October. Year scheme: leave-one-season-year-out, targets the held-out year's pair-month cells. Zone scheme: leave-both-zones-out per pair, targets the pair x month means over all years. MSE in rho^2; differences paired over held-out units, se = sd / sqrt(units); 'simplest' as in 4.1. Choosing among 17 on the same scores is optimistic. Scores here are not comparable to 4.1 (different cells), only within this table.

Scheme: leave-one-year-out: 21 of 21 units scored. Floor 1 (sampling) 0.01621; floor 2 (sampling + between-year) 0.02646.

| rank | grouping | groups | MSE | vs best (se) | (vs best)/se | vs A (se) | selected |
|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | 0.03741 | +0.00000 (0.00000) | 0.00 | -0.00175 (0.00033) | best, simplest within 1 se |
| 2 | each (C) | 4 | 0.03741 | +0.00001 (0.00007) | 0.08 | -0.00175 (0.00034) |  |
| 3 | DJF+MAM \| JJA \| SON | 3 | 0.03767 | +0.00027 (0.00024) | 1.13 | -0.00149 (0.00031) |  |
| 4 | W2 May-Oct \| Nov-Apr | 2 | 0.03783 | +0.00043 (0.00025) | 1.71 | -0.00133 (0.00027) |  |
| 5 | JJA \| rest | 2 | 0.03794 | +0.00053 (0.00022) | 2.40 | -0.00122 (0.00023) |  |
| 6 | DJF+SON \| MAM \| JJA | 3 | 0.03794 | +0.00054 (0.00019) | 2.79 | -0.00122 (0.00024) |  |
| 7 | JJA+SON \| DJF \| MAM | 3 | 0.03802 | +0.00061 (0.00018) | 3.40 | -0.00115 (0.00025) |  |
| 8 | DJF+MAM \| JJA+SON | 2 | 0.03828 | +0.00087 (0.00030) | 2.91 | -0.00088 (0.00022) |  |
| 9 | MAM+JJA \| DJF \| SON | 3 | 0.03833 | +0.00093 (0.00019) | 4.81 | -0.00083 (0.00024) |  |
| 10 | W1 Apr-Sep \| Oct-Mar | 2 | 0.03838 | +0.00097 (0.00024) | 4.12 | -0.00078 (0.00018) |  |
| 11 | DJF \| rest | 2 | 0.03842 | +0.00101 (0.00022) | 4.66 | -0.00074 (0.00021) |  |
| 12 | DJF+JJA \| MAM+SON | 2 | 0.03862 | +0.00121 (0.00022) | 5.47 | -0.00054 (0.00021) |  |
| 13 | DJF+JJA \| MAM \| SON | 3 | 0.03862 | +0.00122 (0.00022) | 5.42 | -0.00054 (0.00022) |  |
| 14 | DJF+SON \| MAM+JJA | 2 | 0.03886 | +0.00146 (0.00028) | 5.17 | -0.00030 (0.00011) |  |
| 15 | MAM \| rest | 2 | 0.03897 | +0.00157 (0.00030) | 5.29 | -0.00019 (0.00010) |  |
| 16 | SON \| rest | 2 | 0.03899 | +0.00159 (0.00031) | 5.16 | -0.00017 (0.00016) |  |
| 17 | all (A) | 1 | 0.03916 | +0.00175 (0.00033) | 5.30 | +0.00000 (0.00000) |  |

Scheme: leave-both-zones-out per pair: 55 of 55 units scored. Floor 1 (sampling) 0.00077.

| rank | grouping | groups | MSE | vs best (se) | (vs best)/se | vs A (se) | selected |
|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | 0.01916 | +0.00000 (0.00000) | 0.00 | -0.00108 (0.00037) | best, simplest within 1 se |
| 2 | each (C) | 4 | 0.01918 | +0.00002 (0.00003) | 0.79 | -0.00106 (0.00037) |  |
| 3 | DJF+MAM \| JJA \| SON | 3 | 0.01945 | +0.00029 (0.00007) | 4.15 | -0.00079 (0.00036) |  |
| 4 | JJA+SON \| DJF \| MAM | 3 | 0.01961 | +0.00045 (0.00022) | 2.04 | -0.00063 (0.00025) |  |
| 5 | DJF+SON \| MAM \| JJA | 3 | 0.01962 | +0.00046 (0.00011) | 4.14 | -0.00062 (0.00037) |  |
| 6 | MAM+JJA \| DJF \| SON | 3 | 0.01963 | +0.00047 (0.00030) | 1.59 | -0.00061 (0.00019) |  |
| 7 | JJA \| rest | 2 | 0.01964 | +0.00048 (0.00011) | 4.25 | -0.00060 (0.00036) |  |
| 8 | W2 May-Oct \| Nov-Apr | 2 | 0.01967 | +0.00051 (0.00021) | 2.46 | -0.00057 (0.00030) |  |
| 9 | DJF \| rest | 2 | 0.01974 | +0.00058 (0.00033) | 1.77 | -0.00049 (0.00019) |  |
| 10 | DJF+JJA \| MAM+SON | 2 | 0.01975 | +0.00059 (0.00030) | 1.97 | -0.00048 (0.00016) |  |
| 11 | DJF+JJA \| MAM \| SON | 3 | 0.01977 | +0.00062 (0.00029) | 2.09 | -0.00046 (0.00015) |  |
| 12 | DJF+MAM \| JJA+SON | 2 | 0.01988 | +0.00072 (0.00022) | 3.20 | -0.00036 (0.00023) |  |
| 13 | W1 Apr-Sep \| Oct-Mar | 2 | 0.01992 | +0.00076 (0.00017) | 4.37 | -0.00031 (0.00023) |  |
| 14 | SON \| rest | 2 | 0.02003 | +0.00087 (0.00037) | 2.38 | -0.00021 (0.00005) |  |
| 15 | DJF+SON \| MAM+JJA | 2 | 0.02007 | +0.00091 (0.00028) | 3.27 | -0.00017 (0.00010) |  |
| 16 | MAM \| rest | 2 | 0.02015 | +0.00099 (0.00031) | 3.19 | -0.00009 (0.00009) |  |
| 17 | all (A) | 1 | 0.02024 | +0.00108 (0.00037) | 2.95 | +0.00000 (0.00000) |  |

### 4.3 Combined score over the year and zone schemes

Both schemes of 4.2 on one scale. s_s = median over the 16 non-A groupings of the paired se of MSE_s(g) - MSE_s(A) in scheme s: s_year = 0.00022, s_zone = 0.00023 (rho^2). C(g) = (1/2) [(MSE_year(g) - MSE_year(A)) / s_year + (MSE_zone(g) - MSE_zone(A)) / s_zone], in units of a typical se; lower is better, A has C = 0. D = C - C(best). se_D = (1/2) [se_year(g, best) / s_year + se_zone(g, best) / s_zone] with the paired se of each scheme's MSE difference to the combined best; this assumes the two schemes' errors are fully correlated (conservative). se_D (indep) = (1/2) sqrt((se_year/s_year)^2 + (se_zone/s_zone)^2) is the value if they were independent (information only). Selected = fewest groups with D <= se_D (ties: lower C). The best of 17 on the same scores is optimistic.

| rank | grouping | groups | C | D | se_D | se_D (indep) | selected |
|---|---|---|---|---|---|---|---|
| 1 | MAM+SON \| DJF \| JJA | 3 | -6.284 | 0.000 | 0.000 | 0.000 | best, simplest within 1 se_D |
| 2 | each (C) | 4 | -6.223 | 0.061 | 0.213 | 0.164 |  |
| 3 | DJF+MAM \| JJA \| SON | 3 | -5.046 | 1.239 | 0.680 | 0.547 |  |
| 4 | W2 May-Oct \| Nov-Apr | 2 | -4.203 | 2.081 | 1.014 | 0.720 |  |
| 5 | DJF+SON \| MAM \| JJA | 3 | -4.068 | 2.216 | 0.675 | 0.494 |  |
| 6 | JJA \| rest | 2 | -4.045 | 2.240 | 0.741 | 0.551 |  |
| 7 | JJA+SON \| DJF \| MAM | 3 | -3.941 | 2.343 | 0.884 | 0.628 |  |
| 8 | MAM+JJA \| DJF \| SON | 3 | -3.180 | 3.104 | 1.084 | 0.783 |  |
| 9 | DJF+MAM \| JJA+SON | 2 | -2.763 | 3.521 | 1.159 | 0.828 |  |
| 10 | DJF \| rest | 2 | -2.739 | 3.545 | 1.212 | 0.874 |  |
| 11 | W1 Apr-Sep \| Oct-Mar | 2 | -2.439 | 3.846 | 0.910 | 0.651 |  |
| 12 | DJF+JJA \| MAM+SON | 2 | -2.277 | 4.008 | 1.160 | 0.829 |  |
| 13 | DJF+JJA \| MAM \| SON | 3 | -2.216 | 4.068 | 1.150 | 0.820 |  |
| 14 | DJF+SON \| MAM+JJA | 2 | -1.025 | 5.259 | 1.243 | 0.879 |  |
| 15 | SON \| rest | 2 | -0.829 | 5.455 | 1.493 | 1.059 |  |
| 16 | MAM \| rest | 2 | -0.612 | 5.672 | 1.344 | 0.951 |  |
| 17 | all (A) | 1 | +0.000 | 6.284 | 1.542 | 1.091 |  |

Selected: MAM+SON | DJF | JJA (3 groups, C = -6.284).

This grouping is one of the 4.1 selections; its parameters are in the 4.1 parameter table.

