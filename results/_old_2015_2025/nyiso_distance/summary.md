# Error correlation against distance: NYISO zones, and a carry-over to case118

Feasibility check (experiments/nyiso_distance.py). Errors: NYISO day-ahead zonal load forecast errors, MW, 2015-2025. Seeds: month bootstrap 20261113, sampling correlations 20261114, year bootstrap 20261115, Mantel permutations 20261116. Replicates: month bootstrap 400, year bootstrap 400, 1-day bootstrap 200 per month-year cell, 9999 permutations. No OPF solves.

## Zone coordinates (approximate)

A city in each zone stands in for its load centre; these are hand-picked, not load-weighted centroids.

| zone | place | lat | lon |
|---|---|---|---|
| WEST | Buffalo | 42.886 | -78.878 |
| GENESE | Rochester | 43.157 | -77.616 |
| CENTRL | Syracuse | 43.048 | -76.147 |
| NORTH | Plattsburgh | 44.699 | -73.453 |
| MHKVL | Utica | 43.100 | -75.233 |
| CAPITL | Albany | 42.653 | -73.756 |
| HUDVL | Poughkeepsie | 41.700 | -73.921 |
| MILLWD | Millwood | 41.193 | -73.794 |
| DUNWOD | Yonkers | 40.931 | -73.899 |
| NYC | New York City (lower Manhattan) | 40.713 | -74.006 |
| LONGIL | Hicksville (central Long Island) | 40.768 | -73.525 |

Great-circle distances between the 55 pairs: min 26 km (DUNWOD|NYC), median 265 km, max 502 km (WEST|LONGIL).

## 1. Pair correlation against distance

Kinds: hourly = Pearson correlation of hourly errors over the whole record (se: month bootstrap); within_month = mean over month-year cells of the within-cell correlation rho (se: over years; the within-cell sampling se is smaller still); dep_b, dep_log_s = between-zone correlation of the month-year departures of b and log_s, net of sampling noise (se: year bootstrap; fits weighted by 1/se^2).

| kind | pairs | corr: min / median / max | rms se | Mantel r (corr vs km) | permutation p |
|---|---|---|---|---|---|
| hourly | 55 | -0.01 / 0.25 / 0.66 | 0.020 | -0.83 | 0.0001 |
| within_month | 55 | 0.04 / 0.27 / 0.62 | 0.020 | -0.84 | 0.0001 |
| dep_b | 55 | -0.58 / 0.14 / 0.89 | 0.230 | -0.13 | 0.4057 |
| dep_log_s | 55 | -0.47 / 0.39 / 1.04 | 0.226 | -0.18 | 0.2370 |

within_month within-cell sampling se (rms): 0.0110.

Fits. M1: c(d) = c0 exp(-d/L); M2: c(d) = c0 + c1 exp(-d/L); d in km. se_ols treats the 55 pairs as independent with iid residuals; se_jk is the leave-one-zone-out jackknife (zones share pairs, so this is the one to use); se_boot is sampling noise only (month or year bootstrap, refitted). jk range: the 11 leave-one-zone-out estimates. R^2 = 1 - SS_res / SS_tot (weighted for departures); resid sd = rms residual against rms se, the sampling se of a pair correlation.

| kind | model | param | value | se_ols | se_jk | se_boot | jk range | R^2 | resid sd | rms se |
|---|---|---|---|---|---|---|---|---|---|---|
| hourly | M1 | c0 | 0.648 | 0.041 | 0.094 | 0.018 | 0.618 to 0.733 | 0.72 | 0.092 | 0.020 |
| hourly | M1 | L | 272 | 27 | 70 | 14 | 247 to 333 | 0.72 | 0.092 | 0.020 |
| hourly | M2 | c0 | 8.64e-21 | 0.12 | 0.0051 | 0.00092 | 2.35e-19 to 0.00563 | 0.72 | 0.092 | 0.020 |
| hourly | M2 | c1 | 0.648 | 0.092 | 0.095 | 0.017 | 0.618 to 0.733 | 0.72 | 0.092 | 0.020 |
| hourly | M2 | L | 272 | 1.1e+02 | 71 | 14 | 247 to 333 | 0.72 | 0.092 | 0.020 |
| within_month | M1 | c0 | 0.618 | 0.036 | 0.086 | nan | 0.591 to 0.688 | 0.70 | 0.087 | 0.020 |
| within_month | M1 | L | 323 | 32 | 91 | nan | 295 to 409 | 0.70 | 0.087 | 0.020 |
| within_month | M2 | c0 | 3.27e-13 | 0.15 | 4.4e-13 | nan | 1.1e-23 to 4.19e-13 | 0.70 | 0.087 | 0.020 |
| within_month | M2 | c1 | 0.618 | 0.12 | 0.086 | nan | 0.591 to 0.688 | 0.70 | 0.087 | 0.020 |
| within_month | M2 | L | 323 | 1.6e+02 | 91 | nan | 295 to 409 | 0.70 | 0.087 | 0.020 |
| dep_b | M1 | c0 | 0.781 | 0.15 | 0.47 | 0.075 | 0.453 to 0.91 | 0.15 | 0.471 | 0.230 |
| dep_b | M1 | L | 402 | 1.6e+02 | 5.3e+02 | 5e+03 | 322 to 953 | 0.15 | 0.471 | 0.230 |
| dep_b | M2 | c0 | 2.14e-15 | 1.1 | 1.9e-10 | 0.029 | 2.42e-16 to 2.09e-10 | 0.15 | 0.471 | 0.230 |
| dep_b | M2 | c1 | 0.781 | 0.92 | 0.47 | 0.084 | 0.453 to 0.91 | 0.15 | 0.471 | 0.230 |
| dep_b | M2 | L | 402 | 1e+03 | 5.3e+02 | 2.2e+03 | 322 to 953 | 0.15 | 0.471 | 0.230 |
| dep_log_s | M1 | c0 | 0.648 | 0.17 | 0.28 | 0.11 | 0.49 to 0.811 | 0.08 | 0.368 | 0.226 |
| dep_log_s | M1 | L | 362 | 1.7e+02 | 4e+02 | 8.7e+03 | 223 to 627 | 0.08 | 0.368 | 0.226 |
| dep_log_s | M2 | c0 | 0.193 | 0.21 | 0.24 | 0.079 | 5.01e-13 to 0.274 | 0.08 | 0.366 | 0.226 |
| dep_log_s | M2 | c1 | 0.555 | 0.27 | 0.4 | 0.14 | 0.379 to 0.792 | 0.08 | 0.366 | 0.226 |
| dep_log_s | M2 | L | 157 | 2.2e+02 | 1.3e+02 | 61 | 112 to 254 | 0.08 | 0.366 | 0.226 |

### Which pairs drive the fit (hourly, M1)

Largest residuals:

| pair | km | corr | fit | residual |
|---|---|---|---|---|
| GENESE|CENTRL | 120 | 0.64 | 0.42 | +0.22 |
| CENTRL|CAPITL | 200 | 0.50 | 0.31 | +0.19 |
| GENESE|CAPITL | 319 | 0.38 | 0.20 | +0.18 |
| MILLWD|DUNWOD | 30 | 0.40 | 0.58 | -0.18 |
| NORTH|CAPITL | 229 | 0.10 | 0.28 | -0.18 |
| NORTH|HUDVL | 336 | 0.02 | 0.19 | -0.17 |

| refit without | c0 | L (km) | R^2 |
|---|---|---|---|
| nothing | 0.648 | 272 | 0.72 |
| NYC|LONGIL | 0.633 | 278 | 0.70 |
| pairs < 60 km | 0.772 | 229 | 0.68 |
| all NYC pairs | 0.639 | 279 | 0.67 |
| all NORTH pairs | 0.618 | 333 | 0.74 |
| all MHKVL pairs | 0.652 | 281 | 0.72 |

rms M1 residual of each zone's 10 pairs (hourly): WEST 0.056, GENESE 0.105, CENTRL 0.115, NORTH 0.123, MHKVL 0.062, CAPITL 0.117, HUDVL 0.093, MILLWD 0.086, DUNWOD 0.082, NYC 0.081, LONGIL 0.068.

## Per-zone bias

Whole record (results/nyiso_errors stats, day bootstrap se). b = bias / sd (dimensionless); bias % of the zone's mean load.

| zone | b = bias / sd | bias % of load |
|---|---|---|
| WEST | 0.78 ± 0.02 | 2.78 ± 0.04 |
| GENESE | 0.65 ± 0.01 | 2.65 ± 0.04 |
| CENTRL | 1.10 ± 0.02 | 4.25 ± 0.05 |
| NORTH | 0.10 ± 0.01 | 0.46 ± 0.06 |
| MHKVL | 1.96 ± 0.02 | 13.16 ± 0.09 |
| CAPITL | 0.68 ± 0.01 | 2.91 ± 0.05 |
| HUDVL | 0.86 ± 0.01 | 4.19 ± 0.05 |
| MILLWD | 0.55 ± 0.02 | 3.98 ± 0.09 |
| DUNWOD | 0.49 ± 0.02 | 2.31 ± 0.06 |
| NYC | 0.12 ± 0.01 | 0.38 ± 0.04 |
| LONGIL | 0.22 ± 0.01 | 1.12 ± 0.06 |

Between-zone sd of b: 0.53 (without MHKVL 0.33); range 0.10 to 1.96; rms se 0.02. For scale, the year-to-year sd of a zone's monthly b (sigma_yr, departure_corr.parquet) is 0.26 for the median zone, 0.40 rms over zones.
Is b spatially smooth? Mantel r between |b_i - b_j| and distance: -0.02 (p = 0.923, seed 20261117).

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
| A hops scaled to NYISO span | 215 | 502 | hourly M1 | 0.306 | 0.30 |
| A hops scaled to NYISO span | 215 | 502 | hourly M2 | 0.306 | 0.30 |
| A hops scaled to NYISO span | 215 | 502 | within_month M1 | 0.331 | 0.32 |
| A hops scaled to NYISO span | 215 | 502 | within_month M2 | 0.331 | 0.32 |
| B hops x median implied line | 286 | 667 | hourly M1 | 0.325 | 0.24 |
| B hops x median implied line | 286 | 667 | hourly M2 | 0.325 | 0.24 |
| B hops x median implied line | 286 | 667 | within_month M1 | 0.345 | 0.26 |
| B hops x median implied line | 286 | 667 | within_month M2 | 0.345 | 0.26 |
| C Thevenin scaled to NYISO span | 185 | 502 | hourly M1 | 0.366 | 0.34 |
| C Thevenin scaled to NYISO span | 185 | 502 | hourly M2 | 0.366 | 0.34 |
| C Thevenin scaled to NYISO span | 185 | 502 | within_month M1 | 0.394 | 0.35 |
| C Thevenin scaled to NYISO span | 185 | 502 | within_month M2 | 0.394 | 0.35 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | hourly M1 | 0.351 | 0.19 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | hourly M2 | 0.351 | 0.19 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | within_month M1 | 0.377 | 0.22 |
| D implied km (reactance / 0.4 ohm/km) | 390 | 1020 | within_month M2 | 0.377 | 0.22 |

The kernel exp(-d/L) alone (c0 = 1, hourly M1 L), minimum eigenvalue: A -0.071, B -0.0416, C 0.0221, D -0.0014. Thevenin distance is a squared Euclidean distance (Z_ii + Z_jj - 2 Z_ij = |Z^1/2 (e_i - e_j)|^2), so exp(-d/L) of it is positive definite for every L; shortest-path distances (A, B, D) carry no such guarantee, and with c0 < 1 the nugget 1 - c0 is what keeps the matrix positive definite.

Weaknesses of each mapping:

| mapping | weakness |
|---|---|
| A hops scaled to span | assumes case118 covers an area as large as New York State (nothing says so); every branch counts the same length; exp kernel alone not positive definite |
| B hops x median line | line length rests on the assumed 0.4 ohm/km; every branch the same length; reaches beyond the fitted 502 km (extrapolation); kernel alone not positive definite |
| C Thevenin scaled to span | same arbitrary scale as A; measures network strength, not weather geography (the 345 kV backbone and parallel paths pull distant buses together); positive definite for any L |
| D implied km | rests on the assumed 0.4 ohm/km; a path along lines is longer than the straight line the NYISO fit uses; transformers 0 km; diameter about twice the fitted range (extrapolation); kernel alone not positive definite |

Common to all: the decay is fitted between zone aggregates of 300-5800 MW. A bus's error carries idiosyncratic noise that a zone sum averages out, so correlations between single buses would be lower than c(d), and c0 (the limit as d -> 0) is a zone-level number, not the correlation of two nearby buses.

## 3. Shape near d = 0 and size attenuation (hourly correlations)

Model: a zone's error = smooth part (sd proportional to load, correlation c(d) between zones) + local noise independent between zones (variance proportional to load^(2 - beta), beta = 1 baseline). Then rho_ij = c(d_ij) a_i a_j, a_i^2 = 1 / (1 + (kappa / L_i)^beta), L_i the zone's mean load (MW): WEST 1729, GENESE 1104, CENTRL 1775, NORTH 577, MHKVL 869, CAPITL 1353, HUDVL 1088, MILLWD 321, DUNWOD 672, NYC 5804, LONGIL 2343. c(d) = c0 r(d/L) with shapes exponential exp(-h), gaussian exp(-h^2), matern32 (1 + sqrt3 h) exp(-sqrt3 h), matern52 (1 + sqrt5 h + 5h^2/3) exp(-sqrt5 h); variants: dist (c0 free, no size term), size1 (c(0) = 1, kappa), size_c0 (c0 free, kappa), size_beta (c(0) = 1, kappa, beta free). Least squares over the 55 pairs. CV: leave-one-zone-out, each zone's 10 pairs predicted from a fit to the other 45; rms over the 110 held-out predictions; delta = mean over the 11 folds of the held-out sum of squares minus that of exponential/dist, ± se over folds (folds share pairs, so the se is rough). Parameter ± = jackknife se over the 11 folds.

| shape | variant | c0 | L (km) | kappa (MW) | beta | in-sample rms | CV rms | delta CV SS vs exp/dist |
|---|---|---|---|---|---|---|---|---|
| exponential | dist | 0.65 ± 0.09 | 272 ± 70 | - | - | 0.0923 | 0.1035 | +0.0000 ± 0.0000 |
| gaussian | dist | 0.52 ± 0.05 | 324 ± 58 | - | - | 0.0942 | 0.1053 | +0.0038 ± 0.0101 |
| matern32 | dist | 0.55 ± 0.06 | 250 ± 49 | - | - | 0.0905 | 0.1011 | -0.0049 ± 0.0047 |
| matern52 | dist | 0.54 ± 0.06 | 242 ± 45 | - | - | 0.0911 | 0.1016 | -0.0038 ± 0.0066 |
| exponential | size1 | 1 | 263 ± 40 | 522 ± 89 | 1 | 0.0782 | 0.0844 | -0.0359 ± 0.0125 |
| gaussian | size1 | 1 | 318 ± 45 | 990 ± 216 | 1 | 0.0873 | 0.0959 | -0.0150 ± 0.0175 |
| matern32 | size1 | 1 | 241 ± 32 | 814 ± 149 | 1 | 0.0803 | 0.0870 | -0.0313 ± 0.0151 |
| matern52 | size1 | 1 | 235 ± 31 | 881 ± 171 | 1 | 0.0822 | 0.0893 | -0.0273 ± 0.0159 |
| exponential | size_c0 | 0.94 ± 0.13 | 267 ± 50 | 446 ± 181 | 1 | 0.0779 | 0.0862 | -0.0328 ± 0.0116 |
| gaussian | size_c0 | 0.74 ± 0.14 | 324 ± 51 | 444 ± 311 | 1 | 0.0830 | 0.0937 | -0.0193 ± 0.0146 |
| matern32 | size_c0 | 0.80 ± 0.20 | 248 ± 38 | 445 ± 333 | 1 | 0.0774 | 0.0872 | -0.0311 ± 0.0133 |
| matern52 | size_c0 | 0.78 ± 0.17 | 240 ± 37 | 443 ± 313 | 1 | 0.0786 | 0.0883 | -0.0291 ± 0.0134 |
| exponential | size_beta | 1 | 254 ± 52 | 542 ± 189 | 1.24 ± 1.72 | 0.0777 | 0.0999 | -0.0072 ± 0.0180 |
| gaussian | size_beta | 1 | 326 ± 50 | 1022 ± 258 | 0.62 ± 0.29 | 0.0843 | 0.0948 | -0.0172 ± 0.0149 |
| matern32 | size_beta | 1 | 248 ± 38 | 805 ± 154 | 0.73 ± 0.38 | 0.0791 | 0.0887 | -0.0283 ± 0.0133 |
| matern52 | size_beta | 1 | 242 ± 36 | 881 ± 182 | 0.68 ± 0.33 | 0.0803 | 0.0899 | -0.0263 ± 0.0137 |

Distance-only fits at d = 0 and at the nearest pair (26 km): exponential 0.65 / 0.59; gaussian 0.52 / 0.51; matern32 0.55 / 0.55; matern52 0.54 / 0.53. Sampling se of one pair correlation: about 0.02.

Residuals of the exponential distance-only fit against log L_i + log L_j: r = 0.42, permutation p = 0.106 (zone loads permuted among zones, 9999 permutations, seed 20261118). Mean residual of each zone's 10 pairs:

| zone | mean load (MW) | mean residual |
|---|---|---|
| MILLWD | 321 | -0.065 |
| NORTH | 577 | -0.106 |
| DUNWOD | 672 | -0.027 |
| MHKVL | 869 | -0.035 |
| HUDVL | 1088 | +0.041 |
| GENESE | 1104 | +0.065 |
| CAPITL | 1353 | +0.030 |
| WEST | 1729 | +0.047 |
| CENTRL | 1775 | +0.041 |
| LONGIL | 2343 | +0.006 |
| NYC | 5804 | -0.007 |

Cross-check from the zones' error sd (MW) alone: fitting sd^2 = s^2 L^2 + n^2 L (in log sd) gives kappa = n^2 / s^2 = 1220 MW. This uses no correlations, and the zones' relative sd differs for reasons other than size (MHKVL), so it is a rough check only.

Model with the smallest CV rms among the size variants: exponential / size1 (CV rms 0.0844; exponential / dist 0.1035).

exponential / size1: a at a 42.8 MW bus (case118 mean) = 0.28 (kappa ± 1 jackknife se: 0.26 to 0.30); across the 99 bus loads (2-277 MW) a = 0.06 to 0.59, median 0.25. Two buses 0 km apart at 42.8 MW would correlate at 0.08.
matern32 / size1 (flat at 0): a at a 42.8 MW bus (case118 mean) = 0.22 (kappa ± 1 jackknife se: 0.21 to 0.25); across the 99 bus loads (2-277 MW) a = 0.05 to 0.50, median 0.20. Two buses 0 km apart at 42.8 MW would correlate at 0.05.

kappa is fitted on zones of 321-5804 MW and applied to buses of 2-277 MW, an extrapolation: a^2 = 1 / (1 + kappa / L) assumes a bus's local noise per MW equals a zone's, and that the smooth part's sd stays proportional to load.

Bus correlation matrix over the 99 load buses: C_ij = c(d_ij) a_i a_j, diagonal 1, d = Thevenin distance scaled so the largest load-bus distance equals the scale; a_i from the bus's Pd (MW). The scale range comes from the statement that case118 approximates the AEP system in the US Midwest (1962, TAMU test-case page, as quoted by the user); the end points are my great-circle distances between cities in AEP's operating area, approximate and not checked against a 1962 service map. Total-error ratio = sd of the summed bus errors over its value with independent buses, equal per-bus sd (independent 1, fully correlated sqrt(99) = 9.95).

| model | scale | mean off-diagonal | min eigenvalue | total-error sd ratio |
|---|---|---|---|---|
| chosen exponential/size1 | 330 km | 0.041 | 0.713 | 2.25 |
| chosen exponential/size1 | 502 km | 0.033 | 0.731 | 2.07 |
| chosen exponential/size1 | 730 km | 0.026 | 0.751 | 1.88 |
| matern32/size1 (flat at 0) | 330 km | 0.033 | 0.768 | 2.06 |
| matern32/size1 (flat at 0) | 502 km | 0.027 | 0.777 | 1.91 |
| matern32/size1 (flat at 0) | 730 km | 0.020 | 0.787 | 1.73 |
| exponential/dist (no size term) | 330 km | 0.417 | 0.362 | 6.47 |
| exponential/dist (no size term) | 502 km | 0.336 | 0.366 | 5.82 |
| exponential/dist (no size term) | 730 km | 0.255 | 0.373 | 5.10 |

Scales: 330 km: Columbus OH - South Bend IN, if the case covers only the Ohio-Indiana core; 502 km: NYISO span; 730 km: South Bend IN - Roanoke VA, the full Indiana-to-Virginia spread.

