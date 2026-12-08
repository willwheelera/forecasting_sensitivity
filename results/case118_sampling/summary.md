# Direct sampling of four error models, PGLib IEEE 118-bus

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs (c1), VOLL and spill cost 1000 $/MWh. Forecast = case Pd (4242 MW, not moved). All 99 loaded buses uncertain, sd 10% of each forecast load (MW, not scaled; 0.2 to 27.7 MW). Total-load sd: independent (gauss, tcopula, tellip) 58.0 MW, equi 302.7 MW. Models: gauss = independent Gaussian; tcopula = t marginals nu = 4, Gaussian copula R = I; tellip = elliptical t, nu = 4, cov diag(sd^2); equi = Gaussian, equicorrelation 0.5. 100,000 plain iid samples per model, seeds gauss 20261112, tcopula 20261113, tellip 20261114, equi 20261115 (np.random.default_rng). Serial timings, one thread.

Whitened radius |L^-1 xi| (sqrt(99) = 9.95). Region distances: min over the region of the whitened norm (QP), metric D = diag(sd^2) for gauss / tcopula / tellip, the equi covariance for equi. Standard errors (binomial, iid) in brackets.

Forecast region (global id 0): 465 basis-derived rows, binding lines -105 +162 (0-based Network line index, sign = flow direction), LMP 25.76 to 28.65 $/MWh. Nearest facets (sd): metric D: 0.17 (flow 140 upper), 0.67 (gen 21 lower), 0.73 (gen 21 upper); metric equi: 0.16 (gen 21 lower), 0.17 (gen 21 upper), 0.17 (flow 140 upper).

Buses: forecast LMP min 69 (25.76), median 10 (26.69), max 103 (28.65 $/MWh), most volatile under gauss 49 (27.62) (MATPOWER numbers).

## Regions, discovery and concentration

Price region = LP basis. A cache entry (one OPF solve) is a basis plus the set of buses with load <= 0, since the shed bound max(load, 0) splits a basis's region where a load changes sign; entries of one basis have the same LMPs. Discovery, masses and counts below are per price region (basis).

| model | solves (cache entries) | price regions (bases) | distinct LMP vectors | entries with a load <= 0 | bases found by n = 1e2 / 1e3 / 1e4 / 1e5 | top-1 mass | top-3 mass | regions for 99% | 99.9% | binding lines (distinct) | rank [PTDF rows; 1] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gauss | 18 | 18 | 18 | 0 | 10 / 15 / 17 / 18 | 0.2946 (0.0014) | 0.6587 | 8 | 14 | 4 (30 105 140 162) | 5 |
| tcopula | 491 | 76 | 76 | 423 | 10 / 17 / 28 / 76 | 0.3134 (0.0015) | 0.6752 | 9 | 21 | 26 (20 30 32 49 52 66 89 95 104 105 107 115 116 118 120 122 127 128 136 138 140 146 154 162 166 176) | 27 |
| tellip | 282 | 133 | 133 | 201 | 8 / 17 / 37 / 133 | 0.3743 (0.0015) | 0.7269 | 12 | 48 | 31 (2 20 22 30 32 37 40 49 65 66 89 95 98 104 105 107 115 116 117 118 120 122 127 136 138 140 146 149 154 162 176) | 30 |
| equi | 41 | 41 | 41 | 0 | 14 / 19 / 30 / 41 | 0.2034 (0.0013) | 0.5670 | 15 | 20 | 12 (30 32 66 95 98 105 115 122 127 140 154 162) | 13 |

## Radius, price spread, shedding

| model | radius median / 99% / max | P(forecast price region) | P(LMP vector changes) | P(shed) | P(spill) | P(some load < 0) | distance of visited price regions: nearest ≠ forecast / farthest (sd) |
|---|---|---|---|---|---|---|---|
| gauss | 9.92 / 11.60 / 13.35 | 0.2946 (0.0014) | 0.7054 (0.0014) | 0.00000 (0.00000) | 0.00000 | 0.00000 | 0.17 / 3.31 |
| tcopula | 9.59 / 15.06 / 95.17 | 0.3134 (0.0015) | 0.6866 (0.0015) | 0.00021 (0.00005) | 0.00001 | 0.00763 | 0.17 / 32.35 |
| tellip | 7.64 / 25.53 / 170.77 | 0.3743 (0.0015) | 0.6257 (0.0015) | 0.00017 (0.00004) | 0.00000 | 0.00204 | 0.17 / 77.93 |
| equi | 9.91 / 11.60 / 13.40 | 0.0790 (0.0009) | 0.9210 (0.0009) | 0.00000 (0.00000) | 0.00000 | 0.00000 | 0.16 / 4.46 |

## LMP quantiles at chosen buses ($/MWh): 50% / 99% / 99.9%

| model | bus 69 | bus 10 | bus 103 | bus 49 |
|---|---|---|---|---|
| gauss | 25.76 / 25.76 / 25.76 (P change 0.0000) | 26.69 / 29.37 / 29.37 (P change 0.7054) | 28.65 / 28.65 / 28.65 (P change 0.0048) | 27.62 / 32.98 / 32.98 (P change 0.7054) |
| tcopula | 25.76 / 25.76 / 25.76 (P change 0.0000) | 26.69 / 29.37 / 30.51 (P change 0.6877) | 28.65 / 28.65 / 28.65 (P change 0.0078) | 27.62 / 32.98 / 35.98 (P change 0.6876) |
| tellip | 25.76 / 25.76 / 25.76 (P change 0.0000) | 26.69 / 29.37 / 30.51 (P change 0.6257) | 28.65 / 28.65 / 28.65 (P change 0.0106) | 27.62 / 32.98 / 35.98 (P change 0.6257) |
| equi | 25.76 / 25.76 / 25.76 (P change 0.0033) | 26.69 / 30.51 / 30.51 (P change 0.9210) | 28.65 / 28.65 / 28.65 (P change 0.0900) | 27.62 / 35.98 / 35.98 (P change 0.9210) |

## Regions the Gaussian never visits

| model | price regions (bases) not visited by gauss | their mass (se) | LMP vectors not seen under gauss | their mass (se) |
|---|---|---|---|---|
| tcopula | 58 of 76 | 0.0012 (0.0001) | 58 | 0.0012 (0.0001) |
| tellip | 115 of 133 | 0.0033 (0.0002) | 115 | 0.0033 (0.0002) |
| equi | 26 of 41 | 0.0671 (0.0008) | 26 | 0.0671 (0.0008) |

Check: max |LMP cached - direct solve| over all buses, last 200 samples of each model's first batch: gauss 5.7e-12, tcopula 5.7e-12, tellip 5.7e-12, equi 4.1e-12 $/MWh.

## Timing (serial)

| model | per region solve (Network.region) | look-up per sample | regions tried per sample (mean) | sampling per sample | total |
|---|---|---|---|---|---|
| gauss | 3.9 ms (x 18) | 5.4 µs | 3.07 | 2.5 µs | 1.5 s |
| tcopula | 4.1 ms (x 491) | 13.3 µs | 4.79 | 7.9 µs | 18.9 s |
| tellip | 4.0 ms (x 282) | 8.3 µs | 3.25 | 3.3 µs | 8.9 s |
| equi | 4.0 ms (x 41) | 7.5 µs | 4.13 | 2.6 µs | 1.8 s |

All models: 31.1 s, 721 cache entries, 182 price regions (bases), over all models. Distance QPs are inside the region-solve totals' wall clock but not in 'per region solve'.

## Files

`samples.parquet`: model, sample (index within model), region (global cache-entry id), basis_id (price region), radius (whitened), neg_load (some bus load < 0), shed, spill (region has shedding / spill at its solve point), lmp_changed (region LMP vector differs from the forecast's), lmp_<bus> ($/MWh, MATPOWER bus numbers 69, 10, 103, 49).

`regions.parquet`: region, loads_nonpos (MATPOWER buses with load <= 0; regions are keyed by basis and this set), rows (basis-derived facet rows in xi-space, an upper bound on facets), binding_lines (0-based Network line indices, +/- flow direction), gens_at_max / gens_at_min (0-based Network generator indices, excluding pmin = pmax units), lmp_min / lmp_mean / lmp_max over buses, max_abs_lmp_change vs forecast ($/MWh), shed_mw / spill_mw at the solve point, dist_D / dist_equi (whitened distance from the forecast, sd), first_<model> (first sample index that found it), count_<model> (samples in it).

`region_lmp.npz`: lmp (R, 118) $/MWh, bus_ids, seeds.

