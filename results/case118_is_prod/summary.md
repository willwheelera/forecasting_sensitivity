# Importance sampling of load-shedding prices, 118-bus copula study

Case and error model as in experiments/case118_nested (PGLib IEEE 118-bus, linear costs, VOLL and spill 1000 $/MWh, k = 99 uncertain loaded buses, Gaussian copula with Jones-Faddy marginals; Student-t ν = 7.708, g = 0; skew-t ν = 7.708, g = 0.0095). Event: some bus's LMP ≥ 999 $/MWh (load shedding); per-bus rates likewise. Prices from the region cache (one OPF solve per cache miss). Errors in MW, prices in $/MWh; thresholds c in units of the bus's base sd (MW).

Proposal q_θ ('prod'): the target at θ except at the set S of 11 buses (112, 34, 90, 15, 78, 74, 4, 18, 76, 77, 32), where 1/ν = max(1/ν_i, 1/ν_q), same g, ν_q = 4. Weight w = p_θ(x)/q_θ(x), the exact joint-density ratio including the copula term (lmpsens.importance.copula_log_ratio; tests/test_importance.py checks it against GaussianCopulaSkewT.logpdf, the copula density against 2-D numerical integration, and E_q[w] = 1). Estimates are unnormalised (mean of w·1{event}), se = sd(w·1)/√n; nested: mean over θ draws of the within-draw estimates, se from their spread (draws as clusters).

Seeds (np.random.default_rng): base 20261500; θ0 t / skew-t 20261501 / 20261502; known case IS / plain 20261503 / 20261504; nested inner samples t / skew-t 20261510 / 20261511, θ draws 20269100 / 20270100 (the allbus runs' own θ seeds); design study default_rng([20262500, d, rep]) (entropy list; d = design index, rep 0..19).

## 1. Proposal choice (no OPF)

At θ0 (t), 20 replicates of n = 100,000 samples per design. Events: the single-bus tails P(x_j > c_j sd_j) with c_j the bus's single-bus shedding threshold (a no-OPF stand-in for shedding at j), and 'any' = their union (exact = sum of the marginal tails). Exact values from the marginal CDF. 'gain' = p(1−p) / (n · empirical variance over replicates), i.e. plain-MC variance over IS variance per sample; 'se ratio' = mean reported se / empirical sd (1 if the reported se is honest); '|z|>2' = fraction of replicates more than 2 reported se from exact; 'zero' = fraction with no hit.

| design | ESS frac | max w | event | exact | mean / exact | median / exact | gain | se ratio | abs(z)>2 | zero |
|---|---|---|---|---|---|---|---|---|---|---|
| prod ν_q 3 | 0.315 | 88.1 | 112 | 2.92e-06 | 1.04 ± 0.11 | 0.85 | 15.1 | 0.844 | 0.10 | 0.00 |
| prod ν_q 3 | 0.315 | 88.1 | 34 | 8e-08 | 0.96 ± 0.14 | 0.96 | 336 | 0.996 | 0.20 | 0.00 |
| prod ν_q 3 | 0.315 | 88.1 | 90 | 6.31e-08 | 1.04 ± 0.24 | 0.66 | 135 | 0.651 | 0.35 | 0.05 |
| prod ν_q 3 | 0.315 | 88.1 | 78 | 1.43e-08 | 0.63 ± 0.13 | 0.46 | 2.02e+03 | 0.743 | 0.45 | 0.10 |
| prod ν_q 3 | 0.315 | 88.1 | 76 | 9.38e-10 | 0.48 ± 0.25 | 0.02 | 8.71e+03 | 0.424 | 0.70 | 0.45 |
| prod ν_q 3 | 0.315 | 88.1 | any | 3.12e-06 | 1.04 ± 0.10 | 0.91 | 16.3 | 0.851 | 0.15 | 0.00 |
| prod ν_q 4 | 0.757 | 9.5 | 112 | 2.92e-06 | 0.86 ± 0.10 | 0.66 | 18.1 | 0.853 | 0.20 | 0.00 |
| prod ν_q 4 | 0.757 | 9.5 | 34 | 8e-08 | 0.90 ± 0.39 | 0.22 | 41.4 | 0.355 | 0.55 | 0.40 |
| prod ν_q 4 | 0.757 | 9.5 | 90 | 6.31e-08 | 1.17 ± 0.37 | 0.55 | 58.2 | 0.524 | 0.45 | 0.25 |
| prod ν_q 4 | 0.757 | 9.5 | 78 | 1.43e-08 | 1.08 ± 0.75 | 0.00 | 61.8 | 0.311 | 0.80 | 0.75 |
| prod ν_q 4 | 0.757 | 9.5 | 76 | 9.38e-10 | 0.12 ± 0.12 | 0.00 | 4e+04 | 0.224 | 0.95 | 0.95 |
| prod ν_q 4 | 0.757 | 9.5 | any | 3.12e-06 | 0.87 ± 0.09 | 0.73 | 18.4 | 0.842 | 0.20 | 0.00 |
| mix ν_q 3, α 0.9, π equal | 0.992 | 1.53 | 112 | 2.92e-06 | 0.92 ± 0.15 | 0.85 | 7.26 | 0.929 | 0.25 | 0.15 |
| mix ν_q 3, α 0.9, π equal | 0.992 | 1.53 | 34 | 8e-08 | 0.61 ± 0.26 | 0.00 | 90.3 | 0.517 | 0.75 | 0.75 |
| mix ν_q 3, α 0.9, π equal | 0.992 | 1.53 | 90 | 6.31e-08 | 0.39 ± 0.22 | 0.00 | 167 | 0.376 | 0.85 | 0.80 |
| mix ν_q 3, α 0.9, π equal | 0.992 | 1.53 | 78 | 1.43e-08 | 1.77 ± 0.80 | 0.00 | 54.9 | 0.497 | 0.75 | 0.75 |
| mix ν_q 3, α 0.9, π equal | 0.992 | 1.53 | 76 | 9.38e-10 | 0.20 ± 0.20 | 0.00 | 1.4e+04 | 0.224 | 0.95 | 0.95 |
| mix ν_q 3, α 0.9, π equal | 0.992 | 1.53 | any | 3.12e-06 | 0.90 ± 0.14 | 0.85 | 7.79 | 0.943 | 0.25 | 0.05 |
| mix ν_q 2.5, α 0.9, π_112 0.3 | 0.970 | 2.05 | 112 | 2.92e-06 | 0.83 ± 0.07 | 0.82 | 34.5 | 1.17 | 0.05 | 0.00 |
| mix ν_q 2.5, α 0.9, π_112 0.3 | 0.970 | 2.05 | 34 | 8e-08 | 0.42 ± 0.20 | 0.01 | 163 | 0.422 | 0.70 | 0.40 |
| mix ν_q 2.5, α 0.9, π_112 0.3 | 0.970 | 2.05 | 90 | 6.31e-08 | 0.51 ± 0.30 | 0.00 | 87.1 | 0.332 | 0.85 | 0.70 |
| mix ν_q 2.5, α 0.9, π_112 0.3 | 0.970 | 2.05 | 78 | 1.43e-08 | 1.23 ± 0.49 | 0.00 | 145 | 0.56 | 0.60 | 0.60 |
| mix ν_q 2.5, α 0.9, π_112 0.3 | 0.970 | 2.05 | 76 | 9.38e-10 | 1.02 ± 0.64 | 0.00 | 1.29e+03 | 0.353 | 0.85 | 0.80 |
| mix ν_q 2.5, α 0.9, π_112 0.3 | 0.970 | 2.05 | any | 3.12e-06 | 0.81 ± 0.07 | 0.80 | 37.2 | 1.18 | 0.05 | 0.00 |

Share of the 'any' estimate carried by the largest event weight (mean over replicates) and hits per replicate: prod ν_q 3: 0.24, 48.4 hits; prod ν_q 4: 0.29, 12.9 hits; mix ν_q 3, α 0.9, π equal: 0.64, 3.8 hits; mix ν_q 2.5, α 0.9, π_112 0.3: 0.30, 11.6 hits.

All buses and events: design.parquet.

## 2. Validation against exact values

P(x_112 > c sd_112) from the same weighted samples as the shedding runs, against the exact marginal tail (1-D Jones-Faddy CDF). Known case: every spread s = 1.5 (sd × 1.5) at θ0, t.

| run | event | exact | estimate ± se | z | hits | gain |
|---|---|---|---|---|---|---|
| theta0 t | x112 > 6 sd | 7.232e-05 | 7.5e-05 ± 1.5e-05 | 0.18 | 48 | 3.4 |
| theta0 t | x112 > 9.5 sd | 2.923e-06 | 1.9e-06 ± 8.2e-07 | -1.25 | 8 | 43.3 |
| theta0 skewt | x112 > 6 sd | 9.968e-05 | 9.5e-05 ± 1.7e-05 | -0.309 | 60 | 3.64 |
| theta0 skewt | x112 > 9.5 sd | 4.612e-06 | 1.6e-06 ± 6.6e-07 | -4.58 | 7 | 106 |
| known IS (s = 1.5) | x112 > 6 sd | 0.0009286 | 0.00096 ± 8.1e-05 | 0.41 | 228 | 1.42 |
| known IS (s = 1.5) | x112 > 9.5 sd | 5.026e-05 | 3.8e-05 ± 7.9e-06 | -1.61 | 32 | 8.13 |
| known plain (s = 1.5) | x112 > 6 sd | 0.0009286 | 0.00095 ± 3.1e-05 | 0.694 | 950 | 1 |
| known plain (s = 1.5) | x112 > 9.5 sd | 5.026e-05 | 4.2e-05 ± 6.5e-06 | -1.27 | 42 | 1 |
| nested t (B = 100) | x112 > 9.5 sd, mean over draws | 1.929e-05 | 1.3e-05 ± 6.3e-06 | -0.949 | 14 | - |
| nested skewt (B = 100) | x112 > 9.5 sd, mean over draws | 2.946e-05 | 3.6e-05 ± 1.6e-05 | 0.413 | 11 | - |

Known OPF case (s = 1.5, t, θ0): IS n = 100,000 against plain MC n = 1,000,000. Gain = plain variance per sample p̂(1−p̂) / (n_IS se_IS²), with p̂ the plain estimate; z = (IS − plain)/√(se_IS² + se_plain²).

| event | IS ± se | plain ± se | z | gain |
|---|---|---|---|---|
| any bus | 0.00013 ± 2.1e-05 | 0.00011 ± 1e-05 | 1.15 | 2.29 |
| bus 4 | 1.9e-06 ± 7.3e-07 | 0 ± 0 | 2.57 | 0 |
| bus 15 | 2.6e-06 ± 1.2e-06 | 4e-06 ± 2e-06 | -0.605 | 27.5 |
| bus 18 | 6e-08 ± 6e-08 | 0 ± 0 | 1 | 0 |
| bus 19 | 1.6e-09 ± 1.6e-09 | 0 ± 0 | 1 | 0 |
| bus 34 | 6.9e-06 ± 2.9e-06 | 7e-06 ± 2.6e-06 | -0.0338 | 8.61 |
| bus 42 | 0 ± 0 | 1e-06 ± 1e-06 | -1 | - |
| bus 74 | 7e-08 ± 5.3e-08 | 0 ± 0 | 1.33 | 0 |
| bus 78 | 3.3e-07 ± 2.4e-07 | 1e-06 ± 1e-06 | -0.653 | 169 |
| bus 90 | 4.1e-06 ± 2.1e-06 | 6e-06 ± 2.4e-06 | -0.589 | 13.6 |
| bus 112 | 0.00012 ± 2.1e-05 | 8.6e-05 ± 9.3e-06 | 1.33 | 1.94 |

## 3. Shedding at θ0

n = 100,000 IS samples each. Plain MC at θ0 (allbus delta runs, 100,000 samples): t 0 events, skew-t 1 (bus 112). Gain = p̂(1−p̂) / (n se²) with p̂ the IS estimate.

| event | t: IS ± se | t gain | skew-t: IS ± se | skew-t gain |
|---|---|---|---|---|
| any bus | 5.7e-06 ± 2.1e-06 | 12.4 | 8.5e-06 ± 2.2e-06 | 17.2 |
| bus 4 | 0 ± 0 | - | 0 ± 0 | - |
| bus 15 | 0 ± 0 | - | 1e-07 ± 1e-07 | 103 |
| bus 18 | 1.6e-08 ± 1.6e-08 | 625 | 0 ± 0 | - |
| bus 19 | 0 ± 0 | - | 0 ± 0 | - |
| bus 27 | 0 ± 0 | - | 0 ± 0 | - |
| bus 34 | 9.7e-08 ± 9.7e-08 | 103 | 4.9e-07 ± 3.6e-07 | 38.6 |
| bus 42 | 0 ± 0 | - | 0 ± 0 | - |
| bus 74 | 0 ± 0 | - | 1.7e-07 ± 1.4e-07 | 92.4 |
| bus 78 | 0 ± 0 | - | 7.2e-09 ± 7.2e-09 | 1.4e+03 |
| bus 90 | 8.4e-08 ± 8.4e-08 | 119 | 3.9e-07 ± 2e-07 | 98.5 |
| bus 112 | 5.5e-06 ± 2.1e-06 | 12 | 7.4e-06 ± 2.2e-06 | 15.4 |

## 4. Nested (B = 100 θ draws × R = 1000)

θ draws: the first B of the allbus 'all' runs' draws (same seeds and settings; reproduction checked against their draws.parquet, max abs difference of the per-draw means of b, s and 1/ν: t 0, skewt 0). Proposal per draw: 1/ν = max(1/ν_i,θ, 1/ν_q) at S. Plain MC: the allbus runs (B = 1000 × R = 1000), all draws and the same first B draws; rates with draw-cluster se. Gain = (n_plain se_plain²) / (n_IS se_IS²), per sample, against the 1000-draw run.

| model | event | IS ± se (100k) | plain, first B ± se (count) | plain, 1000 draws ± se (count) | gain |
|---|---|---|---|---|---|
| t | any bus | 4.6e-05 ± 2.3e-05 | 6e-05 ± 2.8e-05 (6) | 6.9e-05 ± 9.1e-06 (69) | 1.62 |
| t | bus 4 | 0 ± 0 | 0 ± 0 (0) | 2e-06 ± 1.4e-06 (2) | - |
| t | bus 15 | 4.6e-06 ± 4.6e-06 | 1e-05 ± 1e-05 (1) | 5e-06 ± 2.2e-06 (5) | 2.33 |
| t | bus 18 | 0 ± 0 | 0 ± 0 (0) | 2e-06 ± 1.4e-06 (2) | - |
| t | bus 34 | 1.1e-08 ± 9.6e-09 | 0 ± 0 (0) | 4e-06 ± 2e-06 (4) | 4.3e+05 |
| t | bus 42 | 0 ± 0 | 0 ± 0 (0) | 2e-06 ± 1.4e-06 (2) | - |
| t | bus 74 | 0 ± 0 | 0 ± 0 (0) | 1e-06 ± 1e-06 (1) | - |
| t | bus 78 | 6.4e-10 ± 6.4e-10 | 0 ± 0 (0) | 0 ± 0 (0) | 0 |
| t | bus 90 | 5.3e-06 ± 5e-06 | 0 ± 0 (0) | 2e-06 ± 1.4e-06 (2) | 0.792 |
| t | bus 112 | 3.6e-05 ± 2.2e-05 | 5e-05 ± 2.6e-05 (5) | 4.9e-05 ± 7.4e-06 (49) | 1.17 |
| skewt | any bus | 0.0001 ± 3.6e-05 | 8e-05 ± 3.1e-05 (8) | 6.7e-05 ± 8.5e-06 (67) | 0.568 |
| skewt | bus 4 | 3.5e-06 ± 3.5e-06 | 0 ± 0 (0) | 1e-06 ± 1e-06 (1) | 0.825 |
| skewt | bus 15 | 9.1e-06 ± 8.7e-06 | 0 ± 0 (0) | 1e-06 ± 1e-06 (1) | 0.132 |
| skewt | bus 18 | 0 ± 0 | 1e-05 ± 1e-05 (1) | 1e-06 ± 1e-06 (1) | - |
| skewt | bus 27 | 2.1e-05 ± 2.1e-05 | 0 ± 0 (0) | 0 ± 0 (0) | 0 |
| skewt | bus 34 | 4.1e-07 ± 3.5e-07 | 1e-05 ± 1e-05 (1) | 7e-06 ± 2.6e-06 (7) | 565 |
| skewt | bus 42 | 0 ± 0 | 0 ± 0 (0) | 3e-06 ± 1.7e-06 (3) | - |
| skewt | bus 74 | 4.7e-08 ± 4.7e-08 | 0 ± 0 (0) | 2e-06 ± 1.4e-06 (2) | 9.23e+03 |
| skewt | bus 78 | 7.1e-08 ± 7.1e-08 | 0 ± 0 (0) | 3e-06 ± 1.7e-06 (3) | 5.89e+03 |
| skewt | bus 90 | 2.9e-06 ± 1.4e-06 | 0 ± 0 (0) | 5e-06 ± 2.2e-06 (5) | 25 |
| skewt | bus 112 | 6.3e-05 ± 2.2e-05 | 5e-05 ± 2.6e-05 (5) | 3.9e-05 ± 6.4e-06 (39) | 0.878 |

t: draws with a nonzero IS estimate 24 of 100; share of the mean carried by the largest 1 / 5 draws 0.46 / 0.83; draws with plain-MC shedding among the same 100: 5.

skewt: draws with a nonzero IS estimate 29 of 100; share of the mean carried by the largest 1 / 5 draws 0.28 / 0.70; draws with plain-MC shedding among the same 100: 7.

## 5. Weight diagnostics

ESS frac = (Σw)²/(n Σw²); event ESS = (Σ w f)²/Σ (w f)² over the shedding samples; top-1 / top-5 = share of Σ w f carried by the largest 1 / 5 event weights. Nested rows pool all draws.

| run | n | mean w ± se | ESS frac | max w | shedding samples | event ESS | top-1 | top-5 |
|---|---|---|---|---|---|---|---|---|
| theta0 t | 100,000 | 0.9980 ± 0.0018 | 0.759 | 8.25 | 16 | 7.1 | 0.243 | 0.697 |
| theta0 skewt | 100,000 | 1.0007 ± 0.0018 | 0.756 | 8.28 | 26 | 14.7 | 0.118 | 0.477 |
| known IS | 100,000 | 0.9995 ± 0.0018 | 0.757 | 8.71 | 101 | 38.3 | 0.069 | 0.268 |
| known plain | 1,000,000 | 1.0000 ± 0.0000 | 1.000 | 1 | 105 | 105.0 | 0.0095 | 0.0476 |
| nested t | 100,000 | 0.9968 ± 0.0020 | 0.723 | 10.7 | 27 | 4.1 | 0.456 | 0.784 |
| nested skewt | 100,000 | 1.0027 ± 0.0020 | 0.725 | 11.6 | 37 | 9.9 | 0.214 | 0.61 |

## 6. OPF solves and timing (serial, one thread)

Region table: 31455 regions shared by all runs (each run has its own cache; a cache miss is one solve even if another run found that region). Design study (no OPF): 294.1 s.

| run | samples | seed | OPF solves | solve time | look-up | sampling + weights |
|---|---|---|---|---|---|---|
| theta0 t | 100,000 | 20261501 | 1064 | 4.1 s | 3.4 s | 2.1 s |
| theta0 skewt | 100,000 | 20261502 | 885 | 3.3 s | 2.8 s | 2.4 s |
| known IS | 100,000 | 20261503 | 7241 | 28.1 s | 72.4 s | 2.1 s |
| known plain | 1,000,000 | 20261504 | 29104 | 114.3 s | 1279.5 s | 12.1 s |
| nested t | 100,000 | 20261510 | 1705 | 6.9 s | 9.3 s | 1.8 s |
| nested skewt | 100,000 | 20261511 | 1642 | 6.4 s | 8.9 s | 2.2 s |

## Files

`samples.parquet`: run, draw, sample, log_w (log p/q; 0 for plain MC), region, shed (some bus at VOLL), shed_buses. `regions.parquet`: region, lmp_<bus> ($/MWh, all 118 buses), shed_mw, spill_mw, runs. `design.parquet`: the no-OPF design study, per design and event. `estimates.parquet`: run, event, est, se, n, var_per_sample. `nested_draws.parquet`: per θ draw, bus-112 parameters and weight diagnostics. Errors regenerate from the seeds.

