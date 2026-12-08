# Importance sampling of load-shedding prices with a scan-built proposal, 118-bus copula study

Case and error model as in experiments/case118_nested (PGLib IEEE 118-bus, linear costs, VOLL and spill 1000 $/MWh, k = 99 uncertain loaded buses, Gaussian copula with Jones-Faddy marginals; Student-t ν = 7.708, g = 0; skew-t ν = 7.708, g = 0.0095). Event: some bus's LMP ≥ 999 $/MWh (load shedding); per-bus rates likewise. Errors and thresholds in MW (or in units of the bus's base sd), prices in $/MWh. The proposal uses only the network and the forecast (the scan below); no sampled shedding events enter it.

Seeds (np.random.default_rng): base 20261600; θ0 t / skew-t 20261601 / 20261602; known case IS 20261603 (plain MC: results/case118_is_prod, seed 20261504); nested inner samples t / skew-t 20261610 / 20261611, θ draws 20269100 / 20270100 (the allbus runs' own); design study 20262600 + 100·d + rep. The scan is deterministic.

## 1. Network scan (no samples)

Rays from the forecast to 30 sd_j at each of the 99 loaded buses j: the axis +e_j and the Gaussian conditional mean Σe_j/Σ_jj (Σ = diag(sd) R diag(sd)). Exit points from the region polytopes; one OPF solve per region entered. **318 OPF solves** (119 axis, 199 conditional-mean), 318 regions, 2.9 s; plus 90 QPs (nearest point of each shedding region entered, 1.8 s, no OPF).

Rays that reach a shedding region (threshold = load increase at bus j where shedding starts):

| bus | axis threshold (sd) | axis: VOLL at | cond. threshold (sd) | cond.: VOLL at (all regions crossed) |
|---|---|---|---|---|
| 1 | 29.4 | 1 | 28.5 | 1 |
| 4 | 21.7 | 4 | 18.2 | 4 |
| 6 | - | - | 25.4 | 6 |
| 11 | - | - | 27.5 | 8,9,10,15,30,38,42 |
| 15 | 18.9 | 15 | 13.9 | 15 |
| 18 | 23.8 | 18 | 21.3 | 18 |
| 19 | - | - | 25.8 | 15 |
| 27 | - | - | 20.3 | 27 |
| 32 | - | - | 24 | 27,32,114,115 |
| 34 | 15.1 | 34 | 13.5 | 34 |
| 36 | - | - | 26.2 | 34 |
| 40 | - | - | 21.5 | 42 |
| 41 | - | - | 26.9 | 42 |
| 42 | 20 | 42 | 14.6 | 42 |
| 45 | - | - | 29.9 | 45 |
| 49 | - | - | 24.6 | 49 |
| 54 | - | - | 26.3 | 49 |
| 56 | - | - | 29.9 | 49 |
| 59 | - | - | 21.9 | 27,42,48,49,75 |
| 60 | 24.5 | 60 | 21.4 | 60 |
| 70 | - | - | 23.3 | 70 |
| 74 | 21.1 | 74 | 18.7 | 74,75 |
| 75 | - | - | 23.7 | 75 |
| 76 | 27.9 | 76 | 22 | 75,76,118 |
| 77 | - | - | 29 | 75 |
| 78 | 19.5 | 78 | 18.6 | 78 |
| 80 | - | - | 26.8 | 75 |
| 90 | 15.7 | 90 | 15.1 | 90 |
| 110 | - | - | 27.1 | 103 |
| 112 | 9.36 | 112 | 9.36 | 112 |
| 116 | - | - | 26.5 | 42,75 |

Buses seen at VOLL in the earlier sampling, and whether the scan finds them on its own:

| bus | at VOLL in a scanned region | carrier of a scan mode |
|---|---|---|
| 112 | yes | yes |
| 90 | yes | yes |
| 34 | yes | yes |
| 78 | yes | yes |
| 74 | yes | yes |
| 15 | yes | yes |
| 4 | yes | yes |
| 18 | yes | yes |
| 19 | no | yes |
| 77 | no | yes |
| 32 | yes | yes |
| 76 | yes | yes |

Buses at VOLL in some scanned region: 1, 4, 6, 8, 9, 10, 15, 18, 27, 30, 32, 34, 38, 42, 45, 48, 49, 60, 70, 74, 75, 76, 78, 90, 103, 112, 114, 115, 118.

Modes. Each exit facet a·x ≤ β (of the last non-shedding region on a ray) bounds the no-shedding set if that set is convex, so a·x > β implies shedding (checked against the samples in section 6). Facets are grouped by their carrier buses (≥ 5% of var(a·x), independent approximation); one mixture component per group. P(θ0) is the closed-form mode probability under the t target (exact marginal tail for a facet on one bus; otherwise the larger of the one-big-jump sum over the carriers and the Gaussian tail of a·x); π(θ0) the component weight (γ as chosen in section 2).

| component | carriers | facets | min Gaussian distance (sd) | P(θ0), t | π(θ0), t |
|---|---|---|---|---|---|
| 11 | 112 | 1 | 9.36 | 3.01e-06 | 0.567 |
| 4 | 34, 35, 36, 43 | 2 | 10.48 | 8.82e-08 | 0.0971 |
| 10 | 90 | 2 | 14.73 | 6.29e-08 | 0.082 |
| 2 | 15, 19, 42 | 3 | 9.30 | 1.57e-08 | 0.041 |
| 9 | 78, 79 | 1 | 16.60 | 1.26e-08 | 0.0366 |
| 5 | 40, 41, 42 | 3 | 9.30 | 1.02e-08 | 0.033 |
| 7 | 70, 74 | 2 | 15.65 | 6.9e-09 | 0.0271 |
| 1 | 4, 11 | 1 | 13.63 | 5.41e-09 | 0.024 |
| 3 | 18, 19 | 2 | 17.07 | 2.68e-09 | 0.0169 |
| 6 | 59, 60 | 2 | 19.31 | 2.17e-09 | 0.0152 |
| 20 | 103, 104, 105, 106, 107, 110, 112 | 1 | 12.39 | 1.85e-09 | 0.014 |
| 8 | 70, 74, 75, 76, 118 | 2 | 14.39 | 8.42e-10 | 0.00948 |
| 0 | 1, 2, 3 | 2 | 26.14 | 7.44e-10 | 0.00891 |
| 14 | 27, 31, 32, 42 | 2 | 10.20 | 2.85e-10 | 0.00551 |
| 12 | 6, 7, 12 | 1 | 17.40 | 2.81e-10 | 0.00548 |
| 18 | 70, 74, 75, 76, 77, 118 | 1 | 10.58 | 1.92e-10 | 0.00452 |
| 15 | 44, 45, 46 | 1 | 21.90 | 1.44e-10 | 0.00392 |
| 17 | 70, 74, 75 | 1 | 12.33 | 9.1e-11 | 0.00312 |
| 13 | 11, 15, 40, 42 | 1 | 10.20 | 9.03e-11 | 0.0031 |
| 19 | 70, 74, 75, 76, 90, 118 | 1 | 11.08 | 1.55e-11 | 0.00129 |
| 16 | 42, 45, 49, 54, 56, 59 | 1 | 12.02 | 6.68e-12 | 0.000845 |

Nearest point (QP, Gaussian metric) of each shedding region the scan entered, the 15 nearest; carriers = buses with ≥ 5% of |x*/sd|²:

| region | VOLL at | distance (sd) | carriers (x*/sd) |
|---|---|---|---|
| 195 | 42 | 9.30 | 42,40 (5.9,4.0) |
| 150 | 15 | 9.31 | 15 (6.3) |
| 307 | 112 | 9.36 | 112 (9.4) |
| 167 | 27 | 9.37 | 27 (4.4) |
| 308 | 112 | 9.38 | 112 (9.4) |
| 118 | 112 | 9.38 | 112 (9.4) |
| 309 | 112 | 9.58 | 112 (9.4) |
| 199 | 42 | 9.58 | 42,40 (6.3,4.2) |
| 198 | 42 | 9.60 | 42,40 (6.4,4.2) |
| 166 | 27 | 10.22 | 27,32,15 (5.2,4.1,4.1) |
| 165 | 27 | 10.23 | 27,32,15 (5.2,4.1,4.1) |
| 149 | 15 | 10.25 | 15,19 (8.0,3.6) |
| 164 | 27 | 10.28 | 27,32,15 (5.2,4.1,4.1) |
| 53 | 42 | 10.31 | 42,40,41 (6.7,4.3,3.5) |
| 148 | 15 | 10.47 | 15,19 (8.2,3.8) |

## 2. Proposal choice (no OPF)

Defensive mixture, component m makes its carriers heavier: 1/ν_q = 1/ν + c (same g, clipped); π_m ∝ P_m^γ from the closed-form mode probabilities. 10 replicates × n = 100,000 at θ0 (t) per design; events: each bus's single-bus tail beyond its axis-scan threshold (exact from the marginal CDF), and their union 'any' (exact = sum). gain = p(1−p)/(n · empirical variance); se ratio = mean reported se / empirical sd. Stage 1: α = 0.9 over c × γ; stage 2: α at the best (c, γ). Chosen: largest 'any' gain with se ratio in [0.75, 1.33].

| α | c | γ | ESS frac | max w | 'any' mean/exact | 'any' gain | se ratio | bus 112 gain | median gain, other buses |
|---|---|---|---|---|---|---|---|---|---|
| 0.9 | 0.12 | 0.5 | 0.991 | 1.34 | 0.47 ± 0.11 | 23.9 | 0.767 | 22.5 | 1.9e+04 |
| 0.9 | 0.12 | 1 | 0.982 | 1.32 | 0.78 ± 0.13 | 19.2 | 0.785 | 18 | - |
| 0.9 | 0.2 | 0.5 | 0.968 | 1.74 | 0.96 ± 0.08 | 49.4 | 1.26 | 37.8 | 34 |
| 0.9 | 0.2 | 1 | 0.933 | 1.75 | 0.98 ± 0.16 | 12 | 0.635 | 33.4 | 1.17 |
| 0.9 | 0.27 | 0.5 | 0.912 | 2.6 | 1.06 ± 0.06 | 94 | 1.69 | 86.1 | 545 |
| 0.9 | 0.27 | 1 | 0.824 | 2.58 | 1.19 ± 0.12 | 21.9 | 0.923 | 82.3 | 2.25 |
| 0.5 | 0.2 | 0.5 | 0.990 | 1.32 | 0.83 ± 0.09 | 42.9 | 1.47 | 42.9 | 4.98e+03 |
| 0.8 | 0.2 | 0.5 | 0.974 | 1.62 | 0.91 ± 0.06 | 76.1 | 1.53 | 50.6 | 156 |
| 0.95 | 0.2 | 0.5 | 0.964 | 1.82 | 0.92 ± 0.10 | 28.4 | 0.896 | 28.2 | 49.5 |

**Chosen: α = 0.9, c = 0.2, γ = 0.5** (weights ≤ 10). Per-bus rows: design.parquet. Design study 637 s.

## 3. Validation against exact values

Single-bus tails from the same weighted samples as the shedding runs, against the exact marginal tail.

| run | event | exact | estimate ± se | z | hits | gain |
|---|---|---|---|---|---|---|
| theta0 t | x112 > 6 sd | 6.912e-05 | 6.8e-05 ± 1.2e-05 | -0.0559 | 47 | 5.14 |
| theta0 t | x112 > 9.5 sd | 2.694e-06 | 1.8e-06 ± 7.2e-07 | -1.21 | 9 | 52.3 |
| theta0 t | x1 > 29.36 sd (scan threshold) | 5.442e-10 | 0 ± 0 | - | 0 | - |
| theta0 t | x4 > 21.74 sd (scan threshold) | 5.404e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x15 > 18.90 sd (scan threshold) | 1.571e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x18 > 23.83 sd (scan threshold) | 2.681e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x34 > 15.05 sd (scan threshold) | 8.799e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x42 > 20.03 sd (scan threshold) | 1.011e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x60 > 24.50 sd (scan threshold) | 2.173e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x74 > 21.06 sd (scan threshold) | 6.898e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x76 > 27.85 sd (scan threshold) | 8.14e-10 | 0 ± 0 | - | 0 | - |
| theta0 t | x78 > 19.48 sd (scan threshold) | 1.246e-08 | 9.6e-12 ± 9.6e-12 | -1.3e+03 | 1 | 1.4e+09 |
| theta0 t | x90 > 15.74 sd (scan threshold) | 6.292e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x112 > 9.36 sd (scan threshold) | 3.009e-06 | 2.4e-06 ± 9.3e-07 | -0.629 | 10 | 34.4 |
| theta0 t | any scan threshold (exact = sum) | 3.217e-06 | 2.4e-06 ± 9.3e-07 | -0.851 | 11 | 36.8 |
| theta0 skewt | x112 > 6 sd | 9.932e-05 | 9.1e-05 ± 1.6e-05 | -0.546 | 46 | 4.12 |
| theta0 skewt | x112 > 9.5 sd | 4.517e-06 | 2.2e-06 ± 9.6e-07 | -2.4 | 9 | 48.5 |
| theta0 skewt | x1 > 29.36 sd (scan threshold) | 1.301e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x4 > 21.74 sd (scan threshold) | 1.18e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x15 > 18.90 sd (scan threshold) | 3.285e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x18 > 23.83 sd (scan threshold) | 6.02e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x34 > 15.05 sd (scan threshold) | 1.713e-07 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x42 > 20.03 sd (scan threshold) | 2.152e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x60 > 24.50 sd (scan threshold) | 4.919e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x74 > 21.06 sd (scan threshold) | 1.491e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x76 > 27.85 sd (scan threshold) | 1.915e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x78 > 19.48 sd (scan threshold) | 2.629e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x90 > 15.74 sd (scan threshold) | 1.243e-07 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x112 > 9.36 sd (scan threshold) | 5.02e-06 | 2.2e-06 ± 9.6e-07 | -2.92 | 9 | 53.9 |
| theta0 skewt | any scan threshold (exact = sum) | 5.437e-06 | 2.2e-06 ± 9.6e-07 | -3.36 | 9 | 58.4 |
| known IS (s = 1.5) | x112 > 6 sd | 0.0009096 | 0.00097 ± 7.4e-05 | 0.877 | 211 | 1.65 |
| known IS (s = 1.5) | x112 > 9.5 sd | 4.785e-05 | 3.7e-05 ± 7.5e-06 | -1.45 | 37 | 8.58 |
| nested t (B = 1000) | x112 > scan threshold, mean over draws | 1.349e-05 | 1.2e-05 ± 1.7e-06 | -1.14 | 128 | - |
| nested skewt (B = 1000) | x112 > scan threshold, mean over draws | 2.185e-05 | 2.1e-05 ± 3.5e-06 | -0.136 | 113 | - |

Known OPF case (t, θ0, every spread s = 1.5): IS n = 100,000 against plain MC n = 1,000,000 (results/case118_is_prod). gain = p̂(1−p̂)/(n_IS se_IS²), p̂ the plain estimate.

| event | IS ± se (hits) | plain ± se (count) | z | gain |
|---|---|---|---|---|
| any bus | 4.5e-05 ± 8.5e-06 (47) | 5.2e-05 ± 7.2e-06 (52) | -0.612 | 7.15 |
| bus 15 | 2.3e-06 ± 1.7e-06 (2) | 1e-06 ± 1e-06 (1) | 0.677 | 3.59 |
| bus 34 | 5.5e-06 ± 3.8e-06 (4) | 2e-06 ± 1.4e-06 (2) | 0.878 | 1.42 |
| bus 42 | 6.2e-10 ± 6.2e-10 (1) | 0 ± 0 (0) | 1 | 0 |
| bus 90 | 3.2e-07 ± 2.9e-07 (2) | 2e-06 ± 1.4e-06 (2) | -1.17 | 231 |
| bus 103 | 1.6e-08 ± 1.6e-08 (1) | 0 ± 0 (0) | 1 | 0 |
| bus 110 | 1.6e-08 ± 1.6e-08 (1) | 0 ± 0 (0) | 1 | 0 |
| bus 111 | 1.6e-08 ± 1.6e-08 (1) | 0 ± 0 (0) | 1 | 0 |
| bus 112 | 3.7e-05 ± 7.5e-06 (38) | 4.7e-05 ± 6.9e-06 (47) | -0.985 | 8.43 |

## 4. Shedding at θ0

n = 100,000 IS samples each. Plain MC at θ0 (allbus delta runs, 100,000 samples): t 0 events, skew-t 1 (bus 112). gain = p̂(1−p̂)/(n se²), p̂ the IS estimate. ✓ = trusted (≥ 10 shedding samples and event ESS ≥ 5).

| event | t: IS ± se | hits / event ESS | gain | skew-t: IS ± se | hits / event ESS | gain |
|---|---|---|---|---|---|---|
| any bus | 2.6e-06 ± 9.5e-07 ✓ | 12 / 7.4 | 28.7 | 2.5e-06 ± 1e-06 ✓ | 10 / 6.1 | 24.5 |
| bus 4 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 6 | 1.6e-07 ± 1.6e-07 | 1 / 1.0 | 63.9 | 0 ± 0 | 0 / 0.0 | - |
| bus 7 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 13 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 15 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 18 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 19 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 32 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 34 | 0 ± 0 | 0 / 0.0 | - | 3e-07 ± 3e-07 | 1 / 1.0 | 33.7 |
| bus 39 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 40 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 41 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 42 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 60 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 70 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 74 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 75 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 76 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 78 | 9.6e-12 ± 9.6e-12 | 1 / 1.0 | 1e+06 | 0 ± 0 | 0 / 0.0 | - |
| bus 90 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 103 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 107 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 110 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 111 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 112 | 2.4e-06 ± 9.3e-07 ✓ | 10 / 6.7 | 27.7 | 2.2e-06 ± 9.6e-07 | 9 / 5.2 | 23.6 |

## 5. Nested (B = 1000 θ draws × R = 1000)

Same θ draws as the allbus 'all' runs (per-draw means of b, s, 1/ν reproduce their draws.parquet to t 0, skewt 0). Per draw: π from that draw's b, s, ν, g (closed form), 1/ν_q = 1/ν_draw + c. Estimate = mean of the per-draw IS estimates, se from their spread (draws as clusters); plain MC: the allbus runs on the same draws, draw-cluster se. gain = (n_plain se_plain²)/(n_IS se_IS²).

| model | event | IS ± se | hits / event ESS | plain ± se (count) | z | gain |
|---|---|---|---|---|---|---|
| t | any bus | 1.7e-05 ± 2.1e-06 ✓ | 185 / 67.3 | 2.8e-05 ± 5.9e-06 (28) | -1.72 | 7.91 |
| t | bus 4 | 2.3e-07 ± 2.2e-07 | 3 / 1.2 | 1e-06 ± 1e-06 (1) | -0.748 | 21.1 |
| t | bus 13 | 5.7e-07 ± 5.7e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 15 | 1.4e-07 ± 1.1e-07 | 4 / 1.8 | 1e-06 ± 1e-06 (1) | -0.851 | 84.9 |
| t | bus 18 | 1.5e-07 ± 1.5e-07 | 2 / 1.0 | 1e-06 ± 1e-06 (1) | -0.84 | 44.1 |
| t | bus 19 | 5.2e-10 ± 5.2e-10 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 34 | 1.7e-06 ± 8.4e-07 | 13 / 4.1 | 1e-06 ± 1e-06 (1) | 0.525 | 1.43 |
| t | bus 39 | 1.4e-07 ± 1.2e-07 | 2 / 1.4 | 0 ± 0 (0) | 1.17 | 0 |
| t | bus 40 | 1.1e-07 ± 1.1e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 41 | 1.4e-07 ± 1.2e-07 | 2 / 1.4 | 0 ± 0 (0) | 1.2 | 0 |
| t | bus 42 | 4.9e-07 ± 2.8e-07 | 9 / 3.1 | 0 ± 0 (0) | 1.77 | 0 |
| t | bus 60 | 2.4e-09 ± 2.4e-09 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 70 | 9.4e-10 ± 9.4e-10 | 3 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 74 | 5.5e-07 ± 4.7e-07 | 4 / 1.4 | 0 ± 0 (0) | 1.19 | 0 |
| t | bus 75 | 5.6e-09 ± 5.6e-09 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 76 | 3.9e-09 ± 3.9e-09 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 78 | 3.6e-07 ± 3.4e-07 | 2 / 1.1 | 0 ± 0 (0) | 1.06 | 0 |
| t | bus 90 | 1.3e-06 ± 5.1e-07 ✓ | 10 / 6.1 | 2e-06 ± 1.4e-06 (2) | -0.497 | 7.73 |
| t | bus 107 | 1.2e-07 ± 1.2e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 112 | 1.2e-05 ± 1.7e-06 ✓ | 128 / 51.7 | 2.1e-05 ± 5e-06 (21) | -1.8 | 8.72 |
| skewt | any bus | 2.7e-05 ± 3.7e-06 ✓ | 159 / 74.7 | 3e-05 ± 5.4e-06 (30) | -0.425 | 2.11 |
| skewt | bus 6 | 3e-07 ± 1.8e-07 | 3 / 2.6 | 0 ± 0 (0) | 1.62 | 0 |
| skewt | bus 7 | 1.5e-07 ± 1.5e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 15 | 7.6e-07 ± 5.5e-07 | 2 / 2.0 | 1e-06 ± 1e-06 (1) | -0.208 | 3.36 |
| skewt | bus 18 | 1.3e-08 ± 1.3e-08 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 32 | 1.3e-07 ± 1.3e-07 | 1 / 1.0 | 1e-06 ± 1e-06 (1) | -0.867 | 63.2 |
| skewt | bus 34 | 1.8e-06 ± 7.2e-07 ✓ | 13 / 6.4 | 4e-06 ± 2e-06 (4) | -1.03 | 7.73 |
| skewt | bus 42 | 1e-06 ± 5.2e-07 | 7 / 3.7 | 0 ± 0 (0) | 1.93 | 0 |
| skewt | bus 70 | 1e-07 ± 1e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 74 | 5.4e-07 ± 2.7e-07 | 7 / 4.1 | 2e-06 ± 1.4e-06 (2) | -1.01 | 28 |
| skewt | bus 76 | 3.3e-08 ± 3.3e-08 | 2 / 1.0 | 1e-06 ± 1e-06 (1) | -0.966 | 900 |
| skewt | bus 78 | 3.8e-07 ± 3.8e-07 | 1 / 1.0 | 3e-06 ± 1.7e-06 (3) | -1.48 | 20.9 |
| skewt | bus 90 | 7.2e-07 ± 4.5e-07 | 6 / 2.5 | 2e-06 ± 1.4e-06 (2) | -0.864 | 9.78 |
| skewt | bus 103 | 5e-08 ± 3.7e-08 | 2 / 1.9 | 0 ± 0 (0) | 1.36 | 0 |
| skewt | bus 110 | 3.2e-08 ± 3.2e-08 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 111 | 3.2e-08 ± 3.2e-08 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 112 | 2.1e-05 ± 3.5e-06 ✓ | 114 / 54.9 | 1.6e-05 ± 4e-06 (16) | 1.02 | 1.29 |

t, any bus: variance of the per-draw estimates 4.46e-09, of which within-draw IS noise (mean s²/R) 4.38e-09; draws with a nonzero IS estimate 170 of 1000 (plain MC: 25); share of the mean in the largest 1 / 10 draws 0.04 / 0.29; correlation of per-draw IS and plain estimates 0.12.

skewt, any bus: variance of the per-draw estimates 1.38e-08, of which within-draw IS noise (mean s²/R) 9.91e-09; draws with a nonzero IS estimate 144 of 1000 (plain MC: 30); share of the mean in the largest 1 / 10 draws 0.07 / 0.32; correlation of per-draw IS and plain estimates 0.21.

## 6. Weight diagnostics and facet check

ESS frac = (Σw)²/(n Σw²); event ESS over the shedding samples; top-1 / top-5 = share of Σ w·1{shed} in the largest 1 / 5 event weights. Nested rows pool all draws.

| run | n | mean w ± se | ESS frac | max w | shedding samples | event ESS | top-1 | top-5 |
|---|---|---|---|---|---|---|---|---|
| theta0 t | 100,000 | 0.9997 ± 0.0006 | 0.968 | 1.72 | 12 | 7.4 | 0.232 | 0.712 |
| theta0 skewt | 100,000 | 0.9986 ± 0.0006 | 0.969 | 1.72 | 10 | 6.1 | 0.23 | 0.844 |
| known IS | 100,000 | 0.9995 ± 0.0006 | 0.969 | 1.73 | 47 | 28.1 | 0.076 | 0.274 |
| nested t | 1,000,000 | 1.0002 ± 0.0002 | 0.945 | 2.81 | 185 | 67.3 | 0.0403 | 0.157 |
| nested skewt | 1,000,000 | 1.0000 ± 0.0002 | 0.946 | 3.14 | 159 | 74.7 | 0.0406 | 0.141 |

Samples by (shedding, some scan facet violated). Convexity predicts no (no shed, facet) samples; (shed, no facet) samples are shedding modes the scan's facets miss.

| run | no shed, no facet | no shed, facet | shed, no facet | shed, facet |
|---|---|---|---|---|
| known IS | 99,953 | 0 | 0 | 47 |
| nested skewt | 999,841 | 0 | 0 | 159 |
| nested t | 999,815 | 0 | 2 | 183 |
| theta0 skewt | 99,990 | 0 | 0 | 10 |
| theta0 t | 99,988 | 0 | 0 | 12 |

## 7. OPF solves

Every run's region cache starts from the scan's 318 regions. new solves = cache misses during sampling (one OPF each); regions sampled = distinct regions holding samples, of which found by the scan. Plain MC reference (no scan): θ0 100k samples 643 (t) / 508 (skew-t) solves; nested 1M 2,828 / 2,776; known case 1M 15,948.

| run | samples | scan solves | new solves | regions sampled | of which from scan | samples in scan regions | plain MC: samples / solves |
|---|---|---|---|---|---|---|---|
| theta0 t | 100,000 | 318 | 627 | 643 | 16 | 58.9% | 100,000 / 643 |
| theta0 skewt | 100,000 | 318 | 566 | 580 | 14 | 59.2% | 100,000 / 508 |
| known IS | 100,000 | 318 | 4136 | 4169 | 33 | 40.0% | 1,000,000 / 15,948 |
| nested t | 1,000,000 | 318 | 3027 | 3080 | 53 | 57.5% | 1,000,000 / 2,828 |
| nested skewt | 1,000,000 | 318 | 2889 | 2950 | 61 | 57.5% | 1,000,000 / 2,776 |

Timing (serial, one thread):

| run | sampling + weights | look-up | solve time | total |
|---|---|---|---|---|
| theta0 t | 7.1 s | 8.4 s | 2.5 s | 18.4 s |
| theta0 skewt | 7.6 s | 8.4 s | 2.2 s | 18.4 s |
| known IS | 7.3 s | 39.2 s | 16.7 s | 65.3 s |
| nested t | 123.5 s | 94.6 s | 12.1 s | 235.4 s |
| nested skewt | 125.4 s | 89.3 s | 11.7 s | 231.5 s |

## Files

`scan.parquet`: per ray (family axis / cond, bus, threshold MW and sd, first shedding region, VOLL buses, all VOLL buses reached). `modes.parquet`: per facet (component, carriers, rays, Gaussian distance, β). `scan_regions.parquet`: QP nearest points. `region_cache.npz`: the scan's regions as A ξ ≤ b in errors ξ (MW) relative to the forecast pd0 (stacked rows, `offsets`), with pd0, loaded, lmp, bus_ids; for another forecast pd1 on the same loaded buses b1 = b − A (pd1 − pd0)[loaded]. `regions.parquet`: every region (6554): LMP at all 118 buses, scan flag, shed MW, LP basis and nonpositive-load buses (the key), runs. `design.parquet`, `estimates.parquet`, `nested_draws.parquet`, `solves.parquet`, `samples.parquet` (run, draw, sample, log_w, component, region, facet_hit, shed, shed_buses, in_scan).

