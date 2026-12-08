# Importance sampling of load-shedding prices with a scan-built proposal, 118-bus copula study

Case and error model as in experiments/case118_nested (PGLib IEEE 118-bus, linear costs, VOLL and spill 1000 $/MWh, k = 99 uncertain loaded buses, Gaussian copula with Jones-Faddy marginals; Student-t ν = 7.708, g = 0; skew-t ν = 7.708, g = 0.0095). Event: some bus's LMP ≥ 999 $/MWh (load shedding); per-bus rates likewise. Errors and thresholds in MW (or in units of the bus's base sd), prices in $/MWh. The proposal uses only the network and the forecast (the scan below); no sampled shedding events enter it.

Seeds (np.random.default_rng): base 20261600; θ0 t / skew-t 20261601 / 20261602; known case IS 20261603 (plain MC: results/case118_is_prod, seed 20261504); nested inner samples t / skew-t 20261610 / 20261611, θ draws 20269100 / 20270100 (the allbus runs' own); settings study 20264800 (bootstrap 20264850). The scan is deterministic.

## 1. Network scan (no samples)

Rays from the forecast to 30 sd_j at each of the 99 loaded buses j: the axis +e_j and the Gaussian conditional mean Σe_j/Σ_jj (Σ = diag(sd) R diag(sd)). Exit points from the region polytopes; one OPF solve per region entered. **333 OPF solves** (134 axis, 199 conditional-mean), 333 regions, 3.5 s; plus 93 QPs (nearest point of each shedding region entered, 2.0 s, no OPF).

Rays that reach a shedding region (threshold = load increase at bus j where shedding starts):

| bus | axis threshold (sd) | axis: VOLL at | cond. threshold (sd) | cond.: VOLL at (all regions crossed) |
|---|---|---|---|---|
| 1 | 26.7 | 1 | 25.9 | 1 |
| 4 | 19.7 | 4 | 17 | 4 |
| 6 | 28.6 | 6 | 23.8 | 6 |
| 11 | - | - | 27.4 | 8,9,10,30,38,42 |
| 15 | 17.3 | 15 | 13.2 | 15 |
| 18 | 21.7 | 18 | 19.7 | 18 |
| 19 | - | - | 25.3 | 15 |
| 27 | 28.7 | 27 | 19.5 | 27 |
| 31 | - | - | 29.6 | 27 |
| 32 | - | - | 23.4 | 27,32,114,115 |
| 34 | 13.7 | 34 | 12.5 | 34 |
| 35 | - | - | 28.9 | 34 |
| 36 | - | - | 24.8 | 34 |
| 40 | - | - | 20.8 | 42 |
| 41 | - | - | 25.9 | 42 |
| 42 | 18.3 | 42 | 13.8 | 42 |
| 43 | - | - | 29.7 | 34 |
| 45 | - | - | 27.6 | 45 |
| 49 | - | - | 24.4 | 49 |
| 54 | - | - | 26.3 | 49 |
| 55 | 28.8 | 55 | 28.2 | 55 |
| 59 | - | - | 21.9 | 27,42,48,49,75 |
| 60 | 22.4 | 60 | 20 | 60 |
| 70 | - | - | 22.3 | 70 |
| 74 | 19.2 | 74 | 17.2 | 74,75 |
| 75 | - | - | 23 | 75 |
| 76 | 25.4 | 76 | 20.6 | 75,76,118 |
| 77 | - | - | 29 | 75 |
| 78 | 17.8 | 78 | 17.1 | 78 |
| 79 | - | - | 29.3 | 78 |
| 80 | - | - | 27.4 | 75 |
| 90 | 14.5 | 90 | 14 | 90 |
| 103 | - | - | 28.3 | 103 |
| 107 | - | - | 29.9 | 103 |
| 110 | - | - | 25.5 | 103 |
| 112 | 8.52 | 112 | 8.52 | 112 |
| 116 | - | - | 27.4 | 42,75 |
| 118 | - | - | 29.5 | 75 |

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

Buses at VOLL in some scanned region: 1, 4, 6, 8, 9, 10, 15, 18, 27, 30, 32, 34, 38, 42, 45, 48, 49, 55, 60, 70, 74, 75, 76, 78, 90, 103, 112, 114, 115, 118.

Modes. Each exit facet a·x ≤ β (of the last non-shedding region on a ray) bounds the no-shedding set if that set is convex, so a·x > β implies shedding (checked against the samples in section 6). Facets are grouped by their carrier buses (≥ 5% of var(a·x), independent approximation); one mixture component per group. P(θ0) is the closed-form mode probability under the t target (exact marginal tail for a facet on one bus; otherwise the larger of the one-big-jump sum over the carriers and the Gaussian tail of a·x); π(θ0) the component weight (γ as chosen in section 2).

| component | carriers | facets | min Gaussian distance (sd) | P(θ0), t | π(θ0), t |
|---|---|---|---|---|---|
| 14 | 112 | 1 | 8.52 | 6.36e-06 | 0.931 |
| 6 | 34, 35, 36, 43 | 3 | 9.66 | 2.02e-07 | 0.0296 |
| 13 | 90 | 2 | 13.67 | 1.29e-07 | 0.0188 |
| 3 | 15, 19, 42 | 3 | 8.74 | 3.56e-08 | 0.00521 |
| 12 | 78, 79 | 1 | 15.21 | 2.92e-08 | 0.00427 |
| 7 | 40, 41, 42 | 3 | 8.76 | 2.31e-08 | 0.00338 |
| 10 | 70, 74 | 2 | 14.53 | 1.62e-08 | 0.00238 |
| 1 | 4, 11 | 1 | 12.75 | 1.33e-08 | 0.00194 |
| 4 | 18, 19 | 2 | 16.04 | 6.47e-09 | 0.000947 |
| 9 | 59, 60 | 2 | 18.05 | 5.13e-09 | 0.000751 |
| 23 | 103, 104, 105, 106, 107, 110, 112 | 1 | 11.43 | 4.5e-09 | 0.000659 |
| 11 | 70, 74, 75, 76, 118 | 3 | 10.54 | 2.05e-09 | 0.0003 |
| 0 | 1, 2, 3 | 1 | 23.81 | 1.36e-09 | 0.000199 |
| 5 | 27, 31, 32, 115 | 1 | 10.33 | 8.06e-10 | 0.000118 |
| 2 | 6, 7, 12 | 1 | 16.86 | 8.02e-10 | 0.000117 |
| 8 | 55, 56 | 1 | 27.60 | 7.55e-10 | 0.000111 |
| 20 | 55 | 1 | 26.84 | 7.4e-10 | 0.000108 |
| 16 | 27, 31, 32, 42, 115 | 1 | 9.90 | 7.02e-10 | 0.000103 |
| 22 | 70, 74, 75, 76, 77, 118 | 1 | 9.99 | 4.86e-10 | 7.11e-05 |
| 17 | 27, 31, 32, 42 | 2 | 9.64 | 3.9e-10 | 5.71e-05 |
| 18 | 44, 45, 46 | 1 | 20.31 | 3.65e-10 | 5.35e-05 |
| 21 | 70, 74, 75 | 1 | 11.65 | 2.28e-10 | 3.34e-05 |
| 15 | 11, 15, 40, 42 | 1 | 9.66 | 2.19e-10 | 3.21e-05 |
| 24 | 42, 74, 75, 76 | 1 | 10.09 | 4.65e-11 | 6.8e-06 |
| 19 | 42, 45, 49, 54, 56, 59 | 1 | 11.46 | 1.68e-11 | 2.47e-06 |

Nearest point (QP, Gaussian metric) of each shedding region the scan entered, the 15 nearest; carriers = buses with ≥ 5% of |x*/sd|²:

| region | VOLL at | distance (sd) | carriers (x*/sd) |
|---|---|---|---|
| 321 | 112 | 8.52 | 112 (8.5) |
| 322 | 112 | 8.55 | 112 (8.5) |
| 133 | 112 | 8.55 | 112 (8.5) |
| 159 | 15 | 8.75 | 15 (5.9) |
| 323 | 112 | 8.75 | 112 (8.5) |
| 207 | 42 | 8.76 | 42,40 (5.6,3.7) |
| 180 | 27 | 8.86 | 27 (4.1) |
| 211 | 42 | 8.97 | 42,40 (5.9,3.8) |
| 210 | 42 | 8.99 | 42,40 (6.0,3.8) |
| 158 | 15 | 9.49 | 15,19 (7.3,3.2) |
| 61 | 42 | 9.61 | 42,40,41 (6.3,3.9,3.2) |
| 193 | 34 | 9.66 | 34,36,35,43 (7.5,3.8,3.2,3.1) |
| 179 | 27 | 9.66 | 27,32 (4.8,3.7) |
| 178 | 27 | 9.67 | 27,32 (4.8,3.8) |
| 157 | 15 | 9.71 | 15,19 (7.5,3.5) |

## 2. Proposal choice (no OPF)

Defensive mixture, component m makes its carriers heavier: 1/ν_q = 1/ν + c (same g, clipped); π_m ∝ P_m^γ from the closed-form mode probabilities. A setting is (α, c, γ). One run of n = 1,000,000 samples at θ0 (t) from the heaviest setting h = (α 0.95, c 0.318602, γ 1), 22 s; every setting s is evaluated from these samples by reweighting (0.2 s). Events f: each bus's single-bus tail beyond its axis-scan threshold (exact from the marginal CDF), and their union 'any' (exact P = sum). Var_s = mean over the samples of (p/h)(p/q_s) f, minus P²; gain = P(1−P) / Var_s (plain MC variance per sample over IS variance per sample). ± bootstrap se (200 resamples of all n samples, shared by the settings, so the ratio to the best setting has its own se). max w: largest (p/h)(p/q_s) among the samples where 'any' occurs. Chosen: the largest 'any' gain.

h's own estimate mean((p/h) f) against the exact value (the study's only check of an estimate):

| event | hits under h | estimate / exact | z |
|---|---|---|---|
| any | 368 | 1.08 ± 0.08 | 0.96 |
| 15 | 2 | 2.12 ± 1.84 | 0.605 |
| 34 | 5 | 0.98 ± 0.47 | -0.0322 |
| 74 | 1 | 8.76 ± 8.76 | 0.886 |
| 112 | 360 | 1.09 ± 0.08 | 1.11 |

worst bus: the minimum over the buses with hits under h of the setting's per-bus gain.

| α | c | γ | 'any' gain | ratio to best | bus 112 gain | worst-bus gain | max w |
|---|---|---|---|---|---|---|---|
| 0.8 | 0.12 | 0.5 | 7.64 ± 0.682 | 0.259 ± 0.0173 | 7.41 ± 0.676 | 2.41 ± 2.12 | 0.0158 |
| 0.8 | 0.12 | 1 | 9.78 ± 1.38 | 0.332 ± 0.0161 | 11.6 ± 1.07 | 0.252 ± 2 | 0.0645 |
| 0.8 | 0.16 | 0.5 | 11.4 ± 1.05 | 0.385 ± 0.0273 | 10.9 ± 1.02 | 5.61 ± 3.22 | 0.0118 |
| 0.8 | 0.16 | 1 | 15.1 ± 2.01 | 0.513 ± 0.0183 | 17.4 ± 1.64 | 0.435 ± 3.48 | 0.0373 |
| 0.8 | 0.2 | 0.5 | 14.8 ± 1.4 | 0.501 ± 0.0367 | 14.1 ± 1.35 | 9.95 ± 3.94 | 0.0097 |
| 0.8 | 0.2 | 1 | 20.5 ± 2.53 | 0.694 ± 0.0138 | 22.7 ± 2.18 | 0.679 ± 5.21 | 0.0239 |
| 0.8 | 0.24 | 0.5 | 17 ± 1.64 | 0.577 ± 0.0431 | 16.1 ± 1.57 | 13.8 ± 4.39 | 0.0089 |
| 0.8 | 0.24 | 1 | 24.3 ± 2.86 | 0.823 ± 0.0057 | 26.1 ± 2.55 | 0.895 ± 6.96 | 0.0181 |
| 0.8 | 0.27 | 0.5 | 17.3 ± 1.68 | 0.587 ± 0.0442 | 16.3 ± 1.6 | 14.9 ± 4.44 | 0.009 |
| 0.8 | 0.27 | 1 | 25 ± 2.9 | 0.848 ± 0.00069 | 26.4 ± 2.61 | 0.955 ± 7.69 | 0.017 |
| 0.8 | 0.3 | 0.5 | 15.8 ± 1.54 | 0.535 ± 0.0404 | 14.9 ± 1.47 | 13.1 ± 4.07 | 0.01 |
| 0.8 | 0.3 | 1 | 22.9 ± 2.68 | 0.778 ± 0.0045 | 24.1 ± 2.39 | 0.857 ± 7.37 | 0.0189 |
| 0.8 | 0.318602 | 0.5 | 13.6 ± 1.33 | 0.461 ± 0.0347 | 12.8 ± 1.27 | 10.1 ± 3.61 | 0.0116 |
| 0.8 | 0.318602 | 1 | 19.7 ± 2.35 | 0.668 ± 0.0066 | 20.7 ± 2.06 | 0.694 ± 6.37 | 0.0234 |
| 0.9 | 0.12 | 0.5 | 8.47 ± 0.758 | 0.287 ± 0.0191 | 8.21 ± 0.75 | 2.7 ± 2.35 | 0.0144 |
| 0.9 | 0.12 | 1 | 10.8 ± 1.56 | 0.367 ± 0.0192 | 13 ± 1.19 | 0.269 ± 2.2 | 0.0604 |
| 0.9 | 0.16 | 0.5 | 12.6 ± 1.17 | 0.429 ± 0.0304 | 12.1 ± 1.14 | 6.3 ± 3.58 | 0.0106 |
| 0.9 | 0.16 | 1 | 16.8 ± 2.27 | 0.571 ± 0.0214 | 19.4 ± 1.84 | 0.476 ± 3.87 | 0.0341 |
| 0.9 | 0.2 | 0.5 | 16.5 ± 1.56 | 0.559 ± 0.041 | 15.7 ± 1.51 | 11.2 ± 4.38 | 0.0088 |
| 0.9 | 0.2 | 1 | 22.9 ± 2.85 | 0.775 ± 0.016 | 25.4 ± 2.45 | 0.75 ± 5.82 | 0.0216 |
| 0.9 | 0.24 | 0.5 | 19 ± 1.83 | 0.645 ± 0.0482 | 18 ± 1.75 | 15.6 ± 4.9 | 0.008 |
| 0.9 | 0.24 | 1 | 27.2 ± 3.21 | 0.921 ± 0.0067 | 29.2 ± 2.86 | 0.992 ± 7.79 | 0.0163 |
| 0.9 | 0.27 | 0.5 | 19.3 ± 1.88 | 0.655 ± 0.0494 | 18.2 ± 1.79 | 16.8 ± 4.95 | 0.0081 |
| 0.9 | 0.27 | 1 | 28 ± 3.26 | 0.949 ± 0.00023 | 29.6 ± 2.93 | 1.06 ± 8.61 | 0.0153 |
| 0.9 | 0.3 | 0.5 | 17.6 ± 1.72 | 0.597 ± 0.0451 | 16.6 ± 1.64 | 14.7 ± 4.53 | 0.009 |
| 0.9 | 0.3 | 1 | 25.7 ± 3.01 | 0.87 ± 0.005 | 26.9 ± 2.68 | 0.95 ± 8.25 | 0.0171 |
| 0.9 | 0.318602 | 0.5 | 15.2 ± 1.49 | 0.514 ± 0.0387 | 14.3 ± 1.41 | 11.3 ± 4.01 | 0.0105 |
| 0.9 | 0.318602 | 1 | 22 ± 2.64 | 0.747 ± 0.0077 | 23.2 ± 2.3 | 0.766 ± 7.13 | 0.0212 |
| 0.95 | 0.12 | 0.5 | 8.88 ± 0.795 | 0.301 ± 0.0201 | 8.6 ± 0.788 | 2.84 ± 2.46 | 0.0138 |
| 0.95 | 0.12 | 1 | 11.3 ± 1.66 | 0.384 ± 0.0207 | 13.6 ± 1.26 | 0.277 ± 2.3 | 0.0585 |
| 0.95 | 0.16 | 0.5 | 13.3 ± 1.23 | 0.451 ± 0.0319 | 12.7 ± 1.2 | 6.65 ± 3.76 | 0.0101 |
| 0.95 | 0.16 | 1 | 17.7 ± 2.4 | 0.6 ± 0.023 | 20.5 ± 1.94 | 0.496 ± 4.06 | 0.0327 |
| 0.95 | 0.2 | 0.5 | 17.4 ± 1.64 | 0.588 ± 0.0431 | 16.5 ± 1.58 | 11.8 ± 4.61 | 0.0083 |
| 0.95 | 0.2 | 1 | 24.1 ± 3 | 0.816 ± 0.0172 | 26.7 ± 2.58 | 0.785 ± 6.12 | 0.0207 |
| 0.95 | 0.24 | 0.5 | 20 ± 1.93 | 0.678 ± 0.0507 | 18.9 ± 1.85 | 16.4 ± 5.15 | 0.0076 |
| 0.95 | 0.24 | 1 | 28.6 ± 3.39 | 0.97 ± 0.0072 | 30.7 ± 3.01 | 1.04 ± 8.21 | 0.0156 |
| 0.95 | 0.27 | 0.5 | 20.3 ± 1.98 | 0.69 ± 0.052 | 19.2 ± 1.89 | 17.7 ± 5.21 | 0.0077 |
| 0.95 | 0.27 | 1 | 29.5 ± 3.44 | 1 ± 0 | 31.2 ± 3.08 | 1.11 ± 9.07 | 0.0146 |
| 0.95 | 0.3 | 0.5 | 18.5 ± 1.81 | 0.628 ± 0.0475 | 17.5 ± 1.73 | 15.5 ± 4.77 | 0.0086 |
| 0.95 | 0.3 | 1 | 27 ± 3.17 | 0.916 ± 0.0053 | 28.4 ± 2.82 | 0.996 ± 8.69 | 0.0163 |
| 0.95 | 0.318602 | 0.5 | 15.9 ± 1.56 | 0.54 ± 0.0407 | 15 ± 1.49 | 11.9 ± 4.21 | 0.01 |
| 0.95 | 0.318602 | 1 | 23.2 ± 2.78 | 0.786 ± 0.0082 | 24.4 ± 2.43 | 0.803 ± 7.51 | 0.0202 |

**Production (fixed, PROD_SETTING): α = 0.95, c = 0.27, γ = 1** (weights ≤ 20); this run's settings-study best 'any': α = 0.95, c = 0.270, γ = 1. Per-bus rows: design.parquet. Settings study 22 s.

## 3. Validation against exact values

Single-bus tails from the same weighted samples as the shedding runs, against the exact marginal tail.

| run | event | exact | estimate ± se | z | hits | gain |
|---|---|---|---|---|---|---|
| theta0 t | x112 > 6 sd | 7.232e-05 | 8.5e-05 ± 1e-05 | 1.19 | 101 | 6.74 |
| theta0 t | x112 > 9.5 sd | 2.923e-06 | 2e-06 ± 5.5e-07 | -1.76 | 21 | 97.1 |
| theta0 t | x1 > 26.66 sd (scan threshold) | 1.357e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x4 > 19.70 sd (scan threshold) | 1.326e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x6 > 28.59 sd (scan threshold) | 8e-10 | 0 ± 0 | - | 0 | - |
| theta0 t | x15 > 17.28 sd (scan threshold) | 3.55e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x18 > 21.68 sd (scan threshold) | 6.46e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x27 > 28.72 sd (scan threshold) | 7.746e-10 | 0 ± 0 | - | 0 | - |
| theta0 t | x34 > 13.69 sd (scan threshold) | 2.012e-07 | 2.3e-07 ± 2.3e-07 | 0.115 | 1 | 38.9 |
| theta0 t | x42 > 18.33 sd (scan threshold) | 2.283e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x55 > 28.81 sd (scan threshold) | 7.549e-10 | 0 ± 0 | - | 0 | - |
| theta0 t | x60 > 22.36 sd (scan threshold) | 5.131e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x74 > 19.18 sd (scan threshold) | 1.622e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x76 > 25.37 sd (scan threshold) | 1.973e-09 | 0 ± 0 | - | 0 | - |
| theta0 t | x78 > 17.76 sd (scan threshold) | 2.892e-08 | 0 ± 0 | - | 0 | - |
| theta0 t | x90 > 14.54 sd (scan threshold) | 1.286e-07 | 0 ± 0 | - | 0 | - |
| theta0 t | x112 > 8.52 sd (scan threshold) | 6.357e-06 | 6.9e-06 ± 1.5e-06 | 0.39 | 35 | 29.6 |
| theta0 t | any scan threshold (exact = sum) | 6.82e-06 | 7.2e-06 ± 1.5e-06 | 0.226 | 36 | 31 |
| theta0 skewt | x112 > 6 sd | 9.968e-05 | 0.0001 ± 1.3e-05 | 0.145 | 90 | 5.76 |
| theta0 skewt | x112 > 9.5 sd | 4.612e-06 | 4.1e-06 ± 1.1e-06 | -0.517 | 26 | 41 |
| theta0 skewt | x1 > 26.66 sd (scan threshold) | 2.849e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x4 > 19.70 sd (scan threshold) | 2.569e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x6 > 28.59 sd (scan threshold) | 1.71e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x15 > 17.28 sd (scan threshold) | 6.634e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x18 > 21.68 sd (scan threshold) | 1.284e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x27 > 28.72 sd (scan threshold) | 1.658e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x34 > 13.69 sd (scan threshold) | 3.525e-07 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x42 > 18.33 sd (scan threshold) | 4.336e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x55 > 28.81 sd (scan threshold) | 1.617e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x60 > 22.36 sd (scan threshold) | 1.028e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x74 > 19.18 sd (scan threshold) | 3.119e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x76 > 25.37 sd (scan threshold) | 4.088e-09 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x78 > 17.76 sd (scan threshold) | 5.445e-08 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x90 > 14.54 sd (scan threshold) | 2.292e-07 | 0 ± 0 | - | 0 | - |
| theta0 skewt | x112 > 8.52 sd (scan threshold) | 9.717e-06 | 6.5e-06 ± 1.5e-06 | -2.07 | 31 | 41.1 |
| theta0 skewt | any scan threshold (exact = sum) | 1.055e-05 | 6.5e-06 ± 1.5e-06 | -2.62 | 31 | 44.7 |
| known IS (s = 1.5) | x112 > 6 sd | 0.0009286 | 0.00094 ± 7e-05 | 0.22 | 268 | 1.9 |
| known IS (s = 1.5) | x112 > 9.5 sd | 5.026e-05 | 4e-05 ± 6.2e-06 | -1.62 | 75 | 13.2 |
| nested t (B = 1000) | x112 > scan threshold, mean over draws | 3.645e-05 | 3.3e-05 ± 4.2e-06 | -0.935 | 263 | - |
| nested skewt (B = 1000) | x112 > scan threshold, mean over draws | 4.85e-05 | 4.6e-05 ± 5.6e-06 | -0.422 | 257 | - |

Known OPF case (t, θ0, every spread s = 1.5): IS n = 100,000 against plain MC n = 1,000,000 (results/case118_is_prod). gain = p̂(1−p̂)/(n_IS se_IS²), p̂ the plain estimate.

| event | IS ± se (hits) | plain ± se (count) | z | gain |
|---|---|---|---|---|
| any bus | 0.00014 ± 2.2e-05 (114) | 0.00011 ± 1e-05 (105) | 1.39 | 2.1 |
| bus 15 | 1.1e-05 ± 1.1e-05 (1) | 4e-06 ± 2e-06 (4) | 0.628 | 0.327 |
| bus 34 | 2.4e-05 ± 1.4e-05 (8) | 7e-06 ± 2.6e-06 (7) | 1.18 | 0.357 |
| bus 42 | 0 ± 0 (0) | 1e-06 ± 1e-06 (1) | -1 | - |
| bus 78 | 0 ± 0 (0) | 1e-06 ± 1e-06 (1) | -1 | - |
| bus 90 | 3.8e-06 ± 3.8e-06 (1) | 6e-06 ± 2.4e-06 (6) | -0.487 | 4.16 |
| bus 112 | 0.0001 ± 1.3e-05 (104) | 8.6e-05 ± 9.3e-06 (86) | 0.91 | 5.16 |

## 4. Shedding at θ0

n = 100,000 IS samples each. Plain MC at θ0 (allbus delta runs, 100,000 samples): t 0 events, skew-t 1 (bus 112). gain = p̂(1−p̂)/(n se²), p̂ the IS estimate. ✓ = trusted (≥ 10 shedding samples and event ESS ≥ 5).

| event | t: IS ± se | hits / event ESS | gain | skew-t: IS ± se | hits / event ESS | gain |
|---|---|---|---|---|---|---|
| any bus | 7.2e-06 ± 1.5e-06 ✓ | 36 / 23.3 | 32.5 | 1e-05 ± 3.7e-06 ✓ | 33 / 7.7 | 7.54 |
| bus 3 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 4 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 6 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 13 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 15 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 18 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 32 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 34 | 2.3e-07 ± 2.3e-07 | 1 / 1.0 | 44 | 3.3e-06 ± 3.3e-06 | 1 / 1.0 | 3 |
| bus 36 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 39 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 40 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 41 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 42 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 43 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 52 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 55 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 60 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 74 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 75 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 76 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 77 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 78 | 0 ± 0 | 0 / 0.0 | - | 4.2e-07 ± 4.2e-07 | 1 / 1.0 | 24.1 |
| bus 79 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 90 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 103 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 105 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 107 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 110 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 111 | 0 ± 0 | 0 / 0.0 | - | 0 ± 0 | 0 / 0.0 | - |
| bus 112 | 6.9e-06 ± 1.5e-06 ✓ | 35 / 22.3 | 32.3 | 6.5e-06 ± 1.5e-06 ✓ | 31 / 18.0 | 27.6 |

## 5. Nested (B = 1000 θ draws × R = 1000)

Same θ draws as the allbus 'all' runs (per-draw means of b, s, 1/ν reproduce their draws.parquet to t 0, skewt 0). Per draw: π from that draw's b, s, ν, g (closed form), 1/ν_q = 1/ν_draw + c. Estimate = mean of the per-draw IS estimates, se from their spread (draws as clusters); plain MC: the allbus runs on the same draws, draw-cluster se. gain = (n_plain se_plain²)/(n_IS se_IS²).

| model | event | IS ± se | hits / event ESS | plain ± se (count) | z | gain |
|---|---|---|---|---|---|---|
| t | any bus | 4.7e-05 ± 4.9e-06 ✓ | 353 / 110.0 | 6.9e-05 ± 9.1e-06 (69) | -2.16 | 3.5 |
| t | bus 4 | 4e-07 ± 3e-07 | 3 / 1.8 | 2e-06 ± 1.4e-06 (2) | -1.11 | 22.7 |
| t | bus 13 | 4.9e-07 ± 4.9e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 15 | 2.8e-06 ± 1.4e-06 | 9 / 3.8 | 5e-06 ± 2.2e-06 (5) | -0.827 | 2.43 |
| t | bus 18 | 1.3e-07 ± 1.3e-07 | 1 / 1.0 | 2e-06 ± 1.4e-06 (2) | -1.32 | 122 |
| t | bus 32 | 1.2e-10 ± 1.2e-10 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 34 | 2.8e-06 ± 1.1e-06 ✓ | 25 / 6.7 | 4e-06 ± 2e-06 (4) | -0.507 | 3.34 |
| t | bus 36 | 4.7e-10 ± 4.4e-10 | 2 / 1.2 | 0 ± 0 (0) | 1.08 | 0 |
| t | bus 39 | 3e-07 ± 3e-07 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 40 | 3e-07 ± 3e-07 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 41 | 3e-07 ± 3e-07 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 42 | 2.9e-06 ± 1.1e-06 ✓ | 13 / 6.6 | 2e-06 ± 1.4e-06 (2) | 0.485 | 1.6 |
| t | bus 43 | 4.8e-16 ± 4.8e-16 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 55 | 4.3e-08 ± 4.3e-08 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 60 | 8.2e-10 ± 8.2e-10 | 1 / 1.0 | 1e-06 ± 1e-06 (1) | -0.999 | 1.5e+06 |
| t | bus 74 | 4.8e-07 ± 3.1e-07 | 5 / 2.5 | 1e-06 ± 1e-06 (1) | -0.497 | 10.7 |
| t | bus 76 | 5.1e-07 ± 5.1e-07 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 77 | 0 ± 0 | 0 / 0.0 | 1e-06 ± 1e-06 (1) | -1 | - |
| t | bus 78 | 1.5e-06 ± 7.7e-07 | 10 / 3.6 | 0 ± 0 (0) | 1.9 | 0 |
| t | bus 79 | 2e-14 ± 2e-14 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 90 | 1.9e-06 ± 8.1e-07 ✓ | 16 / 5.8 | 2e-06 ± 1.4e-06 (2) | -0.0342 | 3.06 |
| t | bus 105 | 6.5e-09 ± 6.5e-09 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 107 | 3.2e-07 ± 3.2e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| t | bus 112 | 3.3e-05 ± 4.2e-06 ✓ | 263 / 79.1 | 4.9e-05 ± 7.4e-06 (49) | -1.94 | 3.08 |
| skewt | any bus | 7e-05 ± 7.2e-06 ✓ | 359 / 125.7 | 6.7e-05 ± 8.5e-06 (67) | 0.236 | 1.39 |
| skewt | bus 3 | 2.6e-09 ± 2.6e-09 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 4 | 3.6e-07 ± 3.6e-07 | 1 / 1.0 | 1e-06 ± 1e-06 (1) | -0.598 | 7.55 |
| skewt | bus 6 | 5e-07 ± 3.8e-07 | 2 / 1.7 | 0 ± 0 (0) | 1.31 | 0 |
| skewt | bus 15 | 1.3e-06 ± 6.7e-07 | 11 / 3.7 | 1e-06 ± 1e-06 (1) | 0.233 | 2.24 |
| skewt | bus 18 | 6.4e-07 ± 5.6e-07 | 3 / 1.3 | 1e-06 ± 1e-06 (1) | -0.315 | 3.23 |
| skewt | bus 32 | 0 ± 0 | 0 / 0.0 | 1e-06 ± 1e-06 (1) | -1 | - |
| skewt | bus 34 | 8.2e-06 ± 3e-06 ✓ | 31 / 7.4 | 7e-06 ± 2.6e-06 (7) | 0.29 | 0.773 |
| skewt | bus 36 | 9.1e-09 ± 9.1e-09 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 39 | 9.6e-07 ± 9.6e-07 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 41 | 5.3e-10 ± 5.3e-10 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 42 | 3.4e-06 ± 1.4e-06 ✓ | 11 / 5.6 | 3e-06 ± 1.7e-06 (3) | 0.187 | 1.45 |
| skewt | bus 43 | 3.6e-12 ± 3.6e-12 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 52 | 8.4e-07 ± 8.4e-07 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 60 | 1.1e-06 ± 8.9e-07 | 2 / 1.5 | 1e-06 ± 1e-06 (1) | 0.0652 | 1.26 |
| skewt | bus 74 | 9.1e-07 ± 5.6e-07 | 9 / 2.7 | 2e-06 ± 1.4e-06 (2) | -0.714 | 6.34 |
| skewt | bus 75 | 1.1e-07 ± 1.1e-07 | 2 / 1.0 | 0 ± 0 (0) | 1.02 | 0 |
| skewt | bus 76 | 2.2e-07 ± 1.7e-07 | 3 / 1.8 | 1e-06 ± 1e-06 (1) | -0.767 | 35.5 |
| skewt | bus 77 | 2.4e-12 ± 2.4e-12 | 1 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 78 | 9.9e-07 ± 7.4e-07 | 4 / 1.8 | 3e-06 ± 1.7e-06 (3) | -1.07 | 5.42 |
| skewt | bus 90 | 3.5e-06 ± 1.3e-06 ✓ | 15 / 7.3 | 5e-06 ± 2.2e-06 (5) | -0.568 | 2.94 |
| skewt | bus 103 | 4.8e-07 ± 4.6e-07 | 3 / 1.1 | 0 ± 0 (0) | 1.03 | 0 |
| skewt | bus 110 | 1.5e-08 ± 1.5e-08 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 111 | 1.5e-08 ± 1.5e-08 | 2 / 1.0 | 0 ± 0 (0) | 1 | 0 |
| skewt | bus 112 | 4.6e-05 ± 5.6e-06 ✓ | 259 / 100.4 | 3.9e-05 ± 6.4e-06 (39) | 0.835 | 1.31 |

t, any bus: variance of the per-draw estimates 2.35e-08, of which within-draw IS noise (mean s²/R) 1.99e-08; draws with a nonzero IS estimate 289 of 1000 (plain MC: 61); share of the mean in the largest 1 / 10 draws 0.04 / 0.23; correlation of per-draw IS and plain estimates 0.25.

skewt, any bus: variance of the per-draw estimates 5.24e-08, of which within-draw IS noise (mean s²/R) 3.86e-08; draws with a nonzero IS estimate 289 of 1000 (plain MC: 62); share of the mean in the largest 1 / 10 draws 0.04 / 0.24; correlation of per-draw IS and plain estimates 0.25.

## 6. Weight diagnostics and facet check

ESS frac = (Σw)²/(n Σw²); event ESS over the shedding samples; top-1 / top-5 = share of Σ w·1{shed} in the largest 1 / 5 event weights. Nested rows pool all draws.

| run | n | mean w ± se | ESS frac | max w | shedding samples | event ESS | top-1 | top-5 |
|---|---|---|---|---|---|---|---|---|
| theta0 t | 100,000 | 0.9989 ± 0.0016 | 0.802 | 2.8 | 36 | 23.3 | 0.0721 | 0.308 |
| theta0 skewt | 100,000 | 0.9967 ± 0.0015 | 0.805 | 2.74 | 33 | 7.7 | 0.324 | 0.532 |
| known IS | 100,000 | 0.9979 ± 0.0015 | 0.806 | 2.73 | 114 | 38.8 | 0.0906 | 0.254 |
| nested t | 1,000,000 | 1.0000 ± 0.0006 | 0.749 | 11.1 | 353 | 110.0 | 0.0266 | 0.109 |
| nested skewt | 1,000,000 | 1.0000 ± 0.0006 | 0.767 | 12.2 | 359 | 125.7 | 0.0336 | 0.0998 |

Samples by (shedding, some scan facet violated). Convexity predicts no (no shed, facet) samples; (shed, no facet) samples are shedding modes the scan's facets miss.

| run | no shed, no facet | no shed, facet | shed, no facet | shed, facet |
|---|---|---|---|---|
| known IS | 99,886 | 0 | 1 | 113 |
| nested skewt | 999,641 | 0 | 4 | 355 |
| nested t | 999,647 | 0 | 2 | 351 |
| theta0 skewt | 99,967 | 0 | 0 | 33 |
| theta0 t | 99,964 | 0 | 0 | 36 |

## 7. OPF solves

Region look-up: walk from the forecast (case118_sampling.Walk); the scan's 333 regions are in the region table from the start. new solves = OPF solves during sampling (walk: a neighbour not yet seen across an exit row, or a fallback at the sample; a solve can land in a stored region). Samples per look-up call: 10,000 (nested: consecutive θ draws gathered into one call). Regions sampled = distinct regions holding samples, of which found by the scan. Plain MC reference (no scan, last column): θ0 and nested from results/case118_nested/<allbus run>, known case from results/case118_is_prod (plain_solves()).

| run | samples | scan solves | new solves | regions sampled | of which from scan | samples in scan regions | plain MC: samples / solves |
|---|---|---|---|---|---|---|---|
| theta0 t | 100,000 | 333 | 1415 | 956 | 17 | 56.0% | 100,000 / 1,423 |
| theta0 skewt | 100,000 | 333 | 1289 | 857 | 17 | 56.5% | 100,000 / 1,224 |
| known IS | 100,000 | 333 | 11181 | 6871 | 33 | 34.2% | 1,000,000 / 29,104 |
| nested t | 1,000,000 | 333 | 9524 | 5695 | 65 | 52.9% | 1,000,000 / 9,092 |
| nested skewt | 1,000,000 | 333 | 9075 | 5342 | 74 | 53.0% | 1,000,000 / 8,623 |

Timing (serial, one thread). Quantile method 'grid'. Heavier draws and weights: θ0 and known runs and the settings study quantile grid (sample_mixture(weights='grid')); nested runs quantile grid (sample_mixture(weights='grid')).

| run | sampling + weights | look-up | solve time | total |
|---|---|---|---|---|
| theta0 t | 2.2 s | 2.2 s | 5.5 s | 9.9 s |
| theta0 skewt | 2.2 s | 1.8 s | 5.2 s | 9.3 s |
| known IS | 2.4 s | 7.8 s | 42.8 s | 53.1 s |
| nested t | 17.9 s | 20.5 s | 36.1 s | 113.4 s |
| nested skewt | 18.1 s | 19.8 s | 34.3 s | 111.1 s |

## Files

`scan.parquet`: per ray (family axis / cond, bus, threshold MW and sd, first shedding region, VOLL buses, all VOLL buses reached). `modes.parquet`: per facet (component, carriers, rays, Gaussian distance, β). `scan_regions.parquet`: QP nearest points. `region_cache.npz`: the scan's regions as A ξ ≤ b in errors ξ (MW) relative to the forecast pd0 (stacked rows, `offsets`), with pd0, loaded, lmp, bus_ids; for another forecast pd1 on the same loaded buses b1 = b − A (pd1 − pd0)[loaded]. `regions.parquet`: every region (13588): LMP at all 118 buses, scan flag, shed MW, LP basis and nonpositive-load buses (the key), runs. `solve_log.parquet`: one row per OPF solve during sampling (scan solves not included): run, solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i. `design.parquet`, `estimates.parquet`, `nested_draws.parquet`, `solves.parquet`, `samples.parquet` (run, draw, sample, log_w, component, region, facet_hit, shed, shed_buses, in_scan).

