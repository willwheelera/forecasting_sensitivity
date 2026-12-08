# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35), E[(λ49-35)+], E[(λ10-30)+]. Bias model: equicorrelated one-year change. Seeds (np.random.default_rng): delta run 20261140; toy 20261150 (samples), 20261151 (closed-form θ draws), 20261152 / 20261153 (toy nested θ / x); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20261440+v (v = variant index, 2000 replicates). Budgets: delta run n = 1,200 samples at θ0; nested B = 20 θ draws × R = 60 samples per variant.

## 1. Base error model

Bias 0. Correlation ρ_ij = exp(−d_ij/ℓ) a_i a_j, a_i² = 1/(1 + κ/L_i); exponential/size1 fit from results/nyiso_distance (ℓ = 263 km, κ = 522 MW); d = Thevenin distance scaled so the largest load-bus distance is 502 km; L_i = bus Pd (MW). Per-bus sd_i = s0 L_i sqrt(1 + κ/L_i), s0 = median over the 11 NYISO zones of (zone sd / zone mean load) / sqrt(1 + κ/L_zone), zone sd whole-record (results/nyiso_errors stats.parquet, sd_pct), zone loads from results/nyiso_distance zone_load.parquet.

| zone | load (MW) | sd / load | / sqrt(1 + κ/L) |
|---|---|---|---|
| WEST | 1729 | 3.55% | 3.11% |
| GENESE | 1104 | 4.09% | 3.37% |
| CENTRL | 1775 | 3.87% | 3.40% |
| NORTH | 577 | 4.75% | 3.44% |
| MHKVL | 869 | 6.72% | 5.31% |
| CAPITL | 1353 | 4.31% | 3.66% |
| HUDVL | 1088 | 4.86% | 4.00% |
| MILLWD | 321 | 7.23% | 4.47% |
| DUNWOD | 672 | 4.77% | 3.57% |
| NYC | 5804 | 3.18% | 3.05% |
| LONGIL | 2343 | 5.08% | 4.60% |

**s0 = 3.575%** (median of the last column). Per-bus sd: 1.16 to 16.82 MW; 6.1% to 57.9% of the bus load (median 14.5%; the smallest buses have the largest relative sd). a_i 0.06 to 0.59; off-diagonal ρ_ij mean 0.033, max 0.244; smallest eigenvalue of the correlation matrix 0.731. **Total-load sd 125.8 MW** (2.97% of 4242 MW; 57.1 MW if the buses were independent).

## 2. Parameters θ and Σ_θ

| group | parameters | Δ (used) | change correlation r | source of Δ | source of r | prompt |
|---|---|---|---|---|---|---|
| bias b_i (μ_i = b_i sd_i, sd units) | 99 | 0.340 ± 0.051 | 0.151 ± 0.068 | one-year change sd of b, month cells, pooled over zones | between-zone corr of month-year departures of b | Δ 0.34, r 0.15 |
| spread s_i (multiplier on sd_i, base 1) | 99 | 0.146 ± 0.031 | 0.340 ± 0.062 | one-year change sd of log s, same | same, log s | Δ 0.15, r 0.34 |
| correlation ρ_ij (i < j) | 4851 | 0.112 ± 0.012 × a_i a_j (0.0007 to 0.0337) | 0 (independent pairs) | one-year change sd of zone-pair ρ | assumed | Δ 0.11 a_i a_j, independent |

Δ sources: results/nyiso_params/step_sizes.parquet (grouping month, block all, unit pooled); r: departure_corr.parquet (kind zones). case118_sensitivity.py takes the same values rounded (0.34, 0.15, 0.11) from notes/slides.tex. Mismatches and assumptions:

- Δ_s: the source is the change in log s (0.146); used as the sd of the multiplier s, equal to first order at s = 1. The prompt's 0.15 is the rounded value.
- r for bias and spread: the source is the between-zone correlation of month-year *departures* from the seasonal curve, not of one-year *changes*, which nyiso_params does not give (as case118_sensitivity already notes).
- Δ_ρ: measured on NYISO zone pairs, whose own a_i a_j is 0.66 to 0.92; scaling it by the bus a_i a_j (0.0060 to 0.301) assumes the change attenuates like the correlation itself (assumption, not measured).
- ρ pair changes independent: an assumption. nyiso_params reports a mean between-pair correlation of annual-mean ρ departures of 0.60 (departure_corr.parquet, annual_units, rho), so NYISO ρ changes are far from independent between pairs; with r_ρ = 0.6 the ρ group would add 0.6 (Σ g_j)² instead of ~0.
- Groups independent of each other (the NYISO b – log s correlation −0.46 is ignored).
- θ draws are Gaussian, rejected and redrawn if any s_i ≤ 0 or the correlation matrix is not positive definite.

Total bias t = Σ_i b_i sd_i (MW): exact sd 70.41 MW; over the total-load error sd 125.81 MW that is 0.5596.

## 2c. Marginal shape and its parameters

Family: Jones-Faddy skew-t marginals, Gaussian copula with correlation C (the base correlation above); each bus error standardised to mean b_i sd_i and sd s_i sd_i (lmpsens.distributions.GaussianCopulaSkewT). Per-zone skew-t fits, whole record (results/nyiso_params/fits_families.parquet, family skewt), by zone mean load:

| zone | load (MW) | ν | g | 1/ν_L | 1/ν_R | skewness |
|---|---|---|---|---|---|---|
| MILLWD | 321 | 8.67 | +0.0099 | 0.110 | 0.120 | +0.126 |
| NORTH | 577 | 6.13 | -0.0476 | 0.187 | 0.139 | -0.719 |
| DUNWOD | 672 | 6.22 | +0.0095 | 0.156 | 0.166 | +0.139 |
| MHKVL | 869 | 21.17 | +0.0063 | 0.044 | 0.050 | +0.088 |
| HUDVL | 1088 | 7.71 | +0.0194 | 0.120 | 0.139 | +0.256 |
| GENESE | 1104 | 6.75 | +0.0135 | 0.141 | 0.155 | +0.187 |
| CAPITL | 1353 | 10.88 | -0.0009 | 0.092 | 0.092 | -0.011 |
| WEST | 1729 | 11.80 | -0.0094 | 0.089 | 0.080 | -0.118 |
| CENTRL | 1775 | 10.97 | +0.0049 | 0.089 | 0.094 | +0.061 |
| LONGIL | 2343 | 6.22 | +0.0246 | 0.148 | 0.173 | +0.362 |
| NYC | 5804 | 5.29 | +0.0178 | 0.180 | 0.198 | +0.304 |

No size dependence is evident (Spearman rank correlation with zone load: 1/ν +0.04, g +0.28; 11 zones), so every bus takes the zone medians: **ν = 7.708, g = +0.00949** (the medians of ν and g come from different zones).

| group | parameters | Δ (used) | change correlation r | source |
|---|---|---|---|---|
| tail weight 1/ν_i | 99 | 0.0522 | 0.30 (placeholder) | **placeholder**: skew_steps.parquet (year, pooled) one-year change, upper bound (0.0522) |
| skew g_i | 99 | 0.0193 | 0.30 (placeholder) | **placeholder**: skew_steps.parquet (year, pooled) one-year change, upper bound (0.0193) |

Draws: 1/ν_i and g_i Gaussian around the base, then clipped so 1/ν_L, 1/ν_R ∈ [0.002, 0.45] (clipped bus-values counted in the timing table). Scores at θ0 in closed form (`copula_score_parts`, checked against GaussianCopulaSkewT.scores and central differences in tests/test_case118_nested.py); quantiles T_i(z) by the 'table' method of lmpsens.quantile (accuracy and timing of the methods in results/jf_quantile/summary.md), dF/d(a, b) from a cubic spline in the normal score (`QuantileTable`). The total-load log-sd check (2b) is Gaussian-only and is not run.

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Bus 49's marginal is a 1-D skewt: Q(θ) = P(x49 > c) and its gradient in (b, log s, 1/ν, g) in closed form from SkewT.cdf / cdf_grad (`toy_exact_marginal`, finite-difference test), B exact = Δ |∂Q/∂θ_49| per group. LR on the delta run's n = 1,200 samples at θ0; the θ draws for σ_I move only the shape groups (ρ does not move the marginal). For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | bias | 0.0407 | 0.02356 | 0.03049 | 0.02288 | -0.12 |
| 1{x49 > 1.75 sd49} (skewt) | spread | 0.0407 | 0.01766 | 0.02215 | 0.01956 | +0.31 |
| 1{x49 > 1.75 sd49} (skewt) | rho | 0.0407 | 0 | 0.00376 | 0.000492 | +0.06 |
| 1{x49 > 1.75 sd49} (skewt) | tail | 0.0407 | 0.00156 | 0.00509 | 0.00335 | +0.53 |
| 1{x49 > 1.75 sd49} (skewt) | skew | 0.0407 | 0.00348 | 0.00406 | 0.00235 | -0.54 |
| 1{x49 > 1.75 sd49} (skewt) | all | 0.0407 | 0.02969 | 0.03843 | 0.03038 | +0.12 |

σ_I for the toy: closed form over 200 θ draws (rejected 0), nested estimate B = 20 × R = 60 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | 0.03432 ± 0.0028 | 0.01523 ± 0.014 | 0.01505 ± 0.014 | 0.02969 | +0.0066 | 0.46 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (1,200 samples, 78 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 20 × 60 = 1,200 samples, 115 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 29.03 ± 0.096 | 3.312 | 1.469 | 1.419 ± 0.079 | 1.063 ± 0.18 | 1.376 ± 0.21 | +2.0 / +0.2 | 5.5 | 9.7 | 5.8 |
| P(λ49>35) | 0.035 ± 0.0053 | 0.1839 | 0.04242 | 0.03645 ± 0.0073 | 0.02674 ± 0.0078 | 0.03508 ± 0.0096 | +0.9 / +0.1 | 25 | 47 | 27 |
| E[(λ49-35)+] | 0.03434 ± 0.0052 | 0.1804 | 0.04164 | 0.03578 ± 0.0072 | 0.02627 ± 0.0077 | 0.03445 ± 0.0095 | +0.9 / +0.1 | 25 | 47 | 27 |
| E[(λ10-30)+] | 0.0178 ± 0.0027 | 0.09348 | 0.02157 | 0.01853 ± 0.0037 | 0.0136 ± 0.004 | 0.01784 ± 0.0049 | +0.9 / +0.1 | 25 | 47 | 27 |

Total bias over the 20 'all' draws: sample sd 52.9 MW against exact 70.4 MW; corr(Q̄_b, t_b): E[λ49] 0.88, P(λ49>35) 0.73, E[(λ49-35)+] 0.73, E[(λ10-30)+] 0.73.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | tail | 0.06013 | 0 | 1.09 | 0 | - | +0.2 |
| E[λ49] | skew | 0.06844 | 0.04461 ± 0.034 | 0.58 | 0.2016 ± 0.14 | - | -0.7 |
| E[λ49] | all | 1.469 | 1.419 ± 0.079 | 0.07 | 1.063 ± 0.18 | 1.376 ± 0.21 | +2.0 |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.1816 | 0.06798 ± 0.068 | 0.86 | - | - | - |
| P(λ49>35) | tail | 0.0033 | 0 | 1.39 | 0 | - | +2.1 |
| P(λ49>35) | skew | 0.00388 | 0.00199 ± 0.0032 | 0.74 | 0 | - | +0.3 |
| P(λ49>35) | all | 0.04242 | 0.03645 ± 0.0073 | 0.26 | 0.02674 ± 0.0078 | 0.03508 ± 0.0096 | +0.9 |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.01202 | 0.00696 ± 0.0043 | 0.67 | - | - | - |
| E[(λ49-35)+] | tail | 0.00324 | 0 | 1.38 | 0 | - | +2.1 |
| E[(λ49-35)+] | skew | 0.00381 | 0.00195 ± 0.0032 | 0.74 | 0 | - | +0.3 |
| E[(λ49-35)+] | all | 0.04164 | 0.03578 ± 0.0072 | 0.26 | 0.02627 ± 0.0077 | 0.03445 ± 0.0095 | +0.9 |
| E[(λ49-35)+] | spread, Cov(s) = Δ_s² C (comparison) | 0.01179 | 0.00682 ± 0.0042 | 0.67 | - | - | - |
| E[(λ10-30)+] | tail | 0.00168 | 0 | 1.39 | 0 | - | +2.1 |
| E[(λ10-30)+] | skew | 0.00197 | 0.00101 ± 0.0016 | 0.74 | 0 | - | +0.3 |
| E[(λ10-30)+] | all | 0.02157 | 0.01853 ± 0.0037 | 0.26 | 0.0136 ± 0.004 | 0.01784 ± 0.0049 | +0.9 |
| E[(λ10-30)+] | spread, Cov(s) = Δ_s² C (comparison) | 0.00611 | 0.00354 ± 0.0022 | 0.67 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.340, and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.340 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.607 ± 0.034 | 1.413 ± 0.078 | 0.8315 ± 0.046 | 0.08 | 0.05 |
| P(λ49>35) | 0.01383 ± 0.0033 | 0.0322 ± 0.0077 | 0.01894 ± 0.0045 | 0.53 | 0.22 |
| E[(λ49-35)+] | 0.01358 ± 0.0032 | 0.03163 ± 0.0075 | 0.01861 ± 0.0044 | 0.53 | 0.22 |
| E[(λ10-30)+] | 0.00703 ± 0.0017 | 0.01637 ± 0.0039 | 0.00963 ± 0.0023 | 0.53 | 0.22 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | tail | -0.06724 ± 0.13 | 0.1675 | 0.1797 |
| P(λ49>35) | tail | -0.0025 ± 0.0065 | 0.000277 | 0.000528 |
| E[(λ49-35)+] | tail | -0.00252 ± 0.0064 | 0.000267 | 0.000507 |
| E[(λ10-30)+] | tail | -0.000746 ± 0.0033 | 7.76e-05 | 0.000151 |
| E[λ49] | skew | -0.03045 ± 0.14 | 0.2225 | 0.1818 |
| P(λ49>35) | skew | 0.0075 ± 0.0077 | 0.000628 | 0.00068 |
| E[(λ49-35)+] | skew | 0.00734 ± 0.0076 | 0.000604 | 0.000654 |
| E[(λ10-30)+] | skew | 0.00381 ± 0.0039 | 0.000162 | 0.000176 |
| E[λ49] | all | -0.3921 ± 0.27 | 1.292 | 0.1616 |
| P(λ49>35) | all | 0.00333 ± 0.0097 | 0.00132 | 0.000604 |
| E[(λ49-35)+] | all | 0.00324 ± 0.0095 | 0.00127 | 0.00058 |
| E[(λ10-30)+] | all | 0.00169 ± 0.0049 | 0.000341 | 0.000156 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.01892 ± 0.0024 | 0.02366 ± 0.0027 | 0.01972 | 9.26e-05 ± 3.4e-05 | 0.0893 (0.069) | 0.4219 ± 0.31 | -0.1202 ± 0.62 | -0.3921 ± 0.27 | 0.4593 ± 0.17 |
| P(λ49>35) | all | 0.0005 ± 0.00011 | 0.000592 ± 0.00014 | 0.00044 | 1.79e-06 ± 1.8e-06 | 3.35e-05 (0.025) | 0.000158 ± 0.00032 | -9.8e-05 ± 0.00086 | 0.00333 ± 0.0097 | 0.00889 ± 0.009 |
| E[(λ49-35)+] | all | 0.000491 ± 0.00011 | 0.000582 ± 0.00014 | 0.000432 | 1.77e-06 ± 1.8e-06 | 3.26e-05 (0.026) | 0.000154 ± 0.00031 | -9.39e-05 ± 0.00083 | 0.00324 ± 0.0095 | 0.00877 ± 0.0088 |
| E[(λ10-30)+] | all | 0.000254 ± 5.6e-05 | 0.000301 ± 7.4e-05 | 0.000224 | 9.12e-07 ± 9.2e-07 | 8.66e-06 (0.025) | 4.09e-05 ± 8.3e-05 | -2.53e-05 ± 0.00022 | 0.00169 ± 0.0049 | 0.00452 ± 0.0046 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | -0.5421 ± 0.69 | 0.8476 ± 0.63 | -0.8514 ± 0.32 |
| P(λ49>35) | all | -0.000256 ± 0.00092 | 0.000778 ± 0.00085 | -0.00556 ± 0.013 |
| E[(λ49-35)+] | all | -0.000248 ± 0.00089 | 0.000751 ± 0.00082 | -0.00554 ± 0.013 |
| E[(λ10-30)+] | all | -6.62e-05 ± 0.00024 | 0.000201 ± 0.00022 | -0.00283 ± 0.0067 |

## 4c. Curvature along the delta method's direction

Per draw the delta method's linear predictor ℓ = Σ_i ∂Q/∂b_i · b_i (+ Σ_i ∂Q/∂log s_i · log s_i for 'all'); Q̄_b regressed on [1, ℓ, ℓ²]. Var(ℓ) exact under Σ_θ. If the delta method were exact: slope 1, no quadratic or residual part. σ_I² (plain nested) ≈ slope part β² Var(ℓ) + quadratic part 2c² Var(ℓ)² + residual (variance the predictor misses, net of within-draw noise). Local: adding the biases (sd units) of the price's three most predictive bus loads (case118_buses selection) with all their squares and products; 'local added' is the further variance they explain.

| Q | variant | Var(ℓ) | β | c | slope part | quadratic part | residual | σ_I² | B² | local buses | local added |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 2.145 | 1.12 ± 0.23 | 0.1609 ± 0.13 | 2.69 | 0.2383 ± 0.4 | 0.318 | 1.13 ± 0.37 | 2.012 ± 0.22 | - | - |
| P(λ49>35) | all | 0.00176 | 0.98 ± 0.31 | 11.31 ± 11 | 0.00169 | 0.000796 ± 0.0015 | 0.000322 | 0.000715 ± 0.00042 | 0.00133 ± 0.00054 | - | - |
| E[(λ49-35)+] | all | 0.0017 | 0.9827 ± 0.31 | 11.6 ± 11 | 0.00164 | 0.000777 ± 0.0014 | 0.000308 | 0.00069 ± 0.00041 | 0.00128 ± 0.00052 | - | - |
| E[(λ10-30)+] | all | 0.000456 | 0.9802 ± 0.31 | 22.26 ± 21 | 0.000438 | 0.000206 ± 0.00038 | 8.32e-05 | 0.000185 ± 0.00011 | 0.000343 ± 0.00014 | - | - |

## 5. Timing (serial, one thread)

Toy (no OPF): 0.2 s. Delta run: 78 OPF solves (0.3 s), region look-up 0.1 s, sampling 0.0 s, scores and bands (5049 parameters) 0.1 s. Quantile method 'table' (build 0.0 s).

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| tail | 20261240 / 20261340 | 0 | 9 | 86 | 0.3 s | 0.0 s | 1.2 s | 1.6 s |
| skew | 20261241 / 20261341 | 0 | 0 | 103 | 0.4 s | 0.0 s | 1.2 s | 1.7 s |
| all | 20261242 / 20261342 | 0 | 14 | 115 | 0.4 s | 0.1 s | 1.2 s | 1.7 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables.

