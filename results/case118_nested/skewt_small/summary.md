# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35). Bias model: tracked (Cov(b) = Δ_b² C). Seeds (np.random.default_rng): delta run 20262800; toy 20262810 (samples), 20262811 (closed-form θ draws), 20262812 / 20262813 (toy nested θ / x); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20263100+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 100 θ draws × R = 1,000 samples per variant.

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
| bias b_i (μ_i = b_i sd_i, sd units) | 99 | 0.230 ± nan | Cov(b) = Δ_b² C (base error correlation) | set by --delta-b (single-hour tracking, results/nyiso_bias_tracking/hour_summary.md: zones 0.234, NYCA 0.210 in whole-record sd) | bias errors correlate like the hourly errors (same source, per-pair ratio about 1.0–1.1) | Cov Δ² D C D |
| spread log s_i | 99 | 0.111 ± 0.018 | 0.308 ± 0.192 (equicorrelated) | tracking error of log s, ewma 60, target (i), zones pooled (results/nyiso_spread_tracking delta.parquet) | pooled rbar, same; pair correlations show no distance or size dependence | Δ_s 0.11, r 0.30 |
| correlation, Fisher z_ij (i < j) | 4851 | Δ_z = 0.118 ± 0.011 (scaled: δρ sd 0.0007 to 0.0334) | 0.328 ± 0.071 between pairs (shared factor) | tracking error of zone-pair Fisher z, curve+ewma 90, target (i) (rho_delta.parquet; 0.102 in correlation units) | rbar, same | Δ_z 0.118, c 0.33 |

Assumptions and mismatches:

- Spread is log s_i (draws s = exp(δ)); at θ0 its score equals that of the multiplier s.
- ρ: δz_ij = Δ_z,ij (sqrt(1 − c) e_ij + sqrt(c) f), f shared by all pairs; draws ρ = tanh(atanh ρ0 + δz), the delta method uses δρ = (1 − ρ0²) δz.
- Bus-pair transfer of Δ_z (zone pairs have ρ about 0.3–0.6, bus pairs about 0.03): 'scaled' multiplies Δ_z by a_i a_j (the change attenuates with bus size like ρ itself); 'same' keeps Δ_z on every bus pair. Main run: scaled; B under the other is the rho_alt row. Under 'same' no draw is positive definite (the 4851 independent parts, sd about 0.1 each, alone give a random matrix with spectral radius near 2), so it cannot be nested and is reported by the delta method only.
- Spread–ρ cross term: results/nyiso_spread_tracking keeps only its NYCA aggregate (gap_linear.parquet, 'cross'), not the per-pair covariances of the spread and Fisher-z tracking errors (the joint Σ is not saved), so the run has spread and ρ independent. In the NYCA linearisation the cross term is 0.00255 of the 0.01157 total Δ² (22%; summary 'Closing the NYCA spread gap').
- Groups independent of each other (the NYISO b – log s correlation −0.46 is ignored).
- θ draws are Gaussian, rejected and redrawn if any s_i ≤ 0 or the correlation matrix is not positive definite.

Total bias t = Σ_i b_i sd_i (MW): exact sd 28.94 MW; over the total-load error sd 125.81 MW that is 0.2300 (= Δ_b = 0.230, as it must be when Cov(b) = Δ_b² C).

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

Draws: 1/ν_i and g_i Gaussian around the base, then clipped so 1/ν_L, 1/ν_R ∈ [0.002, 0.45] (clipped bus-values counted in the timing table). Scores at θ0 in closed form (`copula_score_parts`, checked against GaussianCopulaSkewT.scores and central differences in tests/test_case118_nested.py); quantiles and dF/d(a, b) from cubic splines in the normal score (`QuantileTable`, max relative error ~1e-8). The total-load log-sd check (2b) is Gaussian-only and is not run.

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Bus 49's marginal is a 1-D skewt: Q(θ) = P(x49 > c) and its gradient in (b, log s, 1/ν, g) in closed form from SkewT.cdf / cdf_grad (`toy_exact_marginal`, finite-difference test), B exact = Δ |∂Q/∂θ_49| per group. LR on the delta run's n = 100,000 samples at θ0; the θ draws for σ_I move only the shape groups (ρ does not move the marginal). For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | bias | 0.0407 | 0.01594 | 0.0158 | 0.01573 | -0.89 |
| 1{x49 > 1.75 sd49} (skewt) | spread | 0.0407 | 0.01347 | 0.01376 | 0.01373 | +0.75 |
| 1{x49 > 1.75 sd49} (skewt) | rho | 0.0407 | 0 | 0.000355 | 6.02e-05 | +0.25 |
| 1{x49 > 1.75 sd49} (skewt) | tail | 0.0407 | 0.00156 | 0.00138 | 0.00132 | -1.60 |
| 1{x49 > 1.75 sd49} (skewt) | skew | 0.0407 | 0.00348 | 0.00364 | 0.00363 | +1.12 |
| 1{x49 > 1.75 sd49} (skewt) | all | 0.0407 | 0.02121 | 0.02131 | 0.02123 | +0.06 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 100 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | 0.02335 ± 0.00037 | 0.0214 ± 0.0021 | 0.02129 ± 0.002 | 0.02121 | +0.0047 | 0.26 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 550 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 100 × 1,000 = 100,000 samples, 784 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 28.97 ± 0.01 | 3.316 | 0.6829 | 0.6823 ± 0.0027 | 0.6172 ± 0.039 | 0.6659 ± 0.027 | +1.8 / +0.6 | 24 | 29 | 25 |
| P(λ49>35) | 0.03987 ± 0.00062 | 0.1957 | 0.02171 | 0.02163 ± 0.00032 | 0.02192 ± 0.0019 | 0.02321 ± 0.0018 | -0.1 / -0.8 | 82 | 80 | 71 |

Total bias over the 100 'all' draws: sample sd 26.6 MW against exact 28.9 MW; corr(Q̄_b, t_b): E[λ49] 0.92, P(λ49>35) 0.78.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.6829 | 0.6823 ± 0.0027 | 0.00 | 0.6172 ± 0.039 | 0.6659 ± 0.027 | +1.8 |
| E[λ49] | bias | 0.6785 | 0.6781 ± 0.0027 | 0.00 | 0.7244 ± 0.051 | 0.7 ± 0.018 | -0.9 |
| E[λ49] | spread | 0.06591 | 0.06439 ± 0.0076 | 0.05 | 0.06143 ± 0.015 | - | +0.2 |
| E[λ49] | rho | 0.03736 | 0.03694 ± 0.0012 | 0.02 | 0.04269 ± 0.02 | - | -0.3 |
| E[λ49] | tail | 0.00931 | 0.00634 ± 0.0049 | 0.54 | 0 | - | +0.3 |
| E[λ49] | skew | 0.01315 | 0.01186 ± 0.0032 | 0.19 | 0.02434 ± 0.034 | - | -0.3 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.443 | 0.4363 ± 0.021 | 0.03 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.04091 | 0.03839 ± 0.003 | 0.12 | - | - | - |
| P(λ49>35) | all | 0.02171 | 0.02163 ± 0.00032 | 0.01 | 0.02192 ± 0.0019 | 0.02321 ± 0.0018 | -0.1 |
| P(λ49>35) | bias | 0.01898 | 0.01892 ± 0.0003 | 0.01 | 0.02258 ± 0.0025 | 0.02185 ± 0.0015 | -1.3 |
| P(λ49>35) | spread | 0.00856 | 0.00852 ± 0.00044 | 0.01 | 0.00894 ± 0.00085 | - | -0.4 |
| P(λ49>35) | rho | 0.00608 | 0.00607 ± 0.00012 | 0.00 | 0.00713 ± 0.00078 | - | -1.2 |
| P(λ49>35) | tail | 0.000401 | 0 | 1.18 | 0.000341 ± 0.0076 | - | -0.0 |
| P(λ49>35) | skew | 0.000836 | 0.000756 ± 0.00019 | 0.18 | 0 | - | +1.5 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.06964 | 0.06947 ± 0.002 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00518 | 0.00511 ± 0.00018 | 0.03 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.230, and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.230 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4304 ± 0.0017 | 0.6781 ± 0.0027 | 0.5896 ± 0.0023 | 0.09 | 0.06 |
| P(λ49>35) | 0.01201 ± 0.00019 | 0.01892 ± 0.0003 | 0.01645 ± 0.00026 | 0.45 | 0.27 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | -0.08568 ± 0.063 | 0.3915 | 0.01062 |
| P(λ49>35) | all | 0.00148 ± 0.0024 | 0.00052 | 3.92e-05 |
| E[λ49] | bias | 0.02286 ± 0.074 | 0.5355 | 0.01073 |
| P(λ49>35) | bias | 0.00497 ± 0.0024 | 0.000552 | 4.23e-05 |
| E[λ49] | spread | 0.0239 ± 0.016 | 0.01487 | 0.0111 |
| P(λ49>35) | spread | 0.00253 ± 0.0013 | 0.00012 | 4.05e-05 |
| E[λ49] | rho | 0.00715 ± 0.015 | 0.01284 | 0.01101 |
| P(λ49>35) | rho | 0.0009 ± 0.0011 | 8.99e-05 | 3.91e-05 |
| E[λ49] | tail | -0.01401 ± 0.015 | 0.01055 | 0.011 |
| P(λ49>35) | tail | 0.0008 ± 0.00088 | 3.91e-05 | 3.9e-05 |
| E[λ49] | skew | -0.00415 ± 0.015 | 0.01158 | 0.01099 |
| P(λ49>35) | skew | 0.0005 ± 0.00084 | 3.26e-05 | 3.87e-05 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.02175 ± 0.00092 | 0.02183 ± 0.00093 | 0.02239 | 1.61e-05 ± 3.1e-05 | 0.00016 (0.000) | 0.000363 ± 0.0014 | -0.02206 ± 0.036 | -0.08568 ± 0.063 | 0.01347 ± 0.026 |
| P(λ49>35) | all | 0.000666 ± 5.5e-05 | 0.000692 ± 5.3e-05 | 0.000626 | 5.41e-06 ± 1.8e-06 | 1.81e-05 (0.035) | 4.11e-05 ± 2.7e-05 | 7.07e-05 ± 8.7e-05 | 0.00148 ± 0.0024 | 0.00453 ± 0.0015 |
| E[λ49] | bias | 0.02331 ± 0.00072 | 0.02328 ± 0.00073 | 0.02239 | 6.27e-06 ± 1.7e-05 | 6.65e-05 (0.000) | 5.51e-05 ± 0.00029 | 0.0302 ± 0.025 | 0.02286 ± 0.074 | 0.00525 ± 0.014 |
| P(λ49>35) | bias | 0.000712 ± 3.3e-05 | 0.000694 ± 2.6e-05 | 0.000626 | 4.56e-06 ± 6.1e-07 | 3.51e-05 (0.064) | 2.91e-05 ± 7.7e-06 | 0.000119 ± 6.6e-05 | 0.00497 ± 0.0024 | 0.00382 ± 0.00051 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | -0.02242 ± 0.036 | -0.02108 ± 0.034 | -0.09914 ± 0.069 |
| P(λ49>35) | all | 2.97e-05 ± 9.1e-05 | 7.28e-05 ± 6.2e-05 | -0.00305 ± 0.0028 |
| E[λ49] | bias | 0.03014 ± 0.025 | 0.03402 ± 0.028 | 0.01761 ± 0.075 |
| P(λ49>35) | bias | 9e-05 ± 6.7e-05 | 7.5e-05 ± 3.1e-05 | 0.00115 ± 0.0025 |

## 5. Timing (serial, one thread)

Toy (no OPF): 10.2 s. Delta run: 550 OPF solves (2.5 s), region look-up 1.9 s, sampling 4.0 s, scores and bands (5049 parameters) 23.0 s.

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20262900 / 20263000 | 0 | 138 | 784 | 3.6 s | 4.0 s | 7.4 s | 15.5 s |
| bias | 20262901 / 20263001 | 0 | 0 | 527 | 2.3 s | 2.9 s | 0.8 s | 6.3 s |
| spread | 20262902 / 20263002 | 0 | 0 | 639 | 2.8 s | 3.3 s | 0.8 s | 7.2 s |
| rho | 20262903 / 20263003 | 0 | 0 | 527 | 2.3 s | 2.8 s | 0.8 s | 6.2 s |
| tail | 20262904 / 20263004 | 0 | 78 | 654 | 3.0 s | 3.3 s | 7.2 s | 13.9 s |
| skew | 20262905 / 20263005 | 0 | 0 | 572 | 2.6 s | 3.0 s | 7.3 s | 13.2 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables.

