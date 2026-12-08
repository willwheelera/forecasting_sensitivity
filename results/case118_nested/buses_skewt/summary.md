# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35), E[λ10], P(λ10>30), E[λ75], P(λ75>26.6), E[λ106], P(λ106>28.13), E[λ112], P(λ112>28.45), E[λ89], P(λ89>27.25), E[λ103], P(λ103>28). Bias model: tracked (Cov(b) = Δ_b² C), Δ_b = 0.2988 (nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet, se 0.0209). Seeds (np.random.default_rng): delta run 20266000; toy 20266010 (samples), 20266011 (closed-form θ draws), 20266012 / 20266013 (toy nested θ / x), 20266014 (toy control-variate bootstrap); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20266300+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 100 θ draws × R = 1,000 samples per variant.

## 1. Base error model

Bias 0. Correlation ρ_ij = exp(−d_ij/ℓ) a_i a_j, a_i² = 1/(1 + κ/L_i); exponential/size1 fit from results/nyiso_distance (ℓ = 326 km, κ = 672 MW); d = Thevenin distance scaled so the largest load-bus distance is 502 km; L_i = bus Pd (MW). Per-bus sd_i = s0 L_i sqrt(1 + κ/L_i), s0 = median over the 11 NYISO zones of (zone sd / zone mean load) / sqrt(1 + κ/L_zone), zone sd whole-record (results/nyiso_errors stats.parquet, sd_pct), zone loads from results/nyiso_distance zone_load.parquet.

| zone | load (MW) | sd / load | / sqrt(1 + κ/L) |
|---|---|---|---|
| CAPITL | 1343 | 4.29% | 3.50% |
| CENTRL | 1828 | 3.83% | 3.27% |
| DUNWOD | 688 | 5.37% | 3.82% |
| GENESE | 1125 | 4.33% | 3.42% |
| HUDVL | 1131 | 4.97% | 3.94% |
| LONGIL | 2445 | 5.24% | 4.64% |
| MHKVL | 883 | 6.33% | 4.77% |
| MILLWD | 322 | 8.45% | 4.81% |
| NORTH | 624 | 4.32% | 3.00% |
| NYC | 5972 | 3.43% | 3.25% |
| WEST | 1769 | 3.60% | 3.07% |

**s0 = 3.504%** (median of the last column). Per-bus sd: 1.29 to 17.96 MW; 6.5% to 64.3% of the bus load (median 16.0%; the smallest buses have the largest relative sd). a_i 0.05 to 0.54; off-diagonal ρ_ij mean 0.030, max 0.212; smallest eigenvalue of the correlation matrix 0.767. **Total-load sd 131.7 MW** (3.11% of 4242 MW; 62.5 MW if the buses were independent).

## 2. Parameters θ and Σ_θ

| group | parameters | Δ (used) | change correlation r | source of Δ | source of r | reference value |
|---|---|---|---|---|---|---|
| bias b_i (μ_i = b_i sd_i, sd units) | 99 | 0.299 ± 0.021 | Cov(b) = Δ_b² C (base error correlation) | single-hour tracking error of the bias, zones pooled, in the hour's sd (NY/Texas grid-case value): nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet, se 0.0209 | bias errors correlate like the hourly errors (same source, per-pair ratio about 1.0–1.1) | Cov Δ² D C D |
| spread log s_i | 99 | 0.179 ± 0.014 | 0.074 ± 0.110 (equicorrelated) | single-hour tracking error of log s, block ewma 60, zones pooled (results/nyiso_spread_tracking hour_pooled.parquet; grid-case value) | pooled rbar, same; pair correlations show no distance or size dependence | whole-day ewma 60 row: Δ_s 0.13, r 0.06 |
| correlation, Fisher z_ij (i < j) | 4851 | Δ_z = 0.113 ± 0.009 (scaled: δρ sd 0.0005 to 0.0269) | 0.291 ± 0.059 between pairs (shared factor) | tracking error of zone-pair Fisher z, curve+ewma 90, target (i) (rho_delta.parquet; 0.097 in correlation units) | rbar, same | Δ_z 0.113, c 0.29 |

Assumptions and mismatches:

- Spread is log s_i (draws s = exp(δ)); at θ0 its score equals that of the multiplier s.
- ρ: δz_ij = Δ_z,ij (sqrt(1 − c) e_ij + sqrt(c) f), f shared by all pairs; draws ρ = tanh(atanh ρ0 + δz), the delta method uses δρ = (1 − ρ0²) δz.
- Bus-pair transfer of Δ_z (zone pairs have ρ about 0.3–0.6, bus pairs about 0.03): 'scaled' multiplies Δ_z by a_i a_j (the change attenuates with bus size like ρ itself); 'same' keeps Δ_z on every bus pair. Main run: scaled; B under the other is the rho_alt row. Under 'same' no draw is positive definite (the 4851 independent parts, sd about 0.1 each, alone give a random matrix with spectral radius near 2), so it cannot be nested and is reported by the delta method only.
- Spread–ρ cross term: results/nyiso_spread_tracking keeps only its NYCA aggregate (gap_linear.parquet, 'cross'), not the per-pair covariances of the spread and Fisher-z tracking errors (the joint Σ is not saved), so the run has spread and ρ independent. In the NYCA linearisation the cross term is 0.00255 of the 0.01157 total Δ² (22%; summary 'Closing the NYCA spread gap').
- Groups independent of each other (the NYISO b – log s correlation -0.46 (departure_corr.parquet, params_annual) is ignored).
- θ draws are Gaussian, rejected and redrawn if any s_i ≤ 0 or the correlation matrix is not positive definite.

Total bias t = Σ_i b_i sd_i (MW): exact sd 39.36 MW; over the total-load error sd 131.73 MW that is 0.2988 (= Δ_b = 0.299, as it must be when Cov(b) = Δ_b² C).

## 2c. Marginal shape and its parameters

Family: Jones-Faddy skew-t marginals, Gaussian copula with correlation C (the base correlation above); each bus error standardised to mean b_i sd_i and sd s_i sd_i (lmpsens.distributions.GaussianCopulaSkewT). Per-zone skew-t fits, whole record (results/nyiso_params/fits_families.parquet, family skewt), by zone mean load:

| zone | load (MW) | ν | g | 1/ν_L | 1/ν_R | skewness |
|---|---|---|---|---|---|---|
| MILLWD | 322 | 7.61 | +0.0118 | 0.126 | 0.137 | +0.155 |
| NORTH | 624 | 6.56 | -0.0245 | 0.165 | 0.140 | -0.347 |
| DUNWOD | 688 | 6.13 | +0.0047 | 0.161 | 0.166 | +0.069 |
| MHKVL | 883 | 16.99 | +0.0063 | 0.056 | 0.062 | +0.083 |
| GENESE | 1125 | 7.73 | +0.0157 | 0.122 | 0.137 | +0.206 |
| HUDVL | 1131 | 6.73 | +0.0204 | 0.138 | 0.159 | +0.285 |
| CAPITL | 1343 | 9.98 | +0.0050 | 0.098 | 0.103 | +0.063 |
| WEST | 1769 | 9.29 | -0.0100 | 0.113 | 0.103 | -0.127 |
| CENTRL | 1828 | 11.14 | +0.0085 | 0.086 | 0.094 | +0.106 |
| LONGIL | 2445 | 5.65 | +0.0202 | 0.167 | 0.187 | +0.322 |
| NYC | 5972 | 5.00 | +0.0191 | 0.190 | 0.209 | +0.353 |

No size dependence is evident (Spearman rank correlation with zone load: 1/ν +0.15, g +0.41; 11 zones), so every bus takes the zone medians: **ν = 7.610, g = +0.00849** (the medians of ν and g come from different zones).

| group | parameters | Δ (used) | change correlation r | source |
|---|---|---|---|---|
| tail weight 1/ν_i | 99 | 0.0601 | 0.29 | results/nyiso_shape_tracking/delta.parquet, curve+ewma 365, target (ii), zones 0.0601 ± 0.0076, rbar 0.29 ± 0.10 |
| skew g_i | 99 | 0.0239 | 0.35 | results/nyiso_shape_tracking/delta.parquet, ewma 365, target (ii), zones 0.0239 ± 0.0028, rbar 0.35 ± 0.09 |

Draws: 1/ν_i and g_i Gaussian around the base, then clipped so 1/ν_L, 1/ν_R ∈ [0.002, 0.45] (clipped bus-values counted in the timing table). Scores at θ0 in closed form (`copula_score_parts`, checked against GaussianCopulaSkewT.scores and central differences in tests/test_case118_nested.py); quantiles T_i(z) by the 'grid' method of lmpsens.quantile (accuracy and timing of the methods in results/jf_quantile/summary.md), dF/d(a, b) from a cubic spline in the normal score (`QuantileTable`). The total-load log-sd check (2b) is Gaussian-only and is not run.

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Bus 49's marginal is a 1-D skewt: Q(θ) = P(x49 > c) and its gradient in (b, log s, 1/ν, g) in closed form from SkewT.cdf / cdf_grad (`toy_exact_marginal`, finite-difference test), B exact = Δ |∂Q/∂θ_49| per group. LR on the delta run's n = 100,000 samples at θ0; the θ draws for σ_I move only the shape groups (ρ does not move the marginal). For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | bias | 0.0404 | 0.02064 | 0.02124 | 0.02115 | +1.62 |
| 1{x49 > 1.75 sd49} (skewt) | spread | 0.0404 | 0.02167 | 0.02207 | 0.02203 | +0.99 |
| 1{x49 > 1.75 sd49} (skewt) | rho | 0.0404 | 0 | 0.000275 | 4.3e-05 | +0.21 |
| 1{x49 > 1.75 sd49} (skewt) | tail | 0.0404 | 0.00176 | 0.00171 | 0.00164 | -0.77 |
| 1{x49 > 1.75 sd49} (skewt) | skew | 0.0404 | 0.00432 | 0.00446 | 0.00444 | +0.67 |
| 1{x49 > 1.75 sd49} (skewt) | all | 0.0404 | 0.03029 | 0.031 | 0.0309 | +1.31 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 100 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | 0.03427 ± 0.00057 | 0.03026 ± 0.0026 | 0.03028 ± 0.0026 | 0.03029 | +0.0095 | 0.21 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 1207 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 100 × 1,000 = 100,000 samples, 2185 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 29.03 ± 0.011 | 3.383 | 0.9097 | 0.9087 ± 0.0035 | 0.7867 ± 0.053 | 0.8685 ± 0.032 | +2.5 / +1.3 | 14 | 18 | 15 |
| P(λ49>35) | 0.04829 ± 0.00068 | 0.2144 | 0.03112 | 0.031 ± 0.00044 | 0.03145 ± 0.0028 | 0.03418 ± 0.0025 | -0.2 / -1.2 | 48 | 46 | 39 |
| E[λ10] | 27.38 ± 0.0053 | 1.667 | 0.4442 | 0.4437 ± 0.0017 | 0.3779 ± 0.025 | 0.4172 ± 0.016 | +2.8 / +1.7 | 14 | 19 | 16 |
| P(λ10>30) | 0.04831 ± 0.00068 | 0.2144 | 0.03112 | 0.031 ± 0.00044 | 0.03143 ± 0.0028 | 0.03416 ± 0.0025 | -0.2 / -1.2 | 48 | 47 | 39 |
| E[λ75] | 26.06 ± 0.001 | 0.3173 | 0.08487 | 0.08477 ± 0.00036 | 0.07255 ± 0.005 | 0.08004 ± 0.0031 | +2.7 / +1.5 | 14 | 19 | 16 |
| P(λ75>26.6) | 0.04822 ± 0.00068 | 0.2142 | 0.03106 | 0.03094 ± 0.00044 | 0.03124 ± 0.0028 | 0.03396 ± 0.0025 | -0.1 / -1.1 | 48 | 47 | 40 |
| E[λ106] | 27.58 ± 0.0018 | 0.5674 | 0.1065 | 0.1062 ± 0.0011 | 0.1065 ± 0.007 | 0.1155 ± 0.0072 | -0.0 / -1.2 | 29 | 28 | 24 |
| P(λ106>28.13) | 0.0479 ± 0.00068 | 0.2136 | 0.03085 | 0.03073 ± 0.00044 | 0.03095 ± 0.0027 | 0.03365 ± 0.0025 | -0.1 / -1.1 | 48 | 48 | 40 |
| E[λ112] | 28.16 ± 0.0019 | 0.598 | 0.08818 | 0.08783 ± 0.0015 | 0.153 ± 0.045 | 0.1548 ± 0.043 | -1.1 / -1.2 | 46 | 15 | 15 |
| P(λ112>28.45) | 0.0479 ± 0.00068 | 0.2136 | 0.03085 | 0.03073 ± 0.00044 | 0.03095 ± 0.0027 | 0.03365 ± 0.0025 | -0.1 / -1.1 | 48 | 48 | 40 |
| E[λ89] | 25.63 ± 0.0031 | 0.9899 | 0.245 | 0.2447 ± 0.00089 | 0.2256 ± 0.017 | 0.2343 ± 0.016 | +1.2 / +0.7 | 16 | 19 | 18 |
| P(λ89>27.25) | 0.03489 ± 0.00058 | 0.1835 | 0.02305 | 0.02294 ± 0.00039 | 0.02315 ± 0.0023 | 0.02506 ± 0.0022 | -0.1 / -0.9 | 64 | 63 | 54 |
| E[λ103] | 28.52 ± 0.0021 | 0.6554 | 0.08806 | 0.08765 ± 0.0017 | 0.09926 ± 0.0092 | 0.1018 ± 0.0097 | -1.2 / -1.3 | 56 | 44 | 41 |
| P(λ103>28) | 0.9534 ± 0.00067 | 0.2108 | 0.03162 | 0.03151 ± 0.00046 | 0.03457 ± 0.0034 | 0.03524 ± 0.0035 | -0.8 / -1.0 | 45 | 37 | 36 |

Total bias over the 100 'all' draws: sample sd 35.2 MW against exact 39.4 MW; corr(Q̄_b, t_b): E[λ49] 0.93, P(λ49>35) 0.84, E[λ10] 0.93, P(λ10>30) 0.84, E[λ75] 0.93, P(λ75>26.6) 0.84, E[λ106] 0.83, P(λ106>28.13) 0.84, E[λ112] 0.19, P(λ112>28.45) 0.84, E[λ89] 0.56, P(λ89>27.25) 0.81, E[λ103] 0.45, P(λ103>28) 0.40.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.9097 | 0.9087 ± 0.0035 | 0.00 | 0.7867 ± 0.053 | 0.8685 ± 0.032 | +2.5 |
| E[λ49] | bias | 0.9069 | 0.9063 ± 0.0035 | 0.00 | 0.8551 ± 0.06 | 0.9139 ± 0.029 | +0.9 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.4711 | 0.465 ± 0.02 | 0.03 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.05677 | 0.05181 ± 0.0048 | 0.17 | - | - | - |
| P(λ49>35) | all | 0.03112 | 0.031 ± 0.00044 | 0.01 | 0.03145 ± 0.0028 | 0.03418 ± 0.0025 | -0.2 |
| P(λ49>35) | bias | 0.02897 | 0.02889 ± 0.00041 | 0.01 | 0.03187 ± 0.0031 | 0.03398 ± 0.0021 | -0.9 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.07575 | 0.07558 ± 0.002 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00953 | 0.00941 ± 0.00031 | 0.02 | - | - | - |
| E[λ10] | all | 0.4442 | 0.4437 ± 0.0017 | 0.00 | 0.3779 ± 0.025 | 0.4172 ± 0.016 | +2.8 |
| E[λ10] | bias | 0.4431 | 0.4428 ± 0.0017 | 0.00 | 0.4167 ± 0.029 | 0.4453 ± 0.014 | +0.9 |
| E[λ10] | rho, other bus-pair transfer (same; delta only) | 0.2073 | 0.2039 ± 0.0097 | 0.03 | - | - | - |
| E[λ10] | spread, Cov(s) = Δ_s² C (comparison) | 0.02515 | 0.02239 ± 0.0024 | 0.21 | - | - | - |
| P(λ10>30) | all | 0.03112 | 0.031 ± 0.00044 | 0.01 | 0.03143 ± 0.0028 | 0.03416 ± 0.0025 | -0.2 |
| P(λ10>30) | bias | 0.02896 | 0.02889 ± 0.00041 | 0.01 | 0.03187 ± 0.0031 | 0.03398 ± 0.0021 | -0.9 |
| P(λ10>30) | rho, other bus-pair transfer (same; delta only) | 0.07576 | 0.07558 ± 0.002 | 0.00 | - | - | - |
| P(λ10>30) | spread, Cov(s) = Δ_s² C (comparison) | 0.00953 | 0.00941 ± 0.00031 | 0.02 | - | - | - |
| E[λ75] | all | 0.08487 | 0.08477 ± 0.00036 | 0.00 | 0.07255 ± 0.005 | 0.08004 ± 0.0031 | +2.7 |
| E[λ75] | bias | 0.08455 | 0.08449 ± 0.00035 | 0.00 | 0.07995 ± 0.0057 | 0.08545 ± 0.0028 | +0.8 |
| E[λ75] | rho, other bus-pair transfer (same; delta only) | 0.05037 | 0.04985 ± 0.002 | 0.02 | - | - | - |
| E[λ75] | spread, Cov(s) = Δ_s² C (comparison) | 0.00602 | 0.00561 ± 0.00045 | 0.13 | - | - | - |
| P(λ75>26.6) | all | 0.03106 | 0.03094 ± 0.00044 | 0.01 | 0.03124 ± 0.0028 | 0.03396 ± 0.0025 | -0.1 |
| P(λ75>26.6) | bias | 0.02891 | 0.02883 ± 0.00041 | 0.01 | 0.03179 ± 0.0031 | 0.03389 ± 0.0021 | -0.9 |
| P(λ75>26.6) | rho, other bus-pair transfer (same; delta only) | 0.07561 | 0.07543 ± 0.002 | 0.00 | - | - | - |
| P(λ75>26.6) | spread, Cov(s) = Δ_s² C (comparison) | 0.00951 | 0.00939 ± 0.00031 | 0.02 | - | - | - |
| E[λ106] | all | 0.1065 | 0.1062 ± 0.0011 | 0.00 | 0.1065 ± 0.007 | 0.1155 ± 0.0072 | -0.0 |
| E[λ106] | bias | 0.1039 | 0.1038 ± 0.00095 | 0.00 | 0.1007 ± 0.012 | 0.1066 ± 0.0087 | +0.3 |
| E[λ106] | rho, other bus-pair transfer (same; delta only) | 0.02684 | 0.0231 ± 0.004 | 0.26 | - | - | - |
| E[λ106] | spread, Cov(s) = Δ_s² C (comparison) | 0.02155 | 0.02116 ± 0.00084 | 0.04 | - | - | - |
| P(λ106>28.13) | all | 0.03085 | 0.03073 ± 0.00044 | 0.01 | 0.03095 ± 0.0027 | 0.03365 ± 0.0025 | -0.1 |
| P(λ106>28.13) | bias | 0.02873 | 0.02865 ± 0.00041 | 0.01 | 0.03158 ± 0.0031 | 0.03367 ± 0.0021 | -0.9 |
| P(λ106>28.13) | rho, other bus-pair transfer (same; delta only) | 0.0759 | 0.07573 ± 0.002 | 0.00 | - | - | - |
| P(λ106>28.13) | spread, Cov(s) = Δ_s² C (comparison) | 0.00941 | 0.00929 ± 0.00031 | 0.03 | - | - | - |
| E[λ112] | all | 0.08818 | 0.08783 ± 0.0015 | 0.01 | 0.153 ± 0.045 | 0.1548 ± 0.043 | -1.1 |
| E[λ112] | bias | 0.08152 | 0.0813 ± 0.0013 | 0.01 | 0.08661 ± 0.014 | 0.08902 ± 0.013 | -0.4 |
| E[λ112] | rho, other bus-pair transfer (same; delta only) | 0.06565 | 0.06403 ± 0.0048 | 0.05 | - | - | - |
| E[λ112] | spread, Cov(s) = Δ_s² C (comparison) | 0.03035 | 0.03003 ± 0.00092 | 0.02 | - | - | - |
| P(λ112>28.45) | all | 0.03085 | 0.03073 ± 0.00044 | 0.01 | 0.03095 ± 0.0027 | 0.03365 ± 0.0025 | -0.1 |
| P(λ112>28.45) | bias | 0.02873 | 0.02865 ± 0.00041 | 0.01 | 0.03158 ± 0.0031 | 0.03367 ± 0.0021 | -0.9 |
| P(λ112>28.45) | rho, other bus-pair transfer (same; delta only) | 0.0759 | 0.07573 ± 0.002 | 0.00 | - | - | - |
| P(λ112>28.45) | spread, Cov(s) = Δ_s² C (comparison) | 0.00941 | 0.00929 ± 0.00031 | 0.03 | - | - | - |
| E[λ89] | all | 0.245 | 0.2447 ± 0.00089 | 0.00 | 0.2256 ± 0.017 | 0.2343 ± 0.016 | +1.2 |
| E[λ89] | bias | 0.2442 | 0.244 ± 0.00087 | 0.00 | 0.1979 ± 0.014 | 0.2021 ± 0.015 | +3.6 |
| E[λ89] | rho, other bus-pair transfer (same; delta only) | 0.09089 | 0.08817 ± 0.0055 | 0.06 | - | - | - |
| E[λ89] | spread, Cov(s) = Δ_s² C (comparison) | 0.01297 | 0.01107 ± 0.00077 | 0.27 | - | - | - |
| P(λ89>27.25) | all | 0.02305 | 0.02294 ± 0.00039 | 0.01 | 0.02315 ± 0.0023 | 0.02506 ± 0.0022 | -0.1 |
| P(λ89>27.25) | bias | 0.02158 | 0.0215 ± 0.00037 | 0.01 | 0.02301 ± 0.0026 | 0.02445 ± 0.002 | -0.6 |
| P(λ89>27.25) | rho, other bus-pair transfer (same; delta only) | 0.0581 | 0.05793 ± 0.0018 | 0.01 | - | - | - |
| P(λ89>27.25) | spread, Cov(s) = Δ_s² C (comparison) | 0.00661 | 0.00648 ± 0.00027 | 0.04 | - | - | - |
| E[λ103] | all | 0.08806 | 0.08765 ± 0.0017 | 0.01 | 0.09926 ± 0.0092 | 0.1018 ± 0.0097 | -1.2 |
| E[λ103] | bias | 0.07824 | 0.07796 ± 0.0014 | 0.01 | 0.0906 ± 0.015 | 0.0913 ± 0.014 | -0.8 |
| E[λ103] | rho, other bus-pair transfer (same; delta only) | 0.09146 | 0.09008 ± 0.0052 | 0.03 | - | - | - |
| E[λ103] | spread, Cov(s) = Δ_s² C (comparison) | 0.03605 | 0.03574 ± 0.00099 | 0.02 | - | - | - |
| P(λ103>28) | all | 0.03162 | 0.03151 ± 0.00046 | 0.01 | 0.03457 ± 0.0034 | 0.03524 ± 0.0035 | -0.8 |
| P(λ103>28) | bias | 0.02844 | 0.02836 ± 0.0004 | 0.01 | 0.03426 ± 0.005 | 0.03439 ± 0.0048 | -1.1 |
| P(λ103>28) | rho, other bus-pair transfer (same; delta only) | 0.0255 | 0.02502 ± 0.0014 | 0.04 | - | - | - |
| P(λ103>28) | spread, Cov(s) = Δ_s² C (comparison) | 0.01264 | 0.01255 ± 0.00025 | 0.01 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.299 (covariance kept: Cov(b) = Δ_b² C, only the scale Δ_b changes), and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.299 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4429 ± 0.0017 | 0.9063 ± 0.0035 | 0.6067 ± 0.0023 | 0.06 | 0.06 |
| P(λ49>35) | 0.01412 ± 0.0002 | 0.02889 ± 0.00041 | 0.01934 ± 0.00028 | 0.34 | 0.33 |
| E[λ10] | 0.2164 ± 0.00082 | 0.4428 ± 0.0017 | 0.2964 ± 0.0011 | 0.05 | 0.05 |
| P(λ10>30) | 0.01412 ± 0.0002 | 0.02889 ± 0.00041 | 0.01934 ± 0.00028 | 0.34 | 0.33 |
| E[λ75] | 0.04129 ± 0.00017 | 0.08449 ± 0.00035 | 0.05656 ± 0.00024 | 0.07 | 0.07 |
| P(λ75>26.6) | 0.01409 ± 0.0002 | 0.02883 ± 0.00041 | 0.0193 ± 0.00028 | 0.34 | 0.33 |
| E[λ106] | 0.05071 ± 0.00046 | 0.1038 ± 0.00095 | 0.06946 ± 0.00064 | 0.21 | 0.20 |
| P(λ106>28.13) | 0.014 ± 0.0002 | 0.02865 ± 0.00041 | 0.01918 ± 0.00028 | 0.34 | 0.32 |
| E[λ112] | 0.03973 ± 0.00062 | 0.0813 ± 0.0013 | 0.05442 ± 0.00084 | 0.40 | 0.37 |
| P(λ112>28.45) | 0.014 ± 0.0002 | 0.02865 ± 0.00041 | 0.01918 ± 0.00028 | 0.34 | 0.32 |
| E[λ89] | 0.1192 ± 0.00043 | 0.244 ± 0.00087 | 0.1634 ± 0.00058 | 0.04 | 0.05 |
| P(λ89>27.25) | 0.01051 ± 0.00018 | 0.0215 ± 0.00037 | 0.01439 ± 0.00025 | 0.31 | 0.30 |
| E[λ103] | 0.03809 ± 0.00069 | 0.07796 ± 0.0014 | 0.05218 ± 0.00095 | 0.50 | 0.46 |
| P(λ103>28) | 0.01386 ± 0.0002 | 0.02836 ± 0.0004 | 0.01898 ± 0.00027 | 0.48 | 0.44 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.08304 ± 0.08 | 0.6302 | 0.01127 |
| P(λ49>35) | all | 0.00906 ± 0.0033 | 0.00104 | 5.31e-05 |
| E[λ10] | all | 0.04246 ± 0.039 | 0.1464 | 0.00354 |
| P(λ10>30) | all | 0.00906 ± 0.0033 | 0.00104 | 5.31e-05 |
| E[λ75] | all | 0.0096 ± 0.0074 | 0.00541 | 0.000143 |
| P(λ75>26.6) | all | 0.00868 ± 0.0033 | 0.00103 | 5.27e-05 |
| E[λ106] | all | -0.01819 ± 0.011 | 0.01184 | 0.0005 |
| P(λ106>28.13) | all | 0.00857 ± 0.0032 | 0.00101 | 5.23e-05 |
| E[λ112] | all | 0.03956 ± 0.03 | 0.09008 | 0.06666 |
| P(λ112>28.45) | all | 0.00862 ± 0.0032 | 0.00101 | 5.24e-05 |
| E[λ89] | all | 0.01806 ± 0.023 | 0.05186 | 0.00095 |
| P(λ89>27.25) | all | 0.00676 ± 0.0025 | 0.000575 | 3.94e-05 |
| E[λ103] | all | -0.03483 ± 0.01 | 0.01051 | 0.000656 |
| P(λ103>28) | all | -0.01054 ± 0.0036 | 0.00125 | 5.27e-05 |
| E[λ49] | bias | 0.03658 ± 0.087 | 0.7422 | 0.01104 |
| P(λ49>35) | bias | 0.00686 ± 0.0033 | 0.00107 | 5.11e-05 |
| E[λ10] | bias | 0.01522 ± 0.042 | 0.1763 | 0.00264 |
| P(λ10>30) | bias | 0.00684 ± 0.0033 | 0.00107 | 5.11e-05 |
| E[λ75] | bias | 0.00378 ± 0.0081 | 0.00649 | 9.67e-05 |
| P(λ75>26.6) | bias | 0.00676 ± 0.0033 | 0.00106 | 5.1e-05 |
| E[λ106] | bias | 0.00106 ± 0.01 | 0.01049 | 0.000344 |
| P(λ106>28.13) | bias | 0.00653 ± 0.0033 | 0.00105 | 5.05e-05 |
| E[λ112] | bias | -0.00342 ± 0.0091 | 0.00789 | 0.000384 |
| P(λ112>28.45) | bias | 0.00653 ± 0.0033 | 0.00105 | 5.05e-05 |
| E[λ89] | bias | -0.02498 ± 0.02 | 0.0401 | 0.000951 |
| P(λ89>27.25) | bias | 0.00306 ± 0.0024 | 0.000566 | 3.6e-05 |
| E[λ103] | bias | -0.0062 ± 0.0095 | 0.00867 | 0.000458 |
| P(λ103>28) | bias | -0.00229 ± 0.0036 | 0.00122 | 4.53e-05 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.02102 ± 0.00082 | 0.02122 ± 0.0008 | 0.02194 | 3.93e-05 ± 1.6e-05 | 0.00496 (0.008) | 0.00741 ± 0.0059 | -0.07135 ± 0.057 | 0.08304 ± 0.08 | 0.06085 ± 0.024 |
| P(λ49>35) | all | 0.000766 ± 5.1e-05 | 0.000791 ± 4.5e-05 | 0.000699 | 4.69e-06 ± 8.8e-07 | 7.06e-05 (0.068) | 0.000105 ± 4e-05 | 0.000207 ± 0.00017 | 0.00906 ± 0.0033 | 0.00726 ± 0.0014 |
| E[λ10] | all | 0.0101 ± 0.0004 | 0.0102 ± 0.00039 | 0.01072 | 1.99e-05 ± 7.7e-06 | 0.00128 (0.009) | 0.00191 ± 0.0015 | -0.02278 ± 0.013 | 0.04246 ± 0.039 | 0.03087 ± 0.012 |
| P(λ10>30) | all | 0.000766 ± 5.1e-05 | 0.00079 ± 4.5e-05 | 0.000699 | 4.7e-06 ± 8.8e-07 | 7.1e-05 (0.068) | 0.000106 ± 4e-05 | 0.000206 ± 0.00017 | 0.00906 ± 0.0033 | 0.00728 ± 0.0014 |
| E[λ75] | all | 0.00193 ± 8e-05 | 0.00195 ± 7.7e-05 | 0.00205 | 4.27e-06 ± 1.5e-06 | 5.87e-05 (0.011) | 8.76e-05 ± 6.2e-05 | -0.00078 ± 0.00051 | 0.0096 ± 0.0074 | 0.00662 ± 0.0023 |
| P(λ75>26.6) | all | 0.000762 ± 5e-05 | 0.000786 ± 4.5e-05 | 0.000697 | 4.61e-06 ± 8.8e-07 | 6.82e-05 (0.066) | 0.000102 ± 3.9e-05 | 0.000196 ± 0.00017 | 0.00868 ± 0.0033 | 0.00714 ± 0.0014 |
| E[λ106] | all | 0.00255 ± 0.00018 | 0.00257 ± 0.00018 | 0.00237 | 4.37e-06 ± 3.4e-06 | 6.12e-05 (0.005) | 9.15e-05 ± 0.00014 | 0.00205 ± 0.0017 | -0.01819 ± 0.011 | 0.00676 ± 0.0053 |
| P(λ106>28.13) | all | 0.000756 ± 5e-05 | 0.00078 ± 4.4e-05 | 0.000694 | 4.57e-06 ± 8.6e-07 | 6.72e-05 (0.067) | 0.0001 ± 3.8e-05 | 0.000188 ± 0.00017 | 0.00857 ± 0.0032 | 0.00709 ± 0.0013 |
| E[λ112] | all | 0.0016 ± 0.00084 | 0.00166 ± 0.00085 | 0.0015 | 1.2e-05 ± 1.7e-05 | 0.00046 (0.005) | 0.000687 ± 0.0019 | 0.01626 ± 0.013 | 0.03956 ± 0.03 | 0.01853 ± 0.026 |
| P(λ112>28.45) | all | 0.000756 ± 5e-05 | 0.000779 ± 4.4e-05 | 0.000694 | 4.58e-06 ± 8.7e-07 | 6.75e-05 (0.067) | 0.000101 ± 3.8e-05 | 0.000188 ± 0.00017 | 0.00862 ± 0.0032 | 0.0071 ± 0.0013 |
| E[λ89] | all | 0.00364 ± 0.00054 | 0.00355 ± 0.00054 | 0.00368 | -1.87e-05 ± 1e-05 | 0.00112 (0.022) | 0.00168 ± 0.0019 | -0.00496 ± 0.0074 | 0.01806 ± 0.023 | -0.02895 ± 0.016 |
| P(λ89>27.25) | all | 0.000549 ± 4.1e-05 | 0.000565 ± 3.8e-05 | 0.000516 | 3.19e-06 ± 7.3e-07 | 3.26e-05 (0.057) | 4.88e-05 ± 2.2e-05 | 0.000102 ± 0.00011 | 0.00676 ± 0.0025 | 0.00494 ± 0.0011 |
| E[λ103] | all | 0.00131 ± 0.00026 | 0.00131 ± 0.00026 | 0.000953 | -1.01e-06 ± 5.2e-06 | 3.31e-06 (0.000) | 4.94e-06 ± 5e-05 | 0.00268 ± 0.002 | -0.03483 ± 0.01 | -0.00157 ± 0.008 |
| P(λ103>28) | all | 0.000402 ± 9.3e-05 | 0.000398 ± 9.4e-05 | 0.000301 | -6.75e-07 ± 1.8e-06 | 1.47e-06 (0.001) | 2.19e-06 ± 1.2e-05 | 0.000249 ± 0.00025 | -0.01054 ± 0.0036 | -0.00105 ± 0.0028 |
| E[λ49] | bias | 0.02241 ± 0.00072 | 0.02221 ± 0.00074 | 0.02194 | 1.82e-05 ± 1.4e-05 | 0.00122 (0.002) | 0.00159 ± 0.0024 | 0.01381 ± 0.053 | 0.03658 ± 0.087 | 0.02816 ± 0.021 |
| P(λ49>35) | bias | 0.000819 ± 3.6e-05 | 0.00078 ± 3.1e-05 | 0.000699 | 3.53e-06 ± 5.8e-07 | 4.62e-05 (0.043) | 5.99e-05 ± 2e-05 | 0.00032 ± 0.00014 | 0.00686 ± 0.0033 | 0.00547 ± 0.0009 |
| E[λ10] | bias | 0.01092 ± 0.00035 | 0.01083 ± 0.00036 | 0.01072 | 7.76e-06 ± 6.7e-06 | 0.000223 (0.001) | 0.000289 ± 0.0005 | 0.00227 ± 0.012 | 0.01522 ± 0.042 | 0.01202 ± 0.01 |
| P(λ10>30) | bias | 0.000819 ± 3.6e-05 | 0.00078 ± 3.1e-05 | 0.000699 | 3.53e-06 ± 5.8e-07 | 4.62e-05 (0.043) | 5.99e-05 ± 2e-05 | 0.00032 ± 0.00014 | 0.00684 ± 0.0033 | 0.00547 ± 0.0009 |
| E[λ75] | bias | 0.00209 ± 6.8e-05 | 0.00207 ± 6.9e-05 | 0.00205 | 2.07e-06 ± 1.3e-06 | 1.58e-05 (0.002) | 2.05e-05 ± 2.5e-05 | 0.000162 ± 0.00047 | 0.00378 ± 0.0081 | 0.0032 ± 0.002 |
| P(λ75>26.6) | bias | 0.000816 ± 3.6e-05 | 0.000777 ± 3.1e-05 | 0.000697 | 3.53e-06 ± 5.8e-07 | 4.62e-05 (0.044) | 5.99e-05 ± 2e-05 | 0.000317 ± 0.00014 | 0.00676 ± 0.0033 | 0.00547 ± 0.0009 |
| E[λ106] | bias | 0.00243 ± 0.00014 | 0.00248 ± 0.00014 | 0.00237 | -4.33e-06 ± 2.6e-06 | 6.93e-05 (0.007) | 8.99e-05 ± 0.00011 | 0.000592 ± 0.0019 | 0.00106 ± 0.01 | -0.00671 ± 0.0041 |
| P(λ106>28.13) | bias | 0.000812 ± 3.5e-05 | 0.000773 ± 3.1e-05 | 0.000694 | 3.54e-06 ± 5.7e-07 | 4.64e-05 (0.044) | 6.02e-05 ± 1.9e-05 | 0.000313 ± 0.00014 | 0.00653 ± 0.0033 | 0.00549 ± 0.00088 |
| E[λ112] | bias | 0.00144 ± 0.0002 | 0.00152 ± 0.0002 | 0.0015 | -7.05e-06 ± 3.7e-06 | 0.000184 (0.023) | 0.000238 ± 0.00025 | 0.00131 ± 0.0023 | -0.00342 ± 0.0091 | -0.01092 ± 0.0057 |
| P(λ112>28.45) | bias | 0.000812 ± 3.5e-05 | 0.000773 ± 3.1e-05 | 0.000694 | 3.54e-06 ± 5.7e-07 | 4.64e-05 (0.044) | 6.02e-05 ± 1.9e-05 | 0.000313 ± 0.00014 | 0.00653 ± 0.0033 | 0.00549 ± 0.00088 |
| E[λ89] | bias | 0.0029 ± 0.00047 | 0.00281 ± 0.00048 | 0.00368 | 8.28e-06 ± 8.9e-06 | 0.000254 (0.006) | 0.000329 ± 0.00071 | -0.01869 ± 0.0062 | -0.02498 ± 0.02 | 0.01283 ± 0.014 |
| P(λ89>27.25) | bias | 0.000574 ± 3.1e-05 | 0.000544 ± 2.8e-05 | 0.000516 | 2.66e-06 ± 5.2e-07 | 2.63e-05 (0.046) | 3.41e-05 ± 1.3e-05 | 0.000135 ± 0.0001 | 0.00306 ± 0.0024 | 0.00413 ± 0.00081 |
| E[λ103] | bias | 0.000825 ± 0.00024 | 0.000922 ± 0.00024 | 0.000953 | -8.74e-06 ± 4.6e-06 | 0.000283 (0.033) | 0.000367 ± 0.00038 | 0.00226 ± 0.0026 | -0.0062 ± 0.0095 | -0.01354 ± 0.0071 |
| P(λ103>28) | bias | 0.000226 ± 9.4e-05 | 0.000254 ± 9.5e-05 | 0.000301 | -2.45e-06 ± 1.8e-06 | 2.21e-05 (0.018) | 2.87e-05 ± 4.2e-05 | 0.000378 ± 0.00033 | -0.00229 ± 0.0036 | -0.00379 ± 0.0027 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | -0.07875 ± 0.057 | -0.04795 ± 0.053 | 0.02219 ± 0.084 |
| P(λ49>35) | all | 0.000102 ± 0.00018 | 0.000212 ± 0.00011 | 0.0018 ± 0.0036 |
| E[λ10] | all | -0.02469 ± 0.013 | -0.01679 ± 0.012 | 0.01159 ± 0.04 |
| P(λ10>30) | all | 0.0001 ± 0.00018 | 0.00021 ± 0.00011 | 0.00178 ± 0.0036 |
| E[λ75] | all | -0.000868 ± 0.00051 | -0.000574 ± 0.00047 | 0.00298 ± 0.0078 |
| P(λ75>26.6) | all | 9.4e-05 ± 0.00018 | 0.000203 ± 0.00011 | 0.00154 ± 0.0035 |
| E[λ106] | all | 0.00196 ± 0.0017 | 0.00156 ± 0.0014 | -0.02496 ± 0.012 |
| P(λ106>28.13) | all | 8.77e-05 ± 0.00017 | 0.000195 ± 0.00011 | 0.00148 ± 0.0035 |
| E[λ112] | all | 0.01558 ± 0.013 | 0.000793 ± 0.0044 | 0.02103 ± 0.04 |
| P(λ112>28.45) | all | 8.72e-05 ± 0.00017 | 0.000194 ± 0.00011 | 0.00152 ± 0.0035 |
| E[λ89] | all | -0.00664 ± 0.0077 | -0.00145 ± 0.0059 | 0.04701 ± 0.028 |
| P(λ89>27.25) | all | 5.3e-05 ± 0.00011 | 8.27e-05 ± 6.6e-05 | 0.00182 ± 0.0027 |
| E[λ103] | all | 0.00267 ± 0.002 | 0.00123 ± 0.0011 | -0.03326 ± 0.013 |
| P(λ103>28) | all | 0.000247 ± 0.00025 | 0.000105 ± 0.00012 | -0.00949 ± 0.0046 |
| E[λ49] | bias | 0.01222 ± 0.053 | 0.01819 ± 0.051 | 0.00842 ± 0.089 |
| P(λ49>35) | bias | 0.00026 ± 0.00014 | 0.000185 ± 7.5e-05 | 0.00139 ± 0.0035 |
| E[λ10] | bias | 0.00198 ± 0.012 | 0.00388 ± 0.012 | 0.00321 ± 0.044 |
| P(λ10>30) | bias | 0.00026 ± 0.00014 | 0.000186 ± 7.5e-05 | 0.00137 ± 0.0035 |
| E[λ75] | bias | 0.000142 ± 0.00048 | 0.000162 ± 0.00044 | 0.000578 ± 0.0084 |
| P(λ75>26.6) | bias | 0.000258 ± 0.00015 | 0.000181 ± 7.5e-05 | 0.00129 ± 0.0034 |
| E[λ106] | bias | 0.000502 ± 0.0019 | 0.000809 ± 0.0011 | 0.00776 ± 0.011 |
| P(λ106>28.13) | bias | 0.000253 ± 0.00014 | 0.000178 ± 7.3e-05 | 0.00104 ± 0.0034 |
| E[λ112] | bias | 0.00108 ± 0.0023 | 0.000103 ± 0.00094 | 0.0075 ± 0.011 |
| P(λ112>28.45) | bias | 0.000253 ± 0.00014 | 0.000178 ± 7.3e-05 | 0.00104 ± 0.0034 |
| E[λ89] | bias | -0.01902 ± 0.0062 | -0.00868 ± 0.0042 | -0.03781 ± 0.025 |
| P(λ89>27.25) | bias | 0.000101 ± 0.0001 | 4.58e-05 ± 4.7e-05 | -0.00107 ± 0.0026 |
| E[λ103] | bias | 0.00189 ± 0.0027 | -9.06e-05 ± 0.0007 | 0.00734 ± 0.012 |
| P(λ103>28) | bias | 0.000349 ± 0.00034 | -4.11e-05 ± 7.5e-05 | 0.0015 ± 0.0045 |

## 4c. Curvature along the delta method's direction

Per draw the delta method's linear predictor ℓ = Σ_i ∂Q/∂b_i · b_i (+ Σ_i ∂Q/∂log s_i · log s_i for 'all'); Q̄_b regressed on [1, ℓ, ℓ²]. Var(ℓ) exact under Σ_θ. If the delta method were exact: slope 1, no quadratic or residual part. σ_I² (plain nested) ≈ slope part β² Var(ℓ) + quadratic part 2c² Var(ℓ)² + residual (variance the predictor misses, net of within-draw noise). Local: adding the biases (sd units) of the price's three most predictive bus loads (case118_buses selection) with all their squares and products; 'local added' is the further variance they explain.

| Q | variant | Var(ℓ) | β | c | slope part | quadratic part | residual | σ_I² | B² | local buses | local added |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8261 | 0.9811 ± 0.015 | 0.0708 ± 0.013 | 0.7951 | 0.00684 ± 0.0026 | 0.00199 | 0.6189 ± 0.084 | 0.8257 ± 0.0064 | 59,49,54 | 0.000433 |
| P(λ49>35) | all | 0.000938 | 1.088 ± 0.044 | 8.132 ± 1.4 | 0.00111 | 0.000116 ± 3.9e-05 | 7.1e-05 | 0.000989 ± 0.00018 | 0.000961 ± 2.7e-05 | 59,49,54 | 5.35e-06 |
| E[λ10] | all | 0.197 | 0.9608 ± 0.017 | 0.165 ± 0.033 | 0.1819 | 0.00211 ± 0.00085 | 0.00106 | 0.1428 ± 0.019 | 0.1968 ± 0.0015 | 59,49,54 | 0.000176 |
| P(λ10>30) | all | 0.000938 | 1.087 ± 0.044 | 8.166 ± 1.4 | 0.00111 | 0.000117 ± 3.9e-05 | 7.05e-05 | 0.000988 ± 0.00018 | 0.000961 ± 2.7e-05 | 59,49,54 | 5.41e-06 |
| E[λ75] | all | 0.00719 | 0.9652 ± 0.019 | 1.003 ± 0.19 | 0.0067 | 0.000104 ± 3.9e-05 | 5.49e-05 | 0.00526 ± 0.00072 | 0.00719 ± 6.1e-05 | 59,49,54 | 9.37e-06 |
| P(λ75>26.6) | all | 0.000934 | 1.083 ± 0.043 | 8.152 ± 1.4 | 0.0011 | 0.000116 ± 3.9e-05 | 6.9e-05 | 0.000976 ± 0.00018 | 0.000957 ± 2.7e-05 | 59,49,54 | 5.92e-06 |
| E[λ106] | all | 0.0113 | 1.035 ± 0.029 | -0.6798 ± 0.25 | 0.01211 | 0.000118 ± 8.5e-05 | 0.000342 | 0.01134 ± 0.0015 | 0.01128 ± 0.00023 | 59,112,49 | 0.000123 |
| P(λ106>28.13) | all | 0.000921 | 1.077 ± 0.044 | 8.14 ± 1.4 | 0.00107 | 0.000112 ± 3.8e-05 | 7.05e-05 | 0.000958 ± 0.00017 | 0.000944 ± 2.7e-05 | 59,112,49 | 7.21e-06 |
| E[λ112] | all | 0.00771 | 0.9936 ± 0.33 | -2.083 ± 2.9 | 0.00761 | 0.000516 ± 0.0014 | 0.01727 | 0.02341 ± 0.014 | 0.00771 ± 0.00027 | 112,110,104 | 0.01155 |
| P(λ112>28.45) | all | 0.000921 | 1.077 ± 0.044 | 8.156 ± 1.4 | 0.00107 | 0.000113 ± 3.9e-05 | 7.07e-05 | 0.000958 ± 0.00017 | 0.000944 ± 2.7e-05 | 112,110,104 | 1.67e-05 |
| E[λ89] | all | 0.0598 | 0.9348 ± 0.02 | 0.1736 ± 0.049 | 0.05226 | 0.000216 ± 0.00012 | 0.00105 | 0.05091 ± 0.0076 | 0.05986 ± 0.00043 | 90,88,85 | 0.000263 |
| P(λ89>27.25) | all | 0.000513 | 1.081 ± 0.044 | 12.29 ± 1.6 | 0.000599 | 7.95e-05 ± 2.1e-05 | 3.49e-05 | 0.000536 ± 0.00011 | 0.000526 ± 1.8e-05 | 90,88,85 | 9.56e-06 |
| E[λ103] | all | 0.00766 | 1.089 ± 0.035 | -2.632 ± 0.26 | 0.00909 | 0.000814 ± 0.00016 | 0.000279 | 0.00985 ± 0.0018 | 0.00768 ± 0.0003 | 112,110,104 | 7.98e-05 |
| P(λ103>28) | all | 0.000993 | 1.06 ± 0.029 | -7.001 ± 0.61 | 0.00112 | 9.67e-05 ± 1.7e-05 | 3.15e-05 | 0.00119 ± 0.00024 | 0.000993 ± 2.9e-05 | 112,110,104 | 9.76e-06 |
| E[λ49] | bias | 0.8226 | 0.965 ± 0.012 | 0.06112 ± 0.01 | 0.7661 | 0.00506 ± 0.0017 | 0.000114 | 0.7311 ± 0.1 | 0.8214 ± 0.0063 | 59,49,54 | 0.00101 |
| P(λ49>35) | bias | 0.000839 | 1.066 ± 0.026 | 7.861 ± 0.68 | 0.000954 | 8.7e-05 ± 1.5e-05 | 1.55e-06 | 0.00102 ± 0.0002 | 0.000835 ± 2.4e-05 | 59,49,54 | 5.11e-06 |
| E[λ10] | bias | 0.1963 | 0.9635 ± 0.012 | 0.1163 ± 0.021 | 0.1822 | 0.00104 ± 0.00038 | 0.00011 | 0.1736 ± 0.024 | 0.1961 ± 0.0015 | 59,49,54 | 0.000258 |
| P(λ10>30) | bias | 0.000839 | 1.066 ± 0.026 | 7.871 ± 0.68 | 0.000954 | 8.72e-05 ± 1.5e-05 | 1.43e-06 | 0.00102 ± 0.0002 | 0.000834 ± 2.4e-05 | 59,49,54 | 5.09e-06 |
| E[λ75] | bias | 0.00715 | 0.9677 ± 0.012 | 0.7387 ± 0.11 | 0.00669 | 5.58e-05 ± 1.6e-05 | -4.91e-07 | 0.00639 ± 0.0009 | 0.00714 ± 5.9e-05 | 59,49,54 | 8.65e-06 |
| P(λ75>26.6) | bias | 0.000836 | 1.065 ± 0.026 | 7.889 ± 0.69 | 0.000948 | 8.69e-05 ± 1.5e-05 | 2.45e-06 | 0.00101 ± 0.00019 | 0.000831 ± 2.4e-05 | 59,49,54 | 5.26e-06 |
| E[λ106] | bias | 0.0108 | 0.9956 ± 0.028 | -0.5831 ± 0.16 | 0.01071 | 7.93e-05 ± 4.3e-05 | 0.000411 | 0.01014 ± 0.0024 | 0.01077 ± 0.0002 | 59,112,49 | 0.000164 |
| P(λ106>28.13) | bias | 0.000825 | 1.063 ± 0.027 | 7.947 ± 0.71 | 0.000933 | 8.6e-05 ± 1.5e-05 | 5.83e-06 | 0.000997 ± 0.00019 | 0.000821 ± 2.4e-05 | 59,112,49 | 1e-05 |
| E[λ112] | bias | 0.00665 | 1.089 ± 0.032 | -2.361 ± 0.22 | 0.00788 | 0.000493 ± 9e-05 | 0.000244 | 0.0075 ± 0.0024 | 0.00661 ± 0.0002 | 112,110,104 | 0.000102 |
| P(λ112>28.45) | bias | 0.000825 | 1.063 ± 0.027 | 7.947 ± 0.71 | 0.000933 | 8.6e-05 ± 1.5e-05 | 5.83e-06 | 0.000997 ± 0.00019 | 0.000821 ± 2.4e-05 | 112,110,104 | 1.02e-05 |
| E[λ89] | bias | 0.05965 | 0.9724 ± 0.018 | 0.1284 ± 0.062 | 0.0564 | 0.000117 ± 0.00011 | 0.00028 | 0.03915 ± 0.0057 | 0.05955 ± 0.00043 | 90,88,85 | 0.000105 |
| P(λ89>27.25) | bias | 0.000466 | 1.051 ± 0.033 | 12.03 ± 1.2 | 0.000514 | 6.27e-05 ± 1.2e-05 | 6.68e-06 | 0.00053 ± 0.00012 | 0.000462 ± 1.6e-05 | 90,88,85 | 2.71e-06 |
| E[λ103] | bias | 0.00612 | 1.115 ± 0.031 | -3.269 ± 0.22 | 0.00761 | 0.000801 ± 0.00011 | 0.000115 | 0.00821 ± 0.0026 | 0.00608 ± 0.00022 | 112,110,104 | 2.85e-05 |
| P(λ103>28) | bias | 0.000809 | 1.113 ± 0.025 | -9.014 ± 0.48 | 0.001 | 0.000106 ± 1.1e-05 | 6.15e-06 | 0.00117 ± 0.00034 | 0.000804 ± 2.3e-05 | 112,110,104 | 2.59e-06 |

## 5. Timing (serial, one thread)

Toy (no OPF): 38.5 s. Delta run: 1207 OPF solves (4.4 s), region look-up 2.0 s, sampling 3.9 s, scores and bands (5049 parameters) 101.4 s. Quantile method 'grid' (build 1.5 s).

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20266100 / 20266200 | 0 | 326 | 2185 | 8.2 s | 2.3 s | 0.7 s | 11.4 s |
| bias | 20266101 / 20266201 | 0 | 0 | 1297 | 5.0 s | 1.8 s | 0.6 s | 7.5 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

