# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35), E[λ10], P(λ10>30), E[λ75], P(λ75>26.6), E[λ106], P(λ106>28.13), E[λ112], P(λ112>28.45), E[λ89], P(λ89>27.25), E[λ103], P(λ103>28). Bias model: tracked (Cov(b) = Δ_b² C), Δ_b = 0.2988 (nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet, se 0.0209). Seeds (np.random.default_rng): delta run 20265000; toy 20265010 (samples), 20265011 (closed-form θ draws), 20265012 / 20265013 (toy nested θ / x), 20265014 (toy control-variate bootstrap); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20265300+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 100 θ draws × R = 1,000 samples per variant.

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

Family: Student-t (g = 0) marginals, Gaussian copula with correlation C (the base correlation above); each bus error standardised to mean b_i sd_i and sd s_i sd_i (lmpsens.distributions.GaussianCopulaSkewT). Per-zone skew-t fits, whole record (results/nyiso_params/fits_families.parquet, family skewt), by zone mean load:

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

No size dependence is evident (Spearman rank correlation with zone load: 1/ν +0.15, g +0.41; 11 zones), so every bus takes the zone medians: **ν = 7.610**, g = 0 (Student-t) (the medians of ν and g come from different zones).

| group | parameters | Δ (used) | change correlation r | source |
|---|---|---|---|---|
| tail weight 1/ν_i | 99 | 0.0601 | 0.29 | results/nyiso_shape_tracking/delta.parquet, curve+ewma 365, target (ii), zones 0.0601 ± 0.0076, rbar 0.29 ± 0.10 |

Draws: 1/ν_i and g_i Gaussian around the base, then clipped so 1/ν_L, 1/ν_R ∈ [0.002, 0.45] (clipped bus-values counted in the timing table). Scores at θ0 in closed form (`copula_score_parts`, checked against GaussianCopulaSkewT.scores and central differences in tests/test_case118_nested.py); quantiles T_i(z) by the 'grid' method of lmpsens.quantile (accuracy and timing of the methods in results/jf_quantile/summary.md), dF/d(a, b) from a cubic spline in the normal score (`QuantileTable`). The total-load log-sd check (2b) is Gaussian-only and is not run.

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Bus 49's marginal is a 1-D t: Q(θ) = P(x49 > c) and its gradient in (b, log s, 1/ν, g) in closed form from SkewT.cdf / cdf_grad (`toy_exact_marginal`, finite-difference test), B exact = Δ |∂Q/∂θ_49| per group. LR on the delta run's n = 100,000 samples at θ0; the θ draws for σ_I move only the shape groups (ρ does not move the marginal). For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (t) | bias | 0.0388 | 0.0206 | 0.02021 | 0.02012 | -1.55 |
| 1{x49 > 1.75 sd49} (t) | spread | 0.0388 | 0.02163 | 0.02145 | 0.0214 | -0.64 |
| 1{x49 > 1.75 sd49} (t) | rho | 0.0388 | 0 | 0.000253 | 0 | -1.11 |
| 1{x49 > 1.75 sd49} (t) | tail | 0.0388 | 0.00135 | 0.00137 | 0.0013 | -0.36 |
| 1{x49 > 1.75 sd49} (t) | all | 0.0388 | 0.0299 | 0.0295 | 0.0294 | -1.08 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 100 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (t) | 0.0343 ± 0.00067 | 0.03667 ± 0.0062 | 0.03663 ± 0.0062 | 0.0299 | +0.0089 | 0.28 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 1372 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 100 × 1,000 = 100,000 samples, 2537 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 29.01 ± 0.011 | 3.366 | 0.9024 | 0.9014 ± 0.0035 | 0.9689 ± 0.068 | 0.8798 ± 0.04 | -1.0 / +0.5 | 14 | 12 | 15 |
| P(λ49>35) | 0.04622 ± 0.00066 | 0.21 | 0.03046 | 0.03034 ± 0.00044 | 0.04255 ± 0.0053 | 0.03938 ± 0.004 | -2.0 / -2.0 | 48 | 24 | 28 |
| E[λ10] | 27.37 ± 0.0052 | 1.652 | 0.4411 | 0.4407 ± 0.0016 | 0.4722 ± 0.033 | 0.4288 ± 0.019 | -0.9 / +0.6 | 14 | 12 | 15 |
| P(λ10>30) | 0.04622 ± 0.00066 | 0.21 | 0.03046 | 0.03034 ± 0.00044 | 0.04255 ± 0.0053 | 0.03938 ± 0.004 | -2.0 / -2.0 | 48 | 24 | 28 |
| E[λ75] | 26.06 ± 0.00099 | 0.3138 | 0.08427 | 0.08418 ± 0.00035 | 0.09101 ± 0.0066 | 0.08268 ± 0.0039 | -1.0 / +0.4 | 14 | 12 | 14 |
| P(λ75>26.6) | 0.04612 ± 0.00066 | 0.2097 | 0.0304 | 0.03029 ± 0.00044 | 0.04229 ± 0.0053 | 0.03913 ± 0.004 | -2.0 / -2.0 | 48 | 25 | 29 |
| E[λ106] | 27.57 ± 0.0018 | 0.5806 | 0.1053 | 0.1051 ± 0.001 | 0.1365 ± 0.015 | 0.1265 ± 0.012 | -1.8 / -1.6 | 31 | 18 | 21 |
| P(λ106>28.13) | 0.04569 ± 0.00066 | 0.2088 | 0.03011 | 0.03 ± 0.00044 | 0.04155 ± 0.0052 | 0.03842 ± 0.004 | -1.9 / -1.9 | 48 | 25 | 30 |
| E[λ112] | 28.18 ± 0.014 | 4.389 | 0.1073 | 0.08672 ± 0.035 | 0.137 ± 0.022 | 0.132 ± 0.02 | -1.3 / -1.2 | 2.6e+03 | 1e+03 | 1.1e+03 |
| P(λ112>28.45) | 0.04571 ± 0.00066 | 0.2089 | 0.0301 | 0.02999 ± 0.00044 | 0.04156 ± 0.0052 | 0.03843 ± 0.004 | -1.9 / -1.9 | 48 | 25 | 30 |
| E[λ89] | 25.63 ± 0.0031 | 0.9871 | 0.2433 | 0.243 ± 0.00088 | 0.2402 ± 0.017 | 0.2305 ± 0.014 | +0.2 / +0.9 | 16 | 17 | 18 |
| P(λ89>27.25) | 0.03383 ± 0.00057 | 0.1808 | 0.02279 | 0.02268 ± 0.0004 | 0.03029 ± 0.0043 | 0.02803 ± 0.0032 | -1.6 / -1.5 | 64 | 36 | 42 |
| E[λ103] | 28.52 ± 0.0021 | 0.6715 | 0.08725 | 0.08683 ± 0.0017 | 0.136 ± 0.022 | 0.1333 ± 0.021 | -1.8 / -1.9 | 60 | 24 | 25 |
| P(λ103>28) | 0.9521 ± 0.00068 | 0.2136 | 0.03133 | 0.03121 ± 0.00045 | 0.04365 ± 0.0065 | 0.04301 ± 0.0061 | -1.6 / -1.7 | 47 | 24 | 25 |

Total bias over the 100 'all' draws: sample sd 44.0 MW against exact 39.4 MW; corr(Q̄_b, t_b): E[λ49] 0.93, P(λ49>35) 0.84, E[λ10] 0.93, P(λ10>30) 0.84, E[λ75] 0.93, P(λ75>26.6) 0.84, E[λ106] 0.83, P(λ106>28.13) 0.84, E[λ112] 0.36, P(λ112>28.45) 0.84, E[λ89] 0.63, P(λ89>27.25) 0.83, E[λ103] 0.45, P(λ103>28) 0.39.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.9024 | 0.9014 ± 0.0035 | 0.00 | 0.9689 ± 0.068 | 0.8798 ± 0.04 | -1.0 |
| E[λ49] | bias | 0.9 | 0.8994 ± 0.0035 | 0.00 | 0.8854 ± 0.058 | 0.9038 ± 0.034 | +0.2 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.4518 | 0.4454 ± 0.021 | 0.03 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.05691 | 0.05201 ± 0.0046 | 0.16 | - | - | - |
| P(λ49>35) | all | 0.03046 | 0.03034 ± 0.00044 | 0.01 | 0.04255 ± 0.0053 | 0.03938 ± 0.004 | -2.0 |
| P(λ49>35) | bias | 0.02847 | 0.02839 ± 0.00041 | 0.01 | 0.03278 ± 0.0033 | 0.03345 ± 0.0022 | -1.2 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.07532 | 0.07516 ± 0.002 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00906 | 0.00893 ± 0.00031 | 0.03 | - | - | - |
| E[λ10] | all | 0.4411 | 0.4407 ± 0.0016 | 0.00 | 0.4722 ± 0.033 | 0.4288 ± 0.019 | -0.9 |
| E[λ10] | bias | 0.4402 | 0.4399 ± 0.0016 | 0.00 | 0.4316 ± 0.028 | 0.4405 ± 0.017 | +0.3 |
| E[λ10] | rho, other bus-pair transfer (same; delta only) | 0.1989 | 0.1954 ± 0.0098 | 0.03 | - | - | - |
| E[λ10] | spread, Cov(s) = Δ_s² C (comparison) | 0.02552 | 0.02288 ± 0.0022 | 0.20 | - | - | - |
| P(λ10>30) | all | 0.03046 | 0.03034 ± 0.00044 | 0.01 | 0.04255 ± 0.0053 | 0.03938 ± 0.004 | -2.0 |
| P(λ10>30) | bias | 0.02847 | 0.02839 ± 0.00041 | 0.01 | 0.03278 ± 0.0033 | 0.03345 ± 0.0022 | -1.2 |
| P(λ10>30) | rho, other bus-pair transfer (same; delta only) | 0.07532 | 0.07516 ± 0.002 | 0.00 | - | - | - |
| P(λ10>30) | spread, Cov(s) = Δ_s² C (comparison) | 0.00906 | 0.00893 ± 0.00031 | 0.03 | - | - | - |
| E[λ75] | all | 0.08427 | 0.08418 ± 0.00035 | 0.00 | 0.09101 ± 0.0066 | 0.08268 ± 0.0039 | -1.0 |
| E[λ75] | bias | 0.08399 | 0.08393 ± 0.00034 | 0.00 | 0.08299 ± 0.0056 | 0.08472 ± 0.0032 | +0.2 |
| E[λ75] | rho, other bus-pair transfer (same; delta only) | 0.04853 | 0.04802 ± 0.002 | 0.02 | - | - | - |
| E[λ75] | spread, Cov(s) = Δ_s² C (comparison) | 0.00597 | 0.00557 ± 0.00043 | 0.13 | - | - | - |
| P(λ75>26.6) | all | 0.0304 | 0.03029 ± 0.00044 | 0.01 | 0.04229 ± 0.0053 | 0.03913 ± 0.004 | -2.0 |
| P(λ75>26.6) | bias | 0.02842 | 0.02834 ± 0.00041 | 0.01 | 0.03273 ± 0.0033 | 0.03339 ± 0.0022 | -1.2 |
| P(λ75>26.6) | rho, other bus-pair transfer (same; delta only) | 0.07516 | 0.075 ± 0.002 | 0.00 | - | - | - |
| P(λ75>26.6) | spread, Cov(s) = Δ_s² C (comparison) | 0.00903 | 0.00891 ± 0.00031 | 0.03 | - | - | - |
| E[λ106] | all | 0.1053 | 0.1051 ± 0.001 | 0.00 | 0.1365 ± 0.015 | 0.1265 ± 0.012 | -1.8 |
| E[λ106] | bias | 0.1029 | 0.1028 ± 0.0009 | 0.00 | 0.09434 ± 0.0059 | 0.09604 ± 0.004 | +1.5 |
| E[λ106] | rho, other bus-pair transfer (same; delta only) | 0.02722 | 0.02332 ± 0.0037 | 0.27 | - | - | - |
| E[λ106] | spread, Cov(s) = Δ_s² C (comparison) | 0.02132 | 0.0209 ± 0.0009 | 0.04 | - | - | - |
| P(λ106>28.13) | all | 0.03011 | 0.03 ± 0.00044 | 0.01 | 0.04155 ± 0.0052 | 0.03842 ± 0.004 | -1.9 |
| P(λ106>28.13) | bias | 0.02818 | 0.0281 ± 0.00041 | 0.01 | 0.03247 ± 0.0033 | 0.03313 ± 0.0022 | -1.2 |
| P(λ106>28.13) | rho, other bus-pair transfer (same; delta only) | 0.07544 | 0.07528 ± 0.002 | 0.00 | - | - | - |
| P(λ106>28.13) | spread, Cov(s) = Δ_s² C (comparison) | 0.00885 | 0.00873 ± 0.0003 | 0.03 | - | - | - |
| E[λ112] | all | 0.1073 | 0.08672 ± 0.035 | 0.35 | 0.137 ± 0.022 | 0.132 ± 0.02 | -1.3 |
| E[λ112] | bias | 0.08937 | 0.07857 ± 0.011 | 0.23 | 0.07938 ± 0.013 | 0.07995 ± 0.014 | -0.0 |
| E[λ112] | rho, other bus-pair transfer (same; delta only) | 0.1245 | 0.06731 ± 0.087 | 0.71 | - | - | - |
| E[λ112] | spread, Cov(s) = Δ_s² C (comparison) | 0.03606 | 0.01494 ± 0.038 | 0.83 | - | - | - |
| P(λ112>28.45) | all | 0.0301 | 0.02999 ± 0.00044 | 0.01 | 0.04156 ± 0.0052 | 0.03843 ± 0.004 | -1.9 |
| P(λ112>28.45) | bias | 0.02817 | 0.0281 ± 0.00041 | 0.01 | 0.03247 ± 0.0033 | 0.03313 ± 0.0022 | -1.2 |
| P(λ112>28.45) | rho, other bus-pair transfer (same; delta only) | 0.07544 | 0.07527 ± 0.002 | 0.00 | - | - | - |
| P(λ112>28.45) | spread, Cov(s) = Δ_s² C (comparison) | 0.00885 | 0.00873 ± 0.0003 | 0.03 | - | - | - |
| E[λ89] | all | 0.2433 | 0.243 ± 0.00088 | 0.00 | 0.2402 ± 0.017 | 0.2305 ± 0.014 | +0.2 |
| E[λ89] | bias | 0.2429 | 0.2427 ± 0.00087 | 0.00 | 0.2429 ± 0.019 | 0.2444 ± 0.018 | -0.0 |
| E[λ89] | rho, other bus-pair transfer (same; delta only) | 0.08932 | 0.08657 ± 0.0055 | 0.06 | - | - | - |
| E[λ89] | spread, Cov(s) = Δ_s² C (comparison) | 0.01229 | 0.01027 ± 0.00076 | 0.30 | - | - | - |
| P(λ89>27.25) | all | 0.02279 | 0.02268 ± 0.0004 | 0.01 | 0.03029 ± 0.0043 | 0.02803 ± 0.0032 | -1.6 |
| P(λ89>27.25) | bias | 0.0215 | 0.02143 ± 0.00037 | 0.01 | 0.0253 ± 0.0035 | 0.02578 ± 0.0026 | -1.0 |
| P(λ89>27.25) | rho, other bus-pair transfer (same; delta only) | 0.05857 | 0.05841 ± 0.0018 | 0.01 | - | - | - |
| P(λ89>27.25) | spread, Cov(s) = Δ_s² C (comparison) | 0.00599 | 0.00586 ± 0.00026 | 0.05 | - | - | - |
| E[λ103] | all | 0.08725 | 0.08683 ± 0.0017 | 0.01 | 0.136 ± 0.022 | 0.1333 ± 0.021 | -1.8 |
| E[λ103] | bias | 0.07805 | 0.07776 ± 0.0014 | 0.01 | 0.07795 ± 0.0067 | 0.07811 ± 0.0065 | -0.0 |
| E[λ103] | rho, other bus-pair transfer (same; delta only) | 0.09256 | 0.09112 ± 0.0052 | 0.03 | - | - | - |
| E[λ103] | spread, Cov(s) = Δ_s² C (comparison) | 0.03604 | 0.03571 ± 0.001 | 0.02 | - | - | - |
| P(λ103>28) | all | 0.03133 | 0.03121 ± 0.00045 | 0.01 | 0.04365 ± 0.0065 | 0.04301 ± 0.0061 | -1.6 |
| P(λ103>28) | bias | 0.02835 | 0.02827 ± 0.0004 | 0.01 | 0.02876 ± 0.0026 | 0.0288 ± 0.0025 | -0.2 |
| P(λ103>28) | rho, other bus-pair transfer (same; delta only) | 0.02746 | 0.027 ± 0.0015 | 0.03 | - | - | - |
| P(λ103>28) | spread, Cov(s) = Δ_s² C (comparison) | 0.01247 | 0.01238 ± 0.00024 | 0.01 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.299 (covariance kept: Cov(b) = Δ_b² C, only the scale Δ_b changes), and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.299 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4395 ± 0.0017 | 0.8994 ± 0.0035 | 0.6021 ± 0.0023 | 0.06 | 0.06 |
| P(λ49>35) | 0.01387 ± 0.0002 | 0.02839 ± 0.00041 | 0.019 ± 0.00028 | 0.33 | 0.31 |
| E[λ10] | 0.2149 ± 0.0008 | 0.4399 ± 0.0016 | 0.2944 ± 0.0011 | 0.05 | 0.05 |
| P(λ10>30) | 0.01387 ± 0.0002 | 0.02839 ± 0.00041 | 0.019 ± 0.00028 | 0.33 | 0.31 |
| E[λ75] | 0.04101 ± 0.00017 | 0.08393 ± 0.00034 | 0.05618 ± 0.00023 | 0.07 | 0.07 |
| P(λ75>26.6) | 0.01385 ± 0.0002 | 0.02834 ± 0.00041 | 0.01897 ± 0.00028 | 0.33 | 0.31 |
| E[λ106] | 0.05022 ± 0.00044 | 0.1028 ± 0.0009 | 0.0688 ± 0.00061 | 0.21 | 0.20 |
| P(λ106>28.13) | 0.01373 ± 0.0002 | 0.0281 ± 0.00041 | 0.01881 ± 0.00028 | 0.33 | 0.31 |
| E[λ112] | 0.03839 ± 0.0055 | 0.07857 ± 0.011 | 0.05259 ± 0.0076 | 0.25 | 0.19 |
| P(λ112>28.45) | 0.01373 ± 0.0002 | 0.0281 ± 0.00041 | 0.01881 ± 0.00028 | 0.33 | 0.31 |
| E[λ89] | 0.1186 ± 0.00043 | 0.2427 ± 0.00087 | 0.1625 ± 0.00059 | 0.04 | 0.04 |
| P(λ89>27.25) | 0.01047 ± 0.00018 | 0.02143 ± 0.00037 | 0.01434 ± 0.00025 | 0.29 | 0.27 |
| E[λ103] | 0.038 ± 0.00069 | 0.07776 ± 0.0014 | 0.05205 ± 0.00095 | 0.49 | 0.46 |
| P(λ103>28) | 0.01382 ± 0.0002 | 0.02827 ± 0.0004 | 0.01893 ± 0.00027 | 0.47 | 0.44 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.02324 ± 0.098 | 0.9497 | 0.011 |
| P(λ49>35) | all | 0.0116 ± 0.0044 | 0.00186 | 5.27e-05 |
| E[λ10] | all | 0.00931 ± 0.048 | 0.2259 | 0.00287 |
| P(λ10>30) | all | 0.0116 ± 0.0044 | 0.00186 | 5.27e-05 |
| E[λ75] | all | 0.0036 ± 0.0092 | 0.00838 | 9.85e-05 |
| P(λ75>26.6) | all | 0.01136 ± 0.0043 | 0.00184 | 5.24e-05 |
| E[λ106] | all | -0.03313 ± 0.014 | 0.01924 | 0.000605 |
| P(λ106>28.13) | all | 0.01122 ± 0.0043 | 0.00178 | 5.2e-05 |
| E[λ112] | all | -0.02673 ± 0.028 | 0.05725 | 0.03847 |
| P(λ112>28.45) | all | 0.01123 ± 0.0043 | 0.00178 | 5.2e-05 |
| E[λ89] | all | -0.03639 ± 0.024 | 0.05863 | 0.000943 |
| P(λ89>27.25) | all | 0.00731 ± 0.0031 | 0.000956 | 3.85e-05 |
| E[λ103] | all | -0.05427 ± 0.014 | 0.0193 | 0.000795 |
| P(λ103>28) | all | -0.01586 ± 0.0045 | 0.00196 | 5.78e-05 |
| E[λ49] | bias | 0.06247 ± 0.09 | 0.7949 | 0.01098 |
| P(λ49>35) | bias | 0.00814 ± 0.0034 | 0.00113 | 5.03e-05 |
| E[λ10] | bias | 0.02834 ± 0.044 | 0.1889 | 0.00263 |
| P(λ10>30) | bias | 0.00814 ± 0.0034 | 0.00113 | 5.03e-05 |
| E[λ75] | bias | 0.00631 ± 0.0084 | 0.00698 | 9.59e-05 |
| P(λ75>26.6) | bias | 0.00803 ± 0.0034 | 0.00112 | 5.02e-05 |
| E[λ106] | bias | 0.000838 ± 0.0098 | 0.00927 | 0.000368 |
| P(λ106>28.13) | bias | 0.00813 ± 0.0034 | 0.0011 | 4.99e-05 |
| E[λ112] | bias | -0.00627 ± 0.021 | 0.02561 | 0.0193 |
| P(λ112>28.45) | bias | 0.00813 ± 0.0034 | 0.0011 | 4.99e-05 |
| E[λ89] | bias | -0.02409 ± 0.025 | 0.05992 | 0.000938 |
| P(λ89>27.25) | bias | 0.0049 ± 0.0027 | 0.000677 | 3.66e-05 |
| E[λ103] | bias | -0.01068 ± 0.0084 | 0.00657 | 0.000495 |
| P(λ103>28) | bias | -0.00396 ± 0.003 | 0.000876 | 4.84e-05 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.02064 ± 0.00081 | 0.02094 ± 0.00077 | 0.02174 | 4.6e-05 ± 1.3e-05 | 0.01384 (0.015) | 0.01016 ± 0.0059 | -0.03856 ± 0.071 | 0.02324 ± 0.098 | 0.07128 ± 0.021 |
| P(λ49>35) | all | 0.000821 ± 5.4e-05 | 0.000856 ± 4.4e-05 | 0.000683 | 5.45e-06 ± 7.6e-07 | 0.000194 (0.104) | 0.000142 ± 4e-05 | 0.00063 ± 0.00032 | 0.0116 ± 0.0044 | 0.00844 ± 0.0012 |
| E[λ10] | all | 0.01006 ± 0.0004 | 0.01019 ± 0.00038 | 0.01063 | 2.08e-05 ± 6.6e-06 | 0.00283 (0.013) | 0.00208 ± 0.0013 | -0.0103 ± 0.017 | 0.00931 ± 0.048 | 0.03222 ± 0.01 |
| P(λ10>30) | all | 0.000821 ± 5.4e-05 | 0.000856 ± 4.4e-05 | 0.000683 | 5.44e-06 ± 7.6e-07 | 0.000194 (0.104) | 0.000142 ± 4e-05 | 0.00063 ± 0.00032 | 0.0116 ± 0.0044 | 0.00843 ± 0.0012 |
| E[λ75] | all | 0.00193 ± 7.7e-05 | 0.00197 ± 7.3e-05 | 0.00203 | 4.75e-06 ± 1.2e-06 | 0.000148 (0.018) | 0.000108 ± 5.7e-05 | -0.00025 ± 0.00065 | 0.0036 ± 0.0092 | 0.00736 ± 0.0019 |
| P(λ75>26.6) | all | 0.000817 ± 5.4e-05 | 0.000853 ± 4.4e-05 | 0.000682 | 5.46e-06 ± 7.5e-07 | 0.000195 (0.106) | 0.000143 ± 3.9e-05 | 0.000613 ± 0.00031 | 0.01136 ± 0.0043 | 0.00845 ± 0.0012 |
| E[λ106] | all | 0.00261 ± 0.00018 | 0.00256 ± 0.00017 | 0.00233 | -8.04e-06 ± 3e-06 | 0.000423 (0.022) | 0.00031 ± 0.00023 | 0.00496 ± 0.003 | -0.03313 ± 0.014 | -0.01246 ± 0.0046 |
| P(λ106>28.13) | all | 0.000806 ± 5.2e-05 | 0.000841 ± 4.2e-05 | 0.000678 | 5.35e-06 ± 7.3e-07 | 0.000187 (0.105) | 0.000137 ± 3.7e-05 | 0.000576 ± 0.00031 | 0.01122 ± 0.0043 | 0.00828 ± 0.0011 |
| E[λ112] | all | 0.00194 ± 0.00051 | 0.00183 ± 0.00051 | 0.00135 | -1.67e-05 ± 8.7e-06 | 0.00181 (0.032) | 0.00133 ± 0.0014 | 0.0099 ± 0.008 | -0.02673 ± 0.028 | -0.0258 ± 0.013 |
| P(λ112>28.45) | all | 0.000806 ± 5.2e-05 | 0.000842 ± 4.2e-05 | 0.000678 | 5.35e-06 ± 7.3e-07 | 0.000187 (0.105) | 0.000137 ± 3.7e-05 | 0.000577 ± 0.00031 | 0.01123 ± 0.0043 | 0.00828 ± 0.0011 |
| E[λ89] | all | 0.00345 ± 0.00043 | 0.00356 ± 0.00043 | 0.00365 | 1.59e-05 ± 7.3e-06 | 0.00166 (0.028) | 0.00122 ± 0.0011 | -0.00592 ± 0.0063 | -0.03639 ± 0.024 | 0.02468 ± 0.011 |
| P(λ89>27.25) | all | 0.000584 ± 3.9e-05 | 0.000615 ± 2.9e-05 | 0.00051 | 4.66e-06 ± 4.9e-07 | 0.000142 (0.149) | 0.000104 ± 2.2e-05 | 0.000271 ± 0.00018 | 0.00731 ± 0.0031 | 0.00723 ± 0.00076 |
| E[λ103] | all | 0.00141 ± 0.00029 | 0.0013 ± 0.00027 | 0.000933 | -1.74e-05 ± 4.6e-06 | 0.00197 (0.102) | 0.00145 ± 0.00077 | 0.01022 ± 0.0055 | -0.05427 ± 0.014 | -0.0269 ± 0.0071 |
| P(λ103>28) | all | 0.000391 ± 9.4e-05 | 0.000355 ± 8.9e-05 | 0.000297 | -5.48e-06 ± 1.5e-06 | 0.000196 (0.100) | 0.000144 ± 8e-05 | 0.000876 ± 0.00052 | -0.01586 ± 0.0045 | -0.00848 ± 0.0024 |
| E[λ49] | bias | 0.02161 ± 0.00085 | 0.02139 ± 0.00092 | 0.02174 | 1.12e-05 ± 1.7e-05 | 0.000449 (0.001) | 0.000603 ± 0.0019 | 0.00795 ± 0.062 | 0.06247 ± 0.09 | 0.01736 ± 0.027 |
| P(λ49>35) | bias | 0.00079 ± 3.7e-05 | 0.000718 ± 3.6e-05 | 0.000683 | 3.56e-06 ± 6.8e-07 | 4.52e-05 (0.040) | 6.08e-05 ± 2.3e-05 | 0.000313 ± 0.00015 | 0.00814 ± 0.0034 | 0.00551 ± 0.001 |
| E[λ10] | bias | 0.01053 ± 0.00041 | 0.01045 ± 0.00045 | 0.01063 | 4.26e-06 ± 8.5e-06 | 6.48e-05 (0.000) | 8.71e-05 ± 0.00035 | 0.000591 ± 0.015 | 0.02834 ± 0.044 | 0.0066 ± 0.013 |
| P(λ10>30) | bias | 0.00079 ± 3.7e-05 | 0.000718 ± 3.6e-05 | 0.000683 | 3.56e-06 ± 6.8e-07 | 4.52e-05 (0.040) | 6.08e-05 ± 2.3e-05 | 0.000313 ± 0.00015 | 0.00814 ± 0.0034 | 0.00551 ± 0.001 |
| E[λ75] | bias | 0.00203 ± 7.9e-05 | 0.002 ± 8.6e-05 | 0.00203 | 1.48e-06 ± 1.6e-06 | 7.77e-06 (0.001) | 1.04e-05 ± 2.3e-05 | 0.000133 ± 0.00055 | 0.00631 ± 0.0084 | 0.00229 ± 0.0025 |
| P(λ75>26.6) | bias | 0.000787 ± 3.8e-05 | 0.000714 ± 3.6e-05 | 0.000682 | 3.6e-06 ± 6.8e-07 | 4.63e-05 (0.041) | 6.22e-05 ± 2.3e-05 | 0.000311 ± 0.00015 | 0.00803 ± 0.0034 | 0.00558 ± 0.001 |
| E[λ106] | bias | 0.00215 ± 0.00013 | 0.00213 ± 0.00014 | 0.00233 | 7.57e-07 ± 2.7e-06 | 2.04e-06 (0.000) | 2.75e-06 ± 1.9e-05 | -0.00134 ± 0.0008 | 0.000838 ± 0.0098 | 0.00117 ± 0.0041 |
| P(λ106>28.13) | bias | 0.000785 ± 3.7e-05 | 0.000711 ± 3.5e-05 | 0.000678 | 3.65e-06 ± 6.5e-07 | 4.76e-05 (0.043) | 6.4e-05 ± 2.3e-05 | 0.000308 ± 0.00015 | 0.00813 ± 0.0034 | 0.00566 ± 0.001 |
| E[λ112] | bias | 0.0012 ± 0.0004 | 0.00116 ± 0.00044 | 0.00135 | 1.78e-06 ± 8.2e-06 | 1.13e-05 (0.000) | 1.52e-05 ± 0.00014 | 0.000219 ± 0.0029 | -0.00627 ± 0.021 | 0.00276 ± 0.013 |
| P(λ112>28.45) | bias | 0.000785 ± 3.7e-05 | 0.000711 ± 3.5e-05 | 0.000678 | 3.65e-06 ± 6.5e-07 | 4.76e-05 (0.043) | 6.39e-05 ± 2.3e-05 | 0.000308 ± 0.00015 | 0.00813 ± 0.0034 | 0.00565 ± 0.001 |
| E[λ89] | bias | 0.00332 ± 0.00055 | 0.00279 ± 0.00058 | 0.00365 | 2.65e-05 ± 1.1e-05 | 0.00251 (0.042) | 0.00338 ± 0.0028 | 0.00082 ± 0.0086 | -0.02409 ± 0.025 | 0.04108 ± 0.017 |
| P(λ89>27.25) | bias | 0.000591 ± 3.3e-05 | 0.000515 ± 3e-05 | 0.00051 | 3.76e-06 ± 5.6e-07 | 5.06e-05 (0.075) | 6.8e-05 ± 2e-05 | 0.000206 ± 0.00014 | 0.0049 ± 0.0027 | 0.00583 ± 0.00087 |
| E[λ103] | bias | 0.000625 ± 0.0002 | 0.000558 ± 0.00022 | 0.000933 | 3.31e-06 ± 4.1e-06 | 3.92e-05 (0.006) | 5.27e-05 ± 0.00013 | 5.52e-05 ± 0.001 | -0.01068 ± 0.0084 | 0.00513 ± 0.0064 |
| P(λ103>28) | bias | 0.000189 ± 7.5e-05 | 0.00016 ± 8.2e-05 | 0.000297 | 1.44e-06 ± 1.5e-06 | 7.43e-06 (0.008) | 9.98e-06 ± 2.1e-05 | 3e-05 ± 0.00015 | -0.00396 ± 0.003 | 0.00223 ± 0.0024 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | -0.04872 ± 0.071 | -0.05272 ± 0.05 | -0.04804 ± 0.1 |
| P(λ49>35) | all | 0.000487 ± 0.00032 | 0.000413 ± 0.00012 | 0.00316 ± 0.0045 |
| E[λ10] | all | -0.01237 ± 0.017 | -0.01414 ± 0.012 | -0.02291 ± 0.049 |
| P(λ10>30) | all | 0.000487 ± 0.00032 | 0.000413 ± 0.00012 | 0.00317 ± 0.0045 |
| E[λ75] | all | -0.000359 ± 0.00065 | -0.000394 ± 0.00044 | -0.00376 ± 0.0094 |
| P(λ75>26.6) | all | 0.00047 ± 0.00031 | 0.000407 ± 0.00012 | 0.00291 ± 0.0045 |
| E[λ106] | all | 0.00465 ± 0.003 | 0.00171 ± 0.0014 | -0.02067 ± 0.015 |
| P(λ106>28.13) | all | 0.000439 ± 0.00031 | 0.000384 ± 0.00011 | 0.00294 ± 0.0044 |
| E[λ112] | all | 0.00856 ± 0.0082 | 0.00238 ± 0.0029 | -0.000928 ± 0.031 |
| P(λ112>28.45) | all | 0.00044 ± 0.00031 | 0.000385 ± 0.00011 | 0.00295 ± 0.0044 |
| E[λ89] | all | -0.00714 ± 0.0064 | -0.00103 ± 0.0047 | -0.06106 ± 0.027 |
| P(λ89>27.25) | all | 0.000167 ± 0.00018 | 0.000182 ± 5.5e-05 | 8.42e-05 ± 0.0032 |
| E[λ103] | all | 0.00878 ± 0.0055 | 0.00127 ± 0.0011 | -0.02736 ± 0.016 |
| P(λ103>28) | all | 0.000732 ± 0.00053 | 5.79e-05 ± 9.8e-05 | -0.00738 ± 0.0051 |
| E[λ49] | bias | 0.00734 ± 0.062 | -0.02333 ± 0.061 | 0.04511 ± 0.094 |
| P(λ49>35) | bias | 0.000252 ± 0.00015 | 7.42e-05 ± 8e-05 | 0.00263 ± 0.0036 |
| E[λ10] | bias | 0.000504 ± 0.015 | -0.00604 ± 0.015 | 0.02174 ± 0.046 |
| P(λ10>30) | bias | 0.000252 ± 0.00015 | 7.42e-05 ± 8e-05 | 0.00263 ± 0.0036 |
| E[λ75] | bias | 0.000123 ± 0.00055 | -0.000201 ± 0.00053 | 0.00403 ± 0.0088 |
| P(λ75>26.6) | bias | 0.000249 ± 0.00015 | 6.93e-05 ± 8e-05 | 0.00245 ± 0.0036 |
| E[λ106] | bias | -0.00134 ± 0.0008 | -0.0014 ± 0.00093 | -0.000334 ± 0.011 |
| P(λ106>28.13) | bias | 0.000244 ± 0.00015 | 7.02e-05 ± 7.6e-05 | 0.00247 ± 0.0035 |
| E[λ112] | bias | 0.000204 ± 0.0029 | -0.000731 ± 0.0016 | -0.00902 ± 0.025 |
| P(λ112>28.45) | bias | 0.000244 ± 0.00015 | 7.04e-05 ± 7.6e-05 | 0.00248 ± 0.0035 |
| E[λ89] | bias | -0.00256 ± 0.009 | -0.00858 ± 0.005 | -0.06517 ± 0.03 |
| P(λ89>27.25) | bias | 0.000138 ± 0.00014 | 7.53e-06 ± 4.8e-05 | -0.00093 ± 0.0028 |
| E[λ103] | bias | 2.49e-06 ± 0.001 | -0.000867 ± 0.00038 | -0.01581 ± 0.011 |
| P(λ103>28) | bias | 2e-05 ± 0.00015 | -9.73e-05 ± 4e-05 | -0.00619 ± 0.0039 |

## 4c. Curvature along the delta method's direction

Per draw the delta method's linear predictor ℓ = Σ_i ∂Q/∂b_i · b_i (+ Σ_i ∂Q/∂log s_i · log s_i for 'all'); Q̄_b regressed on [1, ℓ, ℓ²]. Var(ℓ) exact under Σ_θ. If the delta method were exact: slope 1, no quadratic or residual part. σ_I² (plain nested) ≈ slope part β² Var(ℓ) + quadratic part 2c² Var(ℓ)² + residual (variance the predictor misses, net of within-draw noise). Local: adding the biases (sd units) of the price's three most predictive bus loads (case118_buses selection) with all their squares and products; 'local added' is the further variance they explain.

| Q | variant | Var(ℓ) | β | c | slope part | quadratic part | residual | σ_I² | B² | local buses | local added |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8133 | 0.9566 ± 0.012 | 0.05398 ± 0.0094 | 0.7443 | 0.00386 ± 0.0013 | 0.00335 | 0.9387 ± 0.13 | 0.8126 ± 0.0063 | 59,49,54 | 0.00104 |
| P(λ49>35) | all | 0.000901 | 1.103 ± 0.03 | 9.86 ± 0.68 | 0.0011 | 0.000158 ± 2.2e-05 | 3.8e-05 | 0.00181 ± 0.00045 | 0.000921 ± 2.7e-05 | 59,49,54 | 7.53e-06 |
| E[λ10] | all | 0.1944 | 0.9558 ± 0.013 | 0.09721 ± 0.02 | 0.1776 | 0.000714 ± 0.0003 | 0.000941 | 0.223 ± 0.031 | 0.1942 ± 0.0015 | 59,49,54 | 0.000344 |
| P(λ10>30) | all | 0.000901 | 1.103 ± 0.03 | 9.861 ± 0.68 | 0.0011 | 0.000158 ± 2.2e-05 | 3.8e-05 | 0.00181 ± 0.00045 | 0.000921 ± 2.7e-05 | 59,49,54 | 7.56e-06 |
| E[λ75] | all | 0.00709 | 0.9588 ± 0.013 | 0.6822 ± 0.1 | 0.00652 | 4.68e-05 ± 1.4e-05 | 3.23e-05 | 0.00828 ± 0.0012 | 0.00709 ± 5.9e-05 | 59,49,54 | 9.38e-06 |
| P(λ75>26.6) | all | 0.000898 | 1.097 ± 0.029 | 9.839 ± 0.67 | 0.00108 | 0.000156 ± 2.1e-05 | 3.63e-05 | 0.00179 ± 0.00044 | 0.000917 ± 2.7e-05 | 59,49,54 | 6.27e-06 |
| E[λ106] | all | 0.01109 | 1.142 ± 0.036 | -1.298 ± 0.22 | 0.01446 | 0.000414 ± 0.00014 | 0.000877 | 0.01863 ± 0.0042 | 0.01104 ± 0.00022 | 59,112,49 | 0.000228 |
| P(λ106>28.13) | all | 0.00088 | 1.096 ± 0.029 | 9.782 ± 0.68 | 0.00106 | 0.000148 ± 2e-05 | 3.43e-05 | 0.00173 ± 0.00044 | 0.0009 ± 2.6e-05 | 59,112,49 | 1.57e-05 |
| E[λ112] | all | 0.00938 | 0.7727 ± 0.23 | -4.774 ± 1.7 | 0.0056 | 0.00401 ± 0.0029 | 0.00538 | 0.01878 ± 0.006 | 0.00752 ± 0.006 | 112,110,104 | 0.00456 |
| P(λ112>28.45) | all | 0.00088 | 1.097 ± 0.029 | 9.779 ± 0.68 | 0.00106 | 0.000148 ± 2e-05 | 3.43e-05 | 0.00173 ± 0.00044 | 0.000899 ± 2.6e-05 | 112,110,104 | 4.76e-06 |
| E[λ89] | all | 0.05916 | 0.9708 ± 0.019 | 0.1593 ± 0.055 | 0.05576 | 0.000178 ± 0.00012 | 0.00109 | 0.05768 ± 0.0082 | 0.05907 ± 0.00043 | 90,88,85 | 0.000265 |
| P(λ89>27.25) | all | 0.000502 | 1.058 ± 0.031 | 12.99 ± 0.89 | 0.000561 | 8.5e-05 ± 1.2e-05 | 1.73e-05 | 0.000917 ± 0.00026 | 0.000514 ± 1.8e-05 | 90,88,85 | 6.72e-06 |
| E[λ103] | all | 0.00759 | 1.181 ± 0.044 | -4.207 ± 0.29 | 0.01058 | 0.00204 ± 0.00028 | 0.00028 | 0.01851 ± 0.006 | 0.00754 ± 0.0003 | 112,110,104 | 0.000146 |
| P(λ103>28) | all | 0.000979 | 1.102 ± 0.037 | -9.481 ± 0.69 | 0.00119 | 0.000172 ± 2.5e-05 | 4.41e-05 | 0.00191 ± 0.00056 | 0.000974 ± 2.8e-05 | 112,110,104 | 2.36e-05 |
| E[λ49] | bias | 0.8101 | 0.9676 ± 0.012 | 0.04982 ± 0.01 | 0.7584 | 0.00326 ± 0.0013 | -0.001 | 0.784 ± 0.1 | 0.809 ± 0.0063 | 59,49,54 | 0.000706 |
| P(λ49>35) | bias | 0.00081 | 1.037 ± 0.026 | 9.168 ± 0.71 | 0.000871 | 0.00011 ± 1.7e-05 | -4.34e-07 | 0.00107 ± 0.00021 | 0.000806 ± 2.3e-05 | 59,49,54 | 3.29e-06 |
| E[λ10] | bias | 0.1938 | 0.9661 ± 0.012 | 0.0903 ± 0.021 | 0.1808 | 0.000612 ± 0.00028 | -0.000236 | 0.1863 ± 0.024 | 0.1935 ± 0.0014 | 59,49,54 | 0.000179 |
| P(λ10>30) | bias | 0.00081 | 1.037 ± 0.026 | 9.168 ± 0.71 | 0.000871 | 0.00011 ± 1.7e-05 | -4.34e-07 | 0.00107 ± 0.00021 | 0.000806 ± 2.3e-05 | 59,49,54 | 3.29e-06 |
| E[λ75] | bias | 0.00705 | 0.9702 ± 0.012 | 0.6104 ± 0.11 | 0.00664 | 3.71e-05 ± 1.3e-05 | -8.88e-06 | 0.00689 ± 0.00092 | 0.00704 ± 5.8e-05 | 59,49,54 | 5.73e-06 |
| P(λ75>26.6) | bias | 0.000808 | 1.034 ± 0.026 | 9.227 ± 0.73 | 0.000864 | 0.000111 ± 1.8e-05 | 1.73e-06 | 0.00107 ± 0.00022 | 0.000803 ± 2.3e-05 | 59,49,54 | 3.45e-06 |
| E[λ106] | bias | 0.0106 | 0.9481 ± 0.024 | -0.09102 ± 0.19 | 0.00953 | 1.86e-06 ± 7.6e-06 | 0.000133 | 0.0089 ± 0.0011 | 0.01056 ± 0.00019 | 59,112,49 | 3.92e-05 |
| P(λ106>28.13) | bias | 0.000794 | 1.038 ± 0.026 | 9.394 ± 0.73 | 0.000855 | 0.000111 ± 1.7e-05 | -6e-07 | 0.00105 ± 0.00021 | 0.00079 ± 2.3e-05 | 59,112,49 | 7.9e-06 |
| E[λ112] | bias | 0.00799 | 0.8832 ± 0.18 | -2.522 ± 1.7 | 0.00623 | 0.000811 ± 0.0011 | 0.00172 | 0.0063 ± 0.0021 | 0.00617 ± 0.0018 | 112,110,104 | 0.00441 |
| P(λ112>28.45) | bias | 0.000794 | 1.038 ± 0.026 | 9.385 ± 0.73 | 0.000856 | 0.000111 ± 1.7e-05 | -4.64e-07 | 0.00105 ± 0.00021 | 0.000789 ± 2.3e-05 | 112,110,104 | 6.44e-06 |
| E[λ89] | bias | 0.05902 | 0.9824 ± 0.017 | 0.0841 ± 0.048 | 0.05696 | 4.93e-05 ± 5.6e-05 | 0.000738 | 0.05898 ± 0.0092 | 0.05892 ± 0.00042 | 90,88,85 | 0.000158 |
| P(λ89>27.25) | bias | 0.000462 | 1.033 ± 0.031 | 13.86 ± 1.1 | 0.000494 | 8.22e-05 ± 1.3e-05 | 3.13e-06 | 0.00064 ± 0.00018 | 0.000459 ± 1.6e-05 | 90,88,85 | 4.11e-06 |
| E[λ103] | bias | 0.00609 | 1.063 ± 0.027 | -2.621 ± 0.24 | 0.00688 | 0.00051 ± 9.3e-05 | -9.88e-05 | 0.00608 ± 0.001 | 0.00605 ± 0.00022 | 112,110,104 | 2.19e-05 |
| P(λ103>28) | bias | 0.000804 | 1.044 ± 0.025 | -6.859 ± 0.63 | 0.000877 | 6.08e-05 ± 1.1e-05 | -6.37e-07 | 0.000827 ± 0.00015 | 0.000799 ± 2.3e-05 | 112,110,104 | 1.88e-06 |

## 5. Timing (serial, one thread)

Toy (no OPF): 40.2 s. Delta run: 1372 OPF solves (5.4 s), region look-up 2.3 s, sampling 4.3 s, scores and bands (5049 parameters) 105.2 s. Quantile method 'grid' (build 1.7 s).

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20265100 / 20265200 | 0 | 158 | 2537 | 9.8 s | 2.6 s | 0.8 s | 13.3 s |
| bias | 20265101 / 20265201 | 0 | 0 | 1495 | 5.7 s | 1.9 s | 0.6 s | 8.4 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

