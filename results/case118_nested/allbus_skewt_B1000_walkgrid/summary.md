# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ1], E[λ2], E[λ3], E[λ4], E[λ5], E[λ6], E[λ7], E[λ8], E[λ9], E[λ10], E[λ11], E[λ12], E[λ13], E[λ14], E[λ15], E[λ16], E[λ17], E[λ18], E[λ19], E[λ20], E[λ21], E[λ22], E[λ23], E[λ24], E[λ25], E[λ26], E[λ27], E[λ28], E[λ29], E[λ30], E[λ31], E[λ32], E[λ33], E[λ34], E[λ35], E[λ36], E[λ37], E[λ38], E[λ39], E[λ40], E[λ41], E[λ42], E[λ43], E[λ44], E[λ45], E[λ46], E[λ47], E[λ48], E[λ49], E[λ50], E[λ51], E[λ52], E[λ53], E[λ54], E[λ55], E[λ56], E[λ57], E[λ58], E[λ59], E[λ60], E[λ61], E[λ62], E[λ63], E[λ64], E[λ65], E[λ66], E[λ67], E[λ68], E[λ70], E[λ71], E[λ72], E[λ73], E[λ74], E[λ75], E[λ76], E[λ77], E[λ78], E[λ79], E[λ80], E[λ81], E[λ82], E[λ83], E[λ84], E[λ85], E[λ86], E[λ87], E[λ88], E[λ89], E[λ90], E[λ91], E[λ92], E[λ93], E[λ94], E[λ95], E[λ96], E[λ97], E[λ98], E[λ99], E[λ100], E[λ101], E[λ102], E[λ103], E[λ104], E[λ105], E[λ106], E[λ107], E[λ108], E[λ109], E[λ110], E[λ111], E[λ112], E[λ113], E[λ114], E[λ115], E[λ116], E[λ117], E[λ118], P(λ1>29.9631), P(λ3>30.4802), P(λ16>30.4539), P(λ17>30.4803), P(λ20>27.9275), P(λ21>26.6111), P(λ23>29.9301), P(λ25>26.5794), P(λ26>25.7456), P(λ28>26.6007), P(λ31>29.0907), P(λ45>34.8098), P(λ46>34.8456), P(λ48>35.7369), P(λ53>31.8685), P(λ80>27.667), P(λ81>28.3295), P(λ82>27.0613), P(λ83>26.9639), P(λ84>26.9808), P(λ85>26.989), P(λ90>27.017), P(λ91>27.02), P(λ92>28.2826), P(λ93>27.9747), P(λ94>27.5385), P(λ101>27.9891), P(λ103>28.3796), P(λ104>28.2454), P(λ106>27.2006), P(λ112>28.4591). Bias model: tracked (Cov(b) = Δ_b² C). Seeds (np.random.default_rng): delta run 20270000; toy 20270010 (samples), 20270011 (closed-form θ draws), 20270012 / 20270013 (toy nested θ / x); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20270300+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 1000 θ draws × R = 1,000 samples per variant.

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
| spread log s_i | 99 | 0.140 ± nan | 0.300 ± nan (equicorrelated) | command line: single-hour tracking error of log s (results/nyiso_spread_tracking/hour_summary.md, hour targets pooled over 24 h, block ewma 60: zones 0.140 ± 0.021, rbar 0.301 ± 0.105; log s unitless) | same | Δ_s 0.14, r 0.30 |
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
| tail weight 1/ν_i | 99 | 0.0450 | 0.24 | command line: results/nyiso_shape_tracking/summary.md, best tracker ewma 365, target (ii), zones 0.0464 ± 0.0086 (0.0451 without MHKVL), rbar 0.24 ± 0.18 |
| skew g_i | 99 | 0.0290 | 0.48 | command line: results/nyiso_shape_tracking/summary.md, best tracker ewma 365, target (ii), zones 0.0289 ± 0.0043, rbar 0.48 ± 0.17 |

Draws: 1/ν_i and g_i Gaussian around the base, then clipped so 1/ν_L, 1/ν_R ∈ [0.002, 0.45] (clipped bus-values counted in the timing table). Scores at θ0 in closed form (`copula_score_parts`, checked against GaussianCopulaSkewT.scores and central differences in tests/test_case118_nested.py); quantiles T_i(z) by the 'grid' method of lmpsens.quantile (accuracy and timing of the methods in results/jf_quantile/summary.md), dF/d(a, b) from a cubic spline in the normal score (`QuantileTable`). The total-load log-sd check (2b) is Gaussian-only and is not run.

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Bus 49's marginal is a 1-D skewt: Q(θ) = P(x49 > c) and its gradient in (b, log s, 1/ν, g) in closed form from SkewT.cdf / cdf_grad (`toy_exact_marginal`, finite-difference test), B exact = Δ |∂Q/∂θ_49| per group. LR on the delta run's n = 100,000 samples at θ0; the θ draws for σ_I move only the shape groups (ρ does not move the marginal). For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | bias | 0.0407 | 0.01594 | 0.01603 | 0.01596 | +0.08 |
| 1{x49 > 1.75 sd49} (skewt) | spread | 0.0407 | 0.01698 | 0.01685 | 0.01681 | -0.41 |
| 1{x49 > 1.75 sd49} (skewt) | rho | 0.0407 | 0 | 0.00034 | 0 | -0.59 |
| 1{x49 > 1.75 sd49} (skewt) | tail | 0.0407 | 0.00134 | 0.00145 | 0.0014 | +0.55 |
| 1{x49 > 1.75 sd49} (skewt) | skew | 0.0407 | 0.00523 | 0.00503 | 0.00501 | -0.85 |
| 1{x49 > 1.75 sd49} (skewt) | all | 0.0407 | 0.0239 | 0.02384 | 0.02376 | -0.44 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 1000 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | 0.02549 ± 0.00036 | 0.02406 ± 0.00069 | 0.0241 ± 0.00071 | 0.0239 | +0.0049 | 0.20 |

## 4. Delta method against nested sampling, all buses (variant all)

Delta run 100,000 samples (746 OPF solves); nested 1000 × 1,000 (4572 OPF solves). σ_I with the total-bias control variate; ratio = σ_I / B (B corrected), se by the delta method; n* = (σ_Q / B)². Per-statistic rows: compare.parquet, delta.parquet; events: events.parquet.

| statistics | count | σ_I/B: 5% / 25% / 50% / 75% / 95% | median se of ratio | |z| > 2 / > 3 (ratio vs 1) | n*: min / 25% / 50% / 75% / max |
|---|---|---|---|---|---|
| E[λ_i] | 117 | 0.953 / 0.980 / 0.981 / 0.984 / 1.094 | 0.012 | 23 / 9 | 23 / 23 / 23 / 24 / 3010 |
| P event | 31 | 0.972 / 1.053 / 1.064 / 1.067 / 1.135 | 0.039 | 9 / 1 | 29 / 73 / 73 / 94 / 430 |

Extremes of σ_I/B (largest and smallest z):

| Q | Q(θ0) | B | σ_I CV | σ_I/B | z | n* |
|---|---|---|---|---|---|---|
| P(λ26>25.7456) | 0.9975 | 0.00241 ± 0.00013 | 0.00367 ± 0.0002 | 1.523 ± 0.119 | +4.4 | 430 |
| E[λ109] | 28.03 | 0.05829 ± 0.00075 | 0.06583 ± 0.002 | 1.129 ± 0.037 | +3.5 | 61 |
| E[λ110] | 28.19 | 0.05579 ± 0.00086 | 0.06403 ± 0.0021 | 1.148 ± 0.042 | +3.5 | 70 |
| E[λ111] | 28.19 | 0.05579 ± 0.00086 | 0.06403 ± 0.0021 | 1.148 ± 0.042 | +3.5 | 70 |
| E[λ108] | 27.97 | 0.05961 ± 0.00071 | 0.06683 ± 0.0019 | 1.121 ± 0.035 | +3.5 | 57 |
| E[λ90] | 25.85 | 0.1515 ± 0.00063 | 0.1429 ± 0.0029 | 0.943 ± 0.020 | -2.9 | 26 |
| E[λ89] | 25.63 | 0.188 ± 0.00067 | 0.1775 ± 0.0038 | 0.944 ± 0.020 | -2.7 | 27 |
| E[λ88] | 25.72 | 0.1697 ± 0.00065 | 0.1605 ± 0.0034 | 0.946 ± 0.020 | -2.7 | 27 |

Share of B² by group over all statistics (median / max):

| group | median | max |
|---|---|---|
| bias | 0.980 | 0.994 (P(λ28>26.6007)) |
| spread | 0.016 | 0.420 (P(λ26>25.7456)) |
| rho | 0.003 | 0.078 (P(λ85>26.989)) |
| tail | 0.000 | 0.005 (P(λ26>25.7456)) |
| skew | 0.001 | 0.087 (P(λ26>25.7456)) |

Curvature split, bias-only draws (curvature_projected.parquet): for statistics with gap σ_I² − B² > 2 se, the gap against the slope term (β² − 1) Var(ℓ) plus the quadratic term 2c² Var(ℓ)²; 'local added' = variance the three local bus biases explain beyond ℓ, ℓ².

No statistic has a gap above 2 se.

## 5. Timing (serial, one thread)

Toy (no OPF): 8.5 s. Delta run: 746 OPF solves (3.2 s), region look-up 1.9 s, sampling 4.0 s, scores and bands (5049 parameters) 47.4 s. Quantile method 'grid' (build 1.8 s).

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20270100 / 20270200 | 0 | 589 | 4572 | 19.3 s | 18.0 s | 7.5 s | 46.7 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

