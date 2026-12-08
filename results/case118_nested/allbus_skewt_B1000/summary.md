# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ1], E[λ2], E[λ3], E[λ4], E[λ5], E[λ6], E[λ7], E[λ8], E[λ9], E[λ10], E[λ11], E[λ12], E[λ13], E[λ14], E[λ15], E[λ16], E[λ17], E[λ18], E[λ19], E[λ20], E[λ21], E[λ22], E[λ23], E[λ24], E[λ25], E[λ26], E[λ27], E[λ28], E[λ29], E[λ30], E[λ31], E[λ32], E[λ33], E[λ34], E[λ35], E[λ36], E[λ37], E[λ38], E[λ39], E[λ40], E[λ41], E[λ42], E[λ43], E[λ44], E[λ45], E[λ46], E[λ47], E[λ48], E[λ49], E[λ50], E[λ51], E[λ52], E[λ53], E[λ54], E[λ55], E[λ56], E[λ57], E[λ58], E[λ59], E[λ60], E[λ61], E[λ62], E[λ63], E[λ64], E[λ65], E[λ66], E[λ67], E[λ68], E[λ70], E[λ71], E[λ72], E[λ73], E[λ74], E[λ75], E[λ76], E[λ77], E[λ78], E[λ79], E[λ80], E[λ81], E[λ82], E[λ83], E[λ84], E[λ85], E[λ86], E[λ87], E[λ88], E[λ89], E[λ90], E[λ91], E[λ92], E[λ93], E[λ94], E[λ95], E[λ96], E[λ97], E[λ98], E[λ99], E[λ100], E[λ101], E[λ102], E[λ103], E[λ104], E[λ105], E[λ106], E[λ107], E[λ108], E[λ109], E[λ110], E[λ111], E[λ112], E[λ113], E[λ114], E[λ115], E[λ116], E[λ117], E[λ118], P(λ49>35), P(λ10>30), P(λ75>26.6), P(λ106>28.13), P(λ112>28.45), P(λ89>27.25), P(λ103>28), P(λ1>30.5486), P(λ5>30.533), P(λ16>30.5569), P(λ20>27.9275), P(λ21>26.6111), P(λ23>25.7499), P(λ24>30.0977), P(λ25>26.5794), P(λ28>26.6007), P(λ31>29.0908), P(λ45>34.8131), P(λ46>34.8641), P(λ48>35.7408), P(λ50>35.5017), P(λ53>31.8685), P(λ80>27.667), P(λ81>28.3323), P(λ82>27.2346), P(λ84>27.2008), P(λ90>27.2446), P(λ91>27.0641), P(λ92>28.2826), P(λ93>27.937), P(λ94>27.5385), P(λ96>27.5248), P(λ101>27.9891), P(λ104>26.6977). Bias model: tracked (Cov(b) = Δ_b² C), Δ_b = 0.2988 (nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet, se 0.0209). Seeds (np.random.default_rng): delta run 20270000; toy 20270010 (samples), 20270011 (closed-form θ draws), 20270012 / 20270013 (toy nested θ / x), 20270014 (toy control-variate bootstrap); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20270300+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 1000 θ draws × R = 1,000 samples per variant.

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
| 1{x49 > 1.75 sd49} (skewt) | bias | 0.0404 | 0.02064 | 0.02068 | 0.02058 | -0.17 |
| 1{x49 > 1.75 sd49} (skewt) | spread | 0.0404 | 0.02167 | 0.02151 | 0.02147 | -0.60 |
| 1{x49 > 1.75 sd49} (skewt) | rho | 0.0404 | 0 | 0.000265 | 0 | -0.50 |
| 1{x49 > 1.75 sd49} (skewt) | tail | 0.0404 | 0.00176 | 0.00187 | 0.00181 | +0.31 |
| 1{x49 > 1.75 sd49} (skewt) | skew | 0.0404 | 0.00432 | 0.00422 | 0.0042 | -0.71 |
| 1{x49 > 1.75 sd49} (skewt) | all | 0.0404 | 0.03029 | 0.03019 | 0.03009 | -0.43 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 1000 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} (skewt) | 0.03392 ± 0.00056 | 0.03199 ± 0.00094 | 0.03203 ± 0.00093 | 0.03029 | +0.0085 | 0.19 |

## 4. Delta method against nested sampling, all buses (variant all)

Delta run 100,000 samples (1224 OPF solves); nested 1000 × 1,000 (8623 OPF solves). σ_I with the total-bias control variate; ratio = σ_I / B (B corrected), se by the delta method; n* = (σ_Q / B)². Per-statistic rows: compare.parquet, delta.parquet; events: events.parquet.

| statistics | count | σ_I/B: 5% / 25% / 50% / 75% / 95% | median se of ratio | |z| > 2 / > 3 (ratio vs 1) | n*: min / 25% / 50% / 75% / max |
|---|---|---|---|---|---|
| E[λ_i] | 117 | 0.942 / 0.965 / 0.966 / 0.969 / 1.173 | 0.011 | 108 / 81 | 14 / 14 / 14 / 14 / 1284 |
| P event | 34 | 0.952 / 1.097 / 1.102 / 1.103 / 1.193 | 0.041 | 34 / 7 | 18 / 49 / 58 / 64 / 264 |

Extremes of σ_I/B (largest and smallest z):

| Q | Q(θ0) | B | σ_I CV | σ_I/B | z | n* |
|---|---|---|---|---|---|---|
| P(λ23>25.7499) | 0.9957 | 0.00405 ± 0.00021 | 0.0064 ± 0.00034 | 1.580 ± 0.118 | +4.9 | 264 |
| E[λ110] | 28.16 | 0.08728 ± 0.0014 | 0.1073 ± 0.0046 | 1.230 ± 0.056 | +4.1 | 47 |
| E[λ111] | 28.16 | 0.08728 ± 0.0014 | 0.1073 ± 0.0046 | 1.230 ± 0.056 | +4.1 | 47 |
| E[λ109] | 28.01 | 0.08987 ± 0.0013 | 0.1083 ± 0.0042 | 1.205 ± 0.050 | +4.1 | 42 |
| E[λ108] | 27.95 | 0.09124 ± 0.0013 | 0.109 ± 0.0041 | 1.195 ± 0.048 | +4.0 | 40 |
| P(λ31>29.0908) | 0.3564 | 0.1134 ± 0.00042 | 0.1079 ± 0.0012 | 0.951 ± 0.011 | -4.5 | 18 |
| E[λ25] | 27.14 | 0.3606 ± 0.0012 | 0.3444 ± 0.0034 | 0.955 ± 0.010 | -4.5 | 15 |
| P(λ20>27.9275) | 0.3566 | 0.1135 ± 0.00042 | 0.108 ± 0.0012 | 0.952 ± 0.011 | -4.5 | 18 |

Share of B² by group over all statistics (median / max):

| group | median | max |
|---|---|---|
| bias | 0.994 | 0.998 (P(λ28>26.6007)) |
| spread | 0.005 | 0.230 (P(λ23>25.7499)) |
| rho | 0.001 | 0.033 (P(λ82>27.2346)) |
| tail | 0.000 | 0.005 (P(λ23>25.7499)) |
| skew | 0.000 | 0.028 (P(λ23>25.7499)) |

Curvature split, bias-only draws (curvature_projected.parquet): for statistics with gap σ_I² − B² > 2 se, the gap against the slope term (β² − 1) Var(ℓ) plus the quadratic term 2c² Var(ℓ)²; 'local added' = variance the three local bus biases explain beyond ℓ, ℓ².

29 of 151 statistics: explained / gap median 0.87 (range 0.34 to 1.39); local added / gap median 0.003.

## 5. Timing (serial, one thread)

Toy (no OPF): 42.9 s. Delta run: 1224 OPF solves (5.6 s), region look-up 2.4 s, sampling 4.3 s, scores and bands (5049 parameters) 675.2 s. Quantile method 'grid' (build 1.8 s).

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20270100 / 20270200 | 0 | 2431 | 8623 | 33.6 s | 21.4 s | 7.7 s | 64.8 s |
| bias | 20270101 / 20270201 | 0 | 0 | 4421 | 17.5 s | 17.2 s | 6.4 s | 43.0 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

