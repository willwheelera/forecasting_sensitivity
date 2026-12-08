# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ1], E[λ2], E[λ3], E[λ4], E[λ5], E[λ6], E[λ7], E[λ8], E[λ9], E[λ10], E[λ11], E[λ12], E[λ13], E[λ14], E[λ15], E[λ16], E[λ17], E[λ18], E[λ19], E[λ20], E[λ21], E[λ22], E[λ23], E[λ24], E[λ25], E[λ26], E[λ27], E[λ28], E[λ29], E[λ30], E[λ31], E[λ32], E[λ33], E[λ34], E[λ35], E[λ36], E[λ37], E[λ38], E[λ39], E[λ40], E[λ41], E[λ42], E[λ43], E[λ44], E[λ45], E[λ46], E[λ47], E[λ48], E[λ49], E[λ50], E[λ51], E[λ52], E[λ53], E[λ54], E[λ55], E[λ56], E[λ57], E[λ58], E[λ59], E[λ60], E[λ61], E[λ62], E[λ63], E[λ64], E[λ65], E[λ66], E[λ67], E[λ68], E[λ70], E[λ71], E[λ72], E[λ73], E[λ74], E[λ75], E[λ76], E[λ77], E[λ78], E[λ79], E[λ80], E[λ81], E[λ82], E[λ83], E[λ84], E[λ85], E[λ86], E[λ87], E[λ88], E[λ89], E[λ90], E[λ91], E[λ92], E[λ93], E[λ94], E[λ95], E[λ96], E[λ97], E[λ98], E[λ99], E[λ100], E[λ101], E[λ102], E[λ103], E[λ104], E[λ105], E[λ106], E[λ107], E[λ108], E[λ109], E[λ110], E[λ111], E[λ112], E[λ113], E[λ114], E[λ115], E[λ116], E[λ117], E[λ118], P(λ49>35), P(λ75>26.6), P(λ106>28.13), P(λ89>27.25), P(λ103>28), P(λ1>30.5486), P(λ20>27.9278), P(λ21>26.6111), P(λ22>25.7476), P(λ23>30.8168), P(λ25>26.5794), P(λ28>26.6007), P(λ38>30.9357), P(λ45>34.8131), P(λ53>31.8685), P(λ80>27.667), P(λ82>27.2429), P(λ92>28.2945), P(λ93>27.937), P(λ94>27.5385), P(λ96>27.5248), P(λ101>28), P(λ104>26.6977). Bias model: tracked (Cov(b) = Δ_b² C), Δ_b = 0.2988 (nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet, se 0.0209). Seeds (np.random.default_rng): delta run 20268000; toy 20268010 (samples), 20268011 (closed-form θ draws), 20268012 / 20268013 (toy nested θ / x), 20268014 (toy control-variate bootstrap); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20268300+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 1000 θ draws × R = 1,000 samples per variant.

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

## 2b. Implied uncertainty of the total-load log sd

δ log sd_T from the spread and ρ changes, linearised (exact under Σ_θ) and from θ draws (sd of log sd_T(θ) − log sd_T(θ0), no positive-definiteness rejection; fraction PD shown). No spread–ρ cross term. NYCA reference: own Δ_s and its linearised parts (spread, ρ, cross) are in results/nyiso_spread_tracking/summary.md.

| ρ transfer | part | linearised | from draws | share of Δ² (linearised) | fraction PD |
|---|---|---|---|---|---|
| scaled | spread | 0.0545 | 0.05471 ± 0.00087 | 0.68 | 1.00 |
| scaled | rho | 0.0378 | 0.03817 ± 0.0006 | 0.32 | 1.00 |
| scaled | spread+rho | 0.0664 | 0.06525 ± 0.001 | 1.00 | 1.00 |
| same | spread | 0.0545 | 0.05471 ± 0.00087 | 0.01 | 1.00 |
| same | rho | 0.5540 | - | 0.99 | 0.00 |
| same | spread+rho | 0.5567 | - | 1.00 | 0.00 |

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Same base model; f = 1{w·x > c} has closed-form Q(θ) and gradient (`toy_exact`, checked by finite differences in tests/test_case118_nested.py). LR on n = 100,000 samples at θ0. For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | bias | 0.0401 | 0.02578 | 0.02553 | 0.02546 | -0.81 |
| 1{x49 > 1.75 sd49} | spread | 0.0401 | 0.02707 | 0.02697 | 0.02692 | -0.32 |
| 1{x49 > 1.75 sd49} | rho | 0.0401 | 0 | 0.000274 | 6.71e-05 | +0.49 |
| 1{x49 > 1.75 sd49} | all | 0.0401 | 0.03738 | 0.03714 | 0.03706 | -0.55 |
| 1{Σx > 1.75 sd_T} | bias | 0.0401 | 0.02578 | 0.02514 | 0.02507 | -1.86 |
| 1{Σx > 1.75 sd_T} | spread | 0.0401 | 0.00823 | 0.00777 | 0.00759 | -1.51 |
| 1{Σx > 1.75 sd_T} | rho | 0.0401 | 0.00571 | 0.00559 | 0.00559 | -1.28 |
| 1{Σx > 1.75 sd_T} | all | 0.0401 | 0.02766 | 0.0269 | 0.02678 | -2.06 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 1000 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | 0.03979 ± 0.00062 | 0.04044 ± 0.0014 | 0.04052 ± 0.0014 | 0.03738 | +0.0108 | 0.20 |
| 1{Σx > 1.75 sd_T} | 0.03148 ± 0.00051 | 0.02933 ± 0.00096 | 0.0305 ± 0.00077 | 0.02766 | +0.0092 | 0.87 |

## 4. Delta method against nested sampling, all buses (variant all)

Delta run 100,000 samples (449 OPF solves); nested 1000 × 1,000 (2903 OPF solves). σ_I with the total-bias control variate; ratio = σ_I / B (B corrected), se by the delta method; n* = (σ_Q / B)². Per-statistic rows: compare.parquet, delta.parquet; events: events.parquet.

| statistics | count | σ_I/B: 5% / 25% / 50% / 75% / 95% | median se of ratio | |z| > 2 / > 3 (ratio vs 1) | n*: min / 25% / 50% / 75% / max |
|---|---|---|---|---|---|
| E[λ_i] | 117 | 0.957 / 0.975 / 0.977 / 0.980 / 1.100 | 0.011 | 92 / 5 | 14 / 14 / 14 / 15 / 48 |
| P event | 23 | 0.964 / 1.065 / 1.132 / 1.135 / 1.253 | 0.037 | 21 / 18 | 18 / 43 / 45 / 59 / 225 |

Extremes of σ_I/B (largest and smallest z):

| Q | Q(θ0) | B | σ_I CV | σ_I/B | z | n* |
|---|---|---|---|---|---|---|
| P(λ92>28.2945) | 0.01342 | 0.01006 ± 0.00029 | 0.01261 ± 0.0005 | 1.253 ± 0.061 | +4.1 | 131 |
| P(λ93>27.937) | 0.01364 | 0.01005 ± 0.00029 | 0.01258 ± 0.0005 | 1.252 ± 0.062 | +4.1 | 133 |
| P(λ101>28) | 0.01335 | 0.01006 ± 0.00029 | 0.01255 ± 0.0005 | 1.248 ± 0.061 | +4.1 | 130 |
| P(λ38>30.9357) | 0.04835 | 0.03226 ± 0.00046 | 0.03664 ± 0.0011 | 1.136 ± 0.037 | +3.7 | 44 |
| P(λ22>25.7476) | 0.9956 | 0.00441 ± 0.00023 | 0.00688 ± 0.00056 | 1.560 ± 0.152 | +3.7 | 225 |
| E[λ25] | 27.14 | 0.3555 ± 0.001 | 0.3426 ± 0.0034 | 0.964 ± 0.010 | -3.6 | 15 |
| P(λ25>26.5794) | 0.358 | 0.1121 ± 0.00035 | 0.1079 ± 0.0012 | 0.963 ± 0.011 | -3.3 | 18 |
| P(λ20>27.9278) | 0.3577 | 0.1121 ± 0.00035 | 0.1079 ± 0.0012 | 0.963 ± 0.011 | -3.3 | 18 |

Share of B² by group over all statistics (median / max):

| group | median | max |
|---|---|---|
| bias | 0.996 | 1.000 (P(λ28>26.6007)) |
| spread | 0.003 | 0.239 (P(λ22>25.7476)) |
| rho | 0.001 | 0.034 (P(λ82>27.2429)) |

Curvature split, bias-only draws (curvature_projected.parquet): for statistics with gap σ_I² − B² > 2 se, the gap against the slope term (β² − 1) Var(ℓ) plus the quadratic term 2c² Var(ℓ)²; 'local added' = variance the three local bus biases explain beyond ℓ, ℓ².

28 of 140 statistics: explained / gap median 0.86 (range 0.42 to 0.97); local added / gap median 0.005.

## 5. Timing (serial, one thread)

Toy (no OPF): 56.7 s. Delta run: 449 OPF solves (2.0 s), region look-up 1.8 s, sampling 0.1 s, scores and bands (5049 parameters) 751.6 s.

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20268100 / 20268200 | 0 | 0 | 2903 | 13.6 s | 20.8 s | 1.5 s | 38.1 s |
| bias | 20268101 / 20268201 | 0 | 0 | 1458 | 7.1 s | 18.0 s | 1.5 s | 28.7 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

