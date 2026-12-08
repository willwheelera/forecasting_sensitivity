# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35), E[λ10], P(λ10>30), E[λ75], P(λ75>26.6), E[λ106], P(λ106>28.13), E[λ112], P(λ112>28.45), E[λ89], P(λ89>27.25), E[λ103], P(λ103>28). Bias model: tracked (Cov(b) = Δ_b² C), Δ_b = 0.2988 (nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet, se 0.0209). Seeds (np.random.default_rng): delta run 20268000; toy 20268010 (samples), 20268011 (closed-form θ draws), 20268012 / 20268013 (toy nested θ / x), 20268014 (toy control-variate bootstrap); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20268300+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 1000 θ draws × R = 1,000 samples per variant.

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

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 449 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 1000 × 1,000 = 1,000,000 samples, 2903 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 29.03 ± 0.011 | 3.384 | 0.8976 | 0.8967 ± 0.0032 | 0.8948 ± 0.02 | 0.8761 ± 0.0094 | +0.1 / +2.1 | 14 | 14 | 15 |
| P(λ49>35) | 0.04836 ± 0.00068 | 0.2145 | 0.03239 | 0.03227 ± 0.00046 | 0.03726 ± 0.0013 | 0.03664 ± 0.0011 | -3.4 / -3.6 | 44 | 33 | 34 |
| E[λ10] | 27.38 ± 0.0052 | 1.659 | 0.4381 | 0.4376 ± 0.0015 | 0.4354 ± 0.0095 | 0.4263 ± 0.0045 | +0.2 / +2.4 | 14 | 15 | 15 |
| P(λ10>30) | 0.04836 ± 0.00068 | 0.2145 | 0.03239 | 0.03227 ± 0.00046 | 0.03726 ± 0.0013 | 0.03664 ± 0.0011 | -3.4 / -3.6 | 44 | 33 | 34 |
| E[λ75] | 26.06 ± 0.001 | 0.3158 | 0.08399 | 0.0839 ± 0.00033 | 0.08391 ± 0.0019 | 0.08217 ± 0.00092 | -0.0 / +1.8 | 14 | 14 | 15 |
| P(λ75>26.6) | 0.04832 ± 0.00068 | 0.2144 | 0.03236 | 0.03224 ± 0.00046 | 0.03719 ± 0.0013 | 0.03657 ± 0.0011 | -3.4 / -3.6 | 44 | 33 | 34 |
| E[λ106] | 27.58 ± 0.0017 | 0.5244 | 0.1058 | 0.1056 ± 0.00094 | 0.1149 ± 0.0033 | 0.1129 ± 0.0025 | -2.6 / -2.7 | 25 | 21 | 22 |
| P(λ106>28.13) | 0.04794 ± 0.00068 | 0.2136 | 0.03209 | 0.03197 ± 0.00046 | 0.03665 ± 0.0013 | 0.03603 ± 0.001 | -3.2 / -3.4 | 45 | 34 | 35 |
| E[λ112] | 28.16 ± 0.0018 | 0.5609 | 0.08977 | 0.08947 ± 0.0014 | 0.1027 ± 0.004 | 0.1017 ± 0.0038 | -3.0 / -2.9 | 39 | 30 | 30 |
| P(λ112>28.45) | 0.04794 ± 0.00068 | 0.2136 | 0.03209 | 0.03197 ± 0.00046 | 0.03665 ± 0.0013 | 0.03603 ± 0.001 | -3.2 / -3.4 | 45 | 34 | 35 |
| E[λ89] | 25.62 ± 0.0031 | 0.9915 | 0.2355 | 0.2352 ± 0.00083 | 0.2261 ± 0.005 | 0.2244 ± 0.0047 | +1.8 / +2.3 | 18 | 19 | 20 |
| P(λ89>27.25) | 0.03522 ± 0.00058 | 0.1843 | 0.02416 | 0.02405 ± 0.00041 | 0.02765 ± 0.001 | 0.02721 ± 0.00088 | -3.0 / -3.1 | 59 | 44 | 46 |
| E[λ103] | 28.52 ± 0.002 | 0.624 | 0.09085 | 0.09049 ± 0.0016 | 0.1053 ± 0.0046 | 0.1049 ± 0.0045 | -2.9 / -2.9 | 48 | 35 | 35 |
| P(λ103>28) | 0.9504 ± 0.00069 | 0.2171 | 0.03372 | 0.0336 ± 0.00048 | 0.03613 ± 0.0014 | 0.03602 ± 0.0013 | -1.7 / -1.7 | 42 | 36 | 36 |

Total bias over the 1000 'all' draws: sample sd 40.3 MW against exact 39.4 MW; corr(Q̄_b, t_b): E[λ49] 0.94, P(λ49>35) 0.84, E[λ10] 0.94, P(λ10>30) 0.84, E[λ75] 0.94, P(λ75>26.6) 0.84, E[λ106] 0.84, P(λ106>28.13) 0.84, E[λ112] 0.62, P(λ112>28.45) 0.84, E[λ89] 0.57, P(λ89>27.25) 0.81, E[λ103] 0.41, P(λ103>28) 0.37.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8976 | 0.8967 ± 0.0032 | 0.00 | 0.8948 ± 0.02 | 0.8761 ± 0.0094 | +0.1 |
| E[λ49] | bias | 0.8952 | 0.8946 ± 0.0032 | 0.00 | 0.8804 ± 0.019 | 0.8778 ± 0.0094 | +0.7 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.4859 | 0.4799 ± 0.021 | 0.02 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.05688 | 0.04978 ± 0.0056 | 0.23 | - | - | - |
| P(λ49>35) | all | 0.03239 | 0.03227 ± 0.00046 | 0.01 | 0.03726 ± 0.0013 | 0.03664 ± 0.0011 | -3.4 |
| P(λ49>35) | bias | 0.03014 | 0.03007 ± 0.00041 | 0.00 | 0.03398 ± 0.0013 | 0.03389 ± 0.001 | -2.8 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.08045 | 0.08029 ± 0.002 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.01 | 0.00984 ± 0.00037 | 0.03 | - | - | - |
| E[λ10] | all | 0.4381 | 0.4376 ± 0.0015 | 0.00 | 0.4354 ± 0.0095 | 0.4263 ± 0.0045 | +0.2 |
| E[λ10] | bias | 0.4371 | 0.4369 ± 0.0015 | 0.00 | 0.4288 ± 0.0093 | 0.4275 ± 0.0045 | +0.9 |
| E[λ10] | rho, other bus-pair transfer (same; delta only) | 0.214 | 0.2108 ± 0.0098 | 0.03 | - | - | - |
| E[λ10] | spread, Cov(s) = Δ_s² C (comparison) | 0.02515 | 0.02124 ± 0.0028 | 0.29 | - | - | - |
| P(λ10>30) | all | 0.03239 | 0.03227 ± 0.00046 | 0.01 | 0.03726 ± 0.0013 | 0.03664 ± 0.0011 | -3.4 |
| P(λ10>30) | bias | 0.03014 | 0.03007 ± 0.00041 | 0.00 | 0.03398 ± 0.0013 | 0.03389 ± 0.001 | -2.8 |
| P(λ10>30) | rho, other bus-pair transfer (same; delta only) | 0.08045 | 0.08029 ± 0.002 | 0.00 | - | - | - |
| P(λ10>30) | spread, Cov(s) = Δ_s² C (comparison) | 0.01 | 0.00984 ± 0.00037 | 0.03 | - | - | - |
| E[λ75] | all | 0.08399 | 0.0839 ± 0.00033 | 0.00 | 0.08391 ± 0.0019 | 0.08217 ± 0.00092 | -0.0 |
| E[λ75] | bias | 0.08369 | 0.08364 ± 0.00032 | 0.00 | 0.08253 ± 0.0018 | 0.08229 ± 0.00091 | +0.6 |
| E[λ75] | rho, other bus-pair transfer (same; delta only) | 0.05229 | 0.05181 ± 0.002 | 0.02 | - | - | - |
| E[λ75] | spread, Cov(s) = Δ_s² C (comparison) | 0.00604 | 0.00546 ± 0.00052 | 0.18 | - | - | - |
| P(λ75>26.6) | all | 0.03236 | 0.03224 ± 0.00046 | 0.01 | 0.03719 ± 0.0013 | 0.03657 ± 0.0011 | -3.4 |
| P(λ75>26.6) | bias | 0.03012 | 0.03005 ± 0.00041 | 0.00 | 0.03392 ± 0.0013 | 0.03383 ± 0.001 | -2.8 |
| P(λ75>26.6) | rho, other bus-pair transfer (same; delta only) | 0.08045 | 0.08029 ± 0.002 | 0.00 | - | - | - |
| P(λ75>26.6) | spread, Cov(s) = Δ_s² C (comparison) | 0.00999 | 0.00982 ± 0.00037 | 0.03 | - | - | - |
| E[λ106] | all | 0.1058 | 0.1056 ± 0.00094 | 0.00 | 0.1149 ± 0.0033 | 0.1129 ± 0.0025 | -2.6 |
| E[λ106] | bias | 0.1037 | 0.1036 ± 0.00082 | 0.00 | 0.1095 ± 0.0028 | 0.1092 ± 0.0021 | -2.0 |
| E[λ106] | rho, other bus-pair transfer (same; delta only) | 0.02909 | 0.02615 ± 0.0045 | 0.19 | - | - | - |
| E[λ106] | spread, Cov(s) = Δ_s² C (comparison) | 0.02047 | 0.01998 ± 0.00083 | 0.05 | - | - | - |
| P(λ106>28.13) | all | 0.03209 | 0.03197 ± 0.00046 | 0.01 | 0.03665 ± 0.0013 | 0.03603 ± 0.001 | -3.2 |
| P(λ106>28.13) | bias | 0.02989 | 0.02982 ± 0.00041 | 0.00 | 0.03358 ± 0.0013 | 0.03349 ± 0.001 | -2.7 |
| P(λ106>28.13) | rho, other bus-pair transfer (same; delta only) | 0.08055 | 0.08039 ± 0.002 | 0.00 | - | - | - |
| P(λ106>28.13) | spread, Cov(s) = Δ_s² C (comparison) | 0.00987 | 0.0097 ± 0.00037 | 0.03 | - | - | - |
| E[λ112] | all | 0.08977 | 0.08947 ± 0.0014 | 0.01 | 0.1027 ± 0.004 | 0.1017 ± 0.0038 | -3.0 |
| E[λ112] | bias | 0.08394 | 0.08377 ± 0.0012 | 0.00 | 0.0945 ± 0.0032 | 0.09435 ± 0.003 | -3.0 |
| E[λ112] | rho, other bus-pair transfer (same; delta only) | 0.07195 | 0.07063 ± 0.0053 | 0.04 | - | - | - |
| E[λ112] | spread, Cov(s) = Δ_s² C (comparison) | 0.02972 | 0.02933 ± 0.00093 | 0.03 | - | - | - |
| P(λ112>28.45) | all | 0.03209 | 0.03197 ± 0.00046 | 0.01 | 0.03665 ± 0.0013 | 0.03603 ± 0.001 | -3.2 |
| P(λ112>28.45) | bias | 0.02989 | 0.02982 ± 0.00041 | 0.00 | 0.03358 ± 0.0013 | 0.03349 ± 0.001 | -2.7 |
| P(λ112>28.45) | rho, other bus-pair transfer (same; delta only) | 0.08055 | 0.08039 ± 0.002 | 0.00 | - | - | - |
| P(λ112>28.45) | spread, Cov(s) = Δ_s² C (comparison) | 0.00987 | 0.0097 ± 0.00037 | 0.03 | - | - | - |
| E[λ89] | all | 0.2355 | 0.2352 ± 0.00083 | 0.00 | 0.2261 ± 0.005 | 0.2244 ± 0.0047 | +1.8 |
| E[λ89] | bias | 0.2351 | 0.2349 ± 0.00083 | 0.00 | 0.2275 ± 0.0048 | 0.2273 ± 0.0045 | +1.5 |
| E[λ89] | rho, other bus-pair transfer (same; delta only) | 0.08541 | 0.08251 ± 0.0055 | 0.07 | - | - | - |
| E[λ89] | spread, Cov(s) = Δ_s² C (comparison) | 0.01218 | 0.00917 ± 0.00096 | 0.43 | - | - | - |
| P(λ89>27.25) | all | 0.02416 | 0.02405 ± 0.00041 | 0.01 | 0.02765 ± 0.001 | 0.02721 ± 0.00088 | -3.0 |
| P(λ89>27.25) | bias | 0.02254 | 0.02247 ± 0.00037 | 0.01 | 0.02583 ± 0.0011 | 0.02576 ± 0.00092 | -2.7 |
| P(λ89>27.25) | rho, other bus-pair transfer (same; delta only) | 0.06157 | 0.06141 ± 0.0018 | 0.01 | - | - | - |
| P(λ89>27.25) | spread, Cov(s) = Δ_s² C (comparison) | 0.00691 | 0.00673 ± 0.00032 | 0.05 | - | - | - |
| E[λ103] | all | 0.09085 | 0.09049 ± 0.0016 | 0.01 | 0.1053 ± 0.0046 | 0.1049 ± 0.0045 | -2.9 |
| E[λ103] | bias | 0.08219 | 0.08197 ± 0.0014 | 0.01 | 0.09516 ± 0.0036 | 0.09509 ± 0.0035 | -3.3 |
| E[λ103] | rho, other bus-pair transfer (same; delta only) | 0.09997 | 0.09882 ± 0.0057 | 0.02 | - | - | - |
| E[λ103] | spread, Cov(s) = Δ_s² C (comparison) | 0.03573 | 0.03533 ± 0.001 | 0.02 | - | - | - |
| P(λ103>28) | all | 0.03372 | 0.0336 ± 0.00048 | 0.01 | 0.03613 ± 0.0014 | 0.03602 ± 0.0013 | -1.7 |
| P(λ103>28) | bias | 0.03065 | 0.03058 ± 0.00041 | 0.00 | 0.03431 ± 0.0012 | 0.03429 ± 0.0011 | -2.9 |
| P(λ103>28) | rho, other bus-pair transfer (same; delta only) | 0.02898 | 0.02854 ± 0.0015 | 0.03 | - | - | - |
| P(λ103>28) | spread, Cov(s) = Δ_s² C (comparison) | 0.01317 | 0.01305 ± 0.00029 | 0.02 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.299 (covariance kept: Cov(b) = Δ_b² C, only the scale Δ_b changes), and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.299 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4372 ± 0.0015 | 0.8946 ± 0.0032 | 0.5989 ± 0.0021 | 0.06 | 0.06 |
| P(λ49>35) | 0.01469 ± 0.0002 | 0.03007 ± 0.00041 | 0.02013 ± 0.00028 | 0.34 | 0.33 |
| E[λ10] | 0.2135 ± 0.00072 | 0.4369 ± 0.0015 | 0.2924 ± 0.00098 | 0.05 | 0.05 |
| P(λ10>30) | 0.01469 ± 0.0002 | 0.03007 ± 0.00041 | 0.02013 ± 0.00028 | 0.34 | 0.33 |
| E[λ75] | 0.04087 ± 0.00015 | 0.08364 ± 0.00032 | 0.05599 ± 0.00021 | 0.07 | 0.07 |
| P(λ75>26.6) | 0.01468 ± 0.0002 | 0.03005 ± 0.00041 | 0.02011 ± 0.00028 | 0.34 | 0.33 |
| E[λ106] | 0.05061 ± 0.0004 | 0.1036 ± 0.00082 | 0.06933 ± 0.00055 | 0.20 | 0.19 |
| P(λ106>28.13) | 0.01457 ± 0.0002 | 0.02982 ± 0.00041 | 0.01996 ± 0.00027 | 0.34 | 0.33 |
| E[λ112] | 0.04093 ± 0.00057 | 0.08377 ± 0.0012 | 0.05607 ± 0.00078 | 0.37 | 0.35 |
| P(λ112>28.45) | 0.01457 ± 0.0002 | 0.02982 ± 0.00041 | 0.01996 ± 0.00027 | 0.34 | 0.33 |
| E[λ89] | 0.1148 ± 0.0004 | 0.2349 ± 0.00083 | 0.1572 ± 0.00055 | 0.04 | 0.04 |
| P(λ89>27.25) | 0.01098 ± 0.00018 | 0.02247 ± 0.00037 | 0.01504 ± 0.00025 | 0.33 | 0.30 |
| E[λ103] | 0.04005 ± 0.00066 | 0.08197 ± 0.0014 | 0.05487 ± 0.00091 | 0.46 | 0.43 |
| P(λ103>28) | 0.01494 ± 0.0002 | 0.03058 ± 0.00041 | 0.02047 ± 0.00028 | 0.45 | 0.43 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.09316 ± 0.03 | 0.8119 | 0.01127 |
| P(λ49>35) | all | 0.01161 ± 0.0014 | 0.00144 | 5.5e-05 |
| E[λ10] | all | 0.04245 ± 0.015 | 0.1923 | 0.00269 |
| P(λ10>30) | all | 0.01161 ± 0.0014 | 0.00144 | 5.5e-05 |
| E[λ75] | all | 0.00969 ± 0.0029 | 0.00714 | 9.89e-05 |
| P(λ75>26.6) | all | 0.01151 ± 0.0014 | 0.00144 | 5.49e-05 |
| E[λ106] | all | -0.01466 ± 0.004 | 0.01362 | 0.000427 |
| P(λ106>28.13) | all | 0.01116 ± 0.0014 | 0.0014 | 5.43e-05 |
| E[λ112] | all | -0.02596 ± 0.0038 | 0.01104 | 0.000492 |
| P(λ112>28.45) | all | 0.01116 ± 0.0014 | 0.0014 | 5.43e-05 |
| E[λ89] | all | 0.00761 ± 0.0079 | 0.05209 | 0.00096 |
| P(λ89>27.25) | all | 0.0081 ± 0.0011 | 0.000805 | 4.07e-05 |
| E[λ103] | all | -0.03299 ± 0.0039 | 0.01168 | 0.000586 |
| P(λ103>28) | all | -0.0101 ± 0.0014 | 0.00136 | 5.48e-05 |
| E[λ49] | bias | 0.08806 ± 0.03 | 0.7862 | 0.01111 |
| P(λ49>35) | bias | 0.00786 ± 0.0013 | 0.00121 | 5.19e-05 |
| E[λ10] | bias | 0.04122 ± 0.015 | 0.1865 | 0.00266 |
| P(λ10>30) | bias | 0.00786 ± 0.0013 | 0.00121 | 5.19e-05 |
| E[λ75] | bias | 0.0088 ± 0.0028 | 0.00691 | 9.73e-05 |
| P(λ75>26.6) | bias | 0.00781 ± 0.0013 | 0.0012 | 5.18e-05 |
| E[λ106] | bias | -0.00684 ± 0.0039 | 0.01233 | 0.000347 |
| P(λ106>28.13) | bias | 0.00756 ± 0.0013 | 0.00118 | 5.13e-05 |
| E[λ112] | bias | -0.01604 ± 0.0035 | 0.00933 | 0.000404 |
| P(λ112>28.45) | bias | 0.00756 ± 0.0013 | 0.00118 | 5.13e-05 |
| E[λ89] | bias | 0.01365 ± 0.0079 | 0.05273 | 0.000953 |
| P(λ89>27.25) | bias | 0.00576 ± 0.001 | 0.000706 | 3.86e-05 |
| E[λ103] | bias | -0.02176 ± 0.0037 | 0.00955 | 0.000491 |
| P(λ103>28) | bias | -0.00743 ± 0.0013 | 0.00123 | 5.26e-05 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.0211 ± 0.00023 | 0.02122 ± 0.00023 | 0.02166 | 2.5e-05 ± 4e-06 | 0.00337 (0.004) | 0.00301 ± 0.00096 | -0.03644 ± 0.017 | 0.09316 ± 0.03 | 0.03877 ± 0.0062 |
| P(λ49>35) | all | 0.000788 ± 1.6e-05 | 0.00081 ± 1.4e-05 | 0.000727 | 4.35e-06 ± 2.5e-07 | 0.000102 (0.070) | 9.06e-05 ± 1e-05 | 0.000301 ± 8.3e-05 | 0.01161 ± 0.0014 | 0.00673 ± 0.00039 |
| E[λ10] | all | 0.01028 ± 0.00011 | 0.01033 ± 0.00011 | 0.01058 | 1.09e-05 ± 1.9e-06 | 0.000643 (0.003) | 0.000574 ± 0.0002 | -0.00977 ± 0.004 | 0.04245 ± 0.015 | 0.01694 ± 0.003 |
| P(λ10>30) | all | 0.000788 ± 1.6e-05 | 0.00081 ± 1.4e-05 | 0.000727 | 4.35e-06 ± 2.5e-07 | 0.000102 (0.070) | 9.06e-05 ± 1e-05 | 0.000301 ± 8.3e-05 | 0.01161 ± 0.0014 | 0.00673 ± 0.00039 |
| E[λ75] | all | 0.00198 ± 2.2e-05 | 0.00199 ± 2.2e-05 | 0.00203 | 2.73e-06 ± 3.8e-07 | 4.02e-05 (0.006) | 3.58e-05 ± 9.9e-06 | -0.000287 ± 0.00016 | 0.00969 ± 0.0029 | 0.00423 ± 0.00058 |
| P(λ75>26.6) | all | 0.000787 ± 1.6e-05 | 0.000808 ± 1.4e-05 | 0.000727 | 4.34e-06 ± 2.5e-07 | 0.000101 (0.070) | 9.04e-05 ± 1e-05 | 0.000297 ± 8.3e-05 | 0.01151 ± 0.0014 | 0.00672 ± 0.00039 |
| E[λ106] | all | 0.00244 ± 5e-05 | 0.00244 ± 5e-05 | 0.00238 | -4.96e-07 ± 8.6e-07 | 1.33e-06 (0.000) | 1.18e-06 ± 4.1e-06 | 0.0016 ± 0.00059 | -0.01466 ± 0.004 | -0.000769 ± 0.0013 |
| P(λ106>28.13) | all | 0.000778 ± 1.6e-05 | 0.0008 ± 1.4e-05 | 0.000723 | 4.3e-06 ± 2.4e-07 | 9.95e-05 (0.071) | 8.87e-05 ± 1e-05 | 0.000276 ± 8.1e-05 | 0.01116 ± 0.0014 | 0.00666 ± 0.00037 |
| E[λ112] | all | 0.00162 ± 6.5e-05 | 0.00161 ± 6.5e-05 | 0.00154 | -2.48e-06 ± 1.1e-06 | 3.32e-05 (0.003) | 2.96e-05 ± 2.7e-05 | 0.00234 ± 0.0008 | -0.02596 ± 0.0038 | -0.00384 ± 0.0017 |
| P(λ112>28.45) | all | 0.000778 ± 1.6e-05 | 0.0008 ± 1.4e-05 | 0.000723 | 4.3e-06 ± 2.4e-07 | 9.95e-05 (0.071) | 8.87e-05 ± 1e-05 | 0.000276 ± 8.1e-05 | 0.01116 ± 0.0014 | 0.00666 ± 0.00037 |
| E[λ89] | all | 0.00323 ± 0.00015 | 0.00325 ± 0.00015 | 0.00358 | 4.3e-06 ± 2.6e-06 | 9.94e-05 (0.002) | 8.87e-05 ± 0.00011 | -0.00494 ± 0.0021 | 0.00761 ± 0.0079 | 0.00666 ± 0.004 |
| P(λ89>27.25) | all | 0.000571 ± 1.3e-05 | 0.000587 ± 1.2e-05 | 0.00054 | 3.24e-06 ± 2e-07 | 5.66e-05 (0.070) | 5.05e-05 ± 6.3e-06 | 0.000162 ± 5.2e-05 | 0.0081 ± 0.0011 | 0.00502 ± 0.00031 |
| E[λ103] | all | 0.00111 ± 7.7e-05 | 0.00109 ± 7.7e-05 | 0.00103 | -3.72e-06 ± 1.3e-06 | 7.43e-05 (0.006) | 6.63e-05 ± 4.8e-05 | 0.00282 ± 0.00098 | -0.03299 ± 0.0039 | -0.00576 ± 0.0021 |
| P(λ103>28) | all | 0.000335 ± 2.7e-05 | 0.00033 ± 2.7e-05 | 0.000338 | -9.63e-07 ± 4.7e-07 | 5e-06 (0.004) | 4.45e-06 ± 4.3e-06 | 0.000168 ± 0.0001 | -0.0101 ± 0.0014 | -0.00149 ± 0.00072 |
| E[λ49] | bias | 0.02113 ± 0.00024 | 0.02116 ± 0.00024 | 0.02166 | 2.28e-05 ± 4.3e-06 | 0.00242 (0.003) | 0.0025 ± 0.00095 | -0.0298 ± 0.017 | 0.08806 ± 0.03 | 0.03533 ± 0.0067 |
| P(λ49>35) | bias | 0.000778 ± 1.3e-05 | 0.000784 ± 1.1e-05 | 0.000727 | 4.4e-06 ± 1.9e-07 | 9.01e-05 (0.075) | 9.28e-05 ± 8.1e-06 | 0.000245 ± 7.2e-05 | 0.00786 ± 0.0013 | 0.00681 ± 0.0003 |
| E[λ10] | bias | 0.01029 ± 0.00012 | 0.01031 ± 0.00012 | 0.01058 | 9.8e-06 ± 2.1e-06 | 0.000447 (0.002) | 0.000461 ± 0.0002 | -0.00807 ± 0.004 | 0.04122 ± 0.015 | 0.01518 ± 0.0033 |
| P(λ10>30) | bias | 0.000778 ± 1.3e-05 | 0.000784 ± 1.1e-05 | 0.000727 | 4.4e-06 ± 1.9e-07 | 9.01e-05 (0.075) | 9.28e-05 ± 8.1e-06 | 0.000245 ± 7.2e-05 | 0.00786 ± 0.0013 | 0.00681 ± 0.0003 |
| E[λ75] | bias | 0.00198 ± 2.3e-05 | 0.00198 ± 2.2e-05 | 0.00203 | 2.52e-06 ± 4.1e-07 | 2.96e-05 (0.004) | 3.05e-05 ± 9.8e-06 | -0.000224 ± 0.00016 | 0.0088 ± 0.0028 | 0.00391 ± 0.00063 |
| P(λ75>26.6) | bias | 0.000777 ± 1.3e-05 | 0.000782 ± 1.1e-05 | 0.000727 | 4.39e-06 ± 1.9e-07 | 8.98e-05 (0.075) | 9.25e-05 ± 8.1e-06 | 0.000241 ± 7.2e-05 | 0.00781 ± 0.0013 | 0.0068 ± 0.0003 |
| E[λ106] | bias | 0.00244 ± 4.4e-05 | 0.00244 ± 4.4e-05 | 0.00238 | 3.92e-08 ± 8.1e-07 | 7.16e-09 (0.000) | 7.37e-09 ± 3e-07 | 0.0012 ± 0.00048 | -0.00684 ± 0.0039 | 6.07e-05 ± 0.0013 |
| P(λ106>28.13) | bias | 0.000771 ± 1.3e-05 | 0.000776 ± 1e-05 | 0.000723 | 4.39e-06 ± 1.9e-07 | 8.97e-05 (0.076) | 9.24e-05 ± 7.9e-06 | 0.000233 ± 7.1e-05 | 0.00756 ± 0.0013 | 0.0068 ± 0.00029 |
| E[λ112] | bias | 0.00165 ± 5.7e-05 | 0.00165 ± 5.7e-05 | 0.00154 | -1.43e-06 ± 1e-06 | 9.48e-06 (0.001) | 9.76e-06 ± 1.4e-05 | 0.00189 ± 0.00059 | -0.01604 ± 0.0035 | -0.00221 ± 0.0016 |
| P(λ112>28.45) | bias | 0.000771 ± 1.3e-05 | 0.000776 ± 1e-05 | 0.000723 | 4.39e-06 ± 1.9e-07 | 8.97e-05 (0.076) | 9.24e-05 ± 7.9e-06 | 0.000233 ± 7.1e-05 | 0.00756 ± 0.0013 | 0.0068 ± 0.00029 |
| E[λ89] | bias | 0.00334 ± 0.00015 | 0.00335 ± 0.00015 | 0.00358 | 6.2e-06 ± 2.8e-06 | 0.000179 (0.003) | 0.000184 ± 0.00016 | -0.00351 ± 0.0021 | 0.01365 ± 0.0079 | 0.0096 ± 0.0043 |
| P(λ89>27.25) | bias | 0.000578 ± 1.1e-05 | 0.000582 ± 9.1e-06 | 0.00054 | 3.5e-06 ± 1.7e-07 | 5.7e-05 (0.081) | 5.87e-05 ± 5.6e-06 | 0.000159 ± 5e-05 | 0.00576 ± 0.001 | 0.00542 ± 0.00026 |
| E[λ103] | bias | 0.00115 ± 6.9e-05 | 0.00115 ± 6.9e-05 | 0.00103 | -2.34e-06 ± 1.3e-06 | 2.54e-05 (0.003) | 2.62e-05 ± 2.8e-05 | 0.00232 ± 0.0007 | -0.02176 ± 0.0037 | -0.00362 ± 0.002 |
| P(λ103>28) | bias | 0.000367 ± 2.6e-05 | 0.000366 ± 2.6e-05 | 0.000338 | -5.09e-07 ± 4.7e-07 | 1.21e-06 (0.001) | 1.25e-06 ± 2.3e-06 | 0.000241 ± 8.3e-05 | -0.00743 ± 0.0013 | -0.000789 ± 0.00073 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | -0.03944 ± 0.017 | -0.02905 ± 0.015 | 0.05439 ± 0.031 |
| P(λ49>35) | all | 0.00021 ± 8.4e-05 | 0.000196 ± 3.6e-05 | 0.00488 ± 0.0014 |
| E[λ10] | all | -0.01034 ± 0.004 | -0.00798 ± 0.0036 | 0.02551 ± 0.015 |
| P(λ10>30) | all | 0.00021 ± 8.4e-05 | 0.000196 ± 3.6e-05 | 0.00488 ± 0.0014 |
| E[λ75] | all | -0.000323 ± 0.00016 | -0.000228 ± 0.00013 | 0.00546 ± 0.0029 |
| P(λ75>26.6) | all | 0.000207 ± 8.3e-05 | 0.000192 ± 3.6e-05 | 0.00479 ± 0.0014 |
| E[λ106] | all | 0.0016 ± 0.00059 | 0.000417 ± 0.00038 | -0.01389 ± 0.0043 |
| P(λ106>28.13) | all | 0.000187 ± 8.2e-05 | 0.000181 ± 3.5e-05 | 0.0045 ± 0.0014 |
| E[λ112] | all | 0.00231 ± 0.0008 | 0.000307 ± 0.00032 | -0.02212 ± 0.0041 |
| P(λ112>28.45) | all | 0.000187 ± 8.2e-05 | 0.000181 ± 3.5e-05 | 0.0045 ± 0.0014 |
| E[λ89] | all | -0.00503 ± 0.0022 | -0.00352 ± 0.0015 | 0.000949 ± 0.0088 |
| P(λ89>27.25) | all | 0.000112 ± 5.2e-05 | 8.33e-05 ± 2.1e-05 | 0.00308 ± 0.0011 |
| E[λ103] | all | 0.00275 ± 0.00098 | 0.000221 ± 0.00026 | -0.02723 ± 0.0045 |
| P(λ103>28) | all | 0.000164 ± 0.0001 | -7.58e-06 ± 2.8e-05 | -0.00861 ± 0.0015 |
| E[λ49] | bias | -0.0323 ± 0.018 | -0.03314 ± 0.016 | 0.05274 ± 0.031 |
| P(λ49>35) | bias | 0.000152 ± 7.3e-05 | 0.000131 ± 2.6e-05 | 0.00105 ± 0.0013 |
| E[λ10] | bias | -0.00853 ± 0.0041 | -0.00871 ± 0.0037 | 0.02605 ± 0.015 |
| P(λ10>30) | bias | 0.000152 ± 7.3e-05 | 0.000131 ± 2.6e-05 | 0.00105 ± 0.0013 |
| E[λ75] | bias | -0.000254 ± 0.00016 | -0.000264 ± 0.00014 | 0.0049 ± 0.0029 |
| P(λ75>26.6) | bias | 0.000149 ± 7.2e-05 | 0.000129 ± 2.5e-05 | 0.00102 ± 0.0013 |
| E[λ106] | bias | 0.0012 ± 0.00048 | 0.00047 ± 0.00033 | -0.0069 ± 0.0041 |
| P(λ106>28.13) | bias | 0.00014 ± 7.2e-05 | 0.000124 ± 2.5e-05 | 0.000762 ± 0.0013 |
| E[λ112] | bias | 0.00188 ± 0.00059 | 0.000503 ± 0.00029 | -0.01383 ± 0.0039 |
| P(λ112>28.45) | bias | 0.00014 ± 7.2e-05 | 0.000124 ± 2.5e-05 | 0.000762 ± 0.0013 |
| E[λ89] | bias | -0.0037 ± 0.0021 | -0.00249 ± 0.0016 | 0.00405 ± 0.009 |
| P(λ89>27.25) | bias | 0.0001 ± 5e-05 | 7.4e-05 ± 1.6e-05 | 0.000341 ± 0.0011 |
| E[λ103] | bias | 0.0023 ± 0.0007 | 0.000425 ± 0.00025 | -0.01814 ± 0.0042 |
| P(λ103>28) | bias | 0.000239 ± 8.3e-05 | 3.12e-05 ± 2.9e-05 | -0.00664 ± 0.0015 |

## 4c. Curvature along the delta method's direction

Per draw the delta method's linear predictor ℓ = Σ_i ∂Q/∂b_i · b_i (+ Σ_i ∂Q/∂log s_i · log s_i for 'all'); Q̄_b regressed on [1, ℓ, ℓ²]. Var(ℓ) exact under Σ_θ. If the delta method were exact: slope 1, no quadratic or residual part. σ_I² (plain nested) ≈ slope part β² Var(ℓ) + quadratic part 2c² Var(ℓ)² + residual (variance the predictor misses, net of within-draw noise). Local: adding the biases (sd units) of the price's three most predictive bus loads (case118_buses selection) with all their squares and products; 'local added' is the further variance they explain.

| Q | variant | Var(ℓ) | β | c | slope part | quadratic part | residual | σ_I² | B² | local buses | local added |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8047 | 0.9588 ± 0.0044 | 0.04615 ± 0.0032 | 0.7398 | 0.00276 ± 0.00038 | 0.00523 | 0.8006 ± 0.035 | 0.804 ± 0.0058 | 59,49,54 | 9.86e-05 |
| P(λ49>35) | all | 0.00102 | 1.079 ± 0.01 | 7.01 ± 0.2 | 0.00119 | 0.000102 ± 5.9e-06 | 5.19e-05 | 0.00139 ± 9.7e-05 | 0.00104 ± 3e-05 | 59,49,54 | 1.99e-06 |
| E[λ10] | all | 0.1917 | 0.9556 ± 0.0044 | 0.08379 ± 0.0066 | 0.1751 | 0.000516 ± 8.1e-05 | 0.00127 | 0.1896 ± 0.0083 | 0.1915 ± 0.0013 | 59,49,54 | 2.28e-05 |
| P(λ10>30) | all | 0.00102 | 1.079 ± 0.01 | 7.01 ± 0.2 | 0.00119 | 0.000102 ± 5.9e-06 | 5.19e-05 | 0.00139 ± 9.7e-05 | 0.00104 ± 3e-05 | 59,49,54 | 1.99e-06 |
| E[λ75] | all | 0.00704 | 0.9617 ± 0.0044 | 0.5773 ± 0.034 | 0.00651 | 3.3e-05 ± 3.9e-06 | 4.74e-05 | 0.00704 ± 0.00031 | 0.00704 ± 5.5e-05 | 59,49,54 | 9.33e-07 |
| P(λ75>26.6) | all | 0.00102 | 1.078 ± 0.01 | 7.01 ± 0.2 | 0.00118 | 0.000102 ± 5.9e-06 | 5.25e-05 | 0.00138 ± 9.6e-05 | 0.00104 ± 3e-05 | 59,49,54 | 2.02e-06 |
| E[λ106] | all | 0.0112 | 1.03 ± 0.0094 | -0.3688 ± 0.058 | 0.01188 | 3.41e-05 ± 1.1e-05 | 0.000593 | 0.01319 ± 0.00075 | 0.01115 ± 0.0002 | 59,112,49 | 6.68e-05 |
| P(λ106>28.13) | all | 0.001 | 1.071 ± 0.01 | 6.998 ± 0.21 | 0.00115 | 9.79e-05 ± 5.7e-06 | 5.25e-05 | 0.00134 ± 9.5e-05 | 0.00102 ± 3e-05 | 59,112,49 | 1.82e-06 |
| E[λ112] | all | 0.00804 | 1.094 ± 0.011 | -2.191 ± 0.085 | 0.00962 | 0.000621 ± 4.8e-05 | 0.000395 | 0.01054 ± 0.00082 | 0.00801 ± 0.00025 | 112,110,104 | 3.42e-05 |
| P(λ112>28.45) | all | 0.001 | 1.071 ± 0.01 | 6.998 ± 0.21 | 0.00115 | 9.79e-05 ± 5.7e-06 | 5.25e-05 | 0.00134 ± 9.5e-05 | 0.00102 ± 3e-05 | 112,110,104 | 1.44e-06 |
| E[λ89] | all | 0.0554 | 0.9548 ± 0.0062 | 0.1177 ± 0.019 | 0.0505 | 8.5e-05 ± 2.8e-05 | 0.00113 | 0.05113 ± 0.0023 | 0.0553 ± 0.00039 | 90,88,85 | 8.49e-05 |
| P(λ89>27.25) | all | 0.000564 | 1.073 ± 0.012 | 10.04 ± 0.33 | 0.000649 | 6.42e-05 ± 4.2e-06 | 4.23e-05 | 0.000765 ± 5.8e-05 | 0.000578 ± 2e-05 | 90,88,85 | 1.02e-06 |
| E[λ103] | all | 0.00822 | 1.121 ± 0.011 | -3.007 ± 0.086 | 0.01034 | 0.00122 ± 7e-05 | 0.000271 | 0.0111 ± 0.00096 | 0.00819 ± 0.0003 | 112,110,104 | 1.18e-05 |
| P(λ103>28) | all | 0.00113 | 1.056 ± 0.0089 | -6.634 ± 0.2 | 0.00127 | 0.000113 ± 6.7e-06 | 2.79e-05 | 0.00131 ± 9.8e-05 | 0.00113 ± 3.2e-05 | 112,110,104 | 3.57e-06 |
| E[λ49] | bias | 0.8014 | 0.9731 ± 0.004 | 0.04312 ± 0.0032 | 0.7589 | 0.00239 ± 0.00036 | 0.00204 | 0.7751 ± 0.034 | 0.8004 ± 0.0057 | 59,49,54 | 0.000177 |
| P(λ49>35) | bias | 0.000908 | 1.061 ± 0.0078 | 8.065 ± 0.19 | 0.00102 | 0.000107 ± 5e-06 | 4.03e-06 | 0.00115 ± 8.7e-05 | 0.000904 ± 2.5e-05 | 59,49,54 | 6.67e-07 |
| E[λ10] | bias | 0.1911 | 0.971 ± 0.0041 | 0.07653 ± 0.0066 | 0.1802 | 0.000428 ± 7.4e-05 | 0.000507 | 0.1838 ± 0.008 | 0.1908 ± 0.0013 | 59,49,54 | 4.31e-05 |
| P(λ10>30) | bias | 0.000908 | 1.061 ± 0.0078 | 8.065 ± 0.19 | 0.00102 | 0.000107 ± 5e-06 | 4.03e-06 | 0.00115 ± 8.7e-05 | 0.000904 ± 2.5e-05 | 59,49,54 | 6.67e-07 |
| E[λ75] | bias | 0.007 | 0.9752 ± 0.004 | 0.5496 ± 0.034 | 0.00666 | 2.96e-05 ± 3.7e-06 | 1.7e-05 | 0.00681 ± 0.0003 | 0.007 ± 5.3e-05 | 59,49,54 | 1.51e-06 |
| P(λ75>26.6) | bias | 0.000907 | 1.06 ± 0.0078 | 8.06 ± 0.19 | 0.00102 | 0.000107 ± 5e-06 | 4.11e-06 | 0.00115 ± 8.6e-05 | 0.000903 ± 2.5e-05 | 59,49,54 | 7.17e-07 |
| E[λ106] | bias | 0.01075 | 1.022 ± 0.0081 | -0.4253 ± 0.057 | 0.01124 | 4.18e-05 ± 1.1e-05 | 0.000379 | 0.01199 ± 0.00061 | 0.01073 ± 0.00017 | 59,112,49 | 5.04e-05 |
| P(λ106>28.13) | bias | 0.000893 | 1.057 ± 0.0079 | 8.129 ± 0.19 | 0.000997 | 0.000105 ± 4.9e-06 | 4.75e-06 | 0.00113 ± 8.5e-05 | 0.000889 ± 2.4e-05 | 59,112,49 | 9.97e-07 |
| E[λ112] | bias | 0.00705 | 1.069 ± 0.0092 | -2.408 ± 0.083 | 0.00805 | 0.000576 ± 4e-05 | 0.000202 | 0.00893 ± 0.0006 | 0.00702 ± 0.0002 | 112,110,104 | 3.23e-05 |
| P(λ112>28.45) | bias | 0.000893 | 1.057 ± 0.0079 | 8.129 ± 0.19 | 0.000997 | 0.000105 ± 4.9e-06 | 4.75e-06 | 0.00113 ± 8.5e-05 | 0.000889 ± 2.4e-05 | 112,110,104 | 4.92e-07 |
| E[λ89] | bias | 0.05526 | 0.9741 ± 0.0052 | 0.08 ± 0.017 | 0.05244 | 3.91e-05 ± 1.7e-05 | 0.000495 | 0.05178 ± 0.0022 | 0.05518 ± 0.00039 | 90,88,85 | 0.000117 |
| P(λ89>27.25) | bias | 0.000508 | 1.063 ± 0.0096 | 11.95 ± 0.31 | 0.000574 | 7.37e-05 ± 3.9e-06 | 8.01e-06 | 0.000667 ± 5.7e-05 | 0.000505 ± 1.7e-05 | 90,88,85 | 1.46e-06 |
| E[λ103] | bias | 0.00676 | 1.085 ± 0.0089 | -3.38 ± 0.082 | 0.00795 | 0.00104 ± 5.1e-05 | 4.89e-05 | 0.00906 ± 0.00068 | 0.00672 ± 0.00022 | 112,110,104 | 6.19e-06 |
| P(λ103>28) | bias | 0.00094 | 1.059 ± 0.0078 | -8.279 ± 0.19 | 0.00105 | 0.000121 ± 5.6e-06 | 4.53e-06 | 0.00118 ± 8e-05 | 0.000935 ± 2.5e-05 | 112,110,104 | 6.31e-07 |

## 5. Timing (serial, one thread)

Toy (no OPF): 44.5 s. Delta run: 449 OPF solves (1.7 s), region look-up 1.5 s, sampling 0.1 s, scores and bands (5049 parameters) 104.2 s.

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20268100 / 20268200 | 0 | 0 | 2903 | 10.8 s | 16.0 s | 1.3 s | 29.2 s |
| bias | 20268101 / 20268201 | 0 | 0 | 1458 | 5.6 s | 14.3 s | 1.3 s | 22.1 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

