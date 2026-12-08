# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35), E[λ10], P(λ10>30), E[λ75], P(λ75>26.6), E[λ106], P(λ106>28.13), E[λ112], P(λ112>28.45), E[λ89], P(λ89>27.25), E[λ103], P(λ103>28). Bias model: tracked (Cov(b) = Δ_b² C), Δ_b = 0.2988 (nyiso_param_table/tracking.parquet ('b, zones pooled'), nyiso_bias_hour/hour_boot.parquet, se 0.0209). Seeds (np.random.default_rng): delta run 20264000; toy 20264010 (samples), 20264011 (closed-form θ draws), 20264012 / 20264013 (toy nested θ / x), 20264014 (toy control-variate bootstrap); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20264300+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 100 θ draws × R = 1,000 samples per variant.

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
| scaled | spread | 0.0545 | 0.05524 ± 0.00087 | 0.68 | 1.00 |
| scaled | rho | 0.0378 | 0.03891 ± 0.00062 | 0.32 | 1.00 |
| scaled | spread+rho | 0.0664 | 0.06563 ± 0.001 | 1.00 | 1.00 |
| same | spread | 0.0545 | 0.05524 ± 0.00087 | 0.01 | 1.00 |
| same | rho | 0.5540 | - | 0.99 | 0.00 |
| same | spread+rho | 0.5567 | - | 1.00 | 0.00 |

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Same base model; f = 1{w·x > c} has closed-form Q(θ) and gradient (`toy_exact`, checked by finite differences in tests/test_case118_nested.py). LR on n = 100,000 samples at θ0. For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | bias | 0.0401 | 0.02578 | 0.026 | 0.02593 | +0.39 |
| 1{x49 > 1.75 sd49} | spread | 0.0401 | 0.02707 | 0.02755 | 0.0275 | +0.89 |
| 1{x49 > 1.75 sd49} | rho | 0.0401 | 0 | 0.000301 | 0.000134 | +1.55 |
| 1{x49 > 1.75 sd49} | all | 0.0401 | 0.03738 | 0.03788 | 0.0378 | +0.68 |
| 1{Σx > 1.75 sd_T} | bias | 0.0401 | 0.02578 | 0.02536 | 0.02529 | -1.25 |
| 1{Σx > 1.75 sd_T} | spread | 0.0401 | 0.00823 | 0.00846 | 0.0083 | +0.14 |
| 1{Σx > 1.75 sd_T} | rho | 0.0401 | 0.00571 | 0.00563 | 0.00562 | -0.93 |
| 1{Σx > 1.75 sd_T} | all | 0.0401 | 0.02766 | 0.02732 | 0.02721 | -1.03 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 100 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | 0.04113 ± 0.00061 | 0.04286 ± 0.0034 | 0.04299 ± 0.0034 | 0.03738 | +0.0119 | 0.20 |
| 1{Σx > 1.75 sd_T} | 0.03306 ± 0.00064 | 0.03084 ± 0.0028 | 0.03325 ± 0.0021 | 0.02766 | +0.0106 | 0.88 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 488 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 100 × 1,000 = 100,000 samples, 950 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 29.03 ± 0.011 | 3.386 | 0.8979 | 0.8969 ± 0.0032 | 0.8999 ± 0.065 | 0.8661 ± 0.037 | -0.0 / +0.9 | 14 | 14 | 15 |
| P(λ49>35) | 0.04809 ± 0.00068 | 0.214 | 0.03212 | 0.032 ± 0.00046 | 0.03735 ± 0.0037 | 0.03628 ± 0.0031 | -1.3 / -1.3 | 45 | 33 | 35 |
| E[λ10] | 27.38 ± 0.0053 | 1.66 | 0.4383 | 0.4378 ± 0.0015 | 0.4381 ± 0.031 | 0.4216 ± 0.017 | -0.0 / +0.9 | 14 | 14 | 16 |
| P(λ10>30) | 0.04809 ± 0.00068 | 0.214 | 0.03212 | 0.032 ± 0.00046 | 0.03735 ± 0.0037 | 0.03628 ± 0.0031 | -1.3 / -1.3 | 45 | 33 | 35 |
| E[λ75] | 26.06 ± 0.001 | 0.316 | 0.08401 | 0.08391 ± 0.00032 | 0.08451 ± 0.0061 | 0.08134 ± 0.0036 | -0.1 / +0.7 | 14 | 14 | 15 |
| P(λ75>26.6) | 0.04803 ± 0.00068 | 0.2138 | 0.03207 | 0.03196 ± 0.00046 | 0.03732 ± 0.0037 | 0.03625 ± 0.0032 | -1.3 / -1.3 | 45 | 33 | 35 |
| E[λ106] | 27.57 ± 0.0017 | 0.536 | 0.1059 | 0.1057 ± 0.001 | 0.1193 ± 0.0076 | 0.1161 ± 0.0064 | -1.7 / -1.5 | 26 | 20 | 21 |
| P(λ106>28.13) | 0.04763 ± 0.00067 | 0.213 | 0.03181 | 0.03169 ± 0.00046 | 0.03658 ± 0.0036 | 0.03552 ± 0.0031 | -1.2 / -1.2 | 45 | 34 | 36 |
| E[λ112] | 28.16 ± 0.0018 | 0.5717 | 0.09042 | 0.09012 ± 0.0015 | 0.1175 ± 0.0095 | 0.116 ± 0.0093 | -2.5 / -2.5 | 40 | 24 | 24 |
| P(λ112>28.45) | 0.04763 ± 0.00067 | 0.213 | 0.03181 | 0.03169 ± 0.00046 | 0.03658 ± 0.0036 | 0.03552 ± 0.0031 | -1.2 / -1.2 | 45 | 34 | 36 |
| E[λ89] | 25.63 ± 0.0031 | 0.9916 | 0.236 | 0.2356 ± 0.00083 | 0.2544 ± 0.015 | 0.2506 ± 0.016 | -1.2 / -0.9 | 18 | 15 | 16 |
| P(λ89>27.25) | 0.03558 ± 0.00059 | 0.1852 | 0.02423 | 0.02411 ± 0.00041 | 0.02582 ± 0.0024 | 0.02506 ± 0.002 | -0.7 / -0.4 | 59 | 51 | 55 |
| E[λ103] | 28.52 ± 0.002 | 0.6337 | 0.09202 | 0.09166 ± 0.0018 | 0.1271 ± 0.012 | 0.1264 ± 0.012 | -2.5 / -2.6 | 48 | 25 | 25 |
| P(λ103>28) | 0.9505 ± 0.00069 | 0.2168 | 0.03373 | 0.03362 ± 0.00048 | 0.0452 ± 0.0044 | 0.04502 ± 0.0043 | -2.3 / -2.3 | 42 | 23 | 23 |

Total bias over the 100 'all' draws: sample sd 41.1 MW against exact 39.4 MW; corr(Q̄_b, t_b): E[λ49] 0.93, P(λ49>35) 0.80, E[λ10] 0.93, P(λ10>30) 0.80, E[λ75] 0.92, P(λ75>26.6) 0.80, E[λ106] 0.79, P(λ106>28.13) 0.81, E[λ112] 0.54, P(λ112>28.45) 0.81, E[λ89] 0.59, P(λ89>27.25) 0.81, E[λ103] 0.36, P(λ103>28) 0.31.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8979 | 0.8969 ± 0.0032 | 0.00 | 0.8999 ± 0.065 | 0.8661 ± 0.037 | -0.0 |
| E[λ49] | bias | 0.8952 | 0.8947 ± 0.0031 | 0.00 | 0.8276 ± 0.051 | 0.8259 ± 0.032 | +1.4 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.4473 | 0.4408 ± 0.02 | 0.03 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.0576 | 0.05055 ± 0.0057 | 0.23 | - | - | - |
| P(λ49>35) | all | 0.03212 | 0.032 ± 0.00046 | 0.01 | 0.03735 ± 0.0037 | 0.03628 ± 0.0031 | -1.3 |
| P(λ49>35) | bias | 0.02992 | 0.02985 ± 0.00041 | 0.00 | 0.02977 ± 0.0023 | 0.02971 ± 0.0019 | +0.0 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.07582 | 0.07565 ± 0.0019 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00984 | 0.00967 ± 0.00038 | 0.03 | - | - | - |
| E[λ10] | all | 0.4383 | 0.4378 ± 0.0015 | 0.00 | 0.4381 ± 0.031 | 0.4216 ± 0.017 | -0.0 |
| E[λ10] | bias | 0.4372 | 0.4369 ± 0.0015 | 0.00 | 0.4037 ± 0.025 | 0.4028 ± 0.016 | +1.4 |
| E[λ10] | rho, other bus-pair transfer (same; delta only) | 0.1963 | 0.1927 ± 0.0096 | 0.04 | - | - | - |
| E[λ10] | spread, Cov(s) = Δ_s² C (comparison) | 0.02557 | 0.02171 ± 0.0028 | 0.28 | - | - | - |
| P(λ10>30) | all | 0.03212 | 0.032 ± 0.00046 | 0.01 | 0.03735 ± 0.0037 | 0.03628 ± 0.0031 | -1.3 |
| P(λ10>30) | bias | 0.02992 | 0.02985 ± 0.00041 | 0.00 | 0.02977 ± 0.0023 | 0.02971 ± 0.0019 | +0.0 |
| P(λ10>30) | rho, other bus-pair transfer (same; delta only) | 0.07582 | 0.07565 ± 0.0019 | 0.00 | - | - | - |
| P(λ10>30) | spread, Cov(s) = Δ_s² C (comparison) | 0.00984 | 0.00967 ± 0.00038 | 0.03 | - | - | - |
| E[λ75] | all | 0.08401 | 0.08391 ± 0.00032 | 0.00 | 0.08451 ± 0.0061 | 0.08134 ± 0.0036 | -0.1 |
| E[λ75] | bias | 0.08368 | 0.08363 ± 0.00031 | 0.00 | 0.07752 ± 0.0048 | 0.07736 ± 0.003 | +1.3 |
| E[λ75] | rho, other bus-pair transfer (same; delta only) | 0.04828 | 0.04775 ± 0.002 | 0.02 | - | - | - |
| E[λ75] | spread, Cov(s) = Δ_s² C (comparison) | 0.00609 | 0.00551 ± 0.00053 | 0.18 | - | - | - |
| P(λ75>26.6) | all | 0.03207 | 0.03196 ± 0.00046 | 0.01 | 0.03732 ± 0.0037 | 0.03625 ± 0.0032 | -1.3 |
| P(λ75>26.6) | bias | 0.02989 | 0.02982 ± 0.00041 | 0.00 | 0.02964 ± 0.0022 | 0.02957 ± 0.0019 | +0.1 |
| P(λ75>26.6) | rho, other bus-pair transfer (same; delta only) | 0.07578 | 0.07562 ± 0.0019 | 0.00 | - | - | - |
| P(λ75>26.6) | spread, Cov(s) = Δ_s² C (comparison) | 0.0098 | 0.00963 ± 0.00038 | 0.03 | - | - | - |
| E[λ106] | all | 0.1059 | 0.1057 ± 0.001 | 0.00 | 0.1193 ± 0.0076 | 0.1161 ± 0.0064 | -1.7 |
| E[λ106] | bias | 0.1035 | 0.1034 ± 0.00088 | 0.00 | 0.1038 ± 0.0068 | 0.1036 ± 0.0062 | -0.1 |
| E[λ106] | rho, other bus-pair transfer (same; delta only) | 0.03488 | 0.03246 ± 0.0042 | 0.13 | - | - | - |
| E[λ106] | spread, Cov(s) = Δ_s² C (comparison) | 0.02222 | 0.02174 ± 0.001 | 0.04 | - | - | - |
| P(λ106>28.13) | all | 0.03181 | 0.03169 ± 0.00046 | 0.01 | 0.03658 ± 0.0036 | 0.03552 ± 0.0031 | -1.2 |
| P(λ106>28.13) | bias | 0.02964 | 0.02957 ± 0.00041 | 0.00 | 0.02955 ± 0.0023 | 0.02949 ± 0.0019 | +0.0 |
| P(λ106>28.13) | rho, other bus-pair transfer (same; delta only) | 0.0759 | 0.07573 ± 0.0019 | 0.00 | - | - | - |
| P(λ106>28.13) | spread, Cov(s) = Δ_s² C (comparison) | 0.0097 | 0.00953 ± 0.00038 | 0.03 | - | - | - |
| E[λ112] | all | 0.09042 | 0.09012 ± 0.0015 | 0.01 | 0.1175 ± 0.0095 | 0.116 ± 0.0093 | -2.5 |
| E[λ112] | bias | 0.08416 | 0.08398 ± 0.0013 | 0.00 | 0.09263 ± 0.0073 | 0.09253 ± 0.0072 | -1.1 |
| E[λ112] | rho, other bus-pair transfer (same; delta only) | 0.07853 | 0.07733 ± 0.0049 | 0.03 | - | - | - |
| E[λ112] | spread, Cov(s) = Δ_s² C (comparison) | 0.03166 | 0.03127 ± 0.0011 | 0.02 | - | - | - |
| P(λ112>28.45) | all | 0.03181 | 0.03169 ± 0.00046 | 0.01 | 0.03658 ± 0.0036 | 0.03552 ± 0.0031 | -1.2 |
| P(λ112>28.45) | bias | 0.02964 | 0.02957 ± 0.00041 | 0.00 | 0.02955 ± 0.0023 | 0.02949 ± 0.0019 | +0.0 |
| P(λ112>28.45) | rho, other bus-pair transfer (same; delta only) | 0.0759 | 0.07573 ± 0.0019 | 0.00 | - | - | - |
| P(λ112>28.45) | spread, Cov(s) = Δ_s² C (comparison) | 0.0097 | 0.00953 ± 0.00038 | 0.03 | - | - | - |
| E[λ89] | all | 0.236 | 0.2356 ± 0.00083 | 0.00 | 0.2544 ± 0.015 | 0.2506 ± 0.016 | -1.2 |
| E[λ89] | bias | 0.2354 | 0.2352 ± 0.00082 | 0.00 | 0.2305 ± 0.018 | 0.2302 ± 0.016 | +0.3 |
| E[λ89] | rho, other bus-pair transfer (same; delta only) | 0.09186 | 0.08917 ± 0.0055 | 0.06 | - | - | - |
| E[λ89] | spread, Cov(s) = Δ_s² C (comparison) | 0.01487 | 0.01252 ± 0.00098 | 0.29 | - | - | - |
| P(λ89>27.25) | all | 0.02423 | 0.02411 ± 0.00041 | 0.01 | 0.02582 ± 0.0024 | 0.02506 ± 0.002 | -0.7 |
| P(λ89>27.25) | bias | 0.02267 | 0.0226 ± 0.00037 | 0.01 | 0.02421 ± 0.0022 | 0.02416 ± 0.0019 | -0.7 |
| P(λ89>27.25) | rho, other bus-pair transfer (same; delta only) | 0.06034 | 0.06018 ± 0.0018 | 0.01 | - | - | - |
| P(λ89>27.25) | spread, Cov(s) = Δ_s² C (comparison) | 0.00686 | 0.00668 ± 0.00033 | 0.05 | - | - | - |
| E[λ103] | all | 0.09202 | 0.09166 ± 0.0018 | 0.01 | 0.1271 ± 0.012 | 0.1264 ± 0.012 | -2.5 |
| E[λ103] | bias | 0.08281 | 0.08258 ± 0.0014 | 0.01 | 0.09434 ± 0.0079 | 0.09428 ± 0.0078 | -1.4 |
| E[λ103] | rho, other bus-pair transfer (same; delta only) | 0.1066 | 0.1056 ± 0.0053 | 0.02 | - | - | - |
| E[λ103] | spread, Cov(s) = Δ_s² C (comparison) | 0.0378 | 0.03741 ± 0.0012 | 0.02 | - | - | - |
| P(λ103>28) | all | 0.03373 | 0.03362 ± 0.00048 | 0.01 | 0.0452 ± 0.0044 | 0.04502 ± 0.0043 | -2.3 |
| P(λ103>28) | bias | 0.03061 | 0.03054 ± 0.00041 | 0.00 | 0.03352 ± 0.0025 | 0.0335 ± 0.0024 | -1.1 |
| P(λ103>28) | rho, other bus-pair transfer (same; delta only) | 0.03138 | 0.03098 ± 0.0015 | 0.03 | - | - | - |
| P(λ103>28) | spread, Cov(s) = Δ_s² C (comparison) | 0.0134 | 0.01328 ± 0.00029 | 0.02 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.299 (covariance kept: Cov(b) = Δ_b² C, only the scale Δ_b changes), and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.299 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4372 ± 0.0015 | 0.8947 ± 0.0031 | 0.5989 ± 0.0021 | 0.06 | 0.06 |
| P(λ49>35) | 0.01459 ± 0.0002 | 0.02985 ± 0.00041 | 0.01998 ± 0.00027 | 0.34 | 0.32 |
| E[λ10] | 0.2135 ± 0.00071 | 0.4369 ± 0.0015 | 0.2925 ± 0.00097 | 0.05 | 0.05 |
| P(λ10>30) | 0.01459 ± 0.0002 | 0.02985 ± 0.00041 | 0.01998 ± 0.00027 | 0.34 | 0.32 |
| E[λ75] | 0.04087 ± 0.00015 | 0.08363 ± 0.00031 | 0.05598 ± 0.00021 | 0.07 | 0.07 |
| P(λ75>26.6) | 0.01457 ± 0.0002 | 0.02982 ± 0.00041 | 0.01996 ± 0.00027 | 0.34 | 0.32 |
| E[λ106] | 0.05053 ± 0.00043 | 0.1034 ± 0.00088 | 0.06922 ± 0.00059 | 0.21 | 0.21 |
| P(λ106>28.13) | 0.01445 ± 0.0002 | 0.02957 ± 0.00041 | 0.0198 ± 0.00027 | 0.34 | 0.32 |
| E[λ112] | 0.04104 ± 0.00061 | 0.08398 ± 0.0013 | 0.05621 ± 0.00084 | 0.39 | 0.37 |
| P(λ112>28.45) | 0.01445 ± 0.0002 | 0.02957 ± 0.00041 | 0.0198 ± 0.00027 | 0.34 | 0.32 |
| E[λ89] | 0.1149 ± 0.0004 | 0.2352 ± 0.00082 | 0.1574 ± 0.00055 | 0.05 | 0.05 |
| P(λ89>27.25) | 0.01105 ± 0.00018 | 0.0226 ± 0.00037 | 0.01513 ± 0.00025 | 0.31 | 0.30 |
| E[λ103] | 0.04035 ± 0.00071 | 0.08258 ± 0.0014 | 0.05528 ± 0.00097 | 0.48 | 0.45 |
| P(λ103>28) | 0.01492 ± 0.0002 | 0.03054 ± 0.00041 | 0.02044 ± 0.00028 | 0.46 | 0.43 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.03468 ± 0.091 | 0.8208 | 0.01097 |
| P(λ49>35) | all | 0.00604 ± 0.0039 | 0.00145 | 4.98e-05 |
| E[λ10] | all | 0.01518 ± 0.044 | 0.1945 | 0.00263 |
| P(λ10>30) | all | 0.00604 ± 0.0039 | 0.00145 | 4.98e-05 |
| E[λ75] | all | 0.00377 ± 0.0086 | 0.00724 | 9.58e-05 |
| P(λ75>26.6) | all | 0.00603 ± 0.0039 | 0.00144 | 4.98e-05 |
| E[λ106] | all | -0.02556 ± 0.012 | 0.01472 | 0.000478 |
| P(λ106>28.13) | all | 0.00534 ± 0.0038 | 0.00139 | 4.88e-05 |
| E[λ112] | all | -0.03923 ± 0.012 | 0.01437 | 0.000554 |
| P(λ112>28.45) | all | 0.00534 ± 0.0038 | 0.00139 | 4.88e-05 |
| E[λ89] | all | -0.03624 ± 0.026 | 0.06565 | 0.000935 |
| P(λ89>27.25) | all | 0.00303 ± 0.0027 | 0.000703 | 3.65e-05 |
| E[λ103] | all | -0.04772 ± 0.013 | 0.0168 | 0.000656 |
| P(λ103>28) | all | -0.01555 ± 0.0046 | 0.0021 | 5.88e-05 |
| E[λ49] | bias | 0.01787 ± 0.084 | 0.696 | 0.01106 |
| P(λ49>35) | bias | 0.00583 ± 0.0031 | 0.000937 | 5.01e-05 |
| E[λ10] | bias | 0.00685 ± 0.041 | 0.1656 | 0.00265 |
| P(λ10>30) | bias | 0.00583 ± 0.0031 | 0.000937 | 5.01e-05 |
| E[λ75] | bias | 0.00227 ± 0.0079 | 0.00611 | 9.68e-05 |
| P(λ75>26.6) | bias | 0.0058 ± 0.0031 | 0.000928 | 5.01e-05 |
| E[λ106] | bias | -0.01648 ± 0.011 | 0.01114 | 0.000367 |
| P(λ106>28.13) | bias | 0.00555 ± 0.0031 | 0.000923 | 4.95e-05 |
| E[λ112] | bias | -0.02373 ± 0.0097 | 0.00901 | 0.00043 |
| P(λ112>28.45) | bias | 0.00555 ± 0.0031 | 0.000923 | 4.95e-05 |
| E[λ89] | bias | 0.00669 ± 0.023 | 0.05406 | 0.000941 |
| P(λ89>27.25) | bias | 0.00431 ± 0.0026 | 0.000624 | 3.77e-05 |
| E[λ103] | bias | -0.02823 ± 0.0099 | 0.00942 | 0.000522 |
| P(λ103>28) | bias | -0.00957 ± 0.0035 | 0.00118 | 5.44e-05 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.0204 ± 0.00084 | 0.02132 ± 0.00083 | 0.02168 | 4.41e-05 ± 1.2e-05 | 0.01435 (0.017) | 0.00932 ± 0.0051 | -0.05431 ± 0.064 | 0.03468 ± 0.091 | 0.06827 ± 0.019 |
| P(λ49>35) | all | 0.000742 ± 5.6e-05 | 0.000844 ± 4.8e-05 | 0.000723 | 4.81e-06 ± 6.9e-07 | 0.000171 (0.118) | 0.000111 ± 3.2e-05 | 0.000292 ± 0.00023 | 0.00604 ± 0.0039 | 0.00746 ± 0.0011 |
| E[λ10] | all | 0.00994 ± 0.00041 | 0.01037 ± 0.0004 | 0.01059 | 2.03e-05 ± 5.8e-06 | 0.00305 (0.016) | 0.00198 ± 0.0011 | -0.01395 ± 0.015 | 0.01518 ± 0.044 | 0.03146 ± 0.009 |
| P(λ10>30) | all | 0.000742 ± 5.6e-05 | 0.000844 ± 4.8e-05 | 0.000723 | 4.81e-06 ± 6.9e-07 | 0.000171 (0.118) | 0.000111 ± 3.2e-05 | 0.000292 ± 0.00023 | 0.00604 ± 0.0039 | 0.00746 ± 0.0011 |
| E[λ75] | all | 0.00191 ± 8e-05 | 0.00201 ± 7.8e-05 | 0.00203 | 4.45e-06 ± 1.1e-06 | 0.000146 (0.020) | 9.5e-05 ± 4.8e-05 | -0.000424 ± 0.00059 | 0.00377 ± 0.0086 | 0.00689 ± 0.0017 |
| P(λ75>26.6) | all | 0.000741 ± 5.6e-05 | 0.000841 ± 4.8e-05 | 0.000722 | 4.8e-06 ± 6.9e-07 | 0.00017 (0.118) | 0.00011 ± 3.2e-05 | 0.000293 ± 0.00023 | 0.00603 ± 0.0039 | 0.00743 ± 0.0011 |
| E[λ106] | all | 0.00232 ± 0.00018 | 0.0024 ± 0.00019 | 0.00236 | 3.77e-06 ± 2.8e-06 | 0.000105 (0.007) | 6.81e-05 ± 0.0001 | 0.00231 ± 0.0015 | -0.02556 ± 0.012 | 0.00583 ± 0.0043 |
| P(λ106>28.13) | all | 0.000731 ± 5.4e-05 | 0.000831 ± 4.6e-05 | 0.000718 | 4.74e-06 ± 6.6e-07 | 0.000166 (0.120) | 0.000108 ± 3e-05 | 0.000257 ± 0.00022 | 0.00534 ± 0.0038 | 0.00734 ± 0.001 |
| E[λ112] | all | 0.00158 ± 0.00025 | 0.00161 ± 0.00026 | 0.00152 | 1.32e-06 ± 3.8e-06 | 1.28e-05 (0.001) | 8.3e-06 ± 4.7e-05 | 0.00534 ± 0.0022 | -0.03923 ± 0.012 | 0.00204 ± 0.0058 |
| P(λ112>28.45) | all | 0.000731 ± 5.4e-05 | 0.000831 ± 4.6e-05 | 0.000718 | 4.74e-06 ± 6.6e-07 | 0.000166 (0.120) | 0.000108 ± 3e-05 | 0.000257 ± 0.00022 | 0.00534 ± 0.0038 | 0.00734 ± 0.001 |
| E[λ89] | all | 0.00369 ± 0.00051 | 0.00369 ± 0.00053 | 0.0036 | -4.52e-08 ± 7.7e-06 | 1.51e-08 (0.000) | 9.81e-09 ± 3.3e-06 | 0.00726 ± 0.0081 | -0.03624 ± 0.026 | -7.01e-05 ± 0.012 |
| P(λ89>27.25) | all | 0.00052 ± 3.8e-05 | 0.000585 ± 3.4e-05 | 0.000542 | 3.09e-06 ± 4.9e-07 | 7.07e-05 (0.101) | 4.59e-05 ± 1.5e-05 | 4.66e-05 ± 0.0001 | 0.00303 ± 0.0027 | 0.00479 ± 0.00076 |
| E[λ103] | all | 0.00113 ± 0.0003 | 0.00112 ± 0.00031 | 0.000994 | -2.08e-07 ± 4.5e-06 | 3.19e-07 (0.000) | 2.07e-07 ± 9e-06 | 0.00757 ± 0.003 | -0.04772 ± 0.013 | -0.000322 ± 0.007 |
| P(λ103>28) | all | 0.000348 ± 0.00011 | 0.000352 ± 0.00011 | 0.000323 | 1.81e-07 ± 1.6e-06 | 2.43e-07 (0.000) | 1.58e-07 ± 2.8e-06 | 0.000897 ± 0.00039 | -0.01555 ± 0.0046 | 0.000281 ± 0.0025 |
| E[λ49] | bias | 0.01955 ± 0.00081 | 0.01974 ± 0.00081 | 0.02168 | 2.58e-05 ± 1.5e-05 | 0.00284 (0.004) | 0.00318 ± 0.0038 | -0.1184 ± 0.053 | 0.01787 ± 0.084 | 0.03991 ± 0.024 |
| P(λ49>35) | bias | 0.000689 ± 3.6e-05 | 0.000717 ± 3e-05 | 0.000723 | 3.79e-06 ± 5.7e-07 | 6.13e-05 (0.065) | 6.88e-05 ± 2.1e-05 | -8.31e-06 ± 0.00011 | 0.00583 ± 0.0031 | 0.00586 ± 0.00089 |
| E[λ10] | bias | 0.00953 ± 0.0004 | 0.00962 ± 0.0004 | 0.01059 | 1.15e-05 ± 7.5e-06 | 0.000566 (0.003) | 0.000636 ± 0.00083 | -0.02864 ± 0.013 | 0.00685 ± 0.041 | 0.01783 ± 0.012 |
| P(λ10>30) | bias | 0.000689 ± 3.6e-05 | 0.000717 ± 3e-05 | 0.000723 | 3.79e-06 ± 5.7e-07 | 6.13e-05 (0.065) | 6.88e-05 ± 2.1e-05 | -8.31e-06 ± 0.00011 | 0.00583 ± 0.0031 | 0.00586 ± 0.00089 |
| E[λ75] | bias | 0.00183 ± 7.6e-05 | 0.00185 ± 7.6e-05 | 0.00203 | 2.75e-06 ± 1.4e-06 | 3.24e-05 (0.005) | 3.63e-05 ± 3.8e-05 | -0.00101 ± 0.00047 | 0.00227 ± 0.0079 | 0.00426 ± 0.0022 |
| P(λ75>26.6) | bias | 0.000687 ± 3.6e-05 | 0.000714 ± 3e-05 | 0.000722 | 3.77e-06 ± 5.7e-07 | 6.09e-05 (0.066) | 6.83e-05 ± 2.1e-05 | -1.44e-05 ± 0.00011 | 0.0058 ± 0.0031 | 0.00584 ± 0.00088 |
| E[λ106] | bias | 0.00226 ± 0.00015 | 0.00226 ± 0.00015 | 0.00236 | 1.29e-06 ± 2.8e-06 | 7.1e-06 (0.001) | 7.97e-06 ± 3.4e-05 | 3.5e-05 ± 0.0013 | -0.01648 ± 0.011 | 0.002 ± 0.0043 |
| P(λ106>28.13) | bias | 0.000686 ± 3.5e-05 | 0.000713 ± 3e-05 | 0.000718 | 3.8e-06 ± 5.6e-07 | 6.17e-05 (0.067) | 6.93e-05 ± 2e-05 | -4.94e-06 ± 0.00011 | 0.00555 ± 0.0031 | 0.00588 ± 0.00086 |
| E[λ112] | bias | 0.00158 ± 0.00018 | 0.00158 ± 0.00019 | 0.00152 | -1.66e-08 ± 3.5e-06 | 1.18e-09 (0.000) | 1.32e-09 ± 5.6e-07 | 0.00151 ± 0.0013 | -0.02373 ± 0.0097 | -2.57e-05 ± 0.0055 |
| P(λ112>28.45) | bias | 0.000686 ± 3.5e-05 | 0.000713 ± 3e-05 | 0.000718 | 3.8e-06 ± 5.6e-07 | 6.17e-05 (0.067) | 6.93e-05 ± 2e-05 | -4.94e-06 ± 0.00011 | 0.00555 ± 0.0031 | 0.00588 ± 0.00086 |
| E[λ89] | bias | 0.00382 ± 0.00045 | 0.00388 ± 0.00046 | 0.0036 | 8.77e-06 ± 8.7e-06 | 0.000329 (0.006) | 0.000369 ± 0.00073 | -0.00231 ± 0.0074 | 0.00669 ± 0.023 | 0.01359 ± 0.013 |
| P(λ89>27.25) | bias | 0.00054 ± 3.3e-05 | 0.000565 ± 2.9e-05 | 0.000542 | 3.4e-06 ± 5.4e-07 | 4.94e-05 (0.079) | 5.55e-05 ± 1.8e-05 | 7.29e-05 ± 9.2e-05 | 0.00431 ± 0.0026 | 0.00527 ± 0.00084 |
| E[λ103] | bias | 0.00116 ± 0.00022 | 0.00115 ± 0.00022 | 0.000994 | -8.28e-07 ± 4.2e-06 | 2.93e-06 (0.000) | 3.29e-06 ± 3.3e-05 | 0.00207 ± 0.0015 | -0.02823 ± 0.0099 | -0.00128 ± 0.0065 |
| P(λ103>28) | bias | 0.000373 ± 7.9e-05 | 0.00037 ± 8.1e-05 | 0.000323 | -4.19e-07 ± 1.5e-06 | 7.5e-07 (0.001) | 8.41e-07 ± 6.1e-06 | 0.00019 ± 0.00016 | -0.00957 ± 0.0035 | -0.000649 ± 0.0024 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | -0.06363 ± 0.064 | -0.02362 ± 0.055 | -0.03359 ± 0.093 |
| P(λ49>35) | all | 0.000181 ± 0.00023 | 0.000293 ± 0.00012 | -0.00142 ± 0.004 |
| E[λ10] | all | -0.01593 ± 0.015 | -0.00715 ± 0.013 | -0.01628 ± 0.045 |
| P(λ10>30) | all | 0.000181 ± 0.00023 | 0.000293 ± 0.00012 | -0.00142 ± 0.004 |
| E[λ75] | all | -0.000519 ± 0.00059 | -0.000137 ± 0.00048 | -0.00313 ± 0.0087 |
| P(λ75>26.6) | all | 0.000183 ± 0.00023 | 0.000289 ± 0.00013 | -0.0014 ± 0.004 |
| E[λ106] | all | 0.00224 ± 0.0015 | 0.00026 ± 0.0014 | -0.0314 ± 0.013 |
| P(λ106>28.13) | all | 0.000149 ± 0.00022 | 0.000272 ± 0.00012 | -0.002 ± 0.0039 |
| E[λ112] | all | 0.00534 ± 0.0022 | 0.000445 ± 0.0013 | -0.04127 ± 0.013 |
| P(λ112>28.45) | all | 0.000149 ± 0.00022 | 0.000272 ± 0.00012 | -0.002 ± 0.0039 |
| E[λ89] | all | 0.00726 ± 0.0081 | 0.00109 ± 0.0061 | -0.03617 ± 0.028 |
| P(λ89>27.25) | all | 6.84e-07 ± 0.0001 | 7.49e-05 ± 6.2e-05 | -0.00176 ± 0.0028 |
| E[λ103] | all | 0.00757 ± 0.003 | 0.000416 ± 0.0011 | -0.0474 ± 0.015 |
| P(λ103>28) | all | 0.000897 ± 0.00039 | 2.94e-05 ± 0.00012 | -0.01583 ± 0.0053 |
| E[λ49] | bias | -0.1216 ± 0.054 | -0.1244 ± 0.05 | -0.02204 ± 0.087 |
| P(λ49>35) | bias | -7.71e-05 ± 0.00012 | -1.38e-05 ± 6.7e-05 | -3.44e-05 ± 0.0033 |
| E[λ10] | bias | -0.02927 ± 0.013 | -0.03027 ± 0.012 | -0.01098 ± 0.043 |
| P(λ10>30) | bias | -7.71e-05 ± 0.00012 | -1.38e-05 ± 6.7e-05 | -3.44e-05 ± 0.0033 |
| E[λ75] | bias | -0.00105 ± 0.00047 | -0.00106 ± 0.00044 | -0.00199 ± 0.0082 |
| P(λ75>26.6) | bias | -8.27e-05 ± 0.00011 | -1.75e-05 ± 6.6e-05 | -4.43e-05 ± 0.0032 |
| E[λ106] | bias | 2.7e-05 ± 0.0013 | -0.000709 ± 0.001 | -0.01847 ± 0.012 |
| P(λ106>28.13) | bias | -7.42e-05 ± 0.00012 | -9.17e-06 ± 6.5e-05 | -0.000335 ± 0.0032 |
| E[λ112] | bias | 0.00151 ± 0.0013 | 0.00028 ± 0.00091 | -0.0237 ± 0.011 |
| P(λ112>28.45) | bias | -7.42e-05 ± 0.00012 | -9.17e-06 ± 6.5e-05 | -0.000335 ± 0.0032 |
| E[λ89] | bias | -0.00268 ± 0.0075 | 0.00328 ± 0.0055 | -0.0069 ± 0.027 |
| P(λ89>27.25) | bias | 1.74e-05 ± 9.4e-05 | 3.82e-05 ± 5e-05 | -0.000957 ± 0.0027 |
| E[λ103] | bias | 0.00207 ± 0.0015 | 0.000519 ± 0.00079 | -0.02695 ± 0.012 |
| P(λ103>28) | bias | 0.000189 ± 0.00016 | 4.98e-05 ± 9.2e-05 | -0.00892 ± 0.0042 |

## 4c. Curvature along the delta method's direction

Per draw the delta method's linear predictor ℓ = Σ_i ∂Q/∂b_i · b_i (+ Σ_i ∂Q/∂log s_i · log s_i for 'all'); Q̄_b regressed on [1, ℓ, ℓ²]. Var(ℓ) exact under Σ_θ. If the delta method were exact: slope 1, no quadratic or residual part. σ_I² (plain nested) ≈ slope part β² Var(ℓ) + quadratic part 2c² Var(ℓ)² + residual (variance the predictor misses, net of within-draw noise). Local: adding the biases (sd units) of the price's three most predictive bus loads (case118_buses selection) with all their squares and products; 'local added' is the further variance they explain.

| Q | variant | Var(ℓ) | β | c | slope part | quadratic part | residual | σ_I² | B² | local buses | local added |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8052 | 0.9544 ± 0.013 | 0.06492 ± 0.0083 | 0.7335 | 0.00546 ± 0.0014 | 0.00284 | 0.8098 ± 0.12 | 0.8044 ± 0.0058 | 59,49,54 | 0.00167 |
| P(λ49>35) | all | 0.001 | 1.043 ± 0.029 | 7.265 ± 0.55 | 0.00109 | 0.000106 ± 1.6e-05 | 4.43e-05 | 0.0014 ± 0.00028 | 0.00102 ± 3e-05 | 59,49,54 | 1.44e-05 |
| E[λ10] | all | 0.1919 | 0.952 ± 0.013 | 0.1232 ± 0.017 | 0.1739 | 0.00112 ± 0.00031 | 0.000705 | 0.1919 ± 0.027 | 0.1917 ± 0.0013 | 59,49,54 | 0.000373 |
| P(λ10>30) | all | 0.001 | 1.043 ± 0.029 | 7.265 ± 0.55 | 0.00109 | 0.000106 ± 1.6e-05 | 4.43e-05 | 0.0014 ± 0.00028 | 0.00102 ± 3e-05 | 59,49,54 | 1.44e-05 |
| E[λ75] | all | 0.00705 | 0.9576 ± 0.013 | 0.7722 ± 0.09 | 0.00646 | 5.92e-05 ± 1.4e-05 | 2.72e-05 | 0.00714 ± 0.001 | 0.00704 ± 5.4e-05 | 59,49,54 | 1.58e-05 |
| P(λ75>26.6) | all | 0.000999 | 1.042 ± 0.029 | 7.277 ± 0.56 | 0.00109 | 0.000106 ± 1.6e-05 | 4.65e-05 | 0.00139 ± 0.00028 | 0.00102 ± 3e-05 | 59,49,54 | 1.4e-05 |
| E[λ106] | all | 0.01121 | 1.054 ± 0.034 | -0.00382 ± 0.23 | 0.01246 | 3.66e-09 ± 4.4e-07 | 0.000845 | 0.01424 ± 0.0018 | 0.01116 ± 0.00022 | 59,112,49 | 0.000357 |
| P(λ106>28.13) | all | 0.000982 | 1.033 ± 0.029 | 7.306 ± 0.57 | 0.00105 | 0.000103 ± 1.6e-05 | 4.63e-05 | 0.00134 ± 0.00027 | 0.001 ± 2.9e-05 | 59,112,49 | 8.03e-06 |
| E[λ112] | all | 0.00816 | 1.117 ± 0.035 | -2.551 ± 0.32 | 0.01019 | 0.000867 ± 0.00022 | 0.000538 | 0.01382 ± 0.0022 | 0.00812 ± 0.00028 | 112,110,104 | 0.000106 |
| P(λ112>28.45) | all | 0.000982 | 1.033 ± 0.029 | 7.306 ± 0.57 | 0.00105 | 0.000103 ± 1.6e-05 | 4.63e-05 | 0.00134 ± 0.00027 | 0.001 ± 2.9e-05 | 112,110,104 | 1.24e-05 |
| E[λ89] | all | 0.05563 | 0.9476 ± 0.017 | 0.05116 ± 0.051 | 0.04996 | 1.62e-05 ± 3.2e-05 | 0.000928 | 0.06472 ± 0.0079 | 0.05553 ± 0.00039 | 90,88,85 | 0.00039 |
| P(λ89>27.25) | all | 0.000567 | 0.9796 ± 0.033 | 9.082 ± 0.87 | 0.000544 | 5.3e-05 ± 1e-05 | 3.45e-05 | 0.000667 ± 0.00012 | 0.000581 ± 2e-05 | 90,88,85 | 6.45e-06 |
| E[λ103] | all | 0.00844 | 1.127 ± 0.031 | -2.932 ± 0.25 | 0.01073 | 0.00123 ± 0.0002 | 0.000267 | 0.01615 ± 0.003 | 0.0084 ± 0.00033 | 112,110,104 | 8.69e-05 |
| P(λ103>28) | all | 0.00114 | 1.075 ± 0.027 | -7.295 ± 0.55 | 0.00131 | 0.000137 ± 2.1e-05 | 3.25e-05 | 0.00204 ± 0.0004 | 0.00113 ± 3.2e-05 | 112,110,104 | 9.83e-06 |
| E[λ49] | bias | 0.8014 | 0.9859 ± 0.014 | 0.07166 ± 0.013 | 0.779 | 0.0066 ± 0.0024 | 0.0024 | 0.685 ± 0.084 | 0.8004 ± 0.0056 | 59,49,54 | 0.00113 |
| P(λ49>35) | bias | 0.000895 | 1.068 ± 0.025 | 8.56 ± 0.68 | 0.00102 | 0.000117 ± 1.9e-05 | -2.12e-06 | 0.000886 ± 0.00013 | 0.000891 ± 2.4e-05 | 59,49,54 | 7.05e-06 |
| E[λ10] | bias | 0.1912 | 0.984 ± 0.014 | 0.1352 ± 0.027 | 0.1851 | 0.00134 ± 0.00054 | 0.000601 | 0.163 ± 0.02 | 0.1909 ± 0.0013 | 59,49,54 | 0.000272 |
| P(λ10>30) | bias | 0.000895 | 1.068 ± 0.025 | 8.56 ± 0.68 | 0.00102 | 0.000117 ± 1.9e-05 | -2.12e-06 | 0.000886 ± 0.00013 | 0.000891 ± 2.4e-05 | 59,49,54 | 7.05e-06 |
| E[λ75] | bias | 0.007 | 0.9873 ± 0.014 | 0.857 ± 0.14 | 0.00683 | 7.2e-05 ± 2.3e-05 | 1.92e-05 | 0.00601 ± 0.00074 | 0.00699 ± 5.3e-05 | 59,49,54 | 9.72e-06 |
| P(λ75>26.6) | bias | 0.000893 | 1.065 ± 0.025 | 8.5 ± 0.68 | 0.00101 | 0.000115 ± 1.8e-05 | -2.88e-06 | 0.000878 ± 0.00013 | 0.000889 ± 2.4e-05 | 59,49,54 | 6.61e-06 |
| E[λ106] | bias | 0.01072 | 1.007 ± 0.031 | -0.5152 ± 0.26 | 0.01086 | 6.1e-05 ± 6.2e-05 | 0.000573 | 0.01077 ± 0.0014 | 0.01069 ± 0.00018 | 59,112,49 | 8.16e-05 |
| P(λ106>28.13) | bias | 0.000879 | 1.068 ± 0.026 | 8.655 ± 0.7 | 0.001 | 0.000116 ± 1.9e-05 | -3.4e-07 | 0.000873 ± 0.00013 | 0.000875 ± 2.4e-05 | 59,112,49 | 2.75e-06 |
| E[λ112] | bias | 0.00708 | 1.059 ± 0.034 | -2.283 ± 0.32 | 0.00795 | 0.000523 ± 0.00015 | 0.00038 | 0.00858 ± 0.0014 | 0.00705 ± 0.00021 | 112,110,104 | 4.76e-05 |
| P(λ112>28.45) | bias | 0.000879 | 1.068 ± 0.026 | 8.655 ± 0.7 | 0.001 | 0.000116 ± 1.9e-05 | -3.4e-07 | 0.000873 ± 0.00013 | 0.000875 ± 2.4e-05 | 112,110,104 | 2.92e-06 |
| E[λ89] | bias | 0.05541 | 0.9621 ± 0.016 | 0.07694 ± 0.042 | 0.05129 | 3.63e-05 ± 3.9e-05 | 0.000332 | 0.05312 ± 0.0084 | 0.05532 ± 0.00039 | 90,88,85 | 4.58e-05 |
| P(λ89>27.25) | bias | 0.000514 | 1.063 ± 0.031 | 11.19 ± 1 | 0.000581 | 6.62e-05 ± 1.2e-05 | 9.51e-06 | 0.000586 ± 0.00011 | 0.000511 ± 1.7e-05 | 90,88,85 | 6.72e-06 |
| E[λ103] | bias | 0.00686 | 1.078 ± 0.033 | -2.906 ± 0.31 | 0.00797 | 0.000794 ± 0.00017 | 0.000255 | 0.0089 ± 0.0015 | 0.00682 ± 0.00024 | 112,110,104 | 3.59e-05 |
| P(λ103>28) | bias | 0.000937 | 1.047 ± 0.024 | -6.994 ± 0.6 | 0.00103 | 8.59e-05 ± 1.5e-05 | 2.02e-06 | 0.00112 ± 0.00017 | 0.000933 ± 2.5e-05 | 112,110,104 | 1.19e-06 |

## 5. Timing (serial, one thread)

Toy (no OPF): 47.0 s. Delta run: 488 OPF solves (1.9 s), region look-up 1.6 s, sampling 0.1 s, scores and bands (5049 parameters) 109.4 s.

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20264100 / 20264200 | 0 | 0 | 950 | 3.7 s | 1.8 s | 0.1 s | 5.8 s |
| bias | 20264101 / 20264201 | 0 | 0 | 578 | 2.3 s | 1.6 s | 0.1 s | 4.1 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

