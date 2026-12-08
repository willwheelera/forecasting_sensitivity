# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35). Bias model: tracked (Cov(b) = Δ_b² C). Seeds (np.random.default_rng): delta run 20261500; toy 20261510 (samples), 20261511 (closed-form θ draws), 20261512 / 20261513 (toy nested θ / x); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20261800+v (v = variant index, 2000 replicates). Budgets: delta run n = 1,000,000 samples at θ0; nested B = 1000 θ draws × R = 1,000 samples per variant.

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

## 2b. Implied uncertainty of the total-load log sd

δ log sd_T from the spread and ρ changes, linearised (exact under Σ_θ) and from θ draws (sd of log sd_T(θ) − log sd_T(θ0), no positive-definiteness rejection; fraction PD shown). No spread–ρ cross term. NYCA reference: own Δ_s 0.123 ± 0.033; its linearised parts spread 0.080, ρ 0.051, cross 0.050 (results/nyiso_spread_tracking).

| ρ transfer | part | linearised | from draws | share of Δ² (linearised) | fraction PD |
|---|---|---|---|---|---|
| scaled | spread | 0.0630 | 0.06206 ± 0.00098 | 0.63 | 1.00 |
| scaled | rho | 0.0481 | 0.04912 ± 0.00078 | 0.37 | 1.00 |
| scaled | spread+rho | 0.0793 | 0.07905 ± 0.0013 | 1.00 | 1.00 |
| same | spread | 0.0630 | 0.06206 ± 0.00098 | 0.01 | 1.00 |
| same | rho | 0.5592 | - | 0.99 | 0.00 |
| same | spread+rho | 0.5628 | - | 1.00 | 0.00 |

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Same base model; f = 1{w·x > c} has closed-form Q(θ) and gradient (`toy_exact`, checked by finite differences in tests/test_case118_nested.py). LR on n = 1,000,000 samples at θ0. For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | bias | 0.0401 | 0.01984 | 0.01983 | 0.01983 | -0.16 |
| 1{x49 > 1.75 sd49} | spread | 0.0401 | 0.01677 | 0.01675 | 0.01675 | -0.18 |
| 1{x49 > 1.75 sd49} | rho | 0.0401 | 0 | 0.000108 | 0 | -0.29 |
| 1{x49 > 1.75 sd49} | all | 0.0401 | 0.02598 | 0.02596 | 0.02596 | -0.24 |
| 1{Σx > 1.75 sd_T} | bias | 0.0401 | 0.01984 | 0.01986 | 0.01985 | +0.08 |
| 1{Σx > 1.75 sd_T} | spread | 0.0401 | 0.00951 | 0.00967 | 0.00966 | +0.82 |
| 1{Σx > 1.75 sd_T} | rho | 0.0401 | 0.00726 | 0.00725 | 0.00725 | -0.25 |
| 1{Σx > 1.75 sd_T} | all | 0.0401 | 0.02317 | 0.02324 | 0.02324 | +0.58 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 1000 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | 0.02771 ± 0.00043 | 0.02649 ± 0.00065 | 0.02636 ± 0.00064 | 0.02598 | +0.0055 | 0.30 |
| 1{Σx > 1.75 sd_T} | 0.02447 ± 0.00038 | 0.02668 ± 0.0009 | 0.02569 ± 0.00069 | 0.02317 | +0.0050 | 0.82 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (1,000,000 samples, 350 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 1000 × 1,000 = 1,000,000 samples, 573 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 28.99 ± 0.0033 | 3.327 | 0.6782 | 0.6781 ± 0.00079 | 0.6496 ± 0.014 | 0.6719 ± 0.0079 | +2.0 / +0.8 | 24 | 26 | 25 |
| P(λ49>35) | 0.04008 ± 0.0002 | 0.1961 | 0.02292 | 0.02291 ± 0.00011 | 0.0241 ± 0.00078 | 0.02472 ± 0.00065 | -1.5 / -2.6 | 73 | 66 | 63 |

Total bias over the 1000 'all' draws: sample sd 27.9 MW against exact 28.9 MW; corr(Q̄_b, t_b): E[λ49] 0.93, P(λ49>35) 0.78.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.6782 | 0.6781 ± 0.00079 | 0.00 | 0.6496 ± 0.014 | 0.6719 ± 0.0079 | +2.0 |
| E[λ49] | bias | 0.6742 | 0.6742 ± 0.00075 | 0.00 | 0.666 ± 0.015 | 0.6667 ± 0.0072 | +0.5 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.4328 | 0.4321 ± 0.0068 | 0.00 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.03538 | 0.03498 ± 0.0011 | 0.02 | - | - | - |
| P(λ49>35) | all | 0.02292 | 0.02291 ± 0.00011 | 0.00 | 0.0241 ± 0.00078 | 0.02472 ± 0.00065 | -1.5 |
| P(λ49>35) | bias | 0.01982 | 0.01981 ± 9.5e-05 | 0.00 | 0.0223 ± 0.00083 | 0.02232 ± 0.00062 | -2.8 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.07065 | 0.07063 ± 0.00063 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00553 | 0.00552 ± 7.3e-05 | 0.00 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.230, and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.230 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4279 ± 0.00048 | 0.6742 ± 0.00075 | 0.5862 ± 0.00065 | 0.09 | 0.05 |
| P(λ49>35) | 0.01258 ± 6e-05 | 0.01981 ± 9.5e-05 | 0.01723 ± 8.2e-05 | 0.49 | 0.28 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.01996 ± 0.021 | 0.4328 | 0.01088 |
| P(λ49>35) | all | 0.00495 ± 0.00081 | 0.000623 | 4.24e-05 |
| E[λ49] | bias | 0.03514 ± 0.022 | 0.4544 | 0.01086 |
| P(λ49>35) | bias | 0.00449 ± 0.00076 | 0.000539 | 4.21e-05 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.02201 ± 0.00027 | 0.02201 ± 0.00027 | 0.02224 | 3.66e-05 ± 7e-06 | 0.00151 (0.003) | 0.00188 ± 0.00072 | -0.00833 ± 0.011 | 0.01996 ± 0.021 | 0.03068 ± 0.0059 |
| P(λ49>35) | all | 0.000703 ± 1.8e-05 | 0.000703 ± 1.7e-05 | 0.000653 | 5.05e-06 ± 4.3e-07 | 2.86e-05 (0.046) | 3.58e-05 ± 6.2e-06 | 8.61e-05 ± 3.3e-05 | 0.00495 ± 0.00081 | 0.00423 ± 0.00036 |
| E[λ49] | bias | 0.02192 ± 0.00025 | 0.02187 ± 0.00025 | 0.02224 | 2.88e-05 ± 6e-06 | 0.00119 (0.003) | 0.00117 ± 0.00049 | -0.01001 ± 0.0097 | 0.03514 ± 0.022 | 0.02416 ± 0.0051 |
| P(λ49>35) | bias | 0.000703 ± 1.2e-05 | 0.000695 ± 1.1e-05 | 0.000653 | 4.65e-06 ± 2.6e-07 | 3.08e-05 (0.057) | 3.03e-05 ± 3.4e-06 | 0.000106 ± 2.8e-05 | 0.00449 ± 0.00076 | 0.00389 ± 0.00022 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | -0.01021 ± 0.011 | -0.00841 ± 0.0098 | -0.01072 ± 0.022 |
| P(λ49>35) | all | 5.04e-05 ± 3.3e-05 | 5.61e-05 ± 1.9e-05 | 0.000727 ± 0.00089 |
| E[λ49] | bias | -0.01118 ± 0.0097 | -0.01341 ± 0.0091 | 0.01099 ± 0.022 |
| P(λ49>35) | bias | 7.55e-05 ± 2.8e-05 | 4.73e-05 ± 1.3e-05 | 0.000603 ± 0.00079 |

## 5. Timing (serial, one thread)

Toy (no OPF): 95.1 s. Delta run: 350 OPF solves (1.4 s), region look-up 10.4 s, sampling 1.4 s, scores and bands (5049 parameters) 169.7 s.

| nested variant | seeds θ / x | rejected draws | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|
| all | 20261600 / 20261700 | 0 | 573 | 2.2 s | 16.6 s | 1.2 s | 21.7 s |
| bias | 20261601 / 20261701 | 0 | 420 | 1.6 s | 14.0 s | 1.2 s | 18.2 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables.

