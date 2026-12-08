# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35). Bias model: tracked (Cov(b) = Δ_b² C). Seeds (np.random.default_rng): delta run 20261140; toy 20261150 (samples), 20261151 (closed-form θ draws), 20261152 / 20261153 (toy nested θ / x); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20261440+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 100 θ draws × R = 1,000 samples per variant.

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
| bias b_i (μ_i = b_i sd_i, sd units) | 99 | 0.240 ± nan | Cov(b) = Δ_b² C (base error correlation) | operator tracking the bias (curve + 30-day EWMA), NYCA own Δ at constant scale (results/nyiso_bias_tracking/summary.md) | bias errors correlate like the hourly errors (same source, per-pair ratio about 1.0–1.1) | Δ 0.164, Cov Δ² D C D |
| spread log s_i | 99 | 0.111 ± 0.018 | 0.308 ± 0.192 (equicorrelated) | tracking error of log s, ewma 60, target (i), zones pooled (results/nyiso_spread_tracking delta.parquet) | pooled rbar, same; pair correlations show no distance or size dependence | Δ_s 0.11, r 0.30 |
| correlation, Fisher z_ij (i < j) | 4851 | Δ_z = 0.118 ± 0.011 (scaled: δρ sd 0.0007 to 0.0334) | 0.328 ± 0.071 between pairs (shared factor) | tracking error of zone-pair Fisher z, curve+ewma 90, target (i) (rho_delta.parquet; 0.102 in correlation units) | rbar, same | Δ_z 0.118, c 0.33 |

Assumptions and mismatches:

- Spread is log s_i (draws s = exp(δ)); at θ0 its score equals that of the multiplier s.
- ρ: δz_ij = Δ_z,ij (sqrt(1 − c) e_ij + sqrt(c) f), f shared by all pairs; draws ρ = tanh(atanh ρ0 + δz), the delta method uses δρ = (1 − ρ0²) δz.
- Bus-pair transfer of Δ_z (zone pairs have ρ about 0.3–0.6, bus pairs about 0.03): 'scaled' multiplies Δ_z by a_i a_j (the change attenuates with bus size like ρ itself); 'same' keeps Δ_z on every bus pair. Main run: scaled; B under the other is the rho_alt row. Under 'same' no draw is positive definite (the 4851 independent parts, sd about 0.1 each, alone give a random matrix with spectral radius near 2), so it cannot be nested and is reported by the delta method only.
- Spread–ρ cross term: results/nyiso_spread_tracking keeps only its NYCA aggregate (gap_linear.parquet, 'cross'), not the per-pair covariances of the spread and Fisher-z tracking errors (the joint Σ is not saved), so the run has spread and ρ independent. In the NYCA linearisation the cross term is 0.00255 of the 0.01157 total Δ² (22%; summary 'Closing the NYCA spread gap').
- Groups independent of each other (the NYISO b – log s correlation −0.46 is ignored).
- θ draws are Gaussian, rejected and redrawn if any s_i ≤ 0 or the correlation matrix is not positive definite.

Total bias t = Σ_i b_i sd_i (MW): exact sd 30.20 MW; over the total-load error sd 125.81 MW that is 0.2400 (= Δ_b = 0.240, as it must be when Cov(b) = Δ_b² C).

## 2b. Implied uncertainty of the total-load log sd

δ log sd_T from the spread and ρ changes, linearised (exact under Σ_θ) and from θ draws (sd of log sd_T(θ) − log sd_T(θ0), no positive-definiteness rejection; fraction PD shown). No spread–ρ cross term. NYCA reference: own Δ_s 0.123 ± 0.033; its linearised parts spread 0.080, ρ 0.051, cross 0.050 (results/nyiso_spread_tracking).

| ρ transfer | part | linearised | from draws | share of Δ² (linearised) | fraction PD |
|---|---|---|---|---|---|
| scaled | spread | 0.0630 | 0.06299 ± 0.001 | 0.63 | 1.00 |
| scaled | rho | 0.0481 | 0.04765 ± 0.00075 | 0.37 | 1.00 |
| scaled | spread+rho | 0.0793 | 0.08265 ± 0.0013 | 1.00 | 1.00 |
| same | spread | 0.0630 | 0.06299 ± 0.001 | 0.01 | 1.00 |
| same | rho | 0.5592 | - | 0.99 | 0.00 |
| same | spread+rho | 0.5628 | - | 1.00 | 0.00 |

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Same base model; f = 1{w·x > c} has closed-form Q(θ) and gradient (`toy_exact`, checked by finite differences in tests/test_case118_nested.py). LR on n = 100,000 samples at θ0. For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | bias | 0.0401 | 0.02071 | 0.02114 | 0.02108 | +1.18 |
| 1{x49 > 1.75 sd49} | spread | 0.0401 | 0.01677 | 0.01735 | 0.01731 | +1.25 |
| 1{x49 > 1.75 sd49} | rho | 0.0401 | 0 | 0.000348 | 0 | -0.19 |
| 1{x49 > 1.75 sd49} | all | 0.0401 | 0.02665 | 0.02735 | 0.02728 | +1.72 |
| 1{Σx > 1.75 sd_T} | bias | 0.0401 | 0.02071 | 0.0205 | 0.02045 | -0.83 |
| 1{Σx > 1.75 sd_T} | spread | 0.0401 | 0.00951 | 0.00922 | 0.00916 | -0.66 |
| 1{Σx > 1.75 sd_T} | rho | 0.0401 | 0.00726 | 0.00711 | 0.0071 | -1.25 |
| 1{Σx > 1.75 sd_T} | all | 0.0401 | 0.02392 | 0.02358 | 0.02351 | -1.19 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 100 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | 0.02852 ± 0.00042 | 0.02655 ± 0.0028 | 0.02652 ± 0.0027 | 0.02665 | +0.0070 | 0.01 |
| 1{Σx > 1.75 sd_T} | 0.02558 ± 0.00035 | 0.02272 ± 0.0019 | 0.02444 ± 0.0016 | 0.02392 | +0.0063 | 0.82 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 169 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 100 × 1,000 = 100,000 samples, 267 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 28.99 ± 0.011 | 3.329 | 0.7093 | 0.7086 ± 0.0026 | 0.7739 ± 0.065 | 0.7247 ± 0.021 | -1.0 / -0.8 | 22 | 19 | 21 |
| P(λ49>35) | 0.04098 ± 0.00063 | 0.1982 | 0.024 | 0.02392 ± 0.00035 | 0.02939 ± 0.0034 | 0.02796 ± 0.0022 | -1.4 / -1.7 | 69 | 45 | 50 |

Total bias over the 100 'all' draws: sample sd 32.4 MW against exact 30.2 MW; corr(Q̄_b, t_b): E[λ49] 0.95, P(λ49>35) 0.83.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.7093 | 0.7086 ± 0.0026 | 0.00 | 0.7739 ± 0.065 | 0.7247 ± 0.021 | -1.0 |
| E[λ49] | bias | 0.7062 | 0.7057 ± 0.0025 | 0.00 | 0.7558 ± 0.053 | 0.7118 ± 0.019 | -0.9 |
| E[λ49] | spread | 0.05208 | 0.04931 ± 0.0092 | 0.10 | 0.04406 ± 0.017 | - | +0.3 |
| E[λ49] | rho | 0.04098 | 0.0406 ± 0.0012 | 0.02 | 0.084 ± 0.017 | - | -1.9 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.4839 | 0.4778 ± 0.022 | 0.03 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.03651 | 0.03241 ± 0.0036 | 0.21 | - | - | - |
| P(λ49>35) | all | 0.024 | 0.02392 ± 0.00035 | 0.01 | 0.02939 ± 0.0034 | 0.02796 ± 0.0022 | -1.4 |
| P(λ49>35) | bias | 0.02123 | 0.02117 ± 0.00032 | 0.01 | 0.0279 ± 0.0031 | 0.02639 ± 0.0019 | -1.9 |
| P(λ49>35) | spread | 0.00911 | 0.00905 ± 0.00055 | 0.01 | 0.01025 ± 0.0011 | - | -1.0 |
| P(λ49>35) | rho | 0.0065 | 0.00649 ± 0.00012 | 0.00 | 0.00734 ± 0.00095 | - | -0.8 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.07551 | 0.07535 ± 0.0021 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00543 | 0.00532 ± 0.00023 | 0.04 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.240, and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.240 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4293 ± 0.0015 | 0.7057 ± 0.0025 | 0.5881 ± 0.0021 | 0.07 | 0.05 |
| P(λ49>35) | 0.01288 ± 0.00019 | 0.02117 ± 0.00032 | 0.01764 ± 0.00026 | 0.43 | 0.25 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.06112 ± 0.079 | 0.6097 | 0.01084 |
| P(λ49>35) | all | 0.0065 ± 0.0031 | 0.000908 | 4.44e-05 |
| E[λ49] | bias | 0.1551 ± 0.077 | 0.5823 | 0.01098 |
| P(λ49>35) | bias | 0.00836 ± 0.0029 | 0.000824 | 4.61e-05 |
| E[λ49] | spread | 0.01796 ± 0.016 | 0.01311 | 0.01117 |
| P(λ49>35) | spread | 0.00105 ± 0.0014 | 0.000145 | 4.02e-05 |
| E[λ49] | rho | 0.01447 ± 0.017 | 0.01814 | 0.01108 |
| P(λ49>35) | rho | -0.00024 ± 0.0011 | 9.29e-05 | 3.9e-05 |

## 5. Timing (serial, one thread)

Toy (no OPF): 13.3 s. Delta run: 169 OPF solves (0.7 s), region look-up 1.1 s, sampling 0.1 s, scores and bands (5049 parameters) 21.3 s.

| nested variant | seeds θ / x | rejected draws | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|
| all | 20261240 / 20261340 | 0 | 267 | 1.2 s | 1.7 s | 0.1 s | 3.3 s |
| bias | 20261241 / 20261341 | 0 | 200 | 0.9 s | 1.5 s | 0.1 s | 2.8 s |
| spread | 20261242 / 20261342 | 0 | 233 | 1.1 s | 1.6 s | 0.1 s | 3.0 s |
| rho | 20261243 / 20261343 | 0 | 162 | 0.8 s | 1.4 s | 0.1 s | 2.5 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables.

