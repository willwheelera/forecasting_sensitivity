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
| bias b_i (μ_i = b_i sd_i, sd units) | 99 | 0.164 ± 0.024 | Cov(b) = Δ_b² C (base error correlation) | operator tracking the bias (curve + 30-day EWMA), NYCA own Δ at constant scale (results/nyiso_bias_tracking/summary.md) | bias errors correlate like the hourly errors (same source, per-pair ratio about 1.0–1.1) | Δ 0.164, Cov Δ² D C D |
| spread s_i (multiplier on sd_i, base 1) | 99 | 0.146 ± 0.031 | 0.340 ± 0.062 | one-year change sd of log s, same | same, log s | Δ 0.15, r 0.34 |
| correlation ρ_ij (i < j) | 4851 | 0.112 ± 0.012 × a_i a_j (0.0007 to 0.0337) | 0 (independent pairs) | one-year change sd of zone-pair ρ | assumed | Δ 0.11 a_i a_j, independent |

Δ sources: results/nyiso_params/step_sizes.parquet (grouping month, block all, unit pooled); r: departure_corr.parquet (kind zones). case118_sensitivity.py takes the same values rounded (0.34, 0.15, 0.11) from notes/slides.tex. Mismatches and assumptions:

- Δ_s: the source is the change in log s (0.146); used as the sd of the multiplier s, equal to first order at s = 1. The prompt's 0.15 is the rounded value.
- r for bias and spread: the source is the between-zone correlation of month-year *departures* from the seasonal curve, not of one-year *changes*, which nyiso_params does not give (as case118_sensitivity already notes).
- Δ_ρ: measured on NYISO zone pairs, whose own a_i a_j is 0.66 to 0.92; scaling it by the bus a_i a_j (0.0060 to 0.301) assumes the change attenuates like the correlation itself (assumption, not measured).
- ρ pair changes independent: an assumption. nyiso_params reports a mean between-pair correlation of annual-mean ρ departures of 0.60 (departure_corr.parquet, annual_units, rho), so NYISO ρ changes are far from independent between pairs; with r_ρ = 0.6 the ρ group would add 0.6 (Σ g_j)² instead of ~0.
- Groups independent of each other (the NYISO b – log s correlation −0.46 is ignored).
- θ draws are Gaussian, rejected and redrawn if any s_i ≤ 0 or the correlation matrix is not positive definite.

Total bias t = Σ_i b_i sd_i (MW): exact sd 20.63 MW; over the total-load error sd 125.81 MW that is 0.1640 (= Δ_b = 0.164, as it must be when Cov(b) = Δ_b² C).

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Same base model; f = 1{w·x > c} has closed-form Q(θ) and gradient (`toy_exact`, checked by finite differences in tests/test_case118_nested.py). LR on n = 100,000 samples at θ0. For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | bias | 0.0401 | 0.01415 | 0.01445 | 0.01441 | +1.18 |
| 1{x49 > 1.75 sd49} | spread | 0.0401 | 0.02199 | 0.02279 | 0.02275 | +1.26 |
| 1{x49 > 1.75 sd49} | rho | 0.0401 | 0 | 0.000404 | 5.3e-05 | +0.23 |
| 1{x49 > 1.75 sd49} | all | 0.0401 | 0.02615 | 0.02699 | 0.02693 | +1.50 |
| 1{Σx > 1.75 sd_T} | bias | 0.0401 | 0.01415 | 0.01401 | 0.01397 | -0.83 |
| 1{Σx > 1.75 sd_T} | spread | 0.0401 | 0.01308 | 0.01267 | 0.0126 | -0.65 |
| 1{Σx > 1.75 sd_T} | rho | 0.0401 | 0.000312 | 0.000495 | 0.000326 | +0.68 |
| 1{Σx > 1.75 sd_T} | all | 0.0401 | 0.01927 | 0.01889 | 0.01882 | -0.87 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 100 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | 0.02575 ± 0.00031 | 0.03088 ± 0.0027 | 0.03088 ± 0.0027 | 0.02615 | +0.0033 | 0.14 |
| 1{Σx > 1.75 sd_T} | 0.01957 ± 0.00025 | 0.02008 ± 0.0024 | 0.01988 ± 0.0021 | 0.01927 | +0.0026 | 0.67 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 169 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 100 × 1,000 = 100,000 samples, 241 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 28.99 ± 0.011 | 3.329 | 0.4878 | 0.4869 ± 0.0024 | 0.5042 ± 0.043 | 0.4747 ± 0.017 | -0.4 / +0.7 | 47 | 44 | 49 |
| P(λ49>35) | 0.04098 ± 0.00063 | 0.1982 | 0.01915 | 0.01907 ± 0.00053 | 0.02115 ± 0.0019 | 0.02037 ± 0.0013 | -1.0 / -0.9 | 1.1e+02 | 88 | 95 |

Total bias over the 100 'all' draws: sample sd 22.1 MW against exact 20.6 MW; corr(Q̄_b, t_b): E[λ49] 0.92, P(λ49>35) 0.72.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.4878 | 0.4869 ± 0.0024 | 0.00 | 0.5042 ± 0.043 | 0.4747 ± 0.017 | -0.4 |
| E[λ49] | bias | 0.4825 | 0.4822 ± 0.0017 | 0.00 | 0.5198 ± 0.036 | 0.4894 ± 0.014 | -1.0 |
| E[λ49] | spread | 0.07096 | 0.06746 ± 0.013 | 0.10 | 0.06622 ± 0.013 | - | +0.1 |
| E[λ49] | rho | 0.00681 | 0.00254 ± 0.0005 | 0.86 | 0.05787 ± 0.021 | - | -1.4 |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.04788 | 0.04249 ± 0.0048 | 0.21 | - | - | - |
| P(λ49>35) | all | 0.01915 | 0.01907 ± 0.00053 | 0.01 | 0.02115 ± 0.0019 | 0.02037 ± 0.0013 | -1.0 |
| P(λ49>35) | bias | 0.01451 | 0.01447 ± 0.00022 | 0.01 | 0.01766 ± 0.0018 | 0.01667 ± 0.0011 | -1.6 |
| P(λ49>35) | spread | 0.0125 | 0.01242 ± 0.00077 | 0.01 | 0.01353 ± 0.0012 | - | -0.8 |
| P(λ49>35) | rho | 0.000546 | 0.000392 ± 2e-05 | 0.48 | 0.00251 ± 0.0015 | - | -0.8 |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00712 | 0.00698 ± 0.0003 | 0.04 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.164, and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.164 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4293 ± 0.0015 | 0.4822 ± 0.0017 | 0.5881 ± 0.0021 | 0.14 | 0.09 |
| P(λ49>35) | 0.01288 ± 0.00019 | 0.01447 ± 0.00022 | 0.01764 ± 0.00026 | 0.86 | 0.48 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.00438 ± 0.053 | 0.2652 | 0.01093 |
| P(λ49>35) | all | 0.00197 ± 0.0023 | 0.000488 | 4.07e-05 |
| E[λ49] | bias | 0.1083 ± 0.054 | 0.2813 | 0.01111 |
| P(λ49>35) | bias | 0.00499 ± 0.002 | 0.000355 | 4.35e-05 |
| E[λ49] | spread | 0.01266 ± 0.016 | 0.0155 | 0.01112 |
| P(λ49>35) | spread | 0.00041 ± 0.0016 | 0.000223 | 3.95e-05 |
| E[λ49] | rho | 0.01158 ± 0.016 | 0.01442 | 0.01107 |
| P(λ49>35) | rho | -0.0004 ± 0.00092 | 4.52e-05 | 3.89e-05 |

## 5. Timing (serial, one thread)

Toy (no OPF): 11.1 s. Delta run: 169 OPF solves (0.6 s), region look-up 1.0 s, sampling 0.1 s, scores and bands (5049 parameters) 9.5 s.

| nested variant | seeds θ / x | rejected draws | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|
| all | 20261240 / 20261340 | 0 | 241 | 0.9 s | 1.4 s | 0.1 s | 2.7 s |
| bias | 20261241 / 20261341 | 0 | 196 | 0.7 s | 1.3 s | 0.1 s | 2.3 s |
| spread | 20261242 / 20261342 | 0 | 271 | 1.0 s | 1.5 s | 0.1 s | 2.8 s |
| rho | 20261243 / 20261343 | 0 | 162 | 0.6 s | 1.2 s | 0.1 s | 2.1 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables.

