# Delta-method band against nested sampling, PGLib IEEE 118-bus, Gaussian errors

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW), all 99 loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: E[λ49], P(λ49>35), E[(λ49-35)+], E[(λ10-30)+]. Bias model: tracked (Cov(b) = Δ_b² C), Δ_b = 0.2988 (nyiso_param_table/tracking.parquet, 'b, zones pooled', se 0.0209). Seeds (np.random.default_rng): delta run 20261140; toy 20261150 (samples), 20261151 (closed-form θ draws), 20261152 / 20261153 (toy nested θ / x), 20261154 (toy control-variate bootstrap); nested θ draws and inner samples per variant in the timing table; control-variate bootstrap 20261440+v (v = variant index, 2000 replicates). Budgets: delta run n = 100,000 samples at θ0; nested B = 100 θ draws × R = 1,000 samples per variant.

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
| bias b_i (μ_i = b_i sd_i, sd units) | 99 | 0.299 ± 0.021 | Cov(b) = Δ_b² C (base error correlation) | single-hour tracking error of the bias, zones pooled, in the hour's sd (NY/Texas grid-case value): nyiso_param_table/tracking.parquet, 'b, zones pooled', se 0.0209 | bias errors correlate like the hourly errors (same source, per-pair ratio about 1.0–1.1) | Cov Δ² D C D |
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
| scaled | spread | 0.0545 | 0.05452 ± 0.00086 | 0.68 | 1.00 |
| scaled | rho | 0.0378 | 0.03732 ± 0.00059 | 0.32 | 1.00 |
| scaled | spread+rho | 0.0664 | 0.06878 ± 0.0011 | 1.00 | 1.00 |
| same | spread | 0.0545 | 0.05452 ± 0.00086 | 0.01 | 1.00 |
| same | rho | 0.5540 | - | 0.99 | 0.00 |
| same | spread+rho | 0.5567 | - | 1.00 | 0.00 |

## 3. Toy check (no OPF): noise correction and nested estimator against closed forms

Same base model; f = 1{w·x > c} has closed-form Q(θ) and gradient (`toy_exact`, checked by finite differences in tests/test_case118_nested.py). LR on n = 100,000 samples at θ0. For the bus-49 marginal the true gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. z = (B² − B_exact²)/se(B²).

| statistic | group | Q | B exact | B naive | B corrected | z |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | bias | 0.0401 | 0.02578 | 0.02633 | 0.02626 | +1.21 |
| 1{x49 > 1.75 sd49} | spread | 0.0401 | 0.02707 | 0.02761 | 0.02756 | +1.01 |
| 1{x49 > 1.75 sd49} | rho | 0.0401 | 0 | 0.000271 | 0 | -0.01 |
| 1{x49 > 1.75 sd49} | all | 0.0401 | 0.03738 | 0.03815 | 0.03806 | +1.12 |
| 1{Σx > 1.75 sd_T} | bias | 0.0401 | 0.02578 | 0.02553 | 0.02546 | -0.83 |
| 1{Σx > 1.75 sd_T} | spread | 0.0401 | 0.00823 | 0.00808 | 0.0079 | -0.76 |
| 1{Σx > 1.75 sd_T} | rho | 0.0401 | 0.00571 | 0.0056 | 0.0056 | -1.21 |
| 1{Σx > 1.75 sd_T} | all | 0.0401 | 0.02766 | 0.02735 | 0.02724 | -0.97 |

σ_I for the toy: closed form over 4,000 θ draws (rejected 0), nested estimate B = 100 × R = 1,000 (rejected 0), and the exact delta-method B.

σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.

| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |
|---|---|---|---|---|---|---|
| 1{x49 > 1.75 sd49} | 0.04056 ± 0.00062 | 0.03824 ± 0.004 | 0.0382 ± 0.0039 | 0.03738 | +0.0120 | -0.04 |
| 1{Σx > 1.75 sd_T} | 0.03194 ± 0.0005 | 0.02741 ± 0.0027 | 0.02964 ± 0.0021 | 0.02766 | +0.0107 | 0.88 |

## 4. Delta method against nested sampling (all parameters)

Q, σ_Q (per-sample sd) at θ0 from the delta run (100,000 samples, 423 OPF solves). B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. Nested: 100 × 1,000 = 100,000 samples, 978 OPF solves. n* = (σ_Q / band)². ± = se. z = (B² − σ_I²) / se.

| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | n* nested | n* nested CV |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 29.03 ± 0.011 | 3.386 | 0.8979 | 0.8969 ± 0.0032 | 0.9635 ± 0.08 | 0.9004 ± 0.025 | -0.8 / -0.1 | 14 | 12 | 14 |
| P(λ49>35) | 0.04832 ± 0.00068 | 0.2144 | 0.03205 | 0.03193 ± 0.00046 | 0.04202 ± 0.0055 | 0.03979 ± 0.0034 | -1.6 / -2.1 | 45 | 26 | 29 |
| E[(λ49-35)+] | 0.04737 ± 0.00066 | 0.2102 | 0.03142 | 0.03131 ± 0.00045 | 0.04119 ± 0.0054 | 0.039 ± 0.0034 | -1.6 / -2.0 | 45 | 26 | 29 |
| E[(λ10-30)+] | 0.02462 ± 0.00035 | 0.1094 | 0.01634 | 0.01628 ± 0.00023 | 0.02149 ± 0.0028 | 0.02035 ± 0.0017 | -1.6 / -2.1 | 45 | 26 | 29 |

Total bias over the 100 'all' draws: sample sd 42.4 MW against exact 39.4 MW; corr(Q̄_b, t_b): E[λ49] 0.96, P(λ49>35) 0.86, E[(λ49-35)+] 0.86, E[(λ10-30)+] 0.86.

**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².

| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |
|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8979 | 0.8969 ± 0.0032 | 0.00 | 0.9635 ± 0.08 | 0.9004 ± 0.025 | -0.8 |
| E[λ49] | bias | 0.8955 | 0.895 ± 0.0032 | 0.00 | 0.9431 ± 0.065 | 0.8891 ± 0.023 | -0.7 |
| E[λ49] | spread | 0.05565 | 0.04835 ± 0.0067 | 0.25 | 0.02878 ± 0.025 | - | +1.0 |
| E[λ49] | rho | 0.03313 | 0.03284 ± 0.00092 | 0.02 | 0.07846 ± 0.018 | - | -1.8 |
| E[λ49] | rho, other bus-pair transfer (same; delta only) | 0.4913 | 0.4854 ± 0.021 | 0.02 | - | - | - |
| E[λ49] | spread, Cov(s) = Δ_s² C (comparison) | 0.05785 | 0.05086 ± 0.0055 | 0.23 | - | - | - |
| P(λ49>35) | all | 0.03205 | 0.03193 ± 0.00046 | 0.01 | 0.04202 ± 0.0055 | 0.03979 ± 0.0034 | -1.6 |
| P(λ49>35) | bias | 0.03018 | 0.03011 ± 0.00041 | 0.00 | 0.03919 ± 0.0042 | 0.03713 ± 0.0026 | -1.9 |
| P(λ49>35) | spread | 0.00923 | 0.00905 ± 0.00046 | 0.04 | 0.01015 ± 0.0012 | - | -0.8 |
| P(λ49>35) | rho | 0.00559 | 0.00558 ± 9.8e-05 | 0.00 | 0.00646 ± 0.001 | - | -0.8 |
| P(λ49>35) | rho, other bus-pair transfer (same; delta only) | 0.08191 | 0.08176 ± 0.002 | 0.00 | - | - | - |
| P(λ49>35) | spread, Cov(s) = Δ_s² C (comparison) | 0.00911 | 0.00893 ± 0.00038 | 0.04 | - | - | - |
| E[(λ49-35)+] | all | 0.03142 | 0.03131 ± 0.00045 | 0.01 | 0.04119 ± 0.0054 | 0.039 ± 0.0034 | -1.6 |
| E[(λ49-35)+] | bias | 0.02959 | 0.02952 ± 0.0004 | 0.00 | 0.03843 ± 0.0041 | 0.03641 ± 0.0025 | -1.9 |
| E[(λ49-35)+] | spread | 0.00904 | 0.00886 ± 0.00045 | 0.04 | 0.00993 ± 0.0012 | - | -0.8 |
| E[(λ49-35)+] | rho | 0.00549 | 0.00548 ± 9.6e-05 | 0.00 | 0.00633 ± 0.00098 | - | -0.8 |
| E[(λ49-35)+] | rho, other bus-pair transfer (same; delta only) | 0.08035 | 0.0802 ± 0.002 | 0.00 | - | - | - |
| E[(λ49-35)+] | spread, Cov(s) = Δ_s² C (comparison) | 0.00893 | 0.00875 ± 0.00037 | 0.04 | - | - | - |
| E[(λ10-30)+] | all | 0.01634 | 0.01628 ± 0.00023 | 0.01 | 0.02149 ± 0.0028 | 0.02035 ± 0.0017 | -1.6 |
| E[(λ10-30)+] | bias | 0.01538 | 0.01534 ± 0.00021 | 0.00 | 0.02005 ± 0.0021 | 0.019 ± 0.0013 | -1.9 |
| E[(λ10-30)+] | spread | 0.00474 | 0.00464 ± 0.00024 | 0.04 | 0.00536 ± 0.00068 | - | -0.9 |
| E[(λ10-30)+] | rho | 0.00285 | 0.00284 ± 5e-05 | 0.00 | 0.0033 ± 0.00051 | - | -0.8 |
| E[(λ10-30)+] | rho, other bus-pair transfer (same; delta only) | 0.0417 | 0.04162 ± 0.001 | 0.00 | - | - | - |
| E[(λ10-30)+] | spread, Cov(s) = Δ_s² C (comparison) | 0.00466 | 0.00457 ± 0.00019 | 0.04 | - | - | - |

Bias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = 0.299 (covariance kept: Cov(b) = Δ_b² C, only the scale Δ_b changes), and spread B as a share of bias B:

| Q | bias B at Δ_b = 0.146 | bias B at Δ_b = 0.299 | bias B at Δ_b = 0.200 | spread / bias (equi) | spread / bias (C) |
|---|---|---|---|---|---|
| E[λ49] | 0.4373 ± 0.0015 | 0.895 ± 0.0032 | 0.5991 ± 0.0021 | 0.05 | 0.06 |
| P(λ49>35) | 0.01471 ± 0.0002 | 0.03011 ± 0.00041 | 0.02016 ± 0.00028 | 0.30 | 0.30 |
| E[(λ49-35)+] | 0.01443 ± 0.0002 | 0.02952 ± 0.0004 | 0.01976 ± 0.00027 | 0.30 | 0.30 |
| E[(λ10-30)+] | 0.0075 ± 0.0001 | 0.01534 ± 0.00021 | 0.01027 ± 0.00014 | 0.30 | 0.30 |

**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear band), and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):

| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |
|---|---|---|---|---|
| E[λ49] | all | 0.09335 ± 0.098 | 0.9396 | 0.01116 |
| P(λ49>35) | all | 0.01192 ± 0.0043 | 0.00182 | 5.49e-05 |
| E[(λ49-35)+] | all | 0.01167 ± 0.0042 | 0.00175 | 5.27e-05 |
| E[(λ10-30)+] | all | 0.00619 ± 0.0022 | 0.000476 | 1.45e-05 |
| E[λ49] | bias | 0.1944 ± 0.096 | 0.9006 | 0.01123 |
| P(λ49>35) | bias | 0.01271 ± 0.004 | 0.00159 | 5.58e-05 |
| E[(λ49-35)+] | bias | 0.01245 ± 0.004 | 0.00153 | 5.36e-05 |
| E[(λ10-30)+] | bias | 0.00659 ± 0.0021 | 0.000417 | 1.47e-05 |
| E[λ49] | spread | 0.02961 ± 0.015 | 0.01245 | 0.01163 |
| P(λ49>35) | spread | 0.00221 ± 0.0014 | 0.000151 | 4.79e-05 |
| E[(λ49-35)+] | spread | 0.00215 ± 0.0014 | 0.000145 | 4.6e-05 |
| E[(λ10-30)+] | spread | 0.00124 ± 0.00073 | 4.13e-05 | 1.27e-05 |
| E[λ49] | rho | 0.01311 ± 0.017 | 0.01761 | 0.01145 |
| P(λ49>35) | rho | -0.00057 ± 0.0012 | 8.71e-05 | 4.54e-05 |
| E[(λ49-35)+] | rho | -0.000562 ± 0.0011 | 8.38e-05 | 4.37e-05 |
| E[(λ10-30)+] | rho | -0.000267 ± 0.00059 | 2.27e-05 | 1.19e-05 |

## 4b. Curvature in the total bias

Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² (OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). Var(t) exact.

| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | gap σ_I² − B² | mean shift | c Var(t) |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.02192 ± 0.00066 | 0.0218 ± 0.00067 | 0.02166 | 1.16e-05 ± 9.6e-06 | 0.00114 (0.001) | 0.000647 ± 0.0011 | 0.00641 ± 0.045 | 0.09335 ± 0.098 | 0.01799 ± 0.015 |
| P(λ49>35) | all | 0.000865 ± 5.2e-05 | 0.000819 ± 4.2e-05 | 0.000729 | 4.5e-06 ± 6.1e-07 | 0.000172 (0.094) | 9.73e-05 ± 2.6e-05 | 0.000563 ± 0.00027 | 0.01192 ± 0.0043 | 0.00697 ± 0.00094 |
| E[(λ49-35)+] | all | 0.000848 ± 5.1e-05 | 0.000803 ± 4.2e-05 | 0.000715 | 4.42e-06 ± 6e-07 | 0.000165 (0.095) | 9.36e-05 ± 2.5e-05 | 0.000541 ± 0.00026 | 0.01167 ± 0.0042 | 0.00684 ± 0.00092 |
| E[(λ10-30)+] | all | 0.000442 ± 2.7e-05 | 0.000419 ± 2.2e-05 | 0.000372 | 2.29e-06 ± 3.1e-07 | 4.45e-05 (0.093) | 2.52e-05 ± 6.9e-06 | 0.000149 ± 7.2e-05 | 0.00619 ± 0.0022 | 0.00355 ± 0.00049 |
| E[λ49] | bias | 0.02152 ± 0.0007 | 0.02117 ± 0.00071 | 0.02166 | 2.32e-05 ± 1.2e-05 | 0.00309 (0.003) | 0.00258 ± 0.0027 | -0.01039 ± 0.042 | 0.1944 ± 0.096 | 0.03593 ± 0.019 |
| P(λ49>35) | bias | 0.000859 ± 4.1e-05 | 0.000787 ± 3.2e-05 | 0.000729 | 4.69e-06 ± 5.4e-07 | 0.000126 (0.079) | 0.000106 ± 2.4e-05 | 0.000472 ± 0.00019 | 0.01271 ± 0.004 | 0.00727 ± 0.00084 |
| E[(λ49-35)+] | bias | 0.000842 ± 4e-05 | 0.000772 ± 3.1e-05 | 0.000715 | 4.61e-06 ± 5.3e-07 | 0.000122 (0.080) | 0.000102 ± 2.4e-05 | 0.000454 ± 0.00018 | 0.01245 ± 0.004 | 0.00713 ± 0.00083 |
| E[(λ10-30)+] | bias | 0.00044 ± 2.1e-05 | 0.000403 ± 1.6e-05 | 0.000372 | 2.39e-06 ± 2.8e-07 | 3.29e-05 (0.079) | 2.75e-05 ± 6.4e-06 | 0.000126 ± 4.9e-05 | 0.00659 ± 0.0021 | 0.00371 ± 0.00043 |

Left over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the other first-order source of a gap):

| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |
|---|---|---|---|---|
| E[λ49] | all | 0.00576 ± 0.045 | 0.00939 ± 0.045 | 0.07536 ± 0.099 |
| P(λ49>35) | all | 0.000466 ± 0.00028 | 0.000216 ± 0.00011 | 0.00495 ± 0.0044 |
| E[(λ49-35)+] | all | 0.000447 ± 0.00027 | 0.000207 ± 0.0001 | 0.00483 ± 0.0043 |
| E[(λ10-30)+] | all | 0.000124 ± 7.2e-05 | 5.81e-05 ± 2.8e-05 | 0.00265 ± 0.0023 |
| E[λ49] | bias | -0.01297 ± 0.042 | -0.03275 ± 0.047 | 0.1584 ± 0.097 |
| P(λ49>35) | bias | 0.000366 ± 0.00019 | 0.000136 ± 7.8e-05 | 0.00544 ± 0.0041 |
| E[(λ49-35)+] | bias | 0.000352 ± 0.00019 | 0.00013 ± 7.5e-05 | 0.00532 ± 0.0041 |
| E[(λ10-30)+] | bias | 9.81e-05 ± 5e-05 | 3.76e-05 ± 2.1e-05 | 0.00288 ± 0.0021 |

## 4c. Curvature along the delta method's direction

Per draw the delta method's linear predictor ℓ = Σ_i ∂Q/∂b_i · b_i (+ Σ_i ∂Q/∂log s_i · log s_i for 'all'); Q̄_b regressed on [1, ℓ, ℓ²]. Var(ℓ) exact under Σ_θ. If the delta method were exact: slope 1, no quadratic or residual part. σ_I² (plain nested) ≈ slope part β² Var(ℓ) + quadratic part 2c² Var(ℓ)² + residual (variance the predictor misses, net of within-draw noise). Local: adding the biases (sd units) of the price's three most predictive bus loads (case118_buses selection) with all their squares and products; 'local added' is the further variance they explain.

| Q | variant | Var(ℓ) | β | c | slope part | quadratic part | residual | σ_I² | B² | local buses | local added |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | all | 0.8051 | 0.9662 ± 0.012 | 0.04893 ± 0.0078 | 0.7516 | 0.0031 ± 0.00099 | 0.00285 | 0.9284 ± 0.15 | 0.8044 ± 0.0058 | - | - |
| P(λ49>35) | all | 0.000996 | 1.062 ± 0.03 | 7.539 ± 0.55 | 0.00112 | 0.000113 ± 1.6e-05 | 5.08e-05 | 0.00177 ± 0.00046 | 0.00102 ± 2.9e-05 | - | - |
| E[(λ49-35)+] | all | 0.000957 | 1.061 ± 0.03 | 7.688 ± 0.56 | 0.00108 | 0.000108 ± 1.6e-05 | 4.9e-05 | 0.0017 ± 0.00044 | 0.00098 ± 2.8e-05 | - | - |
| E[(λ10-30)+] | all | 0.000259 | 1.067 ± 0.029 | 14.85 ± 1.1 | 0.000295 | 2.96e-05 ± 4.2e-06 | 1.22e-05 | 0.000462 ± 0.00012 | 0.000265 ± 7.6e-06 | - | - |
| E[λ49] | bias | 0.802 | 0.975 ± 0.012 | 0.039 ± 0.0089 | 0.7624 | 0.00196 ± 0.00089 | 0.00158 | 0.8893 ± 0.12 | 0.801 ± 0.0056 | - | - |
| P(λ49>35) | bias | 0.000911 | 1.06 ± 0.026 | 7.798 ± 0.55 | 0.00102 | 0.000101 ± 1.4e-05 | 9.17e-06 | 0.00154 ± 0.00033 | 0.000907 ± 2.5e-05 | - | - |
| E[(λ49-35)+] | bias | 0.000876 | 1.06 ± 0.026 | 7.962 ± 0.57 | 0.000984 | 9.72e-05 ± 1.4e-05 | 8.79e-06 | 0.00148 ± 0.00032 | 0.000872 ± 2.4e-05 | - | - |
| E[(λ10-30)+] | bias | 0.000236 | 1.065 ± 0.026 | 15.25 ± 1.1 | 0.000268 | 2.6e-05 ± 3.7e-06 | 2.34e-06 | 0.000402 ± 8.6e-05 | 0.000235 ± 6.4e-06 | - | - |

## 5. Timing (serial, one thread)

Toy (no OPF): 45.8 s. Delta run: 423 OPF solves (1.6 s), region look-up 1.5 s, sampling 0.1 s, scores and bands (5049 parameters) 66.5 s.

Region look-up: walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks); nested samples of consecutive θ draws gathered into calls of at least 10,000 samples (draws are split back afterwards; regions do not depend on θ).

| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | sampling | total |
|---|---|---|---|---|---|---|---|---|
| all | 20261240 / 20261340 | 0 | 0 | 978 | 3.8 s | 1.7 s | 0.1 s | 5.8 s |
| bias | 20261241 / 20261341 | 0 | 0 | 572 | 2.2 s | 1.5 s | 0.1 s | 3.9 s |
| spread | 20261242 / 20261342 | 0 | 0 | 798 | 3.0 s | 1.6 s | 0.1 s | 4.8 s |
| rho | 20261243 / 20261343 | 0 | 0 | 425 | 1.6 s | 1.4 s | 0.1 s | 3.3 s |

## Files

`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 (delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the sample order, so for cumulative solves against samples count the solves with sample <= i.

