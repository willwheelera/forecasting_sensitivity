# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1458 solves; 2 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 2.48 sd (13 solves). Conditional common-mode scan (seed 20261905): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.00, 2.25: 0.00, 2.5: 0.00, 2.75: 0.00, 3: 0.00, 3.25: 0.27, 3.5: 0.70, 3.75: 0.93, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-16.9 + 4.95 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 3.44, sd 0.313 (floor 0.05). Scan time 12 s (conditional 4 s). Scan solves total 2041.
IS set S (lowest thresholds, at most 11): 1502 (27.19 sd), 904 (29.06 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 3.44 = mode, scale 0.469 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): skewt 3.66 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 115; 103484 LP solves of which 3457 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 2.4 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ1486] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 0.000751 ± 5.2e-06 | 34.2 ± 0.2 | 100000 | 20261908 | 0.202 | 39556 (27662) | 1.72e+04 | 8.26 | 0.000354 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 2000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_1486, lmp_up_1486, lmp_dn_1486 in samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Zone mixture (seeds: IS t 20261907, IS skewt 20261908; zone scans default_rng([20261906, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 5500 solves, 38 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| CAPITL | 96 | 1.37 | 1.18 | -2.9, 0.546 |
| CENTRL | 32 | 4.57 | 0.772 | -10.3, 1.77 |
| DUNWOD | 189 | 3.37 | 0.679 | -8.75, 2.32 |
| GENESE | 140 | 3.1 | 0.907 | -6.2, 1.43 |
| HUDVL | 171 | 3.05 | 0.858 | -6.33, 1.59 |
| LONGIL | 207 | 3.2 | 0.685 | -8.28, 2.33 |
| MHKVL | 0 | nan | nan | nan, nan |
| MILLWD | 138 | 3.61 | 0.765 | -8.25, 1.87 |
| NORTH | 0 | nan | nan | nan, nan |
| NYC | 216 | 3.35 | 0.547 | -12, 3.49 |
| WEST | 24 | 4.62 | 0.79 | -10.3, 1.71 |

IS skewt: P(shed) 0.000751 ± 5.2e-06 (stage 2 only: 0.000749 ± 5.3e-06); pilot shed hits 1907 of 10000; share of P(shed) with common score s < 2.75: 0.0544 ± 0.0026; shed samples from nominal p: 5. Total solves 107541 = 100000 sampling (10000 pilot) + 2041 prod scans + 5500 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.024 | 0.071 | 4 |
| common | 3.44 | 0.469 | 0.250 | 0.536 | 0.508 | 27662 |
| zone CAPITL | 1.37 | 1.18 | 0.028 | 0.021 | 0.022 | 32 |
| zone CENTRL | 4.57 | 0.772 | 0.028 | 0.021 | 0.021 | 269 |
| zone DUNWOD | 3.37 | 0.679 | 0.028 | 0.065 | 0.061 | 2125 |
| zone GENESE | 3.1 | 0.907 | 0.028 | 0.023 | 0.024 | 191 |
| zone HUDVL | 3.05 | 0.858 | 0.028 | 0.035 | 0.035 | 567 |
| zone LONGIL | 3.2 | 0.685 | 0.028 | 0.081 | 0.075 | 2188 |
| zone MILLWD | 3.61 | 0.765 | 0.028 | 0.040 | 0.039 | 972 |
| zone NYC | 3.35 | 0.547 | 0.028 | 0.134 | 0.123 | 5290 |
| zone WEST | 4.62 | 0.79 | 0.028 | 0.020 | 0.021 | 251 |

Timing (12 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 28.2 | 70.7 | 1.41e+03 | 4.03 | 1.54 | 103484 | 3457 | 115 | 0.0 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS skewt 4.03 ms incl. 0 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.

## Variance ratio, IS vs plain (equal solves; plain variance p(1 - p) with p from the IS run)

IS skewt: P(shed) = 0.000796 ± 5.6e-06 from N = 90000 stage 2 IS samples. Per-sample variance ratio p(1 - p) / var(w 1(shed)) = 280.4 ± 3.4 (bootstrap B = 1000, seed 20262201).

- Total solves 107541 (pilot, forecast scans and zone scans included): ratio at equal total solves 234.6 ± 2.9.
