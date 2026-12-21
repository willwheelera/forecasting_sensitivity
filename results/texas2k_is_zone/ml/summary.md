# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1519 solves; 59 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.579 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.07, 2.25: 0.90, 2.5: 1.00, 2.75: 1.00, 3: 1.00, 3.25: 1.00, 3.5: 1.00, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-23.8 + 11.1 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 2.25, sd 0.338 (floor 0.05). Scan time 37 s (conditional 10 s). Scan solves total 2102.
IS set S (lowest thresholds, at most 11): 3051 (11.25 sd), 6238 (14.06 sd), 7091 (16.88 sd), 6224 (17.34 sd), 5373 (17.81 sd), 5329 (17.81 sd), 5183 (17.81 sd), 6043 (18.28 sd), 5449 (18.28 sd), 5409 (18.28 sd), 7173 (18.28 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 2.25 = mode, scale 0.507 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): skewt 2.07 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 37 lines, growing per worker to at most 145; 103377 LP solves of which 3343 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 5.5 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ7293] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 0.0181 ± 8.8e-05 | 284 ± 0.68 | 100000 | 20261958 | 0.386 | 37483 (32872) | 2.98e+04 | 4.91 | 0.000132 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 5000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_7293, lmp_up_7293, lmp_dn_7293 in samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Zone mixture (seeds: IS t 20261957, IS skewt 20261958; zone scans default_rng([20261956, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 4000 solves, 78 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| COAST | 242 | 1.68 | 1.1 | -2.9, 0.941 |
| EAST | 209 | 1.32 | 1.13 | -2.4, 0.683 |
| FWEST | 21 | 0.83 | 1.11 | -2.81, 0.288 |
| NCENT | 306 | 2.09 | 0.817 | -4.48, 1.95 |
| NORTH | 108 | 0.63 | 1.05 | -1.83, 0.309 |
| SCENT | 238 | 1.91 | 1.06 | -3.35, 1.08 |
| SOUTH | 30 | 2.05 | 1.25 | -4.25, 0.631 |
| WEST | 86 | 1.88 | 1.21 | -3.68, 0.693 |

IS skewt: P(shed) 0.0181 ± 8.8e-05 (stage 2 only: 0.0181 ± 8.9e-05); pilot shed hits 1734 of 10000; share of P(shed) with common score s < 1.75: 0.00579 ± 0.00067; shed samples from nominal p: 165. Total solves 106102 = 100000 sampling (10000 pilot) + 2102 prod scans + 4000 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.069 | 0.112 | 187 |
| common | 2.25 | 0.507 | 0.250 | 0.650 | 0.610 | 32872 |
| zone COAST | 1.68 | 1.1 | 0.031 | 0.036 | 0.036 | 547 |
| zone EAST | 1.32 | 1.13 | 0.031 | 0.031 | 0.031 | 268 |
| zone FWEST | 0.83 | 1.11 | 0.031 | 0.024 | 0.024 | 49 |
| zone NCENT | 2.09 | 0.817 | 0.031 | 0.070 | 0.066 | 2152 |
| zone NORTH | 0.63 | 1.05 | 0.031 | 0.025 | 0.026 | 65 |
| zone SCENT | 1.91 | 1.06 | 0.031 | 0.042 | 0.041 | 804 |
| zone SOUTH | 2.05 | 1.25 | 0.031 | 0.026 | 0.026 | 152 |
| zone WEST | 1.88 | 1.21 | 0.031 | 0.028 | 0.028 | 222 |

Timing (12 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 22.5 | 277.3 | 361 | 25.5 | 11.1 | 103377 | 3343 | 145 | 0.0 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS skewt 25.5 ms incl. 0 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.

## Variance ratio, IS vs plain (equal solves; plain variance p(1 - p) with p from the IS run)

IS skewt: P(shed) = 0.0192 ± 9.4e-05 from N = 90000 stage 2 IS samples. Per-sample variance ratio p(1 - p) / var(w 1(shed)) = 23.6 ± 0.1 (bootstrap B = 1000, seed 20262201).

- Total solves 106102 (pilot, forecast scans and zone scans included): ratio at equal total solves 20.0 ± 0.1.
