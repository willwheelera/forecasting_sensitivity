# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1519 solves; 59 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.579 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.03, 2.25: 0.57, 2.5: 1.00, 2.75: 1.00, 3: 1.00, 3.25: 1.00, 3.5: 1.00, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-19.6 + 8.8 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 2.34, sd 0.338 (floor 0.05). Scan time 46 s (conditional 13 s). Scan solves total 2102.
IS set S (lowest thresholds, at most 11): 3051 (11.25 sd), 6238 (14.06 sd), 7091 (16.88 sd), 6224 (17.34 sd), 5373 (17.81 sd), 5329 (17.81 sd), 5183 (17.81 sd), 6043 (18.28 sd), 5449 (18.28 sd), 5409 (18.28 sd), 7173 (18.28 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 2.34 = mode, scale 0.507 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 2.17 (alpha 0.5), skewt 2.13 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 26 lines, growing per worker to at most 194; 250689 LP solves of which 30530 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 6.2 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ7293] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.0308 ± 0.00015 | 348 ± 0.73 | 110000 | 20261957 | 0.407 | 51653 (43787) | 3.15e+04 | 5.21 | 0.000156 |
| IS skewt | 0.0146 ± 6.8e-05 | 268 ± 0.69 | 110000 | 20261958 | 0.365 | 41939 (37578) | 3.26e+04 | 5.61 | 0.000124 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 5000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_7293, lmp_up_7293, lmp_dn_7293 in samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Zone mixture (seeds: IS t 20261957, IS skewt 20261958; zone scans default_rng([20261956, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 4000 solves, 92 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| COAST | 227 | 1.66 | 1.12 | -2.9, 0.887 |
| EAST | 197 | 1.44 | 1.15 | -2.62, 0.713 |
| FWEST | 17 | 1.02 | 1.16 | -3.12, 0.332 |
| NCENT | 298 | 2.11 | 0.841 | -4.37, 1.83 |
| NORTH | 98 | 0.65 | 1.06 | -1.91, 0.307 |
| SCENT | 224 | 1.95 | 1.08 | -3.45, 1.05 |
| SOUTH | 25 | 2.3 | 1.24 | -4.65, 0.686 |
| WEST | 75 | 1.99 | 1.21 | -3.9, 0.71 |

IS t: P(shed) 0.0308 ± 0.00015 (stage 2 only: 0.0309 ± 0.00015); pilot shed hits 2585 of 11000; share of P(shed) with common score s < 1.75: 0.053 ± 0.0019; shed samples from nominal p: 339. Total solves 116102 = 110000 sampling (11000 pilot) + 2102 prod scans + 4000 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.091 | 0.132 | 402 |
| common | 2.34 | 0.507 | 0.250 | 0.597 | 0.562 | 43787 |
| zone COAST | 1.66 | 1.12 | 0.031 | 0.047 | 0.046 | 1267 |
| zone EAST | 1.44 | 1.15 | 0.031 | 0.034 | 0.034 | 514 |
| zone FWEST | 1.02 | 1.16 | 0.031 | 0.025 | 0.026 | 112 |
| zone NCENT | 2.11 | 0.841 | 0.031 | 0.073 | 0.069 | 3036 |
| zone NORTH | 0.65 | 1.06 | 0.031 | 0.026 | 0.027 | 131 |
| zone SCENT | 1.95 | 1.08 | 0.031 | 0.046 | 0.045 | 1275 |
| zone SOUTH | 2.3 | 1.24 | 0.031 | 0.029 | 0.029 | 398 |
| zone WEST | 1.99 | 1.21 | 0.031 | 0.031 | 0.031 | 392 |

IS skewt: P(shed) 0.0146 ± 6.8e-05 (stage 2 only: 0.0146 ± 6.9e-05); pilot shed hits 1852 of 11000; share of P(shed) with common score s < 1.75: 0.00176 ± 0.00034; shed samples from nominal p: 158. Total solves 116102 = 110000 sampling (11000 pilot) + 2102 prod scans + 4000 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.060 | 0.104 | 159 |
| common | 2.34 | 0.507 | 0.250 | 0.671 | 0.629 | 37578 |
| zone COAST | 1.66 | 1.12 | 0.031 | 0.035 | 0.035 | 593 |
| zone EAST | 1.44 | 1.15 | 0.031 | 0.030 | 0.030 | 306 |
| zone FWEST | 1.02 | 1.16 | 0.031 | 0.023 | 0.024 | 50 |
| zone NCENT | 2.11 | 0.841 | 0.031 | 0.064 | 0.060 | 1910 |
| zone NORTH | 0.65 | 1.06 | 0.031 | 0.024 | 0.024 | 54 |
| zone SCENT | 1.95 | 1.08 | 0.031 | 0.039 | 0.038 | 712 |
| zone SOUTH | 2.3 | 1.24 | 0.031 | 0.026 | 0.027 | 182 |
| zone WEST | 1.99 | 1.21 | 0.031 | 0.028 | 0.029 | 237 |

Timing (6 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 26.0 | 421.6 | 261 | 18.7 | 7.97 | 136644 | 26516 | 194 | 0.0 |
| IS skewt | 26.7 | 295.0 | 373 | 12.6 | 6.07 | 114045 | 4014 | 115 | 0.0 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS t 18.7 ms incl. 0 such solves; IS skewt 12.6 ms incl. 0 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.
