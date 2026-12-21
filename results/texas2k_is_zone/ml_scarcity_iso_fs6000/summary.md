# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1255 solves; 15 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 1.16 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.00, 2.25: 0.00, 2.5: 0.00, 2.75: 0.00, 3: 0.03, 3.25: 0.03, 3.5: 0.10, 3.75: 0.47, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-16.4 + 4.43 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 3.69, sd 0.317 (floor 0.05). Scan time 217 s (conditional 58 s). Scan solves total 1838.
IS set S (lowest thresholds, at most 11): 3051 (11.25 sd), 5409 (18.28 sd), 7074 (18.75 sd), 7173 (18.75 sd), 5287 (21.56 sd), 5183 (21.56 sd), 6043 (22.03 sd), 3030 (23.44 sd), 7069 (23.44 sd), 7044 (23.44 sd), 6224 (23.91 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 3.69 = mode, scale 0.475 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): skewt 4.02 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 38 lines, growing per worker to at most 209; 159794 LP solves of which 59663 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 17.3 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ7293] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 0.000162 ± 1.2e-06 | 198 ± 1.2 | 100000 | 20261958 | 0.198 | 33603 (24032) | 1.59e+04 | 7.74 | 0.00193 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 5000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_7293, lmp_up_7293, lmp_dn_7293 in samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Zone mixture (seeds: IS t 20261957, IS skewt 20261958; zone scans default_rng([20261956, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 4000 solves, 666 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| COAST | 99 | 3.74 | 0.823 | -8.04, 1.65 |
| EAST | 67 | 2.84 | 1.09 | -5.36, 0.987 |
| FWEST | 0 | nan | nan | nan, nan |
| NCENT | 191 | 3.63 | 0.541 | -12.7, 3.41 |
| NORTH | 9 | 1.34 | 1.22 | -3.69, 0.388 |
| SCENT | 83 | 4.2 | 0.726 | -10, 1.98 |
| SOUTH | 0 | nan | nan | nan, nan |
| WEST | 0 | nan | nan | nan, nan |

IS skewt: P(shed) 0.000162 ± 1.2e-06 (stage 2 only: 0.000162 ± 1.2e-06); pilot shed hits 1389 of 10000; share of P(shed) with common score s < 1.75: 0.00036 ± 0.00012; shed samples from nominal p: 0. Total solves 105838 = 100000 sampling (10000 pilot) + 1838 prod scans + 4000 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.021 | 0.069 | 1 |
| common | 3.69 | 0.475 | 0.250 | 0.593 | 0.559 | 24032 |
| zone COAST | 3.74 | 0.823 | 0.050 | 0.030 | 0.032 | 430 |
| zone EAST | 2.84 | 1.09 | 0.050 | 0.028 | 0.031 | 116 |
| zone NCENT | 3.63 | 0.541 | 0.050 | 0.276 | 0.254 | 8490 |
| zone NORTH | 1.34 | 1.22 | 0.050 | 0.021 | 0.024 | 5 |
| zone SCENT | 4.2 | 0.726 | 0.050 | 0.030 | 0.032 | 529 |

Timing (8 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 23.5 | 2989.1 | 33.5 | 204 | 83.9 | 159794 | 59663 | 209 | 0.0 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS skewt 204 ms incl. 0 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.
