# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1471 solves; 51 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.608 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.30, 2.25: 1.00, 2.5: 1.00, 2.75: 1.00, 3: 1.00, 3.25: 1.00, 3.5: 1.00, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-55.2 + 27.3 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 2.09, sd 0.338 (floor 0.05). Scan time 47 s (conditional 13 s). Scan solves total 2054.
IS set S (lowest thresholds, at most 11): 3051 (12.66 sd), 6238 (14.53 sd), 7091 (17.34 sd), 5329 (18.28 sd), 6224 (18.28 sd), 5183 (18.28 sd), 7173 (18.75 sd), 5373 (18.75 sd), 6043 (19.22 sd), 7074 (19.22 sd), 5449 (19.22 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 2.09 = mode, scale 0.507 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): skewt 1.98 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 29 lines, growing per worker to at most 1490; 30141 LP solves of which 141 re-solves (pilot 6.2 s, not counted); plus 10322 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ7293] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 0.0214 ± 0.00019 | 357 ± 1.4 | 30000 | 20261958 | 0.408 | 10322 (8726) | 8.97e+03 | 4.96 | 0.000266 |

Upper and lower LMP at bus 7293 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 359 ± 1.4 | 300 ± 1.2 | 357 ± 1.4 | 58.9 ± 0.65 | 5076 | 0.344 | 10322 | 30966 | 0 | 0 | 0 |

## Zone mixture (seeds: IS t 20261957, IS skewt 20261958; zone scans default_rng([20261956, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 4000 solves, 96 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| COAST | 256 | 1.64 | 1.09 | -2.79, 0.96 |
| EAST | 234 | 1.49 | 1.12 | -2.59, 0.814 |
| FWEST | 44 | 0.46 | 1.02 | -2.04, 0.2 |
| NCENT | 308 | 2.03 | 0.845 | -4.17, 1.83 |
| NORTH | 133 | 0.28 | 0.973 | -1.17, 0.173 |
| SCENT | 267 | 1.9 | 1.02 | -3.35, 1.21 |
| SOUTH | 101 | 1.73 | 1.2 | -3.39, 0.669 |
| WEST | 68 | 0.83 | 1.1 | -2.33, 0.343 |

IS skewt: P(shed) 0.0214 ± 0.00019 (stage 2 only: 0.0213 ± 0.00019); pilot shed hits 545 of 3000; share of P(shed) with common score s < 1.75: 0.00181 ± 0.00055; shed samples from nominal p: 62. Total solves 36054 = 30000 sampling (3000 pilot) + 2054 prod scans + 4000 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.074 | 0.117 | 73 |
| common | 2.09 | 0.507 | 0.250 | 0.634 | 0.596 | 8726 |
| zone COAST | 1.64 | 1.09 | 0.031 | 0.040 | 0.039 | 218 |
| zone EAST | 1.49 | 1.12 | 0.031 | 0.035 | 0.035 | 129 |
| zone FWEST | 0.46 | 1.02 | 0.031 | 0.024 | 0.025 | 22 |
| zone NCENT | 2.03 | 0.845 | 0.031 | 0.062 | 0.059 | 577 |
| zone NORTH | 0.28 | 0.973 | 0.031 | 0.024 | 0.025 | 25 |
| zone SCENT | 1.9 | 1.02 | 0.031 | 0.050 | 0.048 | 348 |
| zone SOUTH | 1.73 | 1.2 | 0.031 | 0.032 | 0.032 | 113 |
| zone WEST | 0.83 | 1.1 | 0.031 | 0.025 | 0.026 | 29 |

Timing (4 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 8.0 | 2475.9 | 12.1 | 135 | 144 | 30141 | 141 | 1490 | 4688.8 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS skewt 145 ms incl. 10322 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.
