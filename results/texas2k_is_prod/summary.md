# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1471 solves; 51 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.608 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.30, 2.25: 1.00, 2.5: 1.00, 2.75: 1.00, 3: 1.00, 3.25: 1.00, 3.5: 1.00, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-55.2 + 27.3 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 2.09, sd 0.338 (floor 0.05). Scan time 36 s (conditional 10 s). Scan solves total 2054.
IS set S (lowest thresholds, at most 11): 3051 (12.66 sd), 6238 (14.53 sd), 7091 (17.34 sd), 5329 (18.28 sd), 6224 (18.28 sd), 5183 (18.28 sd), 7173 (18.75 sd), 5373 (18.75 sd), 6043 (19.22 sd), 7074 (19.22 sd), 5449 (19.22 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 2.09 = mode, scale 0.507 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 1.99 (alpha 0.5), skewt 1.98 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262950): 29 lines, growing per worker to at most 1371; 1201171 LP solves of which 1171 re-solves (pilot 5.0 s, not counted); plus 80787 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ7293] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.0395 ± 0.00022 | 481 ± 1.4 | 100000 | 20261951 | 0.591 | 34561 (32534) | 2.51e+04 | 4.64 | 0.000328 |
| IS skewt | 0.021 ± 0.00012 | 356 ± 0.8 | 100000 | 20261952 | 0.584 | 25103 (23956) | 2.22e+04 | 5.12 | 0.00022 |
| plain skewt | 0.0211 ± 0.00014 | 358 ± 1.1 | 1000000 | 20261954 | 1 | 21123 | 2.11e+04 | 1 | 4.73e-05 |

Upper and lower LMP at bus 7293 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS t | 482 ± 1.4 | 390 ± 0.83 | 481 ± 1.4 | 92.4 ± 0.69 | 5516 | 0.346 | 34561 | 103683 | 0 | 0 | 0 |
| IS skewt | 357 ± 0.8 | 299 ± 0.52 | 356 ± 0.8 | 58.1 ± 0.42 | 5078 | 0.251 | 25103 | 75309 | 0 | 0 | 0 |
| plain skewt | 358 ± 1.1 | 299 ± 0.69 | 358 ± 1.1 | 58.6 ± 0.46 | 5078 | 0.0211 | 21123 | 63369 | 0 | 0 | 0 |

Timing (12 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 17.8 | 2893.3 | 34.6 | 61.4 | 32.2 | 100919 | 919 | 298 | 24688.6 |
| IS skewt | 18.2 | 2501.4 | 40 | 82.9 | 43.7 | 100051 | 51 | 1349 | 17575.5 |
| plain skewt | 933.2 | 40540.0 | 24.7 | 82.1 | 318 | 1000201 | 201 | 1371 | 7376.7 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS t 76.7 ms incl. 34561 such solves; IS skewt 92.7 ms incl. 25103 such solves; plain skewt 82.5 ms incl. 21123 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.

## Variance ratio, IS vs plain (equal solves)

Plain skewt: P(shed) = 0.0211 ± 0.00014 from all M = 1000000 plain samples (21123 hits). IS skewt: P(shed) = 0.021 ± 0.00012 from the first N = 100000 IS samples (one OPF solve each). Per-sample variances: plain p(1 - p) with p from the M samples, IS the sample variance of w 1(shed).

- Sampling-only ratio var(plain mean) / var(IS mean) at equal samples = solves: 13.4 ± 0.1.
- Scan included: the IS budget is N + 2054 forecast-scan solves = 102054; at equal total solves the ratio is 13.1 ± 0.1, so IS needs about 1/13 of the plain solves for the same se.
- se: delta method for the plain variance (p from M samples) plus bootstrap of the IS variance (B = 1000, seed 20262201), added in relative variance.
