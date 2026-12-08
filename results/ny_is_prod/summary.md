# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1470 solves; 4 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 1.95 sd (13 solves). Conditional common-mode scan (seed 20261905): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.00, 2.25: 0.00, 2.5: 0.00, 2.75: 0.00, 3: 0.00, 3.25: 0.03, 3.5: 0.33, 3.75: 0.80, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-20.2 + 5.63 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 3.63, sd 0.292 (floor 0.05). Scan time 11 s (conditional 3 s). Scan solves total 2053.
IS set S (lowest thresholds, at most 11): 1502 (23.91 sd), 904 (24.38 sd), 242 (25.31 sd), 903 (29.06 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 3.63 = mode, scale 0.438 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 3.6 (alpha 0.5), skewt 3.83 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 73; 1200209 LP solves of which 209 re-solves (pilot 2.2 s, not counted); plus 60569 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ1486] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.000858 ± 3.1e-05 | 34.4 ± 0.1 | 100000 | 20261901 | 0.499 | 34568 (34522) | 778 | 5.33 | 0.031 |
| IS skewt | 0.000285 ± 3.4e-06 | 33.2 ± 0.1 | 100000 | 20261902 | 0.5 | 25719 (25700) | 6.41e+03 | 5.82 | 0.00307 |
| plain skewt | 0.000282 ± 1.7e-05 | 33.2 ± 0.037 | 1000000 | 20261904 | 1 | 282 | 282 | 1 | 0.00355 |

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS t | 34.4 ± 0.1 | 34.4 ± 0.1 | 34.4 ± 0.1 | 3.28e-07 ± 1.7e-08 | 0.4548 | 0.346 | 34568 | 103704 | 0 | 0 | 0 |
| IS skewt | 33.2 ± 0.1 | 33.2 ± 0.1 | 33.2 ± 0.1 | 1.23e-07 ± 6.6e-09 | 0.2076 | 0.257 | 25719 | 77157 | 0 | 0 | 0 |
| plain skewt | 33.2 ± 0.037 | 33.2 ± 0.037 | 33.2 ± 0.037 | 9.86e-08 ± 2.9e-08 | 0.02764 | 0.000282 | 282 | 846 | 0 | 0 | 0 |

Timing (12 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 22.9 | 471.6 | 212 | 5.29 | 1.93 | 100189 | 189 | 56 | 3998.8 |
| IS skewt | 23.2 | 371.3 | 269 | 6.42 | 2.55 | 100014 | 14 | 70 | 2908.3 |
| plain skewt | 1331.3 | 2155.4 | 464 | 4.06 | 5.87 | 1000006 | 6 | 73 | 18.1 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS t 9.4 ms incl. 34568 such solves; IS skewt 9.35 ms incl. 25719 such solves; plain skewt 4.06 ms incl. 282 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.

## Variance ratio, IS vs plain (equal solves)

Plain skewt: P(shed) = 0.000282 ± 1.7e-05 from all M = 1000000 plain samples (282 hits). IS skewt: P(shed) = 0.000285 ± 3.4e-06 from the first N = 100000 IS samples (one OPF solve each). Per-sample variances: plain p(1 - p) with p from the M samples, IS the sample variance of w 1(shed).

- Sampling-only ratio var(plain mean) / var(IS mean) at equal samples = solves: 237.0 ± 26.4.
- Scan included: the IS budget is N + 2053 forecast-scan solves = 102053; at equal total solves the ratio is 232.3 ± 25.9, so IS needs about 1/232 of the plain solves for the same se.
- se: delta method for the plain variance (p from M samples) plus bootstrap of the IS variance (B = 1000, seed 20262201), added in relative variance.
