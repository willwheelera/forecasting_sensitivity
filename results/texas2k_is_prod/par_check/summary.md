# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1933 solves; 128 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.557 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.07, 1.5: 0.10, 1.75: 0.67, 2: 1.00, 2.25: 1.00, 2.5: 1.00, 2.75: 1.00, 3: 1.00, 3.25: 1.00, 3.5: 1.00, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-8.81 + 5.32 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 1.82, sd 0.411 (floor 0.05). Scan time 53 s (conditional 14 s). Scan solves total 2516.
IS set S (lowest thresholds, at most 11): 7124 (3.75 sd), 5373 (5.62 sd), 6224 (6.56 sd), 3051 (7.03 sd), 6238 (7.03 sd), 5181 (8.91 sd), 7177 (9.84 sd), 8026 (9.84 sd), 7049 (10.31 sd), 7241 (10.31 sd), 7173 (10.31 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 1.82 = mode, scale 0.616 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 1.86 (alpha 0.5), skewt 1.84 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | E[λ7293] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.0555 ± 0.0016 | 345 ± 2.4 | 5000 | 20261951 | 0.638 | 1508 (1348) | 1.01e+03 | 4.27 | 0.00762 |
| IS skewt | 0.0498 ± 0.0013 | 339 ± 2.4 | 5000 | 20261952 | 0.633 | 1460 (1323) | 1.1e+03 | 3.81 | 0.00539 |
| plain skewt | 0.0504 ± 0.00098 | 341 ± 1.3 | 50000 | 20261954 | 1 | 2519 | 2.52e+03 | 1 | 0.000397 |

Upper and lower LMP at bus 7293 ($/MWh). Where shed or spill > 1e-06 MW the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP. Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS t | 345 ± 2.4 | 318 ± 2.4 | 345 ± 2.4 | 27.9 ± 1 | 1801 | 0.302 | 1509 | 4527 | 1 | 1 | 0 |
| IS skewt | 339 ± 2.4 | 311 ± 2.4 | 339 ± 2.4 | 28.7 ± 1 | 1792 | 0.292 | 1460 | 4380 | 0 | 0 | 0 |
| plain skewt | 342 ± 1.3 | 313 ± 0.7 | 341 ± 1.3 | 28.2 ± 0.73 | 1791 | 0.0504 | 2519 | 7557 | 0 | 0 | 0.000155 |

Timing (12 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis, so its first Network.solve is a cold solve). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. Solve and face LP times are measured inside the workers while all of them run: per-solve times are wall-clock in parallel, inflated by contention, not the serial per-solve cost; face LP time is summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | mean warm Network.solve (ms, in parallel) | mean cold first solve per chunk (ms) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|
| IS t | 1.7 | 150.8 | 33.2 | 44.2 | 1.3e+03 | 1235.1 |
| IS skewt | 1.2 | 139.2 | 35.9 | 43 | 1.38e+03 | 1148.9 |
| plain skewt | 82.7 | 371.6 | 135 | 35.9 | 1.32e+03 | 1864.9 |
