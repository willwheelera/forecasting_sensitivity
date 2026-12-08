# Shedding importance sampling, texas2k (ercot fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1933 solves; 128 of 1165 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 0.557 sd (13 solves). Conditional common-mode scan (seed 20261955): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.07, 1.5: 0.10, 1.75: 0.67, 2: 1.00, 2.25: 1.00, 2.5: 1.00, 2.75: 1.00, 3: 1.00, 3.25: 1.00, 3.5: 1.00, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-8.81 + 5.32 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 1.82, sd 0.411 (floor 0.05). Scan time 55 s (conditional 15 s). Scan solves total 2516.
IS set S (lowest thresholds, at most 11): 7124 (3.75 sd), 5373 (5.62 sd), 6224 (6.56 sd), 3051 (7.03 sd), 6238 (7.03 sd), 5181 (8.91 sd), 7177 (9.84 sd), 8026 (9.84 sd), 7049 (10.31 sd), 7241 (10.31 sd), 7173 (10.31 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 1.82 = mode, scale 0.616 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 1.86 (alpha 0.5), skewt 1.84 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | E[λ7293] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.0543 ± 0.0036 | 350 ± 5.8 | 1000 | 20261951 | 0.64 | 301 (281) | 186 | 3.23 | 0.0289 |
| IS skewt | 0.0487 ± 0.003 | 336 ± 5.3 | 1000 | 20261952 | 0.638 | 283 (253) | 205 | 3.84 | 0.0188 |
| plain skewt | 0.0537 ± 0.0041 | 346 ± 5.7 | 3000 | 20261954 | 1 | 161 | 161 | 1 | 0.00621 |

Upper and lower LMP at bus 7293 ($/MWh). Where shed or spill > 1e-06 MW the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP. Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS t | 350 ± 5.8 | 320 ± 5.5 | 350 ± 5.8 | 29.9 ± 2.7 | 1788 | 0.301 | 301 | 903 | 0 | 0 | 0 |
| IS skewt | 336 ± 5.3 | 310 ± 5.4 | 336 ± 5.3 | 25.9 ± 2.2 | 1792 | 0.283 | 283 | 849 | 0 | 0 | 0 |
| plain skewt | 346 ± 5.7 | 315 ± 3 | 346 ± 5.7 | 31.2 ± 3.2 | 1788 | 0.0537 | 161 | 483 | 0 | 0 | 0 |

Timing (4 worker processes, chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis). Per-solve times are wall-clock in parallel, measured inside the workers while all of them run, so they are inflated by contention and are not the serial per-solve cost.

| run | wall time (s) | samples / s | mean Network.solve time (ms) | face LP time total (s) |
|---|---|---|---|---|
| IS t | 46.2 | 21.6 | 30.8 | 139.1 |
| IS skewt | 43.1 | 23.2 | 29.6 | 131.3 |
| plain skewt | 53.9 | 55.6 | 22.7 | 67.0 |
