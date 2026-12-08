# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1482 solves; 6 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 1.93 sd (13 solves). Conditional common-mode scan (seed 20261905): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.00, 2.25: 0.00, 2.5: 0.03, 2.75: 0.13, 3: 0.43, 3.25: 0.77, 3.5: 0.97, 3.75: 1.00, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-11.5 + 3.77 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 3.04, sd 0.365 (floor 0.05). Scan time 11 s (conditional 4 s). Scan solves total 2065.
IS set S (lowest thresholds, at most 11): 242 (20.16 sd), 1502 (20.62 sd), 904 (22.50 sd), 250 (26.25 sd), 903 (27.66 sd), 596 (29.53 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 3.04 = mode, scale 0.548 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 3.58 (alpha 0.5), skewt 3.53 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One Network.solve per sample (sampling solves below).

| run | P(shed) ± se | E[λ1486] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.00175 ± 0.00014 | 34.9 ± 0.64 | 2000 | 20261901 | 0.538 | 443 (442) | 155 | 4.12 | 0.0314 |
| IS skewt | 0.00305 ± 0.00071 | 35.6 ± 0.64 | 2000 | 20261902 | 0.533 | 483 (477) | 18.5 | 4.32 | 0.222 |
| plain skewt | 0.00235 ± 0.00034 | 35 ± 0.33 | 20000 | 20261904 | 1 | 47 | 47 | 1 | 0.0213 |

Upper and lower LMP at bus 1486 ($/MWh). Where shed or spill > 1e-06 MW the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP. Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS t | 34.9 ± 0.64 | 34.9 ± 0.64 | 34.9 ± 0.64 | 6.76e-07 ± 1.7e-07 | 0.02937 | 0.222 | 443 | 1329 | 0 | 0 | 0 |
| IS skewt | 35.6 ± 0.64 | 35.6 ± 0.64 | 35.6 ± 0.64 | 4.1e-07 ± 4.9e-08 | 0.006669 | 0.241 | 483 | 1449 | 0 | 0 | 0 |
| plain skewt | 35 ± 0.33 | 35 ± 0.33 | 35 ± 0.33 | 5.08e-07 ± 2.2e-07 | 0.003741 | 0.00235 | 47 | 141 | 0 | 0 | 0 |
