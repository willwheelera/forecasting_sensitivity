# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1470 solves; 4 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 1.95 sd (13 solves). Conditional common-mode scan (seed 20261905): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.00, 2.25: 0.00, 2.5: 0.00, 2.75: 0.00, 3: 0.00, 3.25: 0.03, 3.5: 0.33, 3.75: 0.80, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-20.2 + 5.63 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 3.63, sd 0.292 (floor 0.05). Scan time 13 s (conditional 4 s). Scan solves total 2053.
IS set S (lowest thresholds, at most 11): 1502 (23.91 sd), 904 (24.38 sd), 242 (25.31 sd), 903 (29.06 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 3.63 = mode, scale 0.438 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): skewt 3.83 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 57; 2070 LP solves of which 70 re-solves (pilot 2.7 s, not counted); plus 747 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ1486] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 0.0003 ± 1.5e-05 | 34.4 ± 1.4 | 2000 | 20261908 | 0.209 | 747 (575) | 334 | 7.7 | 0.0112 |

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 34.4 ± 1.4 | 34.4 ± 1.4 | 34.4 ± 1.4 | 1.22e-07 ± 2.9e-08 | 0.04052 | 0.373 | 747 | 2241 | 0 | 0 | 0 |

## Zone mixture (seeds: IS t 20261907, IS skewt 20261908; zone scans default_rng([20261906, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 5500 solves, 44 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| CAPITL | 91 | 1.59 | 1.2 | -3.24, 0.608 |
| CENTRL | 42 | 2.99 | 1.1 | -5.7, 0.964 |
| DUNWOD | 79 | 3.31 | 0.975 | -6.44, 1.24 |
| GENESE | 115 | 3.62 | 0.816 | -7.82, 1.68 |
| HUDVL | 109 | 2.83 | 1.04 | -5.35, 1.11 |
| LONGIL | 186 | 3.22 | 0.757 | -7.44, 1.95 |
| MHKVL | 3 | 4.4 | 0.975 | -8.7, 1.21 |
| MILLWD | 25 | 5.55 | 0.468 | -20.9, 3.58 |
| NORTH | 0 | nan | nan | nan, nan |
| NYC | 187 | 3.68 | 0.529 | -13.3, 3.52 |
| WEST | 11 | 5.18 | 0.697 | -12.7, 2.04 |

IS skewt: P(shed) 0.0003 ± 1.5e-05 (stage 2 only: 0.000302 ± 1.5e-05); pilot shed hits 33 of 200; share of P(shed) with common score s < 2.75: 0.0175 ± 0.011; shed samples from nominal p: 0. Total solves 9553 = 2000 sampling (200 pilot) + 2053 prod scans + 5500 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.021 | 0.069 | 0 |
| common | 3.63 | 0.438 | 0.250 | 0.599 | 0.564 | 575 |
| zone CAPITL | 1.59 | 1.2 | 0.025 | 0.021 | 0.021 | 2 |
| zone CENTRL | 2.99 | 1.1 | 0.025 | 0.021 | 0.021 | 2 |
| zone DUNWOD | 3.31 | 0.975 | 0.025 | 0.025 | 0.025 | 4 |
| zone GENESE | 3.62 | 0.816 | 0.025 | 0.030 | 0.030 | 13 |
| zone HUDVL | 2.83 | 1.04 | 0.025 | 0.023 | 0.023 | 4 |
| zone LONGIL | 3.22 | 0.757 | 0.025 | 0.101 | 0.094 | 42 |
| zone MHKVL | 4.4 | 0.975 | 0.025 | 0.020 | 0.021 | 4 |
| zone MILLWD | 5.55 | 0.468 | 0.025 | 0.020 | 0.021 | 16 |
| zone NYC | 3.68 | 0.529 | 0.025 | 0.094 | 0.088 | 74 |
| zone WEST | 5.18 | 0.697 | 0.025 | 0.023 | 0.024 | 11 |

Timing (4 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS skewt | 0.8 | 26.4 | 75.7 | 3.84 | 1.5 | 2070 | 70 | 57 | 66.1 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS skewt 7.6 ms incl. 747 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.
