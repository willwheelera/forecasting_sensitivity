# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1458 solves; 2 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 2.48 sd (13 solves). Conditional common-mode scan (seed 20261905): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.00, 2.25: 0.00, 2.5: 0.00, 2.75: 0.00, 3: 0.00, 3.25: 0.23, 3.5: 0.57, 3.75: 0.90, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-15.9 + 4.62 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 3.47, sd 0.32 (floor 0.05). Scan time 11 s (conditional 4 s). Scan solves total 2041.
IS set S (lowest thresholds, at most 11): 1502 (27.19 sd), 904 (29.06 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 3.47 = mode, scale 0.479 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 3.41 (alpha 0.5), skewt 3.7 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 484; 1200539 LP solves of which 539 re-solves (pilot 2.4 s, not counted); plus 88787 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ1486] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.00167 ± 1.2e-05 | 36.5 ± 0.2 | 100000 | 20261907 | 0.202 | 50212 (31301) | 1.53e+04 | 8.3 | 0.000415 |
| IS skewt | 0.000593 ± 4.4e-06 | 33.8 ± 0.2 | 100000 | 20261908 | 0.196 | 37963 (27451) | 1.56e+04 | 8.5 | 0.000398 |
| plain skewt | 0.000612 ± 2.5e-05 | 34.1 ± 0.053 | 1000000 | 20261904 | 1 | 612 | 612 | 1 | 0.00163 |

Upper and lower LMP at bus 1486 ($/MWh). Where shed > 1e-06 MW (the gate; spill alone does not gate) the dual can be non-unique: lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.

| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| IS t | 36.5 ± 0.2 | 36.5 ± 0.2 | 36.5 ± 0.2 | 7.38e-07 ± 3.4e-08 | 0.8226 | 0.502 | 50212 | 150636 | 0 | 0 | 0 |
| IS skewt | 33.8 ± 0.2 | 33.8 ± 0.2 | 33.8 ± 0.2 | 6.11e-07 ± 3.2e-07 | 8.09 | 0.38 | 37963 | 113889 | 0 | 0 | 0 |
| plain skewt | 34.1 ± 0.053 | 34.1 ± 0.053 | 34.1 ± 0.053 | 4.06e-07 ± 1.1e-07 | 0.08255 | 0.000612 | 612 | 1836 | 0 | 0 | 0 |

## Zone mixture (seeds: IS t 20261907, IS skewt 20261908; zone scans default_rng([20261906, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 5500 solves, 38 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| CAPITL | 91 | 1.5 | 1.2 | -3.1, 0.579 |
| CENTRL | 53 | 4.96 | 0.573 | -14.9, 2.73 |
| DUNWOD | 182 | 3.27 | 0.749 | -7.64, 1.98 |
| GENESE | 156 | 3.4 | 0.773 | -7.7, 1.86 |
| HUDVL | 165 | 3.17 | 0.838 | -6.69, 1.64 |
| LONGIL | 203 | 3.26 | 0.676 | -8.53, 2.37 |
| MHKVL | 3 | 5.76 | 0.581 | -16.8, 2.59 |
| MILLWD | 133 | 3.74 | 0.735 | -8.86, 1.98 |
| NORTH | 0 | nan | nan | nan, nan |
| NYC | 210 | 3.39 | 0.564 | -11.4, 3.27 |
| WEST | 45 | 4.65 | 0.704 | -11.4, 2.04 |

IS t: P(shed) 0.00167 ± 1.2e-05 (stage 2 only: 0.00167 ± 1.3e-05); pilot shed hits 2631 of 10000; share of P(shed) with common score s < 2.75: 0.188 ± 0.0042; shed samples from nominal p: 14. Total solves 107541 = 100000 sampling (10000 pilot) + 2041 prod scans + 5500 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.026 | 0.074 | 14 |
| common | 3.47 | 0.479 | 0.250 | 0.479 | 0.456 | 31301 |
| zone CAPITL | 1.5 | 1.2 | 0.025 | 0.022 | 0.022 | 54 |
| zone CENTRL | 4.96 | 0.573 | 0.025 | 0.021 | 0.022 | 989 |
| zone DUNWOD | 3.27 | 0.749 | 0.025 | 0.068 | 0.064 | 2576 |
| zone GENESE | 3.4 | 0.773 | 0.025 | 0.054 | 0.051 | 1394 |
| zone HUDVL | 3.17 | 0.838 | 0.025 | 0.038 | 0.037 | 1017 |
| zone LONGIL | 3.26 | 0.676 | 0.025 | 0.077 | 0.072 | 3134 |
| zone MHKVL | 5.76 | 0.581 | 0.025 | 0.020 | 0.021 | 700 |
| zone MILLWD | 3.74 | 0.735 | 0.025 | 0.041 | 0.039 | 1472 |
| zone NYC | 3.39 | 0.564 | 0.025 | 0.131 | 0.121 | 6837 |
| zone WEST | 4.65 | 0.704 | 0.025 | 0.022 | 0.022 | 710 |

IS skewt: P(shed) 0.000593 ± 4.4e-06 (stage 2 only: 0.000592 ± 4.4e-06); pilot shed hits 1864 of 10000; share of P(shed) with common score s < 2.75: 0.0422 ± 0.0024; shed samples from nominal p: 5. Total solves 107541 = 100000 sampling (10000 pilot) + 2041 prod scans + 5500 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.022 | 0.070 | 3 |
| common | 3.47 | 0.479 | 0.250 | 0.556 | 0.526 | 27451 |
| zone CAPITL | 1.5 | 1.2 | 0.025 | 0.021 | 0.021 | 45 |
| zone CENTRL | 4.96 | 0.573 | 0.025 | 0.021 | 0.021 | 512 |
| zone DUNWOD | 3.27 | 0.749 | 0.025 | 0.056 | 0.053 | 1524 |
| zone GENESE | 3.4 | 0.773 | 0.025 | 0.032 | 0.031 | 450 |
| zone HUDVL | 3.17 | 0.838 | 0.025 | 0.034 | 0.033 | 560 |
| zone LONGIL | 3.26 | 0.676 | 0.025 | 0.077 | 0.072 | 2064 |
| zone MHKVL | 5.76 | 0.581 | 0.025 | 0.020 | 0.021 | 346 |
| zone MILLWD | 3.74 | 0.735 | 0.025 | 0.040 | 0.038 | 1017 |
| zone NYC | 3.39 | 0.564 | 0.025 | 0.100 | 0.093 | 3659 |
| zone WEST | 4.65 | 0.704 | 0.025 | 0.021 | 0.021 | 327 |

Timing (8 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 27.4 | 1153.6 | 86.7 | 23.3 | 15.8 | 100511 | 511 | 480 | 5104.3 |
| IS skewt | 27.7 | 1075.4 | 93 | 32.2 | 18.5 | 100028 | 28 | 484 | 3792.6 |
| plain skewt | 1403.1 | 8511.7 | 117 | 24.2 | 50.3 | 1000000 | 0 | 484 | 40.5 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS t 28.9 ms incl. 50212 such solves; IS skewt 36.1 ms incl. 37963 such solves; plain skewt 24.2 ms incl. 612 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.
