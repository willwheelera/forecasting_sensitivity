# Shedding importance sampling, ny (nyiso fits, raw ISO forecast errors)

Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to 30/2^6 sd: 1452 solves; 1 of 1446 loaded buses shed below 30 sd. Common shift x = c sd at all buses: shedding from c = 2.61 sd (13 solves). Conditional common-mode scan (seed 20261905): s on 0..4.5 step 0.25, 30 z_perp draws from p (skewt) shared across s, 570 solves; P(shed | s) = 0: 0.00, 0.25: 0.00, 0.5: 0.00, 0.75: 0.00, 1: 0.00, 1.25: 0.00, 1.5: 0.00, 1.75: 0.00, 2: 0.00, 2.25: 0.00, 2.5: 0.00, 2.75: 0.00, 3: 0.00, 3.25: 0.17, 3.5: 0.40, 3.75: 0.83, 4: 1.00, 4.25: 1.00, 4.5: 1.00. Probit ML fit to the 570 outcomes: P(shed | s) = Phi(-15.9 + 4.52 s). Ideal s-marginal phi(s) Phi(a + b s) on 0..6 step 0.01: mode 3.53, sd 0.32 (floor 0.05). Scan time 27 s (conditional 10 s). Scan solves total 2035.
IS set S (lowest thresholds, at most 11): 1502 (27.19 sd)
Proposal: mixture 0.1 p + 0.9 ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: w <= 10). q_prod: 1/nu = max(1/nu_i, 1/4) at S. q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) replaced by loc + scale t_5 with loc 3.53 = mode, scale 0.48 = 1.5 sd (both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the deterministic common shift (z_perp = 0): t 3.51 (alpha 0.5), skewt 3.85 (alpha 0.5). alpha = 0.5 when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full mixture density. Event: total shed > 1e-06 MW. One OPF per sample (sampling solves below; LP solves in the timing table). OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for the full network, flow check 1e-6 MW), set seeded from the forecast load and a 200-draw pilot (seed 20262900): 13 lines, growing per worker to at most 156; 216587 LP solves of which 16348 re-solves and 0 samples with more than 50 violated lines solved directly on the full network (pilot 3.0 s, not counted); plus 0 direct Network.solve calls only to warm-start the dual-face LPs of gated samples.

| run | P(shed) ± se | E[λ1486] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | event ESS | max w | top-1 share |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 0.00154 ± 1.2e-05 | 66.2 ± 0.38 | 100000 | 20261907 | 0.208 | 51102 (31149) | 1.48e+04 | 7.38 | 0.000502 |
| IS skewt | 0.000466 ± 3.4e-06 | 57.4 ± 0.32 | 100000 | 20261908 | 0.2 | 36948 (25632) | 1.56e+04 | 7.7 | 0.000405 |

Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), VOLL = 2000 $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. The sample files keep the raw solver LMP (lmp_1486, lmp_up_1486, lmp_dn_1486 in samples.parquet); cap them with np.minimum(., VOLL) to reproduce the statistics. Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves.

Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with --faces for lambda_up / lambda_dn over the optimal dual face).

## Zone mixture (seeds: IS t 20261907, IS skewt 20261908; zone scans default_rng([20261906, j]))

Proposal q = 0.1 p + 0.9 sum_j omega_j q_j, j over prod (as above), the common direction, and one zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_5, z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on 0..6 step 0.25, 20 z_perp draws), probit fit, mode and 1.5 sd of phi(s) Phi(a + b s); zones with no hit dropped. Zone scans: 5500 solves, 117 s.
Weights: seed 'equal'; pilot of 0.1 n draws; omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor 0.02. Estimator: all n samples weighted by the balance heuristic, P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive (it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.

| zone | scan hits | loc | scale | probit a, b |
|---|---|---|---|---|
| CAPITL | 87 | 1.68 | 1.21 | -3.38, 0.63 |
| CENTRL | 37 | 4.5 | 0.775 | -10.2, 1.77 |
| DUNWOD | 177 | 3.38 | 0.723 | -8.17, 2.09 |
| GENESE | 113 | 3.46 | 0.865 | -7.16, 1.53 |
| HUDVL | 156 | 3.3 | 0.816 | -7.14, 1.71 |
| LONGIL | 199 | 3.3 | 0.674 | -8.66, 2.38 |
| MHKVL | 0 | nan | nan | nan, nan |
| MILLWD | 121 | 3.77 | 0.761 | -8.66, 1.87 |
| NORTH | 0 | nan | nan | nan, nan |
| NYC | 208 | 3.48 | 0.515 | -13.6, 3.87 |
| WEST | 15 | 3.38 | 1.1 | -6.49, 0.97 |

IS t: P(shed) 0.00154 ± 1.2e-05 (stage 2 only: 0.00154 ± 1.2e-05); pilot shed hits 2559 of 10000; share of P(shed) with common score s < 2.75: 0.187 ± 0.0043; shed samples from nominal p: 12. Total solves 107535 = 100000 sampling (10000 pilot) + 2035 prod scans + 5500 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.028 | 0.075 | 11 |
| common | 3.53 | 0.48 | 0.250 | 0.467 | 0.446 | 31149 |
| zone CAPITL | 1.68 | 1.21 | 0.028 | 0.022 | 0.022 | 73 |
| zone CENTRL | 4.5 | 0.775 | 0.028 | 0.022 | 0.022 | 595 |
| zone DUNWOD | 3.38 | 0.723 | 0.028 | 0.084 | 0.078 | 3417 |
| zone GENESE | 3.46 | 0.865 | 0.028 | 0.034 | 0.033 | 812 |
| zone HUDVL | 3.3 | 0.816 | 0.028 | 0.041 | 0.040 | 1246 |
| zone LONGIL | 3.3 | 0.674 | 0.028 | 0.094 | 0.088 | 4033 |
| zone MILLWD | 3.77 | 0.761 | 0.028 | 0.042 | 0.041 | 1538 |
| zone NYC | 3.48 | 0.515 | 0.028 | 0.144 | 0.132 | 8003 |
| zone WEST | 3.38 | 1.1 | 0.028 | 0.022 | 0.023 | 213 |

IS skewt: P(shed) 0.000466 ± 3.4e-06 (stage 2 only: 0.000464 ± 3.5e-06); pilot shed hits 1759 of 10000; share of P(shed) with common score s < 2.75: 0.0318 ± 0.0021; shed samples from nominal p: 2. Total solves 107535 = 100000 sampling (10000 pilot) + 2035 prod scans + 5500 zone scans.

| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |
|---|---|---|---|---|---|---|
| prod | nan | nan | 0.500 | 0.023 | 0.070 | 2 |
| common | 3.53 | 0.48 | 0.250 | 0.533 | 0.505 | 25632 |
| zone CAPITL | 1.68 | 1.21 | 0.028 | 0.021 | 0.022 | 39 |
| zone CENTRL | 4.5 | 0.775 | 0.028 | 0.021 | 0.021 | 242 |
| zone DUNWOD | 3.38 | 0.723 | 0.028 | 0.065 | 0.062 | 1835 |
| zone GENESE | 3.46 | 0.865 | 0.028 | 0.023 | 0.023 | 204 |
| zone HUDVL | 3.3 | 0.816 | 0.028 | 0.035 | 0.035 | 592 |
| zone LONGIL | 3.3 | 0.674 | 0.028 | 0.085 | 0.080 | 2163 |
| zone MILLWD | 3.77 | 0.761 | 0.028 | 0.039 | 0.038 | 922 |
| zone NYC | 3.48 | 0.515 | 0.028 | 0.134 | 0.124 | 5252 |
| zone WEST | 3.38 | 1.1 | 0.028 | 0.020 | 0.021 | 63 |

Timing (8 worker processes; chunks of 250 IS / 1000 plain samples, each chunk starting from a cold Gurobi basis and timed as one batch). Sampling: IS draws all its samples before the solves; plain draws them one batch of 20000 at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time includes whatever sampling the solves did not hide. OPF and face LP times are measured inside the workers while all of them run: they are wall-clock in parallel, inflated by contention, not the serial cost, and summed over workers.

| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms, in parallel) | slowest chunk (s) | LP solves | re-solves | lines monitored (max) | face LP time, summed over workers (s) |
|---|---|---|---|---|---|---|---|---|---|
| IS t | 26.2 | 177.9 | 562 | 10.1 | 5.08 | 113369 | 13169 | 156 | 0.0 |
| IS skewt | 25.8 | 136.5 | 733 | 7.35 | 2.96 | 103218 | 3179 | 106 | 0.0 |

OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): IS t 10.1 ms incl. 0 such solves; IS skewt 7.35 ms incl. 0 such solves.
Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance.
