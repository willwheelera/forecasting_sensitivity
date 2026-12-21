# Error table, texas2k strata_A_ml_inner_tracker_scarcity_iso_fs6000

Stratified nested run: 2000 theta draws in 4 equal-probability strata, inner importance sampling, 1316990 OPF solves in total; theta0 run: 100000 plain samples (seed 20261950). Units: $/MWh for E[λ], E[(λ-c)+], T and the nested sd / B of those; P unitless.

- Q0: statistic at the fitted theta0, ± se of the plain theta0 run.
- Nested mean: the theta-averaged statistic ± bootstrap se within strata (outer_strata.nested_strata_table); a statistical error that goes to 0 as solves grow.
- Fixed-theta0 se at equal solves: the se of the theta0 estimator with the nested run's 1316990 solves, se(Q0) sqrt(100000 / 1316990); the per-solve variance is 100000 se(Q0)^2 from the plain theta0 sample, so columns 2 and 3 compare at equal solves.
- Nested sd: the floor from distribution (parameter) uncertainty, inner noise removed (outer_is.sigma_dist2), ± bootstrap se.
- Local B: linear sensitivity sqrt(sum of the groups' signed B²) from the delta table, ± se; a sensitivity to the parameter intervals, not an sd, and no ratio to the nested sd is formed. Its delta table was built with the thresholds / gradient of the plain run (notes/topic_queue.md items 11 and 15), so B can mismatch the stratified run's thresholds.

| statistic | Q0 ± se | nested mean ± se | fixed-θ0 se at equal solves | nested sd ± se | local B ± se |
|---|---|---|---|---|---|
| E[λ7293] | 196 ± 0.23 | 202 ± 0.26 | 0.065 | 14.3 ± 0.61 | 7.74 ± 0.99 |
| E[λ7049] | 36.8 ± 0.21 | 42.4 ± 0.21 | 0.057 | 13 ± 0.58 | 6.26 ± 0.93 |
| E[λ7337] | 60.1 ± 0.2 | 64.9 ± 0.2 | 0.056 | 12.2 ± 0.58 | 6.34 ± 0.9 |
| E[λ6320] | 38.8 ± 0.22 | 44.4 ± 0.23 | 0.062 | 14.2 ± 0.63 | 8.56 ± 0.97 |
| P(λ7293>231.18) | 0.0997 ± 0.00095 | 0.12 ± 0.0018 | 0.00026 | 0.0594 ± 0.0013 | 0.0623 ± 0.003 |
| P(λ7049>35.71) | 0.0823 ± 0.00087 | 0.13 ± 0.0019 | 0.00024 | 0.0917 ± 0.0016 | 0.102 ± 0.0028 |
| P(λ7337>60.77) | 0.1 ± 0.00095 | 0.112 ± 0.00095 | 0.00026 | 0.0602 ± 0.00096 | 0.0976 ± 0.0029 |
| P(λ6320>41.60) | 0.1 ± 0.00095 | 0.0987 ± 0.0013 | 0.00026 | 0.0606 ± 0.00097 | 0.105 ± 0.0027 |
| P(shed) | 0.0002 ± 4.5e-05 | 0.000945 ± 3.2e-05 | 1.2e-05 | 0.00182 ± 0.00011 | 0.000191 ± 0.0005 |
| E[λ_up 7293] | 196 ± 0.23 | 202 ± 0.26 | 0.065 | 14.3 ± 0.64 | 7.74 ± 0.99 |
| E[λ_dn 7293] | 196 ± 0.23 | 202 ± 0.26 | 0.065 | 14.3 ± 0.62 | 7.74 ± 0.99 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | 0 ± 0 | 0 | 0 ± 0 | nan |
| E[(λ7293−231.18)+] | 4.13 ± 0.22 | 10.5 ± 0.23 | 0.059 | 14.1 ± 0.63 | 7.02 ± 0.94 |
| E[(λ7049−35.71)+] | 2.77 ± 0.21 | 8.42 ± 0.22 | 0.057 | 12.9 ± 0.61 | 5.65 ± 0.93 |
| E[(λ7337−60.77)+] | 2.62 ± 0.2 | 7.88 ± 0.21 | 0.056 | 12.3 ± 0.57 | 5.42 ± 0.91 |
| E[(λ6320−41.60)+] | 4.34 ± 0.22 | 10.1 ± 0.25 | 0.061 | 13.9 ± 0.66 | 7.34 ± 0.98 |
| T(λ7293>231.18) | 273 ± 2.1 | 314 ± 2.5 | 0.59 | 85 ± 5.4 | 62.7 ± 9.2 |
| T(λ7049>35.71) | 69.3 ± 2.5 | 92 ± 1.3 | 0.69 | 53.8 ± 1.9 | 30.1 ± 14 |
| T(λ7337>60.77) | 87 ± 2 | 117 ± 1.4 | 0.56 | 60.4 ± 2.3 | 28.5 ± 10 |
| T(λ6320>41.60) | 85 ± 2.2 | 130 ± 1.6 | 0.6 | 72.6 ± 2.4 | 36.6 ± 11 |
