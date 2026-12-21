# Error table, texas2k strata_A_ml

Stratified nested run: 2000 theta draws in 4 equal-probability strata, inner importance sampling, 1316990 OPF solves in total; theta0 run: 100000 plain samples (seed 20261950). Units: $/MWh for E[λ], E[(λ-c)+], T and the nested sd / B of those; P unitless.

- Q0: statistic at the fitted theta0, ± se of the plain theta0 run.
- Nested mean: the theta-averaged statistic ± bootstrap se within strata (outer_strata.nested_strata_table); a statistical error that goes to 0 as solves grow.
- Fixed-theta0 se at equal solves: the se of the theta0 estimator with the nested run's 1316990 solves, se(Q0) sqrt(100000 / 1316990); the per-solve variance is 100000 se(Q0)^2 from the plain theta0 sample, so columns 2 and 3 compare at equal solves.
- Nested sd: the floor from distribution (parameter) uncertainty, inner noise removed (outer_is.sigma_dist2), ± bootstrap se.
- Local B: linear sensitivity sqrt(sum of the groups' signed B²) from the delta table, ± se; a sensitivity to the parameter intervals, not an sd, and no ratio to the nested sd is formed. Its delta table was built with the thresholds / gradient of the plain run (notes/topic_queue.md items 11 and 15), so B can mismatch the stratified run's thresholds.

| statistic | Q0 ± se | nested mean ± se | fixed-θ0 se at equal solves | nested sd ± se | local B ± se |
|---|---|---|---|---|---|
| E[λ7293] | 284 ± 2 | 382 ± 3 | 0.56 | 252 ± 6.5 | 142 ± 7.3 |
| E[λ7049] | 95.8 ± 1.5 | 171 ± 2.3 | 0.4 | 196 ± 5.5 | 103 ± 5.4 |
| E[λ7337] | 139 ± 1.9 | 230 ± 2.9 | 0.53 | 240 ± 6.7 | 132 ± 7 |
| E[λ6320] | 122 ± 2 | 217 ± 2.9 | 0.54 | 245 ± 6.4 | 138 ± 7 |
| P(λ7293>235.42) | 0.0998 ± 0.00095 | 0.122 ± 0.0018 | 0.00026 | 0.0817 ± 0.0015 | 0.0756 ± 0.003 |
| P(λ7049>38.53) | 0.0999 ± 0.00095 | 0.149 ± 0.0015 | 0.00026 | 0.126 ± 0.0017 | 0.112 ± 0.0032 |
| P(λ7337>65.05) | 0.1 ± 0.00095 | 0.129 ± 0.0013 | 0.00026 | 0.115 ± 0.0018 | 0.105 ± 0.0031 |
| P(λ6320>44.24) | 0.1 ± 0.00095 | 0.139 ± 0.0018 | 0.00026 | 0.119 ± 0.0018 | 0.105 ± 0.0028 |
| P(shed) | 0.0181 ± 0.00042 | 0.0389 ± 0.00063 | 0.00012 | 0.0518 ± 0.0014 | 0.0288 ± 0.0015 |
| E[λ_up 7293] | 284 ± 2 | 382 ± 3.1 | 0.56 | 252 ± 6.9 | 142 ± 7.3 |
| E[λ_dn 7293] | 284 ± 2 | 382 ± 3.1 | 0.56 | 252 ± 6.7 | 142 ± 7.3 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | 0 ± 0 | 0 | 0 ± 0 | nan |
| E[(λ7293−235.42)+] | 88.8 ± 2 | 187 ± 2.8 | 0.55 | 249 ± 6.2 | 140 ± 7.3 |
| E[(λ7049−38.53)+] | 61.3 ± 1.5 | 137 ± 2.4 | 0.4 | 195 ± 5.7 | 103 ± 5.4 |
| E[(λ7337−65.05)+] | 81.7 ± 1.9 | 174 ± 3 | 0.53 | 240 ± 6.7 | 132 ± 7 |
| E[(λ6320−44.24)+] | 87.1 ± 1.9 | 181 ± 3 | 0.54 | 243 ± 6.8 | 137 ± 7 |
| T(λ7293>235.42) | 1.13e+03 ± 18 | 1.58e+03 ± 29 | 5 | 1.28e+03 ± 24 | 1.12e+03 ± 63 |
| T(λ7049>38.53) | 652 ± 13 | 689 ± 7 | 3.7 | 402 ± 6.7 | 365 ± 52 |
| T(λ7337>65.05) | 883 ± 18 | 1.05e+03 ± 10 | 4.8 | 536 ± 9.3 | 485 ± 70 |
| T(λ6320>44.24) | 915 ± 18 | 1.14e+03 ± 15 | 4.9 | 701 ± 10 | 738 ± 60 |
