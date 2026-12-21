# Error table, ny strata_A_ml

Stratified nested run: 2000 theta draws in 4 equal-probability strata, inner importance sampling, 6042620 OPF solves in total; theta0 run: 100000 plain samples (seed 20261900). Units: $/MWh for E[λ], E[(λ-c)+], T and the nested sd / B of those; P unitless.

- Q0: statistic at the fitted theta0, ± se of the plain theta0 run.
- Nested mean: the theta-averaged statistic ± bootstrap se within strata (outer_strata.nested_strata_table); a statistical error that goes to 0 as solves grow.
- Fixed-theta0 se at equal solves: the se of the theta0 estimator with the nested run's 6042620 solves, se(Q0) sqrt(100000 / 6042620); the per-solve variance is 100000 se(Q0)^2 from the plain theta0 sample, so columns 2 and 3 compare at equal solves.
- Nested sd: the floor from distribution (parameter) uncertainty, inner noise removed (outer_is.sigma_dist2), ± bootstrap se.
- Local B: linear sensitivity sqrt(sum of the groups' signed B²) from the delta table, ± se; a sensitivity to the parameter intervals, not an sd, and no ratio to the nested sd is formed. Its delta table was built with the thresholds / gradient of the plain run (notes/topic_queue.md items 11 and 15), so B can mismatch the stratified run's thresholds.

| statistic | Q0 ± se | nested mean ± se | fixed-θ0 se at equal solves | nested sd ± se | local B ± se |
|---|---|---|---|---|---|
| E[λ1486] | 34.6 ± 0.19 | 36 ± 0.068 | 0.024 | 4.63 ± 0.16 | 2.66 ± 0.59 |
| E[λ1493] | 33.8 ± 0.18 | 35.1 ± 0.064 | 0.024 | 4.54 ± 0.15 | 2.57 ± 0.59 |
| E[λ651] | 35.4 ± 0.19 | 36.8 ± 0.068 | 0.024 | 4.7 ± 0.16 | 2.72 ± 0.59 |
| E[λ818] | 21.3 ± 0.0097 | 21.2 ± 0.013 | 0.0012 | 0.521 ± 0.0098 | 0.457 ± 0.014 |
| P(λ1486>32.49) | 0.0994 ± 0.00095 | 0.117 ± 0.0013 | 0.00012 | 0.05 ± 0.001 | 0.0414 ± 0.0017 |
| P(λ1493>31.50) | 0.0966 ± 0.00093 | 0.111 ± 0.0014 | 0.00012 | 0.0623 ± 0.0011 | 0.0574 ± 0.0012 |
| P(λ651>33.38) | 0.094 ± 0.00092 | 0.111 ± 0.0014 | 0.00012 | 0.0515 ± 0.0013 | 0.0446 ± 0.0018 |
| P(λ818>22.82) | 0.0972 ± 0.00094 | 0.109 ± 0.0014 | 0.00012 | 0.0616 ± 0.0011 | 0.0578 ± 0.0018 |
| P(shed) | 0.00085 ± 9.2e-05 | 0.00147 ± 2.7e-05 | 1.2e-05 | 0.00192 ± 6.5e-05 | 0.000814 ± 0.00036 |
| E[λ_up 1486] | 34.6 ± 0.19 | 36 ± 0.064 | 0.024 | 4.63 ± 0.15 | 2.66 ± 0.59 |
| E[λ_dn 1486] | 34.6 ± 0.19 | 36 ± 0.064 | 0.024 | 4.63 ± 0.15 | 2.66 ± 0.59 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | 0 ± 0 | 0 | 0 ± 0 | nan |
| E[(λ1486−32.49)+] | 2.33 ± 0.19 | 3.73 ± 0.064 | 0.024 | 4.63 ± 0.15 | 2.66 ± 0.59 |
| E[(λ1493−31.50)+] | 2.27 ± 0.18 | 3.64 ± 0.064 | 0.024 | 4.54 ± 0.15 | 2.57 ± 0.59 |
| E[(λ651−33.38)+] | 2.38 ± 0.19 | 3.81 ± 0.066 | 0.024 | 4.7 ± 0.15 | 2.73 ± 0.59 |
| E[(λ818−22.82)+] | 0.129 ± 0.0015 | 0.177 ± 0.0025 | 0.00019 | 0.141 ± 0.0038 | 0.0856 ± 0.003 |
| T(λ1486>32.49) | 55.9 ± 1.8 | 63 ± 0.41 | 0.24 | 30.2 ± 0.64 | 24.2 ± 6.2 |
| T(λ1493>31.50) | 55 ± 1.9 | 61.2 ± 0.44 | 0.24 | 25.9 ± 0.56 | 18 ± 8.3 |
| T(λ651>33.38) | 58.7 ± 2 | 69.7 ± 0.54 | 0.25 | 39 ± 0.89 | 29.9 ± 5.9 |
| T(λ818>22.82) | 24.1 ± 0.0085 | 24.4 ± 0.0082 | 0.0011 | 0.554 ± 0.019 | 0.201 ± 0.019 |
