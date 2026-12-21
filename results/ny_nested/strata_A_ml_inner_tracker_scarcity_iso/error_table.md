# Error table, ny strata_A_ml_inner_tracker_scarcity_iso

Stratified nested run: 2000 theta draws in 4 equal-probability strata, inner importance sampling, 6042620 OPF solves in total; theta0 run: 100000 plain samples (seed 20261900). Units: $/MWh for E[λ], E[(λ-c)+], T and the nested sd / B of those; P unitless.

- Q0: statistic at the fitted theta0, ± se of the plain theta0 run.
- Nested mean: the theta-averaged statistic ± bootstrap se within strata (outer_strata.nested_strata_table); a statistical error that goes to 0 as solves grow.
- Fixed-theta0 se at equal solves: the se of the theta0 estimator with the nested run's 6042620 solves, se(Q0) sqrt(100000 / 6042620); the per-solve variance is 100000 se(Q0)^2 from the plain theta0 sample, so columns 2 and 3 compare at equal solves.
- Nested sd: the floor from distribution (parameter) uncertainty, inner noise removed (outer_is.sigma_dist2), ± bootstrap se.
- Local B: linear sensitivity sqrt(sum of the groups' signed B²) from the delta table, ± se; a sensitivity to the parameter intervals, not an sd, and no ratio to the nested sd is formed. Its delta table was built with the thresholds / gradient of the plain run (notes/topic_queue.md items 11 and 15), so B can mismatch the stratified run's thresholds.

| statistic | Q0 ± se | nested mean ± se | fixed-θ0 se at equal solves | nested sd ± se | local B ± se |
|---|---|---|---|---|---|
| E[λ1486] | 58.3 ± 0.41 | 62.8 ± 0.27 | 0.053 | 16.9 ± 0.26 | 20.1 ± 0.62 |
| E[λ1493] | 57.4 ± 0.41 | 62 ± 0.25 | 0.053 | 16.9 ± 0.27 | 20.1 ± 0.62 |
| E[λ651] | 59.1 ± 0.41 | 63.6 ± 0.26 | 0.053 | 17 ± 0.28 | 20.2 ± 0.62 |
| E[λ818] | 45.8 ± 0.37 | 49.8 ± 0.23 | 0.047 | 15.2 ± 0.22 | 18.6 ± 0.56 |
| P(λ1486>32.52) | 0.0999 ± 0.00095 | 0.117 ± 0.00071 | 0.00012 | 0.0397 ± 0.00059 | 0.0531 ± 0.0018 |
| P(λ1493>31.50) | 0.0988 ± 0.00094 | 0.112 ± 0.00073 | 0.00012 | 0.041 ± 0.0006 | 0.0582 ± 0.0017 |
| P(λ651>33.49) | 0.099 ± 0.00094 | 0.117 ± 0.00069 | 0.00012 | 0.0394 ± 0.00057 | 0.0523 ± 0.0018 |
| P(λ818>24.57) | 0.0989 ± 0.00094 | 0.108 ± 0.0007 | 0.00012 | 0.043 ± 0.00062 | 0.0576 ± 0.0016 |
| P(shed) | 0.00054 ± 7.3e-05 | 0.000799 ± 1.7e-05 | 9.5e-06 | 0.00105 ± 3.8e-05 | 0.000732 ± 0.00026 |
| E[λ_up 1486] | 58.3 ± 0.41 | 62.8 ± 0.25 | 0.053 | 16.9 ± 0.26 | 20.1 ± 0.62 |
| E[λ_dn 1486] | 58.3 ± 0.41 | 62.8 ± 0.25 | 0.053 | 16.9 ± 0.27 | 20.1 ± 0.62 |
| E[λ_up−λ_dn 1486] | 0 ± 0 | 0 ± 0 | 0 | 0 ± 0 | nan |
| E[(λ1486−32.52)+] | 26 ± 0.41 | 30.5 ± 0.25 | 0.053 | 16.9 ± 0.26 | 20.1 ± 0.62 |
| E[(λ1493−31.50)+] | 26 ± 0.41 | 30.5 ± 0.25 | 0.053 | 16.9 ± 0.27 | 20.1 ± 0.62 |
| E[(λ651−33.49)+] | 26 ± 0.41 | 30.6 ± 0.25 | 0.053 | 17 ± 0.27 | 20.2 ± 0.62 |
| E[(λ818−24.57)+] | 24.2 ± 0.36 | 28.3 ± 0.23 | 0.047 | 15 ± 0.23 | 18.3 ± 0.55 |
| T(λ1486>32.52) | 293 ± 3.3 | 277 ± 1.2 | 0.42 | 67.4 ± 1.3 | 82.7 ± 7.8 |
| T(λ1493>31.50) | 294 ± 3.3 | 288 ± 1.2 | 0.42 | 62.4 ± 1.2 | 74.3 ± 8.6 |
| T(λ651>33.49) | 296 ± 3.3 | 280 ± 1.3 | 0.43 | 68.2 ± 1.3 | 83.6 ± 7.6 |
| T(λ818>24.57) | 270 ± 2.8 | 275 ± 1 | 0.37 | 48.6 ± 1 | 70.4 ± 6.6 |
