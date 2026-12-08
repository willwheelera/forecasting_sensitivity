# texas2k paired nug runs (common random numbers)

n = 300000 samples per arm, arms nug = (0.01, 0.5, 0.93) (equal-fit refits, corr_params), same raw normals per batch (batch 20000; batch j: default_rng(SeedSequence(20261970, spawn_key=(j,))), seed = CASES['texas2k'] seed + 20; results depend on seed and batch size, not on workers), skew-t copula, marginal shapes zone_shapes default. Units: λ $/MWh, P dimensionless. P(λ>thr): thr = 0.9 quantile of the nug = 0.5 arm, shared by all arms.

OPF solves: 900000 (902340 LP solves incl. 2340 re-solves), OPF time 80510 s (sum over chunks), solve wall time 11852 s, workers 8, pilot seed 20262970.

## Arm means ± se

| statistic | nug 0.01 | nug 0.5 | nug 0.93 |
|---|---|---|---|
| E[λ7293] | 291 ± 1.6 | 310 ± 1.7 | 343 ± 1.9 |
| E[λ7049] | 78 ± 0.71 | 83.5 ± 0.75 | 103 ± 0.88 |
| P(λ7293>234.97) | 0.0274 ± 0.0003 | 0.0995 ± 0.00055 | 0.222 ± 0.00076 |
| P(λ7049>38.29) | 0.0892 ± 0.00052 | 0.0997 ± 0.00055 | 0.203 ± 0.00073 |
| P(shed) | 0.013 ± 0.00021 | 0.0148 ± 0.00022 | 0.0214 ± 0.00026 |
| E[λ_up 7293] | 291 ± 1.6 | 310 ± 1.7 | 346 ± 2 |
| E[λ_dn 7293] | 254 ± 1 | 268 ± 1.1 | 292 ± 1.3 |
| E[λ_up−λ_dn 7293] | 36.6 ± 0.67 | 41.7 ± 0.72 | 53.3 ± 0.8 |

## Paired differences f(nug_b) − f(nug_a) as labelled in each column (not always high − low) ± paired se (unpaired se; ratio paired/unpaired)

| statistic | f(0.01)−f(0.5) | f(0.93)−f(0.5) | f(0.93)−f(0.01) |
|---|---|---|---|
| E[λ7293] | -19.1 ± 1.9 (2.4; 0.81) | 33.6 ± 2 (2.6; 0.79) | 52.6 ± 2.4 (2.5; 0.95) |
| E[λ7049] | -5.46 ± 0.79 (1; 0.76) | 19.7 ± 0.85 (1.2; 0.74) | 25.1 ± 1.1 (1.1; 0.94) |
| P(λ7293>234.97) | -0.0721 ± 0.00057 (0.00062; 0.92) | 0.122 ± 0.00072 (0.00093; 0.77) | 0.194 ± 0.0008 (0.00082; 0.98) |
| P(λ7049>38.29) | -0.0105 ± 0.00055 (0.00076; 0.72) | 0.103 ± 0.00071 (0.00092; 0.78) | 0.113 ± 0.00083 (0.0009; 0.92) |
| P(shed) | -0.00175 ± 0.00024 (0.0003; 0.80) | 0.00662 ± 0.00027 (0.00034; 0.78) | 0.00836 ± 0.00032 (0.00034; 0.95) |
| E[λ_up 7293] | -19.2 ± 1.9 (2.4; 0.81) | 35.4 ± 2.1 (2.6; 0.79) | 54.6 ± 2.4 (2.5; 0.95) |
| E[λ_dn 7293] | -14.1 ± 1.1 (1.5; 0.79) | 23.9 ± 1.3 (1.6; 0.77) | 37.9 ± 1.5 (1.6; 0.94) |
| E[λ_up−λ_dn 7293] | -5.13 ± 0.85 (0.99; 0.86) | 11.5 ± 0.92 (1.1; 0.85) | 16.7 ± 1 (1; 0.96) |
