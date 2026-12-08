# NY paired nug runs (common random numbers)

n = 1000000 samples per arm, arms nug = (0.3, 0.5, 0.7) (equal-fit refits, corr_params), same raw normals per batch (batch 20000; batch j: default_rng(SeedSequence(20261920, spawn_key=(j,))), seed = CASES['ny'] seed + 20; results depend on seed and batch size, not on workers), skew-t copula, marginal shapes zone_shapes default. Units: λ $/MWh, P dimensionless. P(λ>thr): thr = 0.9 quantile of the nug = 0.5 arm, shared by all arms.

OPF solves: 3000000 (3000030 LP solves incl. 30 re-solves), OPF time 7256 s (sum over chunks), solve wall time 2353 s, workers 4, pilot seed 20262920.

## Arm means ± se

| statistic | nug 0.3 | nug 0.5 | nug 0.7 |
|---|---|---|---|
| E[λ1486] | 33.4 ± 0.041 | 33.3 ± 0.037 | 33.1 ± 0.034 |
| E[λ1493] | 32.5 ± 0.038 | 32.4 ± 0.034 | 32.3 ± 0.031 |
| P(λ1486>32.46) | 0.0986 ± 0.0003 | 0.0992 ± 0.0003 | 0.0997 ± 0.0003 |
| P(λ1493>31.50) | 0.0895 ± 0.00029 | 0.091 ± 0.00029 | 0.0927 ± 0.00029 |
| P(shed) | 0.000349 ± 1.9e-05 | 0.000283 ± 1.7e-05 | 0.000237 ± 1.5e-05 |
| E[λ_up 1486] | 33.4 ± 0.041 | 33.3 ± 0.037 | 33.1 ± 0.034 |
| E[λ_dn 1486] | 33.4 ± 0.041 | 33.3 ± 0.037 | 33.1 ± 0.034 |
| E[λ_up−λ_dn 1486] | 1.66e-07 ± 6.9e-08 | 8.46e-08 ± 1e-08 | 1.62e-07 ± 8.1e-08 |

## Paired differences f(nug_b) − f(nug_a) as labelled in each column (not always high − low) ± paired se (unpaired se; ratio paired/unpaired)

| statistic | f(0.3)−f(0.5) | f(0.7)−f(0.5) | f(0.7)−f(0.3) |
|---|---|---|---|
| E[λ1486] | 0.136 ± 0.023 (0.055; 0.42) | -0.12 ± 0.024 (0.05; 0.48) | -0.256 ± 0.035 (0.053; 0.66) |
| E[λ1493] | 0.126 ± 0.021 (0.051; 0.42) | -0.11 ± 0.022 (0.047; 0.48) | -0.236 ± 0.032 (0.049; 0.66) |
| P(λ1486>32.46) | -0.000625 ± 0.00018 (0.00042; 0.42) | 0.000409 ± 0.00019 (0.00042; 0.45) | 0.00103 ± 0.00025 (0.00042; 0.60) |
| P(λ1493>31.50) | -0.0015 ± 0.00019 (0.00041; 0.47) | 0.00166 ± 0.0002 (0.00041; 0.50) | 0.00316 ± 0.00026 (0.00041; 0.63) |
| P(shed) | 6.6e-05 ± 1.3e-05 (2.5e-05; 0.51) | -4.6e-05 ± 1.2e-05 (2.3e-05; 0.54) | -0.000112 ± 1.7e-05 (2.4e-05; 0.72) |
| E[λ_up 1486] | 0.136 ± 0.023 (0.055; 0.42) | -0.12 ± 0.024 (0.05; 0.48) | -0.256 ± 0.035 (0.053; 0.66) |
| E[λ_dn 1486] | 0.136 ± 0.023 (0.055; 0.42) | -0.12 ± 0.024 (0.05; 0.48) | -0.256 ± 0.035 (0.053; 0.66) |
| E[λ_up−λ_dn 1486] | 8.16e-08 ± 6.9e-08 (6.9e-08; 1.00) | 7.72e-08 ± 8.1e-08 (8.1e-08; 1.00) | -4.47e-09 ± 1.1e-07 (1.1e-07; 1.00) |
