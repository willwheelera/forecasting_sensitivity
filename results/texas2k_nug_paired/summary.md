# texas2k paired nug runs (common random numbers)

n = 300000 samples per arm, arms nug = (0.3, 0.5, 0.7) (equal-fit refits, corr_params), same raw normals per batch (batch 20000; batch j: default_rng(SeedSequence(20261970, spawn_key=(j,))), seed = CASES['texas2k'] seed + 20; results depend on seed and batch size, not on workers), skew-t copula, marginal shapes zone_shapes default. Units: λ $/MWh, P dimensionless. P(λ>thr): thr = 0.9 quantile of the nug = 0.5 arm, shared by all arms.

OPF solves: 900000 (900400 LP solves incl. 400 re-solves), OPF time 19766 s (sum over chunks), solve wall time 7275 s, workers 4, pilot seed 20262970.

## Arm means ± se

| statistic | nug 0.3 | nug 0.5 | nug 0.7 |
|---|---|---|---|
| E[λ7293] | 343 ± 1.9 | 356 ± 2 | 373 ± 2.1 |
| E[λ7049] | 103 ± 0.91 | 107 ± 0.93 | 114 ± 0.98 |
| P(λ7293>235.74) | 0.0681 ± 0.00046 | 0.1 ± 0.00055 | 0.143 ± 0.00064 |
| P(λ7049>38.61) | 0.0917 ± 0.00053 | 0.0981 ± 0.00054 | 0.116 ± 0.00059 |
| P(shed) | 0.0198 ± 0.00025 | 0.0212 ± 0.00026 | 0.023 ± 0.00027 |
| E[λ_up 7293] | 344 ± 2 | 357 ± 2 | 373 ± 2.1 |
| E[λ_dn 7293] | 290 ± 1.2 | 299 ± 1.3 | 311 ± 1.3 |
| E[λ_up−λ_dn 7293] | 53.3 ± 0.8 | 57.2 ± 0.83 | 62.7 ± 0.87 |

## Paired differences f(nug_b) − f(nug_a) as labelled in each column (not always high − low) ± paired se (unpaired se; ratio paired/unpaired)

| statistic | f(0.3)−f(0.5) | f(0.7)−f(0.5) | f(0.7)−f(0.3) |
|---|---|---|---|
| E[λ7293] | -12.9 ± 1.3 (2.8; 0.46) | 16.9 ± 1.4 (2.9; 0.47) | 29.8 ± 1.9 (2.9; 0.66) |
| E[λ7049] | -4.55 ± 0.47 (1.3; 0.36) | 7.08 ± 0.5 (1.4; 0.37) | 11.6 ± 0.76 (1.3; 0.57) |
| P(λ7293>235.74) | -0.0319 ± 0.00041 (0.00072; 0.57) | 0.0434 ± 0.00046 (0.00084; 0.55) | 0.0753 ± 0.00059 (0.00079; 0.74) |
| P(λ7049>38.61) | -0.00638 ± 0.00031 (0.00076; 0.42) | 0.0182 ± 0.00037 (0.0008; 0.47) | 0.0246 ± 0.00048 (0.00079; 0.61) |
| P(shed) | -0.00144 ± 0.00017 (0.00037; 0.46) | 0.00179 ± 0.00017 (0.00038; 0.46) | 0.00323 ± 0.00024 (0.00037; 0.63) |
| E[λ_up 7293] | -13 ± 1.3 (2.8; 0.46) | 16.8 ± 1.4 (2.9; 0.47) | 29.8 ± 1.9 (2.9; 0.66) |
| E[λ_dn 7293] | -9.15 ± 0.77 (1.8; 0.44) | 11.3 ± 0.81 (1.8; 0.44) | 20.5 ± 1.1 (1.8; 0.62) |
| E[λ_up−λ_dn 7293] | -3.86 ± 0.66 (1.2; 0.57) | 5.52 ± 0.7 (1.2; 0.58) | 9.38 ± 0.9 (1.2; 0.76) |
