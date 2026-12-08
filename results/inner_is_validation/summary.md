# Inner importance sampling validation for T = E[lambda | lambda > c]

## Synthetic nested run against the exact nested variance

Two-bus Gaussian, d = 100, B = 100 draws, R = 1000 (500 from p_b + 500 per bus, 1500 solves per draw), 10 replicates (seed 20261214), alpha 0.5, t4 components at scale 1. Ratio = (nested var of T over draws - mean inner noise) / exact nested var; 1 means the inner noise is removed correctly. E = placement error in sd units. se = replicate scatter combined with the se of the exact variance (exact_relse = sqrt((kurtosis - 1) / 2000), 2000 draws). The four rows are not independent (E = 0 and 1 share the thetas, buses A and B share the draws, the exact variance is fixed per bus), so no pooled se is given. noise_share = mean inner noise / nested var: at R = 1000 the inner noise is only a small part of the nested variance, so this table is a weak test of the noise estimate; see the next table.

|     E | bus   |   r_strat |   r_iid |   exact_relse |   keff_min |   keff_med |   max_w |   mean_w |   dropped |   exact_var |   r_strat_se |   noise_share |
|------:|:------|----------:|--------:|--------------:|-----------:|-----------:|--------:|---------:|----------:|------------:|-------------:|--------------:|
| 0.000 | A     |     0.950 |   0.950 |         0.040 |     25.973 |    107.562 |   2.969 |    0.999 |         0 |       0.013 |        0.081 |         0.039 |
| 0.000 | B     |     0.918 |   0.918 |         0.041 |      1.296 |     65.166 |   2.969 |    0.999 |         0 |       0.013 |        0.085 |         0.096 |
| 1.000 | A     |     0.943 |   0.943 |         0.040 |      5.094 |     74.847 |   2.961 |    1.000 |         0 |       0.013 |        0.085 |         0.058 |
| 1.000 | B     |     0.966 |   0.966 |         0.041 |      1.217 |     48.902 |   2.961 |    1.000 |         0 |       0.013 |        0.097 |         0.102 |

## Direct check of the stratified noise estimate

At fixed theta (E = 1) the inner sampling is repeated with many seeds. ratio = (variance over seeds of T) / (mean over seeds of the stratified noise variance); 1 if the estimate is unbiased. Mean over the thetas; se_theta = scatter of the per-theta ratios / sqrt(n_theta), se_seed = normal-theory se from the number of seeds (T is not normal, so it is indicative). R = 100 makes the noise large.

|    R | bus   |   n_theta |   n_seed |   ratio_strat |   se_theta |   ratio_iid |   se_seed |
|-----:|:------|----------:|---------:|--------------:|-----------:|------------:|----------:|
|  100 | A     |         8 |      200 |         1.525 |      0.175 |       1.537 |     0.054 |
|  100 | B     |         8 |      200 |         1.913 |      0.238 |       1.927 |     0.068 |
| 1000 | A     |         8 |      200 |         1.105 |      0.062 |       1.102 |     0.039 |
| 1000 | B     |         8 |      200 |         1.512 |      0.192 |       1.511 |     0.054 |

## Texas draws 64 and 76 (variant all), IS against plain sampling

IS: 3 replicates x N = 1500 solves per draw (alpha 0.5), seeds [20261217, rep, draw]; mean over replicates, se from the stratified noise estimate / sqrt(3); rep_sd is the scatter of the replicate T (se of a single replicate). Plain: R = 10000 per draw, delta-method se. z = (IS - plain) / sqrt(se_IS^2 + se_plain^2). T in $/MWh, c = 0.9 quantile of theta0.

|   draw |      bus |     c |   T_is |   se_is |   rep_sd |   T_plain |   se_plain |   keff_min |   keff_max |      z |
|-------:|---------:|------:|-------:|--------:|---------:|----------:|-----------:|-----------:|-----------:|-------:|
|     64 | 7.05e+03 |  38.3 |   75.6 |    4.21 |     2.11 |        57 |       11.1 |       63.6 |       75.2 |  1.56  |
|     64 | 7.29e+03 | 235   |  314   |   12.2  |    27.2  |       280 |       29.3 |       17.9 |       31.9 |  1.06  |
|     76 | 7.05e+03 |  38.3 |  274   |   21.9  |    12.3  |       360 |      115   |       70.9 |       78.7 | -0.742 |
|     76 | 7.29e+03 | 235   |  289   |    4.93 |     3.41 |       308 |       25.2 |       70.3 |       76.2 | -0.754 |

