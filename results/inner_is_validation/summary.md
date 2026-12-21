# Inner importance sampling validation for T = E[lambda | lambda > c]

## Synthetic nested run against the exact nested variance

Two-bus Gaussian, d = 100, B = 100 draws, R = 1000 (500 from p_b + 500 per bus, 1500 solves per draw), 10 replicates (seed 20261214), alpha 0.5, t4 components at scale 1. Ratio = (nested var of T over draws - mean inner noise) / exact nested var; 1 means the inner noise is removed correctly. E = placement error in sd units. se = replicate scatter combined with the se of the exact variance (exact_relse = sqrt((kurtosis - 1) / 2000), 2000 draws). The four rows are not independent (E = 0 and 1 share the thetas, buses A and B share the draws, the exact variance is fixed per bus), so no pooled se is given. noise_share = mean inner noise / nested var: at R = 1000 the inner noise is only a small part of the nested variance, so this table is a weak test of the noise estimate; see the next table.

|     E | bus   |   r_strat |   r_iid |   exact_relse |   keff_min |   keff_med |   max_w |   mean_w |   dropped |   exact_var |   r_strat_se |   noise_share |
|------:|:------|----------:|--------:|--------------:|-----------:|-----------:|--------:|---------:|----------:|------------:|-------------:|--------------:|
| 0.000 | A     |     0.951 |   0.951 |         0.040 |     25.974 |    107.663 |   2.967 |    0.999 |         0 |       0.013 |        0.083 |         0.038 |
| 0.000 | B     |     0.909 |   0.909 |         0.041 |     49.666 |    122.366 |   2.967 |    0.999 |         0 |       0.013 |        0.080 |         0.034 |
| 1.000 | A     |     0.943 |   0.943 |         0.040 |      5.094 |     75.092 |   2.962 |    1.000 |         0 |       0.013 |        0.085 |         0.058 |
| 1.000 | B     |     0.928 |   0.928 |         0.041 |      5.291 |     84.528 |   2.962 |    1.000 |         0 |       0.013 |        0.086 |         0.052 |

## Direct check of the stratified noise estimate

At fixed theta (E = 1) the inner sampling is repeated with many seeds. ratio = (variance over seeds of T) / (mean over seeds of the stratified noise variance); 1 if the estimate is unbiased. Mean over the thetas; se_theta = scatter of the per-theta ratios / sqrt(n_theta), se_seed = normal-theory se from the number of seeds (T is not normal, so it is indicative). R = 100 makes the noise large.

|    R | bus   |   n_theta |   n_seed |   ratio_strat |   se_theta |   ratio_iid |   se_seed |
|-----:|:------|----------:|---------:|--------------:|-----------:|------------:|----------:|
|  100 | A     |         8 |      200 |         1.530 |      0.174 |       1.543 |     0.054 |
|  100 | B     |         8 |      200 |         1.337 |      0.119 |       1.347 |     0.047 |
| 1000 | A     |         8 |      200 |         1.092 |      0.059 |       1.090 |     0.039 |
| 1000 | B     |         8 |      200 |         1.036 |      0.044 |       1.034 |     0.037 |

## Jackknife noise estimate (10 groups) at fixed theta

Same thetas (E = 1) and seeds as the direct check above. ratio_jk = (variance over seeds of the plain T) / (mean over seeds of the 10-group jackknife variance v_jk of lmpsens.nested.jackknife_tail); 1 if v_jk is unbiased for the noise variance of T. Mean over thetas; se_boot = bootstrap se over the seeds (whole replications) of each theta's ratio, combined over thetas (independent); se_theta = scatter of the per-theta ratios / sqrt(n_theta). bias = mean over seeds and thetas of (estimate - exact T) in the units of T (dimensionless Gaussian problem) (T_exact from 400k draws, its own error not included); T = plain ratio estimate, T_jk = jackknife-corrected; se_bias = sampling se over seeds.

|    R | bus   |   n_theta |   n_seed |   n_ok_min |   ratio_jk |   se_boot |   se_theta |   bias_T |   bias_Tjk |   se_bias_T |   se_bias_Tjk |
|-----:|:------|----------:|---------:|-----------:|-----------:|----------:|-----------:|---------:|-----------:|------------:|--------------:|
|  100 | A     |         8 |     1000 |       1000 |     0.7287 |    0.0261 |     0.0566 |   0.0212 |    -0.0026 |      0.0011 |        0.0012 |
|  100 | B     |         8 |     1000 |        998 |     0.7533 |    0.0234 |     0.0568 |   0.0199 |    -0.0001 |      0.0010 |        0.0011 |
| 1000 | A     |         8 |     1000 |       1000 |     0.9769 |    0.0191 |     0.0132 |   0.0037 |     0.0018 |      0.0003 |        0.0003 |
| 1000 | B     |         8 |     1000 |       1000 |     1.0008 |    0.0192 |     0.0110 |   0.0036 |     0.0020 |      0.0003 |        0.0003 |

## Texas draws 64 and 76 (variant all), IS against plain sampling

IS: 3 replicates x N = 1500 solves per draw (alpha 0.5), seeds [20261217, rep, draw]; mean over replicates, se from the stratified noise estimate / sqrt(3); rep_sd is the scatter of the replicate T (se of a single replicate). Plain: R = 10000 per draw, delta-method se. z = (IS - plain) / sqrt(se_IS^2 + se_plain^2). T in $/MWh, c = 0.9 quantile of theta0.

|   draw |      bus |     c |   T_is |   se_is |   rep_sd |   T_plain |   se_plain |   keff_min |   keff_max |      z |
|-------:|---------:|------:|-------:|--------:|---------:|----------:|-----------:|-----------:|-----------:|-------:|
|     64 | 7.05e+03 |  38.3 |   75.6 |    4.21 |     2.11 |        57 |       11.1 |       63.6 |       75.2 |  1.56  |
|     64 | 7.29e+03 | 235   |  312   |   11.9  |    25.8  |       280 |       29.3 |       17.9 |       31.9 |  1.01  |
|     76 | 7.05e+03 |  38.3 |  274   |   21.9  |    12.3  |       360 |      115   |       70.9 |       78.7 | -0.742 |
|     76 | 7.29e+03 | 235   |  288   |    4.8  |     4.07 |       308 |       25.2 |       70.3 |       76.2 | -0.801 |

