# Linear-response range of the tail mean, texas2k (raw ISO forecast errors, actual - forecast)

theta0 samples: n = 100000 LMPs from results/texas2k_nested/nested_all_T/samples.parquet (no new OPF solves; the run's 100000 theta0 solves are reused). Scores regenerated from seed 20261950 (np.random.default_rng, blocks of 5000, family skewt); check: B of E[lambda] per group reproduces the run's delta.parquet to max relative deviation 4.7e-12 (asserted < 1e-6). Time: model + scores 559 s, intervals 0.5 s.

T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh), c the 0.9 quantile of the theta0 LMPs (as ny_bootstrap.tail_mean_stats). grad T = (grad E[(lambda-c)+] - (T - c) grad P) / P, B_T = sqrt(grad T^T Sigma grad T) per parameter group (Sigma the group's covariance of reference changes; rho_up / rho_dn and nug_up / nug_dn the secant steps; 'all' pools bias, spread, tail, skew, rho, nug with block-diagonal Sigma). B^2 is debiased (B^2 = grad^T Sigma grad - tr(Sigma V)) with se from cn.band's influence variance applied to the influence f_T = ((lambda-c)+ - (T-c) 1{lambda>c}) / P, plus the plug-in terms of E-hat and P-hat in grad T (parquet se_B2; se_B2_noplugin without them). The debiasing omits the O(1/n) bias from the noise of E-hat and P-hat in grad T (rank 2, small: +0.012 +- 0.021 in a review check). Where the debiased B^2 <= 0 the row is 'unresolved' and shows B^2 ± se with the upper bound sqrt(max(B^2 + 2 se, 0)). B_naive = sqrt(grad T^T Sigma grad T) not debiased; the last column is sqrt(tr(Sigma V)), the bias subtracted from B_naive^2. Spread at fixed b. Units: T, se_T, B, se, B_naive in $/MWh; B^2 in ($/MWh)^2.

| bus | c | T ± se | group | B_T ± se | B_naive | sqrt(subtracted bias of B²) |
|---|---|---|---|---|---|---|
| 7293 | 234.97 | 1358 ± 27 | bias | 1.34e+03 ± 77 | 1.35e+03 | 1.3e+02 |
| 7049 | 38.29 | 535.3 ± 12 | bias | 250 ± 36 | 257 | 61 |
| 7293 | 234.97 | 1358 ± 27 | spread | 582 ± 1.2e+02 | 624 | 2.2e+02 |
| 7049 | 38.29 | 535.3 ± 12 | spread | 210 ± 56 | 233 | 1e+02 |
| 7293 | 234.97 | 1358 ± 27 | tail | unresolved (upper bound 150): B² = -4.77e+03 ± 1.4e+04 | 127 | 1.4e+02 |
| 7049 | 38.29 | 535.3 ± 12 | tail | unresolved (upper bound 49.7): B² = -3.89e+03 ± 3.2e+03 | 29.8 | 69 |
| 7293 | 234.97 | 1358 ± 27 | skew | 195 ± 1e+02 | 261 | 1.7e+02 |
| 7049 | 38.29 | 535.3 ± 12 | skew | 60.8 ± 59 | 102 | 82 |
| 7293 | 234.97 | 1358 ± 27 | rho | 158 ± 20 | 160 | 20 |
| 7049 | 38.29 | 535.3 ± 12 | rho | 60.6 ± 9.1 | 61.3 | 9.3 |
| 7293 | 234.97 | 1358 ± 27 | rho_up | 158 ± 20 | 159 | 20 |
| 7049 | 38.29 | 535.3 ± 12 | rho_up | 60.5 ± 9.1 | 61.2 | 9.3 |
| 7293 | 234.97 | 1358 ± 27 | rho_dn | 165 ± 20 | 166 | 20 |
| 7049 | 38.29 | 535.3 ± 12 | rho_dn | 63 ± 9.5 | 63.8 | 9.7 |
| 7293 | 234.97 | 1358 ± 27 | nug | 337 ± 2.1e+03 | 1.01e+03 | 9.5e+02 |
| 7049 | 38.29 | 535.3 ± 12 | nug | unresolved (upper bound 607): B² = -1.59e+05 ± 2.6e+05 | 165 | 4.3e+02 |
| 7293 | 234.97 | 1358 ± 27 | nug_up | unresolved (upper bound 2.34e+03): B² = -3.92e+05 ± 2.9e+06 | 1.3e+03 | 1.4e+03 |
| 7049 | 38.29 | 535.3 ± 12 | nug_up | 195 ± 1.7e+03 | 679 | 6.5e+02 |
| 7293 | 234.97 | 1358 ± 27 | nug_dn | 1.54e+03 ± 1e+03 | 1.8e+03 | 9.4e+02 |
| 7049 | 38.29 | 535.3 ± 12 | nug_dn | unresolved (upper bound 721): B² = -984 ± 2.6e+05 | 428 | 4.3e+02 |
| 7293 | 234.97 | 1358 ± 27 | all | 1.52e+03 ± 4.3e+02 | 1.82e+03 | 1e+03 |
| 7049 | 38.29 | 535.3 ± 12 | all | unresolved (upper bound 700): B² = -4.96e+04 ± 2.7e+05 | 403 | 4.6e+02 |
