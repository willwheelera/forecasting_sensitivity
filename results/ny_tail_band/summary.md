# Linear-response range of the tail mean, ny (raw ISO forecast errors, actual - forecast)

theta0 samples: n = 100000 LMPs from results/ny_nested/nested_all_T/samples.parquet (no new OPF solves; the run's 100000 theta0 solves are reused). Scores regenerated from seed 20261900 (np.random.default_rng, blocks of 5000, family skewt); check: B of E[lambda] per group reproduces the run's delta.parquet to max relative deviation 2.3e-10 (asserted < 1e-6). Time: model + scores 796 s, intervals 0.5 s.

T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh), c the 0.9 quantile of the theta0 LMPs (as ny_bootstrap.tail_mean_stats). grad T = (grad E[(lambda-c)+] - (T - c) grad P) / P, B_T = sqrt(grad T^T Sigma grad T) per parameter group (Sigma the group's covariance of reference changes; rho_up / rho_dn and nug_up / nug_dn the secant steps; 'all' pools bias, spread, tail, skew, rho, nug with block-diagonal Sigma). B^2 is debiased (B^2 = grad^T Sigma grad - tr(Sigma V)) with se from cn.band's influence variance applied to the influence f_T = ((lambda-c)+ - (T-c) 1{lambda>c}) / P, plus the plug-in terms of E-hat and P-hat in grad T (parquet se_B2; se_B2_noplugin without them). The debiasing omits the O(1/n) bias from the noise of E-hat and P-hat in grad T (rank 2, small: +0.012 +- 0.021 in a review check). Where the debiased B^2 <= 0 the row is 'unresolved' and shows B^2 ± se with the upper bound sqrt(max(B^2 + 2 se, 0)). B_naive = sqrt(grad T^T Sigma grad T) not debiased; the last column is sqrt(tr(Sigma V)), the bias subtracted from B_naive^2. Spread at fixed b. Units: T, se_T, B, se, B_naive in $/MWh; B^2 in ($/MWh)^2.

| bus | c | T ± se | group | B_T ± se | B_naive | sqrt(subtracted bias of B²) |
|---|---|---|---|---|---|---|
| 1486 | 32.49 | 53.31 ± 1.8 | bias | 18.6 ± 3 | 19.2 | 4.7 |
| 1493 | 31.50 | 52.39 ± 1.8 | bias | 11.2 ± 2.7 | 12.1 | 4.8 |
| 1486 | 32.49 | 53.31 ± 1.8 | spread | 11.6 ± 5.6 | 17.9 | 14 |
| 1493 | 31.50 | 52.39 ± 1.8 | spread | 8.34 ± 7.1 | 16 | 14 |
| 1486 | 32.49 | 53.31 ± 1.8 | tail | unresolved (upper bound 15.4): B² = -48.9 ± 1.4e+02 | 12.7 | 14 |
| 1493 | 31.50 | 52.39 ± 1.8 | tail | unresolved (upper bound 15.6): B² = -42.4 ± 1.4e+02 | 13 | 15 |
| 1486 | 32.49 | 53.31 ± 1.8 | skew | unresolved (upper bound 9.94): B² = -8.8 ± 54 | 8.6 | 9.1 |
| 1493 | 31.50 | 52.39 ± 1.8 | skew | unresolved (upper bound 10.2): B² = -3.63 ± 54 | 8.92 | 9.1 |
| 1486 | 32.49 | 53.31 ± 1.8 | rho | 5.03 ± 2.3 | 5.5 | 2.2 |
| 1493 | 31.50 | 52.39 ± 1.8 | rho | 5.96 ± 2.3 | 6.37 | 2.2 |
| 1486 | 32.49 | 53.31 ± 1.8 | rho_up | 5.71 ± 2.6 | 6.25 | 2.5 |
| 1493 | 31.50 | 52.39 ± 1.8 | rho_up | 6.77 ± 2.6 | 7.23 | 2.5 |
| 1486 | 32.49 | 53.31 ± 1.8 | rho_dn | 4.68 ± 2.1 | 5.12 | 2.1 |
| 1493 | 31.50 | 52.39 ± 1.8 | rho_dn | 5.54 ± 2.1 | 5.92 | 2.1 |
| 1486 | 32.49 | 53.31 ± 1.8 | nug | 19.3 ± 1.6e+02 | 66.5 | 64 |
| 1493 | 31.50 | 52.39 ± 1.8 | nug | 22.4 ± 1.4e+02 | 67.7 | 64 |
| 1486 | 32.49 | 53.31 ± 1.8 | nug_up | 17.3 ± 1.8e+02 | 66.5 | 64 |
| 1493 | 31.50 | 52.39 ± 1.8 | nug_up | 20.2 ± 1.6e+02 | 67.5 | 64 |
| 1486 | 32.49 | 53.31 ± 1.8 | nug_dn | 12.3 ± 95 | 40.6 | 39 |
| 1493 | 31.50 | 52.39 ± 1.8 | nug_dn | 14.2 ± 85 | 41.3 | 39 |
| 1486 | 32.49 | 53.31 ± 1.8 | all | 28.7 ± 1.1e+02 | 73.3 | 67 |
| 1493 | 31.50 | 52.39 ± 1.8 | all | 26.2 ± 1.2e+02 | 72.6 | 68 |
