# Linear band, nested simulation and n* on the PJM 5-bus base case (2-D) (hypothetical demonstration: inflated)

Model: Gaussian errors, rho 0.5 (the Gaussian rho 0.5 model of pjm5_steps), sd 10% of load (B 32, D 26 MW), forecast B/C/D 320/220/260 MW, Solitude $100. Statistics at bus B in $/MWh (E, excess) or probability (P). Region integrals exact (polar quadrature, se 0); 62 OPF solves (region exploration), 344 s in total, 2000 draws per (set, variant). Seeds: draws [20261202, 0] (NY) and [20261202, 1] (ERCOT; scaled and 2x sets reuse its e), bootstrap [20261202, 2, crc32(set label)] per set, in the table (1000 resamples), region exploration fx.SEED = 20261030.

Nearest corner (vertex with >= 3 distinct bus-B prices [np.float64(30.0), np.float64(84.1), np.float64(111.0), np.float64(119.9)]): at (77.1, 121.6) MW (xi_B, xi_D) from the forecast, Mahalanobis distance 4.68 error sd (rho 0.5 covariance).

## Delta (results/<iso>_param_table/tracking.parquet)

| set | bias (sd units) | log s | rho (Fisher-z row, added to rho) |
|---|---|---|---|
| ERCOT x2 all Delta (hypothetical) | 0.9770 | 0.416 | 0.247 |

Bias draws: b = Delta_b sd (L e), Cov Delta_b^2 D C D; spread: log s = Delta_s e; rho clipped to (-0.95, 0.95). '2x ERCOT bias error (hypothetical)' doubles only the ERCOT bias Delta (Delta_b = 2 x ERCOT): a stress case, not an ERCOT result; its spread and rho variants equal ERCOT's and are not repeated. 'x k all Delta' sets scale every Delta by k (rho still clipped to (-0.95, 0.95), which the linear band ignores): hypothetical, not a result for that ISO.

## Sensitivities at theta0 (exact score) and central finite difference

| statistic | d/db_B (per MW) | d/db_D | d/dlog s | d/drho | max rel. diff to FD |
|---|---|---|---|---|---|
| E[lam_B] | 0.06551 | 0.04582 | 1.669 | -0.4982 | 6.0e-04 |
| P(lam_B>25) | 0.0007647 | 0 | 0.05782 | 0 | 1.9e-04 |
| P(lam_B>50) | 0.0006849 | 0 | 0.0528 | 0 | 2.0e-04 |
| P(lam_B>100) | 9.301e-05 | 2.69e-05 | 0.01044 | 0.001903 | 9.0e-04 |
| E(lam_B-25)+ | 0.04419 | 0.0009636 | 3.518 | 0.0681 | 2.6e-04 |
| E(lam_B-50)+ | 0.02667 | 0.000963 | 2.173 | 0.0681 | 3.1e-04 |
| E(lam_B-100)+ | 0.001848 | 0.0005342 | 0.2074 | 0.03781 | 8.9e-04 |

## Nested vs linear

Q0 = value at theta0; B = linear band; B_fd the same from finite differences; mean - Q0 and sd are nested (sd with its bootstrap se over the draws); ratio = nested sd / B, with se = sd se / B; n* = Var(single sample) / B^2.
B = 0* marks a sensitivity below 1e-06 max|S|, i.e. exactly 0 (P(lam_B>25), P(lam_B>50): d/db_D and d/drho are 0, the event depends on xi_B only and the sds are fixed); the nested sd there is quadrature noise and sd/B, n* are NaN.

| set | variant | statistic | Q0 | B | B_fd | mean - Q0 (se) | sd (se) | q05 | q95 | sd / B (se) | n* | same-price region |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ERCOT x2 all Delta (hypothetical) | bias | E[lam_B] | 23.25 | 2.817 | 2.817 | 1.81 (0.16) | 7.361 (0.35) | 18.32 | 38.86 | 2.61 (0.12) | 5.25 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | bias | P(lam_B>25) | 0.009069 | 0.02391 | 0.02391 | 0.0356 (0.002) | 0.09002 (0.0044) | 4.877e-05 | 0.2293 | 3.77 (0.19) | 15.7 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | bias | P(lam_B>50) | 0.007999 | 0.02141 | 0.02142 | 0.0337 (0.0019) | 0.08606 (0.0044) | 4.027e-05 | 0.2156 | 4.02 (0.20) | 17.3 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | bias | P(lam_B>100) | 0.001004 | 0.003303 | 0.003304 | 0.0122 (0.00086) | 0.03848 (0.0029) | 1.558e-06 | 0.06938 | 11.65 (0.89) | 92 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | bias | E(lam_B-25)+ | 0.5139 | 1.394 | 1.394 | 2.44 (0.14) | 6.428 (0.36) | 0.002558 | 15.04 | 4.61 (0.26) | 17.1 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | bias | E(lam_B-50)+ | 0.3086 | 0.8464 | 0.8466 | 1.59 (0.095) | 4.264 (0.25) | 0.00153 | 9.713 | 5.04 (0.29) | 18.1 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | bias | E(lam_B-100)+ | 0.01995 | 0.06562 | 0.06563 | 0.243 (0.017) | 0.7641 (0.058) | 3.092e-05 | 1.378 | 11.64 (0.89) | 92 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | spread | E[lam_B] | 23.25 | 0.6943 | 0.6947 | 1.36 (0.06) | 2.705 (0.12) | 23.16 | 30.26 | 3.90 (0.17) | 86.4 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | P(lam_B>25) | 0.009069 | 0.02405 | 0.02405 | 0.0192 (0.00096) | 0.04297 (0.0015) | 1.355e-06 | 0.1192 | 1.79 (0.06) | 15.5 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | P(lam_B>50) | 0.007999 | 0.02196 | 0.02197 | 0.0187 (0.00093) | 0.04175 (0.0015) | 8.62e-07 | 0.1148 | 1.90 (0.07) | 16.5 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | P(lam_B>100) | 0.001004 | 0.004342 | 0.004346 | 0.00988 (0.00051) | 0.02283 (0.001) | 4.299e-10 | 0.05823 | 5.26 (0.23) | 53.2 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | E(lam_B-25)+ | 0.5139 | 1.463 | 1.464 | 1.46 (0.074) | 3.297 (0.13) | 5.341e-05 | 8.881 | 2.25 (0.09) | 15.5 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | E(lam_B-50)+ | 0.3086 | 0.9039 | 0.9042 | 0.992 (0.05) | 2.25 (0.097) | 2.939e-05 | 5.99 | 2.49 (0.11) | 15.8 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | E(lam_B-100)+ | 0.01995 | 0.08627 | 0.08635 | 0.198 (0.011) | 0.481 (0.038) | 8.542e-09 | 1.152 | 5.58 (0.44) | 53.2 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E[lam_B] | 23.25 | 0.1233 | 0.1233 | 0.0103 (0.0027) | 0.1219 (0.002) | 23.07 | 23.48 | 0.99 (0.02) | 2.74e+03 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | P(lam_B>25) | 0.009069 | 0* | 0 | -3.16e-07 (3.4e-08) | 1.533e-06 (4.2e-07) | 0.009068 | 0.009069 | nan (nan) | nan | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | P(lam_B>50) | 0.007999 | 0* | 0 | -1.78e-07 (1.8e-08) | 8.215e-07 (2.4e-07) | 0.007999 | 0.007999 | nan (nan) | nan | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | P(lam_B>100) | 0.001004 | 0.0004709 | 0.0004709 | 5.97e-05 (1e-05) | 0.0004593 (6.5e-06) | 0.0004086 | 0.001988 | 0.98 (0.01) | 4.52e+03 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E(lam_B-25)+ | 0.5139 | 0.01685 | 0.01685 | 0.00213 (0.00037) | 0.01645 (0.00023) | 0.4925 | 0.5491 | 0.98 (0.01) | 1.17e+05 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E(lam_B-50)+ | 0.3086 | 0.01685 | 0.01685 | 0.00213 (0.00037) | 0.01644 (0.00023) | 0.2872 | 0.3438 | 0.98 (0.01) | 4.56e+04 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E(lam_B-100)+ | 0.01995 | 0.009355 | 0.009355 | 0.00119 (0.0002) | 0.009126 (0.00013) | 0.008118 | 0.0395 | 0.98 (0.01) | 4.53e+03 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | all | E[lam_B] | 23.25 | 2.904 | 2.904 | 2.78 (0.18) | 8.02 (0.32) | 18.47 | 42.37 | 2.76 (0.11) | 4.94 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | all | P(lam_B>25) | 0.009069 | 0.03391 | 0.03392 | 0.0481 (0.0022) | 0.09912 (0.0041) | 5.848e-08 | 0.2646 | 2.92 (0.12) | 7.82 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | all | P(lam_B>50) | 0.007999 | 0.03067 | 0.03068 | 0.0461 (0.0021) | 0.09553 (0.004) | 4.15e-08 | 0.2515 | 3.11 (0.13) | 8.43 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | all | P(lam_B>100) | 0.001004 | 0.005476 | 0.00548 | 0.0211 (0.0011) | 0.04936 (0.0025) | 3.499e-11 | 0.1225 | 9.01 (0.45) | 33.5 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | all | E(lam_B-25)+ | 0.5139 | 2.021 | 2.022 | 3.49 (0.16) | 7.332 (0.31) | 2.603e-06 | 19.13 | 3.63 (0.15) | 8.13 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | all | E(lam_B-50)+ | 0.3086 | 1.238 | 1.239 | 2.33 (0.11) | 4.941 (0.21) | 1.417e-06 | 12.75 | 3.99 (0.17) | 8.43 | 0.813 |
| ERCOT x2 all Delta (hypothetical) | all | E(lam_B-100)+ | 0.01995 | 0.1088 | 0.1089 | 0.42 (0.022) | 0.9823 (0.049) | 6.952e-10 | 2.423 | 9.03 (0.45) | 33.5 | 0.813 |
