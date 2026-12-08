# Linear band, nested simulation and n* on the PJM 5-bus base case (2-D) (hypothetical demonstration: inflated_small)

Model: Gaussian errors, rho 0.5 (the Gaussian rho 0.5 model of pjm5_steps), sd 10% of load (B 32, D 26 MW), forecast B/C/D 320/220/260 MW, Solitude $100. Statistics at bus B in $/MWh (E, excess) or probability (P). Region integrals exact (polar quadrature, se 0); 62 OPF solves (region exploration), 61 s in total, 200 draws per (set, variant). Seeds: draws [20261202, 0] (NY) and [20261202, 1] (ERCOT; scaled and 2x sets reuse its e), bootstrap [20261202, 2] (1000 resamples), region exploration fx.SEED = 20261030.

Nearest corner (vertex with >= 3 distinct bus-B prices [np.float64(30.0), np.float64(84.1), np.float64(111.0), np.float64(119.9)]): at (77.1, 121.6) MW (xi_B, xi_D) from the forecast, Mahalanobis distance 4.68 error sd (rho 0.5 covariance).

## Delta (results/<iso>_param_table/tracking.parquet)

| set | bias (sd units) | log s | rho (Fisher-z row, added to rho) |
|---|---|---|---|
| ERCOT x2 all Delta (hypothetical) | 0.9770 | 0.416 | 0.247 |
| ERCOT x4 all Delta (hypothetical) | 1.9540 | 0.832 | 0.495 |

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

Q0 = value at theta0; B = linear band; B_fd the same from finite differences; mean - Q0 and sd are nested (sd with its bootstrap se over the draws); ratio = nested sd / B, with se = sd se / B; n* = Var(single sample) / B^2. B = 0* marks a sensitivity below 1e-06 max|S|, i.e. exactly 0 (P(lam_B > 25) and P(lam_B > 50) depend on xi_B only and the sds are fixed, so rho has no effect); the nested sd there is quadrature noise and sd/B, n* are NaN.

| set | variant | statistic | Q0 | B | B_fd | mean - Q0 (se) | sd (se) | q05 | q95 | sd / B (se) | n* | same-price region |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ERCOT x2 all Delta (hypothetical) | bias | E[lam_B] | 23.25 | 2.817 | 2.817 | 1.11 (0.39) | 5.55 (0.65) | 18.51 | 34.04 | 1.97 (0.23) | 5.25 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | bias | P(lam_B>25) | 0.009069 | 0.02391 | 0.02391 | 0.0256 (0.0048) | 0.06739 (0.0091) | 9.066e-05 | 0.1575 | 2.82 (0.38) | 15.7 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | bias | P(lam_B>50) | 0.007999 | 0.02141 | 0.02142 | 0.024 (0.0045) | 0.06383 (0.0088) | 7.536e-05 | 0.1467 | 2.98 (0.41) | 17.3 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | bias | P(lam_B>100) | 0.001004 | 0.003303 | 0.003304 | 0.00817 (0.0018) | 0.0254 (0.0045) | 2.983e-06 | 0.04207 | 7.69 (1.36) | 92 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | bias | E(lam_B-25)+ | 0.5139 | 1.394 | 1.394 | 1.72 (0.33) | 4.641 (0.67) | 0.004734 | 10.3 | 3.33 (0.48) | 17.1 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | bias | E(lam_B-50)+ | 0.3086 | 0.8464 | 0.8466 | 1.11 (0.21) | 3.035 (0.45) | 0.002779 | 6.538 | 3.59 (0.53) | 18.1 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | bias | E(lam_B-100)+ | 0.01995 | 0.06562 | 0.06563 | 0.162 (0.036) | 0.5038 (0.089) | 5.927e-05 | 0.8359 | 7.68 (1.36) | 92 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | spread | E[lam_B] | 23.25 | 0.6943 | 0.6947 | 1.78 (0.23) | 3.278 (0.36) | 23.16 | 32.78 | 4.72 (0.51) | 86.4 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | P(lam_B>25) | 0.009069 | 0.02405 | 0.02405 | 0.026 (0.0036) | 0.05089 (0.0047) | 5.99e-07 | 0.1523 | 2.12 (0.19) | 15.5 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | P(lam_B>50) | 0.007999 | 0.02196 | 0.02197 | 0.0253 (0.0035) | 0.04965 (0.0047) | 3.695e-07 | 0.1479 | 2.26 (0.21) | 16.5 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | P(lam_B>100) | 0.001004 | 0.004342 | 0.004346 | 0.0135 (0.002) | 0.02812 (0.0032) | 1.089e-10 | 0.08174 | 6.48 (0.73) | 53.2 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | E(lam_B-25)+ | 0.5139 | 1.463 | 1.464 | 1.98 (0.28) | 3.933 (0.39) | 2.298e-05 | 11.67 | 2.69 (0.27) | 15.5 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | E(lam_B-50)+ | 0.3086 | 0.9039 | 0.9042 | 1.34 (0.19) | 2.688 (0.27) | 1.26e-05 | 7.954 | 2.97 (0.30) | 15.8 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | spread | E(lam_B-100)+ | 0.01995 | 0.08627 | 0.08635 | 0.268 (0.039) | 0.5571 (0.063) | 2.164e-09 | 1.616 | 6.46 (0.73) | 53.2 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E[lam_B] | 23.25 | 0.1233 | 0.1233 | 0.0191 (0.0088) | 0.1243 (0.006) | 23.06 | 23.48 | 1.01 (0.05) | 2.74e+03 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | P(lam_B>25) | 0.009069 | 0* | 0 | -3.31e-07 (8e-08) | 1.131e-06 (3.2e-07) | 0.009068 | 0.009069 | nan (nan) | nan | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | P(lam_B>50) | 0.007999 | 0* | 0 | -1.83e-07 (4.1e-08) | 5.809e-07 (1.7e-07) | 0.007999 | 0.007999 | nan (nan) | nan | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | P(lam_B>100) | 0.001004 | 0.0004709 | 0.0004709 | 3.02e-05 (3.3e-05) | 0.0004711 (2.2e-05) | 0.0004058 | 0.002068 | 1.00 (0.05) | 4.52e+03 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E(lam_B-25)+ | 0.5139 | 0.01685 | 0.01685 | 0.00107 (0.0012) | 0.01687 (0.00077) | 0.4924 | 0.552 | 1.00 (0.05) | 1.17e+05 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E(lam_B-50)+ | 0.3086 | 0.01685 | 0.01685 | 0.00108 (0.0012) | 0.01687 (0.00077) | 0.2871 | 0.3467 | 1.00 (0.05) | 4.56e+04 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | rho | E(lam_B-100)+ | 0.01995 | 0.009355 | 0.009355 | 0.000601 (0.00066) | 0.009361 (0.00043) | 0.008062 | 0.0411 | 1.00 (0.05) | 4.53e+03 | 1.000 |
| ERCOT x2 all Delta (hypothetical) | all | E[lam_B] | 23.25 | 2.904 | 2.904 | 2.75 (0.52) | 7.37 (0.73) | 18.76 | 41.51 | 2.54 (0.25) | 4.94 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | all | P(lam_B>25) | 0.009069 | 0.03391 | 0.03392 | 0.0465 (0.0063) | 0.08903 (0.0087) | 1.048e-07 | 0.2403 | 2.63 (0.26) | 7.82 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | all | P(lam_B>50) | 0.007999 | 0.03067 | 0.03068 | 0.0449 (0.0061) | 0.08622 (0.0086) | 6.908e-08 | 0.2311 | 2.81 (0.28) | 8.43 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | all | P(lam_B>100) | 0.001004 | 0.005476 | 0.00548 | 0.0234 (0.0036) | 0.05076 (0.006) | 1.066e-11 | 0.1396 | 9.27 (1.10) | 33.5 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | all | E(lam_B-25)+ | 0.5139 | 2.021 | 2.022 | 3.49 (0.48) | 6.855 (0.71) | 4.275e-06 | 18.65 | 3.39 (0.35) | 8.13 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | all | E(lam_B-50)+ | 0.3086 | 1.238 | 1.239 | 2.36 (0.33) | 4.696 (0.5) | 2.369e-06 | 12.82 | 3.79 (0.40) | 8.43 | 0.870 |
| ERCOT x2 all Delta (hypothetical) | all | E(lam_B-100)+ | 0.01995 | 0.1088 | 0.1089 | 0.463 (0.071) | 1.004 (0.12) | 2.119e-10 | 2.748 | 9.23 (1.10) | 33.5 | 0.870 |
| ERCOT x4 all Delta (hypothetical) | bias | E[lam_B] | 23.25 | 5.633 | 5.634 | 6.19 (1.3) | 18.91 (2) | 14.57 | 73.99 | 3.36 (0.36) | 1.31 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | bias | P(lam_B>25) | 0.009069 | 0.04781 | 0.04782 | 0.101 (0.015) | 0.2145 (0.021) | 1.525e-07 | 0.6418 | 4.49 (0.45) | 3.93 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | bias | P(lam_B>50) | 0.007999 | 0.04283 | 0.04284 | 0.098 (0.015) | 0.2111 (0.021) | 1.21e-07 | 0.6244 | 4.93 (0.50) | 4.33 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | bias | P(lam_B>100) | 0.001004 | 0.006606 | 0.006607 | 0.052 (0.01) | 0.1438 (0.022) | 1.216e-09 | 0.3505 | 21.77 (3.36) | 23 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | bias | E(lam_B-25)+ | 0.5139 | 2.788 | 2.789 | 7.66 (1.2) | 17.33 (2) | 7.337e-06 | 49.56 | 6.22 (0.71) | 4.27 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | bias | E(lam_B-50)+ | 0.3086 | 1.693 | 1.693 | 5.19 (0.85) | 12.09 (1.5) | 4.241e-06 | 32.74 | 7.14 (0.87) | 4.51 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | bias | E(lam_B-100)+ | 0.01995 | 0.1312 | 0.1313 | 1.03 (0.2) | 2.841 (0.44) | 2.415e-08 | 6.961 | 21.65 (3.37) | 23 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | spread | E[lam_B] | 23.25 | 1.389 | 1.389 | 5.52 (0.69) | 9.753 (1.1) | 23.22 | 49.51 | 7.02 (0.79) | 21.6 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | spread | P(lam_B>25) | 0.009069 | 0.0481 | 0.04811 | 0.0698 (0.0081) | 0.1146 (0.0079) | 9.345e-24 | 0.3513 | 2.38 (0.16) | 3.88 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | spread | P(lam_B>50) | 0.007999 | 0.04392 | 0.04393 | 0.069 (0.008) | 0.1138 (0.008) | 1.285e-24 | 0.3494 | 2.59 (0.18) | 4.11 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | spread | P(lam_B>100) | 0.001004 | 0.008685 | 0.008693 | 0.041 (0.0049) | 0.06989 (0.0057) | 3.326e-39 | 0.2008 | 8.05 (0.66) | 13.3 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | spread | E(lam_B-25)+ | 0.5139 | 2.927 | 2.928 | 7.45 (1.4) | 19.34 (4.4) | 1.163e-22 | 31 | 6.61 (1.50) | 3.88 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | spread | E(lam_B-50)+ | 0.3086 | 1.808 | 1.808 | 5.72 (1.2) | 17.14 (4.4) | 4.381e-23 | 22.26 | 9.48 (2.41) | 3.96 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | spread | E(lam_B-100)+ | 0.01995 | 0.1725 | 0.1727 | 2.72 (0.97) | 13.79 (4.2) | 6.609e-38 | 7.186 | 79.91 (24.62) | 13.3 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | rho | E[lam_B] | 23.25 | 0.2465 | 0.2465 | 0.0701 (0.017) | 0.2346 (0.013) | 23.06 | 23.77 | 0.95 (0.05) | 685 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | rho | P(lam_B>25) | 0.009069 | 0* | 0 | -4.09e-06 (8.7e-07) | 1.226e-05 (2.1e-06) | 0.009045 | 0.009069 | nan (nan) | nan | 1.000 |
| ERCOT x4 all Delta (hypothetical) | rho | P(lam_B>50) | 0.007999 | 0* | 0 | -2.19e-06 (4.6e-07) | 6.477e-06 (1.1e-06) | 0.007986 | 0.007999 | nan (nan) | nan | 1.000 |
| ERCOT x4 all Delta (hypothetical) | rho | P(lam_B>100) | 0.001004 | 0.0009418 | 0.0009418 | 3.22e-05 (4.9e-05) | 0.0006931 (2.1e-05) | 0.0001132 | 0.002098 | 0.74 (0.02) | 1.13e+03 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | rho | E(lam_B-25)+ | 0.5139 | 0.0337 | 0.0337 | 0.00101 (0.0018) | 0.02499 (0.00077) | 0.4812 | 0.5531 | 0.74 (0.02) | 2.93e+04 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | rho | E(lam_B-50)+ | 0.3086 | 0.0337 | 0.0337 | 0.00108 (0.0018) | 0.0249 (0.00077) | 0.2762 | 0.3477 | 0.74 (0.02) | 1.14e+04 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | rho | E(lam_B-100)+ | 0.01995 | 0.01871 | 0.01871 | 0.00064 (0.00097) | 0.01377 (0.00042) | 0.002248 | 0.04169 | 0.74 (0.02) | 1.13e+03 | 1.000 |
| ERCOT x4 all Delta (hypothetical) | all | E[lam_B] | 23.25 | 5.807 | 5.808 | 9.59 (1.6) | 22.4 (2.1) | 14.99 | 77.73 | 3.86 (0.36) | 1.23 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | all | P(lam_B>25) | 0.009069 | 0.06782 | 0.06783 | 0.136 (0.016) | 0.22 (0.018) | 2.18e-27 | 0.6134 | 3.24 (0.26) | 1.95 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | all | P(lam_B>50) | 0.007999 | 0.06135 | 0.06136 | 0.134 (0.015) | 0.2178 (0.018) | 3.75e-28 | 0.5999 | 3.55 (0.29) | 2.11 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | all | P(lam_B>100) | 0.001004 | 0.01095 | 0.01096 | 0.0733 (0.01) | 0.143 (0.02) | 7.503e-49 | 0.3706 | 13.05 (1.87) | 8.36 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | all | E(lam_B-25)+ | 0.5139 | 4.043 | 4.043 | 12.8 (1.8) | 25.33 (3.9) | 3.124e-26 | 56.41 | 6.27 (0.97) | 2.03 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | all | E(lam_B-50)+ | 0.3086 | 2.477 | 2.478 | 9.44 (1.5) | 21.07 (4.2) | 1.283e-26 | 35.14 | 8.50 (1.68) | 2.11 | 0.595 |
| ERCOT x4 all Delta (hypothetical) | all | E(lam_B-100)+ | 0.01995 | 0.2176 | 0.2177 | 3.71 (1.1) | 15.28 (4.7) | 1.491e-47 | 13.72 | 70.23 (21.82) | 8.37 | 0.595 |
