# PJM 5-bus: sampled radii along rotated grids against iid sampling and the walk (2-D, 3-D)

## How to read this

- A **replicate** is one rotated grid of directions. Sampling methods (latent chi, latent Burr, rays Burr): 16 equispaced directions with 16 radii each in 2-D, the 32-point degree-9 grid (icosahedron and dodecahedron) with 8 radii each in 3-D, unless stated. The walk: 8 directions (2-D) or the 12-point icosahedron (3-D). iid: 8 (2-D) or 12 (3-D) independent samples. Each replicate gives an estimate of E and of every sensitivity; the final estimate is the mean over replicates.
- An **evaluation** is one point where the density, the scores and the price are computed; a sampling replicate has directions x radii of them.
- **Speed-up over iid** is how many times faster than iid sampling a method reaches the same standard error: iid's (variance of one replicate x seconds per replicate) divided by the method's. Higher is faster; 1 is the same as iid; 10 reaches iid's standard error in a tenth of the time. Seconds exclude OPF solves and are timed serially, one process, on a map that already holds the cells.
- For the t models iid's own variance comes mostly from a few rare far-out samples (its spread below is in the hundreds or thousands), so speed-ups over iid there are known only roughly; comparisons between the other methods on the same model are not affected.
- **dev** is (estimate - reference) / standard error, the reference exact in 2-D and a spherical-radial quadrature with its own standard error in 3-D. With honest standard errors the largest |dev| over the 5-7 quantities of a model is mostly below 3.
- **spread** is the largest over the median of the block variances (64 blocks of 256 replicates): about 1.3 when the variance estimate is reliable, far larger when rare samples dominate it.
- Units: E in $/MWh; bias sensitivities in $/MWh per MW; log s, rho and nu sensitivities in $/MWh per unit. Bias rows are the median over the uncertain buses.

Settings: Burr tail 3 in latent space and 1.5 along the rays, scale sqrt(k); the walk is experiments/pjm5_rays.py's volume form (8 nodes per stretch, truncation TOL = 0.001), 8 blocks. 12 workers, wall time 47.0 s; serial timing 14.6 s.

## Cost per replicate

Microseconds per replicate (OPF solves excluded), with evaluations per replicate in brackets; median over the correlations. OPF solves, summed over each worker's map: iid 85, latent chi 81, latent Burr 242, rays Burr 2796, walk 26.

| dim | family | iid | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 5 (8) | 66 (256) | 55 (256) | 72 (256) | 62 (315) |
| 2-D | t4 | 8 (8) | 139 (256) | 141 (256) | 141 (256) | 308 (513) |
| 2-D | t4 elliptical | 7 (8) | 106 (256) | 98 (256) | 95 (256) | 257 (618) |
| 3-D | Gaussian | 7 (12) | 87 (256) | 81 (256) | 121 (256) | 103 (461) |
| 3-D | t4 | 12 (12) | 190 (256) | 219 (256) | 220 (256) | 578 (728) |
| 3-D | t4 elliptical | 10 (12) | 133 (256) | 155 (256) | 167 (256) | 605 (960) |

## Speed-up over iid

### 2-D

| family | rho | quantity | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| Gaussian | 0 | E | 54.4 | 45.4 | 29.5 | 14.7 |
| Gaussian | 0 | bias | 43.5 | 42 | 37.6 | 7.43 |
| Gaussian | 0 | log_s | 14.5 | 32.4 | 36.6 | 18.7 |
| Gaussian | 0 | rho | 21.7 | 31.6 | 31.5 | 11.2 |
| Gaussian | 0.5 | E | 141 | 97.5 | 50 | 488 |
| Gaussian | 0.5 | bias | 61.7 | 63.7 | 57.1 | 6.34 |
| Gaussian | 0.5 | log_s | 18.3 | 54.1 | 71.6 | 19.7 |
| Gaussian | 0.5 | rho | 16.1 | 34.9 | 37 | 5 |
| Gaussian | 0.9 | E | 124 | 105 | 49.7 | 129 |
| Gaussian | 0.9 | bias | 79.1 | 82.2 | 70.9 | 5.76 |
| Gaussian | 0.9 | log_s | 16.8 | 64.9 | 81.9 | 19.5 |
| Gaussian | 0.9 | rho | 17.1 | 40.1 | 38.9 | 4.71 |
| t4 | 0 | E | 2.95 | 47.9 | 47.8 | 11.1 |
| t4 | 0 | bias | 7.49 | 32.2 | 35.4 | 1.78 |
| t4 | 0 | log_s | 3.85 | 127 | 173 | 51.7 |
| t4 | 0 | rho | 6.23 | 328 | 362 | 46.3 |
| t4 | 0 | nu | 1.22 | 94.8 | 41.1 | 39.2 |
| t4 | 0.5 | E | 2.39 | 57.2 | 47.6 | 6.14 |
| t4 | 0.5 | bias | 10.2 | 33.2 | 30.6 | 0.519 |
| t4 | 0.5 | log_s | 1.97 | 99.5 | 115 | 71.4 |
| t4 | 0.5 | rho | 2.22 | 160 | 199 | 46.6 |
| t4 | 0.5 | nu | 1.19 | 106 | 77.7 | 44.6 |
| t4 | 0.9 | E | 1.05 | 25.8 | 31.5 | 10.7 |
| t4 | 0.9 | bias | 27.8 | 31.2 | 28.2 | 0.288 |
| t4 | 0.9 | log_s | 0.198 | 7.66 | 23.3 | 4.72 |
| t4 | 0.9 | rho | 0.54 | 17 | 21.8 | 0.729 |
| t4 | 0.9 | nu | 0.02 | 1.2 | 2.83 | 7.18 |
| t4 elliptical | 0 | E | 4.16 | 75 | 103 | 27.9 |
| t4 elliptical | 0 | bias | 27.6 | 28.4 | 37.7 | 8.96 |
| t4 elliptical | 0 | log_s | 2.98 | 154 | 450 | 59 |
| t4 elliptical | 0 | rho | 2.69 | 81.3 | 184 | 26.5 |
| t4 elliptical | 0 | nu | 2.73 | 353 | 1.02e+03 | 871 |

### 3-D

| family | rho | quantity | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| Gaussian | 0 | E | 17.6 | 18.3 | 7.1 | 7.58 |
| Gaussian | 0 | bias | 14.9 | 17.8 | 9.91 | 2.4 |
| Gaussian | 0 | log_s | 6.77 | 18.8 | 12.1 | 2.86 |
| Gaussian | 0 | rho | 14.9 | 29.2 | 20 | 1.14 |
| Gaussian | 0.5 | E | 42.4 | 33.2 | 8.83 | 1.97 |
| Gaussian | 0.5 | bias | 10.1 | 12.3 | 6.3 | 5.44 |
| Gaussian | 0.5 | log_s | 6.16 | 15.9 | 8.85 | 2.7 |
| Gaussian | 0.5 | rho | 6 | 10.4 | 6.07 | 0.864 |
| Gaussian | 0.9 | E | 31.6 | 24.6 | 10.1 | 2.27 |
| Gaussian | 0.9 | bias | 10.1 | 10.1 | 6.65 | 5.02 |
| Gaussian | 0.9 | log_s | 7.11 | 15.5 | 10.5 | 10.9 |
| Gaussian | 0.9 | rho | 5.54 | 7.7 | 5.35 | 2.81 |
| t4 | 0 | E | 1.11 | 12.3 | 2.13 | 0.954 |
| t4 | 0 | bias | 1.17 | 7.23 | 1.57 | 0.112 |
| t4 | 0 | log_s | 0.31 | 6.89 | 1.46 | 0.784 |
| t4 | 0 | rho | 0.183 | 6.79 | 0.972 | 0.204 |
| t4 | 0 | nu | 0.211 | 13.5 | 0.596 | 0.522 |
| t4 | 0.5 | E | 2.07 | 36.2 | 8.86 | 2.23 |
| t4 | 0.5 | bias | 2.32 | 9.61 | 3.29 | 0.331 |
| t4 | 0.5 | log_s | 1.78 | 43 | 21.1 | 7.38 |
| t4 | 0.5 | rho | 1.52 | 59.6 | 20.6 | 2.21 |
| t4 | 0.5 | nu | 0.839 | 54.4 | 7.7 | 5.08 |
| t4 | 0.9 | E | 1.72 | 25 | 26.6 | 2.35 |
| t4 | 0.9 | bias | 4.23 | 4.89 | 1.51 | 0.393 |
| t4 | 0.9 | log_s | 1.45 | 21.1 | 46.2 | 26.6 |
| t4 | 0.9 | rho | 2.23 | 31.1 | 37 | 3.34 |
| t4 | 0.9 | nu | 1.7 | 64 | 94.3 | 241 |
| t4 elliptical | 0 | E | 3.08 | 51 | 25.8 | 16.6 |
| t4 elliptical | 0 | bias | 12.4 | 15.3 | 6.22 | 0.823 |
| t4 elliptical | 0 | log_s | 2.5 | 105 | 150 | 12.7 |
| t4 elliptical | 0 | rho | 2.89 | 120 | 109 | 4.57 |
| t4 elliptical | 0 | nu | 1.94 | 213 | 345 | 314 |

## Agreement with the reference, and stability

Per model and method: the largest |dev| over the quantities (with E in 2-D), and the largest spread.

| model | family | rho | iid dev, spread | latent chi dev, spread | latent Burr dev, spread | rays Burr dev, spread | walk dev, spread |
|---|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | 1.9, 1.4 | 1.9, 1.2 | 1.8, 1.2 | 0.8, 1.3 | 1.5, 1.1 |
| 2-D | Gaussian | 0.5 | 1.7, 1.6 | 1.5, 1.3 | 1.1, 1.3 | 1.7, 1.3 | 1.3, 1.1 |
| 2-D | Gaussian | 0.9 | 0.9, 1.7 | 2.1, 1.3 | 1.3, 1.4 | 2.3, 1.2 | 0.9, 1.1 |
| 2-D | t4 | 0 | 1.6, 1905.3 | 1.0, 7.7 | 1.2, 1.4 | 1.0, 1.9 | 1.9, 1.2 |
| 2-D | t4 | 0.5 | 1.4, 2489.9 | 1.0, 52.7 | 1.4, 1.4 | 1.2, 1.5 | 1.1, 1.1 |
| 2-D | t4 | 0.9 | 20.5, 3.8 | 1.5, 32.9 | 2.1, 1.4 | 1.8, 1.3 | 0.6, 1.1 |
| 2-D | t4 elliptical | 0 | 0.7, 2562.6 | 1.6, 34.4 | 1.8, 1.3 | 2.1, 1.3 | 1.8, 1.1 |
| 3-D | Gaussian | 0 | 1.1, 1.5 | 1.7, 1.4 | 2.1, 1.3 | 2.1, 1.3 | 2.8, 1.2 |
| 3-D | Gaussian | 0.5 | 0.4, 1.3 | 1.0, 1.3 | 1.2, 1.2 | 0.6, 1.2 | 1.4, 1.2 |
| 3-D | Gaussian | 0.9 | 1.7, 1.4 | 1.7, 1.3 | 0.3, 1.2 | 1.6, 1.3 | 0.9, 1.2 |
| 3-D | t4 | 0 | 3.5, 846.1 | 2.5, 10.9 | 2.5, 1.4 | 2.7, 3.6 | 1.0, 2.0 |
| 3-D | t4 | 0.5 | 1.4, 998.3 | 1.6, 19.2 | 0.9, 1.3 | 1.2, 2.7 | 1.5, 1.7 |
| 3-D | t4 | 0.9 | 1.6, 3430.1 | 1.2, 3.6 | 1.5, 1.4 | 1.6, 1.3 | 1.2, 1.2 |
| 3-D | t4 elliptical | 0 | 1.1, 1851.4 | 1.4, 5.1 | 0.9, 1.3 | 0.9, 1.3 | 1.5, 1.2 |

## Estimates

Latent Burr against the reference (2-D exact, 3-D spherical-radial with its se).

| model | family | rho | quantity | latent Burr | reference | dev |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | E | +22.62428 ± 0.00052 | +22.62372 | +1.1 |
| 2-D | Gaussian | 0 | bias_B | +0.07551 ± 0.00002 | +0.07549 | +1.2 |
| 2-D | Gaussian | 0 | bias_D | +0.08496 ± 0.00003 | +0.08502 | -1.7 |
| 2-D | Gaussian | 0 | log_s | -0.45114 ± 0.00167 | -0.45254 | +0.8 |
| 2-D | Gaussian | 0 | rho | -1.17987 ± 0.00091 | -1.17820 | -1.8 |
| 2-D | Gaussian | 0.5 | E | +22.18260 ± 0.00037 | +22.18265 | -0.1 |
| 2-D | Gaussian | 0.5 | bias_B | +0.06827 ± 0.00002 | +0.06827 | +0.4 |
| 2-D | Gaussian | 0.5 | bias_D | +0.08337 ± 0.00003 | +0.08338 | -0.2 |
| 2-D | Gaussian | 0.5 | log_s | -0.67380 ± 0.00129 | -0.67516 | +1.1 |
| 2-D | Gaussian | 0.5 | rho | -0.63203 ± 0.00111 | -0.63134 | -0.6 |
| 2-D | Gaussian | 0.9 | E | +21.97678 ± 0.00038 | +21.97705 | -0.7 |
| 2-D | Gaussian | 0.9 | bias_B | +0.06540 ± 0.00003 | +0.06537 | +1.0 |
| 2-D | Gaussian | 0.9 | bias_D | +0.07865 ± 0.00005 | +0.07871 | -1.3 |
| 2-D | Gaussian | 0.9 | log_s | -0.62737 ± 0.00122 | -0.62830 | +0.8 |
| 2-D | Gaussian | 0.9 | rho | -0.43531 ± 0.00468 | -0.43603 | +0.2 |
| 2-D | t4 | 0 | E | +22.72446 ± 0.00053 | +22.72422 | +0.4 |
| 2-D | t4 | 0 | bias_B | +0.06683 ± 0.00002 | +0.06682 | +0.3 |
| 2-D | t4 | 0 | bias_D | +0.08478 ± 0.00003 | +0.08479 | -0.3 |
| 2-D | t4 | 0 | log_s | -0.69527 ± 0.00148 | -0.69578 | +0.3 |
| 2-D | t4 | 0 | rho | -0.96355 ± 0.00118 | -0.96217 | -1.2 |
| 2-D | t4 | 0 | nu | -0.08366 ± 0.00035 | -0.08340 | -0.7 |
| 2-D | t4 | 0.5 | E | +22.36943 ± 0.00047 | +22.36888 | +1.2 |
| 2-D | t4 | 0.5 | bias_B | +0.06341 ± 0.00002 | +0.06341 | -0.2 |
| 2-D | t4 | 0.5 | bias_D | +0.08550 ± 0.00003 | +0.08553 | -1.2 |
| 2-D | t4 | 0.5 | log_s | -0.86775 ± 0.00135 | -0.86960 | +1.4 |
| 2-D | t4 | 0.5 | rho | -0.49746 ± 0.00138 | -0.49780 | +0.2 |
| 2-D | t4 | 0.5 | nu | -0.11471 ± 0.00034 | -0.11490 | +0.5 |
| 2-D | t4 | 0.9 | E | +22.21530 ± 0.00052 | +22.21479 | +1.0 |
| 2-D | t4 | 0.9 | bias_B | +0.06212 ± 0.00003 | +0.06217 | -1.7 |
| 2-D | t4 | 0.9 | bias_D | +0.08377 ± 0.00005 | +0.08371 | +1.2 |
| 2-D | t4 | 0.9 | log_s | -0.84260 ± 0.00168 | -0.84448 | +1.1 |
| 2-D | t4 | 0.9 | rho | -0.28780 ± 0.00488 | -0.29811 | +2.1 |
| 2-D | t4 | 0.9 | nu | -0.13739 ± 0.00043 | -0.13676 | -1.5 |
| 2-D | t4 elliptical | 0 | E | +22.87730 ± 0.00051 | +22.87771 | -0.8 |
| 2-D | t4 elliptical | 0 | bias_B | +0.06598 ± 0.00002 | +0.06598 | -0.0 |
| 2-D | t4 elliptical | 0 | bias_D | +0.08076 ± 0.00003 | +0.08077 | -0.2 |
| 2-D | t4 elliptical | 0 | log_s | -0.57461 ± 0.00118 | -0.57423 | -0.3 |
| 2-D | t4 elliptical | 0 | rho | -1.03454 ± 0.00075 | -1.03321 | -1.8 |
| 2-D | t4 elliptical | 0 | nu | -0.11106 ± 0.00027 | -0.11101 | -0.2 |
| 3-D | Gaussian | 0 | E | +22.52381 ± 0.00072 | - | +nan |
| 3-D | Gaussian | 0 | bias_B | +0.07313 ± 0.00002 | +0.07310 ± 0.00004 | +0.5 |
| 3-D | Gaussian | 0 | bias_C | +0.07528 ± 0.00003 | +0.07544 ± 0.00007 | -2.1 |
| 3-D | Gaussian | 0 | bias_D | +0.08134 ± 0.00005 | +0.08118 ± 0.00011 | +1.4 |
| 3-D | Gaussian | 0 | log_s | -0.40308 ± 0.00216 | -0.40201 ± 0.00304 | -0.3 |
| 3-D | Gaussian | 0 | rho | -1.60892 ± 0.00134 | -1.61638 ± 0.00393 | +1.8 |
| 3-D | Gaussian | 0.5 | E | +22.04154 ± 0.00056 | - | +nan |
| 3-D | Gaussian | 0.5 | bias_B | +0.06162 ± 0.00003 | +0.06157 ± 0.00008 | +0.6 |
| 3-D | Gaussian | 0.5 | bias_C | +0.06430 ± 0.00006 | +0.06445 ± 0.00011 | -1.2 |
| 3-D | Gaussian | 0.5 | bias_D | +0.07197 ± 0.00006 | +0.07202 ± 0.00011 | -0.4 |
| 3-D | Gaussian | 0.5 | log_s | -0.58034 ± 0.00240 | -0.58115 ± 0.00438 | +0.2 |
| 3-D | Gaussian | 0.5 | rho | -0.56105 ± 0.00244 | -0.55758 ± 0.00552 | -0.6 |
| 3-D | Gaussian | 0.9 | E | +21.87134 ± 0.00069 | - | +nan |
| 3-D | Gaussian | 0.9 | bias_B | +0.05707 ± 0.00008 | +0.05702 ± 0.00015 | +0.3 |
| 3-D | Gaussian | 0.9 | bias_C | +0.05884 ± 0.00015 | +0.05886 ± 0.00012 | -0.1 |
| 3-D | Gaussian | 0.9 | bias_D | +0.06521 ± 0.00013 | +0.06528 ± 0.00023 | -0.3 |
| 3-D | Gaussian | 0.9 | log_s | -0.63431 ± 0.00264 | -0.63429 ± 0.00223 | -0.0 |
| 3-D | Gaussian | 0.9 | rho | -0.34969 ± 0.01308 | -0.35463 ± 0.01819 | +0.2 |
| 3-D | t4 | 0 | E | +22.59996 ± 0.00063 | - | +nan |
| 3-D | t4 | 0 | bias_B | +0.06919 ± 0.00003 | +0.06923 ± 0.00006 | -0.6 |
| 3-D | t4 | 0 | bias_C | +0.07332 ± 0.00004 | +0.07338 ± 0.00013 | -0.5 |
| 3-D | t4 | 0 | bias_D | +0.08459 ± 0.00004 | +0.08455 ± 0.00010 | +0.3 |
| 3-D | t4 | 0 | log_s | -0.61277 ± 0.00186 | -0.61729 ± 0.00501 | +0.8 |
| 3-D | t4 | 0 | rho | -1.43793 ± 0.00205 | -1.43910 ± 0.00604 | +0.2 |
| 3-D | t4 | 0 | nu | -0.07388 ± 0.00041 | -0.06702 ± 0.00267 | -2.5 |
| 3-D | t4 | 0.5 | E | +22.18305 ± 0.00067 | - | +nan |
| 3-D | t4 | 0.5 | bias_B | +0.06358 ± 0.00003 | +0.06353 ± 0.00007 | +0.7 |
| 3-D | t4 | 0.5 | bias_C | +0.06775 ± 0.00005 | +0.06775 ± 0.00016 | -0.0 |
| 3-D | t4 | 0.5 | bias_D | +0.07887 ± 0.00005 | +0.07886 ± 0.00018 | +0.1 |
| 3-D | t4 | 0.5 | log_s | -0.61812 ± 0.00253 | -0.61480 ± 0.00260 | -0.9 |
| 3-D | t4 | 0.5 | rho | -0.41973 ± 0.00298 | -0.42164 ± 0.01101 | +0.2 |
| 3-D | t4 | 0.5 | nu | -0.11294 ± 0.00051 | -0.11365 ± 0.00150 | +0.5 |
| 3-D | t4 | 0.9 | E | +22.10226 ± 0.00121 | - | +nan |
| 3-D | t4 | 0.9 | bias_B | +0.06161 ± 0.00009 | +0.06147 ± 0.00020 | +0.6 |
| 3-D | t4 | 0.9 | bias_C | +0.06508 ± 0.00015 | +0.06507 ± 0.00028 | +0.1 |
| 3-D | t4 | 0.9 | bias_D | +0.07493 ± 0.00015 | +0.07517 ± 0.00023 | -0.9 |
| 3-D | t4 | 0.9 | log_s | -0.35165 ± 0.00490 | -0.35958 ± 0.00200 | +1.5 |
| 3-D | t4 | 0.9 | rho | -0.00235 ± 0.01630 | -0.04892 ± 0.02903 | +1.4 |
| 3-D | t4 | 0.9 | nu | -0.17751 ± 0.00085 | -0.17687 ± 0.00058 | -0.6 |
| 3-D | t4 elliptical | 0 | E | +22.77847 ± 0.00061 | - | +nan |
| 3-D | t4 elliptical | 0 | bias_B | +0.06728 ± 0.00002 | +0.06726 ± 0.00003 | +0.5 |
| 3-D | t4 elliptical | 0 | bias_C | +0.07104 ± 0.00003 | +0.07108 ± 0.00003 | -0.9 |
| 3-D | t4 elliptical | 0 | bias_D | +0.08152 ± 0.00004 | +0.08159 ± 0.00007 | -0.8 |
| 3-D | t4 elliptical | 0 | log_s | -0.53703 ± 0.00150 | -0.53660 ± 0.00149 | -0.2 |
| 3-D | t4 elliptical | 0 | rho | -1.50161 ± 0.00145 | -1.50127 ± 0.00261 | -0.1 |
| 3-D | t4 elliptical | 0 | nu | -0.12231 ± 0.00031 | -0.12264 ± 0.00017 | +0.9 |

## Directions per grid and radii per direction (latent Burr)

16 blocks of 256 replicates per setting and model. Grid 'rotated': one fixed grid under a random rotation (2-D equispaced angles; 3-D octahedron 6, icosahedron 12, dodecahedron 20, and both of the last weighted to be exact to degree 9, 32). Grid 'stratified': one independent uniform direction in each of that many equal-area pieces of the circle or sphere. Evaluations per replicate = directions x radii. Speed-up over iid: median over the models, with the lowest model in brackets; spread: the largest over models and quantities.

### 2-D

| grid | directions | radii | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| rotated | 4 | 4 | 16 | 11 | 4.57 [2.7] | 3.39 [2.7] | 8.02 [2.3] | 4.01 [2.1] | 46.5 [0.46] | 2.1 |
| rotated | 4 | 8 | 32 | 15 | 6.13 [4.1] | 7.69 [5.2] | 10.6 [3.5] | 3.99 [1.8] | 77.2 [0.75] | 1.9 |
| rotated | 4 | 16 | 64 | 25 | 4.59 [3.1] | 8 [3.7] | 13.9 [2.8] | 2.79 [1.2] | 89 [0.91] | 1.5 |
| rotated | 4 | 32 | 128 | 50 | 2.54 [2] | 4.64 [2.1] | 8.41 [1.6] | 1.43 [0.64] | 95 [1] | 1.3 |
| rotated | 8 | 4 | 32 | 16 | 10.1 [4.8] | 5.82 [3.4] | 11.2 [3] | 9.43 [5.1] | 59.9 [0.6] | 1.8 |
| rotated | 8 | 8 | 64 | 27 | 27.9 [14] | 10.7 [5.7] | 13.7 [4.9] | 11.8 [7.7] | 77.2 [1.1] | 1.7 |
| rotated | 8 | 16 | 128 | 50 | 51.6 [22] | 12.5 [4.7] | 27.4 [8] | 18 [8.8] | 95.7 [1.4] | 1.3 |
| rotated | 8 | 32 | 256 | 98 | 49.7 [17] | 8.08 [2.5] | 20.9 [7.1] | 12.8 [4.6] | 90.7 [1.5] | 1.2 |
| rotated | 16 | 4 | 64 | 26 | 11.5 [6.2] | 6.98 [4.6] | 13.6 [4.2] | 12.6 [6.6] | 66.7 [0.77] | 1.4 |
| rotated | 16 | 8 | 128 | 47 | 31.4 [15] | 17.4 [13] | 18.4 [5.8] | 17.6 [9.2] | 98.7 [1.1] | 1.5 |
| rotated | 16 | 16 | 256 | 101 | 66 [29] | 37.1 [28] | 63.6 [8.7] | 39 [18] | 106 [1.4] | 1.3 |
| rotated | 16 | 32 | 512 | 209 | 91.9 [37] | 61.7 [38] | 97.7 [9.1] | 32.9 [23] | 127 [1.6] | 1.3 |
| rotated | 32 | 4 | 128 | 53 | 12.4 [6.1] | 7.59 [4.7] | 14.6 [4] | 13.3 [6.9] | 68 [0.73] | 1.4 |
| rotated | 32 | 8 | 256 | 111 | 27.2 [14] | 15.3 [12] | 17 [5.2] | 18.7 [8.9] | 84.2 [1.1] | 1.5 |
| rotated | 32 | 16 | 512 | 208 | 57.1 [25] | 38.7 [29] | 64.7 [7.5] | 56.4 [19] | 104 [1.2] | 1.3 |
| rotated | 32 | 32 | 1024 | 415 | 112 [31] | 67.8 [55] | 152 [8.3] | 148 [26] | 105 [1.3] | 1.3 |
| stratified | 8 | 8 | 64 | 30 | 6.16 [3.8] | 2.63 [1.9] | 9.92 [4.1] | 2.7 [1.9] | 54.5 [1] | 1.6 |
| stratified | 8 | 16 | 128 | 51 | 4.22 [2.7] | 1.81 [1.3] | 12.1 [4.3] | 1.83 [1.2] | 52.8 [1.1] | 1.4 |
| stratified | 16 | 8 | 128 | 53 | 13.7 [8.2] | 7.17 [4.9] | 15.1 [5.2] | 7.41 [4.1] | 86.1 [1.1] | 1.5 |
| stratified | 16 | 16 | 256 | 99 | 10.7 [6.3] | 5.65 [3.3] | 30.1 [5.9] | 5.41 [2.9] | 74.1 [1.1] | 1.3 |
| stratified | 32 | 8 | 256 | 109 | 24.2 [12] | 14.1 [9] | 18 [5.3] | 13.1 [7.1] | 79.1 [1.1] | 1.4 |
| stratified | 32 | 16 | 512 | 207 | 29.1 [15] | 14.3 [11] | 42.4 [7.6] | 12.6 [7.9] | 92.5 [1.3] | 1.4 |

### 3-D

| grid | directions | radii | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| rotated | 6 | 2 | 12 | 13 | 3.07 [2] | 1.96 [1.3] | 4.8 [2.5] | 4.27 [2.1] | 24.4 [7.1] | 2.2 |
| rotated | 6 | 4 | 24 | 20 | 4.74 [3] | 4.34 [1.8] | 8.17 [2.6] | 5.93 [1.9] | 44.5 [8.7] | 2.1 |
| rotated | 6 | 8 | 48 | 33 | 3.96 [2.1] | 4.25 [0.99] | 13.3 [1.7] | 6.18 [1] | 41.9 [6.4] | 1.4 |
| rotated | 6 | 16 | 96 | 62 | 2.38 [1.2] | 2.25 [0.77] | 10.4 [1.4] | 3.84 [0.82] | 39.9 [7.2] | 1.5 |
| rotated | 12 | 2 | 24 | 19 | 4.46 [2.5] | 3.36 [1.7] | 6.28 [2.7] | 5.33 [2.7] | 34 [6.5] | 3.0 |
| rotated | 12 | 4 | 48 | 33 | 11.5 [6.3] | 6.24 [3.5] | 9.59 [3] | 6.58 [3.1] | 50 [9.1] | 1.8 |
| rotated | 12 | 8 | 96 | 59 | 16.4 [5.9] | 7.12 [4.4] | 16.5 [3.1] | 6.97 [2.8] | 61.2 [8.8] | 1.4 |
| rotated | 12 | 16 | 192 | 121 | 13.1 [3.4] | 4.55 [2.6] | 15.9 [2] | 4.5 [1.6] | 68.6 [6.3] | 1.3 |
| rotated | 20 | 2 | 40 | 32 | 5.51 [2.8] | 3.71 [2] | 7.49 [3.4] | 6.59 [3.3] | 38.1 [8.3] | 1.9 |
| rotated | 20 | 4 | 80 | 55 | 10.2 [6.6] | 6.87 [4.1] | 10 [3.7] | 6.93 [3.9] | 51.1 [9.8] | 1.7 |
| rotated | 20 | 8 | 160 | 104 | 17.3 [9.3] | 9.11 [4.9] | 15.9 [4.3] | 7.3 [4.2] | 62.5 [12] | 1.3 |
| rotated | 20 | 16 | 320 | 191 | 13.3 [4.8] | 6.17 [2.8] | 12.4 [2.8] | 3.94 [2.4] | 68.4 [9] | 1.4 |
| rotated | 32 | 2 | 64 | 45 | 6.62 [3.1] | 3.64 [2.1] | 7.7 [3.9] | 9.01 [3.9] | 41.5 [8.5] | 1.7 |
| rotated | 32 | 4 | 128 | 86 | 14.9 [5.4] | 6.93 [3.9] | 11.1 [3.6] | 12.2 [3.8] | 53.4 [8.6] | 1.7 |
| rotated | 32 | 8 | 256 | 160 | 26.6 [13] | 10.7 [5] | 18.4 [7.3] | 28.9 [7.1] | 63.1 [13] | 1.4 |
| rotated | 32 | 16 | 512 | 335 | 31.1 [15] | 7.16 [3.1] | 19.9 [6.4] | 26.6 [4.7] | 69.4 [16] | 1.3 |
| stratified | 12 | 4 | 48 | 35 | 1.87 [1.4] | 1.26 [0.87] | 8.21 [2.3] | 2.54 [1.3] | 42.2 [7.1] | 2.1 |
| stratified | 12 | 8 | 96 | 66 | 1.15 [0.85] | 0.792 [0.51] | 9.59 [1.7] | 1.63 [0.78] | 43.9 [6.2] | 1.4 |
| stratified | 20 | 4 | 80 | 51 | 2.73 [2] | 1.54 [1] | 8.69 [2.6] | 2.41 [1.3] | 45.2 [7] | 2.1 |
| stratified | 20 | 8 | 160 | 100 | 1.55 [1.3] | 0.794 [0.67] | 9.62 [2.1] | 1.3 [0.71] | 48 [6] | 1.4 |
| stratified | 32 | 4 | 128 | 82 | 4.38 [2.5] | 2.33 [1.5] | 10.8 [3.1] | 3.61 [1.8] | 47.8 [7.3] | 1.4 |
| stratified | 32 | 8 | 256 | 164 | 2.21 [1.7] | 1.31 [1] | 9.35 [2.8] | 2.01 [1.2] | 51.5 [6.4] | 1.4 |

## Radius law scale and tail (latent Burr, 3-D, 32 directions, 8 radii)

| scale / sqrt(k) | tail | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1.5 | 256 | 172 | 24.4 [8.5] | 7.74 [4.4] | 16.1 [5.9] | 20.9 [6] | 63.8 [14] | 1.4 |
| 0.6 | 3 | 256 | 129 | 8.67 [3.4] | 3.47 [2.2] | 5.21 [2.1] | 5.51 [2] | 12.9 [3.5] | 1.8 |
| 0.6 | 6 | 256 | 116 | 0.308 [0.19] | 0.189 [0.14] | 0.134 [0.098] | 0.167 [0.09] | 0.453 [0.35] | 29.6 |
| 1 | 1.5 | 256 | 228 | 16.2 [9.7] | 7.28 [4.2] | 19.3 [8.1] | 32.9 [7.6] | 142 [29] | 1.3 |
| 1 | 3 | 256 | 161 | 30.1 [14] | 10.9 [5.7] | 19.3 [8.2] | 30.4 [7.9] | 68.1 [16] | 1.7 |
| 1 | 6 | 256 | 123 | 14.6 [5.1] | 7.39 [4.2] | 5.25 [1.9] | 8.69 [1.5] | 7.4 [1.9] | 2.9 |
| 1.7 | 1.5 | 256 | 267 | 3.12 [1.6] | 2.2 [1.1] | 6.67 [3.5] | 12.3 [3.3] | 109 [23] | 1.3 |
| 1.7 | 3 | 256 | 235 | 6.15 [3.7] | 4.52 [2.7] | 14.7 [6.8] | 25.5 [5.2] | 189 [41] | 1.3 |
| 1.7 | 6 | 256 | 169 | 14.5 [12] | 9.7 [5.2] | 22.6 [10] | 41.1 [7.9] | 116 [24] | 1.3 |

Seed 20261103; block b of method j for model m in dimension k uses default_rng([20261103, k, m, j, b]) (tuning sweep j = 100 + setting, design sweep j = 200 + setting).
