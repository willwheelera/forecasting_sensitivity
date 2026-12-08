# PJM 5-bus: sampled radii along rotated grids against iid sampling and the walk (2-D, 3-D)

## How to read this

- A **replicate** is one rotated grid of directions. Sampling methods (latent chi, latent Burr, rays Burr): 16 equispaced directions with 16 radii each in 2-D, the 32-point degree-9 grid (icosahedron and dodecahedron) with 8 radii each in 3-D, unless stated. The walk: 8 directions (2-D) or the 12-point icosahedron (3-D). iid: 8 (2-D) or 12 (3-D) independent samples. Each replicate gives an estimate of E and of every sensitivity; the final estimate is the mean over replicates.
- An **evaluation** is one point where the density, the scores and the price are computed; a sampling replicate has directions x radii of them.
- **Speed-up over iid** is how many times faster than iid sampling a method reaches the same standard error: iid's (variance of one replicate x seconds per replicate) divided by the method's. Higher is faster; 1 is the same as iid; 10 reaches iid's standard error in a tenth of the time. Seconds exclude OPF solves and are timed serially, one process, on a map that already holds the cells.
- For the t models iid's own variance comes mostly from a few rare far-out samples (its spread below is in the hundreds or thousands), so speed-ups over iid there are known only roughly; comparisons between the other methods on the same model are not affected.
- **dev** is (estimate - reference) / standard error, the reference exact in 2-D and a spherical-radial quadrature with its own standard error in 3-D. With honest standard errors the largest |dev| over the 5-7 quantities of a model is mostly below 3.
- **spread** is the largest over the median of the block variances (64 blocks of 256 replicates): about 1.3 when the variance estimate is reliable, far larger when rare samples dominate it.
- Units: E in $/MWh; bias sensitivities in $/MWh per MW; log s, rho and nu sensitivities in $/MWh per unit. Bias rows are the median over the uncertain buses.

Settings: Burr tail 3 in latent space and 1.5 along the rays, scale sqrt(k); the walk is experiments/pjm5_rays.py's volume form (8 nodes per stretch, truncation TOL = 0.001), 8 blocks. 12 workers, wall time 47.4 s; serial timing 14.4 s.

## Cost per replicate

Microseconds per replicate (OPF solves excluded), with evaluations per replicate in brackets; median over the correlations. OPF solves, summed over each worker's map: iid 65, latent chi 101, latent Burr 210, rays Burr 2586, walk 33.

| dim | family | iid | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 5 (8) | 67 (256) | 60 (256) | 78 (256) | 63 (316) |
| 2-D | t4 | 7 (8) | 135 (256) | 126 (256) | 119 (256) | 281 (524) |
| 2-D | t4 elliptical | 7 (8) | 110 (256) | 101 (256) | 100 (256) | 252 (641) |
| 3-D | Gaussian | 7 (12) | 86 (256) | 83 (256) | 120 (256) | 103 (461) |
| 3-D | t4 | 12 (12) | 179 (256) | 223 (256) | 208 (256) | 614 (735) |
| 3-D | t4 elliptical | 8 (12) | 128 (256) | 164 (256) | 157 (256) | 638 (988) |

## Speed-up over iid

### 2-D

| family | rho | quantity | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| Gaussian | 0 | E | 58.3 | 46.1 | 29.2 | 14.3 |
| Gaussian | 0 | bias | 46.5 | 42.6 | 37.3 | 7.24 |
| Gaussian | 0 | log_s | 15.5 | 32.9 | 36.3 | 18.3 |
| Gaussian | 0 | rho | 23.2 | 32.1 | 31.1 | 10.9 |
| Gaussian | 0.5 | E | 133 | 93.7 | 48.8 | 525 |
| Gaussian | 0.5 | bias | 57.9 | 61.2 | 55.7 | 6.83 |
| Gaussian | 0.5 | log_s | 17.2 | 51.9 | 69.9 | 21.2 |
| Gaussian | 0.5 | rho | 15.1 | 33.6 | 36.1 | 5.38 |
| Gaussian | 0.9 | E | 132 | 92.5 | 49.5 | 125 |
| Gaussian | 0.9 | bias | 84.4 | 72.7 | 70.7 | 5.61 |
| Gaussian | 0.9 | log_s | 17.9 | 57.4 | 81.6 | 19 |
| Gaussian | 0.9 | rho | 18.3 | 35.5 | 38.8 | 4.58 |
| t4 | 0 | E | 2.87 | 53.8 | 54.6 | 12.9 |
| t4 | 0 | bias | 6.89 | 36.3 | 39.7 | 2.11 |
| t4 | 0 | log_s | 3.77 | 142 | 195 | 74.3 |
| t4 | 0 | rho | 6.1 | 365 | 421 | 60.4 |
| t4 | 0 | nu | 1.07 | 102 | 48.9 | 104 |
| t4 | 0.5 | E | 2.33 | 79.8 | 70.3 | 8.78 |
| t4 | 0.5 | bias | 9.2 | 37.1 | 35.8 | 0.579 |
| t4 | 0.5 | log_s | 1.73 | 127 | 156 | 123 |
| t4 | 0.5 | rho | 1.86 | 202 | 262 | 59.3 |
| t4 | 0.5 | nu | 1.89 | 241 | 186 | 157 |
| t4 | 0.9 | E | 0.946 | 37.4 | 48.3 | 16.2 |
| t4 | 0.9 | bias | 24.5 | 35.1 | 31.3 | 0.291 |
| t4 | 0.9 | log_s | 0.293 | 17.1 | 51.6 | 11.8 |
| t4 | 0.9 | rho | 2.08 | 113 | 138 | 4.44 |
| t4 | 0.9 | nu | 0.79 | 74.7 | 176 | 802 |
| t4 elliptical | 0 | E | 3.35 | 75.4 | 101 | 29.7 |
| t4 elliptical | 0 | bias | 26.2 | 28.8 | 37.3 | 9.54 |
| t4 elliptical | 0 | log_s | 2.39 | 153 | 414 | 62.9 |
| t4 elliptical | 0 | rho | 1.96 | 80.2 | 174 | 28.3 |
| t4 elliptical | 0 | nu | 2 | 311 | 820 | 917 |

### 3-D

| family | rho | quantity | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| Gaussian | 0 | E | 18.8 | 18.8 | 6.71 | 7.16 |
| Gaussian | 0 | bias | 15.9 | 18.3 | 9.37 | 2.27 |
| Gaussian | 0 | log_s | 7.2 | 19.3 | 11.4 | 2.7 |
| Gaussian | 0 | rho | 15.8 | 30 | 18.9 | 1.08 |
| Gaussian | 0.5 | E | 48.1 | 34 | 10.5 | 2.04 |
| Gaussian | 0.5 | bias | 11.5 | 12.6 | 7.5 | 5.63 |
| Gaussian | 0.5 | log_s | 7 | 16.3 | 10.5 | 2.79 |
| Gaussian | 0.5 | rho | 6.82 | 10.6 | 7.23 | 0.894 |
| Gaussian | 0.9 | E | 29.1 | 22.6 | 8.7 | 2.05 |
| Gaussian | 0.9 | bias | 9.29 | 9.31 | 5.73 | 4.53 |
| Gaussian | 0.9 | log_s | 6.56 | 14.3 | 9.07 | 9.84 |
| Gaussian | 0.9 | rho | 5.11 | 7.09 | 4.61 | 2.54 |
| t4 | 0 | E | 1.41 | 18 | 3.22 | 1.72 |
| t4 | 0 | bias | 1.36 | 10.6 | 2.45 | 0.143 |
| t4 | 0 | log_s | 0.448 | 11.8 | 2.54 | 1.82 |
| t4 | 0 | rho | 0.276 | 12.1 | 1.66 | 0.42 |
| t4 | 0 | nu | 0.55 | 42.2 | 1.89 | 3.18 |
| t4 | 0.5 | E | 1.99 | 39.8 | 10.3 | 2.46 |
| t4 | 0.5 | bias | 2.43 | 9.51 | 3.42 | 0.306 |
| t4 | 0.5 | log_s | 1.78 | 50.5 | 26.6 | 9.31 |
| t4 | 0.5 | rho | 1.6 | 70.1 | 26.5 | 2.84 |
| t4 | 0.5 | nu | 0.842 | 62.2 | 9.35 | 12.5 |
| t4 | 0.9 | E | 1.32 | 23.6 | 28.5 | 2.17 |
| t4 | 0.9 | bias | 3.55 | 4.45 | 1.36 | 0.305 |
| t4 | 0.9 | log_s | 1.11 | 19.8 | 48.5 | 25.9 |
| t4 | 0.9 | rho | 1.83 | 33.9 | 39.4 | 3.11 |
| t4 | 0.9 | nu | 1.42 | 61.5 | 93.7 | 289 |
| t4 elliptical | 0 | E | 2.8 | 56.5 | 32.3 | 18.7 |
| t4 elliptical | 0 | bias | 10.3 | 12.2 | 5.7 | 0.664 |
| t4 elliptical | 0 | log_s | 2.43 | 124 | 195 | 15.5 |
| t4 elliptical | 0 | rho | 3.38 | 168 | 172 | 6.83 |
| t4 elliptical | 0 | nu | 1.95 | 265 | 470 | 455 |

## Agreement with the reference, and stability

Per model and method: the largest |dev| over the quantities (with E in 2-D), and the largest spread.

| model | family | rho | iid dev, spread | latent chi dev, spread | latent Burr dev, spread | rays Burr dev, spread | walk dev, spread |
|---|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | 1.9, 1.4 | 1.9, 1.2 | 1.8, 1.2 | 0.8, 1.3 | 1.5, 1.1 |
| 2-D | Gaussian | 0.5 | 1.7, 1.6 | 1.5, 1.3 | 1.1, 1.3 | 1.7, 1.3 | 1.3, 1.1 |
| 2-D | Gaussian | 0.9 | 0.9, 1.7 | 2.1, 1.3 | 1.3, 1.4 | 2.3, 1.2 | 0.9, 1.1 |
| 2-D | t4 | 0 | 1.6, 1905.3 | 1.0, 20.4 | 1.2, 1.4 | 0.7, 1.7 | 2.0, 1.2 |
| 2-D | t4 | 0.5 | 1.8, 5246.6 | 0.9, 36.6 | 1.1, 1.4 | 1.2, 1.5 | 1.0, 1.1 |
| 2-D | t4 | 0.9 | 3.4, 5128.8 | 1.5, 17.1 | 2.0, 1.4 | 1.8, 1.3 | 0.5, 1.1 |
| 2-D | t4 elliptical | 0 | 1.1, 2562.6 | 2.0, 9.6 | 2.0, 1.3 | 2.0, 1.2 | 1.2, 1.1 |
| 3-D | Gaussian | 0 | 1.1, 1.5 | 1.7, 1.4 | 2.1, 1.3 | 2.1, 1.3 | 2.8, 1.2 |
| 3-D | Gaussian | 0.5 | 0.4, 1.3 | 1.0, 1.3 | 1.2, 1.2 | 0.6, 1.2 | 1.4, 1.2 |
| 3-D | Gaussian | 0.9 | 1.7, 1.4 | 1.7, 1.3 | 0.3, 1.2 | 1.6, 1.3 | 0.9, 1.2 |
| 3-D | t4 | 0 | 2.9, 1668.0 | 2.6, 16.4 | 2.6, 1.4 | 2.5, 5.5 | 1.8, 1.7 |
| 3-D | t4 | 0.5 | 1.0, 998.3 | 1.9, 17.9 | 0.6, 1.4 | 1.3, 2.7 | 1.5, 1.3 |
| 3-D | t4 | 0.9 | 1.4, 4107.8 | 1.1, 3.4 | 1.7, 1.4 | 1.6, 1.4 | 1.2, 1.2 |
| 3-D | t4 elliptical | 0 | 1.3, 2257.3 | 1.6, 4.0 | 0.9, 1.3 | 0.9, 1.3 | 1.6, 1.2 |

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
| 2-D | t4 | 0 | E | +22.72117 ± 0.00053 | +22.72081 | +0.7 |
| 2-D | t4 | 0 | bias_B | +0.06685 ± 0.00002 | +0.06684 | +0.3 |
| 2-D | t4 | 0 | bias_D | +0.08480 ± 0.00003 | +0.08481 | -0.3 |
| 2-D | t4 | 0 | log_s | -0.70853 ± 0.00149 | -0.70945 | +0.6 |
| 2-D | t4 | 0 | rho | -0.96579 ± 0.00119 | -0.96437 | -1.2 |
| 2-D | t4 | 0 | nu | -0.07719 ± 0.00036 | -0.07675 | -1.2 |
| 2-D | t4 | 0.5 | E | +22.36361 ± 0.00047 | +22.36314 | +1.0 |
| 2-D | t4 | 0.5 | bias_B | +0.06344 ± 0.00002 | +0.06344 | -0.2 |
| 2-D | t4 | 0.5 | bias_D | +0.08553 ± 0.00003 | +0.08556 | -1.1 |
| 2-D | t4 | 0.5 | log_s | -0.89274 ± 0.00137 | -0.89422 | +1.1 |
| 2-D | t4 | 0.5 | rho | -0.50825 ± 0.00140 | -0.50813 | -0.1 |
| 2-D | t4 | 0.5 | nu | -0.10439 ± 0.00036 | -0.10470 | +0.8 |
| 2-D | t4 | 0.9 | E | +22.20005 ± 0.00055 | +22.19950 | +1.0 |
| 2-D | t4 | 0.9 | bias_B | +0.06220 ± 0.00003 | +0.06225 | -1.7 |
| 2-D | t4 | 0.9 | bias_D | +0.08385 ± 0.00005 | +0.08379 | +1.2 |
| 2-D | t4 | 0.9 | log_s | -0.90501 ± 0.00185 | -0.90705 | +1.1 |
| 2-D | t4 | 0.9 | rho | -0.33171 ± 0.00508 | -0.34165 | +2.0 |
| 2-D | t4 | 0.9 | nu | -0.11485 ± 0.00050 | -0.11414 | -1.4 |
| 2-D | t4 elliptical | 0 | E | +22.87176 ± 0.00051 | +22.87221 | -0.9 |
| 2-D | t4 elliptical | 0 | bias_B | +0.06601 ± 0.00002 | +0.06601 | -0.0 |
| 2-D | t4 elliptical | 0 | bias_D | +0.08079 ± 0.00003 | +0.08079 | -0.2 |
| 2-D | t4 elliptical | 0 | log_s | -0.59669 ± 0.00119 | -0.59615 | -0.4 |
| 2-D | t4 elliptical | 0 | rho | -1.04539 ± 0.00076 | -1.04389 | -2.0 |
| 2-D | t4 elliptical | 0 | nu | -0.10146 ± 0.00028 | -0.10148 | +0.1 |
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
| 3-D | t4 | 0 | E | +22.59609 ± 0.00064 | - | +nan |
| 3-D | t4 | 0 | bias_B | +0.06921 ± 0.00003 | +0.06925 ± 0.00006 | -0.6 |
| 3-D | t4 | 0 | bias_C | +0.07334 ± 0.00004 | +0.07340 ± 0.00014 | -0.4 |
| 3-D | t4 | 0 | bias_D | +0.08460 ± 0.00004 | +0.08456 ± 0.00010 | +0.4 |
| 3-D | t4 | 0 | log_s | -0.62827 ± 0.00187 | -0.63371 ± 0.00505 | +1.0 |
| 3-D | t4 | 0 | rho | -1.44289 ± 0.00204 | -1.44311 ± 0.00624 | +0.0 |
| 3-D | t4 | 0 | nu | -0.06616 ± 0.00042 | -0.05862 ± 0.00285 | -2.6 |
| 3-D | t4 | 0.5 | E | +22.17203 ± 0.00068 | - | +nan |
| 3-D | t4 | 0.5 | bias_B | +0.06364 ± 0.00003 | +0.06359 ± 0.00007 | +0.6 |
| 3-D | t4 | 0.5 | bias_C | +0.06781 ± 0.00005 | +0.06784 ± 0.00016 | -0.2 |
| 3-D | t4 | 0.5 | bias_D | +0.07893 ± 0.00005 | +0.07889 ± 0.00019 | +0.2 |
| 3-D | t4 | 0.5 | log_s | -0.66850 ± 0.00258 | -0.66634 ± 0.00253 | -0.6 |
| 3-D | t4 | 0.5 | rho | -0.45754 ± 0.00309 | -0.45819 ± 0.01027 | +0.1 |
| 3-D | t4 | 0.5 | nu | -0.09486 ± 0.00054 | -0.09476 ± 0.00138 | -0.1 |
| 3-D | t4 | 0.9 | E | +22.05157 ± 0.00135 | - | +nan |
| 3-D | t4 | 0.9 | bias_B | +0.06187 ± 0.00009 | +0.06173 ± 0.00021 | +0.6 |
| 3-D | t4 | 0.9 | bias_C | +0.06534 ± 0.00015 | +0.06533 ± 0.00028 | +0.0 |
| 3-D | t4 | 0.9 | bias_D | +0.07519 ± 0.00015 | +0.07544 ± 0.00023 | -0.9 |
| 3-D | t4 | 0.9 | log_s | -0.56009 ± 0.00550 | -0.57005 ± 0.00202 | +1.7 |
| 3-D | t4 | 0.9 | rho | -0.18287 ± 0.01695 | -0.23779 ± 0.03032 | +1.6 |
| 3-D | t4 | 0.9 | nu | -0.11756 ± 0.00103 | -0.11663 ± 0.00070 | -0.7 |
| 3-D | t4 elliptical | 0 | E | +22.76959 ± 0.00061 | - | +nan |
| 3-D | t4 elliptical | 0 | bias_B | +0.06733 ± 0.00002 | +0.06731 ± 0.00003 | +0.5 |
| 3-D | t4 elliptical | 0 | bias_C | +0.07109 ± 0.00003 | +0.07113 ± 0.00003 | -0.9 |
| 3-D | t4 elliptical | 0 | bias_D | +0.08157 ± 0.00004 | +0.08163 ± 0.00007 | -0.8 |
| 3-D | t4 elliptical | 0 | log_s | -0.57234 ± 0.00153 | -0.57241 ± 0.00148 | +0.0 |
| 3-D | t4 elliptical | 0 | rho | -1.53536 ± 0.00148 | -1.53547 ± 0.00264 | +0.0 |
| 3-D | t4 elliptical | 0 | nu | -0.10804 ± 0.00034 | -0.10819 ± 0.00017 | +0.4 |

## Directions per grid and radii per direction (latent Burr)

16 blocks of 256 replicates per setting and model. Grid 'rotated': one fixed grid under a random rotation (2-D equispaced angles; 3-D octahedron 6, icosahedron 12, dodecahedron 20, and both of the last weighted to be exact to degree 9, 32). Grid 'stratified': one independent uniform direction in each of that many equal-area pieces of the circle or sphere. Evaluations per replicate = directions x radii. Speed-up over iid: median over the models, with the lowest model in brackets; spread: the largest over models and quantities.

### 2-D

| grid | directions | radii | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| rotated | 4 | 4 | 16 | 10 | 4.42 [3.9] | 3.67 [2.8] | 7.47 [3.8] | 5.43 [2.1] | 69.6 [29] | 1.8 |
| rotated | 4 | 8 | 32 | 15 | 6.63 [5.6] | 7.48 [5.1] | 10.7 [3.6] | 5.15 [1.8] | 122 [51] | 1.8 |
| rotated | 4 | 16 | 64 | 27 | 4.79 [3.9] | 8.15 [4.6] | 14.8 [2.9] | 3.07 [1.2] | 148 [58] | 1.5 |
| rotated | 4 | 32 | 128 | 49 | 3.51 [2.1] | 4.81 [2.5] | 12.1 [1.6] | 1.72 [0.67] | 130 [81] | 1.3 |
| rotated | 8 | 4 | 32 | 15 | 11.5 [8.5] | 6.57 [4.1] | 12 [8.5] | 21.5 [8.6] | 91.9 [41] | 1.5 |
| rotated | 8 | 8 | 64 | 26 | 32.2 [18] | 11.7 [5.7] | 15.3 [11] | 37.1 [9.8] | 136 [58] | 1.7 |
| rotated | 8 | 16 | 128 | 50 | 53.8 [22] | 12.4 [5] | 27.6 [17] | 58.9 [8.8] | 161 [80] | 1.4 |
| rotated | 8 | 32 | 256 | 102 | 49.2 [16] | 7.76 [2.4] | 21.2 [15] | 44 [4.9] | 157 [78] | 1.2 |
| rotated | 16 | 4 | 64 | 28 | 12.3 [8.8] | 9.06 [4.5] | 13.8 [9.1] | 25.1 [11] | 103 [40] | 1.4 |
| rotated | 16 | 8 | 128 | 51 | 35 [21] | 18.1 [12] | 18.4 [12] | 41 [16] | 148 [60] | 1.4 |
| rotated | 16 | 16 | 256 | 98 | 77.3 [34] | 36.8 [30] | 62.8 [16] | 80.8 [32] | 173 [68] | 1.3 |
| rotated | 16 | 32 | 512 | 208 | 111 [43] | 60.3 [42] | 109 [17] | 94 [26] | 205 [84] | 1.3 |
| rotated | 32 | 4 | 128 | 53 | 12.9 [9.1] | 7.8 [5] | 15.2 [9.4] | 26.3 [11] | 109 [41] | 1.4 |
| rotated | 32 | 8 | 256 | 90 | 35 [19] | 18.1 [12] | 19.8 [11] | 49.4 [17] | 144 [54] | 1.4 |
| rotated | 32 | 16 | 512 | 180 | 71.6 [31] | 43.5 [31] | 76.4 [14] | 105 [52] | 163 [61] | 1.3 |
| rotated | 32 | 32 | 1024 | 417 | 115 [40] | 70.4 [60] | 176 [16] | 153 [99] | 178 [73] | 1.3 |
| stratified | 8 | 8 | 64 | 28 | 6.66 [3.8] | 2.78 [2.1] | 11.2 [5.6] | 7.62 [2.1] | 98.9 [41] | 1.6 |
| stratified | 8 | 16 | 128 | 50 | 4.64 [2.5] | 1.91 [1.3] | 13.3 [5.1] | 4.95 [1.2] | 102 [41] | 1.4 |
| stratified | 16 | 8 | 128 | 52 | 15.5 [11] | 7.25 [4.5] | 17.3 [10] | 19.5 [6] | 134 [57] | 1.4 |
| stratified | 16 | 16 | 256 | 99 | 10.7 [8.6] | 5.7 [3.1] | 30.6 [11] | 15.4 [5] | 126 [62] | 1.3 |
| stratified | 32 | 8 | 256 | 100 | 25.9 [17] | 13.1 [8.5] | 17.3 [11] | 34.1 [12] | 137 [57] | 1.3 |
| stratified | 32 | 16 | 512 | 211 | 30.2 [19] | 15.3 [10] | 45.7 [14] | 34.8 [11] | 155 [67] | 1.3 |

### 3-D

| grid | directions | radii | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| rotated | 6 | 2 | 12 | 15 | 2.75 [2] | 1.77 [1.2] | 4.45 [3.1] | 3.82 [2.8] | 25.5 [19] | 2.1 |
| rotated | 6 | 4 | 24 | 21 | 5.52 [3.3] | 3.58 [2.2] | 7.62 [4.4] | 5.54 [3.4] | 47.9 [27] | 2.0 |
| rotated | 6 | 8 | 48 | 34 | 4.52 [2.3] | 4.06 [1.8] | 12.7 [3.9] | 5.91 [2.5] | 50.9 [27] | 1.4 |
| rotated | 6 | 16 | 96 | 62 | 2.97 [1.4] | 2.2 [1] | 10.2 [2.5] | 3.77 [1.5] | 53.5 [24] | 1.3 |
| rotated | 12 | 2 | 24 | 22 | 4.45 [4] | 3.15 [1.7] | 6.02 [4.9] | 5.11 [4] | 34.4 [22] | 2.8 |
| rotated | 12 | 4 | 48 | 36 | 10.4 [6.4] | 6.14 [3.7] | 9 [5.5] | 6.18 [4] | 50.7 [31] | 1.8 |
| rotated | 12 | 8 | 96 | 57 | 15.9 [5.5] | 6.92 [4.3] | 15.4 [5.2] | 6.48 [3] | 65.5 [28] | 1.5 |
| rotated | 12 | 16 | 192 | 118 | 12.6 [3.1] | 4.12 [2.6] | 14.5 [3.5] | 4.12 [1.7] | 73.1 [22] | 1.3 |
| rotated | 20 | 2 | 40 | 33 | 5.35 [4] | 3.69 [1.8] | 7.59 [5.7] | 6.98 [5.6] | 40.2 [25] | 1.9 |
| rotated | 20 | 4 | 80 | 57 | 11.2 [8.6] | 6.76 [4.5] | 9.25 [6.3] | 7.04 [5.5] | 53.4 [31] | 1.7 |
| rotated | 20 | 8 | 160 | 103 | 17.3 [8.2] | 8.92 [4.2] | 14.1 [7.3] | 7.09 [4.5] | 63.9 [39] | 1.3 |
| rotated | 20 | 16 | 320 | 197 | 15.2 [4.5] | 5.5 [2.4] | 11.5 [4.9] | 4.44 [2.5] | 73 [30] | 1.3 |
| rotated | 32 | 2 | 64 | 47 | 6.25 [4.3] | 3.59 [2.2] | 7.25 [6.4] | 8.4 [6.3] | 39.4 [25] | 1.6 |
| rotated | 32 | 4 | 128 | 86 | 15.1 [10] | 7.24 [4.6] | 9.96 [7.6] | 11.1 [7.5] | 53.9 [34] | 1.5 |
| rotated | 32 | 8 | 256 | 150 | 24.6 [17] | 11.4 [4.3] | 17.9 [13] | 28.1 [7.6] | 65.8 [42] | 1.5 |
| rotated | 32 | 16 | 512 | 319 | 26.5 [14] | 7.8 [2.7] | 18.1 [11] | 28.3 [4.2] | 72.5 [50] | 1.3 |
| stratified | 12 | 4 | 48 | 38 | 2.27 [1.6] | 1.32 [0.83] | 7.4 [4.3] | 2.66 [1.3] | 40.9 [24] | 1.9 |
| stratified | 12 | 8 | 96 | 65 | 1.28 [0.96] | 0.791 [0.56] | 9.38 [3] | 1.69 [0.77] | 47.1 [20] | 1.3 |
| stratified | 20 | 4 | 80 | 55 | 3.13 [2.2] | 1.36 [1.1] | 8.1 [4.7] | 2.44 [1.3] | 49.9 [23] | 2.1 |
| stratified | 20 | 8 | 160 | 100 | 1.95 [1.4] | 0.859 [0.64] | 10.6 [3.8] | 1.47 [0.81] | 52.9 [20] | 1.4 |
| stratified | 32 | 4 | 128 | 87 | 4.06 [3.3] | 2.25 [1.7] | 9.8 [5.3] | 3.27 [2.5] | 51.8 [23] | 1.3 |
| stratified | 32 | 8 | 256 | 165 | 2.52 [2] | 1.36 [1.1] | 11.1 [4.7] | 2.24 [1.3] | 56.6 [20] | 1.4 |

## Radius law scale and tail (latent Burr, 3-D, 32 directions, 8 radii)

| scale / sqrt(k) | tail | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1.5 | 256 | 180 | 22 [12] | 7.63 [3.9] | 14.8 [9.8] | 19.3 [7.3] | 66.4 [41] | 1.3 |
| 0.6 | 3 | 256 | 127 | 7.38 [5.1] | 3.76 [2.3] | 4.68 [3.6] | 5.11 [3.6] | 14 [11] | 1.9 |
| 0.6 | 6 | 256 | 115 | 0.326 [0.15] | 0.185 [0.15] | 0.126 [0.12] | 0.16 [0.14] | 0.842 [0.33] | 25.7 |
| 1 | 1.5 | 256 | 225 | 19.6 [11] | 7.98 [3.8] | 17.7 [13] | 30.2 [7.2] | 155 [88] | 1.3 |
| 1 | 3 | 256 | 155 | 24.7 [19] | 11.4 [4.6] | 19.2 [13] | 30.3 [7.4] | 68.5 [45] | 1.7 |
| 1 | 6 | 256 | 116 | 14.2 [4.1] | 7.44 [3.8] | 5.44 [2.8] | 7.25 [2.3] | 7.5 [5.2] | 2.7 |
| 1.7 | 1.5 | 256 | 271 | 3.3 [2.5] | 2.29 [0.92] | 6.89 [3.7] | 12.7 [3.5] | 125 [82] | 1.3 |
| 1.7 | 3 | 256 | 210 | 7.07 [5.5] | 4.5 [2.6] | 14.5 [7.3] | 25.2 [4.9] | 222 [1.3e+02] | 1.3 |
| 1.7 | 6 | 256 | 165 | 18.2 [11] | 10.9 [4.5] | 21.3 [15] | 38.8 [7.4] | 119 [75] | 1.3 |

Seed 20261103; block b of method j for model m in dimension k uses default_rng([20261103, k, m, j, b]) (tuning sweep j = 100 + setting, design sweep j = 200 + setting).
