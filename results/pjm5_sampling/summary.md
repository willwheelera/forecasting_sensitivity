# PJM 5-bus: sampled radii along rotated grids against iid sampling and the walk (2-D, 3-D)

## How to read this

- A **replicate** is one rotated grid of directions. Sampling methods (latent chi, latent Burr, rays Burr): 16 equispaced directions with 16 radii each in 2-D, the 32-point degree-9 grid (icosahedron and dodecahedron) with 8 radii each in 3-D, unless stated. The walk: 8 directions (2-D) or the 12-point icosahedron (3-D). iid: 8 (2-D) or 12 (3-D) independent samples. Each replicate gives an estimate of E and of every sensitivity; the final estimate is the mean over replicates.
- An **evaluation** is one point where the density, the scores and the price are computed; a sampling replicate has directions x radii of them.
- **Speed-up over iid** is how many times faster than iid sampling a method reaches the same standard error: iid's (variance of one replicate x seconds per replicate) divided by the method's. Higher is faster; 1 is the same as iid; 10 reaches iid's standard error in a tenth of the time. Seconds exclude OPF solves and are timed serially, one process, on a map that already holds the cells.
- For the t models iid's own variance comes mostly from a few rare far-out samples (its spread below is in the hundreds or thousands), so speed-ups over iid there are known only roughly; comparisons between the other methods on the same model are not affected.
- **dev** is (estimate - reference) / standard error, the reference exact in 2-D and a spherical-radial quadrature with its own standard error in 3-D. With honest standard errors the largest |dev| over the 5-7 quantities of a model is mostly below 3.
- **spread** is the largest over the median of the block variances (64 blocks of 256 replicates): about 1.3 when the variance estimate is reliable, far larger when rare samples dominate it.
- Units: E in $/MWh; bias sensitivities in $/MWh per MW; log s, rho and nu sensitivities in $/MWh per unit. Bias rows are the median over the uncertain buses.

Settings: Burr tail 3 in latent space and 1.5 along the rays, scale sqrt(k); the walk is experiments/pjm5_rays.py's volume form (8 nodes per stretch, truncation TOL = 0.001), 8 blocks. 12 workers, wall time 47.1 s; serial timing 14.4 s.

## Cost per replicate

Microseconds per replicate (OPF solves excluded), with evaluations per replicate in brackets; median over the correlations. OPF solves, summed over each worker's map: iid 80, latent chi 87, latent Burr 289, rays Burr 2509, walk 34.

| dim | family | iid | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 5 (8) | 61 (256) | 55 (256) | 75 (256) | 73 (346) |
| 2-D | t4 | 8 (8) | 149 (256) | 131 (256) | 131 (256) | 307 (527) |
| 2-D | t4 elliptical | 7 (8) | 104 (256) | 99 (256) | 100 (256) | 265 (625) |
| 3-D | Gaussian | 7 (12) | 83 (256) | 77 (256) | 125 (256) | 124 (511) |
| 3-D | t4 | 12 (12) | 183 (256) | 215 (256) | 219 (256) | 652 (751) |
| 3-D | t4 elliptical | 10 (12) | 118 (256) | 150 (256) | 152 (256) | 637 (961) |

## Speed-up over iid

### 2-D

| family | rho | quantity | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| Gaussian | 0 | E | 7.92 | 19.4 | 20 | 634 |
| Gaussian | 0 | bias | 6.1 | 21.3 | 29.4 | 948 |
| Gaussian | 0 | log_s | 4.79 | 26.9 | 45.3 | 676 |
| Gaussian | 0 | rho | 4.09 | 20.4 | 45 | 300 |
| Gaussian | 0.5 | E | 11.1 | 28.4 | 29.4 | 297 |
| Gaussian | 0.5 | bias | 7.64 | 28 | 40.6 | 1.42e+03 |
| Gaussian | 0.5 | log_s | 6.2 | 34.3 | 62.7 | 242 |
| Gaussian | 0.5 | rho | 5.01 | 25.6 | 54 | 177 |
| Gaussian | 0.9 | E | 8.59 | 28.8 | 29.5 | 499 |
| Gaussian | 0.9 | bias | 5.62 | 25.4 | 43.2 | 1.92e+03 |
| Gaussian | 0.9 | log_s | 4.93 | 32 | 65 | 1.25e+03 |
| Gaussian | 0.9 | rho | 4.32 | 29.2 | 59.8 | 95.4 |
| t4 | 0 | E | 5.3 | 12 | 38.5 | 3.17 |
| t4 | 0 | bias | 6.07 | 11.4 | 25.2 | 2.05 |
| t4 | 0 | log_s | 3.41 | 15.6 | 81.5 | 13.4 |
| t4 | 0 | rho | 2.29 | 18 | 57.6 | 1.72 |
| t4 | 0 | nu | 0.218 | 13.9 | 6.22 | 0.742 |
| t4 | 0.5 | E | 5.4 | 12.3 | 60.2 | 6.28 |
| t4 | 0.5 | bias | 5.05 | 8.57 | 28 | 1.14 |
| t4 | 0.5 | log_s | 4.2 | 17.6 | 130 | 18.3 |
| t4 | 0.5 | rho | 3.07 | 25.3 | 65.8 | 2.5 |
| t4 | 0.5 | nu | 2.43 | 131 | 150 | 20.6 |
| t4 | 0.9 | E | 3.37 | 14.3 | 79.2 | 21.8 |
| t4 | 0.9 | bias | 4.47 | 11.1 | 28.8 | 1.18 |
| t4 | 0.9 | log_s | 2.34 | 16.8 | 103 | 25.3 |
| t4 | 0.9 | rho | 2.29 | 28.2 | 70.1 | 3.85 |
| t4 | 0.9 | nu | 0.897 | 53.8 | 210 | 32 |
| t4 elliptical | 0 | E | 6.33 | 22.3 | 116 | 755 |
| t4 elliptical | 0 | bias | 9.95 | 13 | 62.2 | 2.71e+03 |
| t4 elliptical | 0 | log_s | 5.14 | 27.7 | 175 | 538 |
| t4 elliptical | 0 | rho | 3.88 | 18.4 | 138 | 363 |
| t4 elliptical | 0 | nu | 2.17 | 164 | 869 | 2.21e+03 |

### 3-D

| family | rho | quantity | latent chi | latent Burr | rays Burr | walk |
|---|---|---|---|---|---|---|
| Gaussian | 0 | E | 7.59 | 14.7 | 8.06 | 81.2 |
| Gaussian | 0 | bias | 5.27 | 17.1 | 10.8 | 12 |
| Gaussian | 0 | log_s | 3.76 | 24.7 | 23.7 | 62.6 |
| Gaussian | 0 | rho | 4.3 | 21.7 | 17.6 | 8.24 |
| Gaussian | 0.5 | E | 14.7 | 17.6 | 9.59 | 35.5 |
| Gaussian | 0.5 | bias | 8.68 | 19.6 | 13.5 | 18.4 |
| Gaussian | 0.5 | log_s | 5.34 | 24.9 | 27.5 | 13.4 |
| Gaussian | 0.5 | rho | 8.37 | 23.8 | 16.9 | 3.93 |
| Gaussian | 0.9 | E | 21 | 20.9 | 10 | 13 |
| Gaussian | 0.9 | bias | 9.94 | 20.7 | 14.5 | 44.3 |
| Gaussian | 0.9 | log_s | 6.13 | 26.6 | 29.2 | 6.25 |
| Gaussian | 0.9 | rho | 4.73 | 21.4 | 16.1 | 1.64 |
| t4 | 0 | E | 3 | 7.53 | 4.23 | 0.284 |
| t4 | 0 | bias | 3.12 | 7.37 | 1.89 | 0.166 |
| t4 | 0 | log_s | 1.96 | 9.04 | 16.9 | 1.56 |
| t4 | 0 | rho | 1.66 | 9.57 | 4.91 | 0.521 |
| t4 | 0 | nu | 0.218 | 8.73 | 0.634 | 0.174 |
| t4 | 0.5 | E | 5.43 | 12.3 | 12.6 | 0.692 |
| t4 | 0.5 | bias | 5.04 | 8.94 | 4.81 | 0.214 |
| t4 | 0.5 | log_s | 3.65 | 17.1 | 34.7 | 3.08 |
| t4 | 0.5 | rho | 2.38 | 20.7 | 7.63 | 0.715 |
| t4 | 0.5 | nu | 1.04 | 39.2 | 8.48 | 1.49 |
| t4 | 0.9 | E | 3.65 | 13.7 | 26.4 | 4.33 |
| t4 | 0.9 | bias | 4.77 | 8.45 | 9.93 | 0.232 |
| t4 | 0.9 | log_s | 2.33 | 19.3 | 39.4 | 10.5 |
| t4 | 0.9 | rho | 2.12 | 16.6 | 10.7 | 0.784 |
| t4 | 0.9 | nu | 1.34 | 39.6 | 55.4 | 3.46 |
| t4 elliptical | 0 | E | 4.1 | 13.3 | 51.1 | 66.5 |
| t4 elliptical | 0 | bias | 6.04 | 7.95 | 25.8 | 32 |
| t4 elliptical | 0 | log_s | 3.39 | 17.3 | 89.9 | 48.1 |
| t4 elliptical | 0 | rho | 4.93 | 21.4 | 101 | 45.1 |
| t4 elliptical | 0 | nu | 2.06 | 171 | 440 | 776 |

## Agreement with the reference, and stability

Per model and method: the largest |dev| over the quantities (with E in 2-D), and the largest spread.

| model | family | rho | iid dev, spread | latent chi dev, spread | latent Burr dev, spread | rays Burr dev, spread | walk dev, spread |
|---|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | 0.9, 2.2 | 1.1, 1.3 | 0.6, 1.2 | 1.1, 1.2 | 1.0, 1.1 |
| 2-D | Gaussian | 0.5 | 1.1, 3.3 | 2.1, 1.4 | 1.2, 1.3 | 1.4, 1.3 | 0.5, 1.1 |
| 2-D | Gaussian | 0.9 | 0.8, 4.5 | 0.6, 1.6 | 2.6, 1.2 | 1.5, 1.2 | 0.8, 1.1 |
| 2-D | t4 | 0 | 3.6, 2.7 | 1.4, 6.2 | 2.1, 1.3 | 1.3, 1.3 | 0.6, 1.1 |
| 2-D | t4 | 0.5 | 1.2, 490.6 | 1.5, 7.9 | 1.3, 1.2 | 1.7, 1.4 | 0.8, 1.1 |
| 2-D | t4 | 0.9 | 2.1, 516.0 | 1.1, 8.3 | 1.9, 1.3 | 1.5, 1.3 | 0.3, 1.1 |
| 2-D | t4 elliptical | 0 | 1.6, 234.9 | 1.6, 6.7 | 1.1, 1.3 | 1.4, 1.3 | 1.1, 1.1 |
| 3-D | Gaussian | 0 | 1.2, 2.4 | 1.3, 1.4 | 2.1, 1.3 | 1.7, 1.3 | 2.4, 1.1 |
| 3-D | Gaussian | 0.5 | 2.1, 1.8 | 1.5, 1.4 | 1.5, 1.3 | 2.6, 1.2 | 2.5, 1.2 |
| 3-D | Gaussian | 0.9 | 2.1, 2.1 | 1.0, 1.3 | 0.7, 1.3 | 1.0, 1.3 | 1.2, 1.2 |
| 3-D | t4 | 0 | 2.5, 1.9 | 2.1, 6.6 | 2.4, 1.3 | 1.6, 5.1 | 1.5, 1.2 |
| 3-D | t4 | 0.5 | 0.9, 55.7 | 1.9, 4.0 | 1.2, 1.3 | 0.7, 2.0 | 1.8, 1.3 |
| 3-D | t4 | 0.9 | 1.9, 61.1 | 1.9, 2.9 | 1.2, 1.2 | 1.8, 1.3 | 0.9, 1.1 |
| 3-D | t4 elliptical | 0 | 0.6, 192.9 | 1.4, 3.8 | 0.6, 1.3 | 1.4, 1.3 | 2.3, 1.2 |

## Estimates

Latent Burr against the reference (2-D exact, 3-D spherical-radial with its se).

| model | family | rho | quantity | latent Burr | reference | dev |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | E | +23.54291 ± 0.00106 | +23.54241 | +0.5 |
| 2-D | Gaussian | 0 | bias_B | +0.06116 ± 0.00008 | +0.06113 | +0.3 |
| 2-D | Gaussian | 0 | bias_D | +0.03960 ± 0.00005 | +0.03963 | -0.6 |
| 2-D | Gaussian | 0 | log_s | +1.70536 ± 0.00643 | +1.70815 | -0.4 |
| 2-D | Gaussian | 0 | rho | -0.66283 ± 0.00297 | -0.66144 | -0.5 |
| 2-D | Gaussian | 0.5 | E | +23.25283 ± 0.00111 | +23.25275 | +0.1 |
| 2-D | Gaussian | 0.5 | bias_B | +0.06553 ± 0.00009 | +0.06551 | +0.2 |
| 2-D | Gaussian | 0.5 | bias_D | +0.04588 ± 0.00005 | +0.04582 | +1.2 |
| 2-D | Gaussian | 0.5 | log_s | +1.67259 ± 0.00708 | +1.66922 | +0.5 |
| 2-D | Gaussian | 0.5 | rho | -0.49544 ± 0.00363 | -0.49824 | +0.8 |
| 2-D | Gaussian | 0.9 | E | +23.07833 ± 0.00110 | +23.07728 | +1.0 |
| 2-D | Gaussian | 0.9 | bias_B | +0.06886 ± 0.00012 | +0.06866 | +1.6 |
| 2-D | Gaussian | 0.9 | bias_D | +0.04819 ± 0.00011 | +0.04838 | -1.8 |
| 2-D | Gaussian | 0.9 | log_s | +1.83565 ± 0.00752 | +1.82701 | +1.1 |
| 2-D | Gaussian | 0.9 | rho | -0.40764 ± 0.00968 | -0.38214 | -2.6 |
| 2-D | t4 | 0 | E | +24.15750 ± 0.00173 | +24.15729 | +0.1 |
| 2-D | t4 | 0 | bias_B | +0.05189 ± 0.00008 | +0.05186 | +0.4 |
| 2-D | t4 | 0 | bias_D | +0.03091 ± 0.00007 | +0.03076 | +2.1 |
| 2-D | t4 | 0 | log_s | +2.00697 ± 0.00522 | +2.00325 | +0.7 |
| 2-D | t4 | 0 | rho | -0.37348 ± 0.00390 | -0.37875 | +1.4 |
| 2-D | t4 | 0 | nu | -0.10822 ± 0.00040 | -0.10838 | +0.4 |
| 2-D | t4 | 0.5 | E | +23.98832 ± 0.00179 | +23.98989 | -0.9 |
| 2-D | t4 | 0.5 | bias_B | +0.05556 ± 0.00008 | +0.05567 | -1.3 |
| 2-D | t4 | 0.5 | bias_D | +0.03652 ± 0.00008 | +0.03655 | -0.4 |
| 2-D | t4 | 0.5 | log_s | +1.91359 ± 0.00542 | +1.91636 | -0.5 |
| 2-D | t4 | 0.5 | rho | -0.30236 ± 0.00486 | -0.30356 | +0.2 |
| 2-D | t4 | 0.5 | nu | -0.13300 ± 0.00045 | -0.13277 | -0.5 |
| 2-D | t4 | 0.9 | E | +23.87761 ± 0.00185 | +23.87692 | +0.4 |
| 2-D | t4 | 0.9 | bias_B | +0.05845 ± 0.00009 | +0.05850 | -0.5 |
| 2-D | t4 | 0.9 | bias_D | +0.03806 ± 0.00009 | +0.03806 | +0.0 |
| 2-D | t4 | 0.9 | log_s | +1.85149 ± 0.00543 | +1.84648 | +0.9 |
| 2-D | t4 | 0.9 | rho | -0.18129 ± 0.01419 | -0.17567 | -0.4 |
| 2-D | t4 | 0.9 | nu | -0.12776 ± 0.00064 | -0.12656 | -1.9 |
| 2-D | t4 elliptical | 0 | E | +24.17443 ± 0.00154 | +24.17315 | +0.8 |
| 2-D | t4 elliptical | 0 | bias_B | +0.05057 ± 0.00007 | +0.05055 | +0.3 |
| 2-D | t4 elliptical | 0 | bias_D | +0.02801 ± 0.00004 | +0.02798 | +0.7 |
| 2-D | t4 elliptical | 0 | log_s | +2.05655 ± 0.00469 | +2.05152 | +1.1 |
| 2-D | t4 elliptical | 0 | rho | -0.34950 ± 0.00290 | -0.35116 | +0.6 |
| 2-D | t4 elliptical | 0 | nu | -0.09790 ± 0.00037 | -0.09763 | -0.7 |
| 3-D | Gaussian | 0 | E | +23.89615 ± 0.00167 | - | +nan |
| 3-D | Gaussian | 0 | bias_B | +0.09062 ± 0.00011 | +0.09060 ± 0.00007 | +0.2 |
| 3-D | Gaussian | 0 | bias_C | +0.07798 ± 0.00010 | +0.07823 ± 0.00007 | -2.1 |
| 3-D | Gaussian | 0 | bias_D | +0.04368 ± 0.00006 | +0.04362 ± 0.00006 | +0.7 |
| 3-D | Gaussian | 0 | log_s | +3.82041 ± 0.00835 | +3.82897 ± 0.00339 | -0.9 |
| 3-D | Gaussian | 0 | rho | +0.86129 ± 0.00673 | +0.86117 ± 0.00756 | +0.0 |
| 3-D | Gaussian | 0.5 | E | +24.74556 ± 0.00233 | - | +nan |
| 3-D | Gaussian | 0.5 | bias_B | +0.15128 ± 0.00013 | +0.15160 ± 0.00017 | -1.5 |
| 3-D | Gaussian | 0.5 | bias_C | +0.12498 ± 0.00015 | +0.12483 ± 0.00015 | +0.7 |
| 3-D | Gaussian | 0.5 | bias_D | +0.05340 ± 0.00011 | +0.05341 ± 0.00010 | -0.1 |
| 3-D | Gaussian | 0.5 | log_s | +8.54265 ± 0.01056 | +8.54311 ± 0.00805 | -0.0 |
| 3-D | Gaussian | 0.5 | rho | +2.33213 ± 0.00691 | +2.34349 ± 0.01047 | -0.9 |
| 3-D | Gaussian | 0.9 | E | +25.79741 ± 0.00266 | - | +nan |
| 3-D | Gaussian | 0.9 | bias_B | +0.18970 ± 0.00024 | +0.18997 ± 0.00028 | -0.7 |
| 3-D | Gaussian | 0.9 | bias_C | +0.15480 ± 0.00033 | +0.15466 ± 0.00067 | +0.2 |
| 3-D | Gaussian | 0.9 | bias_D | +0.05747 ± 0.00028 | +0.05727 ± 0.00039 | +0.4 |
| 3-D | Gaussian | 0.9 | log_s | +11.87358 ± 0.01123 | +11.87433 ± 0.01430 | -0.0 |
| 3-D | Gaussian | 0.9 | rho | +2.80507 ± 0.02796 | +2.78405 ± 0.05515 | +0.3 |
| 3-D | t4 | 0 | E | +24.39042 ± 0.00191 | - | +nan |
| 3-D | t4 | 0 | bias_B | +0.07075 ± 0.00009 | +0.07082 ± 0.00011 | -0.5 |
| 3-D | t4 | 0 | bias_C | +0.06165 ± 0.00011 | +0.06150 ± 0.00020 | +0.6 |
| 3-D | t4 | 0 | bias_D | +0.03646 ± 0.00009 | +0.03644 ± 0.00014 | +0.1 |
| 3-D | t4 | 0 | log_s | +3.14242 ± 0.00644 | +3.13609 ± 0.00739 | +0.6 |
| 3-D | t4 | 0 | rho | +0.83392 ± 0.00752 | +0.82757 ± 0.00822 | +0.6 |
| 3-D | t4 | 0 | nu | -0.08640 ± 0.00054 | -0.07835 ± 0.00337 | -2.4 |
| 3-D | t4 | 0.5 | E | +24.99514 ± 0.00238 | - | +nan |
| 3-D | t4 | 0.5 | bias_B | +0.10500 ± 0.00010 | +0.10522 ± 0.00016 | -1.2 |
| 3-D | t4 | 0.5 | bias_C | +0.08921 ± 0.00013 | +0.08886 ± 0.00032 | +1.0 |
| 3-D | t4 | 0.5 | bias_D | +0.04593 ± 0.00012 | +0.04624 ± 0.00031 | -0.9 |
| 3-D | t4 | 0.5 | log_s | +5.39693 ± 0.00701 | +5.40044 ± 0.00718 | -0.4 |
| 3-D | t4 | 0.5 | rho | +1.42957 ± 0.00758 | +1.43732 ± 0.02259 | -0.3 |
| 3-D | t4 | 0.5 | nu | +0.03458 ± 0.00076 | +0.03399 ± 0.00183 | +0.3 |
| 3-D | t4 | 0.9 | E | +25.61388 ± 0.00278 | - | +nan |
| 3-D | t4 | 0.9 | bias_B | +0.12500 ± 0.00016 | +0.12517 ± 0.00026 | -0.5 |
| 3-D | t4 | 0.9 | bias_C | +0.10436 ± 0.00023 | +0.10411 ± 0.00038 | +0.6 |
| 3-D | t4 | 0.9 | bias_D | +0.04853 ± 0.00020 | +0.04869 ± 0.00036 | -0.4 |
| 3-D | t4 | 0.9 | log_s | +6.81674 ± 0.00729 | +6.82418 ± 0.00767 | -0.7 |
| 3-D | t4 | 0.9 | rho | +1.73916 ± 0.03002 | +1.63077 ± 0.08703 | +1.2 |
| 3-D | t4 | 0.9 | nu | +0.18328 ± 0.00121 | +0.18360 ± 0.00218 | -0.1 |
| 3-D | t4 elliptical | 0 | E | +24.49402 ± 0.00194 | - | +nan |
| 3-D | t4 elliptical | 0 | bias_B | +0.06592 ± 0.00008 | +0.06596 ± 0.00004 | -0.3 |
| 3-D | t4 elliptical | 0 | bias_C | +0.05692 ± 0.00008 | +0.05689 ± 0.00004 | +0.3 |
| 3-D | t4 elliptical | 0 | bias_D | +0.03194 ± 0.00005 | +0.03192 ± 0.00003 | +0.3 |
| 3-D | t4 elliptical | 0 | log_s | +3.06004 ± 0.00573 | +3.06100 ± 0.00133 | -0.2 |
| 3-D | t4 elliptical | 0 | rho | +0.85944 ± 0.00600 | +0.85875 ± 0.00334 | +0.1 |
| 3-D | t4 elliptical | 0 | nu | -0.06048 ± 0.00042 | -0.06023 ± 0.00010 | -0.6 |

## Directions per grid and radii per direction (latent Burr)

16 blocks of 256 replicates per setting and model. Grid 'rotated': one fixed grid under a random rotation (2-D equispaced angles; 3-D octahedron 6, icosahedron 12, dodecahedron 20, and both of the last weighted to be exact to degree 9, 32). Grid 'stratified': one independent uniform direction in each of that many equal-area pieces of the circle or sphere. Evaluations per replicate = directions x radii. Speed-up over iid: median over the models, with the lowest model in brackets; spread: the largest over models and quantities.

### 2-D

| grid | directions | radii | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| rotated | 4 | 4 | 16 | 11 | 3.04 [2.5] | 2.57 [1.9] | 4.93 [2.6] | 5.1 [3.2] | 28.3 [4] | 1.4 |
| rotated | 4 | 8 | 32 | 16 | 6.52 [3.8] | 4.49 [2.4] | 10.7 [4] | 9.15 [4] | 45.1 [6.5] | 1.4 |
| rotated | 4 | 16 | 64 | 22 | 10.5 [5.8] | 4.8 [2.2] | 15.1 [6] | 7 [2.9] | 66.4 [6.7] | 1.3 |
| rotated | 4 | 32 | 128 | 54 | 7.71 [4.4] | 4.58 [1.4] | 12.9 [4.3] | 4.33 [1.8] | 61 [5.8] | 1.2 |
| rotated | 8 | 4 | 32 | 16 | 4.43 [3.6] | 3.62 [3.3] | 6.92 [3.8] | 8.7 [5.6] | 38.6 [5.4] | 1.3 |
| rotated | 8 | 8 | 64 | 25 | 7.67 [5.1] | 6.53 [5] | 14.5 [5.6] | 14.9 [11] | 60.1 [7.4] | 1.3 |
| rotated | 8 | 16 | 128 | 50 | 18.5 [12] | 12.8 [9.6] | 25.4 [14] | 21.5 [18] | 93.5 [8.2] | 1.3 |
| rotated | 8 | 32 | 256 | 97 | 34.9 [23] | 20.8 [13] | 48.4 [20] | 45.9 [34] | 116 [6.8] | 1.3 |
| rotated | 16 | 4 | 64 | 28 | 5.25 [4] | 4.04 [3.7] | 7.79 [4.2] | 10.2 [6.6] | 45.3 [5.8] | 1.3 |
| rotated | 16 | 8 | 128 | 47 | 9.25 [5.7] | 6.9 [5.5] | 15.1 [6.3] | 16.3 [12] | 64.6 [9.5] | 1.2 |
| rotated | 16 | 16 | 256 | 97 | 19.3 [12] | 13.2 [10] | 27.2 [15] | 23.8 [18] | 109 [14] | 1.3 |
| rotated | 16 | 32 | 512 | 204 | 33.9 [23] | 21 [18] | 46 [25] | 51.1 [34] | 175 [23] | 1.3 |
| rotated | 32 | 4 | 128 | 51 | 5.43 [4.2] | 4.59 [3.9] | 7.49 [4.4] | 10.8 [7.5] | 51.9 [6.6] | 1.3 |
| rotated | 32 | 8 | 256 | 99 | 9.2 [5.3] | 6.54 [5] | 14.7 [5.9] | 15.7 [11] | 59.2 [8.7] | 1.2 |
| rotated | 32 | 16 | 512 | 202 | 18 [12] | 12.8 [9.5] | 24.1 [14] | 25.1 [18] | 105 [13] | 1.3 |
| rotated | 32 | 32 | 1024 | 379 | 29.6 [22] | 21.8 [17] | 50.2 [24] | 47.3 [33] | 170 [20] | 1.3 |
| stratified | 8 | 8 | 64 | 24 | 5.97 [4] | 5.46 [3.6] | 11.7 [4.3] | 9.5 [8.5] | 52.4 [5.1] | 1.3 |
| stratified | 8 | 16 | 128 | 55 | 7.62 [4.7] | 5.93 [3.9] | 14.4 [5.1] | 9.62 [7] | 63.2 [4.2] | 1.3 |
| stratified | 16 | 8 | 128 | 44 | 8.3 [5.6] | 6.73 [4.9] | 15.1 [6.1] | 13.1 [11] | 60.9 [8.4] | 1.3 |
| stratified | 16 | 16 | 256 | 93 | 13.7 [8.9] | 10.6 [6] | 20.9 [10] | 13.4 [10] | 72.8 [7.5] | 1.3 |
| stratified | 32 | 8 | 256 | 94 | 11.2 [5.8] | 6.7 [5.3] | 14.8 [6.4] | 17.7 [12] | 63.7 [9.4] | 1.3 |
| stratified | 32 | 16 | 512 | 189 | 16.4 [11] | 12.9 [8] | 23.6 [13] | 18.7 [15] | 89.8 [11] | 1.3 |

### 3-D

| grid | directions | radii | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| rotated | 6 | 2 | 12 | 14 | 2.51 [1.9] | 1.59 [1.2] | 3.61 [2.7] | 2.8 [2.1] | 6.8 [2.2] | 1.3 |
| rotated | 6 | 4 | 24 | 16 | 3.39 [2.7] | 2.09 [1.4] | 8.88 [4.6] | 3 [2.4] | 9.86 [2.7] | 1.4 |
| rotated | 6 | 8 | 48 | 32 | 5.22 [3.8] | 1.93 [1.3] | 13.6 [6.7] | 2.49 [1.8] | 10.8 [2.5] | 1.4 |
| rotated | 6 | 16 | 96 | 59 | 4.22 [3.2] | 1.18 [0.75] | 15.3 [4.6] | 1.73 [1.1] | 6.98 [1.6] | 1.3 |
| rotated | 12 | 2 | 24 | 24 | 3.61 [2.3] | 2.47 [1.8] | 5.05 [2.9] | 5.06 [3.1] | 11.1 [2.6] | 1.4 |
| rotated | 12 | 4 | 48 | 36 | 6 [3.8] | 3.51 [3] | 8.72 [5.3] | 8.32 [5.8] | 16.2 [3.4] | 1.4 |
| rotated | 12 | 8 | 96 | 66 | 12.4 [8.1] | 6.62 [3.6] | 14.2 [7] | 10.3 [5.4] | 22.2 [3.4] | 1.3 |
| rotated | 12 | 16 | 192 | 118 | 21.8 [15] | 11.7 [2.7] | 23.1 [8] | 8.43 [3.1] | 20.2 [2.1] | 1.4 |
| rotated | 20 | 2 | 40 | 31 | 4.01 [2.7] | 3.03 [2.4] | 6.33 [3.4] | 6.18 [3.7] | 13.2 [3.3] | 1.3 |
| rotated | 20 | 4 | 80 | 51 | 6.01 [4.3] | 4.17 [3.7] | 10.2 [6.2] | 9.23 [6.6] | 18.8 [4.5] | 1.4 |
| rotated | 20 | 8 | 160 | 96 | 13.2 [8.2] | 7.97 [4.9] | 19 [8.1] | 13.3 [8.4] | 30.5 [4.9] | 1.3 |
| rotated | 20 | 16 | 320 | 200 | 23.8 [15] | 11.5 [4.2] | 28.2 [11] | 11.7 [6.1] | 29.1 [3.5] | 1.3 |
| rotated | 32 | 2 | 64 | 48 | 4.25 [2.5] | 2.98 [2.4] | 5.84 [3.2] | 6.91 [3.6] | 13.4 [3.3] | 1.3 |
| rotated | 32 | 4 | 128 | 83 | 6.37 [4.2] | 4.6 [3.7] | 10.3 [6.7] | 10.4 [7.2] | 19.2 [6.1] | 1.3 |
| rotated | 32 | 8 | 256 | 146 | 14.3 [8.1] | 9.92 [8] | 21.3 [9.7] | 22 [10] | 41.3 [9.5] | 1.4 |
| rotated | 32 | 16 | 512 | 309 | 28 [16] | 18.7 [13] | 37 [21] | 42.9 [23] | 69 [14] | 1.3 |
| stratified | 12 | 4 | 48 | 35 | 2.42 [1.8] | 2.25 [1.6] | 4.2 [2.4] | 3.79 [2.6] | 10.9 [3] | 1.4 |
| stratified | 12 | 8 | 96 | 65 | 2.07 [1.4] | 1.9 [1.3] | 3.46 [2] | 2.74 [1.8] | 10.2 [2.3] | 1.3 |
| stratified | 20 | 4 | 80 | 55 | 3.01 [2.4] | 2.84 [2] | 6.58 [3.2] | 4.55 [3.3] | 12.6 [3.2] | 1.3 |
| stratified | 20 | 8 | 160 | 108 | 3.04 [1.9] | 2.83 [1.8] | 4.95 [2.7] | 3.86 [1.8] | 12.4 [2.6] | 1.3 |
| stratified | 32 | 4 | 128 | 77 | 4.63 [3.1] | 3.12 [2.3] | 8.71 [4.5] | 5.33 [4.4] | 15 [3.1] | 1.3 |
| stratified | 32 | 8 | 256 | 159 | 4.48 [3.7] | 3.38 [2.3] | 8.14 [5] | 4.46 [2.8] | 18.9 [2.4] | 1.4 |

## Radius law scale and tail (latent Burr, 3-D, 32 directions, 8 radii)

| scale / sqrt(k) | tail | evaluations | us | E | bias | log_s | rho | nu | spread |
|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1.5 | 256 | 178 | 7.26 [4.9] | 5.41 [4.4] | 10.9 [6.1] | 12.2 [6.5] | 21.6 [5.7] | 1.3 |
| 0.6 | 3 | 256 | 125 | 2.34 [1.4] | 1.6 [1.3] | 3.37 [1.6] | 3.29 [1.7] | 6.04 [1.6] | 1.3 |
| 0.6 | 6 | 256 | 109 | 0.114 [0.083] | 0.0934 [0.08] | 0.119 [0.089] | 0.138 [0.093] | 0.295 [0.094] | 3.0 |
| 1 | 1.5 | 256 | 216 | 15.7 [11] | 11.3 [6.8] | 27.3 [17] | 28.3 [19] | 63.7 [15] | 1.3 |
| 1 | 3 | 256 | 155 | 14 [8.4] | 10.2 [7.4] | 20.8 [10] | 20.1 [11] | 43.1 [9.8] | 1.4 |
| 1 | 6 | 256 | 117 | 3.64 [1.8] | 2.82 [1.6] | 3.55 [1.6] | 4.03 [1.7] | 5.6 [1.2] | 1.5 |
| 1.7 | 1.5 | 256 | 275 | 8.71 [6.1] | 6.72 [4.7] | 19.2 [15] | 20.5 [16] | 40.2 [14] | 1.3 |
| 1.7 | 3 | 256 | 235 | 15.4 [12] | 14.8 [9.6] | 36.1 [26] | 32 [23] | 73.6 [24] | 1.3 |
| 1.7 | 6 | 256 | 169 | 28.9 [23] | 24.4 [16] | 49.4 [33] | 54.3 [33] | 91.3 [23] | 1.3 |

Seed 20261103; block b of method j for model m in dimension k uses default_rng([20261103, k, m, j, b]) (tuning sweep j = 100 + setting, design sweep j = 200 + setting).
