# PJM 5-bus: sensitivity of E[LMP_B] from the region boundaries (2-D, 3-D)

Forecast 320/220/260 MW at B/C/D; error sd 10% of bus load. Parameters: bias_X = mean error at bus X (MW); log_s = log of a common sd multiplier s (d/dlog s = d/ds at s = 1); rho = equicorrelation (sds fixed); nu = t degrees of freedom (sds fixed). Units: $/MWh per MW (bias), per unit log s, per unit rho, per unit nu.

Likelihood ratio: 0 OPF solves this run (0: all reused from lr.parquet).

## Regions found from the forecast outward

| model | regions | OPF solves | regions by layer (0 = forecast region) | boundaries crossed | facets not crossed |
|---|---|---|---|---|---|
| 2-D | 62 | 62 | [1, 4, 8, 14, 13, 7, 8, 6, 1] | 115 | 0 |
| 3-D | 201 | 201 | [1, 5, 15, 31, 46, 36, 27, 22, 14, 4] | 519 | 0 |

2-D: 2 intersections of overlapping regions with equal LMPs (degenerate bases), added with signs: (40, 48) (-1), (40, 49) (-1).

3-D: 15 intersections of overlapping regions with equal LMPs (degenerate bases), added with signs: (98, 134) (-1), (101, 138) (-1), (101, 139) (-1), (101, 140) (-1), (104, 149) (-1), (104, 150) (-1), (134, 153) (-1), (135, 141) (-1), (143, 169) (-1), (143, 170) (-1), (144, 169) (-1), (145, 169) (-1), (32, 67) (-1), (32, 68) (-1), (32, 69) (-1).

Distance of each region from the forecast, in sd: the smallest |xi / sd| over the region (the Mahalanobis distance of its nearest point under independent errors). Regions within 4 sd:

| model | distance (sd) | LMP_B ($/MWh) | marginal units | binding lines |
|---|---|---|---|---|
| 2-D | 0.00 | 23.68 | Sundance + Brighton | D-E |
| 2-D | 1.07 | 21.74 | Park City + Brighton | D-E |
| 2-D | 1.61 | 15.00 | Park City | - |
| 2-D | 2.36 | 30.00 | Park City + Sundance + Brighton | A-B + D-E |
| 2-D | 2.41 | 84.08 | Park City + Sundance | A-B |
| 2-D | 3.42 | 119.87 | Park City + Solitude | A-B |
| 2-D | 3.88 | 14.00 | Alta | - |
| 3-D | 0.00 | 23.68 | Sundance + Brighton | D-E |
| 3-D | 0.97 | 21.74 | Park City + Brighton | D-E |
| 3-D | 1.48 | 15.00 | Park City | - |
| 3-D | 2.11 | 30.00 | Park City + Sundance + Brighton | A-B + D-E |
| 3-D | 2.15 | 84.08 | Park City + Sundance | A-B |
| 3-D | 3.00 | 119.87 | Park City + Solitude | A-B |
| 3-D | 3.42 | 14.00 | Alta | - |

Regions clipped to +-200 sd per error. A facet is crossed when the unit-variance t4 density of the projected error at its hyperplane (times max(1, distance in sd)) exceeds 1e-10.

## Expected LMP at B

2-D: exact (polar quadrature over each region; 'missing' = 1 - total probability, the mass outside the box or beyond uncrossed facets). 3-D: spherical-radial integration over the regions. Both against the mean of the 2^16 OPF solves used for the likelihood ratio.

| model | family | rho | E[LMP_B] regions | E[LMP_B] OPF samples | missing mass |
|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | 23.5424 | 23.586 ± 0.024 | -2.2e-15 |
| 2-D | Gaussian | 0.5 | 23.2527 | 23.229 ± 0.025 | 3.1e-15 |
| 2-D | Gaussian | 0.9 | 23.0773 | 23.043 ± 0.026 | 1.1e-15 |
| 2-D | t4 | 0 | 24.1573 | 24.161 ± 0.037 | 1.9e-09 |
| 2-D | t4 | 0.5 | 23.9899 | 23.993 ± 0.040 | 1.6e-09 |
| 2-D | t4 | 0.9 | 23.8769 | 23.833 ± 0.041 | 1.7e-09 |
| 2-D | t4 elliptical | 0 | 24.1732 | 24.197 ± 0.036 | 1.7e-09 |
| 3-D | Gaussian | 0 | 23.8963 ± 0.0010 | 23.847 ± 0.032 | nan |
| 3-D | Gaussian | 0.5 | 24.7489 ± 0.0019 | 24.712 ± 0.054 | nan |
| 3-D | Gaussian | 0.9 | 25.7983 ± 0.0038 | 25.840 ± 0.069 | nan |
| 3-D | t4 | 0 | 24.3858 ± 0.0041 | 24.382 ± 0.043 | nan |
| 3-D | t4 | 0.5 | 25.0001 ± 0.0036 | 24.978 ± 0.062 | nan |
| 3-D | t4 | 0.9 | 25.6171 ± 0.0036 | 25.596 ± 0.077 | nan |
| 3-D | t4 elliptical | 0 | 24.4943 ± 0.0004 | 24.483 ± 0.050 | nan |

## Sensitivities

flux: boundary flux (bias, log_s), deterministic; in brackets, a bound on what uncrossed facets could add. exact: 2-D integrals of p and p * score over each region polygon. rays: 3-D spherical-radial integration over the known regions (16 x 2^11 directions, 16 radial nodes per stretch, each ray truncated where it could add at most 1e-06). lr: 2^16 OPF solves, likelihood ratio. ± is one standard error.

### 2-D

| family | rho | param | flux | exact | lr | (flux - exact) / |exact| |
|---|---|---|---|---|---|
| Gaussian | 0 | bias_B | +0.06113 [0e+00] | +0.06113 | +0.0637 ± 0.0020 | 3.3e-15 |
| Gaussian | 0 | bias_D | +0.03963 [0e+00] | +0.03963 | +0.0389 ± 0.0010 | 1.6e-14 |
| Gaussian | 0 | log_s | +1.70815 [0e+00] | +1.70815 | +1.9544 ± 0.1656 | -9.5e-15 |
| Gaussian | 0 | rho | - | -0.66144 | -0.6660 ± 0.0673 | - |
| Gaussian | 0.5 | bias_B | +0.06551 [0e+00] | +0.06551 | +0.0632 ± 0.0020 | -2.6e-14 |
| Gaussian | 0.5 | bias_D | +0.04582 [0e+00] | +0.04582 | +0.0474 ± 0.0012 | -7.3e-14 |
| Gaussian | 0.5 | log_s | +1.66922 [0e+00] | +1.66922 | +1.5514 ± 0.1788 | -5.6e-15 |
| Gaussian | 0.5 | rho | - | -0.49824 | -0.4507 ± 0.0752 | - |
| Gaussian | 0.9 | bias_B | +0.06866 [0e+00] | +0.06866 | +0.0656 ± 0.0027 | 9.1e-15 |
| Gaussian | 0.9 | bias_D | +0.04838 [0e+00] | +0.04838 | +0.0483 ± 0.0024 | -1.6e-13 |
| Gaussian | 0.9 | log_s | +1.82701 [0e+00] | +1.82701 | +1.5572 ± 0.1847 | 4.4e-14 |
| Gaussian | 0.9 | rho | - | -0.38214 | -0.4523 ± 0.2446 | - |
| t4 | 0 | bias_B | +0.05186 [0e+00] | +0.05186 | +0.0529 ± 0.0013 | 1.2e-07 |
| t4 | 0 | bias_D | +0.03076 [0e+00] | +0.03076 | +0.0330 ± 0.0018 | 2.2e-07 |
| t4 | 0 | log_s | +2.00325 [0e+00] | +2.00325 | +1.9982 ± 0.1303 | -1.9e-06 |
| t4 | 0 | rho | - | -0.37875 | -0.2963 ± 0.1106 | - |
| t4 | 0 | nu | - | -0.10838 | -0.1148 ± 0.0274 | - |
| t4 | 0.5 | bias_B | +0.05567 [0e+00] | +0.05567 | +0.0551 ± 0.0014 | -4.2e-08 |
| t4 | 0.5 | bias_D | +0.03655 [0e+00] | +0.03655 | +0.0353 ± 0.0016 | 3.4e-07 |
| t4 | 0.5 | log_s | +1.91635 [0e+00] | +1.91636 | +1.9477 ± 0.1531 | -1.8e-06 |
| t4 | 0.5 | rho | - | -0.30356 | -0.2573 ± 0.1713 | - |
| t4 | 0.5 | nu | - | -0.13277 | -0.0982 ± 0.0291 | - |
| t4 | 0.9 | bias_B | +0.05850 [0e+00] | +0.05850 | +0.0581 ± 0.0017 | 7.9e-09 |
| t4 | 0.9 | bias_D | +0.03806 [0e+00] | +0.03806 | +0.0386 ± 0.0017 | 2.0e-08 |
| t4 | 0.9 | log_s | +1.84648 [0e+00] | +1.84648 | +1.7012 ± 0.1367 | -2.8e-10 |
| t4 | 0.9 | rho | - | -0.17567 | -0.1921 ± 0.3269 | - |
| t4 | 0.9 | nu | - | -0.12656 | -0.0854 ± 0.0376 | - |
| t4 elliptical | 0 | bias_B | +0.05055 [0e+00] | +0.05055 | +0.0507 ± 0.0013 | 1.1e-08 |
| t4 elliptical | 0 | bias_D | +0.02798 [0e+00] | +0.02798 | +0.0275 ± 0.0008 | 4.4e-09 |
| t4 elliptical | 0 | log_s | +2.05152 [0e+00] | +2.05152 | +2.1275 ± 0.1188 | 6.6e-08 |
| t4 elliptical | 0 | rho | - | -0.35116 | -0.2916 ± 0.0672 | - |
| t4 elliptical | 0 | nu | - | -0.09763 | -0.1046 ± 0.0166 | - |

### 3-D

| family | rho | param | flux | rays | lr | (flux - rays) / se |
|---|---|---|---|---|---|
| Gaussian | 0 | bias_B | +0.09068 [0e+00] | +0.09060 ± 0.00007 | +0.0861 ± 0.0023 | +1.3 |
| Gaussian | 0 | bias_C | +0.07815 [0e+00] | +0.07823 ± 0.00007 | +0.0733 ± 0.0021 | -1.2 |
| Gaussian | 0 | bias_D | +0.04368 [0e+00] | +0.04362 ± 0.00006 | +0.0434 ± 0.0013 | +1.1 |
| Gaussian | 0 | log_s | +3.83055 [0e+00] | +3.82897 ± 0.00339 | +3.4298 ± 0.2003 | +0.5 |
| Gaussian | 0 | rho | - | +0.86117 ± 0.00756 | +0.6810 ± 0.1481 | - |
| Gaussian | 0.5 | bias_B | +0.15141 [0e+00] | +0.15160 ± 0.00017 | +0.1519 ± 0.0032 | -1.1 |
| Gaussian | 0.5 | bias_C | +0.12530 [0e+00] | +0.12483 ± 0.00015 | +0.1212 ± 0.0035 | +3.1 |
| Gaussian | 0.5 | bias_D | +0.05350 [0e+00] | +0.05341 ± 0.00010 | +0.0500 ± 0.0026 | +0.9 |
| Gaussian | 0.5 | log_s | +8.55669 [0e+00] | +8.54311 ± 0.00805 | +8.2778 ± 0.2773 | +1.7 |
| Gaussian | 0.5 | rho | - | +2.34349 ± 0.01047 | +2.1194 ± 0.1795 | - |
| Gaussian | 0.9 | bias_B | +0.18995 [0e+00] | +0.18997 ± 0.00028 | +0.1853 ± 0.0062 | -0.1 |
| Gaussian | 0.9 | bias_C | +0.15456 [0e+00] | +0.15466 ± 0.00067 | +0.1553 ± 0.0086 | -0.1 |
| Gaussian | 0.9 | bias_D | +0.05725 [0e+00] | +0.05727 ± 0.00039 | +0.0604 ± 0.0071 | -0.1 |
| Gaussian | 0.9 | log_s | +11.86545 [0e+00] | +11.87433 ± 0.01430 | +11.9785 ± 0.3253 | -0.6 |
| Gaussian | 0.9 | rho | - | +2.78405 ± 0.05515 | +1.8374 ± 0.7558 | - |
| t4 | 0 | bias_B | +0.07076 [0e+00] | +0.07082 ± 0.00011 | +0.0701 ± 0.0016 | -0.5 |
| t4 | 0 | bias_C | +0.06162 [0e+00] | +0.06150 ± 0.00020 | +0.0593 ± 0.0023 | +0.6 |
| t4 | 0 | bias_D | +0.03645 [0e+00] | +0.03644 ± 0.00014 | +0.0366 ± 0.0019 | +0.1 |
| t4 | 0 | log_s | +3.13974 [0e+00] | +3.13609 ± 0.00739 | +3.1156 ± 0.1514 | +0.5 |
| t4 | 0 | rho | - | +0.82757 ± 0.00822 | +0.7690 ± 0.1837 | - |
| t4 | 0 | nu | - | -0.07835 ± 0.00337 | -0.1036 ± 0.0281 | - |
| t4 | 0.5 | bias_B | +0.10502 [0e+00] | +0.10522 ± 0.00016 | +0.1024 ± 0.0021 | -1.2 |
| t4 | 0.5 | bias_C | +0.08928 [0e+00] | +0.08886 ± 0.00032 | +0.0902 ± 0.0029 | +1.3 |
| t4 | 0.5 | bias_D | +0.04598 [0e+00] | +0.04624 ± 0.00031 | +0.0495 ± 0.0026 | -0.8 |
| t4 | 0.5 | log_s | +5.39366 [0e+00] | +5.40044 ± 0.00718 | +5.2671 ± 0.2089 | -0.9 |
| t4 | 0.5 | rho | - | +1.43732 ± 0.02259 | +1.3385 ± 0.3256 | - |
| t4 | 0.5 | nu | - | +0.03399 ± 0.00183 | +0.0130 ± 0.0535 | - |
| t4 | 0.9 | bias_B | +0.12510 [0e+00] | +0.12517 ± 0.00026 | +0.1240 ± 0.0036 | -0.3 |
| t4 | 0.9 | bias_C | +0.10461 [0e+00] | +0.10411 ± 0.00038 | +0.1106 ± 0.0049 | +1.3 |
| t4 | 0.9 | bias_D | +0.04826 [0e+00] | +0.04869 ± 0.00036 | +0.0458 ± 0.0043 | -1.2 |
| t4 | 0.9 | log_s | +6.81454 [0e+00] | +6.82418 ± 0.00767 | +6.6993 ± 0.2453 | -1.3 |
| t4 | 0.9 | rho | - | +1.63077 ± 0.08703 | +2.3176 ± 0.8483 | - |
| t4 | 0.9 | nu | - | +0.18360 ± 0.00218 | +0.2145 ± 0.0507 | - |
| t4 elliptical | 0 | bias_B | +0.06597 [0e+00] | +0.06596 ± 0.00004 | +0.0649 ± 0.0016 | +0.4 |
| t4 elliptical | 0 | bias_C | +0.05689 [0e+00] | +0.05689 ± 0.00004 | +0.0558 ± 0.0015 | -0.0 |
| t4 elliptical | 0 | bias_D | +0.03190 [0e+00] | +0.03192 ± 0.00003 | +0.0331 ± 0.0011 | -0.5 |
| t4 elliptical | 0 | log_s | +3.06136 [0e+00] | +3.06100 ± 0.00133 | +3.0936 ± 0.1721 | +0.3 |
| t4 elliptical | 0 | rho | - | +0.85875 ± 0.00334 | +0.9136 ± 0.1889 | - |
| t4 elliptical | 0 | nu | - | -0.06023 ± 0.00010 | -0.1491 ± 0.0574 | - |

## Equal budgets

The flux method uses one OPF solve per region found. 'lr se at that budget' scales the likelihood-ratio se from 2^16 solves to that many; 'solves for 1%' is the number of OPF solves the likelihood ratio needs for a standard error of 1% of the reference value.

| model | family | rho | param | flux solves | lr se at that budget | solves for 1% |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | bias_B | 62 | 0.064 | 671,186 |
| 2-D | Gaussian | 0 | log_s | 62 | 5.384 | 6,159,041 |
| 2-D | Gaussian | 0.5 | bias_B | 62 | 0.066 | 635,525 |
| 2-D | Gaussian | 0.5 | log_s | 62 | 5.815 | 7,523,326 |
| 2-D | Gaussian | 0.9 | bias_B | 62 | 0.087 | 991,650 |
| 2-D | Gaussian | 0.9 | log_s | 62 | 6.006 | 6,700,900 |
| 2-D | t4 | 0 | bias_B | 62 | 0.043 | 425,468 |
| 2-D | t4 | 0 | log_s | 62 | 4.236 | 2,772,403 |
| 2-D | t4 | 0.5 | bias_B | 62 | 0.045 | 405,106 |
| 2-D | t4 | 0.5 | log_s | 62 | 4.979 | 4,185,572 |
| 2-D | t4 | 0.9 | bias_B | 62 | 0.055 | 552,481 |
| 2-D | t4 | 0.9 | log_s | 62 | 4.444 | 3,590,864 |
| 2-D | t4 elliptical | 0 | bias_B | 62 | 0.043 | 455,496 |
| 2-D | t4 elliptical | 0 | log_s | 62 | 3.861 | 2,196,164 |
| 3-D | Gaussian | 0 | bias_B | 201 | 0.041 | 405,586 |
| 3-D | Gaussian | 0 | log_s | 201 | 3.616 | 1,792,580 |
| 3-D | Gaussian | 0.5 | bias_B | 201 | 0.059 | 299,631 |
| 3-D | Gaussian | 0.5 | log_s | 201 | 5.008 | 690,617 |
| 3-D | Gaussian | 0.9 | bias_B | 201 | 0.112 | 693,732 |
| 3-D | Gaussian | 0.9 | log_s | 201 | 5.875 | 491,990 |
| 3-D | t4 | 0 | bias_B | 201 | 0.030 | 350,197 |
| 3-D | t4 | 0 | log_s | 201 | 2.734 | 1,527,544 |
| 3-D | t4 | 0.5 | bias_B | 201 | 0.039 | 270,708 |
| 3-D | t4 | 0.5 | log_s | 201 | 3.771 | 980,297 |
| 3-D | t4 | 0.9 | bias_B | 201 | 0.064 | 530,785 |
| 3-D | t4 | 0.9 | log_s | 201 | 4.430 | 846,909 |
| 3-D | t4 elliptical | 0 | bias_B | 201 | 0.028 | 364,351 |
| 3-D | t4 elliptical | 0 | log_s | 201 | 3.108 | 2,071,747 |
## Which boundaries carry the sensitivity

Each boundary's term is (price jump) x (flux). Layer = how many regions out from the forecast region (its own facets are layer 1). Boundaries whose terms are all below 1% of the largest are omitted.

### 2-D, Gaussian, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_D | log_s |
|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0076 | +0.0139 | -0.4667 |
| 1 | line A-B at +limit | 23.68 → 30.00 | +0.0048 | +0.0000 | +0.3649 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0104 | +0.0253 | -1.1865 |
| 2 | Brighton at max | 30.00 → 84.08 | +0.0370 | +0.0000 | +2.8516 |
| 3 | Sundance at max | 84.08 → 119.87 | +0.0013 | +0.0004 | +0.1427 |

Cumulative over layers: ≤ 1: bias_B +0.0124, bias_D +0.0139, log_s -0.1016; ≤ 2: bias_B +0.0599, bias_D +0.0393, log_s +1.5663; ≤ 3: bias_B +0.0611, bias_D +0.0396, log_s +1.7081; ≤ 4: bias_B +0.0611, bias_D +0.0396, log_s +1.7081

### 2-D, t4, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_D | log_s |
|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0063 | +0.0116 | -0.3890 |
| 1 | Sundance at max | 23.68 → 83.73 | +0.0003 | +0.0006 | +0.1028 |
| 1 | line A-B at +limit | 23.68 → 30.00 | +0.0037 | +0.0000 | +0.2806 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0070 | +0.0170 | -0.7976 |
| 2 | Brighton at max | 30.00 → 84.08 | +0.0296 | +0.0000 | +2.2797 |
| 3 | Sundance at max | 84.08 → 119.87 | +0.0045 | +0.0013 | +0.5065 |
| 5 | shedding starts at B | 120.10 → 1000.00 | +0.0000 | +0.0000 | +0.0260 |

Cumulative over layers: ≤ 1: bias_B +0.0104, bias_D +0.0122, log_s -0.0054; ≤ 2: bias_B +0.0471, bias_D +0.0293, log_s +1.4955; ≤ 3: bias_B +0.0518, bias_D +0.0307, log_s +1.9805; ≤ 4: bias_B +0.0518, bias_D +0.0307, log_s +1.9753

### 2-D, Gaussian, rho 0.9

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_D | log_s |
|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0073 | +0.0133 | -0.4475 |
| 1 | line A-B at +limit | 23.68 → 30.00 | +0.0048 | +0.0000 | +0.3656 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0136 | +0.0332 | -1.5557 |
| 2 | Brighton at max | 30.00 → 84.08 | +0.0370 | +0.0000 | +2.8553 |
| 3 | Sundance at max | 84.08 → 119.87 | +0.0057 | +0.0017 | +0.6407 |

Cumulative over layers: ≤ 1: bias_B +0.0121, bias_D +0.0133, log_s -0.0818; ≤ 2: bias_B +0.0628, bias_D +0.0465, log_s +1.2177; ≤ 3: bias_B +0.0687, bias_D +0.0484, log_s +1.8270; ≤ 4: bias_B +0.0687, bias_D +0.0484, log_s +1.8270

### 3-D, Gaussian, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_C | bias_D | log_s |
|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0076 | +0.0093 | +0.0140 | -0.4686 |
| 1 | line A-B at +limit | 23.68 → 30.00 | +0.0076 | +0.0056 | +0.0000 | +0.5742 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0117 | +0.0161 | +0.0285 | -1.3329 |
| 2 | Brighton at max | 30.00 → 84.08 | +0.0595 | +0.0436 | +0.0000 | +4.5869 |
| 3 | Sundance at max | 84.08 → 119.87 | +0.0042 | +0.0034 | +0.0012 | +0.4725 |

Cumulative over layers: ≤ 1: bias_B +0.0152, bias_C +0.0149, bias_D +0.0140, log_s +0.1059; ≤ 2: bias_B +0.0864, bias_C +0.0747, bias_D +0.0424, log_s +3.3626; ≤ 3: bias_B +0.0907, bias_C +0.0781, bias_D +0.0437, log_s +3.8306; ≤ 4: bias_B +0.0907, bias_C +0.0781, bias_D +0.0437, log_s +3.8306

### 3-D, t4, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_C | bias_D | log_s |
|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0069 | +0.0084 | +0.0126 | -0.4237 |
| 1 | Sundance at max | 23.68 → 83.73 | +0.0004 | +0.0004 | +0.0007 | +0.1105 |
| 1 | line A-B at +limit | 23.68 → 30.00 | +0.0053 | +0.0039 | +0.0000 | +0.4023 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0086 | +0.0119 | +0.0210 | -0.9817 |
| 2 | Brighton at max | 30.00 → 84.08 | +0.0424 | +0.0311 | +0.0000 | +3.2681 |
| 3 | Sundance at max | 84.08 → 119.87 | +0.0067 | +0.0054 | +0.0019 | +0.7500 |

Cumulative over layers: ≤ 1: bias_B +0.0126, bias_C +0.0128, bias_D +0.0133, log_s +0.0893; ≤ 2: bias_B +0.0638, bias_C +0.0559, bias_D +0.0343, log_s +2.3940; ≤ 3: bias_B +0.0707, bias_C +0.0615, bias_D +0.0364, log_s +3.1147; ≤ 4: bias_B +0.0707, bias_C +0.0616, bias_D +0.0364, log_s +3.1213

### 3-D, Gaussian, rho 0.9

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_C | bias_D | log_s |
|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0063 | +0.0077 | +0.0115 | -0.3862 |
| 1 | line A-B at +limit | 23.68 → 30.00 | +0.0147 | +0.0108 | +0.0000 | +1.1147 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0142 | +0.0197 | +0.0347 | -1.6247 |
| 2 | Brighton at max | 30.00 → 84.08 | +0.1198 | +0.0879 | +0.0000 | +9.2349 |
| 3 | Park City at 0 | 15.00 → 14.00 | +0.0006 | +0.0006 | +0.0006 | -0.0970 |
| 3 | Sundance at max | 84.08 → 119.87 | +0.0336 | +0.0272 | +0.0097 | +3.7692 |
| 3 | Alta at 0 | 14.00 → 10.00 | +0.0007 | +0.0007 | +0.0007 | -0.1455 |

Cumulative over layers: ≤ 1: bias_B +0.0210, bias_C +0.0185, bias_D +0.0115, log_s +0.7285; ≤ 2: bias_B +0.1550, bias_C +0.1260, bias_D +0.0462, log_s +8.3387; ≤ 3: bias_B +0.1899, bias_C +0.1546, bias_D +0.0572, log_s +11.8654; ≤ 4: bias_B +0.1899, bias_C +0.1546, bias_D +0.0572, log_s +11.8654

## Boundary terms in the arrow figure (2-D, rho 0)

Each row is a boundary between two regions, named by the event at it, with the LMP at B inside (inner, toward the forecast) and outside it. Entries are its contribution to dE[LMP_B]/dtheta for each model, in the units of the column header. 'all other boundaries' sums those with every term below 2% of the largest; the total includes the overlap corrections.

| layer | boundary | LMP_B inner → outer ($/MWh) | bias at B ($/MWh/MW): Gaussian | bias at B ($/MWh/MW): t4 | bias at D ($/MWh/MW): Gaussian | bias at D ($/MWh/MW): t4 | spread s ($/MWh): Gaussian | spread s ($/MWh): t4 |
|---|---|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0076 | +0.0063 | +0.0139 | +0.0116 | -0.4667 | -0.3890 |
| 1 | Sundance at max | 23.68 → 83.73 | +0.0000 | +0.0003 | +0.0000 | +0.0006 | +0.0000 | +0.1028 |
| 1 | A–B congests | 23.68 → 30.00 | +0.0048 | +0.0037 | +0.0000 | +0.0000 | +0.3649 | +0.2806 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0104 | +0.0070 | +0.0253 | +0.0170 | -1.1865 | -0.7976 |
| 2 | Brighton at max | 30.00 → 84.08 | +0.0370 | +0.0296 | +0.0000 | +0.0000 | +2.8516 | +2.2797 |
| 3 | Sundance at max | 84.08 → 119.87 | +0.0013 | +0.0045 | +0.0004 | +0.0013 | +0.1427 | +0.5065 |
| | all other boundaries | | +0.0001 | +0.0004 | +0.0000 | +0.0002 | +0.0021 | +0.0167 |
| | total | | +0.0611 | +0.0519 | +0.0396 | +0.0308 | +1.7081 | +1.9998 |

Seed 20261030.
