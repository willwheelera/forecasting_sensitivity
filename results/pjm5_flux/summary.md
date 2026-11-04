# PJM 5-bus: sensitivity of E[LMP_B] from the region boundaries (2-D, 3-D)

Forecast 360/220/220 MW at B/C/D; error sd 10% of bus load. Parameters: bias_X = mean error at bus X (MW); log_s = log of a common sd multiplier s (d/dlog s = d/ds at s = 1); rho = equicorrelation (sds fixed); nu = t degrees of freedom (sds fixed). Units: $/MWh per MW (bias), per unit log s, per unit rho, per unit nu.

Likelihood ratio: 0 OPF solves this run (0: all reused from lr.parquet).

## Regions found from the forecast outward

| model | regions | OPF solves | regions by layer (0 = forecast region) | boundaries crossed | facets not crossed |
|---|---|---|---|---|---|
| 2-D | 67 | 67 | [1, 4, 8, 13, 14, 11, 8, 5, 2, 1] | 128 | 0 |
| 3-D | 218 | 218 | [1, 5, 15, 30, 48, 40, 33, 24, 15, 6, 1] | 565 | 0 |

2-D: 3 intersections of overlapping regions with equal LMPs (degenerate bases), added with signs: (29, 43) (-1), (40, 51) (-1), (40, 52) (-1).

3-D: 13 intersections of overlapping regions with equal LMPs (degenerate bases), added with signs: (103, 145) (-1), (103, 146) (-1), (103, 147) (-1), (107, 157) (-1), (107, 158) (-1), (140, 148) (-1), (141, 172) (-1), (141, 175) (-1), (141, 176) (-1), (141, 177) (-1), (35, 69) (-1), (35, 70) (-1), (35, 71) (-1).

Regions clipped to +-200 sd per error. A facet is crossed when the unit-variance t4 density of the projected error at its hyperplane (times max(1, distance in sd)) exceeds 1e-10.

## Expected LMP at B

2-D: exact (polar quadrature over each region; 'missing' = 1 - total probability, the mass outside the box or beyond uncrossed facets). 3-D: spherical-radial integration over the regions. Both against the mean of the 2^16 OPF solves used for the likelihood ratio.

| model | family | rho | E[LMP_B] regions | E[LMP_B] OPF samples | missing mass |
|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | 22.6237 | 22.644 ± 0.016 | 2.0e-15 |
| 2-D | Gaussian | 0.5 | 22.1826 | 22.151 ± 0.017 | -1.1e-15 |
| 2-D | Gaussian | 0.9 | 21.9771 | 21.960 ± 0.018 | 1.8e-15 |
| 2-D | t4 | 0 | 22.7242 | 22.713 ± 0.021 | 1.9e-09 |
| 2-D | t4 | 0.5 | 22.3689 | 22.416 ± 0.030 | 1.7e-09 |
| 2-D | t4 | 0.9 | 22.2148 | 22.151 ± 0.022 | 1.7e-09 |
| 2-D | t4 elliptical | 0 | 22.8777 | 22.904 ± 0.026 | 1.7e-09 |
| 3-D | Gaussian | 0 | 22.5260 ± 0.0014 | 22.517 ± 0.017 | nan |
| 3-D | Gaussian | 0.5 | 22.0379 ± 0.0013 | 22.046 ± 0.019 | nan |
| 3-D | Gaussian | 0.9 | 21.8725 ± 0.0011 | 21.896 ± 0.020 | nan |
| 3-D | t4 | 0 | 22.5970 ± 0.0023 | 22.605 ± 0.022 | nan |
| 3-D | t4 | 0.5 | 22.1846 ± 0.0012 | 22.167 ± 0.028 | nan |
| 3-D | t4 | 0.9 | 22.1022 ± 0.0016 | 22.116 ± 0.048 | nan |
| 3-D | t4 elliptical | 0 | 22.7781 ± 0.0008 | 22.798 ± 0.037 | nan |

## Sensitivities

flux: boundary flux (bias, log_s), deterministic; in brackets, a bound on what uncrossed facets could add. exact: 2-D integrals of p and p * score over each region polygon. rays: 3-D spherical-radial integration over the known regions (16 x 2^11 directions, 16 radial nodes per stretch, each ray truncated where it could add at most 1e-06). lr: 2^16 OPF solves, likelihood ratio. ± is one standard error.

### 2-D

| family | rho | param | flux | exact | lr | (flux - exact) / |exact| |
|---|---|---|---|---|---|
| Gaussian | 0 | bias_B | +0.07549 [0e+00] | +0.07549 | +0.0751 ± 0.0005 | -7.4e-14 |
| Gaussian | 0 | bias_D | +0.08502 [0e+00] | +0.08502 | +0.0847 ± 0.0009 | 9.5e-14 |
| Gaussian | 0 | log_s | -0.45254 [0e+00] | -0.45254 | -0.3925 ± 0.0443 | 4.2e-12 |
| Gaussian | 0 | rho | - | -1.17820 | -1.1332 ± 0.0241 | - |
| Gaussian | 0.5 | bias_B | +0.06827 [0e+00] | +0.06827 | +0.0681 ± 0.0006 | 2.2e-14 |
| Gaussian | 0.5 | bias_D | +0.08338 [0e+00] | +0.08338 | +0.0840 ± 0.0009 | -9.3e-14 |
| Gaussian | 0.5 | log_s | -0.67516 [0e+00] | -0.67516 | -0.6722 ± 0.0429 | 9.3e-14 |
| Gaussian | 0.5 | rho | - | -0.63134 | -0.6953 ± 0.0319 | - |
| Gaussian | 0.9 | bias_B | +0.06537 [0e+00] | +0.06537 | +0.0654 ± 0.0012 | -1.7e-13 |
| Gaussian | 0.9 | bias_D | +0.07871 [0e+00] | +0.07871 | +0.0797 ± 0.0019 | 1.8e-13 |
| Gaussian | 0.9 | log_s | -0.62830 [0e+00] | -0.62830 | -0.6178 ± 0.0425 | 5.7e-13 |
| Gaussian | 0.9 | rho | - | -0.43603 | -0.4145 ± 0.1279 | - |
| t4 | 0 | bias_B | +0.06682 [0e+00] | +0.06682 | +0.0673 ± 0.0005 | 5.2e-09 |
| t4 | 0 | bias_D | +0.08479 [0e+00] | +0.08479 | +0.0852 ± 0.0013 | 1.1e-08 |
| t4 | 0 | log_s | -0.69577 [0e+00] | -0.69578 | -0.7030 ± 0.0678 | 6.0e-06 |
| t4 | 0 | rho | - | -0.96217 | -1.0321 ± 0.0691 | - |
| t4 | 0 | nu | - | -0.08340 | -0.0772 ± 0.0263 | - |
| t4 | 0.5 | bias_B | +0.06341 [0e+00] | +0.06341 | +0.0635 ± 0.0006 | -1.6e-10 |
| t4 | 0.5 | bias_D | +0.08553 [0e+00] | +0.08553 | +0.0826 ± 0.0023 | -2.3e-09 |
| t4 | 0.5 | log_s | -0.86959 [0e+00] | -0.86960 | -0.7034 ± 0.1170 | 3.2e-06 |
| t4 | 0.5 | rho | - | -0.49780 | -0.5505 ± 0.2267 | - |
| t4 | 0.5 | nu | - | -0.11490 | -0.1434 ± 0.0395 | - |
| t4 | 0.9 | bias_B | +0.06217 [0e+00] | +0.06217 | +0.0619 ± 0.0010 | 3.9e-09 |
| t4 | 0.9 | bias_D | +0.08371 [0e+00] | +0.08371 | +0.0845 ± 0.0016 | 4.7e-09 |
| t4 | 0.9 | log_s | -0.84447 [0e+00] | -0.84448 | -0.9727 ± 0.0608 | 4.1e-06 |
| t4 | 0.9 | rho | - | -0.29811 | -0.4489 ± 0.1670 | - |
| t4 | 0.9 | nu | - | -0.13676 | -0.1194 ± 0.0192 | - |
| t4 elliptical | 0 | bias_B | +0.06598 [0e+00] | +0.06598 | +0.0662 ± 0.0005 | 3.6e-09 |
| t4 elliptical | 0 | bias_D | +0.08077 [0e+00] | +0.08077 | +0.0806 ± 0.0009 | 7.4e-10 |
| t4 elliptical | 0 | log_s | -0.57423 [0e+00] | -0.57423 | -0.5152 ± 0.0879 | 5.9e-06 |
| t4 elliptical | 0 | rho | - | -1.03321 | -0.9784 ± 0.0478 | - |
| t4 elliptical | 0 | nu | - | -0.11101 | -0.1174 ± 0.0262 | - |

### 3-D

| family | rho | param | flux | rays | lr | (flux - rays) / se |
|---|---|---|---|---|---|
| Gaussian | 0 | bias_B | +0.07313 [0e+00] | +0.07310 ± 0.00004 | +0.0719 ± 0.0005 | +0.6 |
| Gaussian | 0 | bias_C | +0.07531 [0e+00] | +0.07544 ± 0.00007 | +0.0740 ± 0.0008 | -1.8 |
| Gaussian | 0 | bias_D | +0.08131 [0e+00] | +0.08118 ± 0.00011 | +0.0809 ± 0.0009 | +1.3 |
| Gaussian | 0 | log_s | -0.40651 [0e+00] | -0.40201 ± 0.00304 | -0.4671 ± 0.0514 | -1.5 |
| Gaussian | 0 | rho | - | -1.61638 ± 0.00393 | -1.6273 ± 0.0400 | - |
| Gaussian | 0.5 | bias_B | +0.06157 [0e+00] | +0.06157 ± 0.00008 | +0.0617 ± 0.0007 | +0.0 |
| Gaussian | 0.5 | bias_C | +0.06436 [0e+00] | +0.06445 ± 0.00011 | +0.0641 ± 0.0011 | -0.9 |
| Gaussian | 0.5 | bias_D | +0.07201 [0e+00] | +0.07202 ± 0.00011 | +0.0714 ± 0.0011 | -0.0 |
| Gaussian | 0.5 | log_s | -0.58076 [0e+00] | -0.58115 ± 0.00438 | -0.5664 ± 0.0525 | +0.1 |
| Gaussian | 0.5 | rho | - | -0.55758 ± 0.00552 | -0.6155 ± 0.0439 | - |
| Gaussian | 0.9 | bias_B | +0.05694 [0e+00] | +0.05702 ± 0.00015 | +0.0550 ± 0.0015 | -0.6 |
| Gaussian | 0.9 | bias_C | +0.05912 [0e+00] | +0.05886 ± 0.00012 | +0.0595 ± 0.0024 | +2.3 |
| Gaussian | 0.9 | bias_D | +0.06513 [0e+00] | +0.06528 ± 0.00023 | +0.0667 ± 0.0023 | -0.6 |
| Gaussian | 0.9 | log_s | -0.63576 [0e+00] | -0.63429 ± 0.00223 | -0.5976 ± 0.0563 | -0.7 |
| Gaussian | 0.9 | rho | - | -0.35463 ± 0.01819 | -0.3775 ± 0.2011 | - |
| t4 | 0 | bias_B | +0.06920 [0e+00] | +0.06923 ± 0.00006 | +0.0701 ± 0.0006 | -0.5 |
| t4 | 0 | bias_C | +0.07330 [0e+00] | +0.07338 ± 0.00013 | +0.0732 ± 0.0011 | -0.6 |
| t4 | 0 | bias_D | +0.08457 [0e+00] | +0.08455 ± 0.00010 | +0.0849 ± 0.0010 | +0.2 |
| t4 | 0 | log_s | -0.61151 [0e+00] | -0.61729 ± 0.00501 | -0.6596 ± 0.0501 | +1.2 |
| t4 | 0 | rho | - | -1.43910 ± 0.00604 | -1.4765 ± 0.0607 | - |
| t4 | 0 | nu | - | -0.06702 ± 0.00267 | -0.0676 ± 0.0256 | - |
| t4 | 0.5 | bias_B | +0.06356 [0e+00] | +0.06353 ± 0.00007 | +0.0628 ± 0.0008 | +0.5 |
| t4 | 0.5 | bias_C | +0.06768 [0e+00] | +0.06775 ± 0.00016 | +0.0678 ± 0.0011 | -0.5 |
| t4 | 0.5 | bias_D | +0.07898 [0e+00] | +0.07886 ± 0.00018 | +0.0788 ± 0.0015 | +0.7 |
| t4 | 0.5 | log_s | -0.61811 [0e+00] | -0.61480 ± 0.00260 | -0.7175 ± 0.0759 | -1.3 |
| t4 | 0.5 | rho | - | -0.42164 ± 0.01101 | -0.6965 ± 0.2251 | - |
| t4 | 0.5 | nu | - | -0.11365 ± 0.00150 | -0.1185 ± 0.0478 | - |
| t4 | 0.9 | bias_B | +0.06160 [0e+00] | +0.06147 ± 0.00020 | +0.0652 ± 0.0014 | +0.7 |
| t4 | 0.9 | bias_C | +0.06512 [0e+00] | +0.06507 ± 0.00028 | +0.0624 ± 0.0023 | +0.2 |
| t4 | 0.9 | bias_D | +0.07481 [0e+00] | +0.07517 ± 0.00023 | +0.0722 ± 0.0023 | -1.6 |
| t4 | 0.9 | log_s | -0.36260 [0e+00] | -0.35958 ± 0.00200 | -0.2823 ± 0.1861 | -1.5 |
| t4 | 0.9 | rho | - | -0.04892 ± 0.02903 | +0.1889 ± 0.4557 | - |
| t4 | 0.9 | nu | - | -0.17687 ± 0.00058 | -0.1895 ± 0.0418 | - |
| t4 elliptical | 0 | bias_B | +0.06727 [0e+00] | +0.06726 ± 0.00003 | +0.0672 ± 0.0005 | +0.3 |
| t4 elliptical | 0 | bias_C | +0.07107 [0e+00] | +0.07108 ± 0.00003 | +0.0710 ± 0.0008 | -0.2 |
| t4 elliptical | 0 | bias_D | +0.08153 [0e+00] | +0.08159 ± 0.00007 | +0.0824 ± 0.0009 | -0.8 |
| t4 elliptical | 0 | log_s | -0.53595 [0e+00] | -0.53660 ± 0.00149 | -0.3994 ± 0.1360 | +0.4 |
| t4 elliptical | 0 | rho | - | -1.50127 ± 0.00261 | -1.4928 ± 0.1431 | - |
| t4 elliptical | 0 | nu | - | -0.12264 ± 0.00017 | -0.2170 ± 0.0632 | - |

## Equal budgets

The flux method uses one OPF solve per region found. 'lr se at that budget' scales the likelihood-ratio se from 2^16 solves to that many; 'solves for 1%' is the number of OPF solves the likelihood ratio needs for a standard error of 1% of the reference value.

| model | family | rho | param | flux solves | lr se at that budget | solves for 1% |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | bias_B | 67 | 0.017 | 33,016 |
| 2-D | Gaussian | 0 | log_s | 67 | 1.386 | 6,288,602 |
| 2-D | Gaussian | 0.5 | bias_B | 67 | 0.019 | 51,109 |
| 2-D | Gaussian | 0.5 | log_s | 67 | 1.342 | 2,648,425 |
| 2-D | Gaussian | 0.9 | bias_B | 67 | 0.036 | 204,230 |
| 2-D | Gaussian | 0.9 | log_s | 67 | 1.328 | 2,995,057 |
| 2-D | t4 | 0 | bias_B | 67 | 0.016 | 39,581 |
| 2-D | t4 | 0 | log_s | 67 | 2.122 | 6,229,353 |
| 2-D | t4 | 0.5 | bias_B | 67 | 0.019 | 60,058 |
| 2-D | t4 | 0.5 | log_s | 67 | 3.658 | 11,855,502 |
| 2-D | t4 | 0.9 | bias_B | 67 | 0.032 | 172,450 |
| 2-D | t4 | 0.9 | log_s | 67 | 1.900 | 3,392,047 |
| 2-D | t4 elliptical | 0 | bias_B | 67 | 0.016 | 40,670 |
| 2-D | t4 elliptical | 0 | log_s | 67 | 2.748 | 15,345,391 |
| 3-D | Gaussian | 0 | bias_B | 218 | 0.009 | 35,156 |
| 3-D | Gaussian | 0 | log_s | 218 | 0.891 | 10,708,330 |
| 3-D | Gaussian | 0.5 | bias_B | 218 | 0.012 | 76,327 |
| 3-D | Gaussian | 0.5 | log_s | 218 | 0.911 | 5,353,949 |
| 3-D | Gaussian | 0.9 | bias_B | 218 | 0.025 | 429,287 |
| 3-D | Gaussian | 0.9 | log_s | 218 | 0.976 | 5,161,556 |
| 3-D | t4 | 0 | bias_B | 218 | 0.010 | 41,418 |
| 3-D | t4 | 0 | log_s | 218 | 0.868 | 4,312,792 |
| 3-D | t4 | 0.5 | bias_B | 218 | 0.013 | 96,420 |
| 3-D | t4 | 0.5 | log_s | 218 | 1.315 | 9,978,951 |
| 3-D | t4 | 0.9 | bias_B | 218 | 0.025 | 355,271 |
| 3-D | t4 | 0.9 | log_s | 218 | 3.226 | 175,511,026 |
| 3-D | t4 elliptical | 0 | bias_B | 218 | 0.010 | 43,688 |
| 3-D | t4 elliptical | 0 | log_s | 218 | 2.358 | 42,092,887 |

## Which boundaries carry the sensitivity

Each boundary's term is (price jump) x (flux). Layer = how many regions out from the forecast region (its own facets are layer 1). Boundaries whose terms are all below 1% of the largest are omitted.

### 2-D, Gaussian, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_D | log_s |
|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0120 | +0.0220 | -0.3405 |
| 1 | line A-B at +limit | 23.68 → 28.18 | +0.0289 | +0.0000 | +1.0282 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0274 | +0.0668 | -1.5510 |
| 2 | line A-B at +limit | 21.74 → 28.43 | +0.0007 | +0.0003 | +0.0143 |
| 3 | line A-B at +limit | 15.00 → 33.51 | +0.0045 | +0.0013 | +0.1175 |
| 3 | Brighton at max | 28.43 → 33.51 | +0.0019 | -0.0051 | +0.2648 |

Cumulative over layers: ≤ 1: bias_B +0.0409, bias_D +0.0220, log_s +0.6877; ≤ 2: bias_B +0.0691, bias_D +0.0888, log_s -0.8336; ≤ 3: bias_B +0.0755, bias_D +0.0850, log_s -0.4525; ≤ 4: bias_B +0.0755, bias_D +0.0850, log_s -0.4525

### 2-D, t4, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_D | log_s |
|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0133 | +0.0244 | -0.3773 |
| 1 | line A-B at +limit | 23.68 → 28.18 | +0.0234 | +0.0000 | +0.8341 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0256 | +0.0625 | -1.4518 |
| 2 | line A-B at +limit | 21.74 → 28.43 | +0.0003 | +0.0001 | +0.0069 |
| 3 | line A-B at +limit | 15.00 → 33.51 | +0.0026 | +0.0008 | +0.0684 |
| 3 | Brighton at max | 28.43 → 33.51 | +0.0011 | -0.0030 | +0.1576 |
| 3 | Alta at 0 | 14.00 → 10.00 | +0.0001 | +0.0001 | -0.0149 |
| 6 | shedding starts at B | 194.83 → 1000.00 | +0.0001 | +0.0000 | +0.0522 |

Cumulative over layers: ≤ 1: bias_B +0.0368, bias_D +0.0244, log_s +0.4580; ≤ 2: bias_B +0.0628, bias_D +0.0869, log_s -0.9729; ≤ 3: bias_B +0.0667, bias_D +0.0848, log_s -0.7648; ≤ 4: bias_B +0.0667, bias_D +0.0848, log_s -0.7649

### 2-D, Gaussian, rho 0.9

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_D | log_s |
|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0097 | +0.0177 | -0.2738 |
| 1 | line A-B at +limit | 23.68 → 28.18 | +0.0306 | +0.0000 | +1.0892 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0249 | +0.0608 | -1.4119 |
| 3 | Park City at 0 | 15.00 → 14.00 | +0.0001 | +0.0001 | -0.0208 |

Cumulative over layers: ≤ 1: bias_B +0.0403, bias_D +0.0177, log_s +0.8154; ≤ 2: bias_B +0.0652, bias_D +0.0785, log_s -0.5965; ≤ 3: bias_B +0.0654, bias_D +0.0787, log_s -0.6283; ≤ 4: bias_B +0.0654, bias_D +0.0787, log_s -0.6283

### 3-D, Gaussian, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_C | bias_D | log_s |
|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0111 | +0.0135 | +0.0203 | -0.3136 |
| 1 | line A-B at +limit | 23.68 → 28.18 | +0.0288 | +0.0211 | +0.0000 | +1.0242 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0266 | +0.0369 | +0.0650 | -1.5088 |
| 2 | line A-B at +limit | 21.74 → 28.43 | +0.0006 | +0.0005 | +0.0003 | +0.0127 |
| 2 | Sundance at 0 | 28.18 → 28.43 | +0.0001 | +0.0000 | -0.0003 | +0.0155 |
| 3 | line A-B at +limit | 15.00 → 33.51 | +0.0040 | +0.0033 | +0.0012 | +0.1046 |
| 3 | Brighton at max | 28.43 → 33.51 | +0.0019 | +0.0000 | -0.0051 | +0.2646 |

Cumulative over layers: ≤ 1: bias_B +0.0399, bias_C +0.0346, bias_D +0.0203, log_s +0.7106; ≤ 2: bias_B +0.0672, bias_C +0.0720, bias_D +0.0852, log_s -0.7700; ≤ 3: bias_B +0.0731, bias_C +0.0753, bias_D +0.0813, log_s -0.4065; ≤ 4: bias_B +0.0731, bias_C +0.0753, bias_D +0.0813, log_s -0.4065

### 3-D, t4, rho 0

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_C | bias_D | log_s |
|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0123 | +0.0150 | +0.0225 | -0.3483 |
| 1 | line A-B at +limit | 23.68 → 28.18 | +0.0260 | +0.0191 | +0.0000 | +0.9269 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0263 | +0.0364 | +0.0642 | -1.4911 |
| 2 | line A-B at +limit | 21.74 → 28.43 | +0.0003 | +0.0003 | +0.0001 | +0.0066 |
| 3 | line A-B at +limit | 15.00 → 33.51 | +0.0026 | +0.0021 | +0.0008 | +0.0685 |
| 3 | Brighton at max | 28.43 → 33.51 | +0.0011 | +0.0000 | -0.0031 | +0.1627 |
| 3 | Alta at 0 | 14.00 → 10.00 | +0.0001 | +0.0001 | +0.0001 | -0.0206 |
| 6 | shedding starts at B | 194.83 → 1000.00 | +0.0001 | +0.0001 | +0.0000 | +0.0517 |

Cumulative over layers: ≤ 1: bias_B +0.0384, bias_C +0.0341, bias_D +0.0225, log_s +0.5797; ≤ 2: bias_B +0.0651, bias_C +0.0708, bias_D +0.0867, log_s -0.8904; ≤ 3: bias_B +0.0690, bias_C +0.0732, bias_D +0.0845, log_s -0.6864; ≤ 4: bias_B +0.0691, bias_C +0.0732, bias_D +0.0845, log_s -0.6702

### 3-D, Gaussian, rho 0.9

| layer | boundary (from the inner region) | LMP_B from → to | bias_B | bias_C | bias_D | log_s |
|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0075 | +0.0091 | +0.0136 | -0.2109 |
| 1 | line A-B at +limit | 23.68 → 28.18 | +0.0276 | +0.0202 | +0.0000 | +0.9827 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0205 | +0.0284 | +0.0502 | -1.1643 |
| 3 | Park City at 0 | 15.00 → 14.00 | +0.0006 | +0.0006 | +0.0006 | -0.0972 |
| 3 | Alta at 0 | 14.00 → 10.00 | +0.0007 | +0.0007 | +0.0007 | -0.1460 |

Cumulative over layers: ≤ 1: bias_B +0.0351, bias_C +0.0293, bias_D +0.0136, log_s +0.7718; ≤ 2: bias_B +0.0556, bias_C +0.0578, bias_D +0.0638, log_s -0.3925; ≤ 3: bias_B +0.0569, bias_C +0.0591, bias_D +0.0651, log_s -0.6358; ≤ 4: bias_B +0.0569, bias_C +0.0591, bias_D +0.0651, log_s -0.6358

## Boundary terms in the arrow figure (2-D, rho 0)

Each row is a boundary between two regions, named by the event at it, with the LMP at B inside (inner, toward the forecast) and outside it. Entries are its contribution to dE[LMP_B]/dtheta for each model, in the units of the column header. 'all other boundaries' sums those with every term below 2% of the largest; the total includes the overlap corrections.

| layer | boundary | LMP_B inner → outer ($/MWh) | bias at B ($/MWh/MW): Gaussian | bias at B ($/MWh/MW): t4 | bias at D ($/MWh/MW): Gaussian | bias at D ($/MWh/MW): t4 | spread s ($/MWh): Gaussian | spread s ($/MWh): t4 |
|---|---|---|---|---|---|---|---|---|
| 1 | Sundance at 0 | 23.68 → 21.74 | +0.0120 | +0.0133 | +0.0220 | +0.0244 | -0.3405 | -0.3773 |
| 1 | A–B congests | 23.68 → 28.18 | +0.0289 | +0.0234 | +0.0000 | +0.0000 | +1.0282 | +0.8341 |
| 2 | Brighton at max | 21.74 → 15.00 | +0.0274 | +0.0256 | +0.0668 | +0.0625 | -1.5510 | -1.4518 |
| 2 | A–B congests | 21.74 → 28.43 | +0.0007 | +0.0003 | +0.0003 | +0.0001 | +0.0143 | +0.0069 |
| 3 | A–B congests | 15.00 → 33.51 | +0.0045 | +0.0026 | +0.0013 | +0.0008 | +0.1175 | +0.0684 |
| 3 | Brighton at max | 28.43 → 33.51 | +0.0019 | +0.0011 | -0.0051 | -0.0030 | +0.2648 | +0.1576 |
| 6 | shedding at B | 194.83 → 1000.00 | +0.0000 | +0.0001 | +0.0000 | +0.0000 | +0.0000 | +0.0522 |
| | all other boundaries | | +0.0001 | +0.0003 | -0.0003 | -0.0000 | +0.0142 | +0.0137 |
| | total | | +0.0755 | +0.0668 | +0.0850 | +0.0848 | -0.4525 | -0.6962 |

Seed 20261030.
