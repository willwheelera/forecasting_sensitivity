# PJM 5-bus: sensitivity of E[LMP_B] from the region boundaries (2-D, 3-D)

Forecast 360/220/220 MW at B/C/D; error sd 10% of bus load. Parameters: bias_X = mean error at bus X (MW); log_s = log of a common sd multiplier s (d/dlog s = d/ds at s = 1); rho = equicorrelation (sds fixed); nu = t degrees of freedom (sds fixed). Units: $/MWh per MW (bias), per unit log s, per unit rho, per unit nu.

Likelihood ratio: 917504 OPF solves this run (0: all reused from lr.parquet).

## Regions found from the forecast outward

| model | regions | OPF solves | regions by layer (0 = forecast region) | boundaries crossed | facets not crossed |
|---|---|---|---|---|---|
| 2-D | 62 | 62 | [1, 4, 8, 13, 13, 9, 7, 6, 1] | 116 | 0 |
| 3-D | 203 | 203 | [1, 5, 15, 31, 47, 36, 30, 23, 13, 2] | 532 | 0 |

2-D: 2 intersections of overlapping regions with equal LMPs (degenerate bases), added with signs: (39, 49) (-1), (39, 50) (-1).

3-D: 14 intersections of overlapping regions with equal LMPs (degenerate bases), added with signs: (99, 135) (-1), (102, 139) (-1), (102, 140) (-1), (102, 141) (-1), (105, 150) (-1), (105, 151) (-1), (135, 157) (-1), (136, 142) (-1), (137, 167) (-1), (137, 168) (-1), (137, 169) (-1), (137, 170) (-1), (36, 73) (-1), (36, 74) (-1).

Regions clipped to +-200 sd per error. A facet is crossed when the unit-variance t4 density of the projected error at its hyperplane (times max(1, distance in sd)) exceeds 1e-10.

## Expected LMP at B

2-D: exact (polar quadrature over each region; 'missing' = 1 - total probability, the mass outside the box or beyond uncrossed facets). 3-D: spherical-radial integration over the regions. Both against the mean of the 2^16 OPF solves used for the likelihood ratio.

| model | family | rho | E[LMP_B] regions | E[LMP_B] OPF samples | missing mass |
|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | 22.6237 | 22.644 ± 0.016 | 2.0e-15 |
| 2-D | Gaussian | 0.5 | 22.1826 | 22.151 ± 0.017 | -1.1e-15 |
| 2-D | Gaussian | 0.9 | 21.9771 | 21.960 ± 0.018 | 1.8e-15 |
| 2-D | t4 | 0 | 22.7208 | 22.698 ± 0.026 | 1.9e-09 |
| 2-D | t4 | 0.5 | 22.3631 | 22.401 ± 0.034 | 1.7e-09 |
| 2-D | t4 | 0.9 | 22.1995 | 22.136 ± 0.027 | 1.7e-09 |
| 2-D | t4 elliptical | 0 | 22.8722 | 22.904 ± 0.026 | 1.7e-09 |
| 3-D | Gaussian | 0 | 22.5260 ± 0.0014 | 22.517 ± 0.017 | nan |
| 3-D | Gaussian | 0.5 | 22.0379 ± 0.0013 | 22.046 ± 0.019 | nan |
| 3-D | Gaussian | 0.9 | 21.8725 ± 0.0011 | 21.896 ± 0.020 | nan |
| 3-D | t4 | 0 | 22.5929 ± 0.0021 | 22.605 ± 0.022 | nan |
| 3-D | t4 | 0.5 | 22.1732 ± 0.0012 | 22.151 ± 0.032 | nan |
| 3-D | t4 | 0.9 | 22.0510 ± 0.0017 | 22.071 ± 0.056 | nan |
| 3-D | t4 elliptical | 0 | 22.7691 ± 0.0008 | 22.798 ± 0.037 | nan |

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
| Gaussian | 0.5 | log_s | -0.67516 [0e+00] | -0.67516 | -0.6722 ± 0.0429 | 9.2e-14 |
| Gaussian | 0.5 | rho | - | -0.63134 | -0.6953 ± 0.0319 | - |
| Gaussian | 0.9 | bias_B | +0.06537 [0e+00] | +0.06537 | +0.0654 ± 0.0012 | -1.7e-13 |
| Gaussian | 0.9 | bias_D | +0.07871 [0e+00] | +0.07871 | +0.0797 ± 0.0019 | 1.8e-13 |
| Gaussian | 0.9 | log_s | -0.62830 [0e+00] | -0.62830 | -0.6178 ± 0.0425 | 5.7e-13 |
| Gaussian | 0.9 | rho | - | -0.43603 | -0.4145 ± 0.1279 | - |
| t4 | 0 | bias_B | +0.06684 [0e+00] | +0.06684 | +0.0674 ± 0.0005 | -1.0e-06 |
| t4 | 0 | bias_D | +0.08481 [0e+00] | +0.08481 | +0.0840 ± 0.0018 | -7.9e-07 |
| t4 | 0 | log_s | -0.70939 [0e+00] | -0.70945 | -0.7736 ± 0.0992 | 7.8e-05 |
| t4 | 0 | rho | - | -0.96437 | -0.9485 ± 0.1099 | - |
| t4 | 0 | nu | - | -0.07675 | -0.0530 ± 0.0362 | - |
| t4 | 0.5 | bias_B | +0.06344 [0e+00] | +0.06344 | +0.0636 ± 0.0006 | -4.9e-08 |
| t4 | 0.5 | bias_D | +0.08556 [0e+00] | +0.08556 | +0.0828 ± 0.0023 | 8.9e-08 |
| t4 | 0.5 | log_s | -0.89422 [0e+00] | -0.89422 | -0.7825 ± 0.1421 | 2.3e-07 |
| t4 | 0.5 | rho | - | -0.50813 | -0.6528 ± 0.2497 | - |
| t4 | 0.5 | nu | - | -0.10470 | -0.1196 ± 0.0464 | - |
| t4 | 0.9 | bias_B | +0.06225 [0e+00] | +0.06225 | +0.0620 ± 0.0010 | 7.4e-09 |
| t4 | 0.9 | bias_D | +0.08379 [0e+00] | +0.08379 | +0.0845 ± 0.0016 | 9.5e-09 |
| t4 | 0.9 | log_s | -0.90705 [0e+00] | -0.90705 | -1.0345 ± 0.0876 | -8.1e-10 |
| t4 | 0.9 | rho | - | -0.34165 | -0.4615 ± 0.1675 | - |
| t4 | 0.9 | nu | - | -0.11414 | -0.0840 ± 0.0410 | - |
| t4 elliptical | 0 | bias_B | +0.06601 [0e+00] | +0.06601 | +0.0662 ± 0.0005 | 7.3e-09 |
| t4 elliptical | 0 | bias_D | +0.08079 [0e+00] | +0.08079 | +0.0806 ± 0.0009 | 1.6e-09 |
| t4 elliptical | 0 | log_s | -0.59615 [0e+00] | -0.59615 | -0.5152 ± 0.0879 | 2.4e-07 |
| t4 elliptical | 0 | rho | - | -1.04389 | -0.9784 ± 0.0478 | - |
| t4 elliptical | 0 | nu | - | -0.10148 | -0.1174 ± 0.0262 | - |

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
| t4 | 0 | bias_B | +0.06922 [0e+00] | +0.06925 ± 0.00006 | +0.0701 ± 0.0006 | -0.5 |
| t4 | 0 | bias_C | +0.07332 [0e+00] | +0.07340 ± 0.00014 | +0.0732 ± 0.0011 | -0.6 |
| t4 | 0 | bias_D | +0.08458 [0e+00] | +0.08456 ± 0.00010 | +0.0849 ± 0.0010 | +0.2 |
| t4 | 0 | log_s | -0.62712 [0e+00] | -0.63371 ± 0.00505 | -0.6596 ± 0.0501 | +1.3 |
| t4 | 0 | rho | - | -1.44311 ± 0.00624 | -1.4765 ± 0.0607 | - |
| t4 | 0 | nu | - | -0.05862 ± 0.00285 | -0.0676 ± 0.0256 | - |
| t4 | 0.5 | bias_B | +0.06363 [0e+00] | +0.06359 ± 0.00007 | +0.0629 ± 0.0008 | +0.5 |
| t4 | 0.5 | bias_C | +0.06774 [0e+00] | +0.06784 ± 0.00016 | +0.0681 ± 0.0011 | -0.6 |
| t4 | 0.5 | bias_D | +0.07905 [0e+00] | +0.07889 ± 0.00019 | +0.0791 ± 0.0015 | +0.8 |
| t4 | 0.5 | log_s | -0.66930 [0e+00] | -0.66634 ± 0.00253 | -0.8030 ± 0.1156 | -1.2 |
| t4 | 0.5 | rho | - | -0.45819 ± 0.01027 | -0.8307 ± 0.2637 | - |
| t4 | 0.5 | nu | - | -0.09476 ± 0.00138 | -0.1013 ± 0.0509 | - |
| t4 | 0.9 | bias_B | +0.06187 [0e+00] | +0.06173 ± 0.00021 | +0.0653 ± 0.0014 | +0.7 |
| t4 | 0.9 | bias_C | +0.06539 [0e+00] | +0.06533 ± 0.00028 | +0.0630 ± 0.0024 | +0.2 |
| t4 | 0.9 | bias_D | +0.07507 [0e+00] | +0.07544 ± 0.00023 | +0.0720 ± 0.0023 | -1.6 |
| t4 | 0.9 | log_s | -0.57325 [0e+00] | -0.57005 ± 0.00202 | -0.4635 ± 0.2151 | -1.6 |
| t4 | 0.9 | rho | - | -0.23779 ± 0.03032 | +0.2087 ± 0.5842 | - |
| t4 | 0.9 | nu | - | -0.11663 ± 0.00070 | -0.1311 ± 0.0550 | - |
| t4 elliptical | 0 | bias_B | +0.06732 [0e+00] | +0.06731 ± 0.00003 | +0.0672 ± 0.0005 | +0.3 |
| t4 elliptical | 0 | bias_C | +0.07112 [0e+00] | +0.07113 ± 0.00003 | +0.0710 ± 0.0008 | -0.2 |
| t4 elliptical | 0 | bias_D | +0.08158 [0e+00] | +0.08163 ± 0.00007 | +0.0824 ± 0.0009 | -0.8 |
| t4 elliptical | 0 | log_s | -0.57176 [0e+00] | -0.57241 ± 0.00148 | -0.3994 ± 0.1360 | +0.4 |
| t4 elliptical | 0 | rho | - | -1.53547 ± 0.00264 | -1.4928 ± 0.1431 | - |
| t4 elliptical | 0 | nu | - | -0.10819 ± 0.00017 | -0.2170 ± 0.0632 | - |

## Equal budgets

The flux method uses one OPF solve per region found. 'lr se at that budget' scales the likelihood-ratio se from 2^16 solves to that many; 'solves for 1%' is the number of OPF solves the likelihood ratio needs for a standard error of 1% of the reference value.

| model | family | rho | param | flux solves | lr se at that budget | solves for 1% |
|---|---|---|---|---|---|---|
| 2-D | Gaussian | 0 | bias_B | 62 | 0.017 | 33,016 |
| 2-D | Gaussian | 0 | log_s | 62 | 1.441 | 6,288,602 |
| 2-D | Gaussian | 0.5 | bias_B | 62 | 0.020 | 51,109 |
| 2-D | Gaussian | 0.5 | log_s | 62 | 1.395 | 2,648,425 |
| 2-D | Gaussian | 0.9 | bias_B | 62 | 0.038 | 204,230 |
| 2-D | Gaussian | 0.9 | log_s | 62 | 1.381 | 2,995,057 |
| 2-D | t4 | 0 | bias_B | 62 | 0.017 | 40,747 |
| 2-D | t4 | 0 | log_s | 62 | 3.224 | 12,807,438 |
| 2-D | t4 | 0.5 | bias_B | 62 | 0.020 | 60,961 |
| 2-D | t4 | 0.5 | log_s | 62 | 4.618 | 16,538,787 |
| 2-D | t4 | 0.9 | bias_B | 62 | 0.033 | 172,522 |
| 2-D | t4 | 0.9 | log_s | 62 | 2.847 | 6,108,456 |
| 2-D | t4 elliptical | 0 | bias_B | 62 | 0.017 | 40,632 |
| 2-D | t4 elliptical | 0 | log_s | 62 | 2.857 | 14,237,727 |
| 3-D | Gaussian | 0 | bias_B | 203 | 0.010 | 35,156 |
| 3-D | Gaussian | 0 | log_s | 203 | 0.923 | 10,708,330 |
| 3-D | Gaussian | 0.5 | bias_B | 203 | 0.012 | 76,327 |
| 3-D | Gaussian | 0.5 | log_s | 203 | 0.944 | 5,353,949 |
| 3-D | Gaussian | 0.9 | bias_B | 203 | 0.026 | 429,287 |
| 3-D | Gaussian | 0.9 | log_s | 203 | 1.011 | 5,161,556 |
| 3-D | t4 | 0 | bias_B | 203 | 0.010 | 41,388 |
| 3-D | t4 | 0 | log_s | 203 | 0.900 | 4,092,117 |
| 3-D | t4 | 0.5 | bias_B | 203 | 0.014 | 97,496 |
| 3-D | t4 | 0.5 | log_s | 203 | 2.078 | 19,735,107 |
| 3-D | t4 | 0.9 | bias_B | 203 | 0.026 | 353,849 |
| 3-D | t4 | 0.9 | log_s | 203 | 3.865 | 93,322,140 |
| 3-D | t4 elliptical | 0 | bias_B | 203 | 0.010 | 43,625 |
| 3-D | t4 elliptical | 0 | log_s | 203 | 2.443 | 36,991,667 |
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
| 6 | shedding starts at B | 109.57 → 1000.00 | +0.0001 | +0.0000 | +0.0582 |

Cumulative over layers: ≤ 1: bias_B +0.0368, bias_D +0.0244, log_s +0.4580; ≤ 2: bias_B +0.0628, bias_D +0.0869, log_s -0.9729; ≤ 3: bias_B +0.0667, bias_D +0.0848, log_s -0.7648; ≤ 4: bias_B +0.0667, bias_D +0.0848, log_s -0.7772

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
| 6 | shedding starts at B | 109.57 → 1000.00 | +0.0001 | +0.0001 | +0.0000 | +0.0576 |

Cumulative over layers: ≤ 1: bias_B +0.0384, bias_C +0.0341, bias_D +0.0225, log_s +0.5797; ≤ 2: bias_B +0.0651, bias_C +0.0708, bias_D +0.0867, log_s -0.8904; ≤ 3: bias_B +0.0690, bias_C +0.0732, bias_D +0.0845, log_s -0.6864; ≤ 4: bias_B +0.0691, bias_C +0.0732, bias_D +0.0845, log_s -0.6815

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
| 6 | shedding at B | 109.57 → 1000.00 | +0.0000 | +0.0001 | +0.0000 | +0.0000 | +0.0000 | +0.0582 |
| | all other boundaries | | +0.0001 | +0.0003 | -0.0003 | -0.0000 | +0.0142 | -0.0076 |
| | total | | +0.0755 | +0.0668 | +0.0850 | +0.0848 | -0.4525 | -0.7116 |

Seed 20261030.
