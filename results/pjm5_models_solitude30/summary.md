# PJM 5-bus model problems (1-D, 2-D, 3-D): definition and validity checks

## Network check against Li (2007), 900 MW case

- dispatch (MW) [40.0, 170.0, 0.0, 116.08, 573.92]  [Li: 40, 170, 0, 116.08, 573.92]
- LMP ($/MWh) [15.8256, 23.6798, 26.6985, 35.0, 10.0]  [Li: 15.8256, 23.6798, 26.6985, 35.0000, 10.0000]
- line A-B flow 379.75 MW  [Li: 379.75]
- marginal units: Sundance + Brighton; binding lines: D-E

## Network data (Li 2007)

| generator | bus | cost ($/MWh) | capacity (MW) |
|---|---|---|---|
| Brighton | E | 10 | 600 |
| Alta | A | 14 | 40 |
| Park City | A | 15 | 170 |
| Solitude | C | 30 | 520 |
| Sundance | D | 35 | 200 |

Load shedding at VOLL 1000 $/MWh.

| line | reactance (p.u.) | limit (MW) |
|---|---|---|
| A-B | 0.0281 | 400 |
| A-D | 0.0304 | inf |
| A-E | 0.0064 | inf |
| B-C | 0.0108 | inf |
| C-D | 0.0297 | inf |
| D-E | 0.0297 | 240 |

## Models

Forecast load 360/220/220 MW at B/C/D. Price of interest: LMP at bus B. Error std 10% of bus load (36 MW at B). In 2-D and 3-D the errors are equicorrelated with rho in [0.0, 0.5, 0.9]. Families: Gaussian; t4 = Student-t marginals (nu = 4) joined by a Gaussian copula with correlation rho (independent t at rho = 0); t4 elliptical (rho = 0 only) = one chi^2 scale shared by all buses, so uncorrelated but dependent.

- 1-D: uncertain loads at B
- 2-D: uncertain loads at B, D
- 3-D: uncertain loads at B, C, D

1-D breakpoints in the load-B error (MW): [-200.0, -160.0, -56.66, -28.28, 35.61, 131.74, 142.69, 447.45, 483.08, 499.38, 504.56]
in standard deviations: [-5.56, -4.44, -1.57, -0.79, 0.99, 3.66, 3.96, 12.43, 13.42, 13.87, 14.02]

Region probabilities: 1-D exact; all dims also by randomised QMC (16 scrambles x 2^13 points; se from the spread of the scrambles).

## Region boundaries along the equal split

Each region ends where one of these quantities reaches a bound. Its boundary there is the plane with normal (dB, dC, dD), the quantity's gradient w.r.t. the loads at B, C, D (MW/MW). 'angle' is the angle (deg) between the normal and (1, 1, 1), the direction of total load: 0 means the boundary depends on total load only.

| total loads (MW) | LMP_B | marginal units | binding lines | quantity | (dB, dC, dD) | angle |
|---|---|---|---|---|---|---|
| 565-595 | 10.00 | Brighton | - | Brighton | (+1.00, +1.00, +1.00) | 0 |
| 565-595 | 10.00 | Brighton | - | line A-B | (+0.64, +0.51, +0.16) | 25 |
| 565-595 | 10.00 | Brighton | - | line D-E | (-0.26, -0.32, -0.48) | 15 |
| 605-635 | 14.00 | Alta | - | Alta | (+1.00, +1.00, +1.00) | 0 |
| 605-635 | 14.00 | Alta | - | line A-B | (+0.67, +0.54, +0.19) | 23 |
| 605-635 | 14.00 | Alta | - | line D-E | (-0.15, -0.21, -0.37) | 21 |
| 645-705 | 15.00 | Park City | - | Park City | (+1.00, +1.00, +1.00) | 0 |
| 645-705 | 15.00 | Park City | - | line A-B | (+0.67, +0.54, +0.19) | 23 |
| 645-705 | 15.00 | Park City | - | line D-E | (-0.15, -0.21, -0.37) | 21 |
| 715-735 | 21.74 | Park City + Brighton | D-E | Park City | (+2.35, +2.87, +4.29) | 15 |
| 715-735 | 21.74 | Park City + Brighton | D-E | Brighton | (-1.35, -1.87, -3.29) | 21 |
| 715-735 | 21.74 | Park City + Brighton | D-E | line A-B | (+0.72, +0.61, +0.31) | 18 |
| 745-955 | 23.68 | Sundance + Brighton | D-E | Sundance | (+0.55, +0.67, +1.00) | 15 |
| 745-955 | 23.68 | Sundance + Brighton | D-E | Brighton | (+0.45, +0.33, +0.00) | 36 |
| 745-955 | 23.68 | Sundance + Brighton | D-E | line A-B | (+0.55, +0.40, +0.00) | 36 |
| 965-995 | 28.18 | Solitude + Sundance + Brighton | A-B + D-E | Solitude | (+1.36, +1.00, +0.00) | 36 |
| 965-995 | 28.18 | Solitude + Sundance + Brighton | A-B + D-E | Sundance | (-0.36, +0.00, +1.00) | 70 |

## Distance from the forecast to the boundaries of its region

For each quantity that ends the region: its value, MW to each bound, the std of its change under the errors (std 10% of each bus load), and the distance in those stds. Bounds more than 10 sd away are omitted.

**900 MW, 300/300/300 (Li)**: LMP_B 23.68, marginal Sundance + Brighton, binding D-E

| quantity | value (MW) | bound | MW to bound | std of change (MW) | distance (sd) |
|---|---|---|---|---|---|
| Sundance | 116.08 | lower | 116.08 | 39.6 | 2.9 |
| Sundance | 116.08 | upper | 83.92 | 39.6 | 2.1 |
| Brighton | 573.92 | upper | 26.08 | 16.8 | 1.5 |
| line A-B | 379.75 | upper | 20.25 | 20.4 | 1.0 |

**800 MW, 267/267/267**: LMP_B 23.68, marginal Sundance + Brighton, binding D-E

| quantity | value (MW) | bound | MW to bound | std of change (MW) | distance (sd) |
|---|---|---|---|---|---|
| Sundance | 42.24 | lower | 42.24 | 35.2 | 1.2 |
| Sundance | 42.24 | upper | 157.76 | 35.2 | 4.5 |
| Brighton | 547.76 | upper | 52.24 | 15.0 | 3.5 |
| line A-B | 348.08 | upper | 51.92 | 18.1 | 2.9 |

**800 MW, 360/220/220 (chosen)**: LMP_B 23.68, marginal Sundance + Brighton, binding D-E

| quantity | value (MW) | bound | MW to bound | std of change (MW) | distance (sd) |
|---|---|---|---|---|---|
| Sundance | 15.47 | lower | 15.47 | 33.0 | 0.5 |
| Sundance | 15.47 | upper | 184.53 | 33.0 | 5.6 |
| Brighton | 574.53 | upper | 25.47 | 17.9 | 1.4 |
| line A-B | 380.48 | upper | 19.52 | 21.6 | 0.9 |


## Operating-point scan (3-D Gaussian, std 10% of each bus load)

8192 samples per point, the same standard normals at every point. Forecast: share_B of the total at B, the rest split equally over C and D.

| total (MW) | B / C / D (MW) | regions with P > 1% | largest P | LMP_B over them ($/MWh) | P(A-B congested) | sd LMP_B ($/MWh) |
|---|---|---|---|---|---|---|
| 630 | 210 / 210 / 210 | 4 | 0.40 | 10, 14, 15, 21.74 | 0.00 | 2.2 |
| 630 | 284 / 173 / 173 | 3 | 0.40 | 10, 14, 15 | 0.00 | 1.9 |
| 630 | 346 / 142 / 142 | 3 | 0.40 | 10, 14, 15 | 0.00 | 2.0 |
| 700 | 233 / 233 / 233 | 4 | 0.53 | 14, 15, 21.74, 23.68 | 0.00 | 3.8 |
| 700 | 315 / 193 / 193 | 4 | 0.85 | 14, 15, 21.74, 23.68 | 0.00 | 2.1 |
| 700 | 385 / 157 / 157 | 4 | 0.87 | 10, 14, 15, 33.51 | 0.04 | 3.8 |
| 750 | 250 / 250 / 250 | 3 | 0.56 | 15, 21.74, 23.68 | 0.00 | 3.4 |
| 750 | 338 / 206 / 206 | 4 | 0.59 | 15, 21.74, 23.68, 28.18 | 0.03 | 4.3 |
| 750 | 413 / 169 / 169 | 3 | 0.73 | 14, 15, 33.51 | 0.24 | 7.9 |
| 800 | 267 / 267 / 267 | 3 | 0.88 | 15, 21.74, 23.68 | 0.00 | 1.8 |
| 800 | 360 / 220 / 220 | 5 | 0.50 | 15, 21.74, 23.68, 28.18, 33.51 | 0.18 | 4.4 |
| 800 | 440 / 180 / 180 | 6 | 0.52 | 15, 21.74, 23.68, 28.18, 28.43, 33.51 | 0.59 | 8.7 |
| 900 | 300 / 300 / 300 | 2 | 0.83 | 23.68, 28.18 | 0.16 | 1.6 |
| 900 | 405 / 248 / 248 | 3 | 0.73 | 23.68, 28.18, 33.51 | 0.75 | 2.3 |
| 900 | 495 / 202 / 202 | 5 | 0.70 | 15, 23.68, 28.18, 28.43, 33.51 | 0.95 | 3.7 |

## Regions reached (LMP at B; probability under each error model)

### 1-D, Gaussian, rho 0, exact: 12 regions, 4 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.6226 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1612 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1584 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0577 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0001 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0000 |
| 86.54 | 14.00/86.54/72.79/35.00/17.72 | Alta + Sundance | A-B | 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 |
| 109.57 | 4.61/109.57/89.69/35.00/10.00 | Sundance + Brighton | A-B | 0.0000 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 |

### 1-D, Gaussian, rho 0, qmc: 6 regions, 4 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.6226 ± 0.0000 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1612 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1583 ± 0.0000 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0577 ± 0.0000 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0001 ± 0.0000 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0000 ± 0.0000 |

### 1-D, t4, rho 0, exact: 12 regions, 5 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.7183 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1195 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1139 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0434 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0025 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0009 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0008 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0007 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 |
| 86.54 | 14.00/86.54/72.79/35.00/17.72 | Alta + Sundance | A-B | 0.0000 |
| 109.57 | 4.61/109.57/89.69/35.00/10.00 | Sundance + Brighton | A-B | 0.0000 |

### 1-D, t4, rho 0, qmc: 11 regions, 5 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.7183 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1195 ± 0.0000 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1138 ± 0.0000 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0434 ± 0.0000 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0025 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0009 ± 0.0000 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0009 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0007 ± 0.0000 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |

### 2-D, Gaussian, rho 0, qmc: 8 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.5426 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1877 ± 0.0001 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1438 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1093 ± 0.0002 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0119 ± 0.0001 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0046 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0001 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0000 ± 0.0000 |

### 2-D, t4, rho 0, qmc: 14 regions, 7 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.6189 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1505 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1121 ± 0.0001 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1045 ± 0.0001 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0089 ± 0.0001 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0028 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0012 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0010 ± 0.0000 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0001 ± 0.0000 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 ± 0.0000 |
| 86.54 | 14.00/86.54/72.79/35.00/17.72 | Alta + Sundance | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |

### 2-D, Gaussian, rho 0.5, qmc: 8 regions, 4 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.5047 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.2334 ± 0.0001 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1598 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0999 ± 0.0002 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0008 ± 0.0000 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0007 ± 0.0000 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0007 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0000 ± 0.0000 |

### 2-D, t4, rho 0.5, qmc: 14 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.5861 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1848 ± 0.0001 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1156 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1070 ± 0.0002 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0029 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0021 ± 0.0000 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0010 ± 0.0000 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0004 ± 0.0000 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0001 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| 1000.00 | 14.00/1000.00/813.19/299.46/64.61 | Alta + shed | A-B | 0.0000 ± 0.0000 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 ± 0.0000 |

### 2-D, Gaussian, rho 0.9, qmc: 6 regions, 5 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.4870 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.2564 ± 0.0001 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1613 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0929 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0022 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0002 ± 0.0000 |

### 2-D, t4, rho 0.9, qmc: 12 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.5717 ± 0.0002 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1998 ± 0.0001 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1171 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1034 ± 0.0002 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0043 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0036 ± 0.0000 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0000 ± 0.0000 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0000 ± 0.0000 |
| 1000.00 | 182.17/1000.00/1000.00/1000.00/10.00 | Brighton + shed | A-B + D-E | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0000 ± 0.0000 |

### 2-D, t4 elliptical, rho 0, qmc: 13 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.6372 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1349 ± 0.0003 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1087 ± 0.0003 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1002 ± 0.0002 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0130 ± 0.0001 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0029 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0017 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0013 ± 0.0001 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0001 ± 0.0000 |
| 34.99 | 8.65/34.99/30.00/16.27/10.00 | Solitude + Brighton | A-B | 0.0000 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0000 ± 0.0000 |
| 1000.00 | 182.17/1000.00/1000.00/1000.00/10.00 | Brighton + shed | A-B + D-E | 0.0000 ± 0.0000 |

### 3-D, Gaussian, rho 0, qmc: 8 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.5012 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.2112 ± 0.0003 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1659 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1049 ± 0.0005 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0118 ± 0.0001 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0046 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0003 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0000 ± 0.0000 |

### 3-D, t4, rho 0, qmc: 12 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.5645 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1781 ± 0.0004 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1310 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1110 ± 0.0004 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0094 ± 0.0001 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0028 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0018 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0012 ± 0.0000 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0001 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 ± 0.0000 |

### 3-D, Gaussian, rho 0.5, qmc: 8 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.4111 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.2757 ± 0.0003 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.2192 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0852 ± 0.0004 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0063 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0012 ± 0.0001 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0007 ± 0.0000 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0007 ± 0.0000 |

### 3-D, t4, rho 0.5, qmc: 15 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.4848 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.2312 ± 0.0002 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1733 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0968 ± 0.0004 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0069 ± 0.0002 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0054 ± 0.0001 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0009 ± 0.0001 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0005 ± 0.0001 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0002 ± 0.0000 |
| 1000.00 | 14.00/1000.00/813.19/299.46/64.61 | Alta + shed | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0000 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| 86.54 | 14.00/86.54/72.79/35.00/17.72 | Alta + Sundance | A-B | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |

### 3-D, Gaussian, rho 0.9, qmc: 6 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.3692 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.2934 ± 0.0003 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.2426 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0755 ± 0.0004 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0143 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0049 ± 0.0001 |

### 3-D, t4, rho 0.9, qmc: 11 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.4532 ± 0.0002 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.2451 ± 0.0002 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1910 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0892 ± 0.0002 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0109 ± 0.0002 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0104 ± 0.0001 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0001 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0000 ± 0.0000 |
| 1000.00 | 182.17/1000.00/1000.00/1000.00/10.00 | Brighton + shed | A-B + D-E | 0.0000 ± 0.0000 |

### 3-D, t4 elliptical, rho 0, qmc: 18 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.5962 ± 0.0004 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1545 ± 0.0003 |
| 28.18 | 15.24/28.18/30.00/35.00/10.00 | Solitude + Sundance + Brighton | A-B + D-E | 0.1186 ± 0.0003 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1103 ± 0.0005 |
| 33.51 | 15.00/33.51/30.00/20.36/15.95 | Park City + Solitude | A-B | 0.0129 ± 0.0002 |
| 28.43 | 15.00/28.43/30.00/34.32/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0028 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0026 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0020 ± 0.0001 |
| 26.38 | 16.98/26.38/30.00/39.94/10.00 | Solitude + Brighton | D-E | 0.0001 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 ± 0.0000 |
| 86.54 | 14.00/86.54/72.79/35.00/17.72 | Alta + Sundance | A-B | 0.0000 ± 0.0000 |
| 109.57 | 4.61/109.57/89.69/35.00/10.00 | Sundance + Brighton | A-B | 0.0000 ± 0.0000 |
| 34.99 | 8.65/34.99/30.00/16.27/10.00 | Solitude + Brighton | A-B | 0.0000 ± 0.0000 |
| 33.74 | 14.00/33.74/30.00/19.71/15.01 | Alta + Solitude | A-B | 0.0000 ± 0.0000 |
| 19.39 | 14.00/19.39/21.47/27.17/10.00 | Alta + Brighton | D-E | 0.0000 ± 0.0000 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0000 ± 0.0000 |

## Expected LMP at B, price range reached, negative loads

'corr' is the sample correlation of the errors (mean over bus pairs); for the t it is slightly below the copula's rho.

| model | family | rho | corr | E[LMP_B] ($/MWh) | largest P | LMP_B with P > 1% | LMP_B range over regions with P > 0.001 | P(any load < 0) |
|---|---|---|---|---|---|---|---|---|
| 1-D | Gaussian | 0 | - | 23.598 ± 0.000 | 0.62 | 15, 21.74, 23.68, 28.18 | 15.00-28.18 | 0.0e+00 |
| 1-D | t4 | 0 | - | 23.602 ± 0.007 | 0.72 | 15, 21.74, 23.68, 28.18 | 15.00-33.51 | 9.2e-05 |
| 2-D | Gaussian | 0 | -0.00 | 22.623 ± 0.001 | 0.54 | 15, 21.74, 23.68, 28.18, 33.51 | 15.00-33.51 | 0.0e+00 |
| 2-D | t4 | 0 | 0.00 | 22.729 ± 0.019 | 0.62 | 15, 21.74, 23.68, 28.18 | 14.00-33.51 | 1.4e-04 |
| 2-D | Gaussian | 0.5 | 0.50 | 22.182 ± 0.001 | 0.50 | 15, 21.74, 23.68, 28.18 | 15.00-28.18 | 0.0e+00 |
| 2-D | t4 | 0.5 | 0.48 | 22.375 ± 0.013 | 0.59 | 15, 21.74, 23.68, 28.18 | 10.00-28.18 | 1.4e-04 |
| 2-D | Gaussian | 0.9 | 0.90 | 21.976 ± 0.001 | 0.49 | 15, 21.74, 23.68, 28.18 | 14.00-28.18 | 0.0e+00 |
| 2-D | t4 | 0.9 | 0.89 | 22.204 ± 0.016 | 0.57 | 15, 21.74, 23.68, 28.18 | 10.00-28.18 | 9.2e-05 |
| 2-D | t4 elliptical | 0 | 0.00 | 22.873 ± 0.010 | 0.64 | 15, 21.74, 23.68, 28.18, 33.51 | 10.00-33.51 | 1.4e-04 |
| 3-D | Gaussian | 0 | -0.00 | 22.524 ± 0.002 | 0.50 | 15, 21.74, 23.68, 28.18, 33.51 | 15.00-33.51 | 0.0e+00 |
| 3-D | t4 | 0 | 0.00 | 22.573 ± 0.014 | 0.56 | 15, 21.74, 23.68, 28.18 | 10.00-33.51 | 1.7e-04 |
| 3-D | Gaussian | 0.5 | 0.50 | 22.041 ± 0.002 | 0.41 | 15, 21.74, 23.68, 28.18 | 10.00-28.18 | 0.0e+00 |
| 3-D | t4 | 0.5 | 0.47 | 22.165 ± 0.022 | 0.48 | 15, 21.74, 23.68, 28.18 | 10.00-28.18 | 1.8e-04 |
| 3-D | Gaussian | 0.9 | 0.90 | 21.873 ± 0.002 | 0.37 | 14, 15, 21.74, 23.68, 28.18 | 10.00-28.18 | 0.0e+00 |
| 3-D | t4 | 0.9 | 0.89 | 22.043 ± 0.024 | 0.45 | 10, 14, 15, 21.74, 23.68, 28.18 | 10.00-28.18 | 1.3e-04 |
| 3-D | t4 elliptical | 0 | -0.00 | 22.750 ± 0.015 | 0.60 | 15, 21.74, 23.68, 28.18, 33.51 | 10.00-33.51 | 1.4e-04 |

1-D exact E[LMP_B], Gaussian: 23.598

1-D exact E[LMP_B], t4: 23.613

Seed 20261029. Regions are identified by their LMP vector rounded to 0.001 $/MWh.
