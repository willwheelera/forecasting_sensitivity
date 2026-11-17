# PJM 5-bus model problems (1-D, 2-D, 3-D): definition and validity checks

## Network check against Li (2007), 900 MW case

- dispatch (MW) [40.0, 170.0, 0.0, 116.08, 573.92]  [Li: 40, 170, 0, 116.08, 573.92]
- LMP ($/MWh) [15.8256, 23.6798, 26.6985, 35.0, 10.0]  [Li: 15.8256, 23.6798, 26.6985, 35.0000, 10.0000]
- line A-B flow 379.75 MW  [Li: 379.75]
- marginal units: Sundance + Brighton; binding lines: D-E

## Network data (Li 2007, with the offers of the base case)

| generator | bus | cost ($/MWh) | capacity (MW) |
|---|---|---|---|
| Brighton | E | 10 | 600 |
| Alta | A | 14 | 40 |
| Park City | A | 15 | 170 |
| Sundance | D | 35 | 200 |
| Solitude | C | 100 | 520 |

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

Forecast load 320/220/260 MW at B/C/D. Price of interest: LMP at bus B. Error std 10% of bus load (32 MW at B). In 2-D and 3-D the errors are equicorrelated with rho in [0.0, 0.5, 0.9]. Families: Gaussian; t4 = Student-t marginals (nu = 4) joined by a Gaussian copula with correlation rho (independent t at rho = 0); t4 elliptical (rho = 0 only) = one chi^2 scale shared by all buses, so uncorrelated but dependent.

- 1-D: uncertain loads at B
- 2-D: uncertain loads at B, D
- 3-D: uncertain loads at B, C, D

1-D breakpoints in the load-B error (MW): [-200.0, -160.0, -114.32, -61.38, 75.61, 77.09, 112.29, 421.55, 533.77]
in standard deviations: [-6.25, -5.0, -3.57, -1.92, 2.36, 2.41, 3.51, 13.17, 16.68]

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
| 965-965 | 30.00 | Park City + Sundance + Brighton | A-B + D-E | Park City | (-7.66, -5.62, +0.00) | 36 |
| 965-965 | 30.00 | Park City + Sundance + Brighton | A-B + D-E | Sundance | (+2.33, +1.98, +1.00) | 18 |
| 965-965 | 30.00 | Park City + Sundance + Brighton | A-B + D-E | Brighton | (+6.33, +4.64, +0.00) | 36 |
| 975-975 | 84.08 | Park City + Sundance | A-B | Park City | (-2.45, -1.80, +0.00) | 36 |
| 975-975 | 84.08 | Park City + Sundance | A-B | Sundance | (+3.45, +2.80, +1.00) | 23 |
| 975-975 | 84.08 | Park City + Sundance | A-B | line D-E | (+1.12, +0.82, +0.00) | 36 |
| 985-995 | 119.87 | Park City + Solitude | A-B | Park City | (-0.23, +0.00, +0.64) | 70 |
| 985-995 | 119.87 | Park City + Solitude | A-B | Solitude | (+1.23, +1.00, +0.36) | 23 |
| 985-995 | 119.87 | Park City + Solitude | A-B | line D-E | (+0.11, +0.00, -0.29) | 70 |

## Distance from the forecast to the boundaries of its region

For each quantity that ends the region: its value, MW to each bound, the std of its change under the errors (std 10% of each bus load), and the distance in those stds. Bounds more than 10 sd away are omitted.

**800 MW, 360/220/220**: LMP_B 23.68, marginal Sundance + Brighton, binding D-E

| quantity | value (MW) | bound | MW to bound | std of change (MW) | distance (sd) |
|---|---|---|---|---|---|
| Sundance | 15.47 | lower | 15.47 | 33.0 | 0.5 |
| Sundance | 15.47 | upper | 184.53 | 33.0 | 5.6 |
| Brighton | 574.53 | upper | 25.47 | 17.9 | 1.4 |
| line A-B | 380.48 | upper | 19.52 | 21.6 | 0.9 |

**800 MW, 340/220/240**: LMP_B 23.68, marginal Sundance + Brighton, binding D-E

| quantity | value (MW) | bound | MW to bound | std of change (MW) | distance (sd) |
|---|---|---|---|---|---|
| Sundance | 24.53 | lower | 24.53 | 33.7 | 0.7 |
| Sundance | 24.53 | upper | 175.47 | 33.7 | 5.2 |
| Brighton | 565.47 | upper | 34.53 | 17.0 | 2.0 |
| line A-B | 369.52 | upper | 30.48 | 20.6 | 1.5 |

**800 MW, 320/220/260 (chosen)**: LMP_B 23.68, marginal Sundance + Brighton, binding D-E

| quantity | value (MW) | bound | MW to bound | std of change (MW) | distance (sd) |
|---|---|---|---|---|---|
| Sundance | 33.58 | lower | 33.58 | 34.6 | 1.0 |
| Sundance | 33.58 | upper | 166.42 | 34.6 | 4.8 |
| Brighton | 556.42 | upper | 43.58 | 16.2 | 2.7 |
| line A-B | 358.56 | upper | 41.44 | 19.6 | 2.1 |


## Operating-point scan (3-D Gaussian, std 10% of each bus load)

8192 samples per point, the same standard normals at every point. Forecast: share_B of the total at B, the rest split equally over C and D.

| total (MW) | B / C / D (MW) | regions with P > 1% | largest P | LMP_B over them ($/MWh) | P(A-B congested) | sd LMP_B ($/MWh) |
|---|---|---|---|---|---|---|
| 630 | 210 / 210 / 210 | 4 | 0.40 | 10, 14, 15, 21.74 | 0.00 | 2.2 |
| 630 | 284 / 173 / 173 | 3 | 0.40 | 10, 14, 15 | 0.00 | 1.9 |
| 630 | 346 / 142 / 142 | 3 | 0.40 | 10, 14, 15 | 0.00 | 2.6 |
| 700 | 233 / 233 / 233 | 4 | 0.53 | 14, 15, 21.74, 23.68 | 0.00 | 3.8 |
| 700 | 315 / 193 / 193 | 4 | 0.85 | 14, 15, 21.74, 23.68 | 0.00 | 3.1 |
| 700 | 385 / 157 / 157 | 4 | 0.87 | 10, 14, 15, 84.08 | 0.04 | 14.0 |
| 750 | 250 / 250 / 250 | 3 | 0.56 | 15, 21.74, 23.68 | 0.00 | 3.5 |
| 750 | 338 / 206 / 206 | 4 | 0.59 | 15, 21.74, 23.68, 84.08 | 0.03 | 12.0 |
| 750 | 413 / 169 / 169 | 5 | 0.73 | 14, 15, 84.08, 119.87, 120.1 | 0.24 | 31.4 |
| 800 | 267 / 267 / 267 | 3 | 0.88 | 15, 21.74, 23.68 | 0.00 | 3.9 |
| 800 | 360 / 220 / 220 | 5 | 0.50 | 15, 21.74, 23.68, 84.08, 119.87 | 0.18 | 25.8 |
| 800 | 440 / 180 / 180 | 6 | 0.43 | 15, 21.74, 23.68, 84.08, 119.87, 120.1 | 0.59 | 40.1 |
| 900 | 300 / 300 / 300 | 3 | 0.83 | 23.68, 84.08, 119.87 | 0.16 | 29.1 |
| 900 | 405 / 248 / 248 | 3 | 0.43 | 23.68, 84.08, 119.87 | 0.75 | 38.7 |
| 900 | 495 / 202 / 202 | 5 | 0.62 | 15, 23.68, 84.08, 119.87, 120.1 | 0.95 | 25.2 |

## Regions reached (LMP at B; probability under each error model)

### 1-D, Gaussian, rho 0, exact: 10 regions, 4 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.9634 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0274 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0078 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0011 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0002 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0002 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0000 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0000 |
| 1000.00 | 14.00/1000.00/813.19/299.46/64.61 | Alta + shed | A-B | 0.0000 |

### 1-D, Gaussian, rho 0, qmc: 6 regions, 4 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.9634 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0274 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0078 ± 0.0000 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0011 ± 0.0000 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0002 ± 0.0000 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0002 ± 0.0000 |

### 1-D, t4, rho 0, exact: 10 regions, 5 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.9589 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0231 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0097 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0038 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0026 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0008 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0006 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0005 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0000 |
| 1000.00 | 14.00/1000.00/813.19/299.46/64.61 | Alta + shed | A-B | 0.0000 |

### 1-D, t4, rho 0, qmc: 10 regions, 5 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.9589 ± 0.0000 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0231 ± 0.0000 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0097 ± 0.0000 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0038 ± 0.0000 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0025 ± 0.0000 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0008 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0006 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0005 ± 0.0000 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0000 ± 0.0000 |
| 1000.00 | 14.00/1000.00/813.19/299.46/64.61 | Alta + shed | A-B | 0.0000 ± 0.0000 |

### 2-D, Gaussian, rho 0, qmc: 7 regions, 5 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8488 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0883 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0537 ± 0.0001 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0077 ± 0.0000 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0011 ± 0.0000 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0003 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0001 ± 0.0000 |

### 2-D, t4, rho 0, qmc: 14 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8733 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0677 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0423 ± 0.0001 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0096 ± 0.0000 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0038 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0011 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0008 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0008 ± 0.0000 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0005 ± 0.0000 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |
| 1000.00 | 14.00/1000.00/813.19/299.46/64.61 | Alta + shed | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 1000.00 | -43.56/1000.00/802.28/258.56/10.00 | Brighton + shed | A-B | 0.0000 ± 0.0000 |

### 2-D, Gaussian, rho 0.5, qmc: 8 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8031 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1006 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0864 ± 0.0001 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0070 ± 0.0000 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0011 ± 0.0000 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0010 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0007 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0001 ± 0.0000 |

### 2-D, t4, rho 0.5, qmc: 14 regions, 7 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8389 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0804 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0612 ± 0.0001 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0079 ± 0.0000 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0054 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0027 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0020 ± 0.0000 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0008 ± 0.0000 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0007 ± 0.0000 |
| 111.01 | 15.00/111.01/100.00/69.73/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0000 ± 0.0000 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |

### 2-D, Gaussian, rho 0.9, qmc: 8 regions, 7 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.7766 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1080 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1040 ± 0.0002 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0061 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0022 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0019 ± 0.0000 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0011 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0002 ± 0.0000 |

### 2-D, t4, rho 0.9, qmc: 13 regions, 7 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8208 ± 0.0001 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0850 ± 0.0001 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0719 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0068 ± 0.0001 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0061 ± 0.0000 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0043 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0036 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0008 ± 0.0000 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0006 ± 0.0000 |
| 111.01 | 15.00/111.01/100.00/69.73/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0001 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 1000.00 | 182.17/1000.00/1000.00/1000.00/10.00 | Brighton + shed | A-B + D-E | 0.0000 ± 0.0000 |

### 2-D, t4 elliptical, rho 0, qmc: 16 regions, 7 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8838 ± 0.0002 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0594 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0397 ± 0.0002 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0092 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0038 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0016 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0011 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0008 ± 0.0001 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0004 ± 0.0000 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0001 ± 0.0000 |
| 122.46 | 3.92/122.46/100.00/38.23/10.00 | Solitude + Brighton | A-B | 0.0001 ± 0.0000 |
| 86.54 | 14.00/86.54/72.79/35.00/17.72 | Alta + Sundance | A-B | 0.0000 ± 0.0000 |
| 111.01 | 15.00/111.01/100.00/69.73/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0000 ± 0.0000 |
| 1000.00 | 182.17/1000.00/1000.00/1000.00/10.00 | Brighton + shed | A-B + D-E | 0.0000 ± 0.0000 |
| 19.39 | 14.00/19.39/21.47/27.17/10.00 | Alta + Brighton | D-E | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |

### 3-D, Gaussian, rho 0, qmc: 8 regions, 6 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8166 ± 0.0002 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0963 ± 0.0002 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0694 ± 0.0002 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0144 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0017 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0014 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0002 ± 0.0000 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0000 ± 0.0000 |

### 3-D, t4, rho 0, qmc: 13 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8412 ± 0.0003 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0816 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0540 ± 0.0002 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0132 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0054 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0018 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0012 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0011 ± 0.0001 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0005 ± 0.0000 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0000 ± 0.0000 |
| 111.01 | 15.00/111.01/100.00/69.73/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0000 ± 0.0000 |
| 109.57 | 4.61/109.57/89.69/35.00/10.00 | Sundance + Brighton | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |

### 3-D, Gaussian, rho 0.5, qmc: 8 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.7212 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1295 ± 0.0002 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1046 ± 0.0003 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0245 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0102 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0062 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0026 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0012 ± 0.0001 |

### 3-D, t4, rho 0.5, qmc: 13 regions, 9 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.7663 ± 0.0003 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0946 ± 0.0003 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0934 ± 0.0003 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0172 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0137 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0067 ± 0.0002 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0053 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0016 ± 0.0001 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0010 ± 0.0001 |
| 111.01 | 15.00/111.01/100.00/69.73/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0001 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 1000.00 | 15.00/1000.00/813.38/300.17/65.56 | Park City + shed | A-B | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |

### 3-D, Gaussian, rho 0.9, qmc: 9 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.6704 ± 0.0002 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1550 ± 0.0002 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.1014 ± 0.0003 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0287 ± 0.0001 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0219 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0144 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0049 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0033 ± 0.0001 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0000 ± 0.0000 |

### 3-D, t4, rho 0.9, qmc: 13 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.7315 ± 0.0002 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.1081 ± 0.0002 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0960 ± 0.0003 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0224 ± 0.0001 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0178 ± 0.0001 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0109 ± 0.0001 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0105 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0021 ± 0.0001 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0006 ± 0.0000 |
| 111.01 | 15.00/111.01/100.00/69.73/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0001 ± 0.0000 |
| 1000.00 | 182.17/1000.00/1000.00/1000.00/10.00 | Brighton + shed | A-B + D-E | 0.0001 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |

### 3-D, t4 elliptical, rho 0, qmc: 17 regions, 8 with probability > 0.001

| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |
|---|---|---|---|---|
| 23.68 | 15.83/23.68/26.70/35.00/10.00 | Sundance + Brighton | D-E | 0.8596 ± 0.0003 |
| 21.74 | 15.00/21.74/24.33/31.46/10.00 | Park City + Brighton | D-E | 0.0679 ± 0.0004 |
| 15.00 | 15.00/15.00/15.00/15.00/15.00 | Park City | - | 0.0477 ± 0.0004 |
| 84.08 | 15.00/84.08/70.99/35.00/18.55 | Park City + Sundance | A-B | 0.0126 ± 0.0002 |
| 119.87 | 15.00/119.87/100.00/45.36/20.38 | Park City + Solitude | A-B | 0.0060 ± 0.0002 |
| 14.00 | 14.00/14.00/14.00/14.00/14.00 | Alta | - | 0.0025 ± 0.0002 |
| 10.00 | 10.00/10.00/10.00/10.00/10.00 | Brighton | - | 0.0018 ± 0.0001 |
| 30.00 | 15.00/30.00/31.34/35.00/10.00 | Park City + Sundance + Brighton | A-B + D-E | 0.0011 ± 0.0001 |
| 83.73 | 41.40/83.73/100.00/144.74/10.00 | Solitude + Brighton | D-E | 0.0005 ± 0.0000 |
| 120.10 | 14.00/120.10/100.00/44.72/19.45 | Alta + Solitude | A-B | 0.0001 ± 0.0000 |
| 122.46 | 3.92/122.46/100.00/38.23/10.00 | Solitude + Brighton | A-B | 0.0001 ± 0.0000 |
| 111.01 | 15.00/111.01/100.00/69.73/10.00 | Park City + Solitude + Brighton | A-B + D-E | 0.0000 ± 0.0000 |
| 86.54 | 14.00/86.54/72.79/35.00/17.72 | Alta + Sundance | A-B | 0.0000 ± 0.0000 |
| -1000.00 | -1000.00/-1000.00/-1000.00/-1000.00/-1000.00 | - | - | 0.0000 ± 0.0000 |
| 19.39 | 14.00/19.39/21.47/27.17/10.00 | Alta + Brighton | D-E | 0.0000 ± 0.0000 |
| 1000.00 | 14.00/1000.00/813.19/299.46/64.61 | Alta + shed | A-B | 0.0000 ± 0.0000 |
| 551.72 | 240.69/551.72/671.26/1000.00/10.00 | Brighton + shed | D-E | 0.0000 ± 0.0000 |

## Expected LMP at B, price range reached, negative loads

'corr' is the sample correlation of the errors (mean over bus pairs); for the t it is slightly below the copula's rho.

| model | family | rho | corr | E[LMP_B] ($/MWh) | largest P | LMP_B with P > 1% | LMP_B range over regions with P > 0.001 | P(any load < 0) |
|---|---|---|---|---|---|---|---|---|
| 1-D | Gaussian | 0 | - | 24.123 ± 0.001 | 0.96 | 21.74, 23.68 | 21.74-84.08 | 0.0e+00 |
| 1-D | t4 | 0 | - | 24.570 ± 0.007 | 0.96 | 21.74, 23.68 | 15.00-119.87 | 9.2e-05 |
| 2-D | Gaussian | 0 | -0.00 | 23.542 ± 0.002 | 0.85 | 15, 21.74, 23.68 | 15.00-84.08 | 0.0e+00 |
| 2-D | t4 | 0 | 0.00 | 24.161 ± 0.016 | 0.87 | 15, 21.74, 23.68 | 14.00-119.87 | 1.4e-04 |
| 2-D | Gaussian | 0.5 | 0.50 | 23.255 ± 0.002 | 0.80 | 15, 21.74, 23.68 | 15.00-119.87 | 0.0e+00 |
| 2-D | t4 | 0.5 | 0.48 | 23.992 ± 0.013 | 0.84 | 15, 21.74, 23.68 | 10.00-119.87 | 1.4e-04 |
| 2-D | Gaussian | 0.9 | 0.90 | 23.077 ± 0.002 | 0.78 | 15, 21.74, 23.68 | 14.00-119.87 | 0.0e+00 |
| 2-D | t4 | 0.9 | 0.89 | 23.885 ± 0.013 | 0.82 | 15, 21.74, 23.68 | 10.00-119.87 | 9.2e-05 |
| 2-D | t4 elliptical | 0 | 0.00 | 24.183 ± 0.011 | 0.88 | 15, 21.74, 23.68 | 10.00-119.87 | 1.4e-04 |
| 3-D | Gaussian | 0 | -0.00 | 23.901 ± 0.004 | 0.82 | 15, 21.74, 23.68, 84.08 | 15.00-119.87 | 0.0e+00 |
| 3-D | t4 | 0 | 0.00 | 24.372 ± 0.009 | 0.84 | 15, 21.74, 23.68, 84.08 | 10.00-119.87 | 1.7e-04 |
| 3-D | Gaussian | 0.5 | 0.50 | 24.754 ± 0.006 | 0.72 | 15, 21.74, 23.68, 84.08, 119.87 | 10.00-119.87 | 0.0e+00 |
| 3-D | t4 | 0.5 | 0.47 | 24.995 ± 0.022 | 0.77 | 15, 21.74, 23.68, 84.08, 119.87 | 10.00-119.87 | 1.8e-04 |
| 3-D | Gaussian | 0.9 | 0.90 | 25.796 ± 0.006 | 0.67 | 14, 15, 21.74, 23.68, 84.08, 119.87 | 10.00-119.87 | 0.0e+00 |
| 3-D | t4 | 0.9 | 0.89 | 25.614 ± 0.021 | 0.73 | 10, 14, 15, 21.74, 23.68, 84.08, 119.87 | 10.00-119.87 | 1.3e-04 |
| 3-D | t4 elliptical | 0 | -0.00 | 24.482 ± 0.013 | 0.86 | 15, 21.74, 23.68, 84.08 | 10.00-119.87 | 1.4e-04 |

1-D exact E[LMP_B], Gaussian: 24.123

1-D exact E[LMP_B], t4: 24.571

Seed 20261029. Regions are identified by their LMP vector rounded to 0.001 $/MWh.
