# Inner-noise corrections of P(V > 60) and q95(V) (V in $/day per MWh)

Offline, no OPF solves. Weighted estimators of outer_strata.boot_stratified (weights W_h / n_h). Richardson: 2 T(R) - T(R/2), T(R/2) = mean over the two half-sample V_d. SIMEX: added N(0, k se_d^2), k in [0.5, 1.0, 1.5, 2.0], quadratic in k through k = 0, evaluated at k = -1; P exact over the added noise, q95 averaged over M = 50 replicates. Seeds [20263000, 70, R, kind] synthetic, [20263000, 72] stored subsets, [20263000, 73] production.

## 1. Synthetic, known truth

V = 32 + A (exp(sig g) - exp(sig g_f))_+, {'gf': 0.30883, 'sig': 0.43202, 'A': 81.792, 'rho': 0.8}; truth E[V] 45.90, sigma_dist 28.37, P(V>60) 0.1800, q95 105.00, floor mass 0.621. K = 4, n_h = [318, 551, 810, 1421], 300 replicates per setting. Noise sd at R = 100: 0.24 (V - 32) + 1.8 (gauss, cpois); spiky: Bernoulli spikes of 80 at R = 100 carrying 80% of V - 32 (see inner_samples). Entries: bias +- se over replicates (sd over replicates).

| noise | R | method | P(V>60) bias | q95 bias | E[V] bias |
|---|---|---|---|---|---|
| gauss | 100 | none | -0.005622 +- 0.00027 (sd 0.00467) | +1.027 +- 0.13 (sd 2.18) | -0.017 +- 0.02 |
| gauss | 100 | half | -0.009816 +- 0.00024 (sd 0.00423) | +2.289 +- 0.12 (sd 2.07) | -0.017 +- 0.02 |
| gauss | 100 | richardson | -0.001427 +- 0.00034 (sd 0.00585) | -0.2347 +- 0.15 (sd 2.67) | -0.017 +- 0.02 |
| gauss | 100 | simex | -0.0004007 +- 0.00038 (sd 0.00657) | -0.1808 +- 0.18 (sd 3.17) | -0.017 +- 0.02 |
| gauss | 300 | none | -0.001627 +- 0.00027 (sd 0.00462) | +0.4221 +- 0.12 (sd 2.06) | +0.015 +- 0.018 |
| gauss | 300 | half | -0.003435 +- 0.00026 (sd 0.00443) | +0.7888 +- 0.11 (sd 1.94) | +0.015 +- 0.018 |
| gauss | 300 | richardson | +0.0001805 +- 0.00031 (sd 0.00538) | +0.05552 +- 0.14 (sd 2.48) | +0.015 +- 0.018 |
| gauss | 300 | simex | +0.0002304 +- 0.00034 (sd 0.00596) | +0.1655 +- 0.16 (sd 2.8) | +0.015 +- 0.018 |
| cpois | 100 | none | -0.005269 +- 0.00028 (sd 0.00476) | +0.3612 +- 0.12 (sd 2.1) | -0.011 +- 0.02 |
| cpois | 100 | half | -0.009203 +- 0.00026 (sd 0.00443) | +0.3333 +- 0.11 (sd 1.94) | -0.011 +- 0.02 |
| cpois | 100 | richardson | -0.001334 +- 0.00033 (sd 0.0057) | +0.3891 +- 0.15 (sd 2.62) | -0.011 +- 0.02 |
| cpois | 100 | simex | -0.0007605 +- 0.00034 (sd 0.00595) | +0.5923 +- 0.17 (sd 2.93) | -0.011 +- 0.02 |
| cpois | 300 | none | -0.002031 +- 0.00029 (sd 0.00507) | +0.1324 +- 0.13 (sd 2.18) | -0.016 +- 0.021 |
| cpois | 300 | half | -0.003572 +- 0.00029 (sd 0.00501) | +0.2136 +- 0.12 (sd 2.12) | -0.016 +- 0.021 |
| cpois | 300 | richardson | -0.0004903 +- 0.00032 (sd 0.00552) | +0.0512 +- 0.14 (sd 2.48) | -0.016 +- 0.021 |
| cpois | 300 | simex | -0.0006269 +- 0.00034 (sd 0.0059) | +0.08365 +- 0.16 (sd 2.73) | -0.016 +- 0.021 |
| spiky | 100 | none | -0.07196 +- 0.00024 (sd 0.0042) | +20.2 +- 0.077 (sd 1.34) | +0.027 +- 0.03 |
| spiky | 100 | half | -0.1078 +- 0.00016 (sd 0.00282) | +87.26 +- 0.093 (sd 1.6) | +0.027 +- 0.03 |
| spiky | 100 | richardson | -0.03611 +- 0.00034 (sd 0.00593) | -46.87 +- 0.12 (sd 2.07) | +0.027 +- 0.03 |
| spiky | 100 | simex | -0.04561 +- 0.00033 (sd 0.00564) | -16.58 +- 0.31 (sd 5.43) | +0.027 +- 0.03 |
| spiky | 300 | none | +0.01106 +- 0.00031 (sd 0.0054) | +12.82 +- 0.13 (sd 2.27) | +0.009 +- 0.023 |
| spiky | 300 | half | -0.04172 +- 0.00022 (sd 0.00382) | +15.27 +- 0.49 (sd 8.57) | +0.009 +- 0.023 |
| spiky | 300 | richardson | +0.06384 +- 0.00044 (sd 0.00767) | +10.37 +- 0.36 (sd 6.28) | +0.009 +- 0.023 |
| spiky | 300 | simex | +0.08446 +- 0.00052 (sd 0.00901) | +8.815 +- 0.21 (sd 3.7) | +0.009 +- 0.023 |

## 2. Stored inner samples (200 draws of nested_all_T_corr3 and _s2, equal weights)

1000 // R disjoint random subsets per draw; entries mean +- se over subsets (inner noise only; the draws are shared, so the sampling se of the 200 draws, about 0.03 in P, is common to all rows).

| R | subsets | method | P(V>60) | q95 |
|---|---|---|---|---|
| 1000 | 1 | none | 0.1350 +- nan | 99.54 +- nan |
| 1000 | 1 | richardson | 0.1225 +- nan | 99.81 +- nan |
| 1000 | 1 | simex | 0.1067 +- nan | 97.34 +- nan |
| 250 | 4 | none | 0.2063 +- 0.0063 | 106.81 +- 9 |
| 250 | 4 | richardson | 0.2781 +- 0.0071 | 100.28 +- 13 |
| 250 | 4 | simex | 0.3065 +- 0.0086 | 97.91 +- 15 |
| 100 | 10 | none | 0.1190 +- 0.0075 | 120.30 +- 1.2 |
| 100 | 10 | richardson | 0.1635 +- 0.011 | 85.02 +- 13 |
| 100 | 10 | simex | 0.1494 +- 0.011 | 94.37 +- 7.7 |

## 3. Production run strata_K4_R100 (3100 draws, R = 100, 310000 OPF solves)

Bootstrap within strata (500); SIMEX noise redrawn per resample.

| method | P(V>60) | q95 |
|---|---|---|
| uncorrected | 0.1213 +- 0.0049 | 120.18 +- 0.54 |
| SIMEX | 0.1519 +- 0.007 | 83.95 +- 5.6 |
| plain reference R = 250 (strata_K4_R100.md) | 0.209 +- 0.013 | 98.4 +- 7.3 |

Wall time: synthetic 61 s, stored 7 s, production 11 s.
