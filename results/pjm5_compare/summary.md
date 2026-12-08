# Boundary flux against cached likelihood-ratio sampling (PJM 5-bus, Gaussian, rho 0, bus B)

Flux: the first K regions of the breadth-first facet search (K = OPF solves), regions not yet found given the forecast region's price. Likelihood ratio (LR): samples cached by price region, one OPF solve per distinct region visited. Errors relative to |reference| (2-D exact; 3-D: flux against its all-region value, LR as its relative se). Times serial, on this machine; flux time includes the region search. Seed 20261029; run took 62 s.

## 2-D (62 regions)

References and the flux with all regions:

| quantity | reference | flux, all regions | (flux − ref) / |ref| | ref se / |ref| |
|---|---|---|---|---|
| dE/dmu_B | 0.0611348 | 0.0611348 | 2.0e-14 | 0.0e+00 |
| dE/dlog_s | 1.70815 | 1.70815 | 1.9e-14 | 0.0e+00 |
| dP100/dmu_B | 3.55141e-05 | 3.55141e-05 | -3.4e-14 | 0.0e+00 |
| E | 23.5424 | 23.5424 | -2.3e-15 | 0.0e+00 |
| P100 | 0.000317927 | 0.000317927 | 1.7e-16 | 0.0e+00 |

LR at n = 4,194,304 samples: 8 distinct regions (OPF solves), 1.0 s; regions visited at n = 1,024: 6, 16,384: 7, 262,144: 7, 671,186: 8, 4,194,304: 8. Relative se and actual error at n_max: dE/dmu_B 3.9e-03 / 1.2e-04; dE/dlog_s 1.2e-02 / 5.9e-03; dP100/dmu_B 2.7e-02 / 6.0e-03; E 1.2e-04 / 1.5e-05; P100 2.7e-02 / 4.1e-03.

**Equal error.** Solves and seconds each method needs for a relative error of 1%, 0.1%, 1e-4 (flux: K from which it stays below; LR: n for that se, `~` = extrapolated past n_max, solves then at least the regions visited by n_max).

| quantity | target | flux solves | flux s | LR n | LR solves | LR s |
|---|---|---|---|---|---|---|
| dE/dmu_B | 0.01 | 23 | 0.083 | 671,186 | 8 | 0.157 |
| dE/dmu_B | 0.001 | 23 | 0.083 | ~65,173,439 | ≥ 8 | ~15.3 |
| dE/dmu_B | 0.0001 | 23 | 0.083 | ~6,517,343,905 | ≥ 8 | ~1.53e+03 |
| dE/dlog_s | 0.01 | 23 | 0.083 | ~6,113,188 | ≥ 8 | ~1.43 |
| dE/dlog_s | 0.001 | 23 | 0.083 | ~611,318,769 | ≥ 8 | ~143 |
| dE/dlog_s | 0.0001 | 23 | 0.083 | ~61,131,876,929 | ≥ 8 | ~1.43e+04 |
| dP100/dmu_B | 0.01 | 23 | 0.083 | ~31,559,437 | ≥ 8 | ~7.39 |
| dP100/dmu_B | 0.001 | 23 | 0.083 | ~3,155,943,687 | ≥ 8 | ~739 |
| dP100/dmu_B | 0.0001 | 23 | 0.083 | ~315,594,368,679 | ≥ 8 | ~7.39e+04 |
| E | 0.01 | 12 | 0.046 | 1,024 | 6 | 0.00359 |
| E | 0.001 | 23 | 0.083 | 65,536 | 7 | 0.0195 |
| E | 0.0001 | 23 | 0.083 | ~6,381,790 | ≥ 8 | ~1.49 |
| P100 | 0.01 | 23 | 0.083 | ~31,314,160 | ≥ 8 | ~7.33 |
| P100 | 0.001 | 23 | 0.083 | ~3,131,415,982 | ≥ 8 | ~733 |
| P100 | 0.0001 | 23 | 0.083 | ~313,141,598,184 | ≥ 8 | ~7.33e+04 |

**Equal time.** Relative error each method reaches within t seconds (flux: largest K finished; LR: relative se at the n reached, interpolated in log n).

| quantity | t = 0.001 s: flux / LR | t = 0.01 s: flux / LR | t = 0.1 s: flux / LR | t = 1 s: flux / LR | t = 10 s: flux / LR |
|---|---|---|---|---|---|
| dE/dmu_B | – / – | 9.2e-01 (K 2) / 5.3e-02 | 6.9e-08 (K 27) / 1.2e-02 | 2.0e-14 (K 62) / ~3.9e-03 | 2.0e-14 (K 62) / ~1.2e-03 |
| dE/dlog_s | – / – | 1.1e+00 (K 2) / 1.6e-01 | 6.1e-07 (K 27) / 3.8e-02 | 1.9e-14 (K 62) / ~1.2e-02 | 1.9e-14 (K 62) / ~3.8e-03 |
| dP100/dmu_B | – / – | 1.0e+00 (K 2) / 2.9e-01 | 1.2e-06 (K 27) / 7.8e-02 | 3.4e-14 (K 62) / ~2.7e-02 | 3.4e-14 (K 62) / ~8.6e-03 |
| E | – / – | 1.4e-03 (K 2) / 1.6e-03 | 1.2e-09 (K 27) / 3.9e-04 | 2.3e-15 (K 62) / ~1.2e-04 | 2.3e-15 (K 62) / ~3.9e-05 |
| P100 | – / – | 1.0e+00 (K 2) / 2.9e-01 | 9.3e-07 (K 27) / 7.8e-02 | 1.7e-16 (K 62) / ~2.7e-02 | 1.7e-16 (K 62) / ~8.6e-03 |

**Flux error against K by order** (discovery = breadth-first search, as timed; distance = nearest regions first, accuracy only):

| quantity | order | K 1 | K 2 | K 3 | K 5 | K 8 | K 12 | K 20 | K 30 | K 45 | K 62 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| dE/dmu_B | discovery | 1e+00 | 9e-01 | 9e-01 | 9e-01 | 7e-01 | 6e-02 | 6e-02 | 7e-08 | 1e-13 | 2e-14 |
| dE/dmu_B | distance | 1e+00 | 9e-01 | 7e-01 | 6e-02 | 1e-06 | 6e-11 | 2e-14 | 2e-14 | 2e-14 | 2e-14 |
| dE/dlog_s | discovery | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 2e+00 | 2e-01 | 2e-01 | 6e-07 | 2e-12 | 2e-14 |
| dE/dlog_s | distance | 1e+00 | 1e+00 | 2e+00 | 2e-01 | 2e-05 | 4e-10 | 2e-14 | 2e-14 | 2e-14 | 2e-14 |
| dP100/dmu_B | discovery | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e-06 | 2e-12 | 3e-14 |
| dP100/dmu_B | distance | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e-05 | 2e-12 | 3e-14 | 3e-14 | 3e-14 | 3e-14 |
| E | discovery | 6e-03 | 1e-03 | 1e-03 | 1e-03 | 2e-02 | 1e-03 | 1e-03 | 1e-09 | 4e-15 | 2e-15 |
| E | distance | 6e-03 | 1e-03 | 2e-02 | 1e-03 | 5e-08 | 8e-13 | 2e-15 | 2e-15 | 2e-15 | 2e-15 |
| P100 | discovery | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 9e-07 | 1e-12 | 2e-16 |
| P100 | distance | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e-05 | 1e-12 | 0e+00 | 0e+00 | 0e+00 | 2e-16 |

## 3-D (201 regions)

References and the flux with all regions:

| quantity | reference | flux, all regions | (flux − ref) / |ref| | ref se / |ref| |
|---|---|---|---|---|
| dE/dmu_B | 0.09074 | 0.0906834 | -6.2e-04 | 7.3e-04 |
| dE/dlog_s | 3.8309 | 3.83055 | -9.1e-05 | 1.1e-03 |
| dP100/dmu_B | 0.000117596 | 0.0001176 | 3.4e-05 | 1.7e-03 |

LR at n = 4,194,304 samples: 8 distinct regions (OPF solves), 1.3 s; regions visited at n = 1,024: 6, 16,384: 7, 262,144: 8, 4,194,304: 8. Relative se and actual error at n_max: dE/dmu_B 3.2e-03 / 1.3e-03; dE/dlog_s 6.9e-03 / 2.7e-03; dP100/dmu_B 1.4e-02 / 2.6e-03.

**Equal error.** Solves and seconds each method needs for a relative error of 1%, 0.1%, 1e-4 (flux: K from which it stays below; LR: n for that se, `~` = extrapolated past n_max, solves then at least the regions visited by n_max).

| quantity | target | flux solves | flux s | LR n | LR solves | LR s |
|---|---|---|---|---|---|---|
| dE/dmu_B | 0.01 | 37 | 0.373 | 524,288 | 8 | 0.146 |
| dE/dmu_B | 0.001 | 37 | 0.373 | ~43,305,372 | ≥ 8 | ~12.9 |
| dE/dmu_B | 0.0001 | 37 | 0.373 | ~4,330,537,195 | ≥ 8 | ~1.29e+03 |
| dE/dlog_s | 0.01 | 37 | 0.373 | 2,097,152 | 8 | 0.585 |
| dE/dlog_s | 0.001 | 37 | 0.373 | ~198,374,302 | ≥ 8 | ~59.2 |
| dE/dlog_s | 0.0001 | 37 | 0.373 | ~19,837,430,212 | ≥ 8 | ~5.92e+03 |
| dP100/dmu_B | 0.01 | 37 | 0.373 | ~7,715,234 | ≥ 8 | ~2.3 |
| dP100/dmu_B | 0.001 | 37 | 0.373 | ~771,523,422 | ≥ 8 | ~230 |
| dP100/dmu_B | 0.0001 | 37 | 0.373 | ~77,152,342,229 | ≥ 8 | ~2.3e+04 |

**Equal time.** Relative error each method reaches within t seconds (flux: largest K finished; LR: relative se at the n reached, interpolated in log n).

| quantity | t = 0.001 s: flux / LR | t = 0.01 s: flux / LR | t = 0.1 s: flux / LR | t = 1 s: flux / LR | t = 10 s: flux / LR |
|---|---|---|---|---|---|
| dE/dmu_B | – / – | – / 5.3e-02 | 7.8e-01 (K 9) / 1.1e-02 | 1.3e-13 (K 95) / 3.6e-03 | 0.0e+00 (K 201) / ~1.1e-03 |
| dE/dlog_s | – / – | – / 1.2e-01 | 1.5e+00 (K 9) / 2.4e-02 | 1.2e-12 (K 95) / 7.6e-03 | 0.0e+00 (K 201) / ~2.4e-03 |
| dP100/dmu_B | – / – | – / 2.1e-01 | 1.0e+00 (K 9) / 4.8e-02 | 1.0e-12 (K 95) / 1.5e-02 | 0.0e+00 (K 201) / ~4.8e-03 |

**Flux error against K by order** (discovery = breadth-first search, as timed; distance = nearest regions first, accuracy only):

| quantity | order | K 1 | K 2 | K 3 | K 5 | K 8 | K 12 | K 14 | K 17 | K 21 | K 25 | K 31 | K 37 | K 45 | K 54 | K 65 | K 79 | K 95 | K 114 | K 138 | K 167 | K 201 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dE/dmu_B | discovery | 1e+00 | 1e+00 | 1e+00 | 9e-01 | 8e-01 | 8e-01 | 8e-01 | 1e-01 | 1e-01 | 1e-01 | 1e-01 | 1e-07 | 9e-08 | 9e-08 | 9e-08 | 9e-08 | 1e-13 | 1e-13 | 0e+00 | 2e-16 | 0e+00 |
| dE/dmu_B | distance | 1e+00 | 1e+00 | 8e-01 | 1e-01 | 4e-06 | 9e-08 | 6e-15 | 0e+00 | 2e-16 | 2e-16 | 2e-16 | 2e-16 | 0e+00 | 2e-16 | 0e+00 | 0e+00 | 2e-16 | 2e-16 | 0e+00 | 2e-16 | 0e+00 |
| dE/dlog_s | discovery | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 3e-01 | 3e-01 | 3e-01 | 3e-01 | 6e-07 | 6e-07 | 6e-07 | 6e-07 | 6e-07 | 1e-12 | 1e-12 | 0e+00 | 0e+00 | 0e+00 |
| dE/dlog_s | distance | 1e+00 | 1e+00 | 1e+00 | 3e-01 | 6e-05 | 6e-07 | 6e-14 | 0e+00 | 1e-16 | 1e-16 | 1e-16 | 1e-16 | 1e-16 | 2e-16 | 2e-16 | 2e-16 | 1e-16 | 2e-16 | 1e-16 | 0e+00 | 0e+00 |
| dP100/dmu_B | discovery | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 7e-07 | 7e-07 | 7e-07 | 7e-07 | 7e-07 | 1e-12 | 1e-12 | 0e+00 | 0e+00 | 0e+00 |
| dP100/dmu_B | distance | 1e+00 | 1e+00 | 1e+00 | 1e+00 | 2e-05 | 7e-07 | 6e-14 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 0e+00 | 1e-16 | 0e+00 | 0e+00 |

