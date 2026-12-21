# Transformed (shifted-log, logit) 5-95% intervals, linear and nested, NY and Texas 2k

Shifted-log and logit 5-95% intervals from the saved delta-method B, against the linear and nested ones; cost in solves
(no OPF solves; reads results/<case>_nested/<TAG>/ and results/<case>_nested/.../nstar.parquet of nstar_grids).

Per statistic q at each test bus (NY, Texas 2k; raw ISO forecast errors, variant 'all', theta0 values Q0, $/MWh or probability):
  linear      Q0 +- 1.645 B, B the linear sd in the summary.md convention (cross_group_effect.linear_B: signed B2 of bias, spread,
              tail, skew, rho, nug, plus the cross terms of the correlated pairs in NY). T rows have no delta rows: B is
              the gradient-cache B of the four groups (no rho, nug), so the T intervals are narrower than the others'.
  log         E[lam], excess, T: log(Q - floor), floor 0 (E, excess) or c (T); sd B / (Q0 - floor); lmpsens.transform.log_interval
  logit       P(lam > c), P(shed): sd B / (p0 (1 - p0)); lmpsens.transform.logit_interval
  nested      quantiles q05, q95 of the per-draw means Qbar_b over the outer draws (R inner samples each; they include
              the inner noise, so they are wider than the quantiles of the true Q(theta); se of each by bootstrap over draws).
  outside     share of the draws Qbar_b below lo / above hi of an interval (5% each if it matched the nested distribution).
Cost: OPF solves used and the relative se of the interval sd achieved with them, per method (no extrapolation). Local solves:
theta0 samples, paired nug solves and dual-face LPs (a fixed cost), reported separately. Local rel. se(B) = se(B2) / (2 B2) with
se(B2) the groups' se in quadrature: this ignores the correlation between groups (all use the same theta0 samples) and the cross
terms' se, so it is only indicative. Nested rel. se(sd) = se(var) / (2 var) from the deconvolved variance of nstar_grids.

Units: E, excess, T in $/MWh; P unitless. Raw ISO forecast errors, variant all. 'tr' = transformed interval mapped back. 'below / above' = share of the nested draw means outside (lo, hi) in that column's interval (expected 5% / 5%). A linear lower end below the statistic's range (0 for E, excess, P; c for T) is marked *.

## ny

| statistic | Q0 | B | linear 5-95% | transformed 5-95% | nested 5-95% (se of ends) | linear below / above | transformed below / above |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 34.3 | 2 | 31 – 37.6 | 31.2 – 37.8 | 32.3 (0.0124) – 49 (4.88) | 0 / 0.19 | 0 / 0.19 |
| E[λ1493] | 33.4 | 1.86 | 30.4 – 36.5 | 30.5 – 36.6 | 31.5 (0.0057) – 47 (4.55) | 0 / 0.19 | 0 / 0.19 |
| P(λ1486>32.49) | 0.0998 | 0.0413 | 0.0318 – 0.168 | 0.0495 – 0.191 | 0.0536 (0.00872) – 0.193 (0.0172) | 0.01 / 0.12 | 0.05 / 0.06 |
| P(λ1493>31.50) | 0.0922 | 0.0564 | -0.000672* – 0.185 | 0.0324 – 0.235 | 0.033 (0.00347) – 0.202 (0.0248) | 0 / 0.1 | 0.04 / 0.04 |
| P(shed) | 0.00073 | 0.000494 | -8.23e-05* – 0.00154 | 0.00024 – 0.00222 | 0 (0) – 0.00705 (0.00212) | 0 / 0.26 | 0.54 / 0.15 |
| E[λ_up 1486] | 34.3 | 2 | 31 – 37.6 | 31.2 – 37.8 | 32.3 (0.0128) – 49 (4.94) | 0 / 0.19 | 0 / 0.19 |
| E[λ_dn 1486] | 34.3 | 2 | 31 – 37.6 | 31.2 – 37.8 | 32.3 (0.0126) – 49 (4.96) | 0 / 0.19 | 0 / 0.19 |
| E[λ_up−λ_dn 1486] | 3.16e-07 |  |  –  |  –  | 0 (0) – 3.23e-06 (1.62e-06) |  /  |  /  |
| E[(λ1486−32.49)+] | 2.08 | 2.01 | -1.22* – 5.38 | 0.425 – 10.2 | 0.00757 (0.00296) – 16.7 (4.93) | 0 / 0.19 | 0.35 / 0.1 |
| E[(λ1493−31.50)+] | 1.92 | 1.86 | -1.13* – 4.98 | 0.393 – 9.42 | 0.00515 (0.0029) – 15.5 (4.57) | 0 / 0.19 | 0.36 / 0.1 |
| T(λ1486>32.49) | 52.3 | 18.2 | 22.4* – 82.2 | 36.9 – 122 | 32.6 (0.0279) – 149 (34.9) | 0 / 0.21 | 0.37 / 0.07 |
| T(λ1493>31.50) | 52.4 | 10.3 | 35.4 – 69.3 | 40.8 – 78.5 | 31.6 (0.0502) – 127 (23.8) | 0.34 / 0.25 | 0.49 / 0.18 |

## texas2k

| statistic | Q0 | B | linear 5-95% | transformed 5-95% | nested 5-95% (se of ends) | linear below / above | transformed below / above |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 268 | 123 | 66 – 471 | 126 – 571 | 196 (0.474) – 815 (30.8) | 0 / 0.188 | 0 / 0.126 |
| E[λ7049] | 84 | 88.5 | -61.6* – 230 | 14.8 – 476 | 34.5 (0.207) – 499 (22.4) | 0 / 0.189 | 0 / 0.0565 |
| E[λ7337] | 125 | 115 | -64.7* – 314 | 27.3 – 569 | 58.1 (0.327) – 647 (29.5) | 0 / 0.186 | 0 / 0.0625 |
| E[λ6320] | 107 | 121 | -92.5* – 306 | 16.5 – 690 | 35.5 (0.338) – 638 (27.6) | 0 / 0.187 | 0 / 0.04 |
| P(λ7293>234.97) | 0.0994 | 0.0724 | -0.0197* – 0.218 | 0.0283 – 0.294 | 0.0229 (0.00148) – 0.265 (0.00519) | 0 / 0.11 | 0.076 / 0.0315 |
| P(λ7049>38.29) | 0.0996 | 0.112 | -0.0845* – 0.284 | 0.014 – 0.463 | 0.0103 (0.000755) – 0.412 (0.01) | 0 / 0.145 | 0.07 / 0.0265 |
| P(λ7337>64.01) | 0.0993 | 0.107 | -0.0761* – 0.275 | 0.0153 – 0.439 | 0.00759 (0.000817) – 0.361 (0.0107) | 0 / 0.12 | 0.102 / 0.024 |
| P(λ6320>42.68) | 0.0999 | 0.108 | -0.0769* – 0.277 | 0.0153 – 0.442 | 0.00927 (0.000828) – 0.378 (0.0105) | 0 / 0.139 | 0.0825 / 0.028 |
| P(shed) | 0.0148 | 0.0249 | -0.0261* – 0.0558 | 0.000917 – 0.198 | 0.000518 (7.41e-05) – 0.128 (0.00646) | 0 / 0.194 | 0.075 / 0.018 |
| E[λ_up 7293] | 268 | 123 | 66 – 471 | 126 – 571 | 196 (0.479) – 815 (32.4) | 0 / 0.188 | 0 / 0.126 |
| E[λ_dn 7293] | 268 | 123 | 66 – 471 | 126 – 571 | 196 (0.474) – 815 (31.5) | 0 / 0.188 | 0 / 0.126 |
| E[λ_up−λ_dn 7293] | 0 |  |  –  |  –  | 0 (0) – 0 (0) |  /  |  /  |
| E[(λ7293−234.97)+] | 72.8 | 121 | -126* – 271 | 4.75 – 1.11e+03 | 2.74 (0.356) – 617 (30.8) | 0 / 0.191 | 0.078 / 0.009 |
| E[(λ7049−38.29)+] | 49.5 | 87.6 | -94.5* – 194 | 2.7 – 908 | 1.45 (0.224) – 464 (22.2) | 0 / 0.191 | 0.075 / 0.0065 |
| E[(λ7337−64.01)+] | 67 | 114 | -121* – 255 | 4.03 – 1.11e+03 | 1.91 (0.281) – 593 (28.6) | 0 / 0.188 | 0.082 / 0.0065 |
| E[(λ6320−42.68)+] | 71.9 | 120 | -125* – 269 | 4.65 – 1.11e+03 | 2.65 (0.316) – 600 (27.5) | 0 / 0.187 | 0.0805 / 0.008 |
| T(λ7293>234.97) | 967 | 1.03e+03 | -732* – 2.67e+03 | 307 – 7.69e+03 | 280 (4.53) – 3.49e+03 (52.8) | 0 / 0.155 | 0.08 / 0 |
| T(λ7049>38.29) | 535 | 332 | -9.96* – 1.08e+03 | 204 – 1.53e+03 | 139 (5.08) – 1.31e+03 (29.6) | 0 / 0.0975 | 0.11 / 0.022 |
| T(λ7337>64.01) | 738 | 442 | 11.9* – 1.46e+03 | 294 – 2.04e+03 | 252 (9.89) – 1.86e+03 (46.7) | 0 / 0.135 | 0.0725 / 0.0315 |
| T(λ6320>42.68) | 762 | 647 | -302* – 1.83e+03 | 207 – 3.2e+03 | 170 (8.19) – 2.05e+03 (41) | 0 / 0.0895 | 0.0695 / 0 |

## Cost in OPF solves

Local = theta0 run (n samples, all groups' B and every statistic from them) + paired nug solves + dual-face LPs (fixed cost); nested = the B x R solves of variant all. Each method's solves and the relative se of its interval sd achieved with them (local: groups' se in quadrature, ignoring correlation between groups, so indicative only).

ny: theta0 samples 100000, paired nug solves 10000, dual-face LPs 219, nested 100000.
texas2k: theta0 samples 100000, paired nug solves 10000, dual-face LPs 0, nested 3000000.

| case | statistic | theta0 samples | paired nug solves | face LPs | local rel. se(B) | nested solves | nested rel. se(sd) |
|---|---|---|---|---|---|---|---|
| ny | E[λ1486] | 100000 | 10000 | 219 | 0.28 | 100000 | 0.159 |
| ny | E[λ1493] | 100000 | 10000 | 219 | 0.279 | 100000 | 0.159 |
| ny | P(λ1486>32.49) | 100000 | 10000 | 219 | 0.0455 | 100000 | 0.13 |
| ny | P(λ1493>31.50) | 100000 | 10000 | 219 | 0.0222 | 100000 | 0.1 |
| ny | P(shed) | 100000 | 10000 | 219 | 1.04 | 100000 | 0.167 |
| ny | E[λ_up 1486] | 100000 | 10000 | 219 | 0.28 | 100000 | 0.159 |
| ny | E[λ_dn 1486] | 100000 | 10000 | 219 | 0.28 | 100000 | 0.159 |
| ny | E[λ_up−λ_dn 1486] | 100000 | 10000 | 219 |  | 100000 | -0.532 |
| ny | E[(λ1486−32.49)+] | 100000 | 10000 | 219 | 0.279 | 100000 | 0.159 |
| ny | E[(λ1493−31.50)+] | 100000 | 10000 | 219 | 0.279 | 100000 | 0.159 |
| ny | T(λ1486>32.49) | 100000 | 10000 | 219 | 0.349 | 100000 | 0.253 |
| ny | T(λ1493>31.50) | 100000 | 10000 | 219 | 0.982 | 100000 | 0.247 |
| texas2k | E[λ7293] | 100000 | 10000 | 0 | 0.052 | 3000000 | 0.0371 |
| texas2k | E[λ7049] | 100000 | 10000 | 0 | 0.052 | 3000000 | 0.0407 |
| texas2k | E[λ7337] | 100000 | 10000 | 0 | 0.0524 | 3000000 | 0.0382 |
| texas2k | E[λ6320] | 100000 | 10000 | 0 | 0.0502 | 3000000 | 0.0381 |
| texas2k | P(λ7293>234.97) | 100000 | 10000 | 0 | 0.039 | 3000000 | 0.02 |
| texas2k | P(λ7049>38.29) | 100000 | 10000 | 0 | 0.0258 | 3000000 | 0.0202 |
| texas2k | P(λ7337>64.01) | 100000 | 10000 | 0 | 0.0265 | 3000000 | 0.0219 |
| texas2k | P(λ6320>42.68) | 100000 | 10000 | 0 | 0.0249 | 3000000 | 0.0215 |
| texas2k | P(shed) | 100000 | 10000 | 0 | 0.0536 | 3000000 | 0.0373 |
| texas2k | E[λ_up 7293] | 100000 | 10000 | 0 | 0.052 | 3000000 | 0.0371 |
| texas2k | E[λ_dn 7293] | 100000 | 10000 | 0 | 0.052 | 3000000 | 0.0371 |
| texas2k | E[λ_up−λ_dn 7293] | 100000 | 10000 | 0 |  | 3000000 |  |
| texas2k | E[(λ7293−234.97)+] | 100000 | 10000 | 0 | 0.0524 | 3000000 | 0.0372 |
| texas2k | E[(λ7049−38.29)+] | 100000 | 10000 | 0 | 0.0526 | 3000000 | 0.0408 |
| texas2k | E[(λ7337−64.01)+] | 100000 | 10000 | 0 | 0.0528 | 3000000 | 0.0383 |
| texas2k | E[(λ6320−42.68)+] | 100000 | 10000 | 0 | 0.0508 | 3000000 | 0.0382 |
| texas2k | T(λ7293>234.97) | 100000 | 10000 | 0 | 0.0542 | 3000000 | 0.0151 |
| texas2k | T(λ7049>38.29) | 100000 | 10000 | 0 | 0.146 | 3000000 | 0.0211 |
| texas2k | T(λ7337>64.01) | 100000 | 10000 | 0 | 0.147 | 3000000 | 0.0195 |
| texas2k | T(λ6320>42.68) | 100000 | 10000 | 0 | 0.0844 | 3000000 | 0.0159 |
