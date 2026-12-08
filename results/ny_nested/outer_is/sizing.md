# Sizing of a stratified nested run for V at bus 1486 (offline, no new OPF solves)

## Check 1: inner samples per draw R

200 draws (nested_all_T_corr3 and _s2), 1000 inner samples each (lmp0 at bus 1486, $/MWh), c0 = 34.99 $/MWh, V in $/day per MWh. For each R, 1000 // R disjoint random subsets of each draw (seed [20263000, 30]); V_d(R) and se_d by 200 multinomial resamples as in outer_is. Full R = 1000: E[V] = 45.87, sigma_dist = 19.43. The plain outer_is run (R = 250) saves only V and V_se, not its inner samples, so it is not used. Biases are relative to R = 1000 (which carries its own O(1/R) bias, so they are lower bounds), mean over draws and subsets; se by bootstrap over draws (1000, seed [20263000, 31]). sd(sigma_dist) at equal budget: bootstrap sd over draws at B = 200, averaged over subsets, times sqrt(R / 1000) (B = 200000 / R draws, 1/B scaling).

| R | subsets | E[V] | bias V_d | sigma_dist | bias sigma_dist | sd sigma_dist at B = 200 | sd sigma_dist at 200000 solves | relative |
|---|---|---|---|---|---|---|---|---|
| 25 | 40 | 45.09 | -0.784 +- 0.087 | 29.96 | +10.53 +- 1.10 | 7.08 | 1.12 | 0.058 |
| 50 | 20 | 45.51 | -0.365 +- 0.042 | 22.32 | +2.88 +- 1.16 | 5.93 | 1.33 | 0.068 |
| 100 | 10 | 45.69 | -0.182 +- 0.025 | 18.86 | -0.57 +- 0.86 | 4.92 | 1.56 | 0.080 |
| 250 | 4 | 45.81 | -0.066 +- 0.012 | 19.04 | -0.40 +- 0.57 | 3.47 | 1.74 | 0.089 |
| 1000 | 1 | 45.87 | +0.000 +- 0.000 | 19.43 | +0.00 +- 0.00 | 2.13 | 2.13 | 0.109 |

## Check 2: number of equal-probability strata

1000 plain draws of outer_is, s = u_proj; K strata with cuts at k/K of N(0,1); Neyman allocation at n = 200 on the pilot sd (sd(V) for E[V] and sigma_dist, sd(1(V>60)) for P), at least 2 per stratum; the pilot sd and the plain/stratified resampling (3000 resamples) use the same 1000 draws (in sample). +- is the sd over 100 bootstrap datasets of the plain draws (500 resamples each, pilot re-estimated in each), as in strata.md. As on the toy there, the resampling gain overstates the direct-simulation gain by about 10 to 15%.

| design | E[V] | sigma_dist | P(V>60) |
|---|---|---|---|
| K = 2 | 1.39 +- 0.15 | 1.43 +- 0.14 | 1.31 +- 0.11 |
| K = 3 | 1.41 +- 0.16 | 1.56 +- 0.18 | 1.23 +- 0.13 |
| K = 4 | 1.58 +- 0.18 | 1.92 +- 0.17 | 1.38 +- 0.13 |
| K = 5 | 1.67 +- 0.19 | 1.89 +- 0.21 | 1.30 +- 0.13 |
| K = 6 | 1.58 +- 0.19 | 1.70 +- 0.21 | 1.35 +- 0.14 |
| K = 8 | 1.59 +- 0.19 | 1.77 +- 0.23 | 1.29 +- 0.15 |
| K = 10 | 1.61 +- 0.21 | 1.88 +- 0.24 | 1.34 +- 0.12 |
| 3 strata @0.3,0.6 (reference) | 1.56 +- 0.16 | 1.66 +- 0.18 | 1.18 +- 0.13 |

## Draws needed for a 5% relative se of sigma_dist

Plain: B = 200 (sd at B = 200 from Check 1) scaled by 1/B. Stratified: divide the draws by the sigma_dist gain of the best K (K = 4: 1.92, taken at 0.87 of its value for the 10 to 15% overstatement: 1.67). Gain measured at R = 250, assumed independent of R.

| R | plain B | stratified B | OPF solves (stratified) | plain solves |
|---|---|---|---|---|
| 25 | 10629 | 6372 | 1.59e+05 | 2.66e+05 |
| 50 | 7442 | 4461 | 2.23e+05 | 3.72e+05 |
| 100 | 5130 | 3075 | 3.07e+05 | 5.13e+05 |
| 250 | 2558 | 1533 | 3.83e+05 | 6.4e+05 |
| 1000 | 959 | 575 | 5.75e+05 | 9.59e+05 |
