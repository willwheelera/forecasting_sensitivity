# Production stratified run K4_R100 (NY nested, V at bus 1486, $/day per MWh)

K = 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), Neyman allocation on the sd(V) of the 1000 plain draws: n_h = [318, 551, 810, 1421] (3100 draws), R = 100 inner samples per draw, draws ordered by interleave_order. Seeds: SEED = 20263000, streams [SEED, 10/11/12/13, 41], bootstrap [SEED, 23], theta0 resamples [SEED, 24]. Floor shares per stratum: 0.75, 0.53, 0.37, 0.18.

| method | draws | solves | E[V] | sigma_dist | P(V>60) | q95(V) |
|---|---|---|---|---|---|---|
| plain reference (R = 250) | 1000 | 250000 | 44.68 +- 0.74 | 15.25 +- 1.5 | 0.209 +- 0.013 | 98.4 +- 7.3 |
| stratified K4_R100 | 3100 | 310000 | 45.87 +- 0.52 (z +1.3) | 18.65 +- 1.2 (z +1.7) | 0.1213 +- 0.0052 (z -6.3) | 120.2 +- 0.57 (z +3.0) |

z = (stratified - plain) / sqrt(se^2 + se_ref^2). The reference has R = 250 and this run R = 100: the 1/R bias of V differs by about -0.1 in V (sigma_dist is net of inner noise).

n* = Var(one theta0 sample of the estimator input) / sigma_dist^2 = 4.345e+04 / 347.9 = 125 (5-95% interval 102 to 154, from the sigma_dist bootstrap only; 200 theta0 resamples, n0 = 100000, c0 = 34.99 $/MWh; same definition as battery_threshold.decision_stats).

OPF solves 310000, wall time of the OPF run 787 s, workers 4, rho clipped draws 14.
