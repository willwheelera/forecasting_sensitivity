# Production stratified run IS_R300top (NY nested, V at bus 1486, $/day per MWh)

K = 4 equal-probability strata on s = u.z (cuts at N(0,1) quantiles [0.25, 0.5, 0.75]), Neyman allocation on the sd(V) of the 1000 plain draws: n_h = [318, 551, 810, 1421] (3100 draws), R = 100 inner samples per draw, draws ordered by interleave_order. Seeds: SEED = 20263000, streams [SEED, 10/11/12/13/14, 41] (14 only with inner IS), bootstrap [SEED, 23], theta0 resamples [SEED, 24]. Floor shares per stratum: 0.03, 0.00, 0.00, 0.00.

| method | draws | solves | E[V] | sigma_dist | P(V>60) | q95(V) |
|---|---|---|---|---|---|---|
| plain reference (R = 250) | 1000 | 250000 | 44.05 +- 0.69 | 14.46 +- 1.5 | 0.209 +- 0.013 | 93.87 +- 6.4 |
| stratified IS_R300top | 3100 | 601788 | 44.66 +- 0.21 (z +0.8) | 17.29 +- 0.53 (z +1.8) | 0.1147 +- 0.0041 (z -6.9) | 77.38 +- 1.4 (z -2.5) |

z = (stratified - plain) / sqrt(se^2 + se_ref^2). The reference has R = 250 and this run R = 100: the 1/R bias of V differs by about -0.1 in V (sigma_dist is net of inner noise).

n* = Var(one theta0 sample of the estimator input) / sigma_dist^2 = 3.801e+04 / 299 = 127 (5-95% interval 115 to 140, from the sigma_dist bootstrap only; 200 theta0 resamples, n0 = 100000, c0 = 34.99 $/MWh; same definition as battery_threshold.decision_stats).

Keep vs commit at K = V0 = 39.78 $/day per MWh (theta0, capped at VOLL = 2000 $/MWh, c0 = 34.99): share of draws with V > K (keep preferred) = 0.4541 +- 0.0072 (stratum weights, bootstrap within strata, stream [SEED, 25]; V is not corrected for inner noise).

OPF solves 601788, wall time of the OPF run 1686 s, workers 4, rho clipped draws 14. Of the solves, 594200 are draw solves (the wall time) and 7588 scan and pilot solves for the proposals (built in 12 s, not in the wall time).
