# Inner bootstrap se of V_d against the empirical spread at size R (offline, no new OPF solves)

200 draws of nested_all_T_corr3 and _s2, 1000 inner samples each (lmp0 at bus 1486, $/MWh), c0 = 34.99 $/MWh; V in $/day per MWh. For each R, 1000 // R disjoint random subsets per draw; empirical var = sample variance of V over a draw's subsets (unbiased for the variance at R iid samples from the draw's 1000; same expectation as (V_a - V_b)^2 / 2 over disjoint pairs); bootstrap se^2 = mean over subsets of the squared se from 200 multinomial resamples (as outer_is.run_method). Ratio = sum over draws of empirical var / sum of mean se^2. Quartiles: empirical quartiles over the 200 draws of the direction score (X @ beta of the log(V - 31.9) fit without floor draws, the parameter-space form of the production u; stand-in for u_proj, whose z is not stored), Q4 = highest. se: bootstrap over draws within quartiles (1000). Seeds [20263000, 50] subsets and inner bootstrap, [20263000, 51] bootstrap.

| R | subsets | quartile | floor share | mean empirical var | mean bootstrap se^2 | ratio |
|---|---|---|---|---|---|---|
| 100 | 10 | Q1 | 0.28 | 76.28 | 70.64 | 1.080 +- 0.070 |
| 100 | 10 | Q2 | 0.02 | 314.25 | 282.39 | 1.113 +- 0.087 |
| 100 | 10 | Q3 | 0.00 | 534.51 | 588.82 | 0.908 +- 0.104 |
| 100 | 10 | Q4 | 0.00 | 2351.07 | 2232.76 | 1.053 +- 0.066 |
| 100 | 10 | all | 0.07 | 819.03 | 793.65 | 1.032 +- 0.051 |
| 250 | 4 | Q1 | 0.28 | 28.62 | 30.84 | 0.928 +- 0.048 |
| 250 | 4 | Q2 | 0.02 | 129.69 | 115.96 | 1.118 +- 0.141 |
| 250 | 4 | Q3 | 0.00 | 286.41 | 255.38 | 1.121 +- 0.160 |
| 250 | 4 | Q4 | 0.00 | 929.13 | 958.59 | 0.969 +- 0.125 |
| 250 | 4 | all | 0.07 | 343.46 | 340.19 | 1.010 +- 0.093 |

## Implied sigma_dist of the production run (strata_K4_R100, R = 100)

sigma_dist^2 = wvar(V) - sum_h W_h ratio_h mean_h(V_se^2), with the production strata matched to the quartiles above. Unscaled (ratio 1): 18.65. se: joint bootstrap (production draws within strata, sizing draws within quartiles, 1000).

| ratios from R | implied sigma_dist |
|---|---|
| 100 | 17.94 +- 1.60 |
| 250 | 18.19 +- 2.39 |
