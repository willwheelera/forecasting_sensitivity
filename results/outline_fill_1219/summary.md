# Outline fill, 12-19 (reserve-curve runs, no OPF solves)

Runs: NY results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso (seed 20261900, VOLL 2000 $/MWh); TX results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000 (seed 20261950, VOLL 5000 $/MWh). Prices min(lambda, VOLL), $/MWh; errors actual minus ISO forecast, MW. Scripts in this folder (common.py, item1_2.py, item3.py, item8.py, item9.py), run as `(ulimit -v 10000000; uv run python results/outline_fill_1219/<script>.py)`. Each grid separately, never pooled.
Validation: nested sd reproduces nstar summaries: E[lambda1486] 16.920 +- 0.265 (NY), E[lambda7049] 12.969 +- 0.600 and E[lambda7293] 14.330 +- 0.629 (TX); P and T sds in item 3 match nstar_*.md.

## 1. l.557 variance rise and 95th percentile (item1_2.py)
Var_theta(E) = variance over outer draws of E[lambda|theta] (inner noise removed, stratum weights, bootstrap within strata, 1000 resamples). E_theta[Var(lambda|theta)] = weighted mean of m2_b - Qbar_b^2 + s2_b/R_b (nested.parquet).
| bus | Var_theta(E) | E_theta[Var] | Var(lambda at theta0) | Var_theta(E)/E_theta[Var] | Var_theta(E)/Var(theta0) | 95th pct at theta0 |
|---|---|---|---|---|---|---|
| NY 1486 | 286.3 +- 9.0 | 20216.5 +- 185.7 | 16906.6 | 0.0142 +- 0.0004 | 0.0169 +- 0.0007 | 132.03 +- 0.04 |
| TX 7049 | 168.2 +- 15.6 | 20452.1 +- 676.2 | 4301.7 | 0.0082 +- 0.0006 | 0.0391 +- 0.0101 | 35.85 +- 0.01 |
| TX 7293 (extra) | 205.4 +- 18.0 | 23592.3 +- 730.7 | 5503.0 | 0.0087 +- 0.0006 | 0.0373 +- 0.0073 | 239.93 +- 0.17 |
The old quick values (about 4% TX, 2% NY) are the theta0 stand-in (3.9%, 1.7%). The law-of-total-variance ratio is smaller on TX (0.8%) because the within-draw variance averaged over theta is 4.8x the theta0 variance on TX (1.2x on NY): price variance grows strongly with the stratum (TX per-draw variance 4617/9375/16196/51620 by stratum). P95 se from 300 resamples of the 100k theta0 samples.

## 2. l.953 99.9th percentile of non-shedding samples at theta0 (shed_mw <= 1e-6 MW; NY 99946 of 100000, TX 99980 of 100000)
NY 1486: 967.19 +- 0.05 $/MWh (a price atom; all-sample 1038.74; max no-shed 1959.7). TX 7293: 398.98 +- 71.37 (se from 300 resamples; large because prices step discretely; all-sample 601.99; max no-shed 1775.9). The old 875.8 / 217.2 are not comparable (no reserve curve).

## 3. l.1069 tab:spread: sd over draws / value at theta0 (item3.py, item3.parquet)
Nested sd by the stratified deconvolved estimator; share = sd / Q0, se by hypot of relative ses (Q0 and nested sd come from independent samples). P(lambda>c) does not depend on a cap above c, so one column.
| bus, c | statistic | Q0 | nested sd | share, moderate cap | share, VOLL cap |
|---|---|---|---|---|---|
| NY 1486, c 32.516 | P(lambda>c) | 0.09993 | 0.03969 +- 0.0006 | 0.397 +- 0.0071 | same |
| | excess, cap 250 / VOLL | 11.234 / 25.999 | 6.065 +- 0.086 / 16.92 +- 0.26 | 0.540 +- 0.010 | 0.651 +- 0.014 |
| | T, cap 250 / VOLL | 144.94 +- 0.92 / 292.69 +- 3.29 | 21.516 +- 0.487 / 67.393 +- 1.230 | 0.148 +- 0.0035 | 0.230 +- 0.0049 |
| TX 7293, c 231.18 | P(lambda>c) | 0.09968 | 0.05943 +- 0.00127 | 0.596 +- 0.014 | same |
| | excess, cap 1000 / VOLL | 3.2419 / 4.1317 | 6.578 +- 0.198 / 14.125 +- 0.608 | 2.029 +- 0.083 | 3.419 +- 0.231 |
| | T, cap 1000 / VOLL | 263.71 +- 0.86 / 272.63 +- 2.12 | 38.981 +- 1.29 / 85.018 +- 5.52 | 0.148 +- 0.0049 | 0.312 +- 0.0204 |
Nested means (cap 250 / VOLL): NY T 137.04 / 277.31; TX T 281.37 / 314.09.

## 4. l.1164 tab:nested columns
`experiments.nested --error-table` handles both runs; the tables already exist (written 12-19 17:03): results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/error_table.md and results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/error_table.md (also .parquet). Columns: Q0 +- se, nested mean +- se, fixed-theta0 se at equal solves (se(Q0) sqrt(100000/solves); 6042620 solves NY, 1316990 TX), nested sd, local B. Rows copied:
| row | Q0 +- se | nested mean +- se | fixed-theta0 se at equal solves |
|---|---|---|---|
| NY E[lambda1486] | 58.3 +- 0.41 | 62.8 +- 0.27 | 0.053 |
| NY P(lambda1486>32.52) | 0.0999 +- 0.00095 | 0.117 +- 0.00071 | 0.00012 |
| NY E[(lambda1486-32.52)+] | 26 +- 0.41 | 30.5 +- 0.25 | 0.053 |
| NY P(shed) | 0.00054 +- 7.3e-05 | 0.000799 +- 1.7e-05 | 9.5e-06 |
| NY T(lambda1486>32.52) | 293 +- 3.3 | 277 +- 1.2 | 0.42 |
| TX E[lambda7293] | 196 +- 0.23 | 202 +- 0.26 | 0.065 |
| TX P(lambda7293>231.18) | 0.0997 +- 0.00095 | 0.12 +- 0.0018 | 0.00026 |
| TX E[(lambda7293-231.18)+] | 4.13 +- 0.22 | 10.5 +- 0.23 | 0.059 |
| TX P(shed) | 0.0002 +- 4.5e-05 | 0.000945 +- 3.2e-05 | 1.2e-05 |
| TX T(lambda7293>231.18) | 273 +- 2.1 | 314 +- 2.5 | 0.59 |
Other buses (1493, 651, 818; 7049, 7337, 6320) are in the same files.

## 5. l.1166 local B for T
Present in the error tables (T rows have B; only the up-minus-down row has NaN). B is a sensitivity, not an sd; no ratio to the nested sd. The delta table was built with the thresholds and gradient of the plain run, so B for T can mismatch the stratified run's thresholds (table note). T rows, B +- se ($/MWh), beside nested sd:
NY: 1486 82.7 +- 7.8 (sd 67.4), 1493 74.3 +- 8.6 (62.4), 651 83.6 +- 7.6 (68.2), 818 70.4 +- 6.6 (48.6).
TX: 7293 62.7 +- 9.2 (85), 7049 30.1 +- 14 (53.8), 7337 28.5 +- 10 (60.4), 6320 36.6 +- 11 (72.6).
Cross-group outputs (results/cross_group_effect_strata_A_ml_inner_tracker_scarcity_iso{,_fs6000}) were not needed.

## 6. l.1222 shifted log for the data-sampling interval of the excess
Not needed for the percentile interval. Minimum over the bootstrap replicates (replicates_tail.parquet) of the excess: NY 1486 12.66, 1493 12.66; TX 7293 1.42, 7049 0.43 $/MWh, all above 0. The 5-95% bootstrap percentile intervals (19.18-35.58 NY 1486; 2.161-7.423 TX 7293; TX 7049 0.8476-5.354) are positive. The only interval that goes below 0 is the linear (Gaussian) one at TX 7049, [-0.363, 4.934]; at NY 1486 ([18.27, 35]) and TX 7293 ([1.034, 6.885]) even the linear one is positive. Shifted log (NY [19.46, 36.46], TX 7293 [1.891, 8.29], TX 7049 [0.7175, 7.28]) differs from the percentile by skew. So the percentile interval needs no transform; the shifted log is needed only if one reports a symmetric-in-log interval where the linear interval would cross 0 (TX 7049). Source: results/{ny_bootstrap_scarcity_iso,texas2k_bootstrap_scarcity_iso_fs6000}/summary.md and replicates_tail.parquet.

## 7. l.1225 TX tail indices
Source: results/tailfront_fits/zone_fits.parquet (ercot, skewt, joint ML fit; nu = exp(th2)+2, g = th3, standardised by Jones-Faddy; error = actual - ISO forecast, MW). Left tail index 2a = 1/(1/nu - g/2), right 2b = 1/(1/nu + g/2); left = negative errors (actual below forecast); the JF density falls as |y|^-(2a+1) on the left (notes/lmp_sensitivity.tex l.816).
| zone | nu | g | left index | right index |
|---|---|---|---|---|
| COAST | 3.945 | -0.179 | 2.917 | 6.095 |
| EAST | 4.518 | -0.078 | 3.839 | 5.488 |
| NCENT | 3.684 | -0.111 | 3.060 | 4.628 |
| SCENT | 4.325 | -0.109 | 3.502 | 5.654 |
(SOUTH 4.861/10.29, NORTH 8.455/14.37, WEST 12.32/14.51, FWEST 28.3/40.4.) All left indices exceed 2, so the variance is finite and sd matching is valid; the fourth moment is infinite, which matters only for kurtosis matching and moment checks (it was the cause of the family_paired sd miss from truncation at |z| <= 7.5, discussion_log 12-19). The excess E[(lambda-c)+] at the evening-peak buses depends on high prices, i.e. positive net-load errors, the right tail (indices 4.6 to 6.1, all > 4), if net load = forecast + error with positive error raising load (assumed from the sign convention, not traced in the code here). So the excess is not affected; the left tail can matter for the lower-price statistics (E[lambda], floor of the price distribution), whose weight is a finite-variance quantity.

## 8. l.1169 cost comparison at equal solves
What it was: notes/grids/is_tx.tex and is_ny.tex compare importance sampling against plain MC in solves (not seconds, because times were inflated by contention; scan 2054 solves about 0.2% of the 1e6 plain solves), and results/is_cost_comparison is the 118-bus P(shed) version (not for the paper). Those runs had face LPs; the reserve-curve runs have none (0 dual-face LP solves) and have no plain-versus-IS run at theta0 with a reserve curve.
Rebuilt, from nested.parquet (item8.py, item8.parquet): at equal inner solves per draw, variance of the inner estimate Qbar under plain sampling (V_plain/n_inner, V_plain from nested.plain_variance_table) divided by the IS variance s2/R, stratum weights; G > 1 means IS is better at equal solves. Time per solve from the theta0 run: NY 3.73 ms, TX 32.41 ms (OPF time per sample, serial in the run summaries), so equal solves is equal time to within that.
NY (6042620 solves): E[lambda1486] 4.71, excess 4.71, P(>c) 1.08, P(shed) 22.5. TX (1316990 solves): E[lambda7049] 13.7, excess7049 13.9, excess7293 12.9, E[lambda7293] 4.73, P(7293>c) 0.50 (IS worse than plain), P(7049>c) 1.10, P(shed) 11.0. The plain variance is itself estimated from the IS-weighted second moment, so these are modelled gains, not a measured plain nested run; no se computed. T rows excluded (no per-draw plain variance saved with the same weights). The odd TX E[lambda7293] vs excess7293 gap (4.7 vs 12.9) is not explained.

## 9. Battery (item9.py, item9.parquet; draws.parquet, 2000 tracker-law draws, equal weights)
No numeric K is defined in notes/battery_examples.md (only "a fixed payment K"). The superseded outline draft used K = 50 $/MWh on NY. Holding value per MWh stored = rev_0/2 (rev = revenue of the 2 MWh / 1 MW rule, so mean of draws 66.12 = 132.23/2 matches the outline). First bus only (NY 1486, TX 7293). V0 at theta0: NY 54.73 +- 1.79, TX 201.94 +- 1.83 $/MWh; theta0 mean evening price NY 53.63, TX 198.25. Draws: NY mean 66.12, sd 18.50; TX 204.84, sd 16.11 (not corrected for inner noise); median se_j NY 2.15, TX 2.38.
Share of draws with V_j > K (hold), and flip = share whose better choice differs from the choice at theta0; flip(2 se) counts only draws whose difference from K exceeds 2 se_j on the side opposite to theta0's choice. se by bootstrap of draws (1000, seed [seed,1219,9]); inner noise of the theta0 value (se 1.8) not included.
| grid | K | choice at theta0 | share hold | flip | flip, 2 se |
|---|---|---|---|---|---|
| NY | 43.79 (0.8 V0) | hold | 0.936 +- 0.006 | 0.064 +- 0.006 | 0.044 +- 0.005 |
| NY | 49.26 (0.9 V0) | hold | 0.827 +- 0.009 | 0.173 +- 0.009 | 0.118 +- 0.007 |
| NY | 50 | hold | 0.812 +- 0.009 | 0.188 +- 0.009 | 0.133 +- 0.008 |
| NY | 53.63 (theta0 mean price) | hold | 0.726 +- 0.010 | 0.275 +- 0.010 | 0.204 +- 0.009 |
| NY | 54.73 (V0) | accept (tie) | 0.701 +- 0.010 | 0.701 | 0.601 +- 0.011 |
| NY | 60.21 (1.1 V0) | accept | 0.558 +- 0.011 | 0.558 +- 0.011 | 0.460 +- 0.012 |
| NY | 65.68 (1.2 V0) | accept | 0.438 +- 0.011 | 0.438 +- 0.011 | 0.334 +- 0.011 |
| TX | 181.75 (0.9 V0) | hold | 0.998 +- 0.001 | 0.002 +- 0.001 | 0.000 |
| TX | 198.25 (theta0 mean price) | hold | 0.621 +- 0.011 | 0.379 +- 0.011 | 0.173 +- 0.008 |
| TX | 201.94 (V0) | accept (tie) | 0.433 +- 0.011 | 0.433 | 0.269 +- 0.010 |
| TX | 222.13 (1.1 V0) | accept | 0.093 +- 0.006 | 0.093 +- 0.006 | 0.056 +- 0.005 |
| TX | 242.33 (1.2 V0) | accept | 0.035 +- 0.004 | 0.035 +- 0.004 | 0.017 +- 0.003 |
At K = V0 the choice at theta0 is a tie, so those rows are not meaningful as flips. The flip share depends strongly on K, so the paper should state K per grid (as a fraction of V0 or a dollar value).
Flip share for the threshold rule (outline l.1253), i.e. which hours the rule sells in: not definable from draws.parquet, which saves only per-draw P(none), P(spike), mean price and revenue (with se), not the chosen hours. What is definable is the hold-versus-payment flip above, and a flip in P(no hour above c) against a cutoff, which has no decision meaning. A threshold-rule flip would need the per-draw sale hours (a re-run of joint_hours that saves them).

## 10. Item 8 gains with bootstrap se, and why importance sampling loses for TX P(lambda7293 > c)

Formula. G = [sum_j W_j v_j / n_j] / [sum_j W_j s2_j / R_j]. W_j = 1/(4 n_h) is the stratum weight of outer draw j. v_j is the plain per-sample variance of the statistic at draw j (nested.plain_variance_table: m2 - Qbar^2 for E and excess; Qbar(1 - Qbar) for P). v_j / n_j is the variance of a plain inner mean using the same n_j inner solves. s2_j / R_j is the saved variance of the IS inner estimate Qbar_j (IS arm). A solve is one inner OPF solve of the nested stage (sum of n_inner: NY 6,042,620, TX 1,316,990, variant all). Scans, pilots and the 100k theta0 samples are not in nested.parquet and are not counted, so G is the gain per inner solve, not including proposal set-up. Standard errors: 300 resamples of whole outer draws within strata (seed [run seed, 1219, 10]), numerator and denominator resampled together. Code: item10_13.py, output item10.parquet.

| case | statistic | G | se |
|---|---|---|---|
| NY | E[lambda1486] | 4.71 | 0.02 |
| NY | excess E[(lambda1486 - 32.52)+] | 4.71 | 0.02 |
| NY | P(lambda1486 > 32.52) | 1.08 | 0.01 |
| NY | P(shed) | 22.5 | 0.6 |
| TX | E[lambda7049] | 13.7 | 0.8 |
| TX | excess7049 | 13.9 | 0.8 |
| TX | excess7293 | 12.9 | 0.7 |
| TX | E[lambda7293] | 4.73 | 0.17 |
| TX | P(lambda7293 > 231.18) | 0.50 | 0.006 |
| TX | P(lambda7049 > 35.71) | 1.10 | 0.01 |
| TX | P(shed) | 11.0 | 1.6 |

(The full list, including buses 1493/651/818 and 6320/7337, is in item10.parquet and the script output.)

TX 7293 weight diagnostics (150 random outer draws, inner.parquet variant "all"; lmp column checked equal to samples.parquet lmp_7293, not lmp_7049; c = 231.18 is the 0.9 quantile of the capped theta0 price, theta0 exceedance 0.1016):
- The proposal puts 37.0% of its samples above c, against 13.0% under the target (mean Qbar 0.1296). Those samples carry mean weight 0.35, the others 1.39. Mean effective sample size fraction (sum w)^2 / (n sum w^2) is 0.53.
- Per-sample IS variance of the indicator 0.171 against the plain target variance Qbar(1 - Qbar) = 0.113, so the indicator is estimated worse (variance ratio plain/IS about 0.66 on these means; G = 0.50 weights draws by the run's strata). The shift toward high load moves 37% of the mass above c, which is not what a 13% event needs (about 50% would be fine for a Bernoulli), but the weights vary a lot within both sides (ESS 0.53), and that spread, not the mean shift, is the loss.
- For the bulk part min(lambda7293, c) the per-sample IS variance is 1603 against 543 for plain at theta0 (ratio about 0.34, mean over draws, so approximate). The proposal serves the far tail (shedding, price near VOLL 5000) and is poorer in the bulk. The excess (lambda - c)+ is dominated by the far tail and wins (IS variance of Qbar 4.34 against plain 56.2, G = 12.9).
- E[lambda7293] = E[min(lambda, c)] + excess: IS variance of Qbar is 13.5 (excess alone 4.34), plain 63.9 (excess 56.2). So the bulk part min(lambda7293, c), which here has real theta-variation (sd 4.7 over draws, section 12), costs IS about 9 in variance while it costs plain only about 8, hence G falls from 12.9 to 4.7. At TX 7049 and the NY bus the min part is almost constant, so E and excess have the same G.
- These diagnostics use the 150-draw subsample and a self-normalised weight formula; the G values themselves come from the saved s2. The explanation is therefore supported by the numbers above but is not a separate estimator validation.

## 11. Sign of the error in the load (item 7)

The sampled zone errors are actual minus ISO forecast in MW (experiments/grid_cases.py:112 docstring). lmpsens/opfpool.py:33-34 builds the demand for each sample as `D = np.repeat(pd0[None], n, 0)` then `D[:, loaded] += x`, with pd0 the forecast load and x the sampled error. So load = forecast + error, and a positive error (actual above forecast) raises the load. Price spikes and shedding therefore come from the right tail (positive errors). Right tail indices (fit code: 2b = 1/uR, uR = 1/nu + g/2; lmpsens/distributions.py `_jf_ab`): COAST 6.095, EAST 5.488, NCENT 4.628, SCENT 5.654 (all above 4, so the variance and the excess integrand are finite). The left tail (2.917, 3.839, 3.060, 3.502, those at most 4) only reaches negative errors, where the load is below forecast and prices are in the flat bulk; it matters for the sd-matching only through finite variance, which holds for all indices above 2. Sign convention verified only at the load-construction line; the index-to-tail mapping is from the parametrisation recorded earlier (distributions.py ~599, notes/lmp_sensitivity.tex l.816).

## 12. NY nested sd of excess equals nested sd of E[lambda1486]: not an error

Code: item12.py. The per-draw Qbar columns of E[lambda1486] and E[(lambda1486 - 32.52)+] differ (array_equal False, max difference 32.3), so the same column was not read twice. M = E - excess = E[min(lambda, c)] has weighted mean 32.279 (c = 32.516) and a weighted variance of Qbar of 0.000 (sd over draws 0.020, corr(E, excess) = 0.9999994). Recomputed nested sd: E 16.9141, excess 16.9138 (weighted variance of Qbar 287.594 against 287.582), equal to three digits. At NY 1486 the capped price sits at or just below c for essentially all samples, so min(lambda, c) is nearly constant in theta and all theta-variation of E comes from the excess. TX rows: bus 7293 sigma_dist E 14.325, excess 14.120 (sd of M over draws 4.68, M mean 191.35, corr 0.966); bus 7049 E 12.965, excess 12.885 (sd of M 0.43, corr 0.9997). The TX columns are distinct and differ as expected. The TX nested sd of E[lambda7049] is 12.96, close to the earlier 13.0.

## 13. Between-draw share of the total variance (item 1)

Share = Var_theta(E) / (E_theta[Var(lambda|theta)] + Var_theta(E)), bootstrap of outer draws within strata (1000 resamples, seed [run seed, 1219, 13]); code item10_13.py.

| bus | Var_theta(E) | E_theta[Var] | share |
|---|---|---|---|
| NY 1486 | 286.3 ± 8.9 | 20216.5 ± 194.9 | 0.0140 ± 0.0004 |
| TX 7049 | 168.2 ± 15.4 | 20452.1 ± 671.8 | 0.0082 ± 0.0006 |

(The ratio Var_theta(E)/E_theta[Var] of section 1 is 0.0142 NY and 0.0082 TX. Variances in ($/MWh)^2.)

## 14. IS variance ratio and Student-t (l.902)

Reserve-curve model, zone-mixture importance sampling with N = 100000 samples. Variance ratio = p(1-p)/(N se^2): how many times fewer samples than plain sampling give the same se. "Equal total solves" also counts the scan solves that build the proposal (NY 7535, TX 5838). The target is P(shed).

| grid | error model | P(shed) | ratio per sample | ratio at equal total solves |
|---|---|---|---|---|
| NY | skew-t | 0.0004656 ± 3.4e-06 | 403 | 374 |
| NY | Student-t | 0.001539 ± 1.2e-05 | 107 | 99 |
| TX | skew-t | 0.000162 ± 1.2e-06 | 1125 | 1063 |
| TX | Student-t | 0.004376 ± 7.1e-05 | 8.6 | 8.1 |

- NY plain check of the Student-t: 150000 plain solves, 236 shed samples, P(shed) 0.00157 ± 0.00010 (seed 777; script /tmp/claude-1000/s/649575354611/scratchpad/plain_t.py), agreeing with the IS value within 0.4 se. There is no independent plain check on TX.
- TX Student-t has the lower gain because the proposal is built from a skew-t scan and the Student-t right tail is much heavier (COAST nu = 2.96).
- Why the Student-t gives 3.3x (NY) and 27x (TX) more shedding: both families come from the same joint ML fit file and are standardised to the fit's mean and sd (no scaling bug). The Student-t is symmetric, so it lacks the skew-t's lighter right tail, and shedding is driven by the right tail (load = forecast + error). Upper quantiles of the standardised error, TX COAST at 0.999 / 0.9999: Student-t 6.93 / 15.0, skew-t 2.60 / 3.68.
- The Student-t fits worse: lower log-likelihood in every zone (e.g. ERCOT COAST -4450 against -4294 for the skew-t). It is a worse-fitting alternative model, not a robustness band.

Sources: results/ny_is_zone/ml_t_scarcity_iso/summary.md, results/texas2k_is_zone/ml_scarcity_iso_fs6000/summary.md, results/texas2k_is_zone/ml_t_scarcity_iso_fs6000/estimates_partial.csv (run timed out in its skew-t stage; the Student-t stage is complete).

## 15. NY moderate cap 1000 (12-20)
User decision: the New York moderate cap is 1000 $/MWh (as Texas), since bus 1486 reaches 967 $/MWh without shedding. Changed in experiments/moderate_cap_stats.py (MODERATE), figures/paper_outline_drafts.py (GRIDS NY) and results/outline_fill_1219/item3.py. Texas and all VOLL values are unchanged. Sources: results/cap_sweep/ny_strata_A_ml_inner_tracker_scarcity_iso/summary.md (mean, n*), moderate_cap_draws.parquet (rerun of moderate_cap_stats --case ny), results/outline_fill_1219/item3.parquet (rerun of item3.py, same estimators and seed).
| outline line | old (cap 250) | new (cap 1000) | source |
|---|---|---|---|
| l.998 moderate cap text | 250 at NY bus 1486 | 1000 | decision |
| l.1007 Q0 / nested mean of mean price | 43.51 +- 0.14 / 45.04 +- 0.1 | 57.51 +- 0.38 / 61.74 +- 0.26 | cap_sweep summary |
| l.1094, tab:spread NY mean-price share (sd/Q0) | 6.065/43.51 = 14% | 15.93 +- 0.24 / 57.51 = 27.7% +- 0.5% (se hypot of relative ses) | cap_sweep summary |
| tab:spread_PT NY T share | 0.148 +- 0.0035 | 0.2177 +- 0.0047 (VOLL 0.230 +- 0.0049 unchanged) | item3 |
| NY T at cap: Q0, nested sd, nested mean | 144.94 +- 0.92, 21.516 +- 0.487, 137.04 | 284.96 +- 3.00, 62.022 +- 1.165, 269.20 +- 1.13 | item3 |
| NY excess E[(lam-c)+] share | 0.540 +- 0.010 (Q0 11.234, sd 6.065 +- 0.086) | 0.632 +- 0.0135 (Q0 25.226, sd 15.934 +- 0.239) | item3 |
| l.1261 n* of E[min(lam,c)] at NY moderate cap | 54.2 +- 1.5 (cap 250) | 58.1 +- 1.7 (cap 1000); VOLL 59.1 +- 1.8 | cap_sweep summary |
Unchanged: P(lambda>c) share 0.397 +- 0.0071 and P(shed), which do not depend on the cap.
Consequence for the claim at l.1091 ("roughly doubles the sd ... relative to a moderate cap"): on NY the mean-price share is now 27.7% at cap 1000 against 29% at VOLL (16.92/58.28), so it no longer doubles on NY; the T share goes 0.218 to 0.230 and the excess share 0.632 to 0.651. The doubling holds only on Texas (3.7% to 7.3%) and for the T and excess shares on Texas.
Figures regenerated: notes/fig_drafts/draft_intervals (NY moderate bars now cap 1000) and draft_exceed (VOLL-only, unchanged data). draft_family and draft_budget2 use VOLL only.

## 16. TX 7049 as primary bus (12-21)

Counterparts at Texas bus 7049 for every number the outline gives only for bus 7293 (sec:battery skipped, run on hold). Threshold rule: c = 0.9 quantile of the VOLL-capped theta0 samples; 7293: c = 231.18, 7049: c = 35.71 $/MWh (P0 = 0.0823 because of a price atom at 7049). Prices are min(lambda, VOLL = 5000), $/MWh. "Nested sd" is the sd over parameter draws net of inner noise; share = nested sd / Q0. Shares from error_table.parquet values, se by hypot of relative ses. Budget shares are plug-in shares of B^2 by group (negatives clipped to 0), no se.
NY = nested run N = results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000 (seed 20261950).

| outline line | statistic | 7293 (outline) | 7049 ± se | source |
|---|---|---|---|---|
| 200-202 | floor figure | floor_bus7293.pdf | floor_bus7049.pdf not yet made (figure task, figures/nested.py --bus 7049; no solves expected) | N |
| 251 | nugget share of P(lambda>c) budget | 55% | 15.3% (bias 66.2, spread 13.7, skew 3.5, rho 0.3, tail 1.1). The nugget exception is bus specific. Recomputed 7293 value: 54.3% | N delta.parquet |
| 968 | forecast (zero error) LMP | 183.55 | 35.20 | N summary.md |
| 994 | theta0 price level / nested mean | 196.1 ± 0.23 / 201.8 ± 0.26 | 36.76 ± 0.21 / 42.39 ± 0.21 | N error_table |
| 1007-1010 | 99.9th pct of no-shed prices at theta0 (99980 samples, 300 bootstrap) | 398.98 ± 71.37 | 148.34 ± 25.37 | texas2k_family_paired_scarcity_iso_fs6000 samples.parquet lmp_7049, item1_2 method, rng [20261950,1219,2] |
| 1101-1112 tab:spread | E[lambda] share at VOLL cap | 7.3% | 35.3% ± 1.6% (nested sd 12.97 ± 0.58) | N error_table |
| 1101-1112 tab:spread | E[lambda] share at moderate cap 1000 | 3.7% | NEEDS SOLVES (inner.parquet stores only the first-bus lmp) | cap_sweep, moderate_cap_stats |
| 1126-1136 tab:spread_PT | P(lambda>c) share, VOLL cap | (moderate cap 59.6% ± 1.4%) | 111% ± 2.3% (sd 0.0917 ± 0.0016 / Q0 0.0823) | N error_table |
| 1126-1136 tab:spread_PT | T share, VOLL cap | 31.2% ± 2.04% | 77.5% ± 3.9% (sd 53.8 ± 1.9 / Q0 69.3) | N error_table |
| 1126-1136 tab:spread_PT | moderate-cap P and T shares | 59.6%, 14.8% ± 0.49% | NEEDS SOLVES | cap_sweep |
| 1167 | B by group for E[lambda] (total) | bias 6.33, scale 3.71, skew 1.88, rho 1.27, nugget 0.534, tail <1.1; total 7.74 ± 0.99 | bias 5.8 ± 0.93, spread 2.36 ± 0.8, skew 0.084 ± 8.2, rho 1.02 ± 0.19, nugget B^2 -0.064 ± 0.33 (B < 0.77), tail B^2 -0.99 ± 1.4 (B < 1.35); total 6.26 ± 0.93 | N summary.md |
| 1171, 1175 | mean shift (nested mean minus theta0) | 5.65 ± 0.35 | 5.63 ± 0.29 | N error_table |
| 1193-1196 tab:nested | rows | (7293 rows) | rows in error_table.parquet/.md: E 36.76 / 42.39, sd 12.97 ± 0.58, B 6.26 ± 0.93; P 0.0823 / 0.1298, sd 0.0917 ± 0.0016, B 0.1022 ± 0.0028; excess 2.77 / 8.42, sd 12.89 ± 0.61, B 5.65 ± 0.93; T 69.3 / 92.0, sd 53.8 ± 1.9, B 30.1 ± 13.5 | N error_table |
| 1260 | exceedance curve (27 thresholds) | 7293 figure | NEEDS SOLVES | cap_sweep exceed_draws |
| 1262 | n* of E[min(lambda,c)] per cap | 30.8 ± 1.8 (cap 1000), 26.8 ± 2.3 (VOLL) | NEEDS SOLVES | cap_sweep |
| 1268 | debiased tail B^2 | 0.617 ± 1.7 | -0.994 ± 1.4 (B < 1.35) | N summary.md |
| 903 | cross-group ratio, mean price | 1.057 ± 0.051 | 1.056 ± 0.046 (P 1.045 ± 0.036, excess 1.064 ± 0.053; T 1.137 ± 0.148 already in outline) | results/cross_group_effect_strata_A_ml_inner_tracker_scarcity_iso_fs6000/summary.md |
| 1340-1355 tab:family (skew-t / Johnson SU / NIG) | E[lambda] | 196 ± 0.23 / 197 ± 0.25 / 197 ± 0.2 | 36.7 ± 0.2 / 37.1 ± 0.22 / 36.6 ± 0.18 | texas2k_family_paired_scarcity_iso_fs6000/summary.md |
| 1340-1355 | P(lambda>c) | 0.1 ± 0.00095 / 0.103 / 0.102 | 0.0821 ± 0.00087 / 0.082 ± 0.00087 / 0.0813 ± 0.00086 | same |
| 1340-1355 | E[(lambda-c)+] | 4.07 ± 0.21 / 4.53 ± 0.23 / 3.89 ± 0.19 | 2.73 ± 0.2 / 3.07 ± 0.22 / 2.54 ± 0.18 | same |
| 1340-1355 | P(shed) | bus independent | same as 7293 | same |
| 1369 (\missing family scope) | data sampling E, P, excess, T | 199.5 [196.9, 203] etc. | E 36.3 [34.83, 39.3], P 0.07917 [0.05699, 0.1048], excess 2.288 [0.8476, 5.354], T 63.82 [47.92, 96.62] (bootstrap 5-95%) | results/texas2k_bootstrap_scarcity_iso_fs6000/summary.md |
| budget text (E, excess, T) | bias share of B^2 | E 66.9%, excess 75.8%, T 78.5% | E 83.5%, excess 78.4%, T 62.2%, P(shed) 59.4% (spread 32.8) | N delta.parquet |

Not computable without solves: moderate-cap (1000) shares (E, P, T), exceedance curve, n* per cap, because inner.parquet keeps only the first test bus price (7293); nested.parquet has the 7049 statistics at the VOLL cap only.
Not comparable to real data: the theta0 level 36.8 vs 196.1 at 7293. Real ERCOT data: the data sampling E interval at 7049 is [34.83, 39.3], far narrower than the nested 5-95% of 33.8 to 65.1.
