**SUPERSEDED 2026-12-08: `notes/paper_outline.tex` is the only current outline. Do not update or rely on this file.**

# Paper outline (draft, 2026-12-03)

Previous version (2026-11-17, 118-bus main result) is superseded; the main cases are now New York and Texas.

Working thesis: people who sample a fitted error distribution rarely ask how well they modeled it. Uncertainty in the distribution (its parameters and its family) has a large effect on price uncertainty, and we show how large, using measured parameter drift (tracking error from 21 years of NYISO and 9 of ERCOT forecasts).
Nested sampling is the exact reference; the local (single-point) sensitivity is the cheap estimate, adequate but not reliable against it. For lower-bounded quantities the local interval is drawn on a shifted-log scale (logit for probabilities), because a pure linear response ignores the known bound; this is one local method, not a separate route.
The comparison also says when more Monte Carlo samples are worth drawing: once sampling error is below the distribution-uncertainty interval, more samples do not help (n*).
Battery operation is the context that makes the quantities concrete (E, T, P(λ>c), P(shed)); interpreting the intervals for a battery decision belongs in a discussion section, not the main claim.

Each section: Claim, Evidence, Status (done / needs rerun / missing), Gaps. (weak) marks evidence that is thin or not yet checked against summary.md.
Two scenarios, NY and TX, demonstrate the method; never framed as one larger or harder than the other. The 5-bus example only introduces concepts, one hypothetical setting per concept; no takeaways come from it.

## 1. Introduction
- Claim: probabilistic LMP forecasts rest on an error model whose parameters drift and whose family is a choice; no prior work puts intervals on price statistics for that.
- Evidence: README literature; notes/literature.md; lit_search_*.md; transformed delta-method search (2026-12-03, title/abstract only).
- Status: needs update. Gap: literature dated Oct 2026; transformed-interval papers not read in full.

## 2. Concepts on the 5-bus example
- Claim: price is constant on regions of load error, so a statistic changes only when probability crosses region edges; parameter draws that cross an edge make a statistic nonlinear in the parameters.
- Statistics: E[λ], P(λ>c), excess E[(λ−c)+], tail mean T = E[λ | λ>c], P(shed).
- Evidence: slides 2-12 (price_regions, price_quantities, error_parameters, regions_slide, draws_slide, nstar_slide); results/pjm5_steps, results/pjm5_nested; notes §1, §4.
- Status: done for linear and nested. Missing: shifted-log interval on the 5-bus example (one figure showing all three).
- Gap: 5-bus Δ (bias 0.342 sd, spread 16%) differs from the NY/TX table; pick one stated hypothetical setting per figure.

## 3. Estimators and their validation
- Claim: pathwise gradients are zero almost everywhere; the score-function estimator gives every parameter sensitivity from the same solves and is unbiased.
- Evidence: toy_3bus (exact 1-D), pjm5_risk (28 models vs exact, max |dev| 3.57), notes §2-§5; NY E[score] 16-seed check (scratchpad scorecheck/).
- Status: done on toy and 5-bus; NY score check done and reported 12-03.
- Gap: boundary flux and rays go to an appendix or are cut (caching does not pay on NY/TX).

## 4. How far the parameters move (NYISO, ERCOT)
- Claim: bias, spread, correlation, tail weight and skew each change from year to year by more than fitting noise; the tracking error Δ sets the parameter range.
- Evidence: results/{nyiso,ercot}_{bias,spread,corr,shape}_tracking, *_params, tracking_hour; slides 14-19 (Δ table NY / TX: bias 0.30 / 0.49 sd, spread 20 / 23 %, ρ 0.11 / 0.12, 1/ν 0.060 / 0.070, skew 0.024 / 0.038).
- Status: done. (weak) slide 16-18 numbers not yet checked against summary.md.
- Zone correlation (decided 12-04): distance model in both grids, summer 16-19 fit; misfit (chi2/dof ~4.5) stated and absorbed by the overdispersion-scaled rho/nug ranges. Robustness check: NY per-pair (Higham) form gives the same price intervals within ~1 se (results/ny_nested/nested_all_T_higham).
- Correlation group (decided 12-03): rho drift plus a nug range (bus-only variance share) from the flat part of the overdispersion-scaled fit, not drift.
- Gaps: cross-parameter correlations (bias-spread −0.46, measured on 118-bus inputs) left out of the intervals; ERCOT has 8 year pairs only.

## 5. The two scenarios: New York and Texas grids
- Claim: synthetic NY (1446 loaded buses, 11 zones) and texas2k (1165, 8 zones) with skew-t errors fitted to summer hours 16-19 and a distance-decay bus correlation (ns_exp_size).
- Evidence: results/{ny,texas2k}_buscorr*, ercot_params/tail_cells*; notes sec:grids; shed 2000 (NY) / 5000 (TX), spill 30 $/MWh.
- Status: done, with open checks.
- Gaps: TX uses per-zone shapes (decided 2026-11-30, grid_cases shape_groups="zone"); NY downstate tail heavier than data beyond ~2000 MW and skew −0.55 in data vs ~0 in model; TX price level (E[λ7293] 356 $/MWh at θ0) vs ERCOT 2025 RT hub p99 142 not discussed (weak).

## 6. Main result
- NOTE 12-07: results/*/nested_all no longer exists; current runs are ny_nested/nested_all_T_corr3 and texas2k_nested/nested_all_T2 (both draw rho and eta). n* must be recomputed from them. NY P(shed) 0.0004 vs 0.00058 resolved 12-04 (0.00058 is mean - Q0).
: distribution uncertainty in price statistics (NY, TX)
- Claim: distribution uncertainty gives intervals on tail price statistics about as wide as their values; bias and spread drive them. Nested sampling is the reference; the local interval (linear, on a shifted-log scale for bounded quantities: floor c for T, 0 for excess, logit for probabilities) is the cheap estimate, and its ratio to nested measures how far a single-point sensitivity can be trusted.
- Evidence: results/{ny,texas2k}_nested/nested_all (100000 solves each; nested sd / linear B: NY E[λ1486] 2.14, P(shed) 2.20; TX E[λ7293] 2.00, P(shed) 2.08), results/{ny,texas2k}_tail_band (T), fig1_bands, fig2_nested, fig6_methods_*.
- Status (12-08): linear, nested and shifted-log/logit done for E, P(λ>c), excess, P(shed) (experiments/transformed_intervals.py); T nested done for NY (nested_all_T_corr3; mixbus_T needs a hit-ESS check), TX T from nested_all_T2, TX mixbus_T rerun waits on a decision (topic_queue).
- Second part (user 12-03): n* = Var(single sample) / sigma_dist^2 for NY/TX, with sigma_dist from local B and from deconvolved nested sd; 5-bus n* introduces it in §2. Status (12-08): done for E, P(λ>c), excess, P(shed) and T (nstar.md in nested_all_T_corr3 / nested_all_T2).
- Gaps (12-08): slide ratios 1.3 / 1.5 stale. Resolved: n* now includes T rows and subtracts inner noise; P(shed) 0.0004 vs 0.00058 explained (12-04); nested runs now draw ρ and nug.

## 7. Rare events: importance sampling for shedding
- DECIDED 12-07 (user): moves into §3 as a methods tool (shed and inner IS for T); variance ratios as supporting evidence or appendix. Cite owen2019 (ALOE) as closest prior work.
- Claim: a forecast-based scan plus a mixture proposal estimates P(shed) far cheaper than plain sampling.
- Evidence: results/{ny,texas2k}_is_prod: variance ratio at equal total solves incl. scan 232.3 ± 25.9 (NY), 13.1 ± 0.1 (TX).
- Status: done. Slides still quote older ratios (needs text update).
- Gap: NY local shedding at low total load not covered by the proposal.

## 8. Data sampling as a model-free comparison
- DECIDED 12-07 (user): data sampling is another family (the empirical distribution); resampling the record does not beat the fitted Ansatz. Merge with §9 as one family comparison.
- Claim: a two-level Dirichlet bootstrap over historical days gives an interval with no fitted model; it answers a different question from the parameter intervals.
- Evidence: results/ny_bootstrap, results/texas2k_bootstrap; slides fig6_methods_*.
- Status: done for E, P, T. Gap: excess interval goes below 0 (shifted log exists in transformed_intervals; apply it here).

## 9. Model family as an uncertainty
- Claim: distributions with the same first four moments give near equal E[λ] but very different P(shed), so the family is a separate uncertainty (discrete sensitivity, Narayan & Xiu 2011).
- Evidence: results/pjm5_family (1-D, sd 80 MW): E 34.64 skew-t vs 33.28 mixture w=0.2; P(shed) 1.72e-4 vs 4.9e-6 (w=0.3).
- Status (12-08): NY and TX family_paired done for two buses per grid; extension to four buses and the TX skew-t 268 vs 358 fit difference are open decisions.

## 10. Limits and next
- One period, DC-OPF, load errors only, summer 16-19 only; synthetic grids, not ISO clearing.
- Rare events beyond the historical record (decided 12-03): intervals cover parameter drift and family choice, not events rarer than the record shows (e.g. summer heat extremes; Winter Storm Uri is outside the summer 16-19 cell and excluded from ERCOT fits). Frequency x error-size model for storms goes to the next paper.
- n* moved to §6 (user 12-03: order of magnitude of worthwhile samples before distribution uncertainty dominates; plausible real-world answer on NY/TX zonal data).

## 11. Discussion: battery decisions
- SUPERSEDED 12-04 (log): the example is commit the MWh at a fixed K $/day vs keep it for hours 16-19 (NY 1486, N 4, b 32; K ~44 flips). The hold-vs-sell / d = 2 text below is older. battery_threshold.py reads nested_all_IS_inner (inner IS, replaced 12-04): recompute from the current runs.
- Interpret the intervals for a concrete battery decision (e.g. whether a tail price signal changes a charge/discharge choice). Context, not the main claim. Status (12-08): done on nested_all_T_corr3 (battery/summary.md); the flip claim needs rewording (topic_queue decision 4).
- DECIDED 12-03 (user): start with both examples, decide later whether to keep both. (a) Hold vs sell: excess E[(λ-c)+] = option value of holding 1 MWh (NY 1486: 1.21 ± 0.14 at θ0; distribution sd ~3.35 deconvolved, pending inner-IS rerun; nested mean − Q0 +1.54 ± 0.40). (b) Offer at c: clearing probability P(λ>c). Contrast with a θ0-only analysis (overconfident sd, value biased low by convexity). USER 12-03: make the with/without comparison explicit (assumed single distribution vs this method), possibly the punchline; include the per-sample sd as the naive proxy (sd ~44 vs distribution sd ~3.35: ratio √n*). Numbers after the inner-IS rerun. FRAMING DECIDED 12-03 (user): long-run strategy, not single day. The operator decides every hour every day and wants a strategy that wins in the long run, so the relevant uncertainty is in the expected value (distribution sd), not the per-day fluctuation (per-sample sd ~44). Per-sample sd = per-day fluctuation; n* = (per-sample sd / distribution sd)^2 = days of operation beyond which distribution uncertainty dominates.
- DECIDED 12-03 (user): no decision-loss (regret) analysis, it needs a dispatch strategy. The result is that the price distribution the decision rests on could be different. Optionally one very simple dispatch example showing a decision flip (e.g. hold 1 MWh if excess E[(λ−c)+] > a fixed per-MWh cost d; any d inside the excess interval flips the choice across draws). Long run: distribution error in the expected-value estimate averages only if parameter errors decorrelate (bias tracker window ~14-30 days; decorrelation time unmeasured); mention n* depends on that persistence.
- DISPATCH EXAMPLE (user 12-03, include): hold 1 MWh for the evening instead of selling now if excess E[(λ−c)+] > fixed cost d $/MWh (e.g. degradation). NY 1486, c 32.46: θ0 excess 1.21 ± 0.14; nested mean ~2.75, distribution sd ~3.35 (provisional). With d = 2: θ0 says sell, a sizeable share of plausible distributions says hold. Report the share of nested draws where the choice flips (from existing nested samples, no new solves; recompute after the inner-IS rerun).
- Next paper: parameters and their uncertainty for every ISO with public data.
- Before submission: rerun all calculations so every number is current.
