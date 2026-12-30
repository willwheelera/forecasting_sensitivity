# Discussion log

Outcomes of topics removed from notes/topic_queue.md.

- 2026-12-03: Evening chain 2026-11-30 closed during queue regroup (finished; results in results/{ny,texas2k}_nested/nested_all, results/{ny,texas2k}_is_prod, results/case118_allbus, results/case118_is_prod; all jobs EXIT 0 per the item)
- 2026-12-03: Paired-share (nug) runs closed during queue regroup (finished; results in results/ny_nug_paired/summary.md and results/texas2k_nug_paired/summary.md)
- 2026-12-03: 118-bus reruns under tracked model INTERRUPTED closed during queue regroup (finished via the evening chain, chain118 EXIT 0; results in results/case118_allbus/summary.md and results/case118_buses)

- 2026-12-03: "band" replaced by "interval" in all reader-facing text (tex 42/20/2, README 6, figure and summary strings; writing_guide rule added). Third interval for positive quantities DECIDED: shifted log with the floor at the known minimum (c for T, 0 for excess), logit for probabilities, reported alongside linear and nested; no second order, no ABC. Reason: rare-event probabilities are multiplicative in theta (log P ~ linear).
- 2026-12-03: Paper main cases are NY and Texas; the 118-bus result will most likely not be in the paper at all (user). Outline rewrite + queue triage started.
- 2026-12-03: n* reported as the crossover (sampling se = distribution sd); a stop point is a judgement call and not the paper's aim (user).

- 2026-12-03: NY score-mean check (80 seeds, 8e6 samples): scores have mean 0, within-run se correct; the -4.73 was one rare draw. Whether to mention it in the paper (§3, one sentence) is tentative; decide later.
- 2026-12-03: Body vs tail front, pooled NY upper tail: flat, families (skew-t, JSU, NIG) indistinguishable to q99.9. Per zone, both tails, runs this evening.
- 2026-12-03: Nested inner noise. Variance split: nested sd^2 = distribution part Var_theta Q + inner var/R. Call the deconvolved one the 'distribution sd' (not 'true sd'). Only NY shed-driven statistics need it (inner share E 29%, P(shed) 51%; TX ~1%). User: the combined total (sampling + distribution) is what a practitioner wants as their actual interval; for presenting the method, focus on the separated parts. DECIDED: inner-draw importance sampling with a defensive mixture q = a p_theta_b + (1-a) g_shed (g_shed from the theta0 scan, weights <= 1/a), not larger R; coder building it.
- 2026-12-03: Battery discussion (§11): cover both examples (hold vs sell via excess; offer via P(λ>c)); decide later whether to keep both.
- 2026-12-03: Battery framing: long-run strategy (decisions every hour every day), not a single day. Relevant uncertainty is in the expected value (distribution sd); per-sample sd is the per-day fluctuation. Default single-distribution analysis is overconfident for long-run decisions and undervalues the option (convexity).

- 2026-12-03 Long run across years: distribution uncertainty affects decisions, not realised revenue; estimate error averages over independent periods, decision loss does not. User: skip decision-loss analysis (needs a dispatch strategy); showing the decision's price distribution could differ is sufficient; include a very simple dispatch example with a decision flip if one exists.
- 2026-12-03 Dispatch example accepted for §11: hold vs sell with fixed cost d (d = 2 $/MWh at NY 1486); report share of nested draws that flip the choice.
- 2026-12-03 Inner-IS validation reported; user: run NY inner-IS nested tonight as is; P(λ>c) from the plain run.
- 2026-12-03 NY downstate tail check item closed: outcome already decided (w = tail direction; family DS on the 5-bus example done and covered; t copula unnecessary).
- 2026-12-03 TX tail mean: model T 1839 vs data 1147, P(λ>c) model .100 vs data .141. User: run the same shed-direction check on TX as NY (method consistency); asked whether it bears on tail family -> answered: it separates a shed-tail gap (error-model tail, family relevant) from a congestion gap (body/dependence, not family); also decompose T into shed / non-shed hours. Coder running.

## 2026-12-03 TX tail check (shed direction and T decomposition)
- experiments/texas_tail.py (no solves); results/texas2k_bootstrap/summary.md "Tail check and shed decomposition".
- Shed direction ≈ total load (zone weights 0.82-1.00). Shed rate agrees: data P(shed) 0.019 ± 0.007 vs model 0.0216; 63 shed hours observed vs 71.4 ± 1.5 expected.
- Shed hours carry ~98% of excess in both. Gap is non-shed congestion: P(λ>c) shed removed 0.122 ± 0.014 (data) vs 0.078 (model); T shed removed 253 ± 6 vs 272. T gap (1147 vs 1839) is dilution by more non-shed exceedances in the data.
- Conclusion: TX T / P(λ>c) gap is not a tail-family question; data cannot resolve P(shed) better than ~±35%.
- 2026-12-03: Tail-mean results topic closed (NY T agrees with data; TX gap explained by non-shed congestion, see TX tail check entry). ERCOT tail shapes topic closed (decided 2026-11-30: TX per-zone, NY shared). nested_all + bootstrap rerun topic closed (excess interval -> shifted log, decided; slide follow-ups moved to coding_queue).
- 2026-12-03: Correlation refit (user): bus-corr model refit to summer 16-19 targets for NY and TX (was pooled over seasons/blocks); compare ADOPTED vs per-pair zone factor B_AB ("pairz") by LOYO; small TX check of non-shed P(λ>c). Coder running. Decide before tonight's nested runs.
- 2026-12-03: Rare-event tail (Uri) closed: a limit in §10 for this paper; frequency x size storm model for the next paper (all-ISO, full year).

## 2026-12-03: bus-specific variance share (nug) interval
- TX paired runs (results/texas2k_nug_paired): nug 0.3 -> 0.7 moves E[l7293] +29.8+-1.9 $/MWh (~9%), P(l7293>235.74) 0.068 -> 0.143, P(shed) +0.0032+-0.0002; NY nearly nothing.
- Summer 16-19 refit: TX still flat in nug (chi2 101.8 at 0 vs 102.1 at 0.5); NY prefers 0.12 (dchi2 77 raw, ~17 after scaling for residuals ~4.5x the year se), so NY range is lower and narrower than 0.3-0.7.
- DECIDED (user): nug gets an uncertainty spread, inside a "correlation" parameter group together with rho drift, not its own row. Explain as "how much of each bus's error is local rather than shared with its zone". Range = values the fit cannot reject (chi2 profile scaled for overdispersion), not year-to-year drift; interval from paired runs at the range ends.

## 2026-12-03 Zone correlation: per grid by the same test
Constrained pairz LOYO (diff vs ADOPTED): NY Higham -0.115 (0.028) beats ADOPTED; TX every valid version worse (Higham +0.33, factor k1 +1.56, k2 +0.77).
DECIDED (user): same tests on both grids, pick what wins per grid. NY adopts the Higham per-pair zone correlation; TX keeps ADOPTED. Consistency is in the procedure, not the model form.

## 2026-12-04 Pooled correlation dropped
Pooled-hours correlation was the earlier fit, made before the summer 16-19 cell was fitted. s1619 resolves fine (NY chi2 190/42, rms residual 0.049 vs se 0.028). DECIDED (user): use s1619 only; the pooled vs s1619 comparison is not reported. In prose: "distance model" (was ADOPTED) vs "per-pair" (Higham).

## 2026-12-04 Zone correlation: distance model for both grids (reverses 12-03 NY per-pair choice)
User concern: picking the best of many forms on a small dataset is generalized overfitting; projecting an invalid per-pair B is not well justified; within-zone distance shape is not identified by zone sums.
DECIDED: distance model in NY and TX (pre-specified, valid by construction). State its misfit (chi2/dof ~4.5 both grids); it widens the parameter uncertainty via the overdispersion scaling (rho drift, nug range). Per-pair (Higham) NY runs reported as one robustness check: price intervals agree within ~1 se (E[λ1486] dist sd 5.55 vs 5.86, P(shed) 0.0023 vs 0.0024). No further kernel search (power law not tried).

## Plain inner sampling for all nested quantities (2026-12-04)
On the summer 16-19 correlation fit, inner importance sampling raised the inner sd (NY 1486: P(shed) 0.00177 vs plain 0.00126; E[λ] 3.76 vs 2.64 $/MWh) and doubled the se of the deconvolved distribution sd.
Plain sampling already resolves the distribution sd (P(shed) 0.0023 ± 0.0003, E 5.55 ± 0.66), because shedding is no longer rare (P(shed) at θ0 0.00073 vs 0.0004 on the pooled fit).
Decision (user): plain inner sampling for every quantity; importance sampling stays in §7 for P(shed) at fixed θ.

## Tail mean T: 53.3 vs 44.8 (2026-12-04)
No disagreement. T = c + E[(l-c)+]/P(l>c). Pooled fit (tail_band 12-02): 32.46 + 1.21/0.0986 = 44.8. Summer 16-19 fit (nested_all_T): 32.49 + 2.08/0.0998 = 53.3. The excess rose with the correlation fit; P(l>c) unchanged. tail_band rerun on the s1619 fit queued (NY, TX) for the local T interval and the T row of n*.

## 2026-12-04: 5-bus model-family result (framing)
User: family uncertainty is a more general form of parameter uncertainty. The paper presents it as context, not a rigorous evaluation: another source of uncertainty that can be small (Johnson SU vs skew-t: 0.19 vs 0.44 E, 0.19 vs 1.64 T>100 at bus B) or comparable to or larger than parameter uncertainty (Gaussian mixtures at matched moments: 1.0-1.9 $/MWh), and the size seems to be set by the tails. Don't overemphasize "heavy-tailed families agree".

## 2026-12-04: NY nested up/dn rerun, not needed
No rerun. The paper makes no strong symmetry claim, and the IS check at bus 1486 (up ≈ dn) is adequate support for the small one-sd shifts involved.

## 2026-12-04: interval transforms
Fixed transforms only, no curvature correction (BCa/ABC): logit for probabilities, shifted log for positive quantities, with citations. DiCiccio & Efron 1996 PDF not needed.
- Follow-up 12-04: keep Brown et al. only; drop asinh comparison (Newcombe), survival (Borgan & Liestol) and Box & Cox. Log case for positive quantities still lacks a source.

## 2026-12-04: NY score speed
Decided: tabulated JF CDF derivatives by default in grid_cases (after accuracy check), and skip tail/skew scores when not needed. User thought this was already done; it was only in the 118-bus path. Task in coding_queue.md.

## 2026-12-04 queue cleanup
- Bus-corr s1619 refit item removed: already decided (use s1619 only, see entry above).
- IS variance ratio: slides no longer quote /185 (ratio now from figures.grids.is_demo); revised values stay in results/{ny,texas2k}_is_prod/summary.md (NY 237.0 ± 26.4, TX 13.4 ± 0.1).
- Bus-correlation papers verified (CrossRef / arXiv API) and handed to user for Zotero: Lambert, Hamrouche & de Vilmarest 2023 doi:10.1038/s41598-023-42488-1; Sevlian & Rajagopal 2018 doi:10.1016/j.ijepes.2017.10.032; Triebe et al. 2025 arXiv:2510.14983.

- 2026-12-04 Battery example reframed (user): sell now at a known price vs sell later; no holding cost. "Hurdle" rejected as a word.

## 2026-12-04 TX bus-specific share interval (s1619)
- Paired runs at the s1619 range ends (results/texas2k_nug_paired_s1619, n 3e5/arm): share 0.01 / 0.5 / 0.93 gives E[λ7293] 291 / 310 / 343, P(λ7293>234.97) 0.027 / 0.100 / 0.222, P(shed) 0.0130 / 0.0148 / 0.0214. Half the end-to-end difference: E[λ7293] 26 (bias B 162, spread 87), P(λ7293>235) 0.097 (bias 0.040, the largest group), P(shed) 0.0042 (bias 0.021). Response asymmetric (mostly from the upper end). Old "nugget" queue items closed (NY and TX paired runs done).
- DECIDED (user): report both. Show the 0.01-0.93 range as evidence the data cannot determine the share, and as an uncertain parameter that drives the tail probability; more data is the way to narrow it. User asked whether 16-19 data from the whole year would narrow it. Answer: unlikely. The all-hours, all-year fit (results/texas2k_buscorr_frac, much more data) is just as flat (0 to 0.93) for the chosen model, while the models without per-zone shared fractions pin the share near 0.97-0.99. Zone totals hardly see bus-local error, and the per-zone fraction absorbs what they do see, so the limit is identifiability from zone data rather than sample size. Narrowing it needs sub-zone load data (bus or substation level). No evening run queued.
- Follow-up (user): narrowing the share needs higher-resolution (sub-zone) data, not just more data. Model comparison recalled for the write-up (s1619): chosen per-zone-fraction model beats the 2-parameter distance+share model in sample (chi2/dof 4.6 vs 7.7) and on held-out years (1.73 vs 2.06, diff 0.33 +- 0.09); ties on held-out pairs; worse on held-out zones (11.3 vs 8.8, +-1.4; expected, not used for selection). The simpler model's sharp share (0.97-0.99) comes from misfit. Resolved.

## 2026-12-04 queue pruning
- 12-01 evening-results item closed: (a) score check reported 12-03, (b) IS prod covered (see queue cleanup), (c)/(f) paired share runs done, (d) bootstrap rerun closed 12-03, (g) TX nested covered; (e) notes rewrite of sec:case118 kept as a writing item under stale numbers.
- Shed/spill cost item closed: costs set 11-30, NY/TX reruns done in the 11-30 and 12-03 chains; notes numbers go with the post-talk notes update.
- Nonparametric error model closed (user): steps 1-2 are enough for this paper; steps 3-4 (curve standardising, date weights) -> extension / next paper. Call it "data sampling", not "direct sampling". Asked whether data sampling gave similar estimates and errors: estimates agree for means and excess within the data se (~0.8 $/MWh), P(λ1493>c) does not (0.126 ± 0.012 vs 0.090); intervals measure different things (sampling error of the 21-year mean vs parameter drift), so "similar errors" is not claimed.
- Data sampling takeaway (user, 12-04): sampling the record instead of modelling the distribution buys no accuracy (estimates agree within the data's se) and is structurally worse in the tail (cannot go beyond the 21-summer record; 4 shed hours); the distribution uncertainties stay at least as big either way. Bus 1493 P(λ>c) difference to be called a "discrepancy"; check running.
- Bus 1493 discrepancy checked (12-04, ny_bootstrap/samples.parquet vs ny_nested/nested_all{,_T}/samples.parquet, data se clustered by year): the reported 0.090 vs 0.126 is a threshold artifact. Threshold 31.5013 sits inside a sub-cent price cluster (96% of model hours within 0.01 $/MWh of 31.50), so the statistic counts 31.5013 vs 31.5008. At real excursions (>= 31.51 up to 40 $/MWh), the current s1619 model vs data: 1493 z 0.1-1.8, 1486 z 0.9-2.8 (largest P(λ1486>33) 0.016 vs 0.029 ± 0.005). Data has ~1.3-1.8x more moderate (0.5-3 $/MWh) congestion hours, same sign at every level, about 2 se; the old pooled fit was ~2x low (z up to 3.8). Takeaway unchanged.
- DECIDED 12-04 (exceedance thresholds): put thresholds in price gaps, not on price clusters. Report P(λ>c) as a curve over several c, not one number. The expected excess E[(λ−c)+] = ∫_c^∞ P(λ>x) dx is continuous in c, so a threshold on a cluster barely affects it; this mainly matters for the probability. Applies to the write-up and slides.
- 12-04 battery threshold scan (results/ny_nested/nested_all_IS_inner/battery): R(c) flat at theta0 (40.0-40.2 $/day for c 33-200), energy limit never binds (spikes rare, 1 MWh in 4 h). USER: not a good example; examples must show that estimating distribution uncertainty leads to a different outcome than a fixed distribution. Draw-averaged (predictive) R(c) is also flat, best c ~50 vs 35, same within noise, but its level is 47.9 ± 3.0 vs theta0 40.2 (draws q05 32.0, q95 108). Proposed instead: a decision that depends on the revenue level, e.g. commit the MWh at a fixed K $/day vs keep it for 16-19; any K between 40.2 and ~47.9 flips.
- DECIDED 12-04: battery example for the write-up/slides = commit the MWh at a fixed K $/day vs keep it for hours 16-19 (NY 1486, N = 4, b = 32). theta0 R 40.2, draw-averaged 47.9 ± 3.0 (draws q05 32.0, q95 108); K between ~40 and ~48 (e.g. 44) flips the decision. Threshold scan dropped as an example (R(c) flat).
- 12-04 per-zone family front (NY): result reported (see topic_queue family entry). USER: low prices matter as much as high (batteries buy then); conclusion = models with different tail shapes are equally consistent with the data. USER asked: are the price quantities also the same across families? Not yet known. Proposed: paired run with common random numbers, same Gaussian-copula draws, per-bus marginal swapped skew-t -> JSU / NIG (copula unchanged), 1e5 NY solves per family (~10 min each).

## 2026-12-04: grids-section figures
DECIDED (user): make P(shed | s) along the common mode with probit fit (NY, TX), and the bias interval vs the degenerate-price (lmp up/dn) gap at TX bus 7293. Skip the IS weight histogram (one number in text). s = standardised total-load error score z.v, v = sd/sqrt(sd'R sd), s ~ N(0,1).

## 2026-12-04: shifted log scope
Shifted log only for quantities with a known lower bound (T: c, excess: 0; logit for P). E[λ] keeps the linear interval: no natural floor, and a floor chosen because it matches nested would be a fit, not a justification (user). TX 7293 illustration with floor 0 (127-1002 vs linear -12-725, nested 207-1205) is not to be used.

## 2026-12-04: NY family-swap paired result
Paired diffs vs per-zone skew-t at bus 1486: JSU/NIG E[λ] +0.27/+0.19 $/MWh, upper excess +12%/+8%, P(shed) +0.00011/+0.00007; ~20x smaller than the nested parameter sd of the excess (5.55); shared vs per-zone shape (-0.39 ± 0.06) matters more. Likely conclusion (user): the distribution family is not that important; any of them captures the big effects adequately. TX run tonight anyway (prep by coder now).

## 2026-12-04: IS misses low-total-load shedding (NY)
Plain skew-t 1e6: 5 of 282 shed hits at s < 2.75 (1.8% of P(shed), ~5e-6); IS skew-t gives ~0 weight there; missing mass > IS se (3.4e-6). User: the proposal was naive for the actual data; takeaway that IS cannot focus on total load alone. Try to devise a proposal that covers these events; if too complicated, state plain sampling is more reliable though costlier for detecting some shedding.

## 2026-12-04: cross-parameter correlations
Reported: tracking-error correlations (target ii, zones pooled) bias–log s ~0 NY (+0.05) / +0.21 TX; log s–1/ν −0.46 NY / −0.38 TX (the one clear one); bias–1/ν −0.20 NY. The 118-bus −0.46 bias–spread was for slow movements, not tracking errors. Nested draws treat groups as independent. DECIDED (user): measure the effect via the linear cross term (coder running).

## 2026-12-04: zone-direction IS proposal
Reported: adding one zone-total direction per zone (placed by per-zone scan) fixes NY low-total-load shedding miss (s<2.75 share 0.67% vs plain 1.8%, old IS 2.8e-11); NY 3.01e-4 ± 7e-6 vs plain 2.82e-4 ± 1.7e-5; TX unchanged 0.021; variance cost 1.3x NY, 1.9x TX. Causes of NY low-s sheds: 262 system shortage via zone mix, 14 line 800-818, 6 local bus 1408.
DECIDED (user): adopt as default; add pilot run (~5-10% of samples, reused in final estimate) to set zone weights by hit responsibility with a floor. On-the-fly (sequential/Bayesian) weight updates exist but not needed here. Find a reference for adaptive IS (lit-search running).
- 2026-12-04: 'base case' renamed 'the 5-bus example' in notes, slides and pjm5 scripts; editor fixes applied (rays caption now 'a separate DC-OPF example').
- 2026-12-04: NY nested_bias rerun dropped (user: not needed now); outdated pooled-fit run results/ny_nested/nested_bias deleted to avoid confusion (user: remove outdated results). tail_band.py default --tag -> nested_all_T.
- 2026-12-04: TX nested_bias (pooled fit) superseded: slide and fig7_degenerate_gap switch to nested_all; bias-only vs all-groups comparison dropped for NY/TX (user). Deleted results/texas2k_nested/nested_bias (only slides_user.tex:305 source comment still names it).

- 2026-12-04: TX grid slide title is now "The linear interval understates the spread" (user approved). Slide titles should state the finding, not name the grid; the nested sd is about 2x the linear B in both NY and TX.
- 2026-12-04: Cross-group correlation: user chose to rerun the NY nested run with the spread–tail (log s, 1/ν) estimation errors drawn jointly (r = −0.46), rather than only report the linear check. TX is unchanged (its rise is borderline).
- 2026-12-05: NY nested correlates spread–tail (z −4.8) and bias–tail (z −2.2); the other three pairs (|z| ≤ 1.3) stay independent. Rerun tag nested_all_T_corr2.
- 2026-12-05: Correlated draws (spread–tail, bias–tail) are the main NY nested run (results/ny_nested/nested_all_T_corr2); the independent run is a one-line comparison. Effect on NY nested sd is about −10%.
- 2026-12-05: Present nested and linear spreads side by side as values, not as nested/linear ratios (user: linear is not a reference method; we present both). Ratio figure (grids fig2) and ratio columns to be replaced.
- 2026-12-05: Nested draws must include rho (zone-correlation strength) and nug (bus-level nugget) for consistency with the linear interval (user). Their omission had no principled reason; the nested code only varied bias, spread, tail, skew.
- 2026-12-05: Nested draws take nug uniformly over its equal-fit range (NY [0.01, 0.30], TX [0.01, 0.93]) (user). For consistency the linear interval uses the uniform sd, range/sqrt(12). rho drawn normal with its Fisher-z se.
- 2026-12-05: The nugget is written η (eta) in the notes and slides (user).

- 2026-12-05: Delta method for the nested variance of T from the nested (E[(l-c)+], P) covariance tested on the R=1000 reruns: TX 2148 vs direct 1752 (7293), 689 vs 400 (7049); NY 45.7 vs 47.5, 43.1 vs 36.4. Fails when P varies widely across draws (sd/mean 0.74-0.96 TX). DECIDED (user): dropped as a general tool, since it doesn't work in all cases.
- 2026-12-06 Tail mean T: user agreed to inner importance sampling (defensive mixture) for the T runs instead of k-based rules; coder extending inner_is_draw to target lambda > c and to work with rho/nug draws. User felt 50/50 mixture may oversample tails; alpha sweep: alpha 0.8 keeps body-mean cost ~1 and cuts T noise 3-10x; coder compares 0.5 vs 0.8 on OPF.
- 2026-12-06 Inner IS for T: user rejects estimating a single best price direction (price is not one direction); proposed shifting random groups of directions instead. Synthetic test run.
- 2026-12-06 Scan-placed mixture on each draw's own model (single buses, total, zones; alpha 0.5, component scale 0.5 s_b): unbiased within se at d 10-1000 when all events lie along listed directions; an uncovered difference event gives nested variance ~1.2x exact.
- 2026-12-06 Adding a component along the uncovered event's direction (stand-in for a line's PTDF row) removes the ~1.2x excess: nested/exact 0.93-1.08 (alpha 0.5, d 10-1000).
- 2026-12-06 Mixture with 60 extra event-free components (d 100): nested/exact 0.99 ± 0.04, noise 0.27 vs 0.22 of plain; many line components cost little.
- 2026-12-06: scan-placed mixture inner IS on OPF (mix_a05, B100 R100, alpha 0.5): NY T agrees with plain R=1000 within 1 se, T noise 0.14-0.26 of plain; TX 7049 +53+-22, TX 7293 +461+-147 driven by rare shedding samples (~10000 $/MWh) in 9 draws that plain R=1000 never hit. Unresolved which side is right.
- 2026-12-06: plain R=1e4 check on 9 TX draws (bus 7293): shedding is real at ~1e-3 (78 hits vs 95.6 predicted by IS); plain R=1000 misses it (T 242 vs 464+-36), IS overshoots on these draws (1161+-211) because P(lambda>c) is badly underestimated in a few draws (draw 64: 0.0003 vs 0.033).
- 2026-12-07: draw 64 diagnostic: mixture centres placed for the any-bus event (mostly 7049), 1-2 sd off the 7293 crossing either way; 0.5 sd components cannot bridge that, so nothing lands just above c; draw 76 works only through the defensive half.

## 2026-12-07: mixture inner IS v2 (per-bus placement, wider, one-sided)
- Synthetic d 100 with N(0,1) sd placement error: no setting unbiased; best symmetric SC 1 (nested/exact 1.20 ± .06), one-sided SC 1 m 1 (1.35 ± .07), current SC 0.5 (1.52 ± .07). Without error all near 1 except one-sided SC 0.5 m 1.
- TX bus 7293, per-bus placement, R 1000: draws 64 and 76 within 2 se of plain R=1e4 for all settings (draw 64 old placement gave 6563). Per-bus placement is the fix; component shape matters little on TX. R 100 too few hits.
- Report: scratchpad 87f7759d/mix_v2.md.

## 2026-12-07: what sets moderate prices at TX 7293
- Plain draws 64/76 re-solved with duals (33,253 solves): lambda in (c, 3000] is a price plateau at about 235-251 $/MWh just above c = 234.97, set by line 3953 (97% of congestion) with 3952 binding and 3362 not.
- The regime is entered 0.5-1 sd along a bundle of correlated directions (3953-, 4144-, 3952-, north-central zone); the theta0 one-direction scan puts the crossing at 2.64 sd, too far out. Not rare (P 0.03-0.09 per draw).
- User: bisection to order 0.3 sd (about 4 steps) is enough; IS must be robust and pay for itself against long plain runs.
- Report: scratchpad 87f7759d/moddiag.md.

## 2026-12-07: offline widening check at TX 7293 (draws 64, 76)
From the plain R = 1e4 samples, with 0 new solves (scratchpad 87f7759d/widen.md).
Widening the latent along a learned direction (s 1.5/2/3, alpha 0.5/0.8) does not pay:
- The P-hat(lambda > c) variance ratio to plain is at best 0.87-0.95 (s 1.5, alpha 0.8, one mean-shift direction).
- The line3953- and line3952- directions give 1.03-1.39.
- T-hat without shed gives 0.98-1.3.
- Moderate hits per R = 100 rise 30-50% at most.
- Per-regime directions are no better than one direction. Draw 64 has one regime and draw 76 has two. Cross-draw transfer behaves the same as learning on the draw's own half.
- A learned direction captures only about 0.35 of the moderate-hit mean shift, so the moderate region is spread over many directions, not along one.
Reading: at P about 0.03-0.09 the moderate range is not rare, and the plain part of the mixture already samples it about as well as any one-direction component can. Proposed next: give the plain part more weight (alpha about 0.8) and aim the components only at shed.

## 2026-12-07: shed-only components fail through the denominator (synthetic two-tier model)
Report: scratchpad 87f7759d/shedonly.md.
Setup: d 100; a diffuse moderate tier with P 0.05, and a rare line tier with P 1e-3 and lambda 10-30 c; exact T by quadrature.
Results:
- alpha 0.8/0.9, components aimed only at the rare tier: nested/exact 830-1230 at R 100 and 155-183 at R 1000; bias +15 sd and +3 sd of T.
- Control (alpha 0.5, components at the lambda > c crossing): 1.03 ± 0.18 / 2.47 ± 0.53 at R 100 (E 0/1), and 0.88 ± 0.10 / 0.96 ± 0.06 at R 1000.
Cause: in draws with small P, the plain part sees no moderate sample, but a component sample in the rare tier still counts. T-hat is then a weighted mean of rare-tier prices (thousands, against a true T of about 240), the same mechanism as TX draw 64 (6563).
With the true P in the denominator, shed-only has the lowest error (rmse 10.5 vs control 23.3 vs plain 81.3 $/MWh). It estimates the numerator best, so the denominator is what fails.
TX Step B was not run.
Code: mix_event, plus mix_proposal options scan_iters, shed_event and lam_shed (defaults unchanged); test added; 69 passed.
DECIDED 12-07 (user): drop the shed-only design and go back to the current design (alpha 0.5, per-bus components placed at the lambda > c crossing).
DECIDED 12-07 (user): T runs use inner importance sampling (current design) at R = 1000 per draw; R = 100 dropped for T (its per-draw noise estimate fails when about one effective sample lies above c).
DECIDED 12-07 (user): the price buses share the base samples (alpha R per draw from p_b); each bus adds its own component samples; every bus uses all samples with deterministic-mixture weights. Other buses' samples could get less weight later if bounding the weights matters with many buses. For now keep the two case buses per grid (NY 1486, 1493; TX 7293, 7049); extend later if needed. User asked to verify the bus choice by ranking all buses by price susceptibility at the forecast point / theta0 (running).
12-07 bus ranking (scratchpad 87f7759d/busrank/busrank.md; plain n = 1e4 per grid at theta0, seed [20270310, grid], ~1e4 solves each): TX 7293 ranks 1st of 1878 price groups on every metric (mean +126 ± 10, T(q90) 1377 ± 93 $/MWh); 7049 ranks 1055-1542; next are 7337, 6320, 7424, 6122 (T 750-830, se ~60). NY: 1486 5th and 1493 44th of 1154 on mean, sd and T, but the top 50 are within one se (mean shift 2.5-2.8 ± 0.65 $/MWh, driven by shedding at P 0.001 that raises all prices together); q90/q99 metrics reflect ordinary load response and are small (< 4 $/MWh). Reported 12-07; question: replace TX 7049?
DECIDED 12-07 (user): keep TX 7049 as the ordinary-bus contrast; add 7337 and 6320 as further high-susceptibility TX buses (four TX price buses; NY unchanged). Shared-base coder told (n_j = 500 per bus, N = 2500 per draw for TX).
12-07 low-price check (busrank full_texas2k.npz, same 1e4 samples): 7049 never goes below 25.6 $/MWh (lf 35.2; q0.01 - lf = -6.1, P(<0) = 0 in 1e4), so it has no low-price susceptibility. 7337 is susceptible both ways: q0.01 - lf = -72 $/MWh (rank 1 of 1878), P(<0) 0.011.
DECIDED 12-07 (user): four NY price buses too, for symmetry with TX. Claude chose 651 and 818 alongside 1486, 1493: the NY buses top on mean rise / tail mean (651, 529, 858, 530) are near duplicates of 1486 (shed-free price corr 0.993-1.000; 651 and 529 identical in corr), so Claude took 651 (top on mean and tail mean) and 818 (top on 0.9/0.99 quantile rise, forecast price 20.8 $/MWh; a different behaviour) instead of the next two. Shared-base coder told.

- 12-07: Shared-base sampler (mix_bus) validated (synthetic nested/exact 0.92-0.97; TX draws 64/76 within 2 se of plain R 1e4) and code-reviewed. User approved the TX and NY full T runs (B 100, R 1000) for the evening of 12-07.
- 12-07: TX mix_bus smoke run (pre-fix code, B 5, R 100) completed: 1300 s, peak 2.2 GB. User: evening jobs go only through notes/job_queue.md, no self-timed launch scripts.

## 2026-12-07: paper status reassessment
- DECIDED (user): importance sampling is a tool for the methods section, not a contribution (well established; effort does not set page count). Claude found no gap it fills: ingredients are defensive mixtures (Hesterberg 1995, Owen & Zhou 2000), deterministic-mixture weights (Veach & Guibas 1995, Elvira 2019), and one component per failure direction, as in ALOE (owen2019, union of halfspaces, Gaussian; abstract-level only). Cite owen2019 as the closest prior work.
- DECIDED (user): data sampling is a different distribution family (the empirical one). The hypothesis that resampling the record beats a fitted Ansatz is not borne out (consistent with 12-04 takeaway). It belongs with the family comparison, not as its own question.
- 2026-12-07: Queue pruned (user): removed the DROP items of notes/queue_triage.md (2026-12-07): 22 topic_queue entries plus the 118-bus archive section, and 3 coding_queue entries (IS ratios on pooled fit, nug range, Higham). Reasons per item are in queue_triage.md section 4. Backups in session scratchpad.

## 2026-12-08: topic queue checked against results and reorganized (user request)
Resolved and removed from the queue:
- Shifted-log / logit intervals implemented (experiments/transformed_intervals.py, results/transformed_intervals/summary.md, incl. cost table).
- Exceedance curves computed (results/exceedance_curves/summary.md); write-up and slides still to do (task).
- Battery recomputed on nested_all_T_corr3 (results/ny_nested/nested_all_T_corr3/battery/summary.md): theta0 best c 34.99, V0 40.17 ± 0.68, draw mean 45.80 ± 2.26, share keep 0.44; flip share 0.420, 39 of 42 within 2 inner se.
- n* recomputed on corr3 (NY) / T2 (TX) with T rows (nstar.md): NY T1486 145 [74.7, 456] (not clearly > 0), T1493 248; TX T7293 24.1, T7049 111.
- rho and nug draws are now in the nested runs.
- NY P(shed) 0.0004 vs 0.00058 (12-04: 'mean - Q0' column); NY score check reported 12-03.
- TX skew-t family arm: not a bug, real shape effect (12-07).
- T rows dropping k = 0 draws: superseded by the 12-07 decision to use inner IS for T (NY mixbus_T 0 of 100 dropped; TX nested_all_T2 T7049 1 of 100).
- Cross-group effect: NY correlated draws adopted as the main run (12-05); verified ratios reported 12-05. TX pair check left as a decision.
- Outer IS comparison, stratified production run, bimodal check, inner IS sizing and targeting, noise correction, production prep and its code review: all reported 12-07/12-08; the IS_R300top run waits in job_queue.md.
- owen2019 summary exists (papers/owen2019_summary.md), cited in literature.md and paper_outline.tex.
- DECIDED 12-07/08 (user; written down 12-08 after Claude proposed the opposite): production nested runs use many stratified outer draws and few inner samples with inner IS, R sized by a target (inner sd about 0.1 sigma_dist; NY about 180). Plain sampling only in small validation tests. Supersedes "R = 1000 per draw" for T runs (12-07). The TX mixbus_T job (B 100, R 1000) and the TX is_prod plain 1e6 stage in job_queue.md are stale and must be resized.
- 12-08: notes/paper_outline.md retired (header says superseded); notes/paper_outline.tex is the only outline, status lines updated to 12-08.

## 2026-12-08: where the Texas price ties come from
4000 plain theta0 skew-t draws (seed 20262850, script tie_mechanism.py in the session scratchpad), 50 shedding samples, face LPs at 7293 and 7049.
- 7293: 48 of 50 shedding samples tied, every one with 7293 fully shed (shed = bus load; never partly shed). lambda_dn = VOLL 5000 exactly; lambda_up 5113-10072 (median 9143), gap median 4143 $/MWh. Gurobi's LMP equalled lambda_up in all 48.
- 7049: no real ties (max gap 0.01 $/MWh).
- So the ties come from the cap shed <= bus load, not from the flat VOLL. A VOLL slope would not split them unless steep enough to stop full shedding at the bus (which changes the tail being estimated). The user asked about a slope; the check says no.

## 2026-12-08: review fixes on inner-IS-in-workers refactor done
ctx shipped once per worker via temp pickle; shape table cached; pool-vs-serial exact-equality test added; validation test uses noise_check thetas and se-unit bias bounds (pooled z 3.1/4.7 = expected O(1/R) ratio bias); scan_dirs skips infinite event rows. 536 passed + slow passed. B=3 rerun: NY bit-identical, TX identical up to ~1e-10 face-LP noise. Report: session scratchpad is_workers_fix.md.

## 2026-12-08: DECIDED, price capped at VOLL
User: all statistics use min(lambda, VOLL). Unique at any bus with shedding (lambda = VOLL + e, e >= 0), equals lambda_dn. Raw LMP kept in sample files; face LPs off by default (code kept for checks). ERCOT HCAP 5000 $/MWh: 16 TAC 25.509 (Cornell LII copy), ERCOT market notice M-A120721-01 (2021 amendment, effective 2022-01-01); checked from search snippets only. Coder implementing + surveying which results change (scratchpad cap_survey.md). paper_outline.tex and lmp_sensitivity.tex (model section) updated.

## 2026-12-08: VOLL cap implemented
Coder done; numbers and survey in topic_queue item 00 and notes/cap_survey.md. Code review pending.

## 2026-12-08 (evening): NY IS_R300top done; paper uses IS with caps
NY stratified run with inner IS (strata_IS_R300top.md, capped at VOLL 2000): E[V] 44.66 ± 0.21, sigma_dist 17.29 ± 0.53, P(V>60) 0.1147 ± 0.0041, q95 77.4 ± 1.4 $/day per MWh, 601788 solves. User: the plain R = 250 reference is probably the one that is wrong (its P(V>60) 0.209 disagrees with both stratified runs); paper results come from importance sampling with the price cap. Claude to resize and run the TX nested (mixbus_T) and TX is_prod (s1619) jobs.

## 2026-12-09 morning
- TX nested plain run mixbus_T_B2000 done (3.0M solves). Stratification check: fitted u (81% bias, 15% spread) explains 49-58% of outer variance with 4 strata. Design A chosen (R per stratum 50/50/100/500, Neyman, ~2000 draws): meets se targets at 1.4M solves; per-stratum R as in NY. The 0.1 sigma_dist inner-sd target for T dropped (se targets govern). User: easy calls like this should be made without waiting.

- 2026-12-09: NY nested precision. corr3 (100 draws) gives n* se ~30% (e.g. 111 +- 35) vs Texas B2000 ~7%. Decision: outline uses capped corr3 for now; queue a 2000-draw NY run matching mixbus_T_B2000 (job_queue.md).
- 2026-12-09: tab:nstar dropped from the outline; linear-B n*(a) not needed. n* only from nested (tab:prop_nstar).
- 2026-12-09: Battery reversal kept, both forms (K = 50 example and the P(V>K) curve), in the discussion section only, not the introduction. Reversal is real: at K = 50, 0.216 +- 0.005 of draws favour keeping (0.147 clearly); inner se ~1 vs sigma_dist 17.3.
- 2026-12-09: Family comparison computed for all four price buses per grid (user: data on hand for four, paper may show two). Same seeds as the two-bus run.
- 2026-12-09: 5-bus steps figure (fig:steps, fig1_steps.pdf) removed from the outline; its Delta mismatch with tab:delta is moot.
- 2026-12-09: family_paired extended to four buses; output in *_family_paired_four (same seeds, superset of the two-bus run), which becomes the family source once TX finishes.
- 2026-12-09: Texas nested draws to use correlated same-zone parameter-group errors like New York (user: same calculation on both grids as far as possible). Job queue to be consolidated so each TX rerun carries all pending changes at once.
- 2026-12-09: DECIDED (user): general methods out of case-named files (case118_nested.py).
- 2026-12-09: DECIDED (user): skew-t = joint ML fit of all parameters (tail-front), used everywhere; moment matching only for explicit Gaussian comparisons; supersedes theta0/tail_cells.
- 2026-12-09: Decided (Claude, easy call): stratum inner sizes R_h re-derived on each grid from its own new plain run, by the rule used for TX 12-09 (not copied from TX); thresholds c re-derived from the new ML centre by the same quantile rules.
- 2026-12-09: DECIDED (user): NY skew-t = per-zone ML fits, matching Texas; no shared shape.
- 2026-12-09: Decided (Claude, easy calls): experiments/size_strata.py applies the TX 12-09 design-A rule to a plain run with no solves (R_h = largest over E[λ], P(shed) rows of median_h(s2)/(0.1 sigma_dist)^2, at least 50, rounded up to a multiple of 4 for the half-sample T; n the smallest of 2000/3000/4000 meeting se(E)/E <= 2% and se(sigma)/sigma <= 5%, else 4000 with a warning; rows with sigma_dist^2 <= 0 carry no target; seed and family read from the plain run's summary.md); nested.py --R-strata-from reads its strata_sizing.json; chains A and B in job_queue.md run plain -> cross term -> resummarize -> size_strata -> strata as one line. Family t now its own Student-t joint ML fit (zone_fits.py, g = 0), not the skew-t fit with g set to 0. The ML fit loc scales like the bias: fit_mean_i = loc_z bias_scale_z, so the zone-total mean shift is (b_z + loc_z) zone sd (before: loc_z per bus, overstating it by sum sd_i / zone sd).
- Topic queue 12-09: TX tail-mean run, TX is_prod on s1619 and TX cross-group pairs were closed. They are replaced by the ML-fit chains A and B (TX corr pairs now log_s:inv_nu,bias:inv_nu, as on NY). The strata timeouts were raised to 6 h (TX) and 8 h (NY), and size_strata now checks the predicted time.
- 2026-12-09: DECIDED (user): size_strata stops the chain before the strata step if any R_h exceeds the plain run's R0 (600), naming the driving row; decide the design in the morning.
- 2026-12-09: Strata time limits set to 3.5 h on both grids (user: 6 h and 8 h too long; expected about 2 h each). size_strata's time check cuts n if the prediction exceeds 0.8 of that.

## 2026-12-10

Results review: the paper uses the stratified nested runs (strata_A_ml) on both grids (user decision). NY strata took 2x the solves of plain because size_strata sized R_h to the se(sd)/sd target on E[λ818], whose nested sd (0.52 $/MWh) is small next to its inner noise; user approved R_h > R0 on 12-09.
T7293 (Texas, c = 235.42 $/MWh): the strata nested sd 1280 vs plain 1040 comes from the inner-variance subtraction, not a mean bias. In strata 0 and 1 (R_h = 52) the delta-method mean(s2_b)/R is 101e3 and 209e3 $^2/MWh^2 against 512e3 and 495e3 from the half samples, var(T_h1 - T_h2)/4, so inner noise stays in the nested sd. Replacing s2_b/R by the half-sample variance gives 1078 (raw T) and 1201 (half-sample corrected T) against plain 1040.

2026-12-10: §4 (Parameter drift, sec:main) table decided: Q0, nested mean ± se and fixed-θ0 se at equal solves (statistical error, goes to zero), nested sd (floor from distribution uncertainty), local B (no ratio of nested sd to B); builder experiments.nested.error_table.

2026-12-10: User placed the floor figures beside Fig 3 (prop_floor) for now; the design is not final. User on Texas: that much distribution uncertainty is not very useful. In practice cells would be aggregated more to get a more consistent, representative distribution, so how much uncertainty goes into the distribution and how much into the sampling is a somewhat arbitrary choice. This is why the combined nested statistical error is also useful to show.
2026-12-10: "combined nested statistical error" = se of the parameter-averaged mean (orange dashed in the floor figures). With more aggregated cells, the distribution part (s_theta) would shrink; the dashed se is the quantity to show alongside.
2026-12-10: no "headline" choice needed: the table shows Q0 and the parameter-averaged mean side by side; their difference is itself a result (paper point: a fixed distribution gives different results than accounting for its uncertainty).

## 2026-12-10 Battery example: independent hours invalid
- §5's V = qT + (1-q)b assumes independent hours; the hourly error autocorrelation (0.93) makes this invalid for the 1 MWh threshold example (no-sale chance 0.32 independent vs 0.75 perfectly correlated at P = 1/4).
- Under independent identical hours the first-exceedance price is distributed as lambda given lambda > c0, so T itself is not biased; the problem is correlation and drift across hours.
- Decision: catalog several examples in notes/battery_examples.md and choose at the end. Candidates: 1 MWh threshold (needs joint sampling), 4-hour fixed window, 2 MWh in two hours above c0, single hour.

## 2026-12-11
- User: nested mean vs a single fit differ; the important comparison is pooling over years for summer 16-19 (also askable over all hours and seasons). Cell size trades data per distribution against how customised the distribution is to the cell; user calls this a manifestation of the uncertainty principle. Check started: raw pooled skew-t per zone, plain run, vs Q0 and nested mean.
- Raw pooled fit vs nested (TX, results/texas2k_rawpool): raw pooled skew-t raises E[λ] 25-35 $/MWh over Q0 vs nested − Q0 75-98; discussed with user.
- Conclusion (user): dividing data into cells and nesting does not in general replicate sampling from a single fit to the whole data. Steps: (1) nesting over cell fits θ_k is exactly sampling the mixture of the cell fits, for any expectation (mean, Var λ, P(λ>c)); (2) a single family fit to pooled data matches that mixture only if the family contains it (Gaussian bias spread: yes; scale/tail spread: no, shortfall second order in the spread like the effect itself); (3) raw spread of fitted θ_k includes fitting noise, so it overstates the mixture; (4) our π is tracking error, which differs from the empirical cell spread. User: cells do differ (evidence collected), so the cell model is likely better; parameter uncertainty must be estimated even with all data. No rerun on the same footing (user declined).
- User decided §8 drops the threshold reversal: the optimum is flat, so a wrong c costs only second order, and 40 of 42 flips are within 2 inner se. The decision example becomes commit at K vs keep on TX bus 7293, because NY bus 1486 flips are marginal (8 of 36 more than 2 inner se). It needs the rerun queued in job_queue.md (TX strata_A_ml_inner).
- Item 5: c differed because the bootstrap defaulted to older nested runs and an uncapped quantile (stale, no good reason). User: use the same c. Now one source, grid_cases.CENTRE_TAG/centre_thresholds, read by family_paired, ny_bootstrap and texas_corr_check; bootstrap summaries recapped with 0 solves.
Item 7: no 5-bus three-interval figure in §2 (user).
Item 12: add --extend (new seed, reuse c and proposal); queued low priority in coding_queue.md (user).

## 2026-12-14 Contribution after literature check
User assessment: propagation to LMPs is close to propagation to power flows (both OPF; cf. Amiri 2021); data only sets a realistic scale, not an exhaustive data analysis; n* is a practical example, little academic value beyond the large effect; mean shift is the norm for nonlinear functions, not a standalone point. Remaining: the large effect at realistic scale for LMP forecasting, and bridging simulation input-uncertainty tools (sample-count comparison, bias) into power. Open: what the paper should be given that.

## 2026-12-14 Can the local sensitivity B decide which cases need nesting?
Screening check on the strata_A_ml runs, 34 cases (NY and TX; E, E+, P, T, P(shed) rows). No OPF solves; scratchpad scripts in /tmp/claude-1000/s/828820187061/scratchpad/screening/, seed 20261214.
A case needs nesting if the nested sd or |mean − Q0| exceeds the fixed-θ0 se at n = 1000, and it matters for a decision. For E[λ] the decision test is that the nested 5–95% range contains the bus threshold c. For the other rows it is a nested sd above 10% of Q0.
- B ranks cases within a statistic type almost perfectly. Spearman against the nested sd is 1.00 for E, E+, T and P(shed), and 0.95 for P.
- B is below the nested sd in 33 of 34 cases, so B > se never gave a false alarm (empirical, not a guarantee).
- 32 of 34 cases need nesting. Only NY bus 818 passes: E[λ818] range 20.3–22.1 misses c = 22.82, and the T sd is 0.023 Q0.
- Two cases have B below se1000 while the nested sd is above it. NY P(shed): B 0.00081, se 0.00092, sd 0.00192. NY T(λ1493): B 18.0, se 18.9, sd 25.9.
- B tracks |mean shift| poorly (Spearman 0.74 for P, −1.00 within NY P). The shift is mostly VOLL·ΔP(shed): NY 1486 is 1.40 = 1.24 + 0.16, and TX 7293 is 98.1 = 103.7 − 5.6.
- Battery (plain run, 100 draws, bus 1486): shift +5.3 and sd 19.3 $/day against se1000 6.3. The decision flips in 44% ± 5% of draws.
- Bounds: the χ² cap is infinite (k̂ > 0.5 in all draws). The local Fisher cap is 1219 $/MWh against a shift of 1.40. Neither bounds anything useful.
Decision (user, 12-14): keep B in the paper in a supporting role. It comes from the θ0 samples at no extra solves, so computing it is not a separate decision. It serves as a cheap alarm (the effect exceeds sampling error), ranks cases, and attributes the effect to parameter groups (bias, spread, tail, correlation, bus noise). Nesting gives the size of the effect and the mean shift. B is not used to clear cases or for magnitude.

## 2026-12-14: Opus agent usage
- Dec 12 to 14: the Opus `general` agent took 32% of estimated usage (8% since Dec 1). Most went to reference sorting and related-work writing, plus one computation. Over the week before, Opus `coder` took 23%.
Decision (user, 12-14): `general` now defaults to Sonnet. Opus is used only for code review, diagnosing unexplained results and method design, and for `coder` after a Sonnet attempt has failed. Paper-support judgements are made in the main thread; the writing goes to Sonnet. Changes are in both `general.md` and both `coder.md` (project and `~/.claude/agents/`), the global CLAUDE.md agent list, and the delegation memory.

## 2026-12-14 Screening statistics must be per grid
The 12-14 screening check (Spearman of B against nested sd 1.00/0.95, "B below the nested sd in 33 of 34") pooled the New York and Texas cases. User: the grids are independent; no statistic may combine them. The pooled numbers are withdrawn, and the "B ranks cases" part of the 12-14 decision rests on them until recomputed per grid. Per grid there are 4 buses per statistic type and 1 P(shed) case. The B / nested sd figure drafted earlier the same day broke the 12-10 no-ratio rule and is not used.
Follow-up (user, 12-14): "ranks" dropped from the paper. No justification beyond the linear limit (B equals the delta-method sd only if the statistic is linear in θ over the parameter range and Δ matches the parameter sd); away from it the ranking holds only if curvature distorts the compared cases alike, which nothing guarantees. Ordering nested runs is not a question this paper asks. B stays as alarm and attribution only. The B figure is dropped; B stays a table column.

## 2026-12-15 Queue pruned (stale items)
- 000 and 001: 001(c) resolved 12-09 (skew-t = joint ML fit everywhere), 001(f) decided 12-09 (TX draws correlated); 000 kept as a one-line standing goal.
- 00 (VOLL cap): implemented and reported 12-08; all later runs are capped, so the recompute decision is moot; code-reviewer on the cap diff moved to Expensive work.
- 0 (TX profile, inner IS fix): O(1/R) ratio bias of T handled by the k = 10 jackknife (strata_A_ml_jk10, 12-11); OPF speedups not needed. Dropped.
- 3: stale since 12-09 (NY on the ML fit; IS_R300top superseded). Dropped.
- 6: resolved 12-09 (one skew-t fit everywhere). Dropped.
- 11 and 15: resolved by the 12-11 cross_group-on-strata run; open check (TX B_ind identical despite differing thresholds) and resummarize_nested kept.
- 4 merged with the TX strata_A_ml_inner rerun bullet (digest in progress).

## 2026-12-15 Battery example needs joint hours
- TX 7293 single-hour commit vs keep (strata_A_ml_inner, no new solves, scratchpad tx3.py, seed 20261215): b = 32 $/MWh never binds (theta0 median 189), so V = E[max(λ,32)] ≈ E[λ]: V0 283.9 ± 2.1, nested mean 378.5 ± 2.9, nested sd 251 ± 6; keep beats K = V0 in 0.499 ± 0.008 of draws (0.369 ± 0.006 beyond 2 inner se). Single hour reduces to the E[λ] row.
- User: realistic examples need joint sampling of hours. Both commit-vs-keep (hours 16-19, one block, one θ) and the night-charge/evening-discharge spread (two blocks, two θ) are relevant. Within a block, errors follow AR(1) with the measured lag-1 correlation.
- User: measure between-block correlation and run a lit search on temporal dependence, but keep everything tied to the paper's narrative (relation to literature, standard careful practice, what we add); avoid drifting into new studies.

## 2026-12-15 Paper positioning against the interconnection-paper reviews
- The user shared the reviews of the rejected interconnection paper. Its main faults: a standard MC method, a baseline (top-k) not shown to be industry practice, and results not tied to the prices participants face (8 snapshot hours, single period, batteries).
- The current draft is exposed to the same three: nested simulation / input uncertainty is established; the baseline (fitted distribution treated as known) has no cited practice, and none of the 19 propagation papers reports MC se; the analysis covers one summer evening block, a single-period DCOPF, and no reserves or storage.
- Discussion of the positioning is ongoing (see the topic queue).

## 2026-12-15 Drift vs static distribution; parameter range
- Static wide distribution vs tracking, out-of-sample log score per zone-hour: reference tracker beats a static Student-t in every test year (NY +0.42 ± 0.02, 16/16; TX +0.30 ± 0.02, 4/4); the static model also lacks cells and a nonzero mean, so not all of its loss is drift. Within-year drift is well supported.
- Year to year: last year's cell vs mean of all past cells: TX last year better by 0.047 ± 0.017 (4 yrs); NY −0.011 ± 0.022 (16 yrs), not distinguishable.
- Decision (user, 12-15): justify the paper's parameter range by within-summer tracking (day-ahead framing), not the year-to-year Delta. Bias range = tracker error (0.22 NY / 0.37 TX zone sd, vs yearly 0.30 / 0.49); inner distribution refitted to the tracked-forecast error; other parameters keep yearly Delta. Check running: experiments/tracker_range.py reweights existing nested outer draws, no new solves.
- tracker_range step 1 (results/tracker_range): the fit to the tracked-forecast error is not narrower. Its log s shifts +0.07..+0.46 yearly Delta (NY) and <0.2 (TX); 1/nu and g move <0.75 Delta. The bias centre is kept at theta0_b, because the mean causal tracker prediction matches the cell bias within 0.13 sd in every zone. The per-zone tracker bias Delta' has rms 0.222 NY / 0.373 TX; NY NORTH 0.394 and TX FWEST 0.595 exceed the old scalar.
- Reweighting the existing outer draws to the tracker law is not reliable: ESS 4.8/100 NY, 99.8/2000 TX, and the law is heavier than the sampling law in some coordinates. Indicative only: the nested sds are 25-40% lower, e.g. TX E[λ7293] sd 251.5 ± 6.7 → 149.7 ± 21 $/MWh, NY E[λ1486] sd 5.13 ± 0.84 → 3.91 ± 1.7 $/MWh.
- Decision: fresh nested runs on both grids under the tracker law (experiments/nested.py --theta-law tracker); job-queue entries are being added.

## How probabilistic LMP studies treat the input distribution (checked 2026-12-16)

Checked whether probabilistic LMP studies treat a fitted distribution as known. They mostly assume the error sd and sweep it over an arbitrary range; forecasters set epistemic uncertainty aside. Table in notes/related_work_comparison.md. Contribution framing pending user's answer.

## 2026-12-16 Outline restructured
`paper_outline.tex` now follows the agreed skeleton: Introduction, Method (price statistics and $n^*$, parameter uncertainty from ISO records, propagation), the New York and Texas grids, intervals on price statistics, battery decision, conclusion.
Prior work on uncertain input distributions in power systems is acknowledged in the introduction.
The question "which aspects of the distribution matter" is kept because it motivates the parameterization without fixing it.
2026-12-16: outline corrected: Texas draws keep Texas's own cross-parameter correlations (12-09 decision); the Texas independence check is retired.

- 2026-12-16: fig:tracking redrawn as per-year noise-corrected Δ (NY 2008-25, TX 2020-25) with the all-years Δ ± se from tab:delta; data in results/{nyiso,ercot}_errors/tracking_year.parquet reproduce tab:delta exactly. No per-year se: the spread across years is what the pooled se measures. Caption cut to two sentences.

## 2026-12-16 Contribution statement; moderate cap
- User: the earlier contribution bullet was a plot summary, not a contribution; "ignored" is too strong for prior practice. Rewrite pending.
- Mean shift (tracker runs): NY E[λ1486] +0.8 ± 0.2 $/MWh (2% of 34.6, a quarter of the spread 3.52); TX E[λ7293] +53 ± 3 (19% of 284, 0.4 of the spread 131). Not large on NY; TX unverified until the moderate cap.
- Moderate price cap replaces VOLL for the paper's headline check (user: already agreed). Conditioning on no shedding dropped (a different statistic, not what a battery sees). NY tracker rerun with --save-inner started so the cap needs no new solves.

## 2026-12-17 Contribution focus
- User: main point is that with a reasonable guess of the parameter range, the error distribution contributes a lot to price uncertainty. The range choice (drift tracking fitted better than previous years' data) is justification, not a contribution; no claim on time-series fitting technique. Stop forcing a single long sentence.
- Audience (user 12-17): the probabilistic LMP and battery community, target TEMPR; input-uncertainty machinery explained briefly as borrowed from simulation.

## 2026-12-17 Scarcity pricing
- Keep the two bounds (moderate cap and VOLL) as a result: they show how much the statistics depend on the VOLL price (user).
- Check how much shedding is local (transmission-limited) vs system-wide (user agreed).
- Build an ISO-style scarcity model to run in the evening (user): line limits relaxable at a capped penalty price (ERCOT shadow price caps; our model currently has hard line limits, so congestion prices are uncapped) plus a stepped reserve demand curve on spare capacity, co-optimized with energy. System-wide reserves only in the first version (NYISO also has East/SENY/NYC/LI locational reserves; noted as a limitation). Values from ISO documents (notes/scarcity_values.md).
- Moderate cap tied to the model's no-shedding price range (TX 7293 1000, NY 1486 250 $/MWh) accepted (user 12-17); results/cap_sweep. Lower bound: spread 22.9 on 210.5 (TX, 11%), 0.90 on 33.0 (NY, 3%); VOLL: 130.7 on 283.8 (46%), 3.52 on 34.6 (10%). Mean shift under the cap: TX 8.7 ± 0.5 (4%), NY 0.19 ± 0.04 (0.6%), so the large TX shift came from VOLL prices. Evening: reserve curve that steps between the cap and VOLL.

## 2026-12-17 Battery examples
- The paper will have several battery examples, chosen to be relevant to operators and interesting; no single example is picked.
- The 2 MWh / 1 MW evening threshold battery (sell in two of hours 16-19 above a threshold) is accepted as one example; it uses the joint hours 16-19 sampler (lag-1 rho NY 0.950, TX 0.947).
- Add a reserve example under the evening reserve curve: the scarcity model records the reserve price per sample (sent to the scarcity coder). Sources for 1-2 h durations and reserve revenue being gathered into notes/battery_operator_questions.md.
- 12-17: a battery reserve market example is out of scope (our model has no reserve offer costs, so reserve prices would be zero outside shortage; real 2024 day-ahead reserve prices are 4-10 $/MW-h). Reserve revenue is stated as a limitation. The evening reserve curve stays, as a scarcity price feeding the LMP. Examples are energy only.
- 12-17 shed split: system-wide shortage carries ~25% of expected shed in NY and ~57% in TX (nested means); absurd shed sizes carry negligible weight, so the error model is not truncated (results/shed_split/).
- 12-17: battery examples, all four kept for now (energy only): (1) 2 MWh / 1 MW evening threshold sale; (2) daily charge-discharge spread, midday to evening; (3) holding charge for a spike, P(evening price > ~1000); (4) duration choice 1/2/4 h vs the NYISO IMM's ~$10/kW-yr difference. All need the joint-hours sampler; (2) also needs the midday block.
- 12-17: TX scarcity model. In the TX model the committed fleet covers forecast net load + 4.7 GW, and 27.5 GW of offline gas (100 units) can't start in real time, so load is shed in 3% of samples (unrealistic; user: reaching VOLL is rare in practice and can't carry a key result). Decision: offline fast-start gas units may supply energy and reserve in real time (Pmin 0, own cost), standing in for all quick reserve including batteries (similar over one hour). Keep it simple; revisit batteries only if a reviewer would contest that ignoring them makes the work irrelevant. ERCOT reserve curve values (R 7000, steps) kept. The TX cap and VOLL bounds get rerun on the new base model.
- 12-17: TX fast-start calibration accepted (user). After commit_merit, the next offline gas units in average-cost order up to 6000 MW (33 units) can start within the hour: Pmin 0, flat cost = max(own average cost, 35.9 $/MWh = dearest segment dispatched at forecast load), so forecast-load prices are unchanged. Q chosen so the θ0 share of samples with reserve price > 0 (1.9%) matches ERCOT's share of summer HE17-20 hours with hourly-mean RTORPA > $1 (3.07% in 2024, 0.20% in 2025). P(shed) falls from about 3% to 0.03%. TX scarcity and cap/VOLL bounds are rerun on this base.
- 12-17: outline structure (user). Theme unchanged: how accounting for distribution uncertainty changes the conclusions drawn from price statistics. Sections: Introduction; Method (statistics, parameter range from ISO records, propagation borrowed from simulation); Grids and price formation (NY, TX; moderate cap, reserve curve, VOLL; TX fast-start); Results (spread across parameter draws relative to the price per grid and treatment; robustness to family and data sampling as a subsection); Battery examples (four, energy only); Conclusion. n* is a supporting metric inside Results, not the headline: it answers a question that may not be obvious to ask.
- 12-18: reserve curve and line penalty detail. Readers care that scarcity is priced roughly like the ISOs do; exact steps don't change conclusions since cap and VOLL bracket any reasonable curve. Paper: one or two sentences with citations, step tables in an appendix, no further refinement of step values. Texas lines described as hard limits (5251 penalty above VOLL). No security (N-1) constraints, stated as a limitation.
- 12-18: NY reserve curve gave shortage pricing in ~7% of θ0 samples because reserve counts only snapshot-online units (diagnosis: scratchpad/ny_scarcity_diag/; Δ E[λ1486] 20.5 ± 1.7 = reserve price, line penalty ~0). Decision (user): NY gets quick-start units calibrated the same way as TX (NYISO real-time 30-min reserve shortage share, summer evenings 2024–25); keep the two cases as alike as reasonably possible. NY reruns (scarcity, and no-scarcity on the fast-start base) queued for the evening.
- 12-18: NY fast-start calibration gives Q = 0. NYISO real-time statewide 30-min reserve price (min over zones; data/nyiso_rtasp_30min.parquet, data_prep/nyiso_rt_reserve_prices.py) is at or above the first demand-curve step (40 $/MWh) in 6.4% of Jun–Sep hours ending 17–20, 2024–25 (4.3% 2024, 8.4% 2025); 7.4% of 5-min intervals. Prices at or above 40 sit at the demand-curve step values (40, 100, 175, 225, 300, 375, 500, 750), so they are shortage pricing, not opportunity cost (opportunity-cost prices are mostly below 30). Model at θ0 with Q = 0: 7.1 ± 0.4% positive reserve price; Q = 500 gives 2.0%. Same rule as TX, applied to NY, adds no units: the existing NY scarcity run (strata_A_ml_inner_tracker_scarcity_iso) stands and the NY reruns are cancelled. My earlier unchecked claim that NY shortages are much rarer than 7% was wrong.
- 12-18: NY reserve curve result confirmed realistic (user: "resolved, data up to date and reliable"). NYISO real-time 30-min reserve price, Jun-Sep hours ending 17-20: mean 18.9 $/MWh over 2024-25 (8.8 in 2024, 28.9 in 2025; 249 when >= 40), against the model's theta0 mean reserve price 20.55 +/- 1.68. Shortage frequency 6.4% (NYISO) vs 7.1 +/- 0.4% (model). The NY scarcity run results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso stands.
- 12-18: batteries in TX price formation (reviewer risk) settled (user: "sufficient"). No model change. Methods: the fast-start capacity stands in for all quick capacity, batteries included, and is calibrated to ERCOT's observed scarcity frequency (6 GW vs ERCOT's 8.1 GW of batteries at end of 2024, EIA). Limitations: batteries' daily charge/discharge pattern (flattening evening prices) is not modelled; it changes the price level at the forecast load, not the dependence on the error distribution. The 2024 to 2025 drop in adder frequency (3.1% to 0.2%) is an example of distribution drift; cause (battery growth) unchecked.
- 12-18: contingency check (zero cost, from texts). None of the three compared probabilistic LMP studies imposes security (N-1) constraints: Bo & Li 2012 use AC OPF on PJM 5-bus and IEEE 118 with no contingency limits (0 mentions); Khanpour 2026 uses DC OPF with no contingency limits (0 mentions); Ji 2017 uses DC OPF and treats contingencies only as random outages, a probability mixture over K network configurations (Sec. V-C, Eqs. 6-7), not as security constraints. Supports the limitations sentence "like the probabilistic LMP studies we compare with, the model has no security constraints".

## 2026-12-18 Queue tidied
Finished items moved out of Running:
- 12-18 00:28: run_1217.sh started: NY scarcity ∥ TX scarcity fs6000; then TX fs6000 (no scarcity). Logs results/runlogs_1217/. ETA ~10-11am (NY ~75 min + TX 3-5 h each).
- TX fast-start calibrated 12-17 (accepted; runs queued, job_queue items 2-3): Q = 6000 MW (33 units, merit order by average cost), Pmin 0, flat cost = max(avg cost, 35.9 = dearest segment dispatched at forecast load) so forecast LMPs are unchanged (7293: 183.5466). ERCOT summer HE17-20 hours with hourly-mean RTORPA > $1: 3.07% (2024), 0.20% (2025); per SCED interval 1.72% / 0.26%. Model θ0 (n=20000, scarcity iso): reserve price > 0 in 1.9%, P(shed) 0.0003, E[min(λ,VOLL)] 196.35 ± 0.58. Sweep: Q=4000 → 10.8%, Q=8000 → 0.18%. ERCOT RTOFFCAP summer evening median 3.8-4.4 GW, RTOLCAP 12-16 GW (model online spare 4.7 GW). Q=0 with scarcity iso gives P(λ near VOLL) 0.113 because the 4952 reserve step prices near VOLL; earlier 0.018 was without scarcity.
- Shed split done 12-17 (experiments/shed_split.py, results/shed_split/{ny,texas2k}/summary.md). Nested means: P(shed) NY 1.23e-3, TX 0.0297; P(system deficit) NY 2.45e-4, TX 0.0124, and VOLL prices with deficit ~= all deficit samples. Share of expected shed that is system-wide: NY ~25%, TX ~57%. So NY shedding is mostly local (behind congested lines), TX more than half system-wide. Absurd shed samples carry negligible weight (E[lambda; absurd] 2e-5 NY, 6e-4 TX $/MWh), so no truncation needed. Unexplained: 318 of 1.3M TX inner samples (0.024%) shed less than the system deficit after regeneration; system shares slightly overestimated.
- Scarcity model done 12-17 (tests/test_scarcity.py, default suite 587 pass; --scarcity iso in nested.py, reserve_price in inner.parquet). Full runs NY ~1.8 h, TX ~5-9 h, ~1.2 GB each; queued WAITING in job_queue.md. Code review done 12-17: duals correct, NY not blocked; TX top shortage step = VOLL made the LP shed to hold reserve (fixed 12-17: steps validated <= VOLL - max cost - 1, TX top step 4952; empty-stratum NaN; slack getAttr; tests, 588 pass). NY READY for off-hours launch; TX waits on decision and a small rerun. Line penalties sit above VOLL (TX 5251, NY 4000 vs VOLL 5000/2000), so load pockets still reach VOLL; ISO practice, mention in the TX topic. NY at forecast load: reserve 4424 MW, price 0; theta0 share with reserve price > 0 = 8.5%. TX at forecast load: reserve 4877 MW, 2123 below R = 7000, reserve price 100 $/MW-h already; theta0 share 22.5%, P(shed) 0.108; >10% of theta0 samples at 5000 so the 0.9 quantile is VOLL and tail means undefined. Strata design is from the plain run.
- Duration and reserve sources done 12-17 (notes/battery_operator_questions.md section 8). Duration: Potomac ERCOT 2024 SoM 1.6 h (printed p. 22; earlier note cites PDF p. 60), NYISO IMM 2 h/4 h models. Reserves: ERCOT batteries 84% Reg-Up, 77% Reg-Down, 39% RRS (p. 23); energy share of battery revenue ~14% 2023, ~44% 2024 (Fig. 23, approx); 2024 DA AS prices 4-10 $/MW-h (Fig. 36). NYISO 10-min spin ~4.5-10 $/MW-h (Fig. A-15). Gaps: no peer-reviewed 1-2 h ERCOT/NYISO study; no observed NYISO reserve revenue share; Modo/LBNL snippet only.
- Joint hours 16-19 sampler done 12-17: lmpsens/joint_hours.py, experiments/joint_hours.py, tests/test_joint_hours.py (pass). Lag-1 rho of normal scores NY 0.950, TX 0.947 (zone totals 0.973, 0.960), includes within-day bias persistence. Small NY run (bus 1486, 4 thetas x 300 blocks, seed 20261900, 4800 solves, 10 ms/solve): at c0=32.49 (per-hour exceedance ~0.07) P(no hour above) 0.860±0.020 at theta0 vs independent formula 0.740; worst draw 0.823±0.022 vs 0.602. So independence badly overstates exceedance. Plain block run ~7 h NY, ~10 h TX at 6 workers. Before a full run: (a) choose the battery example (question open to user: 2 MWh/1 MW evening threshold battery), (b) joint-block IS proposal (one tilt of the shared latent across 4 hours), (c) per-hour marginals vs one 16-19 cell fit, one rho per case. Not queued yet.
- Battery operator questions (general agent, 12-17): which short-term decisions matter to ERCOT/NYISO battery operators, from our summaries + industry sources -> notes/battery_operator_questions.md. Then pick the example; battery rerun on the within-summer range waits on joint sampling of hours (12-15 decision).
- Scarcity values (done 12-17, notes/scarcity_values.md; sent to scarcity coder). TX: R=7000 MW, steps by reserve level <3000 $5000, 3000-4500 $1000 (interpolated), 4500-6500 $100 (interpolated), 6500-7000 $20; line cap $5251. NY: R=2620 MW 30-min, shortfall steps 200/$40, 325/$100, 545/$270, 655/$560, beyond $750; line curve CRM 20 MW in 5 steps $200-$2500 then $4000 (from market monitor, not tariff). Unconfirmed: ERCOT middle steps, ERCOT RT offer cap ($2000 protocol table vs $5000 biennial report), NYISO tariff text is a 2023 posting. TX model margin ~4900 MW < R=7000, so reserve price at forecast load may be $1000: raise with the small-run results.
Superseded (tracker runs are the reference since 12-15; four battery examples chosen 12-17):
- **TX strata_A_ml_inner rerun and §8 commit-vs-keep on TX 7293 (digest in progress, 12-15).** Item 4: commit-vs-keep on TX 7293 waits on the rerun. Rerun finished (seen 12-14; 1,316,990 solves), results in results/texas2k_nested/strata_A_ml_inner; needs a digest, then the commit-vs-keep decision. Its summary lacks delta_B_corr: run cross_group_effect.py on it, then resummarize.
- Results review (all 12-09 overnight jobs done): NY plain mixbus_T_B2000_ml (3.0M solves) and strata_A_ml (R_h [1024, 948, 992, 1456] > R0 600, driven by E[λ818]; user approved; 6.04M solves, 6608 s); TX plain mixbus_T_B2000_ml (3.0M solves, about 5.5 h with contention, finished 12-10 02:10; timeout wrapper removed mid-run) and strata_A_ml (R_h [52, 52, 112, 520], n_h [168, 409, 596, 827], 1.32M solves, finished 04:47); family comparison _four on both grids. cross_group_effect fixed 12-09 (VOLL cap, run's buses, nug vs nug_score). 12-10: digest done; plain vs strata comparison raised with the user first; remaining parts queued at the end of this section (items 13-16). Decided 12-10: paper uses strata; T7293 bias under investigation.
  - §8 battery example: is it commit vs keep only (hours 16-19, AR(1) within the block), or the night/evening spread as well? Decide after the paper's direction is settled.
User positions on what the paper should be (12-15), kept for the record:
- **What the paper should be (open since 12-14; user positions 12-15).**
  - The paper doesn't claim distribution uncertainty is the main driver of price uncertainty. The error-model parameters only probe the distribution's shape; the family has no inherent importance.
  - "Size at realistic scale", "methods from simulation" and n* are not novel on their own: Song 2014 γ is n*, Morgan 2016 handles input uncertainty, and Xie 2020 plus the DRO and chance-constraint papers address distribution uncertainty in power systems.
  - The model has no reserves, scarcity pricing or storage, so the paper can't claim to analyse real NYISO or ERCOT prices. The intended argument: a big effect in a realistic model shows the effect is worth considering in general.
  - New (12-15): the reviews of the user's rejected interconnection-queue paper (interconnection_paper_review.md at the repo root) serve as the checklist this paper must pass.
  - Parameter range now justified by within-summer tracking (12-15 decision); tracker_range check running — if existing runs apply, the drift argument ('the target moves, so a longer record doesn't shrink the error') is the candidate anchor.
- 12-18: interval figure decided by Claude from the 12-14 B decision (alarm and attribution only, never an interval): the figure shows nested 5-95% intervals relative to Q0 per statistic, grid and price treatment; B stays in tab:nested and the group attribution text. Queued as a task after the TX scarcity run.
- 12-18: intro references (user yes): Brock 2025 merged into the 'wrong error models or parameters' bullet (thin bullet removed); scoped lit search for storage results that change with the assumed price distribution.
- 12-18: explicit-dismissals search skipped (user: enough references). Our 25 papers tie distribution uncertainty to short records (roald2023, billinton2008, awadallah2013, amiri2021) and treat enough data as giving a known model (song2014, xie2020). Intro gets one bullet; sec:drift gets a clarification (user): the model uses the full record (cells from earlier years, tracking adds a daily shift); more years don't help (NY mem3 +0.02±0.01, all-years -0.01±0.02; TX -0.03, -0.05) while tracking does (NY +0.08±0.01, TX +0.20±0.03, every year). Notes agent adding these plus fast-start-stands-for-batteries and limitations (batteries, no security constraints).
- 12-18: Weron & Maciejowska 2026 (arXiv:2608.26122) added to storage bullet, de Miguel left out (user yes). Editor flags on new sec:drift, intro, fast-start and limitations text fixed.
- 12-18: venue: user — the paper introduces neither an analysis nor a forecasting technique; it investigates how much distribution uncertainty matters for statistical conclusions about prices. TEMPR likely best fit; frame for TEMPR first. User saved TEMPR topic list as ieee_tempr_scope.md (not found on disk yet).
- 12-18: TEMPR framing (user): primary topic risk management; storage economics second, market design (scarcity pricing) third or equal. Intro opens with the operator's question (how confident can a battery operator be in tomorrow evening's price statistics when the ISO error distribution drifts); computational literature (price regions, caching) is implementation only, moved later and shortened.
- 12-18: TX reserve curve run (fs6000) finished. Spread across parameter draws (sigma_dist) of E[λ7293]: cap 3.69 ± 0.18 (mean 190.9), VOLL 4.98 ± 0.28 (mean 193), reserve curve 14.3 ± 0.61 (mean 202). Other buses VOLL → reserve: 7049 2.33 → 13.0, 7337 2.19 → 12.2, 6320 5.29 → 14.2. Same pattern as NY (3.52 → 16.9 ± 0.26; 20.1 quoted earlier was the linear B, not the nested sd). Mechanism: system-wide reserve adder whose frequency depends on forecast bias; similar sd at all buses fits that.
- 12-18: reserve curve is the primary price treatment (user). Cap and VOLL may or may not stay in the narrative; decide when results section is drafted.
- 12-18: reserve curve result accepted as the main support for the paper's message (user: 'really supports the paper's main message'): expected price at fitted θ barely moves with the reserve curve, but its 5-95% range across plausible distributions widens a lot (TX 7049 33.5-38.9 → 33.8-65.1) because shortage frequency is uncertain.
- 12-18: correction: NY reserve curve nested sd of E[λ1486] is 16.9 ± 0.26 (not 20.1, which is linear B). At θ0 the reserve curve barely moves TX E[λ7049] (34.2 → 36.8) but moves NY E[λ1486] 34.6 → 58.3; Contribution fixed.
- 12-18: main message settled (user). Under ISO-style scarcity pricing (reserve curve, primary case) the price is flat with rare spikes; the expected price and spike probability are set by the top few percent of hours (TX 7049: mean at fitted 36.8 sits above the price's 95th percentile 35.9). Distribution uncertainty barely changes the hour-to-hour price sd (adds ~4% TX, ~2% NY to the variance, by the law of total variance) but moves those statistics by a large fraction of their value (TX 7049 expected price 33.8-65.1 across draws, sd 13.0 ± 0.58; NY 1486 41.3-95.3, sd 16.9 ± 0.26). Ties to the established view that generator and storage revenue comes mostly from a few high-price hours; the paper shows predictions of those hours depend strongly on the error distribution. Citation for the established view still needed (none in our library); scoped lit search launched.
- 12-18: verified from samples.parquet (100k plain, fitted parameters, min(λ,VOLL)): TX 7049 mean 36.76 ± 0.21, 5-95% 30.7-35.9, sd 65.6 ± 7.4; NY 1486 mean 58.28 ± 0.41, 5-95% 32.2-132, sd 130.0 ± 1.5. NY shortage frequency at fitted is 8.0% (7961/100000, summary.md), replacing the 7.1 ± 0.4% from the 4000-sample calibration run.
- 12-18: Main points reordered (user). (1) Top message: distribution uncertainty moves the expected price a lot (~30%) under the reserve curve; supports: spike tail sets the mean (revenue-in-few-hours view), hourly price variance barely changes, parameter range estimated from ISO records (support, not a point of its own). (2) n*: past a moderate number of Monte Carlo samples, don't read much into the MC error bar. (3) Battery examples illustrate practical importance, not a separate point. Also fixed: n* counts Monte Carlo samples, not historical error samples (outline had it wrong).
- 12-18: 'revenue in few high-price hours' citation. User: rarity of spikes does not imply small contribution (dropped those 'against' points). Potomac 2024 SOTM (verified text): batteries provided 84%/77%/39% of Reg-Up/Reg-Down/RRS; before 2024 ESR participation "primarily driven by provision of ancillary services", shifted "meaningfully toward energy arbitrage in 2024"; 2024 ESR revenue fell "primarily because of ... fewer extreme heat days that together reduced the frequency of price spikes". Plan: cite Potomac 2023 (spikes 46% of avg price; ~half new-gas net revenue) and 2024 (battery revenue tied to spike frequency). Fetching the 2025 SOTM before fixing the wording.
- 12-18: Potomac 2025 ERCOT SOTM (May 2026) downloaded, summarized, key numbers verified: ESR net energy revenue +57%, AS revenue -37% vs 2024 (p23); ESRs 94% Reg-Up, 51% RRS (p41); >17,000 MW / 31,500 MWh; summer spikes 40% less frequent "as additional ESR capacity improved ERCOT's capability to manage the system's ramp needs" (p6), evening ramp 30% of spikes; ORDC active 57 h; CT net revenue $52.59/kW-yr vs CONE $140. User accepted the three-report sentence for the revenue-in-few-hours bullet (to be edited later); placed in outline with \missing cite markers (bib entries needed from Zotero).
- 12-18: Framing against "obvious" (user: "these three points sound good"): (1) a long record doesn't settle the distribution: expected price still uncertain by ~30%; (2) usual checks miss it: price spread changes only 2-4%; (3) more simulation doesn't help: past n* the MC error bar is smaller than the distribution uncertainty. Order: 1 leads, 2 explains why it is missed, 3 is the practical rule. Lead sentence of Main points item 1 gets "even when it is fitted to many years of ISO forecast records". Dropped: Gaussian tail-magnification proposition (user: relative change of a negligible probability is irrelevant; heavy tails matter because they carry real probability mass; what counts is the absolute contribution to the expected price).
- 12-18: n* refreshed for the reserve-curve runs (experiments/nstar_grids.py --run, stratified-weighted sigma_dist; results/nstar_strata_A_ml_inner_tracker_scarcity_iso*/). E[λ] and P(λ>c): TX 9-27, NY 57-60; P(shed) TX 61, NY 485. First pass ignored strata weights (fixed). Outline's 'about 6 to 160' to be replaced.
- 12-18: user decision: every result in the paper uses the reserve-curve model (TX fs6000, NY no fast-start), including family comparison, data sampling, cap sweep, shed split. Coder adding the option to the remaining scripts; production runs go in job_queue for tonight. 5-bus toy and ISO parameter tables unaffected.
- 12-18: battery joint-hours plan accepted (user: 'right plan'): one fitted distribution per 4-hour block (16-19 shares one cell fit, as everywhere in the paper), AR(1) lag-1 rho 0.95 within the block; keep the midday charging example; agent measures the midday-to-evening error correlation first; evening block runs use the reserve curve (TX fs6000, NY none) and importance sampling over the block, queued for tonight.
- 12-18 lit (outline gaps): Lam & Qian 2018 (arXiv:1811.04500) Thm 1/Cor 1: inner replications R = Theta(n) so the inner-mean variance tau^2/R matches the input variance sigma^2/n, i.e. R ~ tau^2/sd_dist^2, our n* in order (no constant, smooth mean-type, nonparametric). Liu et al. 2024 Orthogonal Bootstrap (arXiv:2404.19145) p1 states the principle (sim error at most data error) as a remark. Cite both for n*'s principle; no paper gives the rule for tail statistics. Hogan pdf on disk is a 2011 slide deck.
- 12-18: outline gap trace: the 7% inner-noise bias is at R=1000 (R=100: 30-50%); dropping edge cells cannot change Delta_g (edges only dropped from ACF); per-pair rho range ~2x the rms correlation misfit (indicative); same c for P and T confirmed; transformed-interval lit: none found, shifted log is pragmatic.
- 12-18: ERCOT adder shares confirmed by data_prep/ercot_adder_shares.py (3.07% 2024, 0.20% 2025). TX P(shed) at theta0: 1.8% without fast-start -> 0.02% with 6 GW fast-start (reserve curve run); the log's 12-17 'about 3% -> 0.03%' was wrong.
- 12-19: family_paired checks resolved. Skew-t sd miss = truncation at |z|<=7.5 with left tail index <4 (new test_exact_moments_match_fit_skewt). TX max |t| 3.8-4.1: arm_check se used bus sd not sd*sd_fit (fixed, now 3.70-3.77) and the rest is multiple testing over 1165 buses (whitened chi2 1149/1165 df, p 0.63). No paper number changes. n* VOLL bug (NY capped at 5000 not 2000) fixed; NY n* moves ~1-2%, TX unchanged; outputs now results/nstar_<case>_<run>.
- 12-19: outline Results rebuilt on reserve-curve runs (TX fs6000, NY none), editor flags fixed. Claims changed: sd share of the mean is per grid and bus (NY 1486 29%, TX 7293 7.3%, TX 7049 35%; scarcity premium roughly doubles it vs moderate cap); TX family mean and P(>c) sit at or just below the low end of the data-sampling interval (not inside); NY Johnson SU P(shed) 0.00051 just above the interval top 0.0005027; inner-noise understatement corrected to 35%/25% at R=100 (8%/3.5% at R=1000); B ranking check not yet repeated on reserve curve; battery flip/duration/hold claims pending. \missing 55→36. Floor figures still from the run without a reserve curve, to regenerate.

## 2026-12-19 evening: outline \missing items filled (Claude, no user input)
- Filled from results/outline_fill_1219/summary.md, results/inner_is_validation/summary.md (jackknife) and new figures (notes/fig_drafts/draft_{intervals,exceed,family,map}, floor_bus1486/7293). Editor pass done, flags fixed.
- l.1097 B screening rerun dropped, per the 12-14 follow-up ("ranks" dropped from the paper); the l.872 sentence no longer claims ranking.
- Figure intervals use per-draw means shrunk to the nested sd net of inner noise (pragmatic; matches the table estimator).
- Midday/evening coupling for the joint-day battery run: parameter latents drawn with the measured correlation (~0.8), not shared or independent.
- Left open for the user: NY moderate cap (250 is below the no-shed 99.9th percentile 967), the "variance rises 4%/2%" sentence, battery K, duration rule and flip definition.

## 2026-12-20: New York moderate cap
- User decision: the New York moderate cap is 1000 $/MWh (was 250), the same level as Texas. Reason: under the reserve-curve model New York bus 1486 reaches about 967 $/MWh without shedding (99.9th pct at theta0), so 250 broke the definition "just above the range the bus reaches without shedding". With 1000 on both grids the moderate-vs-VOLL comparison isolates the shedding prices.
- Consequence (cap sweep, NY 1486, sd over draws net of inner noise): 15.93 ± 0.24 at 1000 vs 16.92 ± 0.26 at VOLL, so on New York shedding adds about 6% and the reserve-curve prices without shedding carry nearly all the spread; on Texas shedding roughly doubles it. The spread-section claim is rewritten accordingly.
- 12-20 outcome: outline updated for NY cap 1000. Spread claim now: TX prices above 1000 roughly double the share (3.7% to 7.3%); NY share is almost all below the cap (27.7 ± 0.5% vs 29.0%); share depends on bus (TX 7049 35% at VOLL). T share smaller than mean-price share on NY only. Texas cap-250 n* line cut. The l.872 "rank" flag was stale (no ranking claim in the outline).
- 12-20 l.565 "usual checks" bullet: user approved rewrite as "Why calibration on realised prices misses it": between-draw share of total price variance 1.40% NY 1486, 0.82% TX 7049; detecting the effect from realised prices needs n >= Var/sigma_dist^2, about 26-120 comparable hours (same n* as simulation). Done, editor flags fixed (l.564-579).

## 2026-12-21: Battery example definitions (user: yes)
- Duration: battery of 1 MW, d MWh (d = 1, 2, 4) charges d h at midday (12-15) and sells by the threshold rule (1 MWh in each of the first d hours of 16-19 above c, the rest at the end of the window). Net revenue = evening sales - midday purchases / 0.85. Statistic: 4 h minus 2 h net revenue, sd over draws.
- Changed choice (threshold sale example): advance decision = the pair of evening hours with the highest expected price; the choice changes when a draw's best pair differs from the pair at theta0. Computed from per-draw per-hour means.
- Fixed payment K: no single K; report the share of draws that reverse the hold/accept choice as a curve against K/V0 (V0 = expected hold revenue per MWh at theta0).
- Midday block parameters drawn jointly with the evening block, correlation 0.8 (midday_law.md). Pragmatic choice by Claude.
- Next: one joint-hours run 12-19 recording these rules (coder: small run first, then production).

## 2026-12-21: Texas price level and main Texas bus (user)
- ERCOT 2025 RT, Jun-Sep, hour-ending 16-19 (data/ERCOT_history/prices_2025.parquet): HB_BUSAVG mean 37.9, median 29.3, p99 138.1 $/MWh; zone means 32.6-58.3 (LZ_AEN highest, p99 627). Model TX 7293 196.1 at theta0 (forecast-load LMP 183.5); TX 7049 36.8.
- Decision: TX 7049 is the primary Texas example. 7293 stays in the paper next to it (no cherry picking), with a sentence that its price level is not seen in ERCOT data; the effect of distribution uncertainty on the price holds even where the raw level is unrealistic.
- Follow-ups: outline text/figures to 7049 primary; family comparison rerun for 7049; floor figure for 7049.

## 2026-12-21: Battery examples need hourly grid states (user)
- User: questions involving multiple hours need the hourly variation of load and generation. Use ERCOT wind/solar capacity factors and ERCOT zone average load per hour.
- Six operating points per case: hour-starting 16-19 (evening, the hours optimised) plus two afternoon charging hours (user: charging is not what is optimised, so two hours suffice).
- Claude's choices:
  - Zone load at h = snapshot zone load × (mean forecast at h / mean over HE17-20), so the evening average equals the paper's snapshot.
  - Texas wind/solar capacity factors = the ERCOT Jul-Aug mean at h.
  - Merit-order commitment per hour (pragmatic).
  - Charging hours = the two consecutive hours with the lowest Jul-Aug hub price, hour-starting 10-15.
  - A d-MWh battery buys d MWh at the mean of those two hours' prices / 0.85.
- Supersedes the 12-15 midday block of the 12-21 battery definitions.

## 2026-12-21: Cluster setup (user)
- Repo reaches the cluster by git; outputs come back by rsync; gitignored inputs (data/*.parquet, data/UW_PERFORM_NY/, needed results parquet, hourly CF file) are rsynced up once (user agreed). data/ERCOT_history/ (13 GB) stays local.
- Cluster files live in experiments/cluster/ (vacc.slurm adapted, submit.py from the user's template, README with setup, rsync and submit commands). The template and vacc.slurm move out of lmpsens/ and the repo root.

## 2026-12-21: Commit for the cluster
- Full suite 641 passed (12.9 min). Committed 14bfdcc to main and pushed to origin; PDFs untracked, run markers and caches ignored. Cluster can now git pull; next is the rsync of inputs and `submit.py test` (experiments/cluster/README.md).

## 2026-12-21: Battery examples: operating vs planning (user)
- User: an operating decision can't depend on what the battery is worth; value examples (4h vs 2h, revenue) are project-planning factors. No wear-cost example (user not comfortable with it).
- Operating example = commit the evening energy day-ahead at a known price K vs hold it for real time (threshold sale, expected revenue V). Splitting the battery is the same per-MWh choice; price-dependent day-ahead offers are close to the threshold rule (user). Model keeps K known at decision time.
- Including distribution uncertainty = averaging over plausible distributions: V rises (B=20 small run: NY 75.5 -> 81.2, TX7049 37.9 -> 42.8, TX7293 182.8 -> 189.7 $/MWh), so K in that window flips commit -> hold; the fitted-distribution choice is wrong in 9-19% of draws (evening runs).
- Choice of hours (best pair) is the robust contrast: hour order is set by load/solar shape; loss from the fitted pair ~0 NY, ~2 TX7049, ~5 TX7293 $/MWh.
- Check used: share of the 20 draws within 0.5/1/1.5/2 se of the fitted value vs 38/68/87/95% (user's suggestion); values far outside noise for price, spike prob, revenue.

## 2026-12-21: Hourly battery design choices (user)
- Approved: NY keeps the case file's committed units, wind and solar every hour; IS design tuned once at the evening state and reused for hours 16-19.
- Error size: user accepts load-proportional spread only if the data show it. Check (zone error sd by hour vs mean forecast load, same data subsets as zone_load_ratio): evening hours 16-19 match within about 5% (load-weighted observed/model 1.02-1.03 at 16-17, 1.00 at 18, 0.95-0.96 at 19). Charging hours 10-11 relative to the 12-15 fit: load-proportional overstates the sd, observed/model NY 0.88/0.93, TX 0.77/0.83 (zones 0.62-1.27).
- Decision (dominates, zero cost): scale each zone's error sd at hour h by the observed zone sd ratio sd_h / sd_block (block = the fitted cell, 16-19 or 12-15), not by the load ratio. Load itself still scales by the load ratio.
- REVISED same day (user): keep load-proportional error spread for every hour, for consistency, since it matches the evening data within about 5%. The observed-ratio change is dropped; the charging-hour overstatement (NY ~10%, TX ~20%) is a known, small approximation.

## 2026-12-21: Outline small decisions (Claude)
- l.590 "possible proposition" (n >= Var(λ)/σ_dist² to detect the mean offset from realised prices): dropped as a proposition. It is se = sd/√n for an average of independent prices, already stated in the sentence above it; a proposition would add nothing.
- Family scope (l.1410): the family runs already saved prices at all four buses per grid, so the other buses are checked at no cost (results/outline_fill_1221/family_scope.md); the figure keeps the example buses and one sentence gives the range over all buses.

## 2026-12-21: Price spread in the Effect bullet (user)
- User: add commentary on how distribution uncertainty changes the price spread to the Effect bullet.
- Numbers (results/outline_fill_1219/summary.md sec. 1): hourly price sd at theta0 vs root of the price variance averaged over draws: TX 7049 65.6 -> 143.0 +- 2.4; TX 7293 74.2 -> 153.6 +- 2.4; NY 1486 130.0 -> 142.2 +- 0.7 $/MWh.

## 2026-12-21: Main point of the paper (user)
- The main point is general: distribution (parameter) uncertainty changes the estimated sd and even the mean of output price statistics. Battery operating decisions are the context for the examples, not the claim itself.

## 2026-12-21: Outline audit fixes (decided, user asked for a full consistency check)
- Audits: notes/outline_audit_2026-12-21.md (provenance), notes/outline_methods_audit_2026-12-21.md (definitions).
- Fixes taken without asking (each the only consistent option): T bars and intervals use the jackknife-corrected T as the tables do; table 5–95% columns use the shrunk draws as the text says; nstar_table points at the scarcity_iso sources; stale figures (draft_regions, draft_years, draft_budget2, draft_battery2, draft_reversal) redrawn from current runs; battery spike probabilities from the NY hourly run (TX waits for the cluster run); TX reversal rows wait for the TX hourly cluster run; V prose = per-MWh revenue of the 2 MWh, 1 MW threshold rule (code is the definition); best-pair loss in $/MWh (half the per-pair value); wording fixes C, D, F.

## 2026-12-21: Outline consistency audit (user request)
- Three audit passes (notes/outline_audit_2026-12-21.md, notes/outline_methods_audit_2026-12-21.md) checked every number in the outline against results/*/summary.md and the code.
- Fixed: intro n* (now 38.9), table 5-95% ranges now net of inner noise (shrunk quantiles, tested), jackknife tail statistic, B^2 budget shares, rms residual (0.034 NY / 0.050 TX), cell definition, stale fast-start sentences, r-column mix, line penalty = NYISO CSTSP, battery figures redrawn from the NY hourly production run, Texas battery rows sourced to the 20-draw hourly small run (V0 182.82).
- Editor flags fixed (captions shortened, terms defined). Remaining \missing: Texas cluster outputs (hourly battery, 7049 inner prices) and the conclusion.

## 2026-12-21: Paper draft started (user)
- User asked for a full draft from the outline: 10 pages max (IEEE two-column, TEMPR), written top down (2-5 points per level, first child states the idea), concrete words, efficient sentences, per the writing guide.
- Draft file is notes/paper.tex (resolves "which file is the draft"); skeleton in notes/paper_skeleton.md; notes agent drafting; editor pass follows.

## 2026-12-22: Fig 4 cut (user)
- Cut the cap-interval figure (p_draft_intervals, fig:intervals) from paper.tex: tab:spread already gives the cap comparison and Fig 5 shows the intervals. Price Cap paragraph already cites tab:spread, so no sentence added.
- 2026-12-23: TX hourly production run (2000 draws) synced and processed (results/joint_hours/hourly_small_run_checks.md, "Production runs"). Outline filled. Hour-choice claim changed: TX evening pairs nearly tied at theta0 (gaps 0.05/0.15 $/MWh), so the best pair differs in ~90% of draws but keeping the fitted pair costs <= 1.4/2.1 $/MWh (upper bound); NY pair clearly best. New claim: hour choice costs little whatever the distribution. Reversal figure now NY 1486 + TX 7049/7293 against K/V0.
- 2026-12-23: Hour-choice comparison refined: fitted pair vs pair best on average over draws (not per-draw best). NY same pair (no loss); TX averaging picks 16+17, fitted loses 1.46+-0.07 (7293, 0.8% V0) and 0.95+-0.06 (7049, 2.5% V0). Used in outline, paper, slides; TX hourly placeholders filled in paper and slides (paper 10 pages).
- 2026-12-23: Loss of the fitted choice is bounded by the differential shift, F̄(a*)−F̄(a0) ≤ Δ(a*)−Δ(a0). Hour choice: shift common to hours, small loss. Hold/commit: K fixed, loss V̄−K ≤ V̄−V0. Reversal share = value of knowing θ, not the loss. User: include as interpretation in paper, NOT framed as a proposition. Notes agent adding to paper.tex and outline.
- 2026-12-23: Searched evidence for a storage risk example (seasonal revenue floor judged on a downside quantile). Found: toll/floor vs merchant is a real, growing ERCOT choice (Modo Energy Sep 2025: first ERCOT battery on a revenue floor; 5 tolled, 7 more by end-2026; GridBeyond ~Oct 2025: insurance floors $45-50/kW-yr, 5-7 yr). NYSERDA index storage credit (strike minus zonal reference) is a mean-type contract. NOT found: any primary source (rating agency, lender) for P90/P99 quantile criteria for storage; only vendor blogs/glossaries. Contracts are multi-year, not seasonal. Bar set by user not met; example not adopted pending user decision.
- 2026-12-23: Risk example adopted for illustration (user): daily day-ahead commit share x at K, rest real time; mean-variance over seasonal revenue; θ fixed over the season. Ratio of real-time shares (uncertain/fitted) at equal mean = Var_fit/Var_unc, free of λ and K. User: needs a source convincing to referees; days not fully independent but 24-h error correlation is low. Lit-search for mean-variance/CVaR hedging sources and ratio computation (n = 1, 30, 90, 365 days, with lag-24 sensitivity) launched.
- 2026-12-23: Hedge-share ratio (uncertain/fitted real-time share, mean-variance, theta fixed over season) computed: independent days NY 1486 0.57/0.30/0.10 at n=30/90/365, TX 7049 0.45/0.21/0.06; with lag-24 error correlation (0.455 NY, 0.485 TX, upper-end) 0.78/0.54/0.22 and 0.70/0.44/0.16. Results in results/joint_hours/hourly_small_run_checks.md.
- 2026-12-23: Risk example accepted as illustration with precedent: B&L 2002 eq. 9 (mean-variance forward sale), Yurdakul 2023 and Wang 2026 (risk-averse storage models). Season length 90 days (parameters held fixed for one season, matching the seasonal fits); 30 and 365 days as range.
- 2026-12-23: TX single-day s_w recomputed from 3600 hourly plain theta0 blocks (check_texas2k_plain_theta0_hourly_fs6000): 129.65±35.6 (7293), 120.79±42.5 (7049), ~55% above snapshot values. Risk-share ratios at n=90 (joint bootstrap): independent days 0.30±0.02 NY1486, 0.33±0.12 TX7293, 0.40±0.17 TX7049; correlated 0.54±0.03, 0.59±0.15, 0.66±0.21. In paper.tex Risk-Averse Split. Conclusion: dropped "reserve offer costs" limitation (reserve curve is modelled).
- 2026-12-23: User approved a low-effort winter cell (Dec–Feb, hours 16–19, same buses/settings, both grids, via cluster); may or may not go in the paper.
- 2026-12-23: Winter TX model adder rate at theta0 10–15%/h vs real ERCOT 0–0.55% (summer model 1.3–3.3% vs real 0–2.2%). Decided: recalibrate winter fast-start MW by the summer procedure before submitting; NY settings unchanged (no real reserve data).
- 2026-12-23 (user): winter selection excludes Winter Storm Uri (2021-02-08..02-21 dropped from ERCOT winter fits) — would distort the statistics.
- 2026-12-23 (user): keep Winter Storm Elliott (Dec 2022) in winter data — Elliott-type events (~every 2-3 yr) are represented at about their true rate in ~9 winters; Uri (once in decades) is not. Check: winter fits with vs without Elliott.
- 2026-12-23: Winter TX fast-start calibrated to 12000 MW (summer rule: theta0 adder share ≈ real RTORPA>$1 share; winter model 0.7% vs real 0–0.55%). Cause of high winter scarcity at 6000: winter evening load 85–87 GW (same as summer peak), winter evening solar CF 0.16–0.18 vs 0.36–0.41, larger error sd. Uri was already excluded by dataset.EXCLUDE (2021-02-09..26). Elliott kept; without-Elliott refit changes median nu 4.16→4.27 (ERCOT), 9.19→9.20 (NY), sd <0.3% median, max per-zone 3.4% — negligible. NY winter run started locally 2026-12-23.


## 2026-12-23 topic queue cleanup
- Backup of the previous queue: scratchpad topic_queue_backup.md. Items tagged (stale?) were kept because their status could not be verified.
- Removed (queue l.13): "12-19 evening, l.902 filled (tab:isratio, Student-t bullet; editor flags fixed); IS runs c...": resolved: Student-t/skew-t ratios and the t check are in paper.tex tab:isratio (l.366-368).
- Removed (queue l.14): "12-19 17:10, outline \missing runs and analysis (5 background agents; the 12-19 16:45 item...": status note of 12-19 outline agents; all done (discussion_log 12-19), outline superseded by paper.tex.
- Removed (queue l.15): "l.1097 (repeat the B screening check): drop the item per the 12-14 decision (B is alarm an...": outline-only (l.1097); B ranking dropped 12-14, paper.tex has no B screening/Spearman claim.
- Removed (queue l.16): "Midday law DONE 12-19 (results/joint_hours/midday_law.md; shifts_12_15.parquet; tracker_la...": superseded: midday two-block example replaced by hourly operating points (decision 12-21); paper.tex has no midday block.
- Removed (queue l.17): "Jackknife check DONE 12-19 (l.897; results/inner_is_validation/summary.md "Jackknife noise...": resolved: jackknife check recorded in results/inner_is_validation/summary.md and used in paper.tex.
- Removed (queue l.18): "Outline numbers DONE 12-19 (results/outline_fill_1219/summary.md, items 1-9; follow-ups 10...": DONE status of 12-19 outline numbers; content in results/outline_fill_1219/summary.md and paper.tex.
- Removed (queue l.19): "DONE 12-20: NY moderate cap = 1000 applied (numbers, draft figures, outline; editor flags...": sub-item of the 12-19 outline-numbers item: NY cap 1000 applied 12-20, done.
- Removed (queue l.20): "(wording) l.554 "variance rises by only 4%/2%": the theta0 stand-in Var_theta(E)/Var(lambd...": sub-item: variance-rise wording resolved; paper.tex l.597 uses the law-of-total-variance share (1.40% NY, 0.82% TX).
- Removed (queue l.21): "(battery, with the battery topic) K is undefined in notes; at K=50 NY holds at theta0 and...": sub-item: K choice resolved; paper.tex l.676-677 gives the hold/commit share over a K/V0 sweep.
- Removed (queue l.22): "Outline follow-ups 10-13 DONE 12-19 (same summary.md): equal-solves gain of inner IS over...": DONE follow-ups 10-13 of the 12-19 outline numbers; recorded in results/outline_fill_1219/summary.md.
- Removed (queue l.24): "Battery run 12-21: user chose hourly operating points (see discussion log 12-21); coder bu...": status: hourly battery runs finished (NY 12-21, TX synced 12-23, discussion_log).
- Removed (queue l.32): "Venue fit: DECIDED 12-18 (log). Intro restructure for TEMPR with a notes agent; raise the...": DECIDED 12-18 (discussion_log).
- Removed (queue l.37): "jk10 vs half-sample T rows (12-11, strata_A_ml_jk10, k = 10 jackknife, same seeds; NY 6,04...": superseded: jk10 vs half-sample on pre-tracker strata_A_ml_jk10; the paper reference is the tracker run with the jackknife.
- Removed (queue l.40): "n* values from pre-reserve-curve runs still in the outline: table caption l.203 ('6 to 160...": outline-only n* refresh; paper.tex quotes n* from the reserve-curve runs (l.743).
- Removed (queue l.41): "Standing goal (user 12-09): fill the data gaps in paper_outline.tex. The items below hold...": outline-only standing goal (fill paper_outline.tex gaps); paper.tex is now the draft.
- Removed (queue l.42): "Nested vs linear interval (12-09 runs). NY E[λ] at 1486/1493/651: nested sd 4.6-5.2 vs lin...": pre-tracker 12-09 comparison with the linear B ratio (B is alarm/attribution only); table design decided 12-10 and built (error_table).
- Removed (queue l.43): "VOLL split (12-10, strata_A_ml, 2000 draws each, system P(shed) as proxy for P(λ_bus=VOLL)...": continuation of the previous item (12-10 VOLL split on pre-cap/pre-tracker strata_A_ml).
- Removed (queue l.44): "Family comparison _four (12-09). Family spread (skew-t / JSU / NIG at theta0, paired) is 2...": pre-reserve-curve family comparison _four; superseded by family_paired scarcity_iso runs (paper tab:family).
- Removed (queue l.45): "subset200 and E_theta[sigma^2(theta)] (12-11, strata_A_ml_subset200, B = 200; NY 604,140 s...": pre-tracker subset200 run; its T-row problem is covered by the plain-variance task kept in Running.
- Removed (queue l.46): "IS vs plain variance ratio on the ML fit (12-11, is_zone/ml, skew-t zone proposal, N = 900...": superseded: IS vs plain ratios on the ML fit replaced by the reserve-curve ratios in paper.tex tab:isratio.
- Removed (queue l.47): "cross_group on the strata run (12-11, results/cross_group_effect_strata_A_ml; 1162 s by ha...": superseded: cross_group on strata_A_ml replaced by the tracker and scarcity cross_group runs (results/cross_group_effect_*_tracker*).
- Removed (queue l.48): "Decisions: agent report "Outline figs 2-4 revisions" (task a1907ec924c33d5d0) is unread; o...": unread outline-figure agent report (12-09) for outline figs now redone; superseded by paper.tex.
- Removed (queue l.49): "From the 12-14 interval drafts (notes/fig_drafts/draft_intervals, draft_B_vs_sd): (a) TX 5...": 12-14 interval drafts: Fig 4 (intervals) was cut 12-22; (c) resolved (E and excess nested sd equal, 12-19 follow-ups); B in figures dropped.
- Removed (queue l.54): "Refresh n* (about 6 to 160 in Main points and Contribution) for the reserve curve runs, TX...": outline n* refresh; paper.tex has n* from the reserve-curve runs.
- Removed (queue l.55): "Interval figure (decided 12-18, follows the 12-14 decision that B is alarm and attribution...": interval figure was cut 12-22 (discussion_log, Fig 4 cut).
- Merged (queue l.140): "Stratified nested summary: two lines misleading in stratified mode ('B x N 650' and IS par..." into the item at l.56.
- Removed (queue l.57): "Tracker runs are now the paper's reference (12-15 decision): rebuild n* (tab:prop_nstar),...": done: tracker runs are the reference; tab:nested and n* rebuilt (cross_group/resummarize done 12-16).
- Removed (queue l.58): "Committed 12-08 as 343e79b (560 tests passed); PDFs, credentials, data parquets and papers...": status note: commit 343e79b of 12-08, recorded in git log.
- Removed (queue l.60): "tab:nested in paper_outline.tex lacks the 12-10 columns (nested mean ± se, fixed-θ0 se at...": outline tab:nested columns; table now in paper.tex.
- Removed (queue l.61): "paper_outline.tex ~line 368 '5 to 12 samples on Texas' and old tab:nstar Texas rows are pr...": outline l.368 and old tab:nstar, no longer in paper.tex.
- Removed (queue l.62): "Outline number check: degenerate gap 59.5 ± 1.5 (now moot: gap retired under the VOLL cap,...": outline number check: degenerate gap retired, other items refer to text no longer in paper.tex.
- Merged (queue l.164): "(12-09 fill pass) ERCOT p99 142 $/MWh stays \unchecked: no file confirms it; record its so..." into the item at l.63.
- Merged (queue l.176): "README review (from 12-11): the README is rewritten to current results. Open question: kee..." into the item at l.66.
- Merged (queue l.79): "Tasks: README 5-bus bullets were carried over from the old README unchecked; verify agains..." into the item at l.66.
- Removed (queue l.69): "Test split has drifted: the default `uv run pytest` took 720 s on 12-09 (CLAUDE.md says ~7...": resolved: CLAUDE.md now gives ~135 s default suite with slow markers.
- Removed (queue l.70): "strata_IS_R300top.md says R = 100, but the run used R per stratum [100,100,100,300]. The r...": superseded run strata_IS_R300top (R per stratum); not cited in paper.tex or notes.
- Removed (queue l.71): "NY mixbus_T: check per-bus hit ESS before using its T rows (inner IS bias, decision 1c)....": superseded: mixbus_T runs (pre-tracker) are not used by the paper.
- Merged (queue l.178): "TX strata_A_ml_inner crashed 12-12 at the inner-table save (variable inner width across st..." into the item at l.73.
- Removed (queue l.82): "DONE 12-19 (reserve-curve, cap, shed_split, cap_sweep, joint_hours, family_paired, n*, boo...": DONE 12-19 per its own text (code reviews).
- Merged (queue l.99): "When the latest-error (lag / day-ahead) mean correction from forecast_test is written into..." into the item at l.97.
- Merged (queue l.114): "Caching on NY/TX (user focus 2026-11-30: 'caching does not work on realistic systems'). Me..." into the item at l.112.
- Merged (queue l.116): "Region cache result (coding_queue 18, 2026-11-25; lmpsens/basiscache.py; validation scratc..." into the item at l.112.
- Merged (queue l.118): "Basis-bits benchmark result (2026-11-25; scratchpad item18b/ a_*.log, N=10,000, seeds 118..." into the item at l.112.
- Merged (queue l.120): "basiscache review (done): memory = SuperLU over-allocation (~5x nbytes, not a leak); looku..." into the item at l.112.
- Merged (queue l.122): "MonitoredOPF wired into grid_cases (coder done 2026-11-30; reviewed; coder fixing flags in..." into the item at l.112.
- Removed (queue l.128): "Texas2k operating point: base B + 4705 MW buffer decided (user, 2026-11-24), see coding_qu...": superseded: 12-sampled-day ERCOT price files replaced by the full-year 2025 prices (item kept under Later); Texas2k operating point decided 11-24.
- Removed (queue l.129): "(12-08, from the λ_up/λ_dn discussion) How ISOs resolve degenerate LMPs in practice (which...": superseded: degenerate-LMP/which-dual question retired by the VOLL cap and reserve-curve price model.
- Removed (queue l.134): "TX is_prod s1619 done 12-08 (results/texas2k_is_zone/s1619/summary.md): P(shed) t 0.03083...": superseded: s1619 is_prod runs replaced by the reserve-curve zone is_prod runs (paper tab:isratio).
- Removed (queue l.138): "TX nested mixbus_T_B2000 done 12-09 (3.3 h, 3.0e6 solves; results/texas2k_nested/mixbus_T_...": superseded: mixbus_T_B2000 pre-tracker run; paper numbers come from the tracker/scarcity runs.
- Removed (queue l.142): "Variance ratio of inner importance sampling against plain sampling on the current Texas fi...": resolved: variance ratio on the current Texas fit in paper.tex tab:isratio (TX skew-t 1125/1063).
- Removed (queue l.143): "New York plain reference run with z of −6.9: decide whether it is needed for the capped ne...": resolved 12-09 (z = -6.9 was inner-noise bias, see item at old l.161, itself removed).
- Removed (queue l.148): "(12-09, outline figures) The New York value at the fitted parameters, V0 = 40.17 ± 0.68, i...": resolved: capped V0 computed (NY 39.78 +- 0.63) and the battery numbers were redone with hourly runs.
- Removed (queue l.150): "(12-09) The New York panel of draft_floor_all is still pre-cap (100 draws); redraw from a...": outline NY floor panel pre-cap; redrawn 12-21 (outline audit).
- Removed (queue l.151): "(12-09) Texas mean price at bus 7293 has n* ≈ 6 (single-sample variance dominated by the s...": TX bus 7293 n* ~ 6 pre-cap; TX primary is now 7049 with n* from the reserve-curve runs.
- Removed (queue l.152): "User idea (12-09): maybe present a comparison of the error estimates from linear B vs nest...": B-vs-nested comparison: B is alarm/attribution only (12-14), not a bar in any paper figure.
- Removed (queue l.153): "Outline ~line 539: 'n^* = 145 (131 to 160)' is a 5-95% interval; switch to +-1 se to match...": outline l.539 n* interval wording; text rewritten in paper.tex.
- Removed (queue l.154): "Outline line 389 '(\precap{New York only})' reads oddly, and \precap seems to render its t...": outline l.389 \precap macro; no \precap in paper.tex.
- Removed (queue l.155): "Texas recap done 12-09 (coder): family, bootstrap, transformed_intervals summaries capped;...": 12-09 recap status note, superseded by reserve-curve reruns.
- Removed (queue l.156): "Outline ~line 343: 1/nu 0.101 and 0.160 match no pooled summer-peak fit (0.101 = NYISO WES...": outline l.343 1/nu values; text no longer in paper.tex.
- Removed (queue l.157): "Family run saved only buses 7293, 7049 (relevant to decision 001(c)); P(shed) skew-t 0.009...": pre-reserve family run saved buses 7293/7049 only; family_paired rerun with scarcity_iso supersedes it.
- Removed (queue l.158): "texas2k_bootstrap summary: shed-decomposition and tail-check sections still use uncapped n...": texas2k_bootstrap rerun with scarcity_iso (12-18); old uncapped sections replaced.
- Removed (queue l.159): "NY recap done 12-09 (coder): NY VOLL is 2000 $/MWh (not 5000). V0 capped 39.78 +- 0.63; pl...": 12-09 NY recap status note, superseded by the tracker/scarcity reruns.
- Removed (queue l.160): "NY B = 2000 nested run queued in job_queue.md: ~1.9M solves, ~40 min, 2.3 GB peak. Needs t...": resolved: NY B=2000 nested run replaced by strata runs, done.
- Removed (queue l.161): "Resolved 12-09: P(V>60) z = -6.9 is inner-noise bias in the plain reference (R = 250; one...": resolved 12-09; outline-only fill-pass instructions.
- Removed (queue l.162): "(12-09 fill pass) Texas variance ratios 28.4 (skew-t) / 12.6 (Student t) from the coder re...": resolved: TX variance ratios now in paper.tex tab:isratio (no \missing).
- Removed (queue l.163): "(12-09 fill pass) NY tab:nested lacks se of Q0 and B and both 5-95% interval columns (capp...": outline fill-pass item; tab:nested and intervals rebuilt for paper.tex.
- Removed (queue l.165): "(12-09 fill pass) Capped NY n* for V is now 127 +- 7.8 (sigma 17.29 +- 0.53); Texas family...": outline numbers (NY n* for V, family means) from pre-tracker runs, superseded.
- Removed (queue l.169): "(12-09) Four-bus family run: NY done (results/ny_family_paired_four, 400000 solves, 368 s)...": superseded: _four family runs replaced by scarcity_iso family_paired.
- Removed (queue l.170): "12-10 jk10 implemented (coder; lmpsens/nested.py, experiments/nested.py, outer_strata.py,...": superseded: jk10 pre-tracker reruns; jackknife is in the tracker runs.
- Removed (queue l.172): "Battery examples (notes/battery_examples.md): §5 numbers assume independent hours and are...": superseded: notes/battery_examples.md section 5 replaced by the hourly battery runs.
- Removed (queue l.174): "Outline number discrepancies: fig:prop_floor says n* ≈ 127 but tab:prop_nstar gives 110 ±...": outline number discrepancies (fig:prop_floor vs tab:prop_nstar); outline figure superseded.
- Removed (queue l.186): "Rebuild `notes/paper_outline.tex`: the build from the figures agent (outline figs 2-4 revi...": outline build hang of 12-14; outline superseded by paper.tex.
- Removed (queue l.188): "NY tracker-law nested run finished (results/ny_nested/strata_A_ml_tracker, exit 0, 6,042,6...": done: tracker run compared and used in paper.tex.
- Removed (queue l.193): "Midday-charge battery example: two-block day needs a parameter coupling between the 12-15...": superseded: midday-charge two-block example replaced by hourly operating points.
- Removed (queue l.195): "12-21 running: TX 7049 primary (decided, discussion_log 12-21). general agent: 7049 counte...": 12-21 status note (7049 primary), done per item at old l.198.
- Removed (queue l.196): "12-21 figures agent done: floor_bus7049 (TX reserve-curve run dir) and draft_family with a...": 12-21 figures status; draft_intervals/draft_exceed not needed after Fig 4 cut.
- Removed (queue l.197): "12-21 numbers agent done (outline_fill_1219 section 16): 17 of 22 rows from existing outpu...": 12-21 numbers status; rerun recording 7049 done (results/cap_sweep/..._bus7049).
- Removed (queue l.198): "12-21 DONE: outline rewritten with TX 7049 primary, 7293 beside it, ERCOT price-level para...": DONE status note: outline rewritten with TX 7049 primary.
- Removed (queue l.199): "12-21 Running/ready: TX inner_buses rerun (prices at all buses incl. 7049; 7293 capped pri...": done: TX inner_buses rerun exists (cap_sweep ..._bus7049).
- Removed (queue l.200): "(running) Hourly battery: design choices approved 2026-12-21 (NY commitment fixed, IS tune...": status: hourly battery runs done (NY 12-21 15:16; TX synced 12-23).
- Merged (queue l.207): "(check, same) "7 to 35%" headline vs Table spread 3.7% for TX 7293 at cap 1000: state whic..." into the item at l.204.
- 2026-12-23 (user): abstract and headline numbers switch to the 1000 $/MWh cap on both grids (the abstract still had the 12-19 VOLL shares 29% / 7-35%). P(shed) bias share is "about half" on both grids (NY 0.515, TX 0.594). n* and detection hours were also VOLL-based; recomputing at cap 1000 from saved samples (agent) before the text edit.
- 2026-12-23 (user): abstract carries as few numbers as possible, only key results: effect size at cap 1000 (NY ~28%, TX 4-19%); n*, detection hours and P(shed) share in words.
- 2026-12-23: all paper statistics move to cap 1000 (no mixed-cap tables); remaining items (tab:nested B, tab:T, other nstar rows, family table, figures) being recapped from saved samples where possible, solves queued otherwise.
- 2026-12-24: Summary text fixes done: stratified nested summaries state actual per-draw N (NY mean 3021, 2370-3640; TX mean 658, 130-1300), 11 of 13 patched (jk10, subset200 lack the sentence); bootstrap summaries titled 'Data-sampling error model'; cross_group_effect header names strata_A_ml (the runs actually loaded).
- 2026-12-24: Number trace done: experiments/paper_numbers.py -> results/paper_numbers/summary.md sources grid sizes, reserve frequencies, 1/nu medians, tab:longrecord, scan counts (7535 NY = 2035+5500, 5838 TX = 1838+4000); all match. Raw TX prices 10072-11016 stale (pre-reserve-curve); now ~6600. 0.13 = max zone tracker mean offset, not Delta'.
- 2026-12-24: NY family_paired --check-only fixed: superseded pooled-shape 'prod' arm rows kept from the earlier summary (run did not record its shape), relabelled superseded; arm means unchanged. TX summary has the same prod rows, left as is.
- 12-24 paper edits applied: cap-1000 tables, floor figure p_floor_cap1000, raw TX price 5000 (paper_numbers; queue's 6600 not in sources), test-years wording, family ratio = sd over three family means, 0.13/0.09 tracker offset wording.

## 2026-12-28 topic queue cleanup
- Removed (Decisions, TX result on fs6000 base, cap 300 / VOLL 5000 numbers): obsolete: VOLL and cap-300 headline numbers; paper statistics use the 1000 $/MWh cap on both grids.
- Removed (Running, Figures DONE 12-19): status note; the plain-variance bug it found kept as a task.
- Removed (Refresh outline numbers: pooled screening numbers in paper_outline.tex): obsolete: outline retired; paper.tex has no Spearman/33-of-34 evidence. Draft-figure deletion kept as a task.
- Removed (Tasks, notes text: distance correlation model in grids/setup.tex, Lambert/Triebe sentence, Owen/Veach/Elvira citations): obsolete: setup.tex text replaced by paper.tex, which does not cite them; the ERCOT p99 142 and Zotero ids kept.
- Removed (Tasks, exceedance curves and battery fixed-K example into write-up and slides): superseded: paper.tex has the battery section; exceedance figure cut with Fig 4 (12-22).
- Removed (Tasks, section 7 table data-sampling rows): resolved: cap-1000 update of paper.tex (tab:family data sampling column).
- Removed (Checks, NY plain mean 34.07 -> 34.06, local B bootstrap over theta0, tail-front skew-t sheds less): obsolete: old runs and the tail-front shape (superseded by the joint ML skew-t); B is not an sd.
- Removed (Later, script naming case118_nested / is_prod): partly resolved: experiments/nested.py and is_prod.py exist; leftover check kept as a task.
- Removed (Later, regenerate inner_is_validation summary after 12-08 scan fix): resolved: summary regenerated 12-21; outline's 1.09 / 1.04 quotes no longer used.
- Removed (Later, V unit in drafts): kept as a check (paper.tex says $/MWh).
- Removed (Later, c0 = 34.99 vs c = 32.49): resolved: paper.tex uses one threshold c (0.9 quantile at theta0, l.695).
- Removed (Later, family claim without a number): resolved: paper.tex l.548 gives the ratio of the family spread to the nested sd.
- Removed (Later, sigma_dist se 0.53 vs 0.51): obsolete: VOLL-era NY V number (17.29) not in paper.tex.
- Removed (Later, paper_outline.tex:624 O(1/R) bias of 7% at R=100): obsolete: outline retired; sentence not in paper.tex.
- Removed (Later, abstract "7% to 35%" and Table spread 3.7%): resolved: abstract now 28% on NY and 4% to 19% on TX at cap 1000.
- Removed (Later, abstract n* "26 to 120"): resolved: abstract says "tens to hundreds of samples"; intro gives 9 to 58 for the mean and spike probability.
- Removed (Later, conclusion "bias dominates mean and P(shed)"): resolved: paper.tex l.114, 680, 809 say "about half" for P(shed) (NY 0.515, TX 0.594).
- Removed (Later, EVPI from draws, decide where VOI goes): resolved: EVPI numbers are in paper.tex (l.741); Fig. 7 (reversal share) stays for now (user).
- Removed (Later, editor flags on cap-1000 edits with 12-23 line numbers): superseded by the 12-24 cap-1000 edits; replaced by one editor-pass task.
- Removed (Later, cap-1000 stats all computed): resolved: cap-1000 tables applied to paper.tex 12-24; remaining battery-figure question kept as a decision.
- Moved: fit_tail_check result, intro references, storage lit, battery examples, README, slides, page cap, hedge-share sources, nug order, tracker_range into "Decisions for the user"; the rest into "Tasks". "(stale?)" tags dropped.
- Added decision: retire paper_outline.tex (paper.tex supersedes it).
- 2026-12-28: battery runs (joint_hours, NY+TX, summer+winter) redone at cap 1000 for consistency with the 12-23 rule 'all paper statistics at cap 1000'; one rerun records both cap 1000 (primary) and VOLL (_voll, upper bound) so no further rerun is needed. All four go to the cluster via submit.py. TX winter not yet run, so it gets the cap from the start.
- 2026-12-28: Introduction restructured (user): opens with the problem (fast-responding participants such as batteries and VPPs plan from price distributions; the error model behind them is itself uncertain), citations from paragraph 1, Related Work subsection merged into the intro, lone Contribution heading dropped (findings list kept). Five-bus mechanism and Fig. 1 kept at the end of the intro. Battery growth sourced to the ERCOT 2025 market report (191% rise in peak hourly battery discharge, potomaceconomics2026). Paper is 12 pages (was 11), apparently from figure placement.

### 2026-12-28 — Intro error-model paragraph
- User: intro must not claim parameters change year to year (that is our analysis); argue from literature that the error model is uncertain.
- Now two paragraphs: (P2) prices come from an error model, records and probabilistic forecasts exist; (P3) a fitted model is uncertain in three ways — finite sample (xie2020), family (hodge2013, zhang2013, bruninx2014, sundar2019, hou2020), averaging over conditions (dowell2016) — with costs of misstatement (hobbs1999, lowery2012, ordoudis2016); closes "omits the uncertainty of the model itself, so it understates the true price uncertainty".
- Editor pass done and flags fixed; source checks narrowed gneiting2014 to scoring, l.48 to share of average price, sundar2019 to "rates differ".

## 2026-12-28 Intro prior-work paragraphs as a progression
User: prior work should read as a progression the field makes together, so the paper is the inevitable next step, not "they did X but not Y". Rewrote l.66-85: distribution in dispatch, then prices; sweeps show scale matters, so scale must come from data, and data give an estimate (robust OPF, reliability); sampling tools (Monte Carlo error, input uncertainty, nested); this paper. Editor pass done. Rule added as step 7 of "Fixing a choppy paragraph" in the global writing guide.

### 2026-12-30 — TX winter battery run analysed
- TX winter cap-1000 run back from the cluster (2000 draws, 2.66M solves; results/joint_hours/texas2k_is_battery_hourly_cap1000_winter_scarcity_iso_fs12000).
- The summer battery analysis (snippets in hourly_small_run_checks.md) is now experiments/battery_analysis.py (functions in lmpsens/joint_hours.py, tests in tests/test_joint_hours.py); it reproduces every summer number in the paper's battery section. Output results/battery_analysis/summary.md and stats.parquet for NY/TX summer, NY winter (VOLL) and TX winter (cap 1000 and VOLL).
- Winter s_w comes from the run's own theta0 samples (sw columns); summer s_w came from 3600 plain theta0 blocks. Risk-split se draws s_w ~ Normal(s_w, se_sw), since theta0 blocks are not stored.
- Spot-checked TX winter V0, Vbar, s_b, EVPI at K=Vbar, s_w, n*, ratio n=90 from draws.parquet: all match.

### 2026-12-30 — cap-1000 battery reruns in
- All four cap-1000 hourly battery reruns fetched (2001 draws each). experiments/battery_analysis.py now defaults to them; results/battery_analysis/summary.md and stats.parquet cover cap 1000 and VOLL. `--check` writes consistency.md: the reruns' _voll columns equal the old VOLL runs draw by draw (max diff 1e-9; one TX 7049 draw 1.2e-6), so the old summer numbers reproduce exactly.
- s_w now comes from each run's own theta0 samples. TX summer VOLL s_w is 85.4±3.1 (7293) and 64.6±3.9 (7049) vs 129.65±35.6 and 120.79±42.5 from the old plain blocks (1.2-1.3 old se); the paper's TX risk-split ratios change accordingly.
- NY VOLL is 2000 (old summary mislabelled it 5000; fixed).
- My 12-30 report labelled the risk-split ratio "parameter share of risk"; it is the ratio of the risk-averse real-time share with distribution uncertainty to that at the fitted distribution.
- 2026-12-30 (user): present summer and winter battery results together; the point is several examples (two grids, two Texas buses, two seasons), not one. Paper battery section rewritten at cap 1000 with a summer/winter table; reversal figure redrawn with summer and winter panels.
- 2026-12-30: battery section rewritten as six examples (NY 1486, TX 7049, TX 7293; summer and winter) at cap 1000, one table (tab:battery) and a two-panel reversal figure; editor flags fixed. Winter examples refit θ0 and operating points to Dec-Feb 16-19 but draw parameters with the summer ranges Δ, bus correlation and nugget (grid_cases.SEASONS); the paper states this. fig:battery stays the uncapped NY summer run, caption says VOLL 2000.
- 2026-12-30 (user): no justification for summer fits in winter runs when the winter fit can be done. Decision: fit every season-dependent input for winter (ranges Δ, bus correlation, nugget and anything else the audit finds), then rerun both winter battery runs. The partial-winter results are not for the paper.
- 2026-12-30 (user): seasonal rule: all-year fits stay all-year for winter (tracker Δ, Δ', half-lives, r, r24 are all-year); every summer fit gets a winter fit (tracker shifts 16-19 and 12-15, bus correlation and nugget, lag-1 RHO, charging hours, evening load level of the operating point, then the TX fast-start recalibration by the same rule).
- 2026-12-30 (user): NY winter unit commitment by merit order until online Pmax >= k * winter load, k = the On-Peak 2019 case's online Pmax / load (~1.15), in place of the summer-peak unit status (no published NY winter case; off-peak case is 18 GW, 232 units). Texas already commits by merit order at each load. Summer unchanged.
- 2026-12-30 (decided, under the user's seasonal rule): NY winter Pmax = case Pmax × EIA-860 (2019) winter/summer capacity ratio per unit. Using the EIA winter rating directly would also change the rating basis (case steam Pmax looks nameplate; median EIA winter/case 0.955). Texas has no winter rating source and keeps its case ratings.
- 2026-12-30 (user): EIA-860 2019 downloaded by the user into data/eia8602019/ (eia.gov blocks scripted downloads). Year 2019 matches the NY case fleet. The paper must cite EIA-860 2019; user to add it to Zotero.
- 2026-12-30 (decided, under the user's seasonal rule): the NY case Pmax equals the EIA-860 2019 nameplate rating (594/594 matched units within 1%), so it is season-neutral and stays unchanged in winter. No seasonal rating in either season. The earlier winter/summer scaling would have counted the winter gain on top of nameplate (+10.6% thermal) and is dropped. EIA-860 is cited for the statement that the ratings are nameplate.
- 2026-12-30 (user): tail check of the skew-t fit is not a problem to fix. Any fitted model is imperfect; the skew-t is a deliberately simple model. The paper says it matches the large positive total-load errors that drive prices, captures less of NY spread/skew and small zones, and that this reflects the tradeoff between parameter count and how well parameters can be estimated; a richer family could follow the data more closely. No refit, no reruns.
- 2026-12-30 (decided): production Deltas stay in uncertainty.parquet (NYISO tracker half-lives applied to both grids, as paper l.230-231 states); a committed param_table.py path now regenerates it. The ERCOT-own picks in tracking.parquet (TX log_s 0.2080, g 0.0376 vs 0.2039, 0.0416) are not used. No reruns.
- 2026-12-30 (decided): risk-split day correlation uses the within-season-year lag-24 correlation per season (parameters are fixed over a season, so the year-round pool double counts year bias).
- 2026-12-30: stage-2 IS weight bug fixed in is_ratio/is_zone_vs_pooled (stage 2 now weighted by p/q(omega2); is_prod stores log_w2 and meta.json). Zone P(shed) NY 0.000749±5.3e-6, TX 0.0182±8.9e-5, agreeing with pooled; IS vs plain variance ratio NY 299±4, TX 25.0±0.1; pooled/zone 4.57±0.48, 1.66±0.04. No paper number changed (tab:gain comes from nested inner IS).
- 2026-12-30: TX P(shed) (~0.0002) has B 0.00019 ± 0.0005. User: report it with its se like every number; shedding this rare does not drive operating decisions, so resolving it further has diminishing returns. No special wording.
- 2026-12-30: battery RHO = within-season lag-24 correlation (cell means removed, same season-year, hours 16-19), from forecast_lag.py within=True: NY 0.302 summer / 0.399 winter, TX 0.302 / 0.359. The year-round 0.455/0.485 counted year-to-year bias, which the season's fixed parameters already carry. The NY paired-diff mismatch was pooled vs year-mean correlation, not a bug.
- 2026-12-30: Incremental saves + --resume done and smoke-tested (equal to uninterrupted runs) for nested, nug_paired, family_paired, ny_bootstrap step 2, outer_is step 4; meta.json guard refuses mismatched resumes. Season audit: nested_main inputs follow the season; four robustness scripts are summer-only by design.
- 2026-12-30 (user): run the main nested analysis for winter too (NY and TX, on the cluster). Robustness checks (families, nugget, data sampling) stay summer-only unless the winter nested result differs from summer.
- 2026-12-30: winter nested = same 3-step pipeline as summer (plain B=2000 R=600 run → size_strata → stratified inner-IS run), all with --season winter; seeds NY 20261241, TX 20261242. The winter plain run uses the production settings (scarcity iso, TX fast start 10000) so the strata sizing matches the model it sizes (summer's plain run predates scarcity; allocation affects efficiency only, not bias).
