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
