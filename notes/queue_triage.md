# Queue triage (2026-12-07)

Against notes/paper_outline.md with the two DECIDED 12-07 lines (IS into §3 as a tool; data sampling (§8) merged with family (§9)).
Replaces the 12-03 triage. Items: topic_queue.md line number + lead text (TQ), coding_queue.md (CQ), job_queue.md (JQ).
(check) = not sure.

## 1. Outline gaps and the items that feed them

### G1 Intro / literature (§1)
- TQ133 Literature digests merged: undigested arXiv papers incl. owen2019, unread leads.
- TQ145 Adaptive IS references: Zotero adds; He & Owen, Owen & Zhou 2000 summaries for literature.md.
- TQ19 Bus-correlation model vs literature: one sentence that richer methods exist, we chose a simple one; Sevlian 2018 not accessible.
- Missing: owen2019 (ALOE) read only at abstract level but cited as closest prior work (12-07 log); no paper-reader item. No item for a literature refresh since Oct 2026.

### G2 5-bus concepts (§2)
- TQ124 Slide-pass leftovers (b), (c): 5-bus Δ (bias 0.342 sd, spread 16%) vs NY/TX table; 5-bus n* has no se.
- TQ128 Spill-change leftovers: pjm5_steps, skew1d, toy_3bus numbers unchecked against summary.md.
- Missing: the 5-bus figure with linear, nested and shifted-log intervals; TQ173 covers NY/TX only.

### G3 Methods §3 incl. IS as a tool
- TQ91 Zone IS + pilot RESULT NY: pending code review; zone scans cost 5500 / 4000 solves, worth trimming?
- TQ158 Chain B: TX s1619 zone IS timed out; zone-vs-prod variance ratio not computed; delete pooled is_prod after repointing.
- JQ TX is_prod s1619 zone rerun: needed for the TX ratio on the current fit.
- TQ156 / CQ66 IS quote on slides held for the s1619 rerun.
- TQ95 Caching on NY/TX: one sentence ("caching does not pay on NY/TX") if flux/rays are cut.
- TQ108 MonitoredOPF: method description of the solver (PTDF constraint generation).
- NY score check: reported 12-03 (log 12-04 queue pruning, item (a)); the outline's "not yet reported" is stale.
- Missing: §3 text itself; the inner IS for T validation (synthetic nested/exact 0.92-0.97, TX draws 64/76 vs plain R 1e4) lives only in scratchpad 87f7759d, not in an experiment or results/ summary.

### G4 Parameter drift (§4)
- TQ124 Slide-pass leftovers (a), (e): slide 16-18 numbers vs summary.md; summer-peak tails 1/ν 0.101 / 0.160 need a home.
- TQ18 Cross-group correlation effect: now done for NY (nested_all_T_corr3 draws log s–1/ν and bias–1/ν jointly, decided 12-05; TX independent, borderline); paper needs the one-line independent-vs-correlated comparison (~−10%). The outline gap "left out of the intervals" is stale.
- TQ76 Information cutoff: state the D-2 cutoff in the data description (check).
- TQ130 README claims weakened by 2005-2026 data: check before reusing README season text.
- Missing: §4 text in the notes (no item).

### G5 Grid realism (§5)
- TQ80 ERCOT 2025 prices: RT hub p99 142 $/MWh is the comparison.
- TQ116 Texas2k operating point: setup description (base B + 4705 MW buffer).
- TQ163 Grids figures: fig8 shed scan code not reviewed; degenerate gap 59.5 ± 1.5 vs 83.8 ± 12 unreconciled (check).
- TQ178 Family tail front: fitted q99.9 above data in 9/11 NY zones, evidence for the "model tail heavier" statement.
- Missing: no item writes up TX price level (E[λ7293] 356 vs p99 142). NY downstate tail item was closed 12-03 (log line 22) as an analysis, but the mismatch (skew −0.55 data vs ~0 model) still needs a sentence in §5; no item carries it.

### G6 Main result (§6)
- JQ mix_bus T runs (tonight): T nested at 4 buses per grid.
- TQ16 T rows drop draws with k = 0: R = 100 dropped for T (12-07), but confirm the mix_bus output has no dropped draws (check).
- TQ166 / TQ180 n* and T local: T row of n* waits on mix_bus T.
- TQ170 Transformed-band leftovers (2): deconvolve inner noise (or report it) for the quantiles.
- TQ173 Shifted-log / logit interval: decided 12-03, not implemented (scratchpad transband/ only).
- TQ149 Slide 27 tail-mean linear interval negative in TX: motivates the shifted log for T.
- TQ221 Cite transforms: Brown et al. kept; log-interval source still unverified.
- TQ221 (second item) Exceedance curves over thresholds in price gaps (decided 12-04).
- TQ147 Slide takeaways ratio 1.3 / 1.5: superseded by 12-05 (side by side, not ratio); fix slides and grids fig2.
- Resolved, outline stale: rho and η are in the current nested runs (results/ny_nested/nested_all_T_corr3 and texas2k_nested/nested_all_T2, summary "'all' = bias + spread + tail + skew + rho + nug"). NY P(shed) 0.0004 vs 0.00058 resolved 12-04 (0.00058 is the mean − Q0 column; θ0 now 0.00073 on s1619).
- Missing: (1) results/{ny,texas2k}_nested/nested_all, cited as §6 evidence and holding nstar.md, no longer exists; n* must be recomputed on corr3 / T2 (or mix_bus). (2) No item for a local-vs-nested cost comparison in solves on NY/TX (the 118-bus cost item G8 was dropped).

### G7 Family comparison (§8 + §9 merged)
- TQ88 TX family paired: the tailfront skew-t arm fails the moment check (max |sd ratio − 1| 0.28, COAST sd_fit 1.216); possible standardisation bug, check before use.
- TQ178 Family tail front NY: which families and fits.
- CQ72 Data-sampling threshold mismatch (32.46 vs 32.49, 235.42 vs 234.97): align thresholds.
- TQ173 Shifted log also fixes the bootstrap excess interval below 0.
- Missing: the comparison figure itself (bar / points / bar per statistic); no item. The NY family result is on bus 1486 only (check whether all four buses are needed).

### G8 Battery discussion (§11)
- TQ222 Battery fixed-K example: battery_threshold.py reads inner.parquet from results/ny_nested/nested_all_IS_inner, an inner-IS run on NY superseded by plain inner sampling (12-04); recompute on the current run.
- Missing: dispatch flip share (no item). The outline §11 still describes hold-vs-sell with cost d = 2, while the 12-04 log reframed it (no holding cost) and chose commit-at-K = 44.

### G9 Notes structure
- TQ27 Notes rewrite of sec:case118: drop instead (118 out); lmp_sensitivity.tex sections 1862-2842 are 118-bus.
- Missing: no item restructures lmp_sensitivity.tex to the outline.

### G10 Stale numbers, final rerun
- TQ82 NYISO full rerun / TQ86 ERCOT reruns: summary vs paper/README checks.
- TQ126 README results update.
- TQ175 Redraw figures after band → interval sweep.
- Missing: a single "rerun all" list (no item).

## 2. PAPER-other
- TQ135 sub-bullet: skew-t fits pinned at maximum skew and 4 NYISO cells at the infinite-variance edge (§4/§5 credibility) (check).

## 3. NOTES (later or next paper)
- TQ38 Forecast-model items (b)-(d); TQ40 (b)/(c) leftovers; TQ42 correlation seasonal curve LOYO; TQ44 ERCOT c(d) season curve.
- TQ66 xie2025 result; TQ68 cite xie2025.
- TQ74 90-day study as benchmark.
- TQ93 Caching vs Ng/Misra; TQ97 Region cache; TQ99 Basis bits; TQ101 basiscache review.
- TQ110 Quadratic generator costs.
- TQ114 5-bus near-corner side finding.
- TQ122 Slides overfull boxes; TQ124 (d) grids.py save() helper.
- TQ135 Load scale L.
- CQ71 Tabulated JF CDF derivatives (speed only).
- CQ15 Large-nu skew-t gradients (deferred).

## 4. DROP
- TQ17 Nested draws with rho and nug: done, in corr3 / T2 runs (12-05).
- TQ34 Leftovers from NY/TX grid-case runs: empty header; sub-items closed 12-04 pruning.
- TQ46 Bus correlation fit result, TQ48 Bus-corr ADOPTED: superseded by the s1619 distance model (12-04).
- TQ50 Reference forecast ADOPTED, TQ52 parameter table: decided.
- TQ54-64 Skew-t shape steps: superseded by tracking Δ.
- TQ70 Zone parameters into 118-bus: 118 only.
- TQ72 Cross-parameter tracking correlations: done, reported 12-04.
- TQ78 NYISO full period: done.
- TQ84 nyiso_2002 reruns: data not used.
- TQ104 One-direction LR reweighting: 118 only.
- TQ106 Bias-spread −0.46: superseded (12-04 cross-parameter entry; −0.46 was slow movements on 118).
- TQ112 Mean-shift components: declined 11-16.
- TQ120 Full notes stale audit: stale parts are 118-bus.
- TQ141 Measured-errors leftovers: pjm5 90-day and case118_is_prod.
- TQ152 Coder inner IS for λ > c: superseded by mix_bus design (12-07).
- TQ154 Nested reruns with saved samples: done; block test moot since R = 100 dropped for T (12-07).
- TQ164 Evening chain 12-03, TQ165 tailfront tz.py: done and read.
- TQ168 Slides update 12-02: presentation past.
- TQ184-219 Archive 118-bus items (case118_is_prod, bus-to-zone, G8 cost, hour/season scaling ×2, stale 118 numbers ×3): 118 dropped 12-04.
- TQ27 Notes rewrite of sec:case118: 118 dropped (listed under G9 for the restructure).
- CQ67 nug range: done (TX s1619 paired runs, 12-04). CQ69 Higham: done, robustness check only. CQ22 IS ratios on pooled fit: superseded by the s1619 rerun (G3).
- CQ8 remainder (NY/TX zone b): done (CQ19).
