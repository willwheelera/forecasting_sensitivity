# Methods audit of notes/paper_outline.tex, 2026-12-21

Scope: whether the code computes each derived statistic as the outline defines it, and in the same way across sections and grids. Read-only audit. Small scratch checks were run on saved parquet files, with no new solves. Skipped as known: intro figure n* (l.150–176), l.1056 line penalty, and the \missing Texas items.

**Result: 9 problems.** None is a second n* error of the intro-figure kind: every n* in the outline uses the plain per-sample sd at θ0.
- One is serious for the figures: the T bars come from uncorrected ratio draws (A).
- Three are moderate: B, G and H.
- Five are minor: C, D, E, F and I.

## Checks that pass

- **n\*** (tab:prop_nstar; cap_sweep; superseded battery n* = 127). All use Var(one plain θ0 sample, capped at VOLL) / σ_dist².
  - Sources: `experiments/cap_sweep.py` cap_row sd1; the nstar_grids var1 from samples.parquet (1e5); `results/ny_nested/outer_is/strata_IS_R300top.md:12` ("Var(one theta0 sample of the estimator input) = 3.801e+04 / 299 = 127").
  - The table values match `results/nstar_{ny,texas2k}_..._scarcity_iso[_fs6000]/nstar_*.md`: NY E[λ1486] 59.1; TX 7293 26.8; TX 7049 25.6; TX P(λ7049>35.71) 8.98.
- **σ_dist**: weighted variance over draws minus the weighted mean of s2/R, with weights 1/(K n_h).
  - Clipped at 0 in `lmpsens/nested.py:8` nested_variance and in `lmpsens/outer_is.py` boot_stratified.
  - The inner variance is the IS estimator's own variance (experiments/nested.py:320 is_mean_var).
  - The se comes from a stratified bootstrap over draws.
  - T uses the k-group jackknife (lmpsens.nested.tail_corrected) in nstar_grids, item3 and nested_strata_table.
- **VOLL cap.** NY 2000 and TX 5000, with the moderate cap at 1000 on both grids (paper_outline_drafts GRIDS l.356). joint_hours caps through dcopf.capped_lmp (experiments/joint_hours.py:85,87,170).
- **IS mean.** weighted_mean_se (lmpsens/joint_hours.py:94) uses weights p/Q, with the regression adjustment on mean(w) and se from the adjusted rows. No price spread quoted in the outline is an IS-adjusted sd.
- **Battery reversal table** (l.1495–1503). Recomputed from draws.parquet, it matches exactly: 0.0230, 0.1960, 0.5255, 0.3000, 0.1165.
  - The se is binomial, which is right for 2000 iid plain outer draws (plain_latent).
  - Inner noise is small: rms inner se of V is 3.13, against a raw sd of 25.24 and a net sd of 25.04 $/MWh.
- **Best-pair change** 0.6%: bootstrap se over draws. **Revenue sd** 50.1 and **net42 sd** 26.3 match betw_sd in hourly_small_run_checks.md.
- **Hourly price sd and variance shares** (l.580–595): arithmetic and hour counts check. **Family table** (l.1335ff): the nested sds 16.9 (NY) and 14.3 (TX 7293, = 74.2/√26.8) are per grid.
- **No NY/TX pooling found** anywhere.

## Problems

### A (serious for figures): the T bars use uncorrected ratio draws
- **Where:** fig:intervals (l.1277) and the family figure (l.1393). Code: `experiments/moderate_cap_stats.py:87–98` interval_table, called from `figures/paper_outline_drafts.py:368` for draft_intervals, draft_family and draft_exceed. TX 7049 goes through `paper_outline_drafts.py:452` nested_interval_nonfirst → mc.summarize on the nested.parquet T rows.
- **Computed:** per draw, T = T*/P with no jackknife ratio correction, and the inner variance taken from Tl (linearised at θ0). The tables (tab:T, item3, nstar) use the jackknife-corrected T.
- **Measured** (scratch run on moderate_cap_draws.parquet), TX 7293:
  - Net sd 342 at VOLL and 165 at cap 1000, against the jackknife 85.0 ± 5.5 and 39.0 ± 1.3. The largest single-draw T is 11544.
  - The bar's mean is 338.2 at VOLL and 294.4 at cap 1000, against item3's 314.1 and 281.4.
  - The 5–95% interval at VOLL is 240.5–521.2; the tab:T q95 is 509.
- **NY** is barely affected: net sd 61.2 against the jackknife 62.0.
- **TX 7049 T, family figure** (nested.parquet, uncorrected): mean 93.8 against Q0 69.3, and 5–95% of 44.7–207.4; the jackknife σ is 53.8 ± 1.9. The mean marker is likely biased up; I did not compute the jackknife mean.
- **Effect:** the TX T markers and bars sit high by roughly 5–35%. The interval endpoints are near the table's. Any sd read off these draws is wrong by about 4x.
- **Confidence:** high on the inconsistency, medium on the visual size.

### B (moderate): "nested 5–95%" in tab:nested and tab:T is the raw quantile
- **Where:** tab:nested (l.1207) and tab:T (l.1249). Code: `lmpsens/nested.py:160` nested_stats, with output at l.759–765.
- **Inconsistency:** these are weighted quantiles of the raw per-draw estimates, which include inner noise. l.1281 says the draws are "shrunk to this sd, which is the estimator of the tables", and fig:intervals does shrink them.
- **Effect:** small.
  - NY E: 41.3–95.3 raw against 41.34–95.21 shrunk.
  - TX P(shed): −7.73e-06 to 0.00413 raw against 2.3e-05 to 0.00403 shrunk.
  - tab:T q95: NY 388 raw against 385.6 shrunk; TX 509 raw against 521 shrunk.
- **Confidence:** high.

### C (minor wording): the cause of the negative TX P(shed) lower end
- **Where:** l.1182 and l.1243.
- **Stated:** the negative lower end comes from "the normal approximation".
- **Actually:** it is an empirical weighted quantile of raw per-draw IS estimates, which go negative because is_mean_var centres at a reference value. Qbar < 0 in 3.6% of TX draws (minimum −3.0e-05) and in 0.85% of NY draws.
- **Effect:** the number is unchanged; the explanation is wrong.

### D (minor): tab:prop_nstar caption range
- **Where:** l.222.
- **Inconsistency:** the caption says "beyond about 25 to 60 samples", but the table includes 8.98 (TX P(λ7049>35.71)), and l.1174/1180 say "9 to 28". The caption's range applies only to the mean price; reword the caption.

### E (minor, stale code): nstar_table points at old runs
- **Where:** `figures/paper_outline_drafts.py:208` nstar_table.
- **Stale sources:** it reads ny_nested/nested_all_T_corr3 (cap np.inf, before the VOLL cap) and texas2k_nested/mixbus_T_B2000, not the scarcity_iso sources tab:prop_nstar cites.
- **Effect:** the table is not regenerated from this code. Rerunning `--only nstar` would print old numbers.

### F (minor wording): "a few percent"
- **Where:** l.67.
- **Inconsistency:** it says "a few percent", but the measured shares are 1.40% (NY) and 0.82% (TX).

### G (moderate): spike probabilities come from different runs than the rest of the battery section
- **Where:** l.1543.
- **Source:** the numbers (NY 0.0203/0.0149, TX 0.0301/0.0290) come from the evening-only runs `results/joint_hours/ny_is_prod_scarcity_iso` and `texas2k_is_prod_scarcity_iso_fs6000` (one operating point). The outline does not name these runs.
- **Rest of the section:** every other NY battery number uses the hourly production run `ny_is_battery_hourly_prod_scarcity_iso`, which gives spike mean 0.0356 and raw sd 0.0215 (net sd 0.021).
- **Effect:** NY spike mean 0.020 against 0.036 and sd 0.015 against 0.021, depending on the run. The same 0.99 thresholds (782.534 and 376.594) are used in both runs.
- **Confidence:** high.

### H (moderate): V is not the 1 MWh rule the text describes
- **Where:** l.1434 ("a 1 MWh position"), l.1448–1452 ("1 MWh of evening energy … sells in each of hours 16 to 19 whose price exceeds c").
- **Code:** `experiments/joint_hours.py:135` sets V = rev2/2. That is the 2 MWh, 1 MW rule per MWh (`lmpsens/joint_hours.py:81` battery_stats): it sells 1 MWh in each of the first two hours above c, and the rest in the last unused hours going backwards.
- **Effect:** at NY θ0, rev2/2 = 75.50, while the literal 1 MWh rule (rev1) gives 66.05 $/MWh. The means over draws are 81.78 and 71.85.
- **Fix:** the code matches the brief's definition, so fix the prose rather than the numbers. If the prose were taken as the definition, V0, V̄ and the whole reversal curve would change.
- **Confidence:** high.

### I (minor, units): best-pair loss is per pair, not per MWh
- **Where:** l.1516.
- **Code:** dpair (`experiments/joint_hours.py:139`) is the difference of two-hour price sums, i.e. $ per pair (2 MWh), but the outline quotes it as $/MWh. Recomputed: NY 0.0102 ± 0.0053; TX 7049 1.82; TX 7293 4.97.
- **Effect:** in $/MWh these are half as large: about 0.005, 0.9 and 2.5.

## Notes, not problems
- `results/joint_hours/hourly_small_run_checks.md` (last line) gives 0.026 at K = 0.6 V0. summary.md and the outline give 0.0230.
- TX 7049 revenue sd "20 … without that correction" (l.1536): the raw sd is 20.0 and the net sd 19.7, so the number holds either way.
- `moderate_cap_stats.summarize` (l.74–84) omits the (1−Σw²) weighted-variance correction. This is negligible at about 2000 draws.
