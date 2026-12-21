# Coding queue

Coding tasks that need no decision from the user and can run whenever time and tokens allow.
Take them roughly in order (earlier items unblock later ones).
Each goes to a coder agent, then code-reviewer; long runs go to background shells, serial (parallel runs distort timings).
When a task finishes, remove it here; if its result needs discussion, add a topic to notes/topic_queue.md.
Discussion topics stay in topic_queue.md.
Work the queue continuously, one task at a time: when one finishes (including review), start the next without asking, and report quietly.
New code-only follow-ups go here, not into the topic queue.

## Reruns (stale results)

1. Done 2026-11-24: forecast_gas/lag/holdout/pooling and figures/forecast_test.py use the dataset NAME (nyiso paths unchanged).
2. ERCOT and NYISO reruns done 2026-11-24 (ERCOT forecast_* with the missing-cell fallback: 96 cells, 2021 winter/Feb -> 2019; figures/forecast_test.py now dataset-aware, ERCOT panel NCENT). nyiso_2002: all failed, waits on topic_queue decision (NYC/LONGIL start 2005).
3. Done 2026-11-24: bias folder summary paths fixed; reruns (nyiso + ercot bias_tracking/hourblock/hour, case118_nested, case118_is_prod 1977 s, pjm5_steps + figure) all rc=0.
4. Done 2026-11-25: hard-coded results numbers in case118_nested, bias_tracking, spread_tracking now read from results at run time (clear errors if missing; ERCOT skips the NYISO-only size model). Reruns nyiso+ercot bias/spread_tracking, case118_nested, pytest -m slow all pass.
5. Done 2026-11-25 for NYISO vs ERCOT (topic queue); nyiso_2002 waits on the zones decision.
6. Done 2026-11-25: span_sweep and cost_compare read the parameter model from results (sweep_reference_changes: Delta_b 0.233 NYCA total, Delta_s 0.179 per zone r 0.074, Delta_z 0.113) and n* from the sweep table; both rerun.
7. Done 2026-11-25: README NYISO measured-error bullets updated to 2005-2026 data (results/nyiso_errors, nyiso_params summaries).


## New methods

8. Done 2026-11-25 (reviewed; log s at fixed b; full run 481 s, results/case118_sensitivity_basebias/, b = +0.3097). Remaining: same for the NYISO and ERCOT model redo. User decision 2026-11-25 for those cases: use the actual geographic mapping, each bus taking its own zone's b (same season x hour-block cell). NY: data/UW_PERFORM_NY/bus_zones.csv (ny_case) with NYISO zone b; Texas2k: bus area column 6 = ERCOT weather zone 1..8 (data_prep/texas2k_zones.py) with ERCOT weather-zone b from data/ercot_errors_inuse.parquet (zones COAST..WEST). The 118-bus common-b rule below applies to case118 only. User decision: one common bias at every bus (no bus-to-zone map; 'it's only the starting value'), taken from a single season x hour-block cell rather than the all-hours mean (less chance of errors cancelling). Default cell summer 16-19 (peak), load-weighted over NYISO zones from results/nyiso_params/variation.parquet. mu_i = b sd_i in case118_sensitivity (base model and perturbed()); --base-bias flag, outputs to results/case118_sensitivity_zonebias/; compare bands with the zero-bias run. Label raw-forecast base point vs bias-corrected (zero) base point.
9. Done 2026-11-25: experiments/xie2025.py -> results/nyiso_xie2025 (reviewed, NaN-sum fix, rerun 16 s).

10a. Done 2026-11-25: lmpsens.matpower.ny_case(), data_prep/ny_zones.py -> data/UW_PERFORM_NY/bus_zones.csv (zones from NYISO_MOD2MAP.xlsx; H/I letters swapped in that file, fixed), tests; shares within 1.2 pt of NYISO 2019 summer.

10b. Done 2026-11-25: lmpsens.matpower.texas2k_operating_point(base='B', buffer_mw=4705, gas_target=26.5) is the default (net load 60,001 MW, shed 0, median LMP 35.17 $/MWh; wind/solar Pmin set to 0 so sampled renewables stay feasible; 41 MW congestion curtailment at base; returns seg_unit/seg_fuel for perturbing renewables). Reviewed; tests 259 pass.

## Code health (from the 2026-11-24 review)

10. Done 2026-11-25: one band() in case118_nested (exact/Hutchinson chi-square noise, debiased influence variance, pooled 'all' row); sensitivity, bias_spread_corr, span_sweep, cost_compare, hour_scale, lr_directions use it; all seven rerun rc=0.
11. Done 2026-11-25: tests for load_all, build_grid, cell_stats->base_sd, copula large-nu, nonzero-alpha GAS, IS mixture weights, solve counts (reviewed). Review found a GaussianCopulaT bug: for nu >~ 60 from_latent returned NaN (t table ran to |y|=1e6, logsf underflow); fixed with a finite table end, log-tail helpers, _t_marginal now returns dT/phi; pjm5_steps rerun (shifts ~1e-6).
12. Done 2026-11-25: forecast_pooling.pooled_params/shrunk_wide take a validated `variants` subset; forecast_gas.main builds only pool_kalman (load_all 45 s -> 16 s, frame bit-identical, reviewed).
13. Done 2026-11-25 (review fixes in; tracking summaries identical, IS weights agree to 9e-16): Consolidation: one t log-density (scoring.t_logpdf; copies in distributions.py:181, params.py:150, forecast_lag Fast); BLOCKS/SEASONS into period.py; shared report/fmt/per_fold helpers for ~8 tracking scripts; three defensive-mixture weight functions in importance.py; case118_is/is_prod f3/pm/sdiv, VOLL, seeds, nested draw loop; two threshold functions.
14. Done 2026-11-25 (actual = load(1 + s x), bias in the forecast; reviewed; params rerun for the synthetic-check table): params.synthetic scaled sd by a forecast-like 1000 MW (log_s ~0.025 off, harmless).
16. Done 2026-11-25 (rerun rc=0, 1968 s; design-study seed now default_rng([SEED+1000, d, rep])): case118_is_prod.py:58 hard-coded the old sweep model (0.23 / 0.14 / 0.30); switch it to case118_nested.sweep_reference_changes() and rerun (~33 min).
15. Deferred: large-nu skew-t gradients (SkewT score g column cancels above nu ~1e8, cdf_grad g column 6x off at nu = 1e6; distributions.py ~590, ~681-695). No fit gets near that range.

## NY / Texas2k cases (user decisions 2026-11-25, after the smoke test in scratchpad case_smoke/)

17. Done 2026-11-25 (reviewed, fixes in; lmpsens/buscorr.py, experiments/buscorr.py -> results/{ny,texas2k}_buscorr/, data_prep/texas2k_bus_coords.py; tests 291 pass). Bus-pair correlations from the zonal fits, as for case118 but with real geography: approximate bus-pair rho as a function of distance (km between bus coordinates; NY lat/lon in data/UW_PERFORM_NY/bus_zones.csv, Texas2k from the case/AUX substation coordinates) and choose its parameters so the zone-level correlations implied by the bus model (zone error = sum of its buses' errors) reproduce the observed zonal correlations (results/nyiso_distance, results/ercot_distance; summer 16-19 cell where seasonal). Sensitivity parameters for rho then live on the distance function (few parameters), not per bus pair. Not the smoke test's ad hoc 0.9 within-zone value.
18. Done 2026-11-27 (price-region cache prototyped and benchmarked; the decision on caching is a topic in topic_queue.md).
19. Done (NY and Texas2k run through the case118 scripts with per-zone b; nested and IS runs made).
- NY pooled buscorr rerun: Done 2026-12-02 (exit 0; all parquet fits identical; summary now lists worst 5 pairs under the chosen ns_exp_size model, chi2/dof 4.76; timings 2x at 2 cores).

## Reference forecast (user adopted gas_both_harm_blend, 2026-11-26)

20. Done 2026-12-02 (reviewed, fixes in): figures/forecast_harmonic.py -> results/forecast_harmonic/, blend NaN test, README "Forecast-model results" section.

## Parallel is_main follow-ups (re-review 2026-11-28; no correctness issues)

21-22. Done 2026-11-30 (pool barrier + fail-fast abort, assert, n>=2 guard, nested_main pool + --workers with wall/CPU time in summary, case118 --workers>1 errors, tests; pytest 390 pass + slow). Reviewed and fixed. spread_tracking.py rerun with computed Reading sentences.
- grid_cases.solve_blocks pipelining: Dropped 2026-12-02 (user: not worth it below a 2x gain; idle-worker loss is at most ~1.6x with 5 tasks on 4 workers). Use a larger --block, so there are many tasks per block, if it matters.
- Region polytope cap: Done 2026-12-02 (reviewed, fixes in; --region-cap 2000 for case118, error for ny/texas2k; 1e5 check: RSS 3.65 -> 1.62 GB, identical estimates, 0 boundary samples, 867 cap re-solves reported separately). Serial re-time 2026-12-02 (idle machine, n-plain 1e5): cap 2000 103 s wall / 1.62 GB vs no cap 124 s / 3.65 GB; estimates identical, same region ids, 0 boundary. Full suite 454 passed (8 min 19 s).

## Slides 25-28 follow-ups (2026-12-02)

23. Done 2026-12-02 (reviewed, fixes in): nug_paired.py --case texas2k; header label swap fixed (values were right); TX run sized in job_queue.md.
24. Done 2026-12-02 (reviewed, fixes in): ny_bootstrap.py reports excess, P, T with two-level and predictive bars (results/{ny,texas2k}_bootstrap). Recheck done 2026-12-02: with --nested nested_all the excess rows fill (ny, texas2k exit 0; results now from nested_all). --nested default is now nested_all for both cases (2026-12-02).
25. Done 2026-12-02 (reviewed, fixes in): experiments/tail_band.py -> results/{ny,texas2k}_tail_band, 0 new solves; unresolved rows report an upper bound.

- Slides 25-28 (2026-12-03): METHOD_CASES -> nested_all and tail-mean slide done 12-04. Held: slide IS quote /185 -> new numbers after the s1619/zone is_prod rerun.
- **Tabulated JF CDF derivatives in grid_cases (decided 2026-12-04).** grid_cases.sample calls copula_score_parts with qab=None (exact central differences of betainc, ~95% of ~7 ms/sample in NY). Use the tabulated tab0.dF_over_phi(z) by default, as the 118-bus path does; first check table vs exact scores at sample points and pass the numerical-derivative test. Also skip tail/skew scores when a run needs only bias/spread. Report per-sample time before/after (serial, small n).
- **Tail-mean slide (27) linear-response bar: DONE 12-05 (figures agent; figures/grids.py _tail_ranges; slides rebuilt).** Linear T0 ± 1.645B: NY1486 4.5-102 (nested 32.6-152), NY1493 7.9-97 (31.6-155), TX7293 -1144-3859 (241-4976), TX7049 -19-1090 (41-1430). Linear and nested T use the same c; the data-sampling bar uses nested_all theta0 q0.9 (32.46/235.42/38.61 vs 32.49/234.97/38.29), small. Remaining: UNBLOCKED: chain A tail_band reruns on nested_all_T done 12-04 (rc 0). Also note threshold mismatch: nested T run c = 32.49/234.97 vs data run 32.46/235.42 (labels show nested).
- family_paired.py moment check (12-07): compare the arm sd against the exact moments (or a robust statistic) and flag zones with left tail index < 4, instead of max |sample sd ratio − 1|, which is noise-dominated there (scratchpad ac54f540/tx_skewt_check.md).

## Low priority

- --extend <run dir> for experiments/nested.py: read the saved run's thresholds c and inner IS proposal, draw new outer samples with a new recorded seed, append to the run's parquets and re-summarize, so batches pool (user 12-11, low priority).
- grid_cases.py: `tagged` and `add_price_model_args` are defined twice (around l.276/297 and 291/306). With `--fast-start-mw` but no `--scarcity`, `centre_tag` falls back to mixbus_T_B2000_ml instead of strata_A_ml_inner_tracker_fs6000 (production is unaffected). (code review 12-18)
- status.txt logs rc of the wrapper, not the job: fam_ny crashed but logged rc=0 (results/runlogs_1218/run_reserve_reruns.sh). Fix the run() helper before reusing it.
