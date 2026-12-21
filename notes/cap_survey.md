# Which results change under the price cap min(lambda, VOLL)

Scan: every results/**/*.parquet (excluding isw_* and pytest dirs), count of lmp* entries > VOLL + 1e-6.
VOLL: NY 2000, Texas 5000, 118-bus / 5-bus / toy 1000 $/MWh. Log: survey_scan.log (158 files, 89 with none above).

## Headline
- Only NY (bus 1486, also 651 in mixbus runs) and Texas (bus 7293; 7337, 6320 in mixbus_smoke) have samples above VOLL in material numbers.
  All statistics on those buses that average the price itself (E[lambda], excess E[(lambda-c)+], tail mean T, nested Qbar of these, E[lambda_up], E[lambda_dn]) change.
  P(shed), P(lambda > c) and the threshold c are unchanged unless c >= VOLL.
- 118-bus: no samples above VOLL in case118_nested, case118_is_prod, case118_buses/allbus. case118_is regions: 13 of 13588 regions have a bus LMP > 1000 (max 1358); case118_sampling: 1 of 721 regions (lmp_max 1109). Expect negligible change; recompute from region tables if needed.
- 5-bus (pjm5_models, pjm5_risk, pjm5_sampling, pjm5_nested, pjm5_steps, pjm5_skew1d, pjm5_slides1d, toy_3bus*): no price above 1000 in any saved region/sample table. Unchanged.
  pjm5_flux(_solitude30): 17/263 regions at B (1727) and 6 at D (2440); 1232 boundary contributions have a side > 1000 but their values are ~5e-8 (max ~1e-6), far layers. Flux sensitivities change negligibly.

## NY / Texas: fraction above VOLL and recomputability
Raw lmp is saved in every samples.parquet below, so theta0 statistics are recomputable by capping the column (with log_w where present).
| results dir | rows | > VOLL (bus) |
|---|---|---|
| ny_is_prod | 1.2M | 56204 (1486) |
| ny_is_zone (+s1619, small) | 1.2M / 30k / 2k | 78976 / 10284 / 684 |
| ny_nug_paired | 3.0M | 827 |
| ny_family_paired | 400k | 287 |
| ny_bootstrap | 7728 | 4 |
| ny_nested/nested_all_T_corr3 (paper source) | samples 100k / nested 100k | 66 / 122 |
| ny_nested other variants (T, IS, higham, skewt, tilt*, mix*) | 20k-100k | 16-66 samples; nested 16-1232 |
| texas2k_is_prod | 1.2M | 75280 (lmp_dn only 2) |
| texas2k_is_zone (+small) | 30k / 1k | 9448 / 317 |
| texas2k_nug_paired (+s1619) | 900k each | 16977 / 12439 |
| texas2k_family_paired | 400k | 4888 |
| texas2k_corr_check (+s1619) | 20k each | 381 / 241 |
| texas2k_bootstrap | 3308 | 47 |
| texas2k_nested/nested_all_T2 (paper source) | samples 100k / nested 100k | 1192 / 3412 |
| texas2k_nested mix*/tx1*/skewt | 20k-100k | 224-1785; nested 596-1045 |

Texas raw prices reach 10072-11016 $/MWh, i.e. about 2x VOLL, so Texas E[lambda] and T move a lot; NY raw prices reach ~2160 (8% over), so NY moves little.

Recompute vs rerun:
- theta0 statistics, IS estimates, family/nug paired, bootstrap: recompute from samples.parquet (raw lmp, log_w, arm saved).
- Nested statistics: nested_samples.parquet stores per-draw inner lmp0 (plain inner runs, no weights), so nested Qbar/B for those dirs are recomputable with _nested_groups(voll=...). Inner-IS nested runs (nested_all_IS*, mix*, tilt*, is_*) need their inner weights; only nested_all_IS_inner/inner.parquet (12333/200k above) stores them, the rest need a rerun.
- Aggregate-only tables (transformed_intervals, exceedance_curves, cross_group_effect, inner_is_validation texas.parquet, nstar.parquet, battery/): no lmp columns; rebuild from the upstream dirs above after those are recomputed.

## Prose affected
- notes/paper_outline.tex: Table at l.100-103 (E[lambda_B] NY 23.3, ERCOT), l.241 (Texas E[lambda_7293] = 307), table l.274-279 (E[lambda_1486] 5.44, Texas E[lambda_7293] 387 +/- 44, 188 +/- 10), n* table l.310, transformed intervals, exceedance curves, cross-group table. P(shed) rows unchanged. l.231-233 already states the cap decision.
- README.md l.189: Grids section numbers from ny_nested/nested_all_T_corr3 and texas2k_nested; texas2k_bootstrap, family_paired references.
- notes/lmp_sensitivity.tex: cites pjm5_* and case118_* only; essentially unchanged (case118_is: 13 regions above VOLL).
