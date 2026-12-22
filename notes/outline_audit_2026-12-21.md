# Outline number audit, 2026-12-21

Scope: notes/paper_outline.tex (1632 lines), read-only. Coverage: every number in the intro Effect and sample-count bullets, tab:prop_nstar, Grids, Results (tab:spread, spread_PT, nested, tail, gain, family, cap sweeps, B values) and Battery was matched to a source. Intro literature citations (l.320-560, numbers quoted from other papers) and the Method tracking and parameter-range numbers (l.715-967) were only spot-checked (Delta table, tracker rms, n_tests, cross-correlations, held-out table were not traced line by line); marked "spot" below. Nothing was re-run.

Line mapping note: lines are from `grep -n` of the current file.

## Non-OK rows (most serious first)

| outline line | claim (short) | outline value | source file:line | source value | status | note |
|---|---|---|---|---|---|---|
| 1543 | prob. max price over hours 16-19 exceeds 0.99 quantile, NY | mean 0.0203, sd 0.0149 | results/joint_hours/ny_is_battery_hourly_prod_scarcity_iso/summary.md (spike_0 row) | mean 0.0356, sd 0.0215 (se 0.0005) | STALE | 0.0203 / 0.0149 is the 12-18 evening-only run results/joint_hours/ny_is_prod_scarcity_iso/summary.md:11. Current hourly run differs by 75%. |
| 1543 | same, Texas bus 7293 | mean 0.0301, sd 0.0290 | results/joint_hours/hourly_small_run_checks.md (TX 7293 spike) | mean 0.031, betw_sd 0.030 (20 draws) | STALE (likely) | Old evening-only value; the hourly small run gives 0.031/0.030. Texas hourly run is only 20 draws; the TX 0.0301/0.0290 was not located in any current file. |
| 1619-1627 | reversal figure draft_reversal.pdf and caption | V0=39.78, 3100 draws, "capped", fig mtime 12-09 16:43 | results/joint_hours/ny_is_battery_hourly_prod_scarcity_iso/summary.md | V0=75.50, 2000 draws, reserve curve | STALE | Figure and caption are from a pre-reserve-curve run, older than the hourly run (12-21 15:16). Same stale V0 at l.1622. |
| 1610-1612 | "median inner se of V 1.15; between-draw sd 17.29 +- 0.53" | 1.15, 17.29 +- 0.53 | no current source found | (current hourly V sd not in summary; rev_0 sd 50.5 per 2 MWh) | STALE | Numbers belong to the old 3100-draw capped run (same block as the 39.78). |
| 174, 279, 286, 291 | battery budget / value figure (draft_budget2) | V0 39.78 +- 0.63; "3100 parameter draws, no reserve curve"; 99% quantile 119 | caption admits "Draft ... a run without a reserve curve, to be regenerated" | current NY V0 = 75.50 | STALE | draft_budget2.pdf mtime 12-09 14:17. l.291 says three V values from different runs (39.78, 75.5, 54.73); only 75.5 is current. |
| 268 area (draft_battery2.pdf) | battery figure | n/a | caption: "earlier version ... to be redrawn"; pdf mtime 12-09 15:00 | | STALE | Figure older than every reserve-curve and hourly run. |
| 132, 139 | draft_regions.pdf, "about 9% under the fitted model, 29% under the shifted model" | 9%, 29% | none found | | STALE / NO SOURCE | pdf mtime 12-09 14:36, before the 12-17/18 reserve-curve nested runs. Percentages not in any current summary. |
| 147 | draft_years.pdf | n/a | pdf mtime 12-10 16:33 | | STALE (check) | Older than current tracking and nested runs; not traced to a script run. |
| 1472, 1473 (tab:V) | Texas V0 and Vbar | 7049: 37.9 / 42.8; 7293: 182.8 / 189.7 | results/joint_hours/hourly_small_run_checks.md:35, 39 | 37.886 / 42.806 +- 2.240; 182.819 / 189.665 +- 3.436 | OK (small run) but see note | From the 20-draw hourly run, not production. Marked \missing in text (l.1477 known). Vbar has se 2.2-3.4, not shown in the table. |
| 1502, 1503 (tab:reversal) | Texas 7293 reversal shares and K | K 181.75 / 222.13, shares 0.002 / 0.093 | results/outline_fill_1219/summary.md:80-85 | K = 0.9 / 1.1 x V0 201.94 | STALE | Old evening-only run with V0=201.94. Same table sets 7293 V0 = 182.8 at l.1473, so the table is internally inconsistent. The text at l.1485 admits it. TX hourly run exists (results/joint_hours/texas2k_is_battery_hourly_scarcity_iso_fs6000/summary.md, 20 draws, V0 182.82). |
| 1226 vs 1375 | NY E[lambda1486] at fitted parameters | 58.3 +- 0.41 (tab:nested) vs 57.6 +- 0.4 (tab:family, skew-t, 100000 samples) | results/ny_nested/.../error_table.md:13 vs results/ny_family_paired_scarcity_iso | 58.28 vs 57.6 | consistency note | Different samples (nested theta0 samples vs family run); difference 0.7 is about 1.2 combined se. Same for P(shed) 0.00054 vs 0.00045. Not an error, but the same quantity has two values; caption of tab:family says what it is. |
| 1375-1384 | tab:family 100000 samples, Monte Carlo se | given | | | note | OPF solve counts given in text ("300000 solves in all"). OK. |
| outline_fill_1219 sec.1 vs sec.13 | NY 1486 share of total price variance | outline l.588: 1.40% +- 0.04% | results/outline_fill_1219/summary.md:131 (sec.13) 0.0140 +- 0.0004; sec.1 ratio Var(E)/E[Var] 0.0142 | 1.40% | OK | The two are different definitions (share of total vs ratio). Outline uses the share of total; consistent. |
| 1050-1056 | NY line penalty | | | | known | Being handled. |
| 150-176 | intro figure caption | | | | known | Being rewritten. |
| 1035, 1138, 1433, 1477, 1506, 1519, 1537, conclusion | \missing markers | | | | known | Waiting on Texas cluster runs. |

## OK rows (source matched, current run)

| outline lines | claim | value | source | status |
|---|---|---|---|---|
| 226-250 | tab:prop_nstar all cells, intervals, c, P(shed) 485 [363,626] and 60.6 [36.9,89.2] | as printed | results/nstar_ny_strata_A_ml_inner_tracker_scarcity_iso/nstar_ny.md; results/nstar_texas2k_..._fs6000/nstar_texas2k.md | OK |
| 570-600 | Effect bullets: TX 7049 36.8, sd 13.0 (35%), se 0.58; NY 58.3, sd 16.9 (29%), se 0.26; 5-95% 33.8-65.1, 41.3-95.3; 7293 sd 14.3/196 = 7.3% | as printed | results/*_nested/strata_A_ml_inner_tracker_scarcity_iso*/error_table.md, summary.md:68-69 | OK |
| 588 | variance share 1.40% +- 0.04% NY, 0.82% +- 0.06% TX | | outline_fill_1219/summary.md:131-132 | OK |
| 599, 1057, 1079 | shortage 1893 / 100000 TX, 7961 / 100000 NY | | nested summaries | OK |
| 1226-1240 | tab:nested rows (NY 1486, TX 7049, TX 7293): Q0, nested mean, sd, B, 5-95 interval | | error_table.md of both current runs | OK |
| 1203-1213 | n* ranges 9-28 TX, 48-59 NY; T 62-214 TX, 238-344 NY | | nstar files | OK |
| 1178-1195 | shares 35.3% +- 1.6%, 7.3%, 3.7%, 27.7% +- 0.5%, 29.0%, 15.93/57.51, 16.92/58.28, 7.251/195.3, 14.33/196.1 | | cap_sweep/ny_strata_A_ml_inner_tracker_scarcity_iso/summary.md, cap_sweep/texas2k_..._fs6000/summary.md, outline_fill_1219/summary.md sec.15 | OK (NY cap 1000, not 250; no cap 250 remains in the outline) |
| 1145-1156 | tab:spread_PT shares 39.7, 21.8 / 23.0, 111, 77.5, 59.6, 14.8 / 31.2 | | outline_fill_1219/summary.md sec.3, 15, 16 | OK |
| 1038-1049 | 57.51 +- 0.38 / 61.74 +- 0.26 (NY cap 1000), 58.28 / 62.82 (VOLL), TX 7049 36.76 / 42.39, 7293 195.3 / 197.6 and 196.1 / 201.8, +4.2 nested, 0.8 at theta0 | | cap_sweep summaries, error_table.md | OK (TX 7049 cap-1000 row \missing, known) |
| 1026-1030 | 99.9th percentile of non-shed prices 967.19 +- 0.05 NY; 148.34 +- 25.37 (7049); 398.98 +- 71.37 (7293) | | outline_fill_1219/summary.md sec.2, 16 | OK |
| 1200-1220, 1316-1330 | gain G table, G=0.50 for P(7293>c), 37.0% vs 13.0%, ESS 0.53 | | outline_fill_1219/summary.md sec.10 | OK |
| 1294-1296 | cap-sweep n*: 58.1 +- 1.7 / 59.1 +- 1.8 NY; 30.8 +- 1.8 / 26.8 +- 2.3 TX 7293 | | cap_sweep summaries | OK |
| 1296-1304 | mean shifts 4.55 / 5.63 / 5.65, VOLL x change in P(shed) 0.52 / 3.7, P(shed) 0.00054 / 0.000799 / 0.0002 / 0.000945 | | error_table.md, shed_split summaries | OK |
| 1090-1100 | shed split: NY 0.3212, 0.1218, 0.1994, 38%; TX 0.5792, 0.1349, 0.4443, 23%; theta0 0.05498, 0.163, 0.04752; P(any shed) 0.0007988, 0.0009454 | | results/shed_split/*_scarcity_iso*/summary.md | OK |
| 1076-1083 | TX shed 0.0002 +- 4.5e-05 vs 1.8% old base | | shed_split, texas2k_nested/strata_A_ml_inner_tracker/summary.md:34 (0.0181) | OK |
| 1015-1022 | grid sizes 1446 / 1165 buses, 11 / 8 zones, forecast LMP 32.32, 35.20, 183.55 (outline: 183.5 at l.1008, rounding) | | nested summaries line 5-7 | OK |
| 995 | NY percentiles 1440 / 1537 MW, 2071 / 1968, skewness -0.3026 / -0.5527 | | results/ny_bootstrap_scarcity_iso/summary.md:120-122 | OK |
| 1160-1170 | IS variance ratio, P(shed) Student-t etc., 0.0004656, 0.001539, 0.000162, 0.004376 and ratios | | outline_fill_1219/summary.md sec.14 | OK (spot: table values copied only from the sec.14 header; individual cells not each re-read) |
| 1531, 1540-1548 | NY battery: V0 75.50, curve 0.0230 / 0.5255 / 0.1165, K values, rev sd 50.1 on 151, net42 26.3, pair loss 0.010 +- 0.005, 0.6% of draws; TX pair loss 2 and 5 (1.816, 4.965), TX rev 20 on 76 | | results/joint_hours/ny_is_battery_hourly_prod_scarcity_iso/summary.md; hourly_small_run_checks.md | OK (current hourly production run; 4032316 solves) |
| 1472-1474 (NY row) | NY V0 75.5, Vbar 81.8 | | hourly summary V0 75.50; checks file predictive mean over 20 draws 81.17; production Vbar 81.78 per known caption note | OK |
| 1363-1372 | family differences in P(shed), data-sampling intervals | | results/ny_family_paired_scarcity_iso, results/ny_bootstrap_scarcity_iso | spot only |

## Figure freshness (graphicspath: fig_drafts, results/pjm5_models, pjm5_steps, nyiso_errors, grids_figures)

| figure | mtime | data it reads | status |
|---|---|---|---|
| floor_bus1486.pdf | 12-19 17:03 | NY scarcity_iso run (12-18 03:15) | OK, newer than data |
| floor_bus7049.pdf | 12-21 10:53 | TX fs6000 run (12-18 12:55) | OK |
| floor_bus7293.pdf | 12-19 17:11 | same | OK |
| draft_floor.pdf | 12-21 16:05 | rewritten caption, known | known |
| draft_family.pdf | 12-21 10:54 | family runs | OK |
| draft_intervals.pdf, draft_exceed.pdf | 12-20 10:41 | cap 1000 regenerated per outline_fill_1219 sec.15 | OK |
| draft_map.pdf | 12-19 17:07 | grids | OK (not traced) |
| tracking_year.pdf | 12-16 18:40 (results/nyiso_errors) | tracking data | spot only |
| draft_regions.pdf | 12-09 14:36 | pre reserve curve | STALE |
| draft_years.pdf | 12-10 16:33 | older | STALE (check) |
| draft_budget2.pdf | 12-09 14:17 | 3100-draw capped, no reserve curve | STALE |
| draft_battery2.pdf | 12-09 15:00 | earlier version | STALE |
| draft_reversal.pdf | 12-09 16:43 | 3100 draws, V0 39.78 | STALE |

## Internal consistency

- NY E[lambda1486] at theta0: 58.3 (tab:nested) vs 57.6 (tab:family): see above; different runs of 100000 samples, within 1.2 se.
- NY and TX never pooled in any number checked.
- Tab:V (l.1472) uses TX 7293 V0 182.8; tab:reversal (l.1502) uses K derived from V0 201.94: inconsistent within one section.
- Vbar Texas values carry no se in the table although the checks file gives 2.2 and 3.4.
- OPF solve counts: nested tables give 6042620 / 1316990; battery NY gives 4032316; TX small battery run has no solve count in the outline (20 draws only).
- No cap 250 NY values remain; no TX 7293 as sole primary except in historical text sections that say both buses.

## Second pass (intro, method, family)

Scope and limits. Literature numbers were checked against `references/text/<stem>.txt` where a text exists; claims marked "summary only" rest on `references/summaries/` and were not seen in the text (tables there are images or bar charts). Equation, theorem, page and figure locators in the citations (Lubin, Hou, Mieth, Ji2017, Song, Sun, Borrelli, lam2018/2022, liu2024, kim2026, ungredda2022, oconnor2026, Brock, hesterberg, narayan, elmachtoub, lan, genz, vanackooij, henrion) were NOT individually verified; neither was Hirsch "5 to 15%" and the Wheeler Example number. Quick reads only, no reruns.

### Non-OK rows

| outline line | claim | outline value | source file:line | source value | status | note |
|---|---|---|---|---|---|---|
| ~389 | "stochastic unit commitment methods assume the input model can be accurately estimated from historical data" | `\cite{xie2020}` | bib key xie2020 = Xie, Nelson, Barton, arXiv:2011.04207 | no unit-commitment content; the statement is from Xie, Yi, Zhou, Wang (Energy Systems 2023, key xie2023; summary `xie2020.md` is the arXiv:2002.00275 version) | MISCITE | wrong key; l.448 (sigma_T/sigma_I split, eq. 12) is correctly xie2020 |
| ~809 | "rms misfit of the fitted distance model, after removing sampling noise, is about 0.048 on New York and 0.042 on Texas" | 0.048 / 0.042 | `results/nyiso_param_table/summary.md`, `ercot_param_table/summary.md`: "55 pairs, residual rms 0.034" (NY), 0.050 (TX); `*_spread_tracking/summary.md`:24 shows 0.0484 / 0.0421 in an unlabelled column | different adopted model and quantity | NO SOURCE (unmatched) | trace to the buscorr/spread run or replace by 0.034 / 0.050 |
| ~866-871, Fig. tracking | `tracking_year.pdf` "Yearly estimate of each error-model parameter's change" | figure | `results/nyiso_errors/tracking_year.pdf` 12-16 18:40; data parquet 12-16 18:37; `figures/error_series.py` 12-18 15:58; `figures/plots.py` 12-19 17:08 | figure newer than data but older than both scripts | STALE (possibly) | rerun `figures/error_series.py` to confirm; the TX copy `results/ercot_errors/tracking_year.pdf` (11-22) is older than its parquet (12-16) but is not on `\graphicspath`; the one included file holds both grids |
| ~1357 | "The largest $\|\mathrm{sd}-\mathrm{sd}_{\text{fit}}\|$ of the skew-$t$ over zones is 3.2e-07\,MW on Texas and 4.7e-11\,MW on New York" | MW | `results/texas2k_family_paired_scarcity_iso_fs6000/summary.md`:15 (3.2e-07); `ny_family_paired_scarcity_iso/summary.md`:15 (4.7e-11) | values match; the summary says these are standardised units | UNITS | drop "MW" (dimensionless) |
| ~1370 (tab:family NY) | skew-t $\E[\lambda_{1486}]$ "57.6 $\pm$ 0.4"; $P(\text{shed})$ "0.00045 $\pm$ 6.7e-05" | 57.6; 0.00045 | `results/ny_bootstrap_scarcity_iso/summary.md`:15,19 parametric reference | 58.28 $\pm$ 0.41; 0.00054 $\pm$ 7.3e-05 | consistency note | same fit, different draws/run; 0.7 and 0.00009 apart (about 1.7 and 1.2 se); also the paired JSU-skew-t mean difference is 0.298 $\pm$ 0.025 (summary:120), about 12 se, not mentioned beside "57.6 to 57.9" |
| ~916 | "$r = 0.048$ (bias with $\log s$)" and "$r = 0.209$" (TX) next to $-0.203$, $-0.458$, $-0.376$ | mixed | `results/nyiso_cross_tracking/summary.md`:32-37; `ercot_cross_tracking/summary.md`:32-37 | bias-log s +0.05 / +0.21 are the quadratic-noise (ii) column; bias-1/nu and log s-1/nu values are the local-noise (ii) column | consistency note | numbers match their sources but come from two noise models; state which |
| ~832 | "loses to the tracker by $0.40 \pm 0.02$ ... $0.29 \pm 0.02$" and tab:longrecord "+0.404 $\pm$ 0.016", "+0.286 $\pm$ 0.016" | 0.404 / 0.286 | `results/nyiso_forecast_skill/summary.md`:36-38, `ercot_forecast_skill/summary.md`:36-38 | 0.412 $\pm$ 0.015 / 0.292 $\pm$ 0.018 (harm_blend); the means 0.404 and 0.286 follow from logscores (harm_ewma -5.262 vs static -5.666; -6.968 vs -7.254) | OK (means), se UNTRACED | the se 0.016 is in no summary; also bullet and table use different variants than the skill table row |
| ~361 | Amiri: range of an output mean "includes both negative and positive values" | quote | `references/text/amiri2021.txt`:522 | "range of changes in the mean parameter includes both negative and positive values" (Fig. 4, active power flow, buses 19-34) | WORDING | refers to changes in the mean parameter, not an output mean |
| intro | Maciejowska 2025: Spearman -0.89 (MPD) | -0.89 | summary; Table 5 p.15 | -0.89 for BESS-a; +0.89 for BESS-b | note | state the battery configuration |
| intro | Guigues: "needs 5x10^6 in the hardest" | 5x10^6 | Table 7 p.29 | at 5x10^6 the nonasymptotic test still errs in the hard case | OVERSTATED (slight) | reword |
| intro | Zhou2010 "nine sets" | nine | `references/text/zhou2010*.txt` | 365 days found; "nine sets" not found | NOT FOUND | locate or drop |
| intro | summary-only claims: Costilla "19 of 24 positive, mostly 25-60%" (bar charts, about +-3 points); Muhlpfordt 0.847/0.81/0.83/0.97/0.75 (bar charts); Zhang2013 0.001-0.028 vs 0.028-0.071 (Table II is an image); Xie2023 8.22-20.59% at m=1, 0.11/0.14/2.60 at m=10 (arXiv version summary); Li2019 99.46% / 82.60% (column mapping garbled) | as quoted | the summaries named | consistent with summaries | SUMMARY ONLY | outline already hedges Li2019 and Muhlpfordt; mark the others "read from figure" or confirm in the PDF |
| method tab:delta | extra digits 0.1793, 0.2039, 0.04164, 0.1126, 0.1237, 0.06011, 0.06965, 0.02391 | as shown | not visible in `nyiso_param_table` / `ercot_param_table` summaries (rounded values 0.179, 0.208, 0.038, 0.113, 0.124, 0.060, 0.070, 0.024 match) | not traced | UNTRACED | find in spread/shape tracking parquet or round |

### OK rows (checked against source)

| outline line | claim | outline value | source file:line | source value | status | note |
|---|---|---|---|---|---|---|
| intro | OConnor2025 | 9873, 4952 | `oconnor2025.txt` | present as e9873, e4952; no units given | OK | |
| intro | Maciejowska 2025 | Spearman -0.20 (RMSE), 192 forecasts | Table 5 p.15 | same | OK | |
| intro | Dowell | 98.8th percentile, 99.9% of hours | text | same | OK | |
| intro | Costilla-Enriquez | max correlation 0.09 | `costilla-enriquez2026.txt`:843 | 0.09 | OK | |
| intro | Hong2016, Zhou2011 | 14 teams beat benchmark; every fifth hour of 31 Jan 2007 | text l.1135, l.1031 | same | OK | |
| intro | Dent2013, Zachary, Wilson2019, Li2012, Awadallah | 0.44-0.62 and 0.016-0.068; 4.6; 5.08 (1.92, 9.37) vs 5.27 (1.97, 9.79); 0.0408/0.0537/0.0480; 0.0047/0.0069/0.0021 | texts | same | OK | |
| intro | Bienstock, Sundar, Ordoudis, Roald2015 | 0.0227 vs 0.0457; 0.0732 and 0.2531; 11.7%, 6%, 2.5%; <0.11, >0.15, 0.0025 | texts | same | OK | |
| intro | Fang2019, Wu2025, Hirsch, Weron 2026 | 1,095.5/4,139.7/277.9%; 67.56/165.48, Gamma 0.6; 11-23%; 2.5-5.5%, 40 EUR/MWh | texts | same (Hirsch 5-15% half not grepped) | OK | |
| intro | Owen2019, Vehtari, Mehrtash, Frew2021, Hodge2013 | 3.7e-23, 0.0024; 0.67 at S=1000, 0.7 at 2000; 3000 MW, $5000; 49.1, 64.3; mu -447.26, sigma 665.21, kappa 3.80 | texts | same | OK | |
| intro | Moebius2025, Xie2025, Bruninx, Cui, Khanpour, Li2007, Wheeler2026 | 881.3 MWh, RMSE 2225 to 1747; -3.97%, DOM 17%; 1.012-2, 1.638; w=2%; 24 vs 600; 711.81 MW; 10,240 samples, 30% top-k | texts (Li2007 in `Li2007_Continuous_Locational_Marginal_Pricing_CLMP.txt`:220) | same | OK | |
| ~715-800 | tracker Delta' per zone and pooled | NY 0.142-0.394 (rms 0.222); TX 0.187-0.595 (rms 0.373) | `results/tracker_range/{ny,tx}/summary.md` | same (recomputed) | OK | file 12-15 |
| tab:delta | bias, log s, rho, 1/nu, g with se | 0.2988 (0.021), 0.4885 (0.022); 0.179 (0.014), 0.208 (0.026); 0.113 (0.009), 0.124 (0.007); 0.060 (0.008), 0.070 (0.008); 0.024 (0.003), 0.038 (0.005) | `nyiso_param_table`, `ercot_param_table` summaries (11-26) | same at the rounded digits | OK | |
| ~800 | Delta/se range | 7.5-14.2 NY; 6.4-22.2 TX | recomputed from tracker_range | same | OK | |
| ~809 | correlation model reduced chi-square | 4.53 NY; 4.63 TX | `ny_buscorr_frac_s1619/summary.md`:16; `texas2k_buscorr_frac_s1619/summary.md`:17 | same | OK | matches discussion_log "chi2/dof ~4.5" |
| tab:longrecord | held-out comparisons | NY +0.022 (0.012) (9); -0.011 (0.022) (7); +0.086 (0.014) (16); TX -0.028 (0.016) (0); -0.047 (0.017) (0); +0.216 (0.030) (4) | `nyiso_forecast_holdout/summary.md`:7,11; `ercot_forecast_holdout/summary.md`; `nyiso_forecast_gas/summary.md` (harm_ewma vs mem3 0.0857 +- 0.0143); `ercot_forecast_gas` (0.2164 +- 0.0303) | same | OK | bullets l.824-827 round these consistently (0.0157 to 0.02 etc.) |
| ~913-916 | cross-parameter correlations | NY bias-1/nu -0.203 (0.09), log s-1/nu -0.458 (0.10); TX bias-1/nu +0.101, log s-1/nu -0.376 (0.13) | `*_cross_tracking/summary.md`:32-37 | -0.21/-0.20 +- 0.09, -0.46 +- 0.10; +0.10, -0.38 +- 0.13 | OK | see consistency row above |
| ~912-917 | B_corr/B_ind | NY 0.968 (0.025), 0.917 (0.041), 0.554 (0.168); TX 1.056 (0.046), 1.137 (0.148), 1.057 (0.051), 1.052 (0.046), 1.271 (0.530) | `cross_group_effect_strata_A_ml_inner_tracker_scarcity_iso/summary.md`:12-27; `_fs6000/summary.md`:12-26 | same | OK | both 12-18 |
| ~930-940 | inner IS validation ratios | 1.092, 1.036 (R=1000); 1.53, 1.34 (R=100) | `results/inner_is_validation/summary.md`:20-23 | same | OK | |
| tab:isratio | IS ratio table: 0.0004656 +- 3.4e-06, 0.001539, 0.000162, 0.004376, scan solves 7535 / 5838, log-likelihoods -4450 / -4294, plain t 0.00157 | as shown | `results/outline_fill_1219/summary.md` (12-21 10:55), sec. 14 | each string found | OK | not re-derived |
| ~1346-1392 tab:family | all 44 cells, thresholds 32.52 / 35.71 / 231.18 | as in table | `ny_family_paired_scarcity_iso/summary.md`:45-113 (12-19 19:11); `texas2k_family_paired_scarcity_iso_fs6000/summary.md`:46-98 (12-19 16:45); `ny_bootstrap_scarcity_iso/summary.md`:15-39; `texas2k_bootstrap_scarcity_iso_fs6000/summary.md`:15-39 | every cell matches (family arms and data-sampling mean and 5-95% interval) | OK | |
| ~1346-1360 | paired P(shed) differences | NY 6e-05 +- 2.4e-05, 1e-05 +- 1e-05; TX 4e-05 +- 2e-05, -3e-05 +- 1.7e-05 | `ny_family...`:184; `texas2k_family...`:157 | same | OK | NY JSU is 2.5 paired se |
| ~1352 | TX interval statements, zero interval for P(shed), 9 and 21 years | as stated | bootstrap summaries l.3, 15-39 | same | OK | smallest excess 12.66 / 1.42 / 0.43 not located in the summaries (data files not opened) |
| ~1350 | tab:family footprint | 100000 samples, 300000 solves | family summaries l.3 | 100000 per arm, three arms | OK | |

### Not checked in this pass
Edge-cell counts (70 of 924, 19 of 288, 4, 0), largest |g| (20%, 36%), trackers' half-lives, NY log s shifts 0.012-0.082, Fisher z, 0.062 / 0.028 mean-correlation shifts, score checks (3.57, 3.77, 1.87), jackknife ratios, and the discussion_log supersession scan for these. The other "spot only" figures were not rechecked beyond tracking_year and draft_family (draft_family.pdf 12-21 16:18, same minute as `figures/paper_outline_drafts.py`; its data summaries are 12-19, so current).

## Third pass (method remainder)

| outline line | claim | outline value | source file:line | source value | status | note |
|---|---|---|---|---|---|---|
| ~906-908 | edge cells, NY | 70 of 924 gap edge, 4 variance edge | recomputed from results/nyiso_params/skew_years.parquet (gap = 2/nu-abs(g), vdist = 0.5-1/nu-abs(g)/2, thr 1e-4) | 70 / 4 | OK | |
| ~906-908 | edge cells, TX | 19 of 288, 0 | results/ercot_params/summary.md:77; recomputed | 19 / 0 | OK | |
| ~906-908 | definition of a cell | one zone in one 4-hour block of one season-year | experiments/skew_years.py:4 | whole day, zone x season-year (n_hours about 2150-2200; 924 = 4 x 21 x 11) | WORDING | "4-hour block" is wrong; cells are whole-day season-years |
| method | largest abs(g) as fraction of 2/nu | NY 20%, TX 36% | results/tailfront_fits/zone_fits.parquet (skewt rows) | 0.2005 / 0.358; largest 1/nu 0.137 / 0.271 (< 0.5), all status 0 | OK | |
| method | tracker half-lives | log s block 60, 1/nu 365, g 365, rho 90, bias 14 | tracker_range/{ny,tx}/summary.md:3; nyiso/ercot_spread_tracking picks | as stated | OK | |
| tab:delta | extra digits NY 0.1793, 0.1126, 0.06011, 0.02391, nug 0.08372 | as stated | results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/summary.md:13-18 | same | OK | digits come from the draw-law table, so reproducible |
| tab:delta | extra digits TX 0.2039, 0.1237, 0.06965, 0.04164 | as stated | results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/summary.md:14-18 | same | OK | |
| tab:delta | TX se 0.204 +- 0.025, 0.0416 +- 0.0065 | as stated | results/ercot_spread_tracking/hour_summary.md:48; results/ercot_shape_tracking/summary.md:91 | same | OK | |
| tab:delta | TX Delta source path | texas2k_nested/strata_A_ml | that summary | TX own picks (0.208 +- 0.026, 0.038 +- 0.005) are in ercot_param_table; tab values are the NY-chosen trackers applied to ERCOT | WORDING | say which tracker; yearly bias: NY 0.2988 from e30, TX 0.4885 from c+e14 |
| method | NY log s shifts | 0.012 to 0.082 | results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/summary.md:57 | log_s shifts [0.036 ... 0.082 ... 0.012 ...], min 0.012, max 0.082 | OK | tracker_range/ny/shifts.parquet has +0.07 to +0.46 in sd units, a different quantity |
| method | mean-correlation shift | NY 0.062, TX 0.028 | ny_nested/strata_A_ml/summary.md:15,20; texas2k_nested/strata_A_ml/summary.md:15 | 0.06212 / 0.02764 | OK | |
| l.809 | rms misfit of fitted distance model after removing sampling noise | NY 0.048, TX 0.042 | nyiso_param_table/summary.md:31; ercot_param_table/summary.md:32; s1619 buscorr summaries:69/:66 | 0.034 / 0.050 (param_table residual rms); 0.049 / 0.056 (zone-level rms, s1619) | MISMATCH | 0.048/0.042 is not spread_tracking:24 (0.0484 is a coincident MSE at NY trail 90, 0.0421 an NY ewma 30 MSE); no source. With 0.050 for TX the comparison "shift 0.028 vs misfit 0.042" changes to 0.028 vs 0.050. "Delta about twice the misfit" holds for NY only (0.097/0.048); discussion_log:396 calls it indicative |
| tab:longrecord | tracking vs one static distribution, se | +0.404 +- 0.016 (NY), +0.286 +- 0.016 (TX) | results/*spread_tracking/summary.md | NY 0.412 +- 0.015 (second pass); TX 0.286 not found | NO SOURCE | se 0.016 appears in no tracking summary |
| ~918 | score checks | within 3.57 se; NY max t 3.77; TX 1.87 | results/pjm5_risk/summary.md:196; ny_nested/strata_A_ml/summary.md:22; texas2k_nested/..._fs6000/summary.md:22 | 3.57; bias 3.77; tail 1.87 | OK | 3.57 is the largest z of the 28 models |
| ~931-933 | jackknife ratios | 0.98 +- 0.02, 1.00 +- 0.02 (R=1000); 0.73 +- 0.03, 0.75 +- 0.02 (R=100) | results/inner_is_validation/summary.md:28-35 | 0.9769 / 1.0008 (se_boot 0.019); 0.7287 / 0.7533 (se 0.026 / 0.023) | OK | |
| Zhou2010 | "nine sets" | as stated | references/text/zhou2010*.txt | file does not exist | NO SOURCE | not read; cannot verify |
| Fisher z | 0.1126 / 0.1237 | as stated | draw-law tables above | same | OK | |
| figures | floor_bus1486/7049/7293 at l.180/202/210 | tracker_scarcity_iso dirs | mtimes 12-19_17:03 (NY), 12-21_10:53 (7049), 12-19_17:11 (7293) | newer than strata_A_ml copies (12-10) | OK | the audit's earlier strata_A_ml floor files are not the ones included |
| figures | draft_map | | notes/fig_drafts/draft_map.pdf 12-19_17:07 | | OK | data not traced |
| figures | tracking_year.pdf (l.869) | | results/nyiso_errors 12-21_16:21; results/ercot_errors 11-22_10:42; figures/tracking_hour.py 12-03; ercot_spread_tracking 12-16 | NY copy fresh, TX copy older than its data | STALE | depends on which \graphicspath copy LaTeX picks; check |
| discussion_log | supersession scan | | notes/discussion_log.md:228 (joint ML fit supersedes theta0/tail_cells), :326 (moderate cap replaces VOLL for headline), :319 (TX independence check retired), :168 (R=100 dropped for T) | outline method text still describes R=100 jackknife values and the "old base" text near l.725 | WORDING | the R=100 rows are validation only; check "old base" sentence (reserve buffer 4705 MW) and the "Texas run not finished" bullet at the --theta-law tracker bullet against :326 |

## Third pass resolutions

1. tab:longrecord and bullets (l.825-845). The paper's tracker is harm_ewma (harmonic daily curve plus 14-day EWMA, the "curve+ewma 14" of the table caption), not harm_blend or gas_both_*. Evidence: the +0.086 / +0.216 rows equal nyiso_forecast_gas/summary.md diff_vs_mem3 for harm_ewma (0.0857 ± 0.0143, 16 years; ercot 0.2164 ± 0.0303, 4 years). Recomputed from results/{nyiso,ercot}_forecast_gas/scores.parquet minus the static rows of results/{nyiso,ercot}_forecast_skill/metrics.parquet (paired by test year, se = sd/sqrt(years), uv run):
   - harm_ewma vs static: NY +0.4039 ± 0.0156 (16 of 16 years), TX +0.2862 ± 0.0163 (4 of 4). So the outline's 0.404 / 0.286 and the se 0.016 / 0.016 are correct (not a MISMATCH); the earlier NO SOURCE flag is withdrawn: they are not printed in any summary.md, only in the parquet files. The skill summary prints other trackers (harm_blend 0.412 ± 0.015 / 0.292 ± 0.018; gas_both_harm_blend 0.421 ± 0.015 / 0.301 ± 0.019), which is why the numbers looked inconsistent.
   - Consistent set, harm_ewma throughout: vs 3-year cells +0.086 ± 0.014 (16) NY, +0.216 ± 0.030 (4) TX; vs static +0.404 ± 0.016 (16), +0.286 ± 0.016 (4). The 3-year and all-years rows are tracker independent. Years-better counts in the table match.
   - Replacement wording: "Static versus tracker: score difference 0.40 ± 0.02 (NY) and 0.29 ± 0.02 (TX) for the harm_ewma tracker (results/*_forecast_gas scores.parquet less the static score of *_forecast_skill/metrics.parquet; the printed summaries list other trackers)." Optional: add a note in the caption that the summaries quote harm_blend 0.412 / 0.292.
   - Static mix: l.829 "0.29 ± 0.02" and "0.40 ± 0.02" are rounded correctly.
2. l.809-811 misfit. Use the param_table residual rms of the adopted distance model: 0.034 NY (nyiso_param_table/summary.md:31), 0.050 TX (ercot_param_table/summary.md:32); these belong to the model whose chi2/dof is 4.53 / 4.63 quoted in the same bullet. The s1619 zone-level rms (0.049 / 0.056) is the bus model against zone targets, a different object. 0.048 / 0.042 has no source. "After removing sampling noise" is not true of these (raw residual rms), drop it.
   - Delta in correlation units 0.097 NY / 0.117 TX over misfit: 2.9 and 2.3, so "Delta about twice the misfit" is roughly true on both (closer to 2.5 than 2).
   - One-sd shift of the mean correlation over misfit: NY 0.062 / 0.034 = 1.8 (about twice); TX 0.028 / 0.050 = 0.56 (about half), so it does not hold on TX.
   - Replacement: "The rms residual of the fitted distance model is 0.034 on New York and 0.050 on Texas (correlation units), so the per-pair Delta (0.097 and 0.117 in correlation units) is 2.9 and 2.3 times the misfit. A one-sd draw shifts the mean correlation by 0.062 (New York) and 0.028 (Texas), 1.8 times the misfit on New York and 0.6 times on Texas; the comparison is indicative because the residual and Delta are different quantities."
3. tab:delta TX. Exact source: results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/summary.md:11-17 (draw-law table; NY: results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/summary.md:13-18). TX trackers: bias 0.4885 from ercot_param_table/tracking.parquet ("b, zones pooled", c+e14 estimator; NY 0.2988 is the e30 estimator); log s 0.2039 block ewma 60; 1/nu 0.06965 curve+ewma 365; g 0.04164 ewma 365; rho 0.1237 curve+ewma 90 (mean 0.02764); nugget 0.2656 from a uniform range. These are the NY-chosen trackers applied to ERCOT; ERCOT's own best picks (0.208 block ewma 90, 0.038 curve) are in ercot_param_table. Caption sentence: "Yearly sd Delta of each parameter from the tracker applied to the error series (block EWMA 60 days for log s, curve plus EWMA 365 days for 1/nu, EWMA 365 days for g, curve plus EWMA 90 days for rho); the same trackers are used on both grids, so the Texas values are not each tuned to Texas."
4. Near l.731 and l.774.
   - l.731 "The old base is the published texas2k operating point plus a reserve buffer of 4705 MW...": STALE. Discussion log 12-18 (l.393) decided every paper result uses the reserve-curve model (TX fs6000, NY none), so the old base is not used. Fix: delete the old-base sentence and say "The Texas base is the published operating point with the fast-start units of Section sec:faststart."
   - l.774 "The Texas run under this law is not finished": STALE. results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/summary.md:57 reports the finished tracker-law run (bias Delta' per zone: COAST 0.252, EAST 0.354, FWEST 0.595, NCENT 0.223, NORTH 0.541, SCENT 0.187, SOUTH 0.243, WEST 0.363). Fix: replace with "On Texas the same law gives log s shifts (tracked minus raw fit) of [copy range from summary.md:57] and bias ranges Delta' of 0.19 to 0.60 (sd units) across zones (results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/summary.md:57)." The log s shift list is truncated in my grep (starts 0.011, 0.021, -0.015, 0.008, -0.036, -0.008); take the min and max from the full line before writing the range.
