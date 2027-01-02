# Paper numbers with no other generated source

## Grid generation capacity and load (MW)

- NY: capacity 34223.5 MW (fast_start_mw=0), case load 29799.7 MW
- TX: capacity 96669.1 MW (fast_start_mw=6000), case load 85758.9 MW

## Share of theta0 inner samples with positive reserve price (stepped reserve runs)

- NY: 0.0796 (7961 of 100000); raw max LMP 2108.4 $/MWh
- TX: 0.0188 (1879 of 100000); raw max LMP 5000.7 $/MWh

## Mean reserve price over theta0 inner samples, per grid ($/MWh, model; se from per-sample sd / sqrt(n))

- NY: mean reserve price 24.54 +- 0.37 $/MWh over 100000 samples (model hours 16-19, 0-indexed)
- TX: mean reserve price 2.65 +- 0.20 $/MWh over 100000 samples (model hours 16-19, 0-indexed)

## NYISO real-time statewide 30-min reserve price (min over zones), Jun-Sep, hours ending 17-20 (data/nyiso_rtasp_30min.parquet)

- Convention: interval-end stamps (hour ending; 17:00 belongs to HE17)
  - hourly mean price, 2024: share of hours >= 40 $/MWh 0.0430 (21 of 488); mean 8.18 $/MWh
  - hourly mean price, 2025: share of hours >= 40 $/MWh 0.0840 (41 of 488); mean 27.70 $/MWh
  - hourly mean price, pooled: share of hours >= 40 $/MWh 0.0635 (62 of 976); mean 17.94 $/MWh
  - 5-min intervals, 2024: share >= 40 $/MWh 0.0535; mean 8.82 $/MWh (6002 intervals)
  - 5-min intervals, 2025: share >= 40 $/MWh 0.0965; mean 29.06 $/MWh (6044 intervals)
  - 5-min intervals, pooled: share >= 40 $/MWh 0.0750; mean 18.97 $/MWh (12046 intervals)
- Convention: interval-start stamps
  - hourly mean price, 2024: share of hours >= 40 $/MWh 0.0430 (21 of 488); mean 8.30 $/MWh
  - hourly mean price, 2025: share of hours >= 40 $/MWh 0.0820 (40 of 488); mean 27.54 $/MWh
  - hourly mean price, pooled: share of hours >= 40 $/MWh 0.0625 (61 of 976); mean 17.92 $/MWh
  - 5-min intervals, 2024: share >= 40 $/MWh 0.0528; mean 8.81 $/MWh (6003 intervals)
  - 5-min intervals, 2025: share >= 40 $/MWh 0.0956; mean 28.89 $/MWh (6047 intervals)
  - 5-min intervals, pooled: share >= 40 $/MWh 0.0743; mean 18.89 $/MWh (12050 intervals)

## Median 1/nu over zones (skew-t ML fit, results/tailfront_fits/zone_fits.parquet)

- ercot: median 1/nu 0.1864 over 8 zones
- nyiso: median 1/nu 0.0980 over 11 zones

## tab:longrecord: harm_ewma tracker minus static, logscore per hour, paired by test year

- NY: +0.4039 +- 0.0156 (se of mean over years), better in 16 of 16 test years 2010-2025
- TX: +0.2862 +- 0.0163 (se of mean over years), better in 4 of 4 test years 2022-2025

## Scan solves behind the importance sampling proposal (copied from the is_zone summaries)

- NY: 2035 production scan + 5500 zone scan = 7535 (results/ny_is_zone/ml_scarcity_iso/summary.md:34)
- TX: 1838 production scan + 4000 zone scan = 5838 (results/texas2k_is_zone/ml_scarcity_iso_fs6000/summary.md:31)

## Tracker mean offset (copied from results/tracker_range/{ny,tx}/summary.md line 7)

- max over zones of |mean causal tracker prediction - mean cell bias|, zone sd units: NY 0.13 (MHKVL), TX 0.09 (WEST). A mean offset, not Delta'.

## Price cap comparison, E[min(lambda, cap)] (sec:robust, Price Cap): cap 1000 vs VOLL (NY 2000, TX 5000)

Q0, nested mean and nested sd (deconvolved) from results/cap_sweep/*/interval_cap<c>.md (no solves); relative sd = nested sd / Q0; shift = nested mean - Q0 (taken from the cap_sweep summary.md at full precision).

| bus | cap | Q0 | nested mean | nested sd | relative sd (%) | nested mean - Q0 ± se (cap_sweep summary.md) |
|---|---|---|---|---|---|---|
| NY | 1000 | 57.51 | 61.74 | 15.930 | 27.7 | 4.236 ± 0.46 |
| NY | 2000 | 58.28 | 62.82 | 16.910 | 29.0 | 4.545 ± 0.49 |
| TX 7293 | 1000 | 195.30 | 197.60 | 7.248 | 3.7 | 2.364 ± 0.21 |
| TX 7293 | 5000 | 196.10 | 201.80 | 14.320 | 7.3 | 5.655 ± 0.35 |
| TX 7049 | 1000 | 36.16 | 39.22 | 6.811 | 18.8 | 3.067 ± 0.15 |
| TX 7049 | 5000 | 36.76 | 42.39 | 12.960 | 35.3 | 5.629 ± 0.3 |

## Spread of E[min(lambda, 1000)] over the three error families vs the nested sd (sec:family)

Per bus: the family estimates at theta0 are the arm means of E[min(lmp, 1000)] over the 100000 paired samples of each arm (skewt, jsu, nig; family_paired.aggregate with voll = 1000, saved samples.parquet, no solves). Spread columns: sd over the 3 arm means (ddof = 1 and ddof = 0) and max - min. Ratio = spread / nested sd (deconvolved sd of E over parameter draws, results/nstar_*/nstar_<case>_cap1000.parquet). $/MWh.

| bus | arm means (skewt, jsu, nig) | nested sd | sd ddof1 / nested | sd ddof0 / nested | (max-min) / nested |
|---|---|---|---|---|---|
| NY 1486 | 56.91, 57.11, 57.11 | 15.93 | 0.0074 | 0.0060 | 0.0131 |
| NY 1493 | 56.11, 56.30, 56.31 | 15.91 | 0.0073 | 0.0060 | 0.0130 |
| NY 651 | 57.67, 57.87, 57.88 | 15.95 | 0.0074 | 0.0061 | 0.0132 |
| NY 818 | 45.23, 45.37, 45.39 | 15.23 | 0.0058 | 0.0047 | 0.0105 |
| NY range over buses | | | 0.0058 to 0.0074 | 0.0047 to 0.0061 | 0.0105 to 0.0132 |
| TX 7293 | 195.22, 196.36, 196.18 | 7.25 | 0.0850 | 0.0694 | 0.1582 |
| TX 7049 | 36.15, 36.42, 36.15 | 6.81 | 0.0231 | 0.0189 | 0.0405 |
| TX 7337 | 59.50, 59.87, 59.67 | 6.16 | 0.0303 | 0.0247 | 0.0604 |
| TX 6320 | 37.98, 38.28, 37.98 | 7.52 | 0.0230 | 0.0188 | 0.0402 |
| TX range over buses | | | 0.0230 to 0.0850 | 0.0188 to 0.0694 | 0.0402 to 0.1582 |
