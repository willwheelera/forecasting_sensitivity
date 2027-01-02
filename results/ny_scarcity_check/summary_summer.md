# NY scarcity check, summer

Model (results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/inner.parquet): 100000 theta0 samples, hours 16-19 (0-indexed).
- share with reserve price > 0: 0.0796 (7961 of 100000), 95% Wilson interval 0.0779 to 0.0813
- mean reserve price 24.54 +- 0.37 $/MWh (se)

NYISO statewide 30-min reserve price, hourly mean, hours ending 17-20, data/nyiso_rtasp_30min.parquet: share of hours >= 40 $/MWh and mean, per year (Jun-Sep)

- 2024: share >= 40: 0.0430 (21 of 488 hours); mean 8.18 $/MWh; months [6, 7, 8, 9]; hours 488 of about 488
- 2025: share >= 40: 0.0840 (41 of 488 hours); mean 27.70 $/MWh; months [6, 7, 8, 9]; hours 488 of about 488
