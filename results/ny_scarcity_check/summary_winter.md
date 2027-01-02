# NY scarcity check, winter

Model (results/ny_nested/scarcity_check_winter_scarcity_iso/samples.parquet): 100000 theta0 samples, hours 16-19 (0-indexed).
- share with reserve price > 0: 0.0322 (3223 of 100000), 95% Wilson interval 0.0312 to 0.0333
- mean reserve price 4.57 +- 0.13 $/MWh (se)

NYISO statewide 30-min reserve price, hourly mean, hours ending 17-20, data/nyiso_rtasp_30min_winter.parquet: share of hours >= 40 $/MWh and mean, per winter (Dec-Feb, labelled by January)

- 2024: share >= 40: 0.0000 (0 of 364 hours); mean 0.04 $/MWh; months [1, 2, 12]; hours 364 of 364 (days with data x 4)
- 2025: share >= 40: 0.0417 (15 of 360 hours); mean 5.58 $/MWh; months [1, 2, 12]; hours 360 of 360 (days with data x 4)
- 2026: share >= 40: 0.0278 (10 of 360 hours); mean 6.44 $/MWh; months [1, 2, 12]; hours 360 of 360 (days with data x 4)
