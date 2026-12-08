# Forecast skill of the error models (NYISO)

- The reference model (gas_both_harm_blend) removes 32% of the raw ISO forecast's MSE (RMSE 98 -> 81 MW, mean over years); 91% of that reduction is the zone-year mean error, 2% day deviations, 7% within-day deviations (table 1b).
- It captures R^2 0.02 of the day-to-day variation of the daily mean error around each zone's mean for that year (corr 0.18; zone and year-to-year levels are not counted) and R^2 0.07 of the hour-to-hour variation within a day (corr 0.26).
- Its predicted daily log sd correlates 0.41 with the daily rms of the modified error (0.42 with its within-day rms); log score +0.421 per zone-hour vs the static no-tracking model.

Test season-years 2010..2025 (16), all zones pooled; mean over years ± se (sd over years / sqrt(n years)), differences paired by year. x = raw ISO forecast error (actual - raw ISO day-ahead forecast, MW); modified error = x - mu (raw minus the model mean). Models and definitions: experiments/forecast_skill.py docstring. Deterministic (no randomness). OPF solves: 0. Check: per-year log score of block, harm_blend and the GAS variants matches forecast_gas scores.parquet, max |diff| = 0.0e+00 (asserted < 1e-8). Run time 37 s. The years are not fully independent (the GAS state and the rolling refits carry over from year to year), so the se over years is somewhat optimistic.

## 1. Point accuracy (raw and static: mu = 0, raw ISO forecast error x; other rows: modified error x - mu)

| model               | error    | RMSE (MW)      | MAE (MW)       | MSE reduction vs raw (%)   |
|:--------------------|:---------|:---------------|:---------------|:---------------------------|
| raw                 | raw      | 97.786 ± 3.079 | 64.542 ± 1.606 | 0                          |
| static              | raw      | 97.786 ± 3.079 | 64.542 ± 1.606 | 0.000 ± 0.000              |
| block               | modified | 83.514 ± 2.891 | 48.225 ± 1.081 | 26.922 ± 1.631             |
| harm_blend          | modified | 80.967 ± 2.934 | 45.505 ± 0.918 | 31.393 ± 1.638             |
| gas_both_kalman     | modified | 81.723 ± 2.919 | 46.174 ± 0.952 | 30.170 ± 1.421             |
| gas_both_harm_blend | modified | 80.741 ± 2.801 | 45.294 ± 0.867 | 31.704 ± 1.556             |

## 1b. MSE split (MW^2): zone-year mean of the error, day means around it, hours around the day mean (all hours; the three parts add to the MSE)

| model               | error    | MSE (MW^2)         | zone-year mean     | day deviations     | within-day deviations   |
|:--------------------|:---------|:-------------------|:-------------------|:-------------------|:------------------------|
| raw                 | raw      | 9704.244 ± 611.774 | 2783.931 ± 207.104 | 4140.497 ± 392.176 | 2779.816 ± 170.485      |
| static              | raw      | 9704.244 ± 611.774 | 2783.931 ± 207.104 | 4140.497 ± 392.176 | 2779.816 ± 170.485      |
| block               | modified | 7099.861 ± 518.985 | 205.670 ± 27.165   | 4196.677 ± 414.529 | 2697.514 ± 128.560      |
| harm_blend          | modified | 6684.785 ± 509.413 | 18.386 ± 2.249     | 4126.833 ± 408.566 | 2539.566 ± 123.743      |
| gas_both_kalman     | modified | 6806.489 ± 505.915 | 16.980 ± 2.887     | 4122.716 ± 397.469 | 2666.794 ± 131.567      |
| gas_both_harm_blend | modified | 6636.783 ± 480.974 | 14.373 ± 1.830     | 4075.437 ± 378.931 | 2546.973 ± 123.157      |

## 2. Distribution (log density per zone-hour, log per MW; static = mu 0, one sd per zone from prior years)

| model               | mean logscore   | diff vs static   |   years better | cover90       |
|:--------------------|:----------------|:-----------------|---------------:|:--------------|
| static              | -5.666 ± 0.024  | 0                |              0 | 0.925 ± 0.005 |
| block               | -5.369 ± 0.029  | 0.296 ± 0.016    |             16 | 0.865 ± 0.005 |
| harm_blend          | -5.254 ± 0.020  | 0.412 ± 0.015    |             16 | 0.897 ± 0.001 |
| gas_both_kalman     | -5.265 ± 0.017  | 0.400 ± 0.014    |             16 | 0.896 ± 0.002 |
| gas_both_harm_blend | -5.245 ± 0.018  | 0.421 ± 0.015    |             16 | 0.900 ± 0.001 |

## 3. Tracking (zone-days with >= 20 hours; R^2 and corr after removing the mean per zone-year, pooled over zones: day-to-day variation around each zone's mean for that year; zone and year-to-year levels are not counted)

bias: daily mean of the raw ISO forecast error x vs daily mean of mu (day-to-day). shape: hourly x minus its day mean vs mu minus its day mean (hour-to-hour within a day). spread: daily mean log sd vs (daily rms) log rms of the modified error x - mu over the day, which includes the day's mean miss, or (within-day rms) log rms of x - mu minus its day mean. Both realized spread series depend on the model's mu, so they differ between models.

| model               | bias R^2       | bias corr     | shape R^2     | shape corr    | spread corr (daily rms)   | spread corr (within-day rms)   |
|:--------------------|:---------------|:--------------|:--------------|:--------------|:--------------------------|:-------------------------------|
| raw                 | 0.000 ± 0.000  | -             | 0.000 ± 0.000 | -             | -                         | -                              |
| static              | 0.000 ± 0.000  | -             | 0.000 ± 0.000 | -             | -                         | -                              |
| block               | -0.010 ± 0.007 | 0.107 ± 0.014 | 0.018 ± 0.022 | 0.179 ± 0.035 | 0.347 ± 0.015             | 0.364 ± 0.016                  |
| harm_blend          | 0.009 ± 0.008  | 0.139 ± 0.018 | 0.077 ± 0.015 | 0.267 ± 0.027 | 0.402 ± 0.008             | 0.416 ± 0.010                  |
| gas_both_kalman     | 0.007 ± 0.008  | 0.143 ± 0.018 | 0.031 ± 0.016 | 0.187 ± 0.030 | 0.430 ± 0.009             | 0.435 ± 0.012                  |
| gas_both_harm_blend | 0.015 ± 0.009  | 0.182 ± 0.015 | 0.074 ± 0.015 | 0.263 ± 0.027 | 0.412 ± 0.008             | 0.419 ± 0.010                  |
