# Forecast skill of the error models (ERCOT)

- The reference model (gas_both_harm_blend) removes 16% of the raw ISO forecast's MSE (RMSE 494 -> 454 MW, mean over years); 72% of that reduction is the zone-year mean error, 13% day deviations, 16% within-day deviations (table 1b).
- It captures R^2 0.05 of the day-to-day variation of the daily mean error around each zone's mean for that year (corr 0.23; zone and year-to-year levels are not counted) and R^2 0.07 of the hour-to-hour variation within a day (corr 0.26).
- Its predicted daily log sd correlates 0.27 with the daily rms of the modified error (0.23 with its within-day rms); log score +0.301 per zone-hour vs the static no-tracking model.

Test season-years 2022..2025 (4), all zones pooled; mean over years ± se (sd over years / sqrt(n years)), differences paired by year. x = raw ISO forecast error (actual - raw ISO day-ahead forecast, MW); modified error = x - mu (raw minus the model mean). Models and definitions: experiments/forecast_skill.py docstring. Deterministic (no randomness). OPF solves: 0. Check: per-year log score of block, harm_blend and the GAS variants matches forecast_gas scores.parquet, max |diff| = 0.0e+00 (asserted < 1e-8). Run time 6 s. The years are not fully independent (the GAS state and the rolling refits carry over from year to year), so the se over years is somewhat optimistic.

## 1. Point accuracy (raw and static: mu = 0, raw ISO forecast error x; other rows: modified error x - mu)

| model               | error    | RMSE (MW)        | MAE (MW)        | MSE reduction vs raw (%)   |
|:--------------------|:---------|:-----------------|:----------------|:---------------------------|
| raw                 | raw      | 494.454 ± 11.482 | 306.400 ± 2.919 | 0                          |
| static              | raw      | 494.454 ± 11.482 | 306.400 ± 2.919 | 0.000 ± 0.000              |
| block               | modified | 483.779 ± 19.151 | 289.264 ± 6.875 | 4.362 ± 3.510              |
| harm_blend          | modified | 452.484 ± 13.205 | 259.739 ± 2.976 | 16.253 ± 2.050             |
| gas_both_kalman     | modified | 457.545 ± 12.951 | 263.747 ± 3.048 | 14.345 ± 2.248             |
| gas_both_harm_blend | modified | 453.783 ± 12.589 | 259.318 ± 2.640 | 15.742 ± 2.186             |

## 1b. MSE split (MW^2): zone-year mean of the error, day means around it, hours around the day mean (all hours; the three parts add to the MSE)

| model               | error    | MSE (MW^2)             | zone-year mean      | day deviations         | within-day deviations   |
|:--------------------|:---------|:-----------------------|:--------------------|:-----------------------|:------------------------|
| raw                 | raw      | 244880.325 ± 11479.302 | 26332.000 ± 356.382 | 128004.336 ± 9489.907  | 90543.989 ± 3193.918    |
| static              | raw      | 244880.325 ± 11479.302 | 26332.000 ± 356.382 | 128004.336 ± 9489.907  | 90543.989 ± 3193.918    |
| block               | modified | 235142.766 ± 19207.917 | 7898.769 ± 1514.425 | 138551.280 ± 16152.642 | 88692.717 ± 4273.908    |
| harm_blend          | modified | 205265.069 ± 12231.155 | 832.278 ± 303.257   | 120202.246 ± 9276.597  | 84230.544 ± 4135.370    |
| gas_both_kalman     | modified | 209850.166 ± 12100.252 | 499.762 ± 113.401   | 121204.544 ± 8913.762  | 88145.859 ± 4278.665    |
| gas_both_harm_blend | modified | 206394.042 ± 11663.383 | 327.635 ± 105.384   | 121738.826 ± 8665.611  | 84327.581 ± 4143.305    |

## 2. Distribution (log density per zone-hour, log per MW; static = mu 0, one sd per zone from prior years)

| model               | mean logscore   | diff vs static   |   years better | cover90       |
|:--------------------|:----------------|:-----------------|---------------:|:--------------|
| static              | -7.254 ± 0.024  | 0                |              0 | 0.874 ± 0.007 |
| block               | -7.157 ± 0.046  | 0.098 ± 0.041    |              4 | 0.860 ± 0.008 |
| harm_blend          | -6.962 ± 0.019  | 0.292 ± 0.018    |              4 | 0.900 ± 0.001 |
| gas_both_kalman     | -6.973 ± 0.017  | 0.282 ± 0.023    |              4 | 0.897 ± 0.003 |
| gas_both_harm_blend | -6.953 ± 0.018  | 0.301 ± 0.019    |              4 | 0.903 ± 0.001 |

## 3. Tracking (zone-days with >= 20 hours; R^2 and corr after removing the mean per zone-year, pooled over zones: day-to-day variation around each zone's mean for that year; zone and year-to-year levels are not counted)

bias: daily mean of the raw ISO forecast error x vs daily mean of mu (day-to-day). shape: hourly x minus its day mean vs mu minus its day mean (hour-to-hour within a day). spread: daily mean log sd vs (daily rms) log rms of the modified error x - mu over the day, which includes the day's mean miss, or (within-day rms) log rms of x - mu minus its day mean. Both realized spread series depend on the model's mu, so they differ between models.

| model               | bias R^2       | bias corr     | shape R^2     | shape corr    | spread corr (daily rms)   | spread corr (within-day rms)   |
|:--------------------|:---------------|:--------------|:--------------|:--------------|:--------------------------|:-------------------------------|
| raw                 | 0.000 ± 0.000  | -             | 0.000 ± 0.000 | -             | -                         | -                              |
| static              | 0.000 ± 0.000  | -             | 0.000 ± 0.000 | -             | -                         | -                              |
| block               | -0.075 ± 0.053 | 0.055 ± 0.061 | 0.022 ± 0.015 | 0.178 ± 0.028 | 0.102 ± 0.047             | 0.133 ± 0.047                  |
| harm_blend          | 0.059 ± 0.034  | 0.228 ± 0.059 | 0.071 ± 0.017 | 0.265 ± 0.030 | 0.245 ± 0.023             | 0.214 ± 0.017                  |
| gas_both_kalman     | 0.050 ± 0.038  | 0.234 ± 0.061 | 0.028 ± 0.016 | 0.180 ± 0.034 | 0.274 ± 0.019             | 0.224 ± 0.017                  |
| gas_both_harm_blend | 0.046 ± 0.036  | 0.230 ± 0.060 | 0.070 ± 0.018 | 0.263 ± 0.031 | 0.272 ± 0.018             | 0.226 ± 0.016                  |
