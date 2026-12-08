# Season partition: calendar quarters vs meteorological (DJF/MAM/JJA/SON)

Data: /home/wwheele1/forecasting_sensitivity/results/ercot_params/params.parquet, grouping 'month', 8 season-years (2017-2025, Sep-Aug), 8 zones x 6 hour blocks (block 'all' and zone-pair rho excluded), parameters ['b', 'log_s', 'inv_nu', 'skew']. No total aggregate exists at month level; the pooled rows stand in for it.

W = sum over seasons of var of the season's 3 month means / var of the 12 month means (month means averaged over years). Lower = more homogeneous. Bootstrap: resample season-years with replacement, 1000 replicates, seed 20261118. se is the bootstrap sd. Diff = W_cal - W_met (positive favours meteorological).

## Pooled over zones x blocks

| parameter | stat | W calendar | W meteorological | diff | se(diff) |
|---|---|---|---|---|---|
| b | median | 0.460 | 0.422 | +0.038 | 0.086 |
| b | mean | 0.513 | 0.461 | +0.052 | 0.064 |
| log_s | median | 0.267 | 0.329 | -0.062 | 0.101 |
| log_s | mean | 0.360 | 0.366 | -0.006 | 0.086 |
| inv_nu | median | 0.729 | 0.666 | +0.062 | 0.052 |
| inv_nu | mean | 0.691 | 0.648 | +0.044 | 0.035 |
| skew | median | 0.520 | 0.395 | +0.125 | 0.070 |
| skew | mean | 0.547 | 0.442 | +0.104 | 0.046 |

## Share of zone x block cells where meteorological is lower

| parameter | share |
|---|---|
| b | 0.56 |
| log_s | 0.42 |
| inv_nu | 0.52 |
| skew | 0.73 |

## Which months drive the difference

Mean (over zones x blocks) of each month's squared deviation from its season mean, divided by the total sum of squares of the 12 month means; summing over months gives W. Columns are months; calendar row then meteorological row.

| parameter | partition | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | calendar | 0.032 | 0.024 | 0.056 | 0.037 | 0.044 | 0.058 | 0.060 | 0.019 | 0.064 | 0.059 | 0.025 | 0.035 |
| b | meteor. | 0.018 | 0.022 | 0.060 | 0.047 | 0.035 | 0.038 | 0.025 | 0.040 | 0.058 | 0.039 | 0.056 | 0.023 |
| log_s | calendar | 0.044 | 0.023 | 0.071 | 0.051 | 0.033 | 0.033 | 0.009 | 0.018 | 0.014 | 0.023 | 0.010 | 0.029 |
| log_s | meteor. | 0.016 | 0.031 | 0.016 | 0.024 | 0.052 | 0.040 | 0.006 | 0.034 | 0.066 | 0.015 | 0.036 | 0.030 |
| inv_nu | calendar | 0.087 | 0.049 | 0.068 | 0.081 | 0.038 | 0.073 | 0.047 | 0.026 | 0.068 | 0.069 | 0.035 | 0.049 |
| inv_nu | meteor. | 0.091 | 0.044 | 0.046 | 0.037 | 0.069 | 0.053 | 0.037 | 0.029 | 0.065 | 0.063 | 0.049 | 0.066 |
| skew | calendar | 0.037 | 0.056 | 0.067 | 0.061 | 0.034 | 0.062 | 0.022 | 0.027 | 0.028 | 0.078 | 0.028 | 0.047 |
| skew | meteor. | 0.036 | 0.042 | 0.033 | 0.032 | 0.048 | 0.027 | 0.028 | 0.020 | 0.037 | 0.053 | 0.048 | 0.037 |

Difference (calendar - meteorological) by month, same units:

| parameter | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | +0.015 | +0.002 | -0.003 | -0.010 | +0.009 | +0.020 | +0.034 | -0.021 | +0.006 | +0.020 | -0.032 | +0.012 |
| log_s | +0.028 | -0.008 | +0.055 | +0.028 | -0.019 | -0.007 | +0.003 | -0.016 | -0.052 | +0.008 | -0.027 | -0.000 |
| inv_nu | -0.004 | +0.005 | +0.022 | +0.044 | -0.031 | +0.021 | +0.011 | -0.003 | +0.004 | +0.006 | -0.014 | -0.017 |
| skew | +0.000 | +0.015 | +0.034 | +0.029 | -0.014 | +0.035 | -0.006 | +0.007 | -0.009 | +0.025 | -0.020 | +0.009 |
