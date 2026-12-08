# Season partition: calendar quarters vs meteorological (DJF/MAM/JJA/SON)

Data: /home/wwheele1/forecasting_sensitivity/results/nyiso_params/params.parquet, grouping 'month', 21 season-years (2005-2025, Mar-Feb), 11 zones x 6 hour blocks (block 'all' and zone-pair rho excluded), parameters ['b', 'log_s', 'inv_nu', 'skew']. No NYCA aggregate exists at month level; the pooled rows stand in for it.

W = sum over seasons of var of the season's 3 month means / var of the 12 month means (month means averaged over years). Lower = more homogeneous. Bootstrap: resample season-years with replacement, 1000 replicates, seed 20261118. se is the bootstrap sd. Diff = W_cal - W_met (positive favours meteorological).

## Pooled over zones x blocks

| parameter | stat | W calendar | W meteorological | diff | se(diff) |
|---|---|---|---|---|---|
| b | median | 0.335 | 0.278 | +0.056 | 0.053 |
| b | mean | 0.371 | 0.352 | +0.019 | 0.041 |
| log_s | median | 0.259 | 0.343 | -0.084 | 0.054 |
| log_s | mean | 0.311 | 0.360 | -0.049 | 0.049 |
| inv_nu | median | 0.712 | 0.742 | -0.030 | 0.053 |
| inv_nu | mean | 0.703 | 0.731 | -0.027 | 0.044 |
| skew | median | 0.681 | 0.506 | +0.175 | 0.051 |
| skew | mean | 0.681 | 0.525 | +0.156 | 0.036 |

## Share of zone x block cells where meteorological is lower

| parameter | share |
|---|---|
| b | 0.48 |
| log_s | 0.30 |
| inv_nu | 0.42 |
| skew | 0.76 |

## Which months drive the difference

Mean (over zones x blocks) of each month's squared deviation from its season mean, divided by the total sum of squares of the 12 month means; summing over months gives W. Columns are months; calendar row then meteorological row.

| parameter | partition | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | calendar | 0.049 | 0.016 | 0.053 | 0.042 | 0.034 | 0.050 | 0.022 | 0.018 | 0.032 | 0.021 | 0.020 | 0.013 |
| b | meteor. | 0.041 | 0.011 | 0.024 | 0.018 | 0.045 | 0.012 | 0.010 | 0.020 | 0.074 | 0.013 | 0.058 | 0.026 |
| log_s | calendar | 0.021 | 0.020 | 0.046 | 0.036 | 0.010 | 0.042 | 0.026 | 0.021 | 0.014 | 0.018 | 0.024 | 0.032 |
| log_s | meteor. | 0.014 | 0.025 | 0.033 | 0.012 | 0.029 | 0.012 | 0.021 | 0.026 | 0.079 | 0.010 | 0.056 | 0.042 |
| inv_nu | calendar | 0.036 | 0.025 | 0.038 | 0.085 | 0.085 | 0.043 | 0.041 | 0.054 | 0.036 | 0.064 | 0.084 | 0.113 |
| inv_nu | meteor. | 0.040 | 0.055 | 0.056 | 0.059 | 0.117 | 0.042 | 0.056 | 0.042 | 0.046 | 0.059 | 0.055 | 0.105 |
| skew | calendar | 0.042 | 0.036 | 0.043 | 0.041 | 0.074 | 0.069 | 0.060 | 0.044 | 0.117 | 0.053 | 0.040 | 0.062 |
| skew | meteor. | 0.029 | 0.047 | 0.046 | 0.039 | 0.065 | 0.046 | 0.032 | 0.037 | 0.054 | 0.053 | 0.036 | 0.041 |

Difference (calendar - meteorological) by month, same units:

| parameter | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | +0.008 | +0.006 | +0.029 | +0.024 | -0.011 | +0.038 | +0.012 | -0.002 | -0.042 | +0.008 | -0.038 | -0.013 |
| log_s | +0.007 | -0.004 | +0.013 | +0.024 | -0.019 | +0.030 | +0.005 | -0.004 | -0.065 | +0.008 | -0.032 | -0.011 |
| inv_nu | -0.004 | -0.029 | -0.018 | +0.026 | -0.032 | +0.001 | -0.015 | +0.012 | -0.010 | +0.005 | +0.028 | +0.008 |
| skew | +0.013 | -0.011 | -0.003 | +0.003 | +0.008 | +0.023 | +0.028 | +0.008 | +0.062 | +0.000 | +0.004 | +0.021 |
