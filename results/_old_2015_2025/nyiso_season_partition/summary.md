# Season partition: calendar quarters vs meteorological (DJF/MAM/JJA/SON)

Data: results/nyiso_params/params.parquet, grouping 'month', 11 years (2015-2025), 11 zones x 6 hour blocks (block 'all' and zone-pair rho excluded), parameters ['b', 'log_s', 'inv_nu', 'skew']. No NYCA aggregate exists at month level; the pooled rows stand in for it.

W = sum over seasons of var of the season's 3 month means / var of the 12 month means (month means averaged over years). Lower = more homogeneous. Bootstrap: resample years with replacement, 1000 replicates, seed 20261118. se is the bootstrap sd. Diff = W_cal - W_met (positive favours meteorological).

## Pooled over zones x blocks

| parameter | stat | W calendar | W meteorological | diff | se(diff) |
|---|---|---|---|---|---|
| b | median | 0.344 | 0.301 | +0.044 | 0.048 |
| b | mean | 0.402 | 0.344 | +0.058 | 0.045 |
| log_s | median | 0.321 | 0.386 | -0.065 | 0.084 |
| log_s | mean | 0.379 | 0.393 | -0.013 | 0.066 |
| inv_nu | median | 0.705 | 0.705 | +0.000 | 0.072 |
| inv_nu | mean | 0.693 | 0.704 | -0.011 | 0.062 |
| skew | median | 0.703 | 0.532 | +0.170 | 0.051 |
| skew | mean | 0.685 | 0.553 | +0.132 | 0.039 |

## Share of zone x block cells where meteorological is lower

| parameter | share |
|---|---|
| b | 0.56 |
| log_s | 0.41 |
| inv_nu | 0.53 |
| skew | 0.74 |

## Which months drive the difference

Mean (over zones x blocks) of each month's squared deviation from its season mean, divided by the total sum of squares of the 12 month means; summing over months gives W. Columns are months; calendar row then meteorological row.

| parameter | partition | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | calendar | 0.060 | 0.011 | 0.068 | 0.042 | 0.021 | 0.039 | 0.022 | 0.016 | 0.041 | 0.035 | 0.026 | 0.023 |
| b | meteor. | 0.031 | 0.016 | 0.018 | 0.017 | 0.035 | 0.013 | 0.012 | 0.011 | 0.080 | 0.022 | 0.067 | 0.021 |
| log_s | calendar | 0.039 | 0.014 | 0.058 | 0.041 | 0.008 | 0.042 | 0.025 | 0.020 | 0.017 | 0.024 | 0.033 | 0.058 |
| log_s | meteor. | 0.032 | 0.017 | 0.025 | 0.012 | 0.028 | 0.016 | 0.017 | 0.028 | 0.094 | 0.020 | 0.055 | 0.049 |
| inv_nu | calendar | 0.029 | 0.028 | 0.031 | 0.081 | 0.080 | 0.057 | 0.040 | 0.058 | 0.054 | 0.059 | 0.071 | 0.105 |
| inv_nu | meteor. | 0.061 | 0.045 | 0.049 | 0.047 | 0.110 | 0.050 | 0.041 | 0.055 | 0.029 | 0.053 | 0.038 | 0.127 |
| skew | calendar | 0.032 | 0.034 | 0.049 | 0.032 | 0.055 | 0.052 | 0.037 | 0.069 | 0.109 | 0.058 | 0.042 | 0.116 |
| skew | meteor. | 0.036 | 0.047 | 0.043 | 0.020 | 0.062 | 0.073 | 0.033 | 0.055 | 0.039 | 0.035 | 0.027 | 0.083 |

Difference (calendar - meteorological) by month, same units:

| parameter | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b | +0.028 | -0.005 | +0.050 | +0.025 | -0.014 | +0.026 | +0.010 | +0.004 | -0.039 | +0.012 | -0.041 | +0.002 |
| log_s | +0.008 | -0.003 | +0.033 | +0.028 | -0.020 | +0.026 | +0.008 | -0.008 | -0.077 | +0.004 | -0.022 | +0.009 |
| inv_nu | -0.032 | -0.016 | -0.018 | +0.034 | -0.030 | +0.007 | -0.001 | +0.003 | +0.026 | +0.006 | +0.032 | -0.022 |
| skew | -0.003 | -0.014 | +0.005 | +0.011 | -0.007 | -0.020 | +0.004 | +0.014 | +0.070 | +0.023 | +0.015 | +0.033 |
