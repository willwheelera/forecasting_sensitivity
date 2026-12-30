# Joint hours 16-19, texas2k, method is

buses (7293, 7049), price cap 1000.0 $/MWh (statistics at min(lambda, cap); columns _voll: at VOLL 5000.0, c0 [231.182, 35.71], spike [376.594, 135.629]), c0 [231.182, 35.71], spike [376.594, 135.629] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso_fs6000), rho 0.947, seed 20262150, 2000 tracker-law draws plus theta0, R 200, alpha 0.5; 2660956 OPF solves (10396 proposal scan and pilot), 42607 s.

Afternoon charging hours (10, 11) (2-hour block): 60 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.37571950459208264, 'bias|inv_nu': 0.10120308173730756} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

                  mean  sd_over_draws  se_of_mean
none_0          0.7736         0.0929      0.0021
spike_0         0.0317         0.0291      0.0006
mean_0        188.8753         7.6692      0.1715
rev_0         369.8781        20.6989      0.4628
none_1          0.5947         0.1193      0.0027
spike_1         0.0352         0.0326      0.0007
mean_1         39.7805         7.1365      0.1596
rev_1          81.9114        15.8192      0.3537
none_0_voll     0.7736         0.0929      0.0021
spike_0_voll    0.0317         0.0291      0.0006
mean_0_voll   193.6165        15.8394      0.3542
rev_0_voll    381.3945        39.6401      0.8864
none_1_voll     0.5947         0.1193      0.0027
spike_1_voll    0.0352         0.0326      0.0007
mean_1_voll    43.3195        14.1289      0.3159
rev_1_voll     89.9658        31.5394      0.7052

## Battery examples at min(lambda, cap 1000.0) (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 7293 (j = 0), V0 181.70, theta0 best evening pair [0, 2] (0 = hour 16)

           mean      sd     se
net1     94.469  17.158  0.384
net2    216.322  30.734  0.687
net4    448.389  55.642  1.244
net42   232.067  26.462  0.592
spread  112.097  13.911  0.311

pair differs from theta0 in 0.8945 (bootstrap se 0.0070) of the draws, 1789 draws, 607 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 55.72 +- 0.97 $/MWh.
charging hours: largest price 1000.00, largest (weighted) share at VOLL 0.0250 (any draw).

 K_over_V0        K  share     se
      0.50  90.8501 0.0000 0.0000
      0.55  99.9351 0.0000 0.0000
      0.60 109.0201 0.0000 0.0000
      0.65 118.1051 0.0000 0.0000
      0.70 127.1901 0.0000 0.0000
      0.75 136.2751 0.0000 0.0000
      0.80 145.3601 0.0000 0.0000
      0.85 154.4451 0.0000 0.0000
      0.90 163.5301 0.0050 0.0016
      0.95 172.6151 0.0560 0.0051
      1.00 181.7001 0.5590 0.0111
      1.05 190.7851 0.2160 0.0092
      1.10 199.8701 0.0755 0.0059
      1.15 208.9552 0.0325 0.0040
      1.20 218.0402 0.0130 0.0025
      1.25 227.1252 0.0070 0.0019
      1.30 236.2102 0.0025 0.0011
      1.35 245.2952 0.0010 0.0007
      1.40 254.3802 0.0000 0.0000
      1.45 263.4652 0.0000 0.0000
      1.50 272.5502 0.0000 0.0000
### bus 7049 (j = 1), V0 37.21, theta0 best evening pair [0, 3] (0 = hour 16)

          mean      sd     se
net1     7.296   7.364  0.165
net2    13.707  14.666  0.328
net4    22.714  26.417  0.591
net42    9.007  11.903  0.266
spread   5.678   6.604  0.148

pair differs from theta0 in 0.8600 (bootstrap se 0.0076) of the draws, 1720 draws, 392 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 31.09 +- 1.26 $/MWh.
charging hours: largest price 1000.00, largest (weighted) share at VOLL 0.0250 (any draw).

 K_over_V0       K  share     se
      0.50 18.6043 0.0000 0.0000
      0.55 20.4648 0.0000 0.0000
      0.60 22.3252 0.0000 0.0000
      0.65 24.1857 0.0000 0.0000
      0.70 26.0461 0.0000 0.0000
      0.75 27.9065 0.0000 0.0000
      0.80 29.7670 0.0000 0.0000
      0.85 31.6274 0.0000 0.0000
      0.90 33.4878 0.0010 0.0007
      0.95 35.3483 0.1625 0.0082
      1.00 37.2087 0.6125 0.0109
      1.05 39.0691 0.4575 0.0111
      1.10 40.9296 0.3365 0.0106
      1.15 42.7900 0.2520 0.0097
      1.20 44.6504 0.1940 0.0088
      1.25 46.5109 0.1470 0.0079
      1.30 48.3713 0.1150 0.0071
      1.35 50.2317 0.0940 0.0065
      1.40 52.0922 0.0740 0.0059
      1.45 53.9526 0.0625 0.0054
      1.50 55.8130 0.0490 0.0048
## Battery examples at VOLL 5000.0 (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 7293 (j = 0), V0 182.82, theta0 best evening pair [0, 2] (0 = hour 16)

           mean      sd     se
net1    100.180  23.178  0.518
net2    227.199  41.757  0.934
net4    466.075  71.536  1.600
net42   238.876  31.563  0.706
spread  116.519  17.884  0.400

pair differs from theta0 in 0.9015 (bootstrap se 0.0069) of the draws, 1803 draws, 576 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 85.37 +- 3.13 $/MWh.
charging hours: largest price 5000.00, largest (weighted) share at VOLL 0.0167 (any draw).

 K_over_V0        K  share     se
      0.50  91.4094 0.0000 0.0000
      0.55 100.5503 0.0000 0.0000
      0.60 109.6913 0.0000 0.0000
      0.65 118.8322 0.0000 0.0000
      0.70 127.9732 0.0000 0.0000
      0.75 137.1141 0.0000 0.0000
      0.80 146.2550 0.0000 0.0000
      0.85 155.3960 0.0000 0.0000
      0.90 164.5369 0.0040 0.0014
      0.95 173.6779 0.0575 0.0052
      1.00 182.8188 0.5965 0.0110
      1.05 191.9597 0.3080 0.0103
      1.10 201.1007 0.1745 0.0085
      1.15 210.2416 0.1055 0.0069
      1.20 219.3826 0.0665 0.0056
      1.25 228.5235 0.0455 0.0047
      1.30 237.6644 0.0340 0.0041
      1.35 246.8054 0.0230 0.0034
      1.40 255.9463 0.0160 0.0028
      1.45 265.0873 0.0125 0.0025
      1.50 274.2282 0.0105 0.0023
### bus 7049 (j = 1), V0 37.89, theta0 best evening pair [0, 3] (0 = hour 16)

          mean      sd     se
net1    11.081  15.753  0.352
net2    21.251  31.178  0.697
net4    35.849  56.246  1.258
net42   14.598  25.377  0.567
spread   8.962  14.062  0.314

pair differs from theta0 in 0.8815 (bootstrap se 0.0072) of the draws, 1763 draws, 456 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 64.63 +- 3.94 $/MWh.
charging hours: largest price 4992.97, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0       K  share     se
      0.50 18.9430 0.0000 0.0000
      0.55 20.8373 0.0000 0.0000
      0.60 22.7316 0.0000 0.0000
      0.65 24.6259 0.0000 0.0000
      0.70 26.5202 0.0000 0.0000
      0.75 28.4145 0.0000 0.0000
      0.80 30.3088 0.0000 0.0000
      0.85 32.2031 0.0000 0.0000
      0.90 34.0974 0.0125 0.0025
      0.95 35.9917 0.2035 0.0090
      1.00 37.8860 0.6250 0.0108
      1.05 39.7803 0.5195 0.0112
      1.10 41.6746 0.4205 0.0110
      1.15 43.5689 0.3415 0.0106
      1.20 45.4632 0.2840 0.0101
      1.25 47.3576 0.2440 0.0096
      1.30 49.2519 0.2025 0.0090
      1.35 51.1462 0.1745 0.0085
      1.40 53.0405 0.1545 0.0081
      1.45 54.9348 0.1340 0.0076
      1.50 56.8291 0.1165 0.0072
