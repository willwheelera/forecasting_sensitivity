# Joint hours 16-19, texas2k, method is

buses (7293, 7049), c0 [231.182, 35.71], spike [376.594, 135.629] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso_fs6000), rho 0.947, seed 20262150, 2000 tracker-law draws plus theta0, R 200, alpha 0.5; 2660956 OPF solves (10396 proposal scan and pilot), 44919 s.

Afternoon charging hours (10, 11) (2-hour block): 60 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.37571950459208264, 'bias|inv_nu': 0.10120308173730756} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.7736         0.0929      0.0021
spike_0    0.0317         0.0291      0.0006
mean_0   193.6165        15.8394      0.3542
rev_0    381.3945        39.6401      0.8864
none_1     0.5947         0.1193      0.0027
spike_1    0.0352         0.0326      0.0007
mean_1    43.3195        14.1289      0.3159
rev_1     89.9658        31.5394      0.7052

## Battery examples (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 7293 (j = 0), V0 182.82, theta0 best evening pair [0, 2] (0 = hour 16)

           mean      sd     se
net1    100.180  23.178  0.518
net2    227.199  41.757  0.934
net4    466.075  71.536  1.600
net42   238.876  31.563  0.706
spread  116.519  17.884  0.400

pair differs from theta0 in 0.9015 (bootstrap se 0.0069) of the draws, 1803 draws, 576 beyond 2 se of the pair difference.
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
