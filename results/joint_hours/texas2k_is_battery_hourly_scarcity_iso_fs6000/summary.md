# Joint hours 16-19, texas2k, method is

buses (7293, 7049), c0 [231.182, 35.71], spike [376.594, 135.629] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso_fs6000), rho 0.947, seed 20262150, 20 tracker-law draws plus theta0, R 200, alpha 0.5; 47356 OPF solves (10396 proposal scan and pilot), 932 s.

Afternoon charging hours (10, 11) (2-hour block): 60 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.37571950459208264, 'bias|inv_nu': 0.10120308173730756} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.7738         0.0985      0.0220
spike_0    0.0308         0.0303      0.0068
mean_0   192.7084        11.2732      2.5208
rev_0    379.3298        30.7366      6.8729
none_1     0.6282         0.1366      0.0305
spike_1    0.0340         0.0335      0.0075
mean_1    41.3804         8.7575      1.9582
rev_1     85.6123        20.0382      4.4807

## Battery examples (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 7293 (j = 0), V0 182.82, theta0 best evening pair [0, 2] (0 = hour 16)

           mean      sd      se
net1    101.862  19.343   4.325
net2    231.324  35.012   7.829
net4    474.823  66.898  14.959
net42   243.498  34.702   7.760
spread  118.706  16.725   3.740

pair differs from theta0 in 0.9000 (bootstrap se 0.0667) of the draws, 18 draws, 9 beyond 2 se of the pair difference.
charging hours: largest price 5000.00, largest (weighted) share at VOLL 0.0083 (any draw).

 K_over_V0        K  share     se
      0.50  91.4094   0.00 0.0000
      0.55 100.5503   0.00 0.0000
      0.60 109.6913   0.00 0.0000
      0.65 118.8322   0.00 0.0000
      0.70 127.9732   0.00 0.0000
      0.75 137.1141   0.00 0.0000
      0.80 146.2550   0.00 0.0000
      0.85 155.3960   0.00 0.0000
      0.90 164.5369   0.00 0.0000
      0.95 173.6779   0.00 0.0000
      1.00 182.8188   0.60 0.1095
      1.05 191.9597   0.30 0.1025
      1.10 201.1007   0.15 0.0798
      1.15 210.2416   0.15 0.0798
      1.20 219.3826   0.10 0.0671
      1.25 228.5235   0.05 0.0487
      1.30 237.6644   0.00 0.0000
      1.35 246.8054   0.00 0.0000
      1.40 255.9463   0.00 0.0000
      1.45 265.0873   0.00 0.0000
      1.50 274.2282   0.00 0.0000
### bus 7049 (j = 1), V0 37.89, theta0 best evening pair [0, 3] (0 = hour 16)

          mean      sd     se
net1     7.393  10.633  2.378
net2    13.802  20.278  4.534
net4    21.902  40.642  9.088
net42    8.099  20.746  4.639
spread   5.475  10.160  2.272

pair differs from theta0 in 0.8500 (bootstrap se 0.0800) of the draws, 17 draws, 2 beyond 2 se of the pair difference.
charging hours: largest price 4942.75, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0       K  share     se
      0.50 18.9430   0.00 0.0000
      0.55 20.8373   0.00 0.0000
      0.60 22.7316   0.00 0.0000
      0.65 24.6259   0.00 0.0000
      0.70 26.5202   0.00 0.0000
      0.75 28.4145   0.00 0.0000
      0.80 30.3088   0.00 0.0000
      0.85 32.2031   0.00 0.0000
      0.90 34.0974   0.00 0.0000
      0.95 35.9917   0.30 0.1025
      1.00 37.8860   0.55 0.1112
      1.05 39.7803   0.40 0.1095
      1.10 41.6746   0.40 0.1095
      1.15 43.5689   0.35 0.1067
      1.20 45.4632   0.25 0.0968
      1.25 47.3576   0.25 0.0968
      1.30 49.2519   0.20 0.0894
      1.35 51.1462   0.15 0.0798
      1.40 53.0405   0.15 0.0798
      1.45 54.9348   0.10 0.0671
      1.50 56.8291   0.10 0.0671
