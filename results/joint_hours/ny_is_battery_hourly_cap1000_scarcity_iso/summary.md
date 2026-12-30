# Joint hours 16-19, ny, method is

buses (1486, 1493), price cap 1000.0 $/MWh (statistics at min(lambda, cap); columns _voll: at VOLL 2000.0, c0 [32.516, 31.501], spike [782.534, 781.821]), c0 [32.516, 31.501], spike [782.534, 781.821] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso), rho 0.95, seed 20262100, 2000 tracker-law draws plus theta0, R 300, alpha 0.5; 4032316 OPF solves (16316 proposal scan and pilot), 3022 s.

Afternoon charging hours (10, 11) (2-hour block): 100 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.45753574016010645, 'bias|inv_nu': -0.20331136645688427} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

                  mean  sd_over_draws  se_of_mean
none_0          0.7055         0.0657      0.0015
spike_0         0.0356         0.0215      0.0005
mean_0         66.5803        17.7333      0.3965
rev_0         158.1808        45.7839      1.0238
none_1          0.6934         0.0676      0.0015
spike_1         0.0356         0.0215      0.0005
mean_1         65.7399        17.6957      0.3957
rev_1         156.3476        45.5952      1.0195
none_0_voll     0.7055         0.0657      0.0015
spike_0_voll    0.0356         0.0215      0.0005
mean_0_voll    68.2308        19.2037      0.4294
rev_0_voll    163.5654        50.4755      1.1287
none_1_voll     0.6934         0.0676      0.0015
spike_1_voll    0.0356         0.0215      0.0005
mean_1_voll    67.3241        19.1096      0.4273
rev_1_voll    161.5104        50.0974      1.1202

## Battery examples at min(lambda, cap 1000.0) (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 1486 (j = 0), V0 73.76, theta0 best evening pair [1, 2] (0 = hour 16)

           mean      sd     se
net1     30.934  19.373  0.433
net2     80.674  45.816  1.024
net4    111.308  71.001  1.588
net42    30.634  25.419  0.568
spread   27.827  17.750  0.397

pair differs from theta0 in 0.0005 (bootstrap se 0.0005) of the draws, 1 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 144.29 +- 1.80 $/MWh.
charging hours: largest price 1000.00, largest (weighted) share at VOLL 0.0100 (any draw).

 K_over_V0        K  share     se
      0.50  36.8807 0.0010 0.0007
      0.55  40.5688 0.0050 0.0016
      0.60  44.2569 0.0185 0.0030
      0.65  47.9449 0.0370 0.0042
      0.70  51.6330 0.0770 0.0060
      0.75  55.3211 0.1245 0.0074
      0.80  59.0091 0.1920 0.0088
      0.85  62.6972 0.2490 0.0097
      0.90  66.3853 0.3160 0.0104
      0.95  70.0734 0.4035 0.0110
      1.00  73.7614 0.5235 0.0112
      1.05  77.4495 0.4575 0.0111
      1.10  81.1376 0.3900 0.0109
      1.15  84.8256 0.3400 0.0106
      1.20  88.5137 0.2860 0.0101
      1.25  92.2018 0.2400 0.0095
      1.30  95.8898 0.1975 0.0089
      1.35  99.5779 0.1750 0.0085
      1.40 103.2660 0.1420 0.0078
      1.45 106.9541 0.1150 0.0071
      1.50 110.6421 0.0980 0.0066
### bus 1493 (j = 1), V0 72.85, theta0 best evening pair [1, 2] (0 = hour 16)

           mean      sd     se
net1     32.181  19.216  0.430
net2     83.345  45.547  1.018
net4    116.954  70.695  1.581
net42    33.609  25.389  0.568
spread   29.239  17.674  0.395

pair differs from theta0 in 0.0005 (bootstrap se 0.0005) of the draws, 1 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 143.61 +- 1.80 $/MWh.
charging hours: largest price 1000.00, largest (weighted) share at VOLL 0.0100 (any draw).

 K_over_V0        K  share     se
      0.50  36.4236 0.0010 0.0007
      0.55  40.0659 0.0055 0.0017
      0.60  43.7083 0.0195 0.0031
      0.65  47.3507 0.0385 0.0043
      0.70  50.9930 0.0795 0.0060
      0.75  54.6354 0.1245 0.0074
      0.80  58.2777 0.1955 0.0089
      0.85  61.9201 0.2500 0.0097
      0.90  65.5624 0.3180 0.0104
      0.95  69.2048 0.4030 0.0110
      1.00  72.8472 0.5240 0.0112
      1.05  76.4895 0.4575 0.0111
      1.10  80.1319 0.3920 0.0109
      1.15  83.7742 0.3410 0.0106
      1.20  87.4166 0.2875 0.0101
      1.25  91.0589 0.2455 0.0096
      1.30  94.7013 0.2005 0.0090
      1.35  98.3437 0.1770 0.0085
      1.40 101.9860 0.1445 0.0079
      1.45 105.6284 0.1180 0.0072
      1.50 109.2707 0.1000 0.0067
## Battery examples at VOLL 2000.0 (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 1486 (j = 0), V0 75.50, theta0 best evening pair [1, 2] (0 = hour 16)

           mean      sd     se
net1     33.087  21.342  0.477
net2     86.042  50.509  1.129
net4    117.876  76.891  1.719
net42    31.834  26.583  0.594
spread   29.469  19.223  0.430

pair differs from theta0 in 0.0060 (bootstrap se 0.0017) of the draws, 12 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 158.86 +- 1.92 $/MWh.
charging hours: largest price 2000.00, largest (weighted) share at VOLL 0.0050 (any draw).

 K_over_V0        K  share     se
      0.50  37.7507 0.0010 0.0007
      0.55  41.5258 0.0055 0.0017
      0.60  45.3008 0.0230 0.0034
      0.65  49.0759 0.0415 0.0045
      0.70  52.8510 0.0855 0.0063
      0.75  56.6260 0.1295 0.0075
      0.80  60.4011 0.1960 0.0089
      0.85  64.1762 0.2570 0.0098
      0.90  67.9512 0.3265 0.0105
      0.95  71.7263 0.4025 0.0110
      1.00  75.5014 0.5255 0.0112
      1.05  79.2764 0.4630 0.0111
      1.10  83.0515 0.3980 0.0109
      1.15  86.8266 0.3495 0.0107
      1.20  90.6016 0.3000 0.0102
      1.25  94.3767 0.2555 0.0098
      1.30  98.1518 0.2170 0.0092
      1.35 101.9268 0.1870 0.0087
      1.40 105.7019 0.1600 0.0082
      1.45 109.4770 0.1345 0.0076
      1.50 113.2521 0.1165 0.0072
### bus 1493 (j = 1), V0 74.50, theta0 best evening pair [1, 2] (0 = hour 16)

           mean      sd     se
net1     34.243  21.105  0.472
net2     88.490  50.055  1.119
net4    123.256  76.366  1.708
net42    34.766  26.517  0.593
spread   30.814  19.091  0.427

pair differs from theta0 in 0.0040 (bootstrap se 0.0014) of the draws, 8 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 157.47 +- 1.90 $/MWh.
charging hours: largest price 1999.90, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  37.2480 0.0010 0.0007
      0.55  40.9728 0.0060 0.0017
      0.60  44.6976 0.0240 0.0034
      0.65  48.4224 0.0435 0.0046
      0.70  52.1472 0.0865 0.0063
      0.75  55.8720 0.1310 0.0075
      0.80  59.5968 0.1990 0.0089
      0.85  63.3216 0.2595 0.0098
      0.90  67.0463 0.3265 0.0105
      0.95  70.7711 0.4015 0.0110
      1.00  74.4959 0.5245 0.0112
      1.05  78.2207 0.4640 0.0112
      1.10  81.9455 0.3995 0.0110
      1.15  85.6703 0.3530 0.0107
      1.20  89.3951 0.3005 0.0103
      1.25  93.1199 0.2575 0.0098
      1.30  96.8447 0.2180 0.0092
      1.35 100.5695 0.1865 0.0087
      1.40 104.2943 0.1605 0.0082
      1.45 108.0191 0.1350 0.0076
      1.50 111.7439 0.1170 0.0072
