# Joint hours 16-19, ny, method is

buses (1486, 1493), c0 [32.516, 31.501], spike [782.534, 781.821] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso), rho 0.95, seed 20262100, 20 tracker-law draws plus theta0, R 300, alpha 0.5; 72316 OPF solves (16316 proposal scan and pilot), 68 s.

Afternoon charging hours (10, 11) (2-hour block): 100 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.45753574016010645, 'bias|inv_nu': -0.20331136645688427} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.7135         0.0693      0.0155
spike_0    0.0346         0.0207      0.0046
mean_0    68.0730        19.9203      4.4543
rev_0    162.3470        51.7651     11.5750
none_1     0.7020         0.0759      0.0170
spike_1    0.0346         0.0207      0.0046
mean_1    67.1734        19.8336      4.4349
rev_1    160.3281        51.3760     11.4880

## Battery examples (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 1486 (j = 0), V0 75.50, theta0 best evening pair [1, 2] (0 = hour 16)

           mean      sd      se
net1     32.808  21.334   4.770
net2     84.861  51.716  11.564
net4    117.319  79.588  17.796
net42    32.458  28.040   6.270
spread   29.330  19.897   4.449

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
charging hours: largest price 34.38, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  37.7507   0.00 0.0000
      0.55  41.5258   0.00 0.0000
      0.60  45.3008   0.05 0.0487
      0.65  49.0759   0.05 0.0487
      0.70  52.8510   0.05 0.0487
      0.75  56.6260   0.10 0.0671
      0.80  60.4011   0.25 0.0968
      0.85  64.1762   0.35 0.1067
      0.90  67.9512   0.40 0.1095
      0.95  71.7263   0.40 0.1095
      1.00  75.5014   0.45 0.1112
      1.05  79.2764   0.35 0.1067
      1.10  83.0515   0.35 0.1067
      1.15  86.8266   0.30 0.1025
      1.20  90.6016   0.30 0.1025
      1.25  94.3767   0.30 0.1025
      1.30  98.1518   0.30 0.1025
      1.35 101.9268   0.30 0.1025
      1.40 105.7019   0.30 0.1025
      1.45 109.4770   0.25 0.0968
      1.50 113.2521   0.20 0.0894
### bus 1493 (j = 1), V0 74.50, theta0 best evening pair [1, 2] (0 = hour 16)

           mean      sd      se
net1     33.986  21.156   4.731
net2     87.304  51.275  11.465
net4    122.646  79.130  17.694
net42    35.342  28.020   6.266
spread   30.662  19.783   4.424

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
charging hours: largest price 31.50, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  37.2480   0.00 0.0000
      0.55  40.9728   0.00 0.0000
      0.60  44.6976   0.05 0.0487
      0.65  48.4224   0.05 0.0487
      0.70  52.1472   0.05 0.0487
      0.75  55.8720   0.10 0.0671
      0.80  59.5968   0.25 0.0968
      0.85  63.3216   0.35 0.1067
      0.90  67.0463   0.40 0.1095
      0.95  70.7711   0.40 0.1095
      1.00  74.4959   0.40 0.1095
      1.05  78.2207   0.35 0.1067
      1.10  81.9455   0.35 0.1067
      1.15  85.6703   0.30 0.1025
      1.20  89.3951   0.30 0.1025
      1.25  93.1199   0.30 0.1025
      1.30  96.8447   0.30 0.1025
      1.35 100.5695   0.30 0.1025
      1.40 104.2943   0.30 0.1025
      1.45 108.0191   0.25 0.0968
      1.50 111.7439   0.20 0.0894
