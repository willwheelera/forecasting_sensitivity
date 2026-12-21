# Joint hours 16-19, ny, method is

buses (1486, 1493), c0 [32.516, 31.501], spike [782.534, 781.821] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso), rho 0.95, seed 20262100, 4 tracker-law draws plus theta0, R 300, alpha 0.5; 41516 OPF solves (16316 proposal scan and pilot), 85 s.

Afternoon charging hours (10, 11) (2-hour block): 100 IS blocks per draw (same design as the evening), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.45753574016010645, 'bias|inv_nu': -0.20331136645688427} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.7469         0.0438      0.0219
spike_0    0.0370         0.0259      0.0130
mean_0    69.4984        25.4106     12.7053
rev_0    164.6549        63.9921     31.9960
none_1     0.7305         0.0435      0.0218
spike_1    0.0370         0.0259      0.0130
mean_1    68.5742        25.2904     12.6452
rev_1    162.4568        63.5474     31.7737

## Battery examples (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 1486 (j = 0), V0 75.50, theta0 best evening pair [1, 2] (0 = hour 16)

           mean       sd      se
net1     35.857   28.532  14.266
net2     87.304   63.808  31.904
net4    123.292  101.256  50.628
net42    35.988   37.527  18.763
spread   30.823   25.314  12.657

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
charging hours: largest price 2000.00, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  37.7507   0.00 0.0000
      0.55  41.5258   0.00 0.0000
      0.60  45.3008   0.00 0.0000
      0.65  49.0759   0.00 0.0000
      0.70  52.8510   0.00 0.0000
      0.75  56.6260   0.25 0.2165
      0.80  60.4011   0.25 0.2165
      0.85  64.1762   0.50 0.2500
      0.90  67.9512   0.50 0.2500
      0.95  71.7263   0.50 0.2500
      1.00  75.5014   0.50 0.2500
      1.05  79.2764   0.50 0.2500
      1.10  83.0515   0.50 0.2500
      1.15  86.8266   0.25 0.2165
      1.20  90.6016   0.25 0.2165
      1.25  94.3767   0.25 0.2165
      1.30  98.1518   0.25 0.2165
      1.35 101.9268   0.25 0.2165
      1.40 105.7019   0.25 0.2165
      1.45 109.4770   0.25 0.2165
      1.50 113.2521   0.25 0.2165
### bus 1493 (j = 1), V0 74.50, theta0 best evening pair [1, 2] (0 = hour 16)

           mean       sd      se
net1     37.091   28.346  14.173
net2     89.676   63.303  31.652
net4    128.736  100.669  50.335
net42    39.059   37.459  18.729
spread   32.184   25.167  12.584

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
charging hours: largest price 2000.00, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  37.2480   0.00 0.0000
      0.55  40.9728   0.00 0.0000
      0.60  44.6976   0.00 0.0000
      0.65  48.4224   0.00 0.0000
      0.70  52.1472   0.00 0.0000
      0.75  55.8720   0.25 0.2165
      0.80  59.5968   0.25 0.2165
      0.85  63.3216   0.50 0.2500
      0.90  67.0463   0.50 0.2500
      0.95  70.7711   0.50 0.2500
      1.00  74.4959   0.50 0.2500
      1.05  78.2207   0.50 0.2500
      1.10  81.9455   0.50 0.2500
      1.15  85.6703   0.25 0.2165
      1.20  89.3951   0.25 0.2165
      1.25  93.1199   0.25 0.2165
      1.30  96.8447   0.25 0.2165
      1.35 100.5695   0.25 0.2165
      1.40 104.2943   0.25 0.2165
      1.45 108.0191   0.25 0.2165
      1.50 111.7439   0.25 0.2165
