# Joint hours 16-19, texas2k, method is

buses (7293, 7049), price cap 1000.0 $/MWh (statistics at min(lambda, cap); columns _voll: at VOLL 5000.0, c0 [220.759, 35.831], spike [251.619, 40.387]), c0 [220.759, 35.831], spike [251.619, 40.387] $/MWh (plain theta0 snapshot samples, n 4000), rho 0.947, seed 20262150, 2000 tracker-law draws plus theta0, R 200, alpha 0.5; 2659748 OPF solves (9188 proposal scan and pilot), 14069 s.

Afternoon charging hours (10, 11) (2-hour block): 60 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.37571950459208264, 'bias|inv_nu': 0.10120308173730756} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

                  mean  sd_over_draws  se_of_mean
none_0          0.8669         0.0942      0.0021
spike_0         0.0629         0.0502      0.0011
mean_0        111.3545         9.9257      0.2219
rev_0         169.5058        34.7574      0.7772
none_1          0.1173         0.0665      0.0015
spike_1         0.3186         0.1009      0.0023
mean_1         41.3770         3.5656      0.0797
rev_1          81.4595         6.0163      0.1345
none_0_voll     0.8669         0.0942      0.0021
spike_0_voll    0.0629         0.0502      0.0011
mean_0_voll   115.4741        11.7805      0.2634
rev_0_voll    179.2164        36.7803      0.8224
none_1_voll     0.1173         0.0665      0.0015
spike_1_voll    0.3186         0.1009      0.0023
mean_1_voll    44.3850         7.1000      0.1588
rev_1_voll     87.6233        13.5026      0.3019

## Battery examples at min(lambda, cap 1000.0) (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 7293 (j = 0), V0 80.84, theta0 best evening pair [0, 1] (0 = hour 16)

           mean      sd     se
net1   -133.590  17.885  0.400
net2   -274.203  31.645  0.708
net4   -442.000  36.432  0.815
net42  -167.797  13.718  0.307
spread -110.500   9.108  0.204

pair differs from theta0 in 0.0030 (bootstrap se 0.0012) of the draws, 6 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 73.49 +- 1.34 $/MWh.
charging hours: largest price 1000.00, largest (weighted) share at VOLL 0.0167 (any draw).

 K_over_V0        K  share     se
      0.50  40.4179 0.0000 0.0000
      0.55  44.4597 0.0000 0.0000
      0.60  48.5015 0.0025 0.0011
      0.65  52.5433 0.0070 0.0019
      0.70  56.5851 0.0280 0.0037
      0.75  60.6269 0.0660 0.0056
      0.80  64.6687 0.1285 0.0075
      0.85  68.7105 0.2040 0.0090
      0.90  72.7523 0.2945 0.0102
      0.95  76.7941 0.3770 0.0108
      1.00  80.8359 0.5445 0.0111
      1.05  84.8777 0.4665 0.0112
      1.10  88.9195 0.3950 0.0109
      1.15  92.9613 0.3255 0.0105
      1.20  97.0031 0.2630 0.0098
      1.25 101.0449 0.1995 0.0089
      1.30 105.0867 0.1480 0.0079
      1.35 109.1285 0.0980 0.0066
      1.40 113.1703 0.0555 0.0051
      1.45 117.2121 0.0300 0.0038
      1.50 121.2538 0.0175 0.0029
### bus 7049 (j = 1), V0 39.16, theta0 best evening pair [2, 3] (0 = hour 16)

         mean      sd     se
net1    0.083   2.717  0.061
net2    2.491   5.992  0.134
net4    7.572  13.935  0.312
net42   5.080   8.118  0.182
spread  1.893   3.484  0.078

pair differs from theta0 in 0.0600 (bootstrap se 0.0054) of the draws, 120 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 29.62 +- 1.13 $/MWh.
charging hours: largest price 1000.00, largest (weighted) share at VOLL 0.0167 (any draw).

 K_over_V0       K  share     se
      0.50 19.5788 0.0000 0.0000
      0.55 21.5367 0.0000 0.0000
      0.60 23.4946 0.0000 0.0000
      0.65 25.4525 0.0000 0.0000
      0.70 27.4104 0.0000 0.0000
      0.75 29.3682 0.0000 0.0000
      0.80 31.3261 0.0000 0.0000
      0.85 33.2840 0.0000 0.0000
      0.90 35.2419 0.0000 0.0000
      0.95 37.1998 0.0095 0.0022
      1.00 39.1577 0.6405 0.0107
      1.05 41.1155 0.3225 0.0105
      1.10 43.0734 0.1635 0.0083
      1.15 45.0313 0.0810 0.0061
      1.20 46.9892 0.0415 0.0045
      1.25 48.9471 0.0260 0.0036
      1.30 50.9049 0.0155 0.0028
      1.35 52.8628 0.0080 0.0020
      1.40 54.8207 0.0055 0.0017
      1.45 56.7786 0.0020 0.0010
      1.50 58.7365 0.0010 0.0007
## Battery examples at VOLL 5000.0 (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 7293 (j = 0), V0 83.01, theta0 best evening pair [0, 1] (0 = hour 16)

           mean      sd     se
net1   -129.123  19.139  0.428
net2   -264.751  35.151  0.786
net4   -426.038  47.702  1.067
net42  -161.287  19.999  0.447
spread -106.510  11.926  0.267

pair differs from theta0 in 0.0060 (bootstrap se 0.0017) of the draws, 12 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 117.78 +- 3.28 $/MWh.
charging hours: largest price 5000.00, largest (weighted) share at VOLL 0.0083 (any draw).

 K_over_V0        K  share     se
      0.50  41.5072 0.0000 0.0000
      0.55  45.6579 0.0000 0.0000
      0.60  49.8086 0.0020 0.0010
      0.65  53.9593 0.0070 0.0019
      0.70  58.1101 0.0165 0.0028
      0.75  62.2608 0.0460 0.0047
      0.80  66.4115 0.0950 0.0066
      0.85  70.5622 0.1555 0.0081
      0.90  74.7129 0.2355 0.0095
      0.95  78.8636 0.3140 0.0104
      1.00  83.0144 0.6070 0.0109
      1.05  87.1651 0.5255 0.0112
      1.10  91.3158 0.4400 0.0111
      1.15  95.4665 0.3705 0.0108
      1.20  99.6172 0.2935 0.0102
      1.25 103.7680 0.2200 0.0093
      1.30 107.9187 0.1660 0.0083
      1.35 112.0694 0.1115 0.0070
      1.40 116.2201 0.0780 0.0060
      1.45 120.3708 0.0460 0.0047
      1.50 124.5215 0.0330 0.0040
### bus 7049 (j = 1), V0 40.41, theta0 best evening pair [2, 3] (0 = hour 16)

          mean      sd     se
net1     3.046   6.638  0.148
net2     8.545  13.799  0.309
net4    19.384  28.788  0.644
net42   10.838  15.306  0.342
spread   4.846   7.197  0.161

pair differs from theta0 in 0.2215 (bootstrap se 0.0095) of the draws, 443 draws, 9 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 77.66 +- 3.37 $/MWh.
charging hours: largest price 4783.25, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0       K  share     se
      0.50 20.2027 0.0000 0.0000
      0.55 22.2229 0.0000 0.0000
      0.60 24.2432 0.0000 0.0000
      0.65 26.2635 0.0000 0.0000
      0.70 28.2837 0.0000 0.0000
      0.75 30.3040 0.0000 0.0000
      0.80 32.3243 0.0000 0.0000
      0.85 34.3445 0.0000 0.0000
      0.90 36.3648 0.0000 0.0000
      0.95 38.3851 0.1035 0.0068
      1.00 40.4053 0.6235 0.0108
      1.05 42.4256 0.4470 0.0111
      1.10 44.4459 0.3135 0.0104
      1.15 46.4661 0.2160 0.0092
      1.20 48.4864 0.1590 0.0082
      1.25 50.5067 0.1230 0.0073
      1.30 52.5269 0.0950 0.0066
      1.35 54.5472 0.0700 0.0057
      1.40 56.5675 0.0520 0.0050
      1.45 58.5877 0.0395 0.0044
      1.50 60.6080 0.0315 0.0039
