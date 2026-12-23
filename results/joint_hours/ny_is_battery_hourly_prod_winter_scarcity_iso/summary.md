# Joint hours 16-19, ny, method is

buses (1486, 1493), c0 [32.317, 31.501], spike [302.535, 301.821] $/MWh (plain theta0 snapshot samples, n 4000), rho 0.95, seed 20262100, 2000 tracker-law draws plus theta0, R 300, alpha 0.5; 4031716 OPF solves (15716 proposal scan and pilot), 6614 s.

Afternoon charging hours (10, 11) (2-hour block): 100 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.45753574016010645, 'bias|inv_nu': -0.20331136645688427} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.6549         0.0611      0.0014
spike_0    0.0613         0.0263      0.0006
mean_0    60.6101        11.3340      0.2534
rev_0    159.5143        36.1168      0.8076
none_1     0.7175         0.0645      0.0014
spike_1    0.0613         0.0263      0.0006
mean_1    59.8794        11.3272      0.2533
rev_1    154.1976        34.4337      0.7700

## Battery examples (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 1486 (j = 0), V0 74.66, theta0 best evening pair [1, 2] (0 = hour 16)

          mean      sd     se
net1    35.941  15.922  0.356
net2    82.828  36.169  0.809
net4    89.068  45.439  1.016
net42    6.240  10.672  0.239
spread  22.267  11.360  0.254

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
charging hours: largest price 967.27, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  37.3278 0.0000 0.0000
      0.55  41.0606 0.0000 0.0000
      0.60  44.7934 0.0015 0.0009
      0.65  48.5262 0.0120 0.0024
      0.70  52.2590 0.0320 0.0039
      0.75  55.9917 0.0665 0.0056
      0.80  59.7245 0.1205 0.0073
      0.85  63.4573 0.1800 0.0086
      0.90  67.1901 0.2585 0.0098
      0.95  70.9229 0.3440 0.0106
      1.00  74.6557 0.5690 0.0111
      1.05  78.3884 0.4755 0.0112
      1.10  82.1212 0.3965 0.0109
      1.15  85.8540 0.3225 0.0105
      1.20  89.5868 0.2620 0.0098
      1.25  93.3196 0.2105 0.0091
      1.30  97.0524 0.1575 0.0081
      1.35 100.7851 0.1225 0.0073
      1.40 104.5179 0.0940 0.0065
      1.45 108.2507 0.0705 0.0057
      1.50 111.9835 0.0490 0.0048
### bus 1493 (j = 1), V0 72.20, theta0 best evening pair [1, 2] (0 = hour 16)

          mean      sd     se
net1    32.296  14.290  0.320
net2    80.258  34.435  0.770
net4    91.639  45.325  1.013
net42   11.381  12.554  0.281
spread  22.910  11.331  0.253

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
charging hours: largest price 950.13, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  36.1021 0.0000 0.0000
      0.55  39.7123 0.0000 0.0000
      0.60  43.3225 0.0005 0.0005
      0.65  46.9327 0.0090 0.0021
      0.70  50.5429 0.0300 0.0038
      0.75  54.1531 0.0655 0.0055
      0.80  57.7633 0.1120 0.0071
      0.85  61.3735 0.1800 0.0086
      0.90  64.9837 0.2590 0.0098
      0.95  68.5939 0.3425 0.0106
      1.00  72.2041 0.5790 0.0110
      1.05  75.8143 0.4745 0.0112
      1.10  79.4245 0.3980 0.0109
      1.15  83.0347 0.3180 0.0104
      1.20  86.6449 0.2600 0.0098
      1.25  90.2551 0.2015 0.0090
      1.30  93.8653 0.1565 0.0081
      1.35  97.4755 0.1190 0.0072
      1.40 101.0858 0.0870 0.0063
      1.45 104.6960 0.0670 0.0056
      1.50 108.3062 0.0460 0.0047
