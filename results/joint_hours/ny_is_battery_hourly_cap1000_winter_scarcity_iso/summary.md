# Joint hours 16-19, ny, method is

buses (1486, 1493), price cap 1000.0 $/MWh (statistics at min(lambda, cap); columns _voll: at VOLL 2000.0, c0 [32.317, 31.501], spike [302.535, 301.821]), c0 [32.317, 31.501], spike [302.535, 301.821] $/MWh (plain theta0 snapshot samples, n 4000), rho 0.95, seed 20262100, 2000 tracker-law draws plus theta0, R 300, alpha 0.5; 4031716 OPF solves (15716 proposal scan and pilot), 2432 s.

Afternoon charging hours (10, 11) (2-hour block): 100 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.45753574016010645, 'bias|inv_nu': -0.20331136645688427} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

                  mean  sd_over_draws  se_of_mean
none_0          0.6549         0.0611      0.0014
spike_0         0.0613         0.0263      0.0006
mean_0         60.2457        11.1446      0.2492
rev_0         158.8220        35.8099      0.8007
none_1          0.7175         0.0645      0.0014
spike_1         0.0613         0.0263      0.0006
mean_1         59.5278        11.1452      0.2492
rev_1         153.5630        34.1529      0.7637
none_0_voll     0.6549         0.0611      0.0014
spike_0_voll    0.0613         0.0263      0.0006
mean_0_voll    60.6101        11.3340      0.2534
rev_0_voll    159.5143        36.1168      0.8076
none_1_voll     0.7175         0.0645      0.0014
spike_1_voll    0.0613         0.0263      0.0006
mean_1_voll    59.8794        11.3272      0.2533
rev_1_voll    154.1976        34.4337      0.7700

## Battery examples at min(lambda, cap 1000.0) (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 1486 (j = 0), V0 74.43, theta0 best evening pair [1, 2] (0 = hour 16)

          mean      sd     se
net1    35.856  15.897  0.355
net2    82.136  35.862  0.802
net4    87.611  44.683  0.999
net42    5.475  10.133  0.227
spread  21.903  11.171  0.250

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 132.13 +- 1.89 $/MWh.
charging hours: largest price 967.27, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  37.2174 0.0000 0.0000
      0.55  40.9392 0.0000 0.0000
      0.60  44.6609 0.0015 0.0009
      0.65  48.3827 0.0100 0.0022
      0.70  52.1044 0.0320 0.0039
      0.75  55.8262 0.0670 0.0056
      0.80  59.5479 0.1195 0.0073
      0.85  63.2696 0.1800 0.0086
      0.90  66.9914 0.2610 0.0098
      0.95  70.7131 0.3465 0.0106
      1.00  74.4349 0.5715 0.0111
      1.05  78.1566 0.4735 0.0112
      1.10  81.8784 0.3960 0.0109
      1.15  85.6001 0.3175 0.0104
      1.20  89.3218 0.2590 0.0098
      1.25  93.0436 0.2080 0.0091
      1.30  96.7653 0.1565 0.0081
      1.35 100.4871 0.1200 0.0073
      1.40 104.2088 0.0880 0.0063
      1.45 107.9306 0.0680 0.0056
      1.50 111.6523 0.0475 0.0048
### bus 1493 (j = 1), V0 72.01, theta0 best evening pair [1, 2] (0 = hour 16)

          mean      sd     se
net1    32.222  14.271  0.319
net2    79.624  34.155  0.764
net4    90.232  44.597  0.997
net42   10.609  12.037  0.269
spread  22.558  11.149  0.249

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 125.72 +- 1.96 $/MWh.
charging hours: largest price 950.13, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  36.0068 0.0000 0.0000
      0.55  39.6075 0.0000 0.0000
      0.60  43.2081 0.0010 0.0007
      0.65  46.8088 0.0090 0.0021
      0.70  50.4095 0.0305 0.0038
      0.75  54.0102 0.0660 0.0056
      0.80  57.6109 0.1115 0.0070
      0.85  61.2115 0.1785 0.0086
      0.90  64.8122 0.2590 0.0098
      0.95  68.4129 0.3440 0.0106
      1.00  72.0136 0.5775 0.0110
      1.05  75.6142 0.4720 0.0112
      1.10  79.2149 0.3955 0.0109
      1.15  82.8156 0.3155 0.0104
      1.20  86.4163 0.2570 0.0098
      1.25  90.0170 0.1990 0.0089
      1.30  93.6176 0.1555 0.0081
      1.35  97.2183 0.1165 0.0072
      1.40 100.8190 0.0855 0.0063
      1.45 104.4197 0.0660 0.0056
      1.50 108.0204 0.0450 0.0046
## Battery examples at VOLL 2000.0 (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 1486 (j = 0), V0 74.66, theta0 best evening pair [1, 2] (0 = hour 16)

          mean      sd     se
net1    35.941  15.922  0.356
net2    82.828  36.169  0.809
net4    89.068  45.439  1.016
net42    6.240  10.672  0.239
spread  22.267  11.360  0.254

pair differs from theta0 in 0.0000 (bootstrap se 0.0000) of the draws, 0 draws, 0 beyond 2 se of the pair difference.
s_w (sd of one day's V at theta0): 133.87 +- 1.85 $/MWh.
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
s_w (sd of one day's V at theta0): 127.29 +- 1.93 $/MWh.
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
