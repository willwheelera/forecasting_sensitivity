# Joint hours 16-19, texas2k, method is

buses (7293, 7049), c0 [231.182, 35.71], spike [376.594, 135.629] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso_fs6000), rho 0.947, seed 1, 2 tracker-law draws plus theta0, R 4, alpha 0.5; 10718 OPF solves (10438 proposal scan and pilot), 55 s.

Afternoon charging hours (10, 11) (2-hour block): 2 plain blocks per draw (12-15 law), hourly operating points (load, renewables, commitment per hour; errors scaled by the hour load ratio), coupling 0.8, theta0 x8.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.37571950459208264, 'bias|inv_nu': 0.10120308173730756} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.4730         0.1393      0.0985
spike_0    0.0686         0.0970      0.0686
mean_0   217.3054        13.5857      9.6065
rev_0    452.9681        10.5295      7.4455
none_1     0.6676         0.0820      0.0580
spike_1    0.0686         0.0970      0.0686
mean_1    39.6128         5.9539      4.2101
rev_1     83.0952        14.9642     10.5813

## Battery examples (bus j; d MWh duration; eff 0.85); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's

### bus 7293 (j = 0), V0 173.67, theta0 best evening pair [0, 1] (0 = hour 16)

           mean      sd      se
net1    146.389   8.290   5.862
net2    272.499   1.386   0.980
net4    508.283  36.055  25.495
net42   235.784  34.670  24.515
spread  127.071   9.014   6.374

pair differs from theta0 in 1.0000 (bootstrap se 0.0000) of the draws, 2 draws, 1 beyond 2 se of the pair difference.
charging hours: largest price 196.04, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0        K  share     se
      0.50  86.8365    0.0 0.0000
      0.55  95.5201    0.0 0.0000
      0.60 104.2038    0.0 0.0000
      0.65 112.8874    0.0 0.0000
      0.70 121.5710    0.0 0.0000
      0.75 130.2547    0.0 0.0000
      0.80 138.9383    0.0 0.0000
      0.85 147.6220    0.0 0.0000
      0.90 156.3056    0.0 0.0000
      0.95 164.9893    0.0 0.0000
      1.00 173.6729    1.0 0.0000
      1.05 182.3566    1.0 0.0000
      1.10 191.0402    1.0 0.0000
      1.15 199.7239    1.0 0.0000
      1.20 208.4075    1.0 0.0000
      1.25 217.0912    1.0 0.0000
      1.30 225.7748    0.5 0.3536
      1.35 234.4584    0.0 0.0000
      1.40 243.1421    0.0 0.0000
      1.45 251.8257    0.0 0.0000
      1.50 260.5094    0.0 0.0000
### bus 7049 (j = 1), V0 37.06, theta0 best evening pair [1, 3] (0 = hour 16)

          mean      sd      se
net1     9.988   8.192   5.793
net2    14.653  13.250   9.369
net4    21.566  20.387  14.416
net42    6.914   7.137   5.047
spread   5.392   5.097   3.604

pair differs from theta0 in 1.0000 (bootstrap se 0.0000) of the draws, 2 draws, 1 beyond 2 se of the pair difference.
charging hours: largest price 32.33, largest (weighted) share at VOLL 0.0000 (any draw).

 K_over_V0       K  share     se
      0.50 18.5310    0.0 0.0000
      0.55 20.3841    0.0 0.0000
      0.60 22.2372    0.0 0.0000
      0.65 24.0903    0.0 0.0000
      0.70 25.9434    0.0 0.0000
      0.75 27.7965    0.0 0.0000
      0.80 29.6496    0.0 0.0000
      0.85 31.5027    0.0 0.0000
      0.90 33.3558    0.0 0.0000
      0.95 35.2090    0.0 0.0000
      1.00 37.0621    0.5 0.3536
      1.05 38.9152    0.5 0.3536
      1.10 40.7683    0.5 0.3536
      1.15 42.6214    0.5 0.3536
      1.20 44.4745    0.5 0.3536
      1.25 46.3276    0.5 0.3536
      1.30 48.1807    0.0 0.0000
      1.35 50.0338    0.0 0.0000
      1.40 51.8869    0.0 0.0000
      1.45 53.7400    0.0 0.0000
      1.50 55.5931    0.0 0.0000
