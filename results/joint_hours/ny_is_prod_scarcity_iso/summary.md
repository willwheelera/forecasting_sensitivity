# Joint hours 16-19, ny, method is

buses (1486, 1493), c0 [32.516, 31.501], spike [782.534, 781.821] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso), rho 0.95, seed 20261900, 2000 tracker-law draws plus theta0, R 300, alpha 0.5; 3618116 OPF solves (16316 proposal scan and pilot), 7729 s.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.45753574016010645, 'bias|inv_nu': -0.20331136645688427} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.8171         0.0574      0.0013
spike_0    0.0203         0.0149      0.0003
mean_0    62.3536        16.8607      0.3770
rev_0    132.2322        37.0148      0.8277
none_1     0.8233         0.0582      0.0013
spike_1    0.0203         0.0149      0.0003
mean_1    61.5024        16.7964      0.3756
rev_1    130.5046        36.8709      0.8245
