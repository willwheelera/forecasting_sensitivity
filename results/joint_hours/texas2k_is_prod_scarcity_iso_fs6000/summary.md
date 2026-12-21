# Joint hours 16-19, texas2k, method is

buses (7293, 7049), c0 [231.182, 35.71], spike [376.594, 135.629] $/MWh (centre run strata_A_ml_inner_tracker_scarcity_iso_fs6000), rho 0.947, seed 20261950, 2000 tracker-law draws plus theta0, R 200, alpha 0.5; 2411706 OPF solves (10506 proposal scan and pilot), 43241 s.

Outer law: same-zone groups drawn jointly with r = {'log_s|inv_nu': -0.37571950459208264, 'bias|inv_nu': 0.10120308173730756} (as the nested runs).

Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):

             mean  sd_over_draws  se_of_mean
none_0     0.7964         0.0932      0.0021
spike_0    0.0301         0.0290      0.0006
mean_0   201.4523        14.5252      0.3248
rev_0    409.6873        32.2247      0.7206
none_1     0.7992         0.1259      0.0028
spike_1    0.0332         0.0324      0.0007
mean_1    42.3510        12.6017      0.2818
rev_1     85.3961        25.6867      0.5744
