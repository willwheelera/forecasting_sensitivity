# Hourly small run (B=20): draws vs fitted distribution, 2026-12-21

Source: draws.parquet of ny_is_battery_hourly_scarcity_iso and texas2k_is_battery_hourly_scarcity_iso_fs6000 (seeds 20262100 / 20262150). Index _0 = TX 7293, _1 = TX 7049; NY index 0 = bus 1486. betw_sd = sqrt(var over draws - mean se^2). within% = share of draws within 0.5/1/1.5/2/3 combined se of the fitted value (normal: 38/68/87/95/100). Script: scratch, reproduced below.

```
normal %: [38, 68, 87, 95, 100]
NY 1486 B= 20
  mean    x0=   63.502 mean=   68.073 betw_sd=  19.803 mean_se=  2.162 within%=[5, 5, 15, 25, 30] chi2 p=0.0e+00
  spike   x0=    0.032 mean=    0.035 betw_sd=   0.020 mean_se=  0.004 within%=[0, 10, 15, 20, 30] chi2 p=4.6e-125
  rev     x0=  151.003 mean=  162.347 betw_sd=  51.398 mean_se=  6.155 within%=[5, 20, 25, 25, 30] chi2 p=1.7e-288
  net42   x0=   25.538 mean=   32.458 betw_sd=  27.788 mean_se=  3.750 within%=[0, 5, 5, 20, 30] chi2 p=3.0e-226
  spread  x0=   24.769 mean=   29.330 betw_sd=  19.779 mean_se=  2.164 within%=[5, 5, 15, 25, 30] chi2 p=0.0e+00
  dpair   x0=    0.000 mean=    0.000 betw_sd=   0.000 mean_se=  0.000 within%=[0, 0, 0, 0, 0] chi2 p=nan
TX 7049 B= 20
  mean    x0=   37.061 mean=   41.380 betw_sd=   8.650 mean_se=  1.368 within%=[10, 15, 20, 25, 25] chi2 p=4.7e-239
  spike   x0=    0.021 mean=    0.034 betw_sd=   0.033 mean_se=  0.006 within%=[0, 5, 10, 20, 35] chi2 p=1.1e-186
  rev     x0=   75.772 mean=   85.612 betw_sd=  19.701 mean_se=  3.659 within%=[15, 15, 25, 25, 25] chi2 p=2.8e-200
  net42   x0=    5.515 mean=    8.099 betw_sd=   0.000 mean_se= 22.193 within%=[10, 20, 30, 40, 50] chi2 p=4.6e-44
  spread  x0=    3.582 mean=    5.475 betw_sd=   0.000 mean_se= 11.095 within%=[15, 25, 30, 35, 45] chi2 p=4.7e-67
  dpair   x0=    0.000 mean=    1.816 betw_sd=   3.435 mean_se=  2.103 within%=[10, 45, 75, 75, 75] chi2 p=nan
TX 7293 B= 20
  mean    x0=  187.204 mean=  192.708 betw_sd=  10.960 mean_se=  2.639 within%=[20, 30, 50, 60, 70] chi2 p=6.2e-48
  spike   x0=    0.019 mean=    0.031 betw_sd=   0.030 mean_se=  0.006 within%=[0, 5, 10, 20, 40] chi2 p=3.3e-175
  rev     x0=  365.638 mean=  379.330 betw_sd=  29.721 mean_se=  7.835 within%=[20, 35, 50, 65, 80] chi2 p=7.6e-35
  net42   x0=  234.015 mean=  243.498 betw_sd=  23.433 mean_se= 25.595 within%=[5, 30, 55, 60, 75] chi2 p=9.4e-25
  spread  x0=  112.623 mean=  118.706 betw_sd=  10.646 mean_se= 12.899 within%=[10, 25, 50, 55, 80] chi2 p=8.8e-28
  dpair   x0=    0.000 mean=    4.965 betw_sd=   2.790 mean_se=  2.729 within%=[5, 10, 20, 45, 75] chi2 p=nan
NY 1486 mean   theta0=  63.502  predictive=  68.073 +- 4.454
NY 1486 spike  theta0=   0.032  predictive=   0.035 +- 0.005
NY 1486 net2   theta0=  73.537  predictive=  84.861 +- 11.564
NY 1486 V      theta0=  75.501  predictive=  81.174 +- 5.788
TX 7049 mean   theta0=  37.061  predictive=  41.380 +- 1.958
TX 7049 spike  theta0=   0.021  predictive=   0.034 +- 0.008
TX 7049 net2   theta0=   8.814  predictive=  13.802 +- 4.534
TX 7049 V      theta0=  37.886  predictive=  42.806 +- 2.240
TX 7293 mean   theta0= 187.204  predictive= 192.708 +- 2.521
TX 7293 spike  theta0=   0.019  predictive=   0.031 +- 0.007
TX 7293 net2   theta0= 216.475  predictive= 231.324 +- 7.829
TX 7293 V      theta0= 182.819  predictive= 189.665 +- 3.436
```

```python
import numpy as np, pandas as pd, sys
from scipy import stats
cases=[('NY 1486','results/joint_hours/ny_is_battery_hourly_scarcity_iso/draws.parquet',0),
       ('TX 7049','results/joint_hours/texas2k_is_battery_hourly_scarcity_iso_fs6000/draws.parquet',1),
       ('TX 7293','results/joint_hours/texas2k_is_battery_hourly_scarcity_iso_fs6000/draws.parquet',0)]
qs=['mean','spike','rev','net42','spread','dpair']
ks=[0.5,1,1.5,2,3]
print('normal %:',[round(100*(2*stats.norm.cdf(k)-1)) for k in ks])
for name,p,j in cases:
    d=pd.read_parquet(p); t0=d[d.theta==0].iloc[0]; dr=d[d.theta!=0]
    print(name, 'B=',len(dr))
    for q in qs:
        c=f'{q}_{j}'
        if c not in d: continue
        x=dr[c].values; se=dr['se_'+c].values
        se0=t0['se_'+c]; x0=t0[c]
        z=(x-x0)/np.sqrt(se**2+se0**2)
        frac=[round(100*np.mean(abs(z)<=k)) for k in ks]
        sd_b=np.sqrt(max(x.var(ddof=1)-np.mean(se**2),0))
        print(f'  {q:7s} x0={x0:9.3f} mean={x.mean():9.3f} betw_sd={sd_b:8.3f} mean_se={np.sqrt(np.mean(se**2)):7.3f} within%={frac} chi2 p={stats.chi2.sf((z**2).sum(),len(z)):.1e}')
```

## NY production (B = 2000, ny_is_battery_hourly_prod_scarcity_iso), 2026-12-21
Same check as above (script: scratchpad zcheck_ny_prod.py, identical logic), bus 1486. Normal %: [38, 68, 87, 95, 100].
  mean    x0=63.502  mean=68.231±0.429  betw_sd=19.081  within%=[4, 9, 14, 19, 28]
  spike   x0=0.032   mean=0.036±0.000   betw_sd=0.021   within%=[8, 15, 21, 29, 42]
  rev     x0=151.003 mean=163.565±1.129 betw_sd=50.086  within%=[5, 11, 16, 21, 30]
  net42   x0=25.538  mean=31.834±0.594  betw_sd=26.304  within%=[6, 11, 17, 22, 33]
  spread  x0=24.769  mean=29.469±0.430  betw_sd=19.091  within%=[4, 10, 14, 19, 28]
  dpair   mean loss 0.010±0.005 $/MWh; pair differs from theta0 in 0.6% of draws (summary.md).
Reversal share (day-ahead K vs hold) at bus 1486: 0.026 at K=0.6 V0 ... 0.526 at K=V0 ... 0.398 at 1.1 V0, 0.117 at 1.5 V0 (V0 = 75.50 $/MWh); full curve in summary.md.
