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

# Production runs (B=2000), 2026-12-23

Sources: draws.parquet and reversal_curve_<j>.parquet of ny_is_battery_hourly_prod_scarcity_iso and texas2k_is_battery_hourly_prod_scarcity_iso_fs6000. V = V_j (rev2/2, $/MWh); keep-cost = mean dpair_j/2 $/MWh (dpair = expected price sum of the draw's best pair minus that of the fitted pair, for a 2-hour block, so /2 per MWh; it is the max over 6 noisy pair estimates, so biased upward); betw_sd = sqrt(var over draws - mean se^2); rev, net42 in $/MW-day; within% = share within 0.5/1/1.5/2/3 combined se (normal: 38/68/87/95/100).

```
NY 1486 B=2000 (draws.parquet; reversal tables from reversal_curve_0.parquet)
  V0=75.50 Vbar=81.78 se=0.56 (between-draw sd 25.24)
  K/V0=0.6 K=45.30 hold   share=0.0230 +- 0.0034
  K/V0=0.8 K=60.40 hold   share=0.1960 +- 0.0089
  K/V0=0.9 K=67.95 hold   share=0.3265 +- 0.0105
  K/V0=1.0 K=75.50 either share=0.5255 +- 0.0112
  K/V0=1.1 K=83.05 commit share=0.3980 +- 0.0109
  K/V0=1.2 K=90.60 commit share=0.3000 +- 0.0102
  K/V0=1.5 K=113.25 commit share=0.1165 +- 0.0072
  theta0 hour mean prices 16-19: [57.64 88.7  67.21 40.45]  pair sums (pairs [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] ): [146.3 124.9  98.1 155.9 129.2 107.7]  fitted pair (1, 2)
  gap best-vs-second pair sum at theta0 = 9.57 $ (4.79 $/MWh); V0=75.50
  draw pair choice counts: [  12    0    0 1988    0    0]
  pair differs in 0.6% ; keep-cost = mean dpair/2 = 0.0051 +- 0.0027 $/MWh (all draws), among differing 0.8525; ratio to V0 0.0001; median se_dpair/2 0.0000; draws dpair>2se 0 (0.0%), differing&>2se 0
  mean dpair/se among differing = 0.34; V between-draw sd/2... 
  revenue rev: fitted 151.0, mean 163.6, betw_sd(noise removed) 50.1
  duration net42: fitted 25.5, mean 31.8, betw_sd(noise removed) 26.3
  spike: fitted 0.0322, mean 0.0356, sd 0.0215 (raw), betw_sd 0.0212
  within% mean    x0=   63.502 mean=   68.231 betw_sd= 19.081 [4, 9, 14, 19, 28]
  within% spike   x0=    0.032 mean=    0.036 betw_sd=  0.021 [8, 15, 21, 29, 42]
  within% rev     x0=  151.003 mean=  163.565 betw_sd= 50.086 [5, 11, 16, 21, 30]
  within% net42   x0=   25.538 mean=   31.834 betw_sd= 26.304 [6, 11, 17, 22, 33]
  within% spread  x0=   24.769 mean=   29.469 betw_sd= 19.091 [4, 10, 14, 19, 28]
  within% dpair   x0=    0.000 mean=    0.010 betw_sd=  0.000 [0, 1, 1, 1, 1]
TX 7049 B=2000 (draws.parquet; reversal tables from reversal_curve_1.parquet)
  V0=37.89 Vbar=44.98 se=0.35 (between-draw sd 15.77)
  K/V0=0.6 K=22.73 hold   share=0.0000 +- 0.0000
  K/V0=0.8 K=30.31 hold   share=0.0000 +- 0.0000
  K/V0=0.9 K=34.10 hold   share=0.0125 +- 0.0025
  K/V0=1.0 K=37.89 either share=0.6250 +- 0.0108
  K/V0=1.1 K=41.67 commit share=0.4205 +- 0.0110
  K/V0=1.2 K=45.46 commit share=0.2840 +- 0.0101
  K/V0=1.5 K=56.83 commit share=0.1165 +- 0.0072
  theta0 hour mean prices 16-19: [37.1  37.01 36.93 37.21]  pair sums (pairs [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] ): [74.1 74.  74.3 73.9 74.2 74.1]  fitted pair (0, 3)
  gap best-vs-second pair sum at theta0 = 0.09 $ (0.05 $/MWh); V0=37.89
  draw pair choice counts: [703 119 237 238 281 422]
  pair differs in 88.1% ; keep-cost = mean dpair/2 = 1.3985 +- 0.0584 $/MWh (all draws), among differing 1.5865; ratio to V0 0.0369; median se_dpair/2 0.4450; draws dpair>2se 456 (22.8%), differing&>2se 456
  mean dpair/se among differing = 1.52; V between-draw sd/2... 
  revenue rev: fitted 75.8, mean 90.0, betw_sd(noise removed) 31.0
  duration net42: fitted 5.5, mean 14.6, betw_sd(noise removed) 22.6
  spike: fitted 0.0206, mean 0.0352, sd 0.0326 (raw), betw_sd 0.0320
  within% mean    x0=   37.061 mean=   43.320 betw_sd= 13.948 [4, 7, 11, 15, 24]
  within% spike   x0=    0.021 mean=    0.035 betw_sd=  0.032 [6, 12, 17, 23, 37]
  within% rev     x0=   75.772 mean=   89.966 betw_sd= 31.031 [4, 8, 12, 16, 28]
  within% net42   x0=    5.515 mean=   14.598 betw_sd= 22.588 [8, 17, 23, 31, 47]
  within% spread  x0=    3.582 mean=    8.962 betw_sd= 12.831 [7, 14, 20, 26, 38]
  within% dpair   x0=    0.000 mean=    2.797 betw_sd=  4.128 [12, 30, 50, 65, 82]
TX 7293 B=2000 (draws.parquet; reversal tables from reversal_curve_0.parquet)
  V0=182.82 Vbar=190.70 se=0.44 (between-draw sd 19.82)
  K/V0=0.6 K=109.69 hold   share=0.0000 +- 0.0000
  K/V0=0.8 K=146.26 hold   share=0.0000 +- 0.0000
  K/V0=0.9 K=164.54 hold   share=0.0040 +- 0.0014
  K/V0=1.0 K=182.82 either share=0.5965 +- 0.0110
  K/V0=1.1 K=201.10 commit share=0.1745 +- 0.0085
  K/V0=1.2 K=219.38 commit share=0.0665 +- 0.0056
  K/V0=1.5 K=274.23 commit share=0.0105 +- 0.0023
  theta0 hour mean prices 16-19: [198.52 198.22 198.69 153.39]  pair sums (pairs [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] ): [396.7 397.2 351.9 396.9 351.6 352.1]  fitted pair (0, 2)
  gap best-vs-second pair sum at theta0 = 0.30 $ (0.15 $/MWh); V0=182.82
  draw pair choice counts: [1096  197    0  707    0    0]
  pair differs in 90.1% ; keep-cost = mean dpair/2 = 2.0691 +- 0.0569 $/MWh (all draws), among differing 2.2952; ratio to V0 0.0113; median se_dpair/2 1.0253; draws dpair>2se 576 (28.8%), differing&>2se 576
  mean dpair/se among differing = 1.60; V between-draw sd/2... 
  revenue rev: fitted 365.6, mean 381.4, betw_sd(noise removed) 38.6
  duration net42: fitted 234.0, mean 238.9, betw_sd(noise removed) 26.8
  spike: fitted 0.0193, mean 0.0317, sd 0.0291 (raw), betw_sd 0.0285
  within% mean    x0=  187.204 mean=  193.616 betw_sd= 15.498 [14, 28, 40, 52, 68]
  within% spike   x0=    0.019 mean=    0.032 betw_sd=  0.029 [6, 12, 19, 26, 38]
  within% rev     x0=  365.638 mean=  381.395 betw_sd= 38.606 [14, 29, 44, 55, 70]
  within% net42   x0=  234.015 mean=  238.876 betw_sd= 26.751 [18, 35, 49, 63, 81]
  within% spread  x0=  112.623 mean=  116.519 betw_sd= 15.736 [16, 33, 47, 59, 77]
  within% dpair   x0=    0.000 mean=    4.138 betw_sd=  4.032 [12, 29, 47, 61, 81]
```

```python
import numpy as np, pandas as pd
from scipy import stats
R='results/joint_hours/'
cases=[('NY 1486',R+'ny_is_battery_hourly_prod_scarcity_iso/',0),
       ('TX 7049',R+'texas2k_is_battery_hourly_prod_scarcity_iso_fs6000/',1),
       ('TX 7293',R+'texas2k_is_battery_hourly_prod_scarcity_iso_fs6000/',0)]
ks=[0.5,1,1.5,2,3]
PAIRS=[(a,b) for a in range(4) for b in range(a+1,4)]
def bsd(x,se): return np.sqrt(max(x.var(ddof=1)-np.mean(se**2),0))
for name,p,j in cases:
    d=pd.read_parquet(p+'draws.parquet'); t0=d[d.theta==0].iloc[0]; dr=d[d.theta!=0]; n=len(dr)
    V=dr[f'V_{j}'].values; V0=t0[f'V_{j}']
    print(f'{name} B={n} (draws.parquet; reversal tables from reversal_curve_{j}.parquet)')
    print(f'  V0={V0:.2f} Vbar={V.mean():.2f} se={V.std(ddof=1)/np.sqrt(n):.2f} (between-draw sd {V.std(ddof=1):.2f})')
    rc=pd.read_parquet(p+f'reversal_curve_{j}.parquet')
    for k in [0.6,0.8,0.9,1.0,1.1,1.2,1.5]:
        r=rc.iloc[(rc.K_over_V0-k).abs().argmin()]
        ch='either' if k==1.0 else ('hold' if V0>r.K else 'commit')
        print(f'  K/V0={k:.1f} K={r.K:.2f} {ch:6s} share={r.share:.4f} +- {r.se:.4f}')
    pm=np.array([t0[f'pm{h}_{j}'] for h in range(16,20)]); ps=np.array([pm[a]+pm[b] for a,b in PAIRS])
    o=np.argsort(-ps); q=int(t0[f'pair_{j}'])
    print('  theta0 hour mean prices 16-19:',np.round(pm,2),' pair sums (pairs',PAIRS,'):',np.round(ps,1),' fitted pair',PAIRS[q] if q<6 else q)
    print(f'  gap best-vs-second pair sum at theta0 = {ps[o[0]]-ps[o[1]]:.2f} $ ({(ps[o[0]]-ps[o[1]])/2:.2f} $/MWh); V0={V0:.2f}')
    print('  draw pair choice counts:',np.bincount(dr[f'pair_{j}'].astype(int),minlength=6))
    dp=dr[f'dpair_{j}'].values; se=dr[f'se_dpair_{j}'].values; diff=dr[f'pair_{j}'].values!=t0[f'pair_{j}']
    print(f'  pair differs in {100*diff.mean():.1f}% ; keep-cost = mean dpair/2 = {dp.mean()/2:.4f} +- {dp.std(ddof=1)/np.sqrt(n)/2:.4f} $/MWh (all draws), '
          f'among differing {dp[diff].mean()/2:.4f}; ratio to V0 {dp.mean()/2/V0:.4f}; median se_dpair/2 {np.median(se)/2:.4f}; draws dpair>2se {int((dp>2*se).sum())} ({100*np.mean(dp>2*se):.1f}%), differing&>2se {int((diff&(dp>2*se)).sum())}')
    print(f'  mean dpair/se among differing = {np.mean(dp[diff]/se[diff]):.2f}; V between-draw sd/2... ')
    x=dr[f'rev_{j}']; print(f'  revenue rev: fitted {t0[f"rev_{j}"]:.1f}, mean {x.mean():.1f}, betw_sd(noise removed) {bsd(x.values,dr[f"se_rev_{j}"].values):.1f}')
    x=dr[f'net42_{j}']; print(f'  duration net42: fitted {t0[f"net42_{j}"]:.1f}, mean {x.mean():.1f}, betw_sd(noise removed) {bsd(x.values,dr[f"se_net42_{j}"].values):.1f}')
    x=dr[f'spike_{j}']; print(f'  spike: fitted {t0[f"spike_{j}"]:.4f}, mean {x.mean():.4f}, sd {x.std(ddof=1):.4f} (raw), betw_sd {bsd(x.values,dr[f"se_spike_{j}"].values):.4f}')
    for qn in ['mean','spike','rev','net42','spread','dpair']:
        c=f'{qn}_{j}'; x=dr[c].values; se=dr['se_'+c].values; z=(x-t0[c])/np.sqrt(se**2+t0['se_'+c]**2)
        print(f'  within% {qn:7s} x0={t0[c]:9.3f} mean={x.mean():9.3f} betw_sd={bsd(x,se):7.3f} {[round(100*np.mean(abs(z)<=k)) for k in ks]}')
```

## Pair chosen at the fitted distribution against pair chosen by averaging over draws (2026-12-23)

Loss of the fitted pair = mean over the 2000 draws (row 0 = theta0 excluded) of (pair sum of the averaged pair minus pair sum of the fitted pair)/2, $/MWh; standard error over draws. Averaged pair = pair with the highest mean price over the draws. NY 1486b is the second NY bus (j=1).

```python
import numpy as np, pandas as pd
R='results/joint_hours/'
cases=[('NY 1486',R+'ny_is_battery_hourly_prod_scarcity_iso/',0),
       ('NY 1486b(j=1)',R+'ny_is_battery_hourly_prod_scarcity_iso/',1),
       ('TX 7049',R+'texas2k_is_battery_hourly_prod_scarcity_iso_fs6000/',1),
       ('TX 7293',R+'texas2k_is_battery_hourly_prod_scarcity_iso_fs6000/',0)]
PAIRS=[(a,b) for a in range(4) for b in range(a+1,4)]
for name,p,j in cases:
    d=pd.read_parquet(p+'draws.parquet'); t0=d[d.theta==0].iloc[0]; dr=d[d.theta!=0]; n=len(dr)
    V0=t0[f'V_{j}']
    pm=dr[[f'pm{h}_{j}' for h in range(16,20)]].values
    ps=np.stack([pm[:,a]+pm[:,b] for a,b in PAIRS],1)
    avg=ps.mean(0); ia=int(avg.argmax())
    pm0=np.array([t0[f'pm{h}_{j}'] for h in range(16,20)]); ps0=np.array([pm0[a]+pm0[b] for a,b in PAIRS]); i0=int(ps0.argmax())
    diff=(ps[:,ia]-ps[:,i0])/2
    se=diff.std(ddof=1)/np.sqrt(n)
    h=lambda i:tuple(16+x for x in PAIRS[i])
    print(f'{name}: n={n} V0={V0:.2f} fitted pair {h(i0)} (theta0 sums/2 {np.round(np.sort(ps0/2)[::-1][:2],2)}), averaging pair {h(ia)}; mean sums/2 {np.round(avg/2,2)}')
    print(f'  loss of fitted pair vs averaging pair = {diff.mean():.4f} +- {se:.4f} $/MWh = {100*diff.mean()/V0:.2f}% of V0; fitted-vs-avg theta0 gap {abs(ps0[ia]-ps0[i0])/2:.3f}')
```

```
NY 1486: n=2000 V0=75.50 fitted pair (17, 18) (theta0 sums/2 [77.96 73.17]), averaging pair (17, 18); mean sums/2 [79.02 67.22 52.62 83.85 69.24 57.44]
  loss of fitted pair vs averaging pair = 0.0000 +- 0.0000 $/MWh = 0.00% of V0; fitted-vs-avg theta0 gap 0.000
NY 1486b(j=1): n=2000 V0=74.50 fitted pair (17, 18) (theta0 sums/2 [77.07 72.14]), averaging pair (17, 18); mean sums/2 [77.96 66.28 51.72 82.93 68.37 56.69]
  loss of fitted pair vs averaging pair = 0.0000 +- 0.0000 $/MWh = 0.00% of V0; fitted-vs-avg theta0 gap 0.000
TX 7049: n=2000 V0=37.89 fitted pair (16, 19) (theta0 sums/2 [37.16 37.11]), averaging pair (16, 17); mean sums/2 [44.07 43.51 43.12 43.52 43.12 42.57]
  loss of fitted pair vs averaging pair = 0.9490 +- 0.0574 $/MWh = 2.50% of V0; fitted-vs-avg theta0 gap 0.103
TX 7293: n=2000 V0=182.82 fitted pair (16, 18) (theta0 sums/2 [198.6  198.45]), averaging pair (16, 17); mean sums/2 [206.32 204.86 182.67 204.56 182.37 180.91]
  loss of fitted pair vs averaging pair = 1.4644 +- 0.0653 $/MWh = 0.80% of V0; fitted-vs-avg theta0 gap 0.232
```

## Loss bound Vbar - V0 for hold-or-commit (B=2000, 2026-12-23)

Script: /tmp/claude-1000/s/649575354611/scratchpad/vgap.py (draws.parquet, row theta=0 is V0 with se = se_rev2/2; Vbar = mean of V over 2000 draws, se = sd/sqrt(n); V0 and Vbar independent, se of the difference = sqrt(se0^2 + se_bar^2)).
Interpretation: with a0 best at theta0 and a* best on average, loss of the fitted choice Fbar(a*) - Fbar(a0) <= Delta(a*) - Delta(a0), Delta(a) = Fbar(a) - f(a, theta0). In hold-or-commit K does not depend on theta, so the loss is at most Vbar - V0.

```
NY 1486: V0=75.50+-0.89 Vbar=81.78+-0.56 gap=6.28+-1.05 = 8.3+-1.4% of V0
TX 7049: V0=37.89+-0.16 Vbar=44.98+-0.35 gap=7.10+-0.39 = 18.7+-1.0% of V0
TX 7293: V0=182.82+-1.14 Vbar=190.70+-0.44 gap=7.88+-1.22 = 4.3+-0.7% of V0
```

# EVPI about theta (B=2000, bootstrap se, 1000 reps, seed 20261223)

Script: /tmp/claude-1000/s/649575354611/scratchpad/evpi.py. $/MWh. Hold-or-commit EVPI(K) = mean max(V,K) - max(Vbar,K). Hour pair EVPI = mean per-draw best pair value - value of the pair best on average (pair value = two-hour price sum / 2).

| bus | K/V0=0.8 | 0.9 | 1.0 | 1.1 | 1.2 | 1.5 | K=Vbar | pair EVPI | inner se V / pair |
|---|---|---|---|---|---|---|---|---|---|
| NY 1486 | 1.44(.08) | 3.39(.14) | 6.43(.20) | 9.23(.38) | 6.60(.33) | 2.23(.20) | 9.75(.20) | 0.005(.003) | 2.92 / 1.96 |
| NY 1493 | 1.44(.08) | 3.38(.14) | 6.37(.20) | 9.20(.38) | 6.58(.34) | 2.24(.20) | 9.68(.20) | 0.004(.002) | 2.92 / 1.96 |
| TX 7293 | 0.00(.00) | 0.01(.00) | 2.06(.08) | 3.83(.31) | 1.83(.23) | 0.33(.09) | 6.37(.23) | 0.605(.021) | 3.96 / 2.58 |
| TX 7049 | 0.00(.00) | 0.00(.00) | 0.76(.03) | 2.57(.06) | 4.57(.28) | 2.48(.26) | 4.71(.21) | 0.450(.018) | 1.61 / 1.18 |

Inner-noise bias (adding one more noise draw of the recorded se): hold-or-commit at K=Vbar 0.01 to 0.11; pair EVPI 0.19 to 0.80 (TX pair EVPI is mostly noise-sized).

## Risk-averse commit share: real-time share, uncertain / fitted (2026-12-24)

Zero-cost, from draws.parquet (B = 2000; script scratchpad share_ratio.py). At equal mean the ratio of real-time shares (E V - K)/(lambda Var) is Var_fitted / Var_uncertain = (f s_w^2/n) / (f s_w^2/n + s_b^2), free of lambda and K; f = 1 without day correlation. V = rev2/2 ($/MWh per day). s_b = sqrt(var over draws - mean se^2). Bootstrap se over draws (1000 replicates, seed 20261224); s_w is held fixed (its own sampling error is not in the se).
s_w = sd of one day's V at theta0 from plain blocks. NY: the 3600 plain theta0 blocks (hourly operating points) that give the paper's 156.27 (reproduced: 156.269 at 1486, 151.598 at 1493). TX: 3600 plain theta0 blocks at the hourly operating points (experiments/joint_hours.py --check --midday --scarcity iso --fast-start-mw 6000 --seed 20262150 --n 3600, tag plain_theta0_hourly_fs6000; results/joint_hours/check_texas2k_plain_theta0_hourly_fs6000.npz). This replaces the earlier snapshot-state value (82.72 at 7293, 76.18 at 7049, from check_texas2k_val2.npz). Plain mean V 183.89 +- 2.16 / 39.97 +- 2.01 against production V0 182.82 / 37.89. The bootstrap se of s_w is large (heavy tail from scarcity spikes): 129.65 +- 36.1 (7293), 120.79 +- 42.4 (7049). Per-draw s_w(theta) is not stored; s_w(theta0) is used for both terms.
rho = lag-24 autocorrelation of the standardised error (results/nyiso_forecast_lag/summary.md 0.455; results/ercot_forecast_lag/summary.md 0.485), f = (1+rho)/(1-rho) = 2.67 (NY), 2.88 (TX), applied to the within-theta term of both variances (treats revenue correlation as equal to error correlation, an upper-end assumption). The lag-24 correlation is 0.45-0.49, not low.

Standard errors below bootstrap the plain theta0 blocks (s_w) and the draws (s_b) independently and together (2000 replicates, seed 20261225, script scratchpad share_joint.py); this supersedes the earlier se that held s_w fixed. s_w bootstrap se: NY 7.7 / 8.1, TX 35.6 / 42.5.

f = 1:

| bus | n=30 | 90 | 365 |
|---|---|---|---|
| NY 1486 | 0.565 +- 0.027 | 0.302 +- 0.023 | 0.096 +- 0.010 |
| NY 1493 | 0.554 +- 0.029 | 0.292 +- 0.024 | 0.093 +- 0.010 |
| TX 7293 | 0.601 +- 0.148 | 0.334 +- 0.120 | 0.110 +- 0.052 |
| TX 7049 | 0.669 +- 0.208 | 0.402 +- 0.166 | 0.142 +- 0.077 |

With the lag-24 inflation (f = 2.67 NY, 2.88 TX):

| bus | n=30 | 90 | 365 |
|---|---|---|---|
| NY 1486 | 0.776 +- 0.019 | 0.536 +- 0.027 | 0.222 +- 0.019 |
| NY 1493 | 0.768 +- 0.021 | 0.525 +- 0.029 | 0.214 +- 0.020 |
| TX 7293 | 0.813 +- 0.121 | 0.591 +- 0.148 | 0.263 +- 0.103 |
| TX 7049 | 0.853 +- 0.196 | 0.660 +- 0.208 | 0.324 +- 0.144 |

s_w, s_b ($/MWh per day, V = rev2/2) behind the tables:

| bus | s_w +- se | s_b +- se | n* = s_w^2/s_b^2 |
|---|---|---|---|
| NY 1486 | 156.27 +- 7.7 | 25.04 +- 0.57 | 38.9 |
| NY 1493 | 151.60 +- 8.1 | 24.85 +- 0.58 | 37.2 |
| TX 7293 | 129.65 +- 35.6 | 19.30 +- 0.94 | 45.1 |
| TX 7049 | 120.79 +- 42.5 | 15.52 +- 0.90 | 60.6 |
