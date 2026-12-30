# Battery analysis of hourly runs (zero solves)

$/MWh unless stated; V = hold revenue per MWh (rev2/2); bootstrap 1000 reps over draws, seed 20261230. Pair index: pairs of hours (16,17),(16,18),(16,19),(17,18),(17,19),(18,19) = 0..5. Risk split: s_w from the run's sw columns, else the CLI (old runs: plain theta0 blocks; see OLD_SW). Ratio se: joint bootstrap of draws (s_b) and s_w ~ Normal(s_w, se_sw), a stand-in for resampling the theta0 blocks (not stored); `_se_swfixed` rows hold s_w fixed. rho (lag 24) per run: --rho override none, else within-season hour 16-19 correlation from results/<case>_forecast_lag/lag_corr_season.parquet (within=True, lag 24, hours 16-19; ny 0.302 summer 0.399 winter, texas2k 0.302 summer 0.359 winter); f = (1+rho)/(1-rho). EVPI: raw columns and corrected by extrapolation to zero inner noise (extra noise lambda x se^2 for lambda in (0, 1, 2, 3), 10 noise replicates, line and quadratic fitted and evaluated at lambda = -1; hour means' noise correlation 0.0; bootstrap se covers the whole correction). Each run has its own rng default_rng([seed, crc32(run name)]).

# ny_is_battery_hourly_cap1000_scarcity_iso: rng seed [20261230, 3855219468]

rho (lag 24) used: 0.302, source: results/nyiso_forecast_lag/lag_corr_season.parquet, summer, within-season, hours 16-19

## ny_is_battery_hourly_cap1000_scarcity_iso, bus 1486, summer, price level cap 1000 ($/MWh)

2000 draws, 4032316 OPF solves (run summary).

- V0 73.76 +- 0.90; Vbar 79.09 +- 0.51; Vbar-V0 5.33 +- 1.03 = 7.2 +- 1.4 % of V0
- s_b 22.68 +- 0.49; median 74.96; 1% 43.04; 99% 149.23
- reversal share at K/V0 0.6: 0.0185 +- 0.0030; 0.8: 0.1920 +- 0.0088; 0.9: 0.3160 +- 0.0104; 1.0: 0.5235 +- 0.0112; 1.1: 0.3900 +- 0.0109; 1.2: 0.2860 +- 0.0101; 1.5: 0.0980 +- 0.0066
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.04 (0.01); 0.8: 1.29 (0.08); 0.9: 3.15 (0.14); 1.0: 6.10 (0.20); 1.1: 8.06 (0.35); 1.2: 5.56 (0.29); 1.5: 1.63 (0.16); K=Vbar 8.89 +- 0.18; pair EVPI 0.001 +- 0.001
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.04 (0.01); 0.8: 1.25 (0.08); 0.9: 3.10 (0.14); 1.0: 6.04 (0.20); 1.1: 7.99 (0.35); 1.2: 5.48 (0.30); 1.5: 1.57 (0.16); K=Vbar 8.83 +- 0.18; pair EVPI 0.002 +- 0.003 (line -0.050 +- 0.003)
- rev ($/MW-day): theta0 147.5, mean 158.2
- s_w 144.29 +- 1.80; n* = s_w^2/s_b^2 40.5 +- 2.0
- ratio f1: n=30: 0.574 +- 0.012 (s_w fixed 0.010); n=90: 0.310 +- 0.011 (s_w fixed 0.009); n=365: 0.100 +- 0.005 (s_w fixed 0.004)
- ratio lag24: n=30: 0.716 +- 0.010 (s_w fixed 0.009); n=90: 0.456 +- 0.012 (s_w fixed 0.011); n=365: 0.171 +- 0.007 (s_w fixed 0.006)

## ny_is_battery_hourly_cap1000_scarcity_iso, bus 1486, summer, price level VOLL 2000 ($/MWh)

2000 draws, 4032316 OPF solves (run summary).

- V0 75.50 +- 0.89; Vbar 81.78 +- 0.56; Vbar-V0 6.28 +- 1.05 = 8.3 +- 1.4 % of V0
- s_b 25.04 +- 0.60; median 76.80; 1% 43.13; 99% 160.13
- reversal share at K/V0 0.6: 0.0230 +- 0.0034; 0.8: 0.1960 +- 0.0089; 0.9: 0.3265 +- 0.0105; 1.0: 0.5255 +- 0.0112; 1.1: 0.3980 +- 0.0109; 1.2: 0.3000 +- 0.0102; 1.5: 0.1165 +- 0.0072
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.06 (0.01); 0.8: 1.43 (0.08); 0.9: 3.39 (0.14); 1.0: 6.43 (0.21); 1.1: 9.23 (0.39); 1.2: 6.60 (0.35); 1.5: 2.23 (0.21); K=Vbar 9.75 +- 0.21; pair EVPI 0.005 +- 0.003
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.06 (0.01); 0.8: 1.40 (0.08); 0.9: 3.33 (0.14); 1.0: 6.36 (0.21); 1.1: 9.14 (0.40); 1.2: 6.50 (0.35); 1.5: 2.18 (0.21); K=Vbar 9.66 +- 0.21; pair EVPI -0.014 +- 0.005 (line -0.070 +- 0.004)
- rev ($/MW-day): theta0 151.0, mean 163.6
- s_w 158.86 +- 1.92; n* = s_w^2/s_b^2 40.2 +- 2.2
- ratio f1: n=30: 0.573 +- 0.013 (s_w fixed 0.012); n=90: 0.309 +- 0.011 (s_w fixed 0.010); n=365: 0.099 +- 0.005 (s_w fixed 0.004)
- ratio lag24: n=30: 0.714 +- 0.011 (s_w fixed 0.010); n=90: 0.455 +- 0.013 (s_w fixed 0.012); n=365: 0.171 +- 0.008 (s_w fixed 0.007)

## ny_is_battery_hourly_cap1000_scarcity_iso, bus 1493, summer, price level cap 1000 ($/MWh)

2000 draws, 4032316 OPF solves (run summary).

- V0 72.85 +- 0.90; Vbar 78.17 +- 0.51; Vbar-V0 5.33 +- 1.03 = 7.3 +- 1.4 % of V0
- s_b 22.58 +- 0.49; median 74.03; 1% 42.24; 99% 147.63
- reversal share at K/V0 0.6: 0.0195 +- 0.0031; 0.8: 0.1955 +- 0.0089; 0.9: 0.3180 +- 0.0104; 1.0: 0.5240 +- 0.0112; 1.1: 0.3920 +- 0.0109; 1.2: 0.2875 +- 0.0101; 1.5: 0.1000 +- 0.0067
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.05 (0.01); 0.8: 1.31 (0.08); 0.9: 3.15 (0.13); 1.0: 6.06 (0.19); 1.1: 8.05 (0.33); 1.2: 5.58 (0.28); 1.5: 1.65 (0.16); K=Vbar 8.86 +- 0.18; pair EVPI 0.001 +- 0.001
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.04 (0.01); 0.8: 1.27 (0.08); 0.9: 3.09 (0.13); 1.0: 5.97 (0.19); 1.1: 7.98 (0.33); 1.2: 5.50 (0.29); 1.5: 1.59 (0.16); K=Vbar 8.78 +- 0.18; pair EVPI 0.007 +- 0.002 (line -0.045 +- 0.002)
- rev ($/MW-day): theta0 145.7, mean 156.3
- s_w 143.61 +- 1.80; n* = s_w^2/s_b^2 40.4 +- 2.0
- ratio f1: n=30: 0.574 +- 0.012 (s_w fixed 0.011); n=90: 0.310 +- 0.011 (s_w fixed 0.009); n=365: 0.100 +- 0.004 (s_w fixed 0.004)
- ratio lag24: n=30: 0.715 +- 0.010 (s_w fixed 0.009); n=90: 0.456 +- 0.012 (s_w fixed 0.011); n=365: 0.171 +- 0.007 (s_w fixed 0.006)

## ny_is_battery_hourly_cap1000_scarcity_iso, bus 1493, summer, price level VOLL 2000 ($/MWh)

2000 draws, 4032316 OPF solves (run summary).

- V0 74.50 +- 0.89; Vbar 80.76 +- 0.56; Vbar-V0 6.26 +- 1.05 = 8.4 +- 1.4 % of V0
- s_b 24.85 +- 0.57; median 75.84; 1% 42.40; 99% 158.48
- reversal share at K/V0 0.6: 0.0240 +- 0.0034; 0.8: 0.1990 +- 0.0089; 0.9: 0.3265 +- 0.0105; 1.0: 0.5245 +- 0.0112; 1.1: 0.3995 +- 0.0110; 1.2: 0.3005 +- 0.0103; 1.5: 0.1170 +- 0.0072
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.06 (0.01); 0.8: 1.44 (0.09); 0.9: 3.38 (0.15); 1.0: 6.37 (0.21); 1.1: 9.19 (0.38); 1.2: 6.58 (0.34); 1.5: 2.24 (0.20); K=Vbar 9.68 +- 0.20; pair EVPI 0.004 +- 0.002
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.06 (0.01); 0.8: 1.40 (0.09); 0.9: 3.30 (0.15); 1.0: 6.29 (0.21); 1.1: 9.11 (0.38); 1.2: 6.50 (0.34); 1.5: 2.16 (0.20); K=Vbar 9.59 +- 0.20; pair EVPI -0.027 +- 0.006 (line -0.070 +- 0.004)
- rev ($/MW-day): theta0 149.0, mean 161.5
- s_w 157.47 +- 1.90; n* = s_w^2/s_b^2 40.1 +- 2.0
- ratio f1: n=30: 0.572 +- 0.012 (s_w fixed 0.011); n=90: 0.308 +- 0.011 (s_w fixed 0.010); n=365: 0.099 +- 0.005 (s_w fixed 0.004)
- ratio lag24: n=30: 0.714 +- 0.010 (s_w fixed 0.009); n=90: 0.454 +- 0.013 (s_w fixed 0.011); n=365: 0.170 +- 0.007 (s_w fixed 0.006)

# ny_is_battery_hourly_cap1000_winter_scarcity_iso: rng seed [20261230, 4251508659]

rho (lag 24) used: 0.399, source: results/nyiso_forecast_lag/lag_corr_season.parquet, winter, within-season, hours 16-19

## ny_is_battery_hourly_cap1000_winter_scarcity_iso, bus 1486, winter, price level cap 1000 ($/MWh)

2000 draws, 4031716 OPF solves (run summary).

- V0 74.43 +- 0.96; Vbar 79.41 +- 0.40; Vbar-V0 4.98 +- 1.04 = 6.7 +- 1.4 % of V0
- s_b 17.62 +- 0.36; median 77.04; 1% 48.40; 99% 133.63
- reversal share at K/V0 0.6: 0.0015 +- 0.0009; 0.8: 0.1195 +- 0.0073; 0.9: 0.2610 +- 0.0098; 1.0: 0.5715 +- 0.0111; 1.1: 0.3960 +- 0.0109; 1.2: 0.2590 +- 0.0098; 1.5: 0.0475 +- 0.0048
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.63 (0.05); 0.9: 2.00 (0.10); 1.0: 4.54 (0.16); 1.1: 5.96 (0.26); 1.2: 3.55 (0.20); 1.5: 0.61 (0.09); K=Vbar 7.00 +- 0.13; pair EVPI 0.000 +- 0.000
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.59 (0.05); 0.9: 1.93 (0.10); 1.0: 4.46 (0.17); 1.1: 5.85 (0.26); 1.2: 3.45 (0.20); 1.5: 0.56 (0.09); K=Vbar 6.90 +- 0.14; pair EVPI 0.000 +- 0.000 (line 0.000 +- 0.000)
- rev ($/MW-day): theta0 148.9, mean 158.8
- s_w 132.13 +- 1.89; n* = s_w^2/s_b^2 56.2 +- 2.9
- ratio f1: n=30: 0.652 +- 0.012 (s_w fixed 0.009); n=90: 0.385 +- 0.012 (s_w fixed 0.010); n=365: 0.134 +- 0.006 (s_w fixed 0.005)
- ratio lag24: n=30: 0.814 +- 0.008 (s_w fixed 0.006); n=90: 0.593 +- 0.012 (s_w fixed 0.010); n=365: 0.264 +- 0.010 (s_w fixed 0.008)

## ny_is_battery_hourly_cap1000_winter_scarcity_iso, bus 1486, winter, price level VOLL 2000 ($/MWh)

2000 draws, 4031716 OPF solves (run summary).

- V0 74.66 +- 0.96; Vbar 79.76 +- 0.40; Vbar-V0 5.10 +- 1.04 = 6.8 +- 1.4 % of V0
- s_b 17.78 +- 0.37; median 77.39; 1% 48.50; 99% 134.06
- reversal share at K/V0 0.6: 0.0015 +- 0.0009; 0.8: 0.1205 +- 0.0073; 0.9: 0.2585 +- 0.0098; 1.0: 0.5690 +- 0.0111; 1.1: 0.3965 +- 0.0109; 1.2: 0.2620 +- 0.0098; 1.5: 0.0490 +- 0.0048
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.63 (0.05); 0.9: 2.00 (0.10); 1.0: 4.55 (0.16); 1.1: 6.06 (0.25); 1.2: 3.63 (0.20); 1.5: 0.63 (0.09); K=Vbar 7.06 +- 0.14; pair EVPI -0.000 +- 0.000
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.60 (0.05); 0.9: 1.93 (0.10); 1.0: 4.44 (0.16); 1.1: 5.98 (0.26); 1.2: 3.56 (0.20); 1.5: 0.58 (0.09); K=Vbar 6.97 +- 0.14; pair EVPI 0.000 +- 0.000 (line 0.000 +- 0.000)
- rev ($/MW-day): theta0 149.3, mean 159.5
- s_w 133.87 +- 1.85; n* = s_w^2/s_b^2 56.7 +- 2.8
- ratio f1: n=30: 0.654 +- 0.011 (s_w fixed 0.009); n=90: 0.387 +- 0.012 (s_w fixed 0.010); n=365: 0.134 +- 0.006 (s_w fixed 0.005)
- ratio lag24: n=30: 0.815 +- 0.007 (s_w fixed 0.006); n=90: 0.595 +- 0.012 (s_w fixed 0.010); n=365: 0.266 +- 0.010 (s_w fixed 0.008)

## ny_is_battery_hourly_cap1000_winter_scarcity_iso, bus 1493, winter, price level cap 1000 ($/MWh)

2000 draws, 4031716 OPF solves (run summary).

- V0 72.01 +- 0.96; Vbar 76.78 +- 0.38; Vbar-V0 4.77 +- 1.03 = 6.6 +- 1.4 % of V0
- s_b 16.78 +- 0.35; median 74.63; 1% 47.10; 99% 127.95
- reversal share at K/V0 0.6: 0.0010 +- 0.0007; 0.8: 0.1115 +- 0.0070; 0.9: 0.2590 +- 0.0098; 1.0: 0.5775 +- 0.0110; 1.1: 0.3955 +- 0.0109; 1.2: 0.2570 +- 0.0098; 1.5: 0.0450 +- 0.0046
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.57 (0.05); 0.9: 1.88 (0.09); 1.0: 4.33 (0.15); 1.1: 5.65 (0.24); 1.2: 3.33 (0.19); 1.5: 0.56 (0.08); K=Vbar 6.68 +- 0.13; pair EVPI 0.000 +- 0.000
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: -0.00 (0.00); 0.8: 0.54 (0.05); 0.9: 1.81 (0.10); 1.0: 4.23 (0.15); 1.1: 5.54 (0.24); 1.2: 3.22 (0.19); 1.5: 0.51 (0.08); K=Vbar 6.57 +- 0.13; pair EVPI 0.000 +- 0.000 (line 0.000 +- 0.000)
- rev ($/MW-day): theta0 144.0, mean 153.6
- s_w 125.72 +- 1.96; n* = s_w^2/s_b^2 56.1 +- 3.0
- ratio f1: n=30: 0.652 +- 0.012 (s_w fixed 0.010); n=90: 0.384 +- 0.013 (s_w fixed 0.010); n=365: 0.133 +- 0.006 (s_w fixed 0.005)
- ratio lag24: n=30: 0.813 +- 0.008 (s_w fixed 0.006); n=90: 0.592 +- 0.013 (s_w fixed 0.010); n=365: 0.264 +- 0.010 (s_w fixed 0.008)

## ny_is_battery_hourly_cap1000_winter_scarcity_iso, bus 1493, winter, price level VOLL 2000 ($/MWh)

2000 draws, 4031716 OPF solves (run summary).

- V0 72.20 +- 0.96; Vbar 77.10 +- 0.38; Vbar-V0 4.89 +- 1.03 = 6.8 +- 1.4 % of V0
- s_b 16.92 +- 0.36; median 74.90; 1% 47.20; 99% 128.22
- reversal share at K/V0 0.6: 0.0005 +- 0.0005; 0.8: 0.1120 +- 0.0071; 0.9: 0.2590 +- 0.0098; 1.0: 0.5790 +- 0.0110; 1.1: 0.3980 +- 0.0109; 1.2: 0.2600 +- 0.0098; 1.5: 0.0460 +- 0.0047
- pairs: fitted (17,18), averaged (17,18); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.57 (0.05); 0.9: 1.88 (0.09); 1.0: 4.33 (0.15); 1.1: 5.75 (0.24); 1.2: 3.41 (0.19); 1.5: 0.58 (0.08); K=Vbar 6.74 +- 0.13; pair EVPI -0.000 +- 0.000
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: -0.00 (0.00); 0.8: 0.54 (0.05); 0.9: 1.81 (0.10); 1.0: 4.23 (0.15); 1.1: 5.62 (0.24); 1.2: 3.28 (0.19); 1.5: 0.53 (0.08); K=Vbar 6.62 +- 0.13; pair EVPI 0.000 +- 0.000 (line 0.000 +- 0.000)
- rev ($/MW-day): theta0 144.4, mean 154.2
- s_w 127.29 +- 1.93; n* = s_w^2/s_b^2 56.6 +- 2.9
- ratio f1: n=30: 0.653 +- 0.012 (s_w fixed 0.010); n=90: 0.386 +- 0.012 (s_w fixed 0.010); n=365: 0.134 +- 0.006 (s_w fixed 0.005)
- ratio lag24: n=30: 0.815 +- 0.008 (s_w fixed 0.006); n=90: 0.594 +- 0.012 (s_w fixed 0.010); n=365: 0.265 +- 0.010 (s_w fixed 0.008)

# texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000: rng seed [20261230, 1658890609]

rho (lag 24) used: 0.302, source: results/ercot_forecast_lag/lag_corr_season.parquet, summer, within-season, hours 16-19

## texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000, bus 7293, summer, price level cap 1000 ($/MWh)

2000 draws, 2660956 OPF solves (run summary).

- V0 181.70 +- 1.13; Vbar 184.94 +- 0.23; Vbar-V0 3.24 +- 1.16 = 1.8 +- 0.6 % of V0
- s_b 9.72 +- 0.33; median 182.86; 1% 166.24; 99% 222.21
- reversal share at K/V0 0.6: 0.0000 +- 0.0000; 0.8: 0.0000 +- 0.0000; 0.9: 0.0050 +- 0.0016; 1.0: 0.5590 +- 0.0111; 1.1: 0.0755 +- 0.0059; 1.2: 0.0130 +- 0.0025; 1.5: 0.0000 +- 0.0000
- pairs: fitted (16,18), averaged (16,17); loss 0.9925 +- 0.0492 = 0.55 +- 0.03 % of V0; theta0 gap 0.346
- EVPI at K/V0 0.6: -0.00 (0.00); 0.8: -0.00 (0.00); 0.9: 0.01 (0.00); 1.0: 2.04 (0.08); 1.1: 0.79 (0.09); 1.2: 0.16 (0.04); 1.5: 0.00 (0.00); K=Vbar 3.73 +- 0.10; pair EVPI 0.656 +- 0.022
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: -0.00 (0.00); 0.8: 0.00 (0.00); 0.9: -0.01 (0.00); 1.0: 1.75 (0.08); 1.1: 0.72 (0.09); 1.2: 0.15 (0.04); 1.5: 0.00 (0.00); K=Vbar 3.48 +- 0.11; pair EVPI 0.253 +- 0.026 (line 0.375 +- 0.024)
- rev ($/MW-day): theta0 363.4, mean 369.9
- s_w 55.72 +- 0.97; n* = s_w^2/s_b^2 32.9 +- 2.5
- ratio f1: n=30: 0.523 +- 0.019 (s_w fixed 0.017); n=90: 0.267 +- 0.015 (s_w fixed 0.013); n=365: 0.083 +- 0.006 (s_w fixed 0.005)
- ratio lag24: n=30: 0.671 +- 0.017 (s_w fixed 0.015); n=90: 0.405 +- 0.018 (s_w fixed 0.016); n=365: 0.144 +- 0.009 (s_w fixed 0.008)

## texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000, bus 7293, summer, price level VOLL 5000 ($/MWh)

2000 draws, 2660956 OPF solves (run summary).

- V0 182.82 +- 1.14; Vbar 190.70 +- 0.44; Vbar-V0 7.88 +- 1.22 = 4.3 +- 0.7 % of V0
- s_b 19.30 +- 0.92; median 185.17; 1% 167.65; 99% 275.23
- reversal share at K/V0 0.6: 0.0000 +- 0.0000; 0.8: 0.0000 +- 0.0000; 0.9: 0.0040 +- 0.0014; 1.0: 0.5965 +- 0.0110; 1.1: 0.1745 +- 0.0085; 1.2: 0.0665 +- 0.0056; 1.5: 0.0105 +- 0.0023
- pairs: fitted (16,18), averaged (16,17); loss 1.4644 +- 0.0653 = 0.80 +- 0.04 % of V0; theta0 gap 0.232
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.00 (0.00); 0.9: 0.01 (0.00); 1.0: 2.06 (0.08); 1.1: 3.83 (0.31); 1.2: 1.83 (0.23); 1.5: 0.33 (0.09); K=Vbar 6.37 +- 0.23; pair EVPI 0.605 +- 0.020
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.00 (0.00); 0.9: -0.01 (0.01); 1.0: 1.84 (0.09); 1.1: 3.73 (0.31); 1.2: 1.75 (0.22); 1.5: 0.30 (0.09); K=Vbar 6.22 +- 0.23; pair EVPI 0.130 +- 0.027 (line 0.254 +- 0.023)
- rev ($/MW-day): theta0 365.6, mean 381.4
- s_w 85.37 +- 3.13; n* = s_w^2/s_b^2 19.6 +- 2.5
- ratio f1: n=30: 0.395 +- 0.030 (s_w fixed 0.023); n=90: 0.179 +- 0.018 (s_w fixed 0.014); n=365: 0.051 +- 0.006 (s_w fixed 0.005)
- ratio lag24: n=30: 0.549 +- 0.031 (s_w fixed 0.024); n=90: 0.288 +- 0.026 (s_w fixed 0.020); n=365: 0.091 +- 0.010 (s_w fixed 0.008)

## texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000, bus 7049, summer, price level cap 1000 ($/MWh)

2000 draws, 2660956 OPF solves (run summary).

- V0 37.21 +- 0.13; Vbar 40.96 +- 0.18; Vbar-V0 3.75 +- 0.22 = 10.1 +- 0.6 % of V0
- s_b 7.80 +- 0.33; median 38.57; 1% 34.00; 99% 72.48
- reversal share at K/V0 0.6: 0.0000 +- 0.0000; 0.8: 0.0000 +- 0.0000; 0.9: 0.0010 +- 0.0007; 1.0: 0.6125 +- 0.0109; 1.1: 0.3365 +- 0.0106; 1.2: 0.1940 +- 0.0088; 1.5: 0.0490 +- 0.0048
- pairs: fitted (16,19), averaged (16,17); loss 0.2879 +- 0.0267 = 0.77 +- 0.07 % of V0; theta0 gap 0.327
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.00 (0.00); 0.9: 0.00 (0.00); 1.0: 0.63 (0.02); 1.1: 2.61 (0.07); 1.2: 1.68 (0.12); 1.5: 0.54 (0.07); K=Vbar 2.63 +- 0.09; pair EVPI 0.383 +- 0.011
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.00 (0.00); 0.9: 0.00 (0.00); 1.0: 0.62 (0.02); 1.1: 2.58 (0.08); 1.2: 1.65 (0.12); 1.5: 0.52 (0.07); K=Vbar 2.60 +- 0.09; pair EVPI 0.091 +- 0.015 (line 0.205 +- 0.011)
- rev ($/MW-day): theta0 74.4, mean 81.9
- s_w 31.09 +- 1.26; n* = s_w^2/s_b^2 15.9 +- 1.9
- ratio f1: n=30: 0.346 +- 0.026 (s_w fixed 0.019); n=90: 0.150 +- 0.015 (s_w fixed 0.011); n=365: 0.042 +- 0.005 (s_w fixed 0.003)
- ratio lag24: n=30: 0.497 +- 0.029 (s_w fixed 0.021); n=90: 0.247 +- 0.022 (s_w fixed 0.016); n=365: 0.075 +- 0.008 (s_w fixed 0.006)

## texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000, bus 7049, summer, price level VOLL 5000 ($/MWh)

2000 draws, 2660956 OPF solves (run summary).

- V0 37.89 +- 0.16; Vbar 44.98 +- 0.35; Vbar-V0 7.10 +- 0.39 = 18.7 +- 1.0 % of V0
- s_b 15.52 +- 0.92; median 40.10; 1% 34.04; 99% 111.63
- reversal share at K/V0 0.6: 0.0000 +- 0.0000; 0.8: 0.0000 +- 0.0000; 0.9: 0.0125 +- 0.0025; 1.0: 0.6250 +- 0.0108; 1.1: 0.4205 +- 0.0110; 1.2: 0.2840 +- 0.0101; 1.5: 0.1165 +- 0.0072
- pairs: fitted (16,19), averaged (16,17); loss 0.9490 +- 0.0574 = 2.50 +- 0.15 % of V0; theta0 gap 0.103
- EVPI at K/V0 0.6: -0.00 (0.00); 0.8: -0.00 (0.00); 0.9: 0.00 (0.00); 1.0: 0.76 (0.03); 1.1: 2.57 (0.06); 1.2: 4.57 (0.27); 1.5: 2.48 (0.26); K=Vbar 4.71 +- 0.21; pair EVPI 0.450 +- 0.017
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: -0.00 (0.00); 0.8: -0.00 (0.00); 0.9: 0.00 (0.00); 1.0: 0.75 (0.03); 1.1: 2.53 (0.06); 1.2: 4.52 (0.28); 1.5: 2.41 (0.26); K=Vbar 4.66 +- 0.21; pair EVPI -0.034 +- 0.024 (line 0.140 +- 0.017)
- rev ($/MW-day): theta0 75.8, mean 90.0
- s_w 64.63 +- 3.94; n* = s_w^2/s_b^2 17.3 +- 3.1
- ratio f1: n=30: 0.366 +- 0.040 (s_w fixed 0.028); n=90: 0.162 +- 0.024 (s_w fixed 0.016); n=365: 0.045 +- 0.008 (s_w fixed 0.005)
- ratio lag24: n=30: 0.519 +- 0.043 (s_w fixed 0.030); n=90: 0.264 +- 0.034 (s_w fixed 0.023); n=365: 0.081 +- 0.013 (s_w fixed 0.009)

# texas2k_is_battery_hourly_cap1000_winter_scarcity_iso_fs12000: rng seed [20261230, 637880491]

rho (lag 24) used: 0.359, source: results/ercot_forecast_lag/lag_corr_season.parquet, winter, within-season, hours 16-19

## texas2k_is_battery_hourly_cap1000_winter_scarcity_iso_fs12000, bus 7293, winter, price level cap 1000 ($/MWh)

2000 draws, 2659748 OPF solves (run summary).

- V0 80.84 +- 1.67; Vbar 84.75 +- 0.39; Vbar-V0 3.92 +- 1.72 = 4.8 +- 2.1 % of V0
- s_b 16.74 +- 0.25; median 83.05; 1% 53.26; 99% 124.89
- reversal share at K/V0 0.6: 0.0025 +- 0.0011; 0.8: 0.1285 +- 0.0075; 0.9: 0.2945 +- 0.0102; 1.0: 0.5445 +- 0.0111; 1.1: 0.3950 +- 0.0109; 1.2: 0.2630 +- 0.0098; 1.5: 0.0175 +- 0.0029
- pairs: fitted (16,17), averaged (16,17); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.63 (0.05); 0.9: 2.30 (0.10); 1.0: 5.34 (0.17); 1.1: 5.48 (0.21); 1.2: 2.82 (0.14); 1.5: 0.10 (0.02); K=Vbar 7.28 +- 0.11; pair EVPI 0.003 +- 0.001
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.55 (0.05); 0.9: 2.15 (0.11); 1.0: 5.13 (0.18); 1.1: 5.23 (0.21); 1.2: 2.55 (0.15); 1.5: 0.04 (0.03); K=Vbar 7.06 +- 0.12; pair EVPI -0.055 +- 0.009 (line -0.215 +- 0.007)
- rev ($/MW-day): theta0 161.7, mean 169.5
- s_w 73.49 +- 1.34; n* = s_w^2/s_b^2 19.3 +- 0.9
- ratio f1: n=30: 0.391 +- 0.011 (s_w fixed 0.007); n=90: 0.176 +- 0.006 (s_w fixed 0.004); n=365: 0.050 +- 0.002 (s_w fixed 0.001)
- ratio lag24: n=30: 0.577 +- 0.011 (s_w fixed 0.007); n=90: 0.312 +- 0.010 (s_w fixed 0.006); n=365: 0.101 +- 0.004 (s_w fixed 0.003)

## texas2k_is_battery_hourly_cap1000_winter_scarcity_iso_fs12000, bus 7293, winter, price level VOLL 5000 ($/MWh)

2000 draws, 2659748 OPF solves (run summary).

- V0 83.01 +- 1.69; Vbar 89.61 +- 0.41; Vbar-V0 6.59 +- 1.74 = 7.9 +- 2.1 % of V0
- s_b 17.72 +- 0.31; median 88.37; 1% 54.79; 99% 137.55
- reversal share at K/V0 0.6: 0.0020 +- 0.0010; 0.8: 0.0950 +- 0.0066; 0.9: 0.2355 +- 0.0095; 1.0: 0.6070 +- 0.0109; 1.1: 0.4400 +- 0.0111; 1.2: 0.2935 +- 0.0102; 1.5: 0.0330 +- 0.0040
- pairs: fitted (16,17), averaged (16,17); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.48 (0.04); 0.9: 1.81 (0.09); 1.0: 4.42 (0.16); 1.1: 6.67 (0.25); 1.2: 3.64 (0.18); 1.5: 0.37 (0.06); K=Vbar 7.45 +- 0.12; pair EVPI 0.011 +- 0.004
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.42 (0.04); 0.9: 1.68 (0.10); 1.0: 4.23 (0.16); 1.1: 6.40 (0.25); 1.2: 3.36 (0.19); 1.5: 0.29 (0.06); K=Vbar 7.19 +- 0.13; pair EVPI -0.094 +- 0.012 (line -0.248 +- 0.008)
- rev ($/MW-day): theta0 166.0, mean 179.2
- s_w 117.78 +- 3.28; n* = s_w^2/s_b^2 44.2 +- 2.9
- ratio f1: n=30: 0.596 +- 0.016 (s_w fixed 0.009); n=90: 0.329 +- 0.014 (s_w fixed 0.008); n=365: 0.108 +- 0.006 (s_w fixed 0.003)
- ratio lag24: n=30: 0.758 +- 0.012 (s_w fixed 0.006); n=90: 0.510 +- 0.016 (s_w fixed 0.009); n=365: 0.204 +- 0.011 (s_w fixed 0.006)

## texas2k_is_battery_hourly_cap1000_winter_scarcity_iso_fs12000, bus 7049, winter, price level cap 1000 ($/MWh)

2000 draws, 2659748 OPF solves (run summary).

- V0 39.16 +- 0.10; Vbar 40.73 +- 0.07; Vbar-V0 1.57 +- 0.12 = 4.0 +- 0.3 % of V0
- s_b 2.92 +- 0.09; median 39.93; 1% 37.24; 99% 51.80
- reversal share at K/V0 0.6: 0.0000 +- 0.0000; 0.8: 0.0000 +- 0.0000; 0.9: 0.0000 +- 0.0000; 1.0: 0.6405 +- 0.0107; 1.1: 0.1635 +- 0.0083; 1.2: 0.0415 +- 0.0045; 1.5: 0.0010 +- 0.0007
- pairs: fitted (18,19), averaged (18,19); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: 0.00 (0.00); 0.8: 0.00 (0.00); 0.9: 0.00 (0.00); 1.0: 0.30 (0.01); 1.1: 0.50 (0.04); 1.2: 0.15 (0.02); 1.5: 0.00 (0.00); K=Vbar 1.08 +- 0.03; pair EVPI 0.021 +- 0.003
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.00 (0.00); 0.9: 0.00 (0.00); 1.0: 0.28 (0.01); 1.1: 0.48 (0.04); 1.2: 0.14 (0.02); 1.5: -0.00 (0.00); K=Vbar 1.06 +- 0.03; pair EVPI -0.035 +- 0.004 (line -0.042 +- 0.003)
- rev ($/MW-day): theta0 78.3, mean 81.5
- s_w 29.62 +- 1.13; n* = s_w^2/s_b^2 103.1 +- 10.3
- ratio f1: n=30: 0.775 +- 0.017 (s_w fixed 0.011); n=90: 0.534 +- 0.025 (s_w fixed 0.016); n=365: 0.220 +- 0.017 (s_w fixed 0.011)
- ratio lag24: n=30: 0.879 +- 0.011 (s_w fixed 0.007); n=90: 0.709 +- 0.020 (s_w fixed 0.013); n=365: 0.375 +- 0.023 (s_w fixed 0.015)

## texas2k_is_battery_hourly_cap1000_winter_scarcity_iso_fs12000, bus 7049, winter, price level VOLL 5000 ($/MWh)

2000 draws, 2659748 OPF solves (run summary).

- V0 40.41 +- 0.18; Vbar 43.81 +- 0.15; Vbar-V0 3.41 +- 0.24 = 8.4 +- 0.6 % of V0
- s_b 6.51 +- 0.25; median 41.66; 1% 37.30; 99% 72.35
- reversal share at K/V0 0.6: 0.0000 +- 0.0000; 0.8: 0.0000 +- 0.0000; 0.9: 0.0000 +- 0.0000; 1.0: 0.6235 +- 0.0108; 1.1: 0.3135 +- 0.0104; 1.2: 0.1590 +- 0.0082; 1.5: 0.0315 +- 0.0039
- pairs: fitted (18,19), averaged (18,19); loss 0.0000 +- 0.0000 = 0.00 +- 0.00 % of V0; theta0 gap 0.000
- EVPI at K/V0 0.6: -0.00 (0.00); 0.8: -0.00 (0.00); 0.9: -0.00 (0.00); 1.0: 0.54 (0.02); 1.1: 2.13 (0.12); 1.2: 1.22 (0.10); 1.5: 0.27 (0.05); K=Vbar 2.34 +- 0.08; pair EVPI 0.180 +- 0.014
- EVPI corrected (quadratic; line in stats.parquet) at K/V0 0.6: 0.00 (0.00); 0.8: 0.00 (0.00); 0.9: 0.00 (0.00); 1.0: 0.51 (0.02); 1.1: 2.08 (0.12); 1.2: 1.19 (0.10); 1.5: 0.24 (0.05); K=Vbar 2.28 +- 0.08; pair EVPI -0.102 +- 0.019 (line -0.026 +- 0.013)
- rev ($/MW-day): theta0 80.8, mean 87.6
- s_w 77.66 +- 3.37; n* = s_w^2/s_b^2 142.5 +- 16.6
- ratio f1: n=30: 0.826 +- 0.017 (s_w fixed 0.011); n=90: 0.613 +- 0.028 (s_w fixed 0.018); n=365: 0.281 +- 0.023 (s_w fixed 0.016)
- ratio lag24: n=30: 0.910 +- 0.010 (s_w fixed 0.006); n=90: 0.771 +- 0.021 (s_w fixed 0.014); n=365: 0.453 +- 0.029 (s_w fixed 0.019)
