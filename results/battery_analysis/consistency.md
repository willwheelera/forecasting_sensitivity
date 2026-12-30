# Consistency of cap-1000 reruns (_voll columns) with the old VOLL-only runs (same seeds)

## ny_is_battery_hourly_cap1000_scarcity_iso vs ny_is_battery_hourly_prod_scarcity_iso

rows 2001 / 2001; theta identical: True

- bus 1486: max |new_voll - old| rev2_0 3.94e-10; se_rev2_0 2.57e-11; V_0 1.97e-10; draws with rev2 diff > 1e-6: 0
  - V0: new 75.5014 (se 0.8898), old 75.5014 (se 0.8898), diff 8.67e-13
  - Vbar: new 81.7827 (se 0.5643), old 81.7827 (se 0.5643), diff 8.53e-13
  - s_b: new 25.0431 (se 0.5454), old 25.0431 (se 0.5454), diff -8.17e-14
  - evpi_K_Vbar: new 9.7501 (se 0.2149), old 9.7501 (se 0.2149), diff 7.11e-14
  - pair_loss: new 0.0000 (se 0.0000), old 0.0000 (se 0.0000), diff 0.00e+00
  - s_w new (sw columns, VOLL) 158.86 +- 1.92; old plain theta0 blocks 156.27 +- 7.70
- bus 1493: max |new_voll - old| rev2_1 3.94e-10; se_rev2_1 2.21e-11; V_1 1.97e-10; draws with rev2 diff > 1e-6: 0
  - V0: new 74.4959 (se 0.8887), old 74.4959 (se 0.8887), diff 4.12e-13
  - Vbar: new 80.7552 (se 0.5601), old 80.7552 (se 0.5601), diff 5.68e-13
  - s_b: new 24.8536 (se 0.5408), old 24.8536 (se 0.5408), diff -4.62e-14
  - evpi_K_Vbar: new 9.6800 (se 0.2129), old 9.6800 (se 0.2129), diff 1.28e-13
  - pair_loss: new 0.0000 (se 0.0000), old 0.0000 (se 0.0000), diff 0.00e+00
  - s_w new (sw columns, VOLL) 157.47 +- 1.90; old plain theta0 blocks 151.60 +- 8.10

## ny_is_battery_hourly_cap1000_winter_scarcity_iso vs ny_is_battery_hourly_prod_winter_scarcity_iso

rows 2001 / 2001; theta identical: True

- bus 1486: max |new_voll - old| rev2_0 3.15e-10; se_rev2_0 4.23e-11; V_0 1.57e-10; draws with rev2 diff > 1e-6: 0
  - V0: new 74.6557 (se 0.9582), old 74.6557 (se 0.9582), diff 1.07e-12
  - Vbar: new 79.7572 (se 0.4038), old 79.7572 (se 0.4038), diff 1.11e-12
  - s_b: new 17.7763 (se 0.3524), old 17.7763 (se 0.3524), diff -1.24e-13
  - evpi_K_Vbar: new 7.0618 (se 0.1389), old 7.0618 (se 0.1389), diff 4.26e-14
  - pair_loss: new 0.0000 (se 0.0000), old 0.0000 (se 0.0000), diff 0.00e+00
  - s_w new (sw columns, VOLL) 133.87 +- 1.85; old: n/a (winter, no plain blocks)
- bus 1493: max |new_voll - old| rev2_1 3.13e-10; se_rev2_1 4.34e-11; V_1 1.57e-10; draws with rev2 diff > 1e-6: 0
  - V0: new 72.2041 (se 0.9572), old 72.2041 (se 0.9572), diff 6.96e-13
  - Vbar: new 77.0988 (se 0.3850), old 77.0988 (se 0.3850), diff 6.96e-13
  - s_b: new 16.9232 (se 0.3352), old 16.9232 (se 0.3352), diff -6.75e-14
  - evpi_K_Vbar: new 6.7356 (se 0.1322), old 6.7356 (se 0.1322), diff 2.84e-14
  - pair_loss: new 0.0000 (se 0.0000), old 0.0000 (se 0.0000), diff 0.00e+00
  - s_w new (sw columns, VOLL) 127.29 +- 1.93; old: n/a (winter, no plain blocks)

## texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000 vs texas2k_is_battery_hourly_prod_scarcity_iso_fs6000

rows 2001 / 2001; theta identical: True

- bus 7293: max |new_voll - old| rev2_0 5.61e-10; se_rev2_0 2.06e-11; V_0 2.8e-10; draws with rev2 diff > 1e-6: 0
  - V0: new 182.8188 (se 1.1415), old 182.8188 (se 1.1415), diff 6.25e-13
  - Vbar: new 190.6973 (se 0.4432), old 190.6973 (se 0.4432), diff 9.09e-13
  - s_b: new 19.3030 (se 0.9394), old 19.3030 (se 0.9394), diff 7.60e-13
  - evpi_K_Vbar: new 6.3729 (se 0.2239), old 6.3729 (se 0.2239), diff 2.84e-13
  - pair_loss: new 1.4644 (se 0.0653), old 1.4644 (se 0.0653), diff -2.30e-11
  - s_w new (sw columns, VOLL) 85.37 +- 3.13; old plain theta0 blocks 129.65 +- 35.60
- bus 7049: max |new_voll - old| rev2_1 1.22e-06; se_rev2_1 7.12e-08; V_1 6.11e-07; draws with rev2 diff > 1e-6: 1
  - V0: new 37.8860 (se 0.1642), old 37.8860 (se 0.1642), diff 3.27e-13
  - Vbar: new 44.9829 (se 0.3526), old 44.9829 (se 0.3526), diff -3.04e-10
  - s_b: new 15.5157 (se 0.8966), old 15.5157 (se 0.8966), diff -9.02e-10
  - evpi_K_Vbar: new 4.7137 (se 0.2012), old 4.7137 (se 0.2012), diff -2.14e-10
  - pair_loss: new 0.9490 (se 0.0574), old 0.9490 (se 0.0574), diff -7.47e-13
  - s_w new (sw columns, VOLL) 64.63 +- 3.94; old plain theta0 blocks 120.79 +- 42.50
