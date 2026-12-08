# Fourier analysis of raw ERCOT day-ahead load-forecast errors

Raw ISO forecast errors e = actual - forecast (MW), hourly, 2017-09-01 to 2026-08-31; series ['COAST', 'EAST', 'FWEST', 'NCENT', 'NORTH', 'SCENT', 'SOUTH', 'WEST', 'total']; missing hours 1.13% (never zero-filled in a fit). Method in the docstring of experiments/spectrum.py. No randomness. OPF solves: 0. Run time 1 s.

## 1. Discovery spectrum (Welch, 1344 h Hann segments, 50% overlap, 87 gap-free segments)

Top peaks per series: period h (power / local background median over +-20 bins), harmonic label (dN = N-th daily harmonic, wN = N-th weekly). Resolution 1/1344 cycles/h, so the annual cycle is below it.

| series | peaks |
|---|---|
| COAST | 4.8 (3x, d5), 24.0 (3x, d1), 3.4 (3x, d7), 336.0 (3x), 3.0 (3x, d8), 6.0 (3x, d4), 2.2 (3x, d11), 4.0 (3x, d6) |
| EAST | 24.0 (10x, d1), 12.0 (5x, d2), 8.0 (3x, d3), 672.0 (3x), 224.0 (3x), 6.0 (2x, d4), 4.0 (2x, d6), 2.4 (2x, d10) |
| FWEST | 8.0 (17x, d3), 6.0 (16x, d4), 12.0 (13x, d2), 4.8 (13x, d5), 4.0 (10x, d6), 24.0 (10x, d1), 3.0 (7x, d8), 672.0 (6x) |
| NCENT | 24.0 (4x, d1), 12.0 (3x, d2), 4.8 (3x, d5), 4.0 (3x, d6), 6.0 (3x, d4), 3.4 (3x, d7), 3.0 (2x, d8), 149.3 (2x) |
| NORTH | 24.0 (26x, d1), 8.0 (10x, d3), 6.0 (9x, d4), 12.0 (8x, d2), 4.0 (7x, d6), 4.8 (5x, d5), 3.0 (4x, d8), 3.4 (4x, d7) |
| SCENT | 24.0 (5x, d1), 12.0 (4x, d2), 4.8 (4x, d5), 8.0 (3x, d3), 6.0 (3x, d4), 4.0 (2x, d6), 3.4 (2x, d7), 168.0 (2x, w1) |
| SOUTH | 8.0 (7x, d3), 6.0 (6x, d4), 12.0 (5x, d2), 4.0 (5x, d6), 4.8 (5x, d5), 3.0 (5x, d8), 24.0 (4x, d1), 3.4 (4x, d7) |
| WEST | 24.0 (18x, d1), 12.0 (15x, d2), 6.0 (7x, d4), 8.0 (6x, d3), 1344.0 (5x), 4.8 (5x, d5), 4.0 (4x, d6), 3.4 (4x, d7) |
| total | 6.0 (7x, d4), 24.0 (7x, d1), 12.0 (7x, d2), 4.8 (6x, d5), 8.0 (5x, d3), 3.0 (5x, d8), 4.0 (5x, d6), 3.4 (4x, d7) |

Peaks with ratio >= 3 that are not daily/weekly harmonics: FWEST 672.0 h (6.0x), WEST 1344.0 h (5.1x).

## 2. Daily and weekly cycle in 672 h windows

Windows with coverage >= 80%: 116 of 117. Amplitude |c| MW; peak = clock hour (daily) or hours after Monday 00:00 (weekly) of the first maximum. se from the residual spectrum within +-6 bins (1/672 cycles/h) of each frequency.

A deterministic daily cycle in the error is the same thing as an hour-of-day bias: the mean of the windowed daily harmonics is the hour-of-day mean error minus the overall mean, truncated to k <= 4. It is also what makes the error autocorrelation rise again at lags 24, 48 and 168 h (results/<case>_forecast_lag).

ERCOT: the daily error cycle peaks at night (clock hours ~01-05) because the raw ERCOT forecast over-predicts the afternoon load peak, so e = actual - forecast is lowest in the afternoon; the cycle is real, not a phase-convention artefact.

Share of the whole-record hour-of-day mean profile's variance captured by daily harmonics k = 1..4: COAST 0.99, EAST 0.99, FWEST 0.96, NCENT 1.00, NORTH 1.00, SCENT 0.99, SOUTH 0.98, WEST 0.99, total 0.99.

| series | median amp day1 | median se | amp IQR | complete-year rms amp min-max (years) | trend MW/yr (se) | winter | spring | summer | autumn | median peak h | day2 amp | week1 amp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| COAST | 104.4 | 59.1 | 61.6-156.0 | 39.1-178.6 (2021, 2022) | +12.10 (6.71) | 72.8 | 105.8 | 184.5 | 98.3 | 3.8 | 45.3 | 176.9 |
| EAST | 31.6 | 10.4 | 19.0-50.7 | 16.9-60.2 (2024, 2023) | -2.18 (2.58) | 25.8 | 26.1 | 53.6 | 33.5 | 3.3 | 11.5 | 32.9 |
| FWEST | 44.4 | 14.4 | 17.2-85.2 | 0.0-136.6 (2019, 2025) | +16.13 (3.41) | 42.2 | 42.0 | 60.9 | 49.6 | 16.6 | 21.2 | 48.0 |
| NCENT | 155.2 | 80.4 | 95.9-235.0 | 0.0-320.7 (2019, 2023) | +13.34 (15.00) | 136.7 | 143.9 | 228.4 | 145.7 | 4.5 | 60.6 | 193.9 |
| NORTH | 50.8 | 8.2 | 35.6-68.8 | 36.2-87.2 (2024, 2021) | -1.67 (2.35) | 35.3 | 46.0 | 72.5 | 62.4 | 2.7 | 12.2 | 24.5 |
| SCENT | 68.3 | 42.6 | 44.1-122.7 | 0.0-185.7 (2019, 2023) | +9.77 (9.02) | 58.8 | 69.3 | 101.7 | 66.3 | 4.2 | 41.9 | 113.6 |
| SOUTH | 35.5 | 19.7 | 20.4-56.8 | 0.0-70.5 (2019, 2025) | +6.05 (2.34) | 47.0 | 32.0 | 35.6 | 32.2 | 0.9 | 18.7 | 53.0 |
| WEST | 44.5 | 8.8 | 33.7-53.8 | 38.4-60.1 (2025, 2024) | +0.62 (1.33) | 38.2 | 46.0 | 48.2 | 42.7 | 7.5 | 16.6 | 28.7 |
| total | 414.8 | 158.5 | 252.1-598.3 | 205.8-710.5 (2019, 2023) | +46.27 (22.57) | 298.7 | 429.3 | 607.4 | 415.0 | 3.6 | 175.6 | 412.1 |

rms amp: bias-corrected root-mean-square amplitude of a year, sqrt(max(mean_w (|c_w|^2 - se_a^2 - se_b^2), 0)) over its windows w (midpoint in the year), which removes the noise bias E|c|^2 = |c_true|^2 + Var a + Var b of the raw |c|. Complete calendar years only (2018-2025, with >= 10 windows). trend = OLS slope of the yearly rms amp on year, se from the residual scatter. Season columns = median raw |c|. Peak h = circular mean of the windows' daily-peak clock hour.

Trend of the day1 rms amp per season (MW/yr (se), season-years with >= 3 windows; December counts with the following winter):

| series | winter | spring | summer | autumn |
|---|---|---|---|---|
| COAST | +7.83 (5.29) | +14.92 (9.44) | +14.74 (10.31) | -0.14 (7.60) |
| EAST | +4.16 (1.59) | -0.59 (2.32) | -4.29 (3.45) | -1.64 (2.35) |
| FWEST | +10.00 (3.86) | +13.54 (2.57) | +13.01 (5.73) | +15.61 (3.99) |
| NCENT | -2.06 (7.19) | +13.26 (10.90) | +39.34 (20.41) | +6.73 (8.45) |
| NORTH | -5.01 (1.31) | +0.86 (1.53) | -4.10 (3.51) | -1.01 (2.41) |
| SCENT | +0.68 (6.31) | +2.17 (12.52) | +3.96 (11.97) | -1.24 (8.59) |
| SOUTH | +1.92 (1.83) | +6.22 (2.59) | +3.42 (3.40) | +2.11 (3.42) |
| WEST | +0.46 (1.46) | -0.35 (2.13) | -0.90 (1.85) | +0.42 (2.33) |
| total | +21.60 (15.74) | +49.38 (31.43) | +57.23 (31.85) | +4.37 (23.47) |

se check: q = |c_w - c_w+1|^2 / (v_w + v_w+1) for consecutive windows; median(q)/ln 2 = 1 if the cycle is stable and the se right, > 1 if the cycle changes between windows (or se too small). Pooled over series:

| term | day1 | day2 | day3 | day4 | week1 | week2 | week3 |
|---|---|---|---|---|---|---|---|
| median q / ln 2 | 1.44 | 1.68 | 1.47 | 1.87 | 1.07 | 0.89 | 0.88 |

iid OLS se would use the residual variance instead of the local level; median ratio local-level se / iid se for day1 over windows and series: 2.07.

## 3. Annual cycle (calendar years and whole record)

A one-year window gives one annual coefficient per year, so the time resolution of the annual term is one year at best. se from the whole-record residual spectrum within +-10 bins of each annual frequency. Peak = day of year (0-based: Jan 1 00:00 = 0) of the first maximum.

| series | amp year1 whole record (se) | peak day (se) | amp year2 (se) | per-year amp1 median, min-max | year-to-year sd of a, b vs median se |
|---|---|---|---|---|---|
| COAST | 41.0 (47.8) | 298 (68) | 75.6 (24.5) | 131.8, 38.7-462.9 (n=8) | 165.4 vs 143.0 |
| EAST | 17.0 (16.9) | 52 (58) | 3.8 (5.5) | 24.4, 5.9-55.0 (n=8) | 19.7 vs 50.5 |
| FWEST | 18.1 (41.8) | 272 (134) | 19.6 (17.5) | 84.8, 20.2-221.0 (n=8) | 94.9 vs 125.1 |
| NCENT | 121.3 (56.2) | 29 (27) | 15.6 (28.2) | 169.0, 80.9-329.9 (n=8) | 106.1 vs 168.4 |
| NORTH | 46.5 (16.2) | 38 (20) | 5.8 (8.5) | 43.6, 13.4-159.9 (n=8) | 38.8 vs 48.4 |
| SCENT | 37.1 (25.8) | 84 (40) | 42.4 (13.2) | 90.3, 43.8-120.8 (n=8) | 57.1 vs 77.1 |
| SOUTH | 10.5 (10.4) | 20 (58) | 5.3 (9.5) | 32.3, 11.3-45.9 (n=8) | 21.1 vs 31.2 |
| WEST | 13.1 (31.5) | 80 (139) | 8.3 (8.8) | 30.5, 6.1-61.6 (n=8) | 27.8 vs 94.1 |
| total | 210.7 (84.2) | 28 (23) | 99.5 (54.5) | 293.9, 205.5-545.2 (n=8) | 219.2 vs 252.4 |

## 4. Cross-zone

(a) Complex correlation over windows of the daily coefficients c (one value per pair; magnitude 1 = the coefficients move together up to a fixed complex factor; phase = the typical lead of j's anomaly behind i's). It is used because it treats amplitude and phase together and does not depend on the phase origin; 'centred' removes each zone's long-run mean coefficient, 'kept' does not (then it mostly measures the similarity of the mean cycles). amp corr = Pearson correlation of |c| over windows (centred by definition).

| term | centred: median mag (range) | kept: median mag | median amp corr | median abs phase (h) centred |
|---|---|---|---|---|
| day1 | 0.36 (0.01-0.64) | 0.44 | 0.21 | 0.93 |
| day2 | 0.37 (0.08-0.59) | 0.40 | 0.31 | 0.49 |
| day3 | 0.34 (0.05-0.60) | 0.32 | 0.38 | 0.40 |
| day4 | 0.42 (0.15-0.59) | 0.39 | 0.37 | 0.25 |

(b) Band coherence from the Welch cross spectra (bias of a per-bin coherence ~1/n_seg). 'kept': the errors as they are (87 segments), so the deterministic daily/weekly cycle shared by zones counts as coherence; 'removed': each 672 h window's fitted daily and weekly harmonics subtracted first (window mean kept; 86 segments), leaving the stochastic co-movement. corr = hourly Pearson correlation of the errors; rho_params = median of the params.parquet rho (season cells, whole day). corr^2 is the all-band coherence of the unsegmented series, roughly.

| band | cycle | median coherence (range) | Spearman with km | median over near / mid / far pairs (km terciles) |
|---|---|---|---|---|
| daily | kept | 0.16 (0.00-0.41) | -0.53 | 0.25 / 0.16 / 0.09 |
| daily | removed | 0.03 (0.00-0.20) | -0.45 | 0.11 / 0.02 / 0.02 |
| weekly | kept | 0.04 (0.00-0.20) | -0.59 | 0.06 / 0.06 / 0.04 |
| weekly | removed | 0.04 (0.00-0.20) | -0.56 | 0.05 / 0.04 / 0.02 |
| low | kept | 0.03 (0.00-0.16) | -0.72 | 0.07 / 0.03 / 0.01 |
| low | removed | 0.03 (0.00-0.17) | -0.67 | 0.06 / 0.03 / 0.02 |
| all | kept | 0.02 (0.00-0.16) | -0.65 | 0.08 / 0.02 / 0.01 |
| all | removed | 0.02 (0.00-0.16) | -0.70 | 0.07 / 0.02 / 0.01 |

Hourly error correlation: median 0.12 (corr^2 0.02); rho_params median 0.14; Spearman of pair coherence (cycle kept) with pair corr: daily band +0.79, low band +0.76.

