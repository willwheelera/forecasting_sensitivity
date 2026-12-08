# Fourier analysis of raw NYISO day-ahead load-forecast errors

Raw ISO forecast errors e = actual - forecast (MW), hourly, 2005-03-01 to 2026-02-28; series ['CAPITL', 'CENTRL', 'DUNWOD', 'GENESE', 'HUDVL', 'LONGIL', 'MHKVL', 'MILLWD', 'NORTH', 'NYC', 'WEST', 'total']; missing hours 0.57% (never zero-filled in a fit). Method in the docstring of experiments/spectrum.py. No randomness. OPF solves: 0. Run time 4 s.

## 1. Discovery spectrum (Welch, 1344 h Hann segments, 50% overlap, 196 gap-free segments)

Top peaks per series: period h (power / local background median over +-20 bins), harmonic label (dN = N-th daily harmonic, wN = N-th weekly). Resolution 1/1344 cycles/h, so the annual cycle is below it.

| series | peaks |
|---|---|
| CAPITL | 3.4 (10x, d7), 24.0 (9x, d1), 12.0 (8x, d2), 4.8 (7x, d5), 2.7 (7x, d9), 6.0 (6x, d4), 2.4 (5x, d10), 2.2 (5x, d11) |
| CENTRL | 4.8 (9x, d5), 3.4 (8x, d7), 24.0 (8x, d1), 12.0 (8x, d2), 6.0 (7x, d4), 2.7 (6x, d9), 2.2 (5x, d11), 2.4 (5x, d10) |
| DUNWOD | 24.0 (6x, d1), 12.0 (5x, d2), 6.0 (4x, d4), 4.8 (4x, d5), 2.7 (4x, d9), 3.4 (4x, d7), 2.2 (3x, d11), 672.0 (3x) |
| GENESE | 3.4 (11x, d7), 24.0 (9x, d1), 4.8 (9x, d5), 12.0 (8x, d2), 2.7 (8x, d9), 6.0 (8x, d4), 2.2 (7x, d11), 2.4 (7x, d10) |
| HUDVL | 24.0 (10x, d1), 3.4 (6x, d7), 4.8 (6x, d5), 12.0 (5x, d2), 6.0 (5x, d4), 2.7 (5x, d9), 4.0 (4x, d6), 8.0 (3x, d3) |
| LONGIL | 3.4 (10x, d7), 6.0 (9x, d4), 2.7 (8x, d9), 4.8 (7x, d5), 24.0 (7x, d1), 4.0 (7x, d6), 12.0 (7x, d2), 2.4 (7x, d10) |
| MHKVL | 24.0 (22x, d1), 12.0 (12x, d2), 4.8 (7x, d5), 3.4 (7x, d7), 6.0 (7x, d4), 2.2 (7x, d11), 2.7 (6x, d9), 4.0 (5x, d6) |
| MILLWD | 24.0 (6x, d1), 134.4 (4x), 336.0 (4x), 12.0 (4x, d2), 168.0 (3x, w1), 4.8 (3x, d5), 6.0 (3x, d4), 3.4 (2x, d7) |
| NORTH | 12.0 (9x, d2), 24.0 (9x, d1), 4.8 (6x, d5), 6.0 (5x, d4), 4.0 (5x, d6), 3.4 (4x, d7), 168.0 (4x, w1), 8.0 (4x, d3) |
| NYC | 12.0 (9x, d2), 4.8 (9x, d5), 24.0 (9x, d1), 3.4 (7x, d7), 6.0 (6x, d4), 2.7 (6x, d9), 2.4 (5x, d10), 4.0 (5x, d6) |
| WEST | 3.4 (9x, d7), 4.8 (9x, d5), 6.0 (8x, d4), 12.0 (7x, d2), 4.0 (6x, d6), 24.0 (6x, d1), 2.7 (5x, d9), 2.2 (5x, d11) |
| total | 3.4 (20x, d7), 4.8 (19x, d5), 6.0 (14x, d4), 24.0 (13x, d1), 2.7 (13x, d9), 12.0 (12x, d2), 4.0 (11x, d6), 2.4 (9x, d10) |

Peaks with ratio >= 3 that are not daily/weekly harmonics: MILLWD 134.4 h (4.2x), MILLWD 336.0 h (4.0x).

## 2. Daily and weekly cycle in 672 h windows

Windows with coverage >= 80%: 273 of 273. Amplitude |c| MW; peak = clock hour (daily) or hours after Monday 00:00 (weekly) of the first maximum. se from the residual spectrum within +-6 bins (1/672 cycles/h) of each frequency.

A deterministic daily cycle in the error is the same thing as an hour-of-day bias: the mean of the windowed daily harmonics is the hour-of-day mean error minus the overall mean, truncated to k <= 4. It is also what makes the error autocorrelation rise again at lags 24, 48 and 168 h (results/<case>_forecast_lag).

Share of the whole-record hour-of-day mean profile's variance captured by daily harmonics k = 1..4: CAPITL 0.97, CENTRL 0.96, DUNWOD 0.97, GENESE 0.98, HUDVL 0.99, LONGIL 0.97, MHKVL 0.99, MILLWD 0.98, NORTH 0.98, NYC 0.98, WEST 0.97, total 0.97.

| series | median amp day1 | median se | amp IQR | complete-year rms amp min-max (years) | trend MW/yr (se) | winter | spring | summer | autumn | median peak h | day2 amp | week1 amp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CAPITL | 17.1 | 5.2 | 12.2-21.1 | 7.7-27.7 (2022, 2018) | -0.39 (0.19) | 16.7 | 16.8 | 20.4 | 14.1 | 12.9 | 9.8 | 13.0 |
| CENTRL | 18.6 | 6.1 | 12.1-24.6 | 6.4-27.8 (2021, 2010) | -1.03 (0.15) | 18.4 | 15.3 | 23.8 | 18.1 | 12.3 | 10.9 | 17.3 |
| DUNWOD | 7.1 | 3.1 | 4.6-10.8 | 0.0-14.7 (2022, 2007) | -0.46 (0.09) | 6.3 | 6.0 | 12.3 | 7.0 | 11.9 | 4.1 | 8.1 |
| GENESE | 15.4 | 4.1 | 10.1-21.0 | 4.9-23.1 (2021, 2010) | -0.86 (0.13) | 15.5 | 12.7 | 20.7 | 13.2 | 12.8 | 7.6 | 10.5 |
| HUDVL | 19.4 | 4.9 | 12.8-25.3 | 8.3-31.9 (2021, 2007) | -0.72 (0.19) | 17.1 | 17.7 | 26.8 | 16.9 | 13.6 | 8.4 | 12.1 |
| LONGIL | 26.9 | 9.8 | 17.8-41.6 | 10.3-56.4 (2025, 2007) | -1.43 (0.36) | 24.6 | 22.1 | 55.4 | 22.8 | 11.1 | 18.5 | 22.3 |
| MHKVL | 18.4 | 3.8 | 11.8-24.9 | 9.5-38.6 (2022, 2010) | -0.96 (0.23) | 17.7 | 19.8 | 22.3 | 16.0 | 14.9 | 7.7 | 11.0 |
| MILLWD | 5.9 | 2.4 | 3.1-8.7 | 1.5-11.1 (2022, 2007) | -0.32 (0.07) | 5.4 | 5.0 | 8.5 | 5.3 | 12.7 | 2.7 | 6.8 |
| NORTH | 4.0 | 1.5 | 2.0-7.3 | 0.0-14.8 (2015, 2025) | +0.45 (0.10) | 2.9 | 4.0 | 5.1 | 3.8 | 4.0 | 2.8 | 5.6 |
| NYC | 46.4 | 15.0 | 25.2-66.7 | 0.0-93.8 (2022, 2006) | -4.37 (0.55) | 44.9 | 39.0 | 66.0 | 43.1 | 10.0 | 27.0 | 44.5 |
| WEST | 16.0 | 5.2 | 10.9-20.5 | 3.3-23.3 (2025, 2016) | -0.63 (0.15) | 14.3 | 15.3 | 19.8 | 15.3 | 12.5 | 8.9 | 17.2 |
| total | 163.2 | 42.0 | 107.7-224.0 | 56.6-280.5 (2022, 2007) | -11.42 (1.01) | 163.2 | 158.4 | 228.4 | 154.1 | 12.1 | 97.9 | 119.0 |

rms amp: bias-corrected root-mean-square amplitude of a year, sqrt(max(mean_w (|c_w|^2 - se_a^2 - se_b^2), 0)) over its windows w (midpoint in the year), which removes the noise bias E|c|^2 = |c_true|^2 + Var a + Var b of the raw |c|. Complete calendar years only (2006-2025, with >= 10 windows). trend = OLS slope of the yearly rms amp on year, se from the residual scatter. Season columns = median raw |c|. Peak h = circular mean of the windows' daily-peak clock hour.

Trend of the day1 rms amp per season (MW/yr (se), season-years with >= 3 windows; December counts with the following winter):

| series | winter | spring | summer | autumn |
|---|---|---|---|---|
| CAPITL | -0.06 (0.18) | -0.08 (0.32) | -0.88 (0.29) | -0.19 (0.15) |
| CENTRL | -0.58 (0.21) | -0.66 (0.28) | -1.45 (0.24) | -0.62 (0.20) |
| DUNWOD | -0.20 (0.10) | -0.01 (0.17) | -0.85 (0.15) | -0.33 (0.11) |
| GENESE | -0.83 (0.17) | -0.72 (0.20) | -1.02 (0.25) | -0.68 (0.14) |
| HUDVL | -0.67 (0.15) | -0.78 (0.27) | -0.98 (0.37) | -0.44 (0.23) |
| LONGIL | -1.18 (0.28) | +0.03 (0.52) | -2.14 (0.70) | -1.72 (0.39) |
| MHKVL | -0.64 (0.28) | -1.12 (0.23) | -1.06 (0.39) | -0.63 (0.23) |
| MILLWD | -0.30 (0.09) | -0.20 (0.11) | -0.53 (0.12) | -0.27 (0.08) |
| NORTH | +0.50 (0.10) | +0.44 (0.08) | +0.52 (0.16) | +0.21 (0.12) |
| NYC | -3.00 (0.37) | -1.65 (1.01) | -5.98 (1.07) | -4.06 (0.40) |
| WEST | -0.22 (0.17) | -0.19 (0.22) | -1.08 (0.22) | -0.22 (0.21) |
| total | -8.02 (1.25) | -5.38 (1.97) | -16.47 (1.77) | -8.84 (1.70) |

se check: q = |c_w - c_w+1|^2 / (v_w + v_w+1) for consecutive windows; median(q)/ln 2 = 1 if the cycle is stable and the se right, > 1 if the cycle changes between windows (or se too small). Pooled over series:

| term | day1 | day2 | day3 | day4 | week1 | week2 | week3 |
|---|---|---|---|---|---|---|---|
| median q / ln 2 | 1.25 | 1.06 | 1.05 | 1.40 | 0.90 | 0.78 | 0.82 |

iid OLS se would use the residual variance instead of the local level; median ratio local-level se / iid se for day1 over windows and series: 2.04.

## 3. Annual cycle (calendar years and whole record)

A one-year window gives one annual coefficient per year, so the time resolution of the annual term is one year at best. se from the whole-record residual spectrum within +-10 bins of each annual frequency. Peak = day of year (0-based: Jan 1 00:00 = 0) of the first maximum.

| series | amp year1 whole record (se) | peak day (se) | amp year2 (se) | per-year amp1 median, min-max | year-to-year sd of a, b vs median se |
|---|---|---|---|---|---|
| CAPITL | 6.9 (1.8) | 361 (15) | 4.0 (1.1) | 11.8, 1.6-27.8 (n=21) | 9.6 vs 8.4 |
| CENTRL | 17.2 (2.1) | 5 (7) | 13.9 (1.5) | 21.2, 11.8-39.9 (n=21) | 11.1 vs 9.7 |
| DUNWOD | 2.1 (0.9) | 11 (25) | 1.2 (0.8) | 6.5, 1.2-16.5 (n=21) | 5.1 vs 4.1 |
| GENESE | 11.1 (1.4) | 23 (7) | 3.4 (1.1) | 13.6, 5.5-20.2 (n=21) | 5.7 vs 6.2 |
| HUDVL | 4.9 (1.6) | 208 (19) | 4.2 (1.2) | 9.8, 4.6-17.2 (n=21) | 6.7 vs 7.3 |
| LONGIL | 14.1 (2.5) | 24 (11) | 8.7 (1.9) | 19.9, 7.2-40.1 (n=21) | 12.3 vs 11.7 |
| MHKVL | 6.7 (2.3) | 51 (20) | 17.0 (1.9) | 11.0, 2.9-41.0 (n=21) | 10.2 vs 10.4 |
| MILLWD | 0.5 (0.6) | 74 (69) | 0.9 (0.4) | 2.6, 0.6-7.2 (n=21) | 2.7 vs 2.6 |
| NORTH | 0.9 (1.8) | 154 (121) | 0.2 (1.1) | 5.3, 0.4-37.1 (n=21) | 8.0 vs 8.3 |
| NYC | 20.1 (5.7) | 27 (16) | 7.6 (3.8) | 36.6, 7.9-62.1 (n=21) | 23.6 vs 26.1 |
| WEST | 5.8 (1.9) | 34 (19) | 3.1 (1.2) | 13.6, 1.8-27.5 (n=21) | 9.6 vs 8.7 |
| total | 76.4 (12.8) | 21 (10) | 42.9 (9.0) | 108.8, 23.4-181.4 (n=21) | 62.4 vs 58.8 |

## 4. Cross-zone

(a) Complex correlation over windows of the daily coefficients c (one value per pair; magnitude 1 = the coefficients move together up to a fixed complex factor; phase = the typical lead of j's anomaly behind i's). It is used because it treats amplitude and phase together and does not depend on the phase origin; 'centred' removes each zone's long-run mean coefficient, 'kept' does not (then it mostly measures the similarity of the mean cycles). amp corr = Pearson correlation of |c| over windows (centred by definition).

| term | centred: median mag (range) | kept: median mag | median amp corr | median abs phase (h) centred |
|---|---|---|---|---|
| day1 | 0.57 (0.27-0.85) | 0.68 | 0.44 | 0.76 |
| day2 | 0.50 (0.18-0.74) | 0.69 | 0.42 | 0.23 |
| day3 | 0.38 (0.04-0.75) | 0.40 | 0.20 | 0.18 |
| day4 | 0.63 (0.17-0.84) | 0.68 | 0.49 | 0.12 |

(b) Band coherence from the Welch cross spectra (bias of a per-bin coherence ~1/n_seg). 'kept': the errors as they are (196 segments), so the deterministic daily/weekly cycle shared by zones counts as coherence; 'removed': each 672 h window's fitted daily and weekly harmonics subtracted first (window mean kept; 195 segments), leaving the stochastic co-movement. corr = hourly Pearson correlation of the errors; rho_params = median of the params.parquet rho (season cells, whole day). corr^2 is the all-band coherence of the unsegmented series, roughly.

| band | cycle | median coherence (range) | Spearman with km | median over near / mid / far pairs (km terciles) |
|---|---|---|---|---|
| daily | kept | 0.39 (0.00-0.75) | -0.60 | 0.52 / 0.38 / 0.34 |
| daily | removed | 0.08 (0.00-0.44) | -0.76 | 0.24 / 0.06 / 0.04 |
| weekly | kept | 0.14 (0.01-0.49) | -0.77 | 0.28 / 0.13 / 0.07 |
| weekly | removed | 0.12 (0.01-0.58) | -0.81 | 0.28 / 0.10 / 0.05 |
| low | kept | 0.09 (0.00-0.46) | -0.73 | 0.20 / 0.08 / 0.04 |
| low | removed | 0.09 (0.00-0.48) | -0.74 | 0.19 / 0.08 / 0.04 |
| all | kept | 0.10 (0.00-0.45) | -0.83 | 0.26 / 0.08 / 0.04 |
| all | removed | 0.07 (0.00-0.45) | -0.84 | 0.25 / 0.07 / 0.03 |

Hourly error correlation: median 0.28 (corr^2 0.08); rho_params median 0.32; Spearman of pair coherence (cycle kept) with pair corr: daily band +0.84, low band +0.97.

