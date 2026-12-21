# Tracker framing for ny: reweighted nested statistics

Decision (fixed before the run): the bias range is the tracker's per-zone error about today's bias (curve+ewma 14, target i, results/<iso>_bias_tracking, sd units); the bias centre stays at theta0_b (the causal tracker prediction averages to the cell bias, see the check below); log s, 1/nu and g are centred at theta0 + (tracked fit - raw fit on the same rows) and keep their yearly Delta; the correlation (rho, nug) keeps theta0 and its yearly Delta (its shift was not measured); the cross-zone structure L (C, the correlated pairs) is kept. Only the outer weights change: per-draw Qbar and inner s2/R are the stored ones. Units: E and excess $/MWh (prices capped at VOLL), P unitless. se = bootstrap over outer draws (within strata for TX), seed 20267001. Two new laws: per-zone Delta' as measured, and one pooled rms Delta' for all zones (what the old scalar-Delta run would use).

Draws 100; stored design: ESS 100, max normalised weight 0.0100. Reconstructed latents match the stored columns (max abs diff 2.2e-16). Old scalar bias Delta 0.2988.

Check: mean causal tracker prediction over summer 16-19 rows (sd units) vs cell b of the same rows: CAPITL +0.55 vs +0.49, CENTRL +0.92 vs +0.85, DUNWOD +0.26 vs +0.23, GENESE +0.45 vs +0.36, HUDVL +0.72 vs +0.71, LONGIL -0.03 vs -0.09, MHKVL +2.75 vs +2.62, MILLWD +0.42 vs +0.36, NORTH +0.26 vs +0.17, NYC -0.05 vs -0.09, WEST +0.49 vs +0.41.

## Law: per-zone bias Delta'

Delta': CAPITL 0.200, CENTRL 0.219, DUNWOD 0.161, GENESE 0.200, HUDVL 0.173, LONGIL 0.165, MHKVL 0.306, MILLWD 0.142, NORTH 0.394, NYC 0.166, WEST 0.185.
Outer ESS 4.8 of 100; max normalised weight 0.4271. Min eigenvalue of Sigma_old - Sigma_new (latent) -0.817: not PSD, the new density is heavier-tailed than the sampling density in some direction (weights unbounded); mean shifts with unchanged variance are also unbounded.
Coordinates with new sd / old sd > 1 or a mean shift: bias:MHKVL (sd x1.06, shift +0.00), bias:NORTH (sd x1.33, shift +0.00), spread:CAPITL (sd x1.00, shift +0.20), spread:CENTRL (sd x1.00, shift +0.25), spread:DUNWOD (sd x1.00, shift +0.10), spread:GENESE (sd x1.00, shift +0.09), spread:HUDVL (sd x1.00, shift +0.12), spread:LONGIL (sd x1.00, shift +0.06), spread:MHKVL (sd x1.00, shift +0.41), spread:MILLWD (sd x1.00, shift +0.14), spread:WEST (sd x1.00, shift +0.12), tail:CAPITL (sd x1.01, shift +0.11), tail:CENTRL (sd x1.01, shift +0.12), tail:DUNWOD (sd x1.04, shift -0.45), tail:GENESE (sd x1.02, shift -0.01), tail:HUDVL (sd x1.05, shift +0.64), tail:LONGIL (sd x1.03, shift -0.45), tail:MHKVL (sd x1.01, shift +0.37), tail:MILLWD (sd x1.04, shift +0.66), tail:NORTH (sd x1.01, shift -0.52), tail:NYC (sd x1.04, shift +0.14), tail:WEST (sd x1.01, shift +0.14), skew:CAPITL (sd x1.00, shift -0.29), skew:CENTRL (sd x1.00, shift -0.40), skew:GENESE (sd x1.00, shift -0.09), skew:HUDVL (sd x1.00, shift -0.36), skew:LONGIL (sd x1.00, shift +0.24), skew:MHKVL (sd x1.00, shift -0.53), skew:MILLWD (sd x1.00, shift -0.12), skew:NORTH (sd x1.00, shift +0.16), skew:WEST (sd x1.00, shift +0.18).

| quantity | mean old | mean new | nested sd old | nested sd new |
|---|---|---|---|---|
| E[λ1486] | 35.67 ± 0.58 | 35.24 ± 0.89 | 5.134 ± 0.84 | 3.905 ± 1.7 |
| E[λ1493] | 34.82 ± 0.54 | 34.39 ± 0.83 | 5.054 ± 0.84 | 3.806 ± 1.6 |
| P(λ1486>32.49) | 0.1138 ± 0.0051 | 0.1143 ± 0.0072 | 0.05053 ± 0.0062 | 0.03198 ± 0.0078 |
| P(λ1493>31.50) | 0.1027 ± 0.0064 | 0.1267 ± 0.017 | 0.06048 ± 0.0059 | 0.04634 ± 0.0075 |
| P(shed) | 0.00134 ± 0.00024 | 0.001027 ± 0.00032 | 0.002138 ± 0.00036 | 0.001359 ± 0.00059 |
| E[λ_up 1486] | 35.67 ± 0.52 | 35.24 ± 0.94 | 5.134 ± 0.74 | 3.905 ± 1.7 |
| E[λ_dn 1486] | 35.67 ± 0.55 | 35.24 ± 0.87 | 5.134 ± 0.81 | 3.905 ± 1.6 |
| E[λ_up−λ_dn 1486] | 2.956e-08 ± 1.3e-08 | 1.944e-09 ± 2.3e-09 | nan ± nan | 8.992e-09 ± 3.2e-09 |
| E[(λ1486−32.49)+] | 3.417 ± 0.56 | 2.988 ± 0.87 | 5.138 ± 0.83 | 3.908 ± 1.6 |
| E[(λ1493−31.50)+] | 3.338 ± 0.55 | 2.908 ± 0.82 | 5.054 ± 0.81 | 3.808 ± 1.5 |
| T(λ1486>32.49) | 61.42 ± 5 | 55.6 ± 5.6 | 44.59 ± 11 | 23.6 ± 10 |
| T(λ1493>31.50) | 58.55 ± 4.1 | 51.78 ± 4.8 | 36.43 ± 8.8 | 21.26 ± 8 |

## Law: pooled rms bias Delta'

Delta': CAPITL 0.222, CENTRL 0.222, DUNWOD 0.222, GENESE 0.222, HUDVL 0.222, LONGIL 0.222, MHKVL 0.222, MILLWD 0.222, NORTH 0.222, NYC 0.222, WEST 0.222.
Outer ESS 8.9 of 100; max normalised weight 0.3020. Min eigenvalue of Sigma_old - Sigma_new (latent) -0.103: not PSD, the new density is heavier-tailed than the sampling density in some direction (weights unbounded); mean shifts with unchanged variance are also unbounded.
Coordinates with new sd / old sd > 1 or a mean shift: spread:CAPITL (sd x1.00, shift +0.20), spread:CENTRL (sd x1.00, shift +0.25), spread:DUNWOD (sd x1.00, shift +0.10), spread:GENESE (sd x1.00, shift +0.09), spread:HUDVL (sd x1.00, shift +0.12), spread:LONGIL (sd x1.00, shift +0.06), spread:MHKVL (sd x1.00, shift +0.41), spread:MILLWD (sd x1.00, shift +0.14), spread:WEST (sd x1.00, shift +0.12), tail:CAPITL (sd x1.00, shift +0.11), tail:CENTRL (sd x1.01, shift +0.12), tail:DUNWOD (sd x1.01, shift -0.45), tail:GENESE (sd x1.01, shift -0.01), tail:HUDVL (sd x1.02, shift +0.64), tail:LONGIL (sd x1.01, shift -0.45), tail:MHKVL (sd x1.01, shift +0.37), tail:MILLWD (sd x1.01, shift +0.66), tail:NORTH (sd x1.00, shift -0.52), tail:NYC (sd x1.01, shift +0.14), tail:WEST (sd x1.01, shift +0.14), skew:CAPITL (sd x1.00, shift -0.29), skew:CENTRL (sd x1.00, shift -0.40), skew:GENESE (sd x1.00, shift -0.09), skew:HUDVL (sd x1.00, shift -0.36), skew:LONGIL (sd x1.00, shift +0.24), skew:MHKVL (sd x1.00, shift -0.53), skew:MILLWD (sd x1.00, shift -0.12), skew:NORTH (sd x1.00, shift +0.16), skew:WEST (sd x1.00, shift +0.18).

| quantity | mean old | mean new | nested sd old | nested sd new |
|---|---|---|---|---|
| E[λ1486] | 35.67 ± 0.58 | 35.69 ± 0.92 | 5.134 ± 0.85 | 4.794 ± 1.5 |
| E[λ1493] | 34.82 ± 0.58 | 34.83 ± 1.1 | 5.054 ± 0.87 | 4.686 ± 1.6 |
| P(λ1486>32.49) | 0.1138 ± 0.0049 | 0.1198 ± 0.0066 | 0.05053 ± 0.0066 | 0.03826 ± 0.0085 |
| P(λ1493>31.50) | 0.1027 ± 0.0061 | 0.124 ± 0.013 | 0.06048 ± 0.0061 | 0.05413 ± 0.0071 |
| P(shed) | 0.00134 ± 0.00023 | 0.001205 ± 0.00039 | 0.002138 ± 0.00037 | 0.001771 ± 0.00055 |
| E[λ_up 1486] | 35.67 ± 0.56 | 35.69 ± 1.1 | 5.134 ± 0.79 | 4.794 ± 1.6 |
| E[λ_dn 1486] | 35.67 ± 0.54 | 35.69 ± 0.96 | 5.134 ± 0.84 | 4.794 ± 1.5 |
| E[λ_up−λ_dn 1486] | 2.956e-08 ± 1.4e-08 | 8.818e-09 ± 6.3e-09 | nan ± nan | 1.381e-08 ± 5.4e-09 |
| E[(λ1486−32.49)+] | 3.417 ± 0.57 | 3.439 ± 0.99 | 5.138 ± 0.84 | 4.797 ± 1.5 |
| E[(λ1493−31.50)+] | 3.338 ± 0.55 | 3.343 ± 0.94 | 5.054 ± 0.79 | 4.687 ± 1.5 |
| T(λ1486>32.49) | 61.42 ± 5 | 58.4 ± 5.8 | 44.59 ± 11 | 31.84 ± 11 |
| T(λ1493>31.50) | 58.55 ± 4.2 | 54.36 ± 5.4 | 36.43 ± 9.2 | 27.43 ± 8.5 |

