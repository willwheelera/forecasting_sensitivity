# Tracker framing for tx: reweighted nested statistics

Decision (fixed before the run): the bias range is the tracker's per-zone error about today's bias (curve+ewma 14, target i, results/<iso>_bias_tracking, sd units); the bias centre stays at theta0_b (the causal tracker prediction averages to the cell bias, see the check below); log s, 1/nu and g are centred at theta0 + (tracked fit - raw fit on the same rows) and keep their yearly Delta; the correlation (rho, nug) keeps theta0 and its yearly Delta (its shift was not measured); the cross-zone structure L (C, the correlated pairs) is kept. Only the outer weights change: per-draw Qbar and inner s2/R are the stored ones. Units: E and excess $/MWh (prices capped at VOLL), P unitless. se = bootstrap over outer draws (within strata for TX), seed 20267001. Two new laws: per-zone Delta' as measured, and one pooled rms Delta' for all zones (what the old scalar-Delta run would use).

Draws 2000; stored design: ESS 1418, max normalised weight 0.0015. Reconstructed latents match the stored columns (max abs diff 1.2e-07). Old scalar bias Delta 0.4885.

Check: mean causal tracker prediction over summer 16-19 rows (sd units) vs cell b of the same rows: COAST +0.30 vs +0.30, EAST -0.46 vs -0.44, FWEST -0.25 vs -0.23, NCENT -0.44 vs -0.45, NORTH -2.26 vs -2.25, SCENT -0.29 vs -0.28, SOUTH -0.03 vs -0.04, WEST -0.82 vs -0.73.

## Law: per-zone bias Delta'

Delta': COAST 0.252, EAST 0.354, FWEST 0.595, NCENT 0.223, NORTH 0.541, SCENT 0.187, SOUTH 0.243, WEST 0.363.
Outer ESS 99.8 of 2000; max normalised weight 0.0321. Min eigenvalue of Sigma_old - Sigma_new (latent) -0.499: not PSD, the new density is heavier-tailed than the sampling density in some direction (weights unbounded); mean shifts with unchanged variance are also unbounded.
Coordinates with new sd / old sd > 1 or a mean shift: bias:FWEST (sd x1.22, shift +0.00), bias:NORTH (sd x1.13, shift +0.00), spread:COAST (sd x1.00, shift +0.05), spread:EAST (sd x1.00, shift +0.09), spread:FWEST (sd x1.00, shift -0.10), spread:NORTH (sd x1.00, shift -0.20), spread:WEST (sd x1.00, shift -0.18), tail:COAST (sd x1.00, shift -0.24), tail:EAST (sd x1.00, shift -0.09), tail:FWEST (sd x1.00, shift +0.41), tail:NCENT (sd x1.00, shift -0.09), tail:NORTH (sd x1.00, shift -0.03), tail:SCENT (sd x1.00, shift +0.51), tail:SOUTH (sd x1.00, shift +0.27), tail:WEST (sd x1.00, shift +0.02), skew:COAST (sd x1.00, shift +0.75), skew:NORTH (sd x1.00, shift -0.22), skew:SCENT (sd x1.00, shift -0.31), skew:SOUTH (sd x1.00, shift -0.06), skew:WEST (sd x1.00, shift +0.36).

| quantity | mean old | mean new | nested sd old | nested sd new |
|---|---|---|---|---|
| E[λ7293] | 381.9 ± 3.1 | 334.8 ± 15 | 251.5 ± 6.7 | 149.7 ± 21 |
| E[λ7049] | 171.1 ± 2.1 | 137.4 ± 12 | 195.8 ± 5.4 | 118.3 ± 19 |
| E[λ7337] | 230.2 ± 2.8 | 189.2 ± 14 | 240.3 ± 6.5 | 144 ± 21 |
| E[λ6320] | 216.7 ± 3 | 167.6 ± 12 | 244.6 ± 6.8 | 138.9 ± 17 |
| P(λ7293>235.42) | 0.1216 ± 0.0018 | 0.1056 ± 0.007 | 0.08169 ± 0.0014 | 0.06962 ± 0.0084 |
| P(λ7049>38.53) | 0.1485 ± 0.0015 | 0.1265 ± 0.0081 | 0.126 ± 0.0017 | 0.08739 ± 0.0087 |
| P(λ7337>65.05) | 0.1287 ± 0.0013 | 0.1125 ± 0.0072 | 0.1151 ± 0.0019 | 0.07104 ± 0.0053 |
| P(λ6320>44.24) | 0.1388 ± 0.0019 | 0.1023 ± 0.0065 | 0.1188 ± 0.0018 | 0.06673 ± 0.0042 |
| P(shed) | 0.03889 ± 0.00063 | 0.0294 ± 0.003 | 0.05185 ± 0.0014 | 0.03151 ± 0.0043 |
| E[λ_up 7293] | 381.9 ± 2.9 | 334.8 ± 13 | 251.5 ± 6.7 | 149.7 ± 20 |
| E[λ_dn 7293] | 381.9 ± 3 | 334.8 ± 15 | 251.5 ± 7 | 149.7 ± 21 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | 0 ± 0 | nan ± nan | nan ± nan |
| E[(λ7293−235.42)+] | 187 ± 2.9 | 140.7 ± 14 | 249 ± 6.3 | 149.1 ± 22 |
| E[(λ7049−38.53)+] | 136.5 ± 2.3 | 102.8 ± 11 | 195 ± 5.5 | 117.9 ± 18 |
| E[(λ7337−65.05)+] | 173.6 ± 2.8 | 131.8 ± 13 | 239.8 ± 6.4 | 144.4 ± 21 |
| E[(λ6320−44.24)+] | 181.4 ± 2.8 | 132.6 ± 12 | 243.1 ± 6.5 | 138.1 ± 16 |
| T(λ7293>235.42) | 1718 ± 26 | 1734 ± 1.1e+02 | 1162 ± 19 | 1049 ± 77 |
| T(λ7049>38.53) | 701.4 ± 7.4 | 699.2 ± 36 | 394.1 ± 6.9 | 337.3 ± 23 |
| T(λ7337>65.05) | 1067 ± 11 | 1024 ± 52 | 529.2 ± 9.6 | 478.6 ± 33 |
| T(λ6320>44.24) | 1164 ± 16 | 1184 ± 63 | 693.2 ± 11 | 593.8 ± 43 |

## Law: pooled rms bias Delta'

Delta': COAST 0.373, EAST 0.373, FWEST 0.373, NCENT 0.373, NORTH 0.373, SCENT 0.373, SOUTH 0.373, WEST 0.373.
Outer ESS 67.5 of 2000; max normalised weight 0.1039. Min eigenvalue of Sigma_old - Sigma_new (latent) -0.00444: not PSD, the new density is heavier-tailed than the sampling density in some direction (weights unbounded); mean shifts with unchanged variance are also unbounded.
Coordinates with new sd / old sd > 1 or a mean shift: spread:COAST (sd x1.00, shift +0.05), spread:EAST (sd x1.00, shift +0.09), spread:FWEST (sd x1.00, shift -0.10), spread:NORTH (sd x1.00, shift -0.20), spread:WEST (sd x1.00, shift -0.18), tail:COAST (sd x1.00, shift -0.24), tail:EAST (sd x1.00, shift -0.09), tail:FWEST (sd x1.00, shift +0.41), tail:NCENT (sd x1.00, shift -0.09), tail:NORTH (sd x1.00, shift -0.03), tail:SCENT (sd x1.00, shift +0.51), tail:SOUTH (sd x1.00, shift +0.27), tail:WEST (sd x1.00, shift +0.02), skew:COAST (sd x1.00, shift +0.75), skew:NORTH (sd x1.00, shift -0.22), skew:SCENT (sd x1.00, shift -0.31), skew:SOUTH (sd x1.00, shift -0.06), skew:WEST (sd x1.00, shift +0.36).

| quantity | mean old | mean new | nested sd old | nested sd new |
|---|---|---|---|---|
| E[λ7293] | 381.9 ± 3.1 | 343.7 ± 15 | 251.5 ± 6.6 | 186 ± 11 |
| E[λ7049] | 171.1 ± 2.4 | 143 ± 12 | 195.8 ± 5.7 | 145.2 ± 9.8 |
| E[λ7337] | 230.2 ± 2.9 | 195.3 ± 15 | 240.3 ± 6.4 | 177.8 ± 11 |
| E[λ6320] | 216.7 ± 2.8 | 175.1 ± 15 | 244.6 ± 6.5 | 178.7 ± 10 |
| P(λ7293>235.42) | 0.1216 ± 0.0018 | 0.1184 ± 0.0047 | 0.08169 ± 0.0014 | 0.06724 ± 0.0054 |
| P(λ7049>38.53) | 0.1485 ± 0.0016 | 0.1288 ± 0.0099 | 0.126 ± 0.0019 | 0.09864 ± 0.0039 |
| P(λ7337>65.05) | 0.1287 ± 0.0012 | 0.1117 ± 0.0099 | 0.1151 ± 0.0018 | 0.08813 ± 0.0032 |
| P(λ6320>44.24) | 0.1388 ± 0.0018 | 0.104 ± 0.01 | 0.1188 ± 0.0018 | 0.09118 ± 0.0031 |
| P(shed) | 0.03889 ± 0.00061 | 0.03081 ± 0.0033 | 0.05185 ± 0.0014 | 0.03884 ± 0.0025 |
| E[λ_up 7293] | 381.9 ± 2.9 | 343.7 ± 16 | 251.5 ± 6.4 | 186 ± 11 |
| E[λ_dn 7293] | 381.9 ± 3.1 | 343.7 ± 16 | 251.5 ± 6.6 | 186 ± 11 |
| E[λ_up−λ_dn 7293] | 0 ± 0 | 0 ± 0 | nan ± nan | nan ± nan |
| E[(λ7293−235.42)+] | 187 ± 2.9 | 148.1 ± 16 | 249 ± 6.5 | 185.1 ± 11 |
| E[(λ7049−38.53)+] | 136.5 ± 2.3 | 108.6 ± 12 | 195 ± 5.6 | 144.5 ± 9.6 |
| E[(λ7337−65.05)+] | 173.6 ± 2.9 | 138.2 ± 15 | 239.8 ± 6.7 | 177.8 ± 11 |
| E[(λ6320−44.24)+] | 181.4 ± 2.7 | 140.2 ± 15 | 243.1 ± 6.1 | 177.5 ± 9.7 |
| T(λ7293>235.42) | 1718 ± 27 | 1552 ± 1.4e+02 | 1162 ± 20 | 1054 ± 43 |
| T(λ7049>38.53) | 701.4 ± 6.8 | 676.3 ± 45 | 394.1 ± 6.6 | 367.5 ± 14 |
| T(λ7337>65.05) | 1067 ± 11 | 1016 ± 49 | 529.2 ± 9.4 | 482.6 ± 23 |
| T(λ6320>44.24) | 1164 ± 16 | 1224 ± 45 | 693.2 ± 11 | 586.6 ± 43 |

