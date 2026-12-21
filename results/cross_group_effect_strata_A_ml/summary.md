# Effect of correlated parameter-group errors on the linear interval (NY, Texas2k)

Linear (delta-method) sd B of each statistic from the four per-zone groups b (zone-sd units), log s, 1/nu, g (rho, nug not included), combined independently (B_ind, as results/<case>_nested/<tag>/delta.parquet pooled over those groups) and with the measured same-zone correlation matrix of the tracking errors (B_corr, var = g^T D C D g; 1/nu - g set to 0, between-zone cross terms 0). The groups are per zone, so r is applied within each zone only. Source of r: results/{nyiso,ercot}_cross_tracking/corr.parquet (primary noise method, target ii, zones pooled). Runs: results/ny_nested/mixbus_T_B2000_ml, results/texas2k_nested/mixbus_T_B2000_ml (the summer 16-19 correlation fit, n = 100000 theta0 samples, no new OPF solves). B^2 debiased for gradient noise in both forms.
se: bootstrap over samples (gradients) and r ~ N(r, se) jointly; se_g, se_r each alone. 'cross share' = 2 r_ab sum_z sd sd g g / B_ind^2 of the pair (plug-in), the dominant pair is the one with the largest |share|.

## ny (scores reproduce delta.parquet to 5.7e-13; r matrix PSD: True)

r (target ii): {'bias|log_s': 0.048, 'bias|inv_nu': -0.203, 'log_s|inv_nu': -0.458, 'bias|g': -0.045, 'log_s|g': -0.135}

| statistic | B_ind | B_corr | ratio ± se | se_g | se_r | dominant pair | cross share of dominant |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 2.523 | 1.822 | 0.722 ± 0.077 | 0.075 | 0.058 | log_s|inv_nu | -0.414 |
| E[λ1493] | 2.441 | 1.754 | 0.719 ± 0.078 | 0.078 | 0.059 | log_s|inv_nu | -0.423 |
| E[λ651] | 2.587 | 1.877 | 0.726 ± 0.077 | 0.072 | 0.058 | log_s|inv_nu | -0.406 |
| E[λ818] | 0.4549 | 0.4438 | 0.976 ± 0.018 | 0.014 | 0.011 | log_s|inv_nu | -0.036 |
| P(λ1486>c) | 0.04029 | 0.03914 | 0.972 ± 0.014 | 0.008 | 0.010 | log_s|inv_nu | -0.021 |
| P(λ1493>c) | 0.05721 | 0.05723 | 1.000 ± 0.020 | 0.008 | 0.020 | bias|log_s | +0.025 |
| P(λ651>c) | 0.0437 | 0.04293 | 0.982 ± 0.013 | 0.006 | 0.012 | bias|log_s | -0.011 |
| P(λ818>c) | 0.05705 | 0.05669 | 0.994 ± 0.018 | 0.012 | 0.015 | bias|log_s | +0.019 |
| P(shed) | 0.0007459 | 0.0002654 | 0.356 ± 0.176 | 0.160 | 0.201 | log_s|inv_nu | -0.889 |
| excess1486 | 2.526 | 1.828 | 0.724 ± 0.077 | 0.074 | 0.058 | log_s|inv_nu | -0.413 |
| excess1493 | 2.441 | 1.752 | 0.718 ± 0.078 | 0.078 | 0.059 | log_s|inv_nu | -0.424 |
| excess651 | 2.594 | 1.891 | 0.729 ± 0.076 | 0.071 | 0.057 | log_s|inv_nu | -0.404 |
| excess818 | 0.08425 | 0.08291 | 0.984 ± 0.021 | 0.016 | 0.016 | log_s|inv_nu | -0.027 |
| T1486 | 23.49 | 18.14 | 0.772 ± 0.069 | 0.072 | 0.043 | log_s|inv_nu | -0.391 |
| T1493 | 16.55 | 10.58 | 0.639 ± 0.138 | 0.119 | 0.093 | log_s|inv_nu | -0.694 |
| T651 | 29.13 | 23.69 | 0.813 ± 0.062 | 0.056 | 0.035 | log_s|inv_nu | -0.313 |
| T818 | 0.1982 | 0.1925 | 0.971 ± 0.033 | 0.029 | 0.013 | log_s|inv_nu | -0.030 |

## texas2k (scores reproduce delta.parquet to 1.0e-14; r matrix PSD: True)

r (target ii): {'bias|log_s': 0.209, 'bias|inv_nu': 0.101, 'log_s|inv_nu': -0.376, 'bias|g': -0.014, 'log_s|g': -0.218}

| statistic | B_ind | B_corr | ratio ± se | se_g | se_r | dominant pair | cross share of dominant |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 140.8 | 147.4 | 1.047 ± 0.038 | 0.007 | 0.040 | bias|log_s | +0.116 |
| E[λ7049] | 102.7 | 107.6 | 1.048 ± 0.039 | 0.007 | 0.041 | bias|log_s | +0.118 |
| E[λ7337] | 131.2 | 137.4 | 1.047 ± 0.038 | 0.007 | 0.041 | bias|log_s | +0.117 |
| E[λ6320] | 137.5 | 144 | 1.047 ± 0.037 | 0.006 | 0.039 | bias|log_s | +0.115 |
| P(λ7293>c) | 0.0541 | 0.05561 | 1.028 ± 0.027 | 0.012 | 0.025 | log_s|inv_nu | +0.061 |
| P(λ7049>c) | 0.109 | 0.1135 | 1.041 ± 0.032 | 0.003 | 0.034 | bias|log_s | +0.102 |
| P(λ7337>c) | 0.1048 | 0.1089 | 1.038 ± 0.029 | 0.004 | 0.030 | bias|log_s | +0.092 |
| P(λ6320>c) | 0.1045 | 0.1103 | 1.055 ± 0.036 | 0.003 | 0.038 | bias|log_s | +0.122 |
| P(shed) | 0.02857 | 0.02992 | 1.047 ± 0.038 | 0.007 | 0.040 | bias|log_s | +0.117 |
| excess7293 | 138.5 | 145.1 | 1.047 ± 0.038 | 0.007 | 0.040 | bias|log_s | +0.116 |
| excess7049 | 101.7 | 106.6 | 1.048 ± 0.039 | 0.007 | 0.041 | bias|log_s | +0.118 |
| excess7337 | 130.5 | 136.6 | 1.047 ± 0.038 | 0.007 | 0.041 | bias|log_s | +0.118 |
| excess6320 | 135.9 | 142.4 | 1.048 ± 0.037 | 0.006 | 0.039 | bias|log_s | +0.116 |
| T7293 | 1025 | 1068 | 1.042 ± 0.033 | 0.008 | 0.034 | bias|log_s | +0.103 |
| T7049 | 354.2 | 372.8 | 1.053 ± 0.056 | 0.031 | 0.054 | bias|log_s | +0.141 |
| T7337 | 480.3 | 501.3 | 1.044 ± 0.058 | 0.032 | 0.057 | bias|log_s | +0.135 |
| T6320 | 730 | 777.7 | 1.065 ± 0.054 | 0.016 | 0.057 | bias|log_s | +0.163 |
