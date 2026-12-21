# Effect of correlated parameter-group errors on the linear interval (NY, Texas2k)

Linear (delta-method) sd B of each statistic from the four per-zone groups b (zone-sd units), log s, 1/nu, g (rho, nug not included), combined independently (B_ind, as results/<case>_nested/<tag>/delta.parquet pooled over those groups) and with the measured same-zone correlation matrix of the tracking errors (B_corr, var = g^T D C D g; 1/nu - g set to 0, between-zone cross terms 0). The groups are per zone, so r is applied within each zone only. Source of r: results/{nyiso,ercot}_cross_tracking/corr.parquet (primary noise method, target ii, zones pooled). Runs: results/ny_nested/mixbus_T_B2000_ml, results/texas2k_nested/mixbus_T_B2000_ml (the summer 16-19 correlation fit, n = 100000 theta0 samples, no new OPF solves). B^2 debiased for gradient noise in both forms.
se: bootstrap over samples (gradients) and r ~ N(r, se) jointly; se_g, se_r each alone. 'cross share' = 2 r_ab sum_z sd sd g g / B_ind^2 of the pair (plug-in), the dominant pair is the one with the largest |share|.

## ny (scores reproduce delta.parquet to 3.2e-12; r matrix PSD: True)

r (target ii): {'bias|log_s': 0.048, 'bias|inv_nu': -0.203, 'log_s|inv_nu': -0.458, 'bias|g': -0.045, 'log_s|g': -0.135}

| statistic | B_ind | B_corr | ratio ± se | se_g | se_r | dominant pair | cross share of dominant |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 19.58 | 18.96 | 0.968 ± 0.025 | 0.018 | 0.018 | log_s|inv_nu | -0.046 |
| E[λ1493] | 19.54 | 18.93 | 0.969 ± 0.025 | 0.018 | 0.018 | log_s|inv_nu | -0.045 |
| E[λ651] | 19.63 | 18.99 | 0.967 ± 0.025 | 0.018 | 0.019 | log_s|inv_nu | -0.047 |
| E[λ818] | 18.15 | 17.81 | 0.981 ± 0.021 | 0.015 | 0.017 | log_s|inv_nu | -0.031 |
| P(λ1486>c) | 0.05182 | 0.05155 | 0.995 ± 0.019 | 0.011 | 0.017 | bias|log_s | +0.021 |
| P(λ1493>c) | 0.05726 | 0.05733 | 1.001 ± 0.019 | 0.010 | 0.017 | bias|log_s | +0.021 |
| P(λ651>c) | 0.05095 | 0.05064 | 0.994 ± 0.020 | 0.012 | 0.017 | bias|log_s | +0.020 |
| P(λ818>c) | 0.05641 | 0.05623 | 0.997 ± 0.015 | 0.009 | 0.013 | bias|log_s | +0.016 |
| P(shed) | 0.0007285 | 0.0004035 | 0.554 ± 0.168 | 0.152 | 0.131 | log_s|inv_nu | -0.736 |
| excess1486 | 19.58 | 18.96 | 0.968 ± 0.025 | 0.018 | 0.018 | log_s|inv_nu | -0.046 |
| excess1493 | 19.53 | 18.92 | 0.969 ± 0.025 | 0.018 | 0.018 | log_s|inv_nu | -0.045 |
| excess651 | 19.63 | 18.99 | 0.967 ± 0.025 | 0.018 | 0.018 | log_s|inv_nu | -0.047 |
| excess818 | 17.81 | 17.46 | 0.980 ± 0.022 | 0.016 | 0.017 | log_s|inv_nu | -0.032 |
| T1486 | 81.2 | 74.44 | 0.917 ± 0.041 | 0.034 | 0.018 | log_s|inv_nu | -0.126 |
| T1493 | 72.32 | 67.04 | 0.927 ± 0.048 | 0.038 | 0.022 | log_s|inv_nu | -0.095 |
| T651 | 81.95 | 75.14 | 0.917 ± 0.041 | 0.034 | 0.018 | log_s|inv_nu | -0.124 |
| T818 | 69.38 | 65.04 | 0.937 ± 0.054 | 0.044 | 0.035 | log_s|inv_nu | -0.095 |
