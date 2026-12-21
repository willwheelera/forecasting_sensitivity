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
