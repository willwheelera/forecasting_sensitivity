# Effect of correlated parameter-group errors on the linear interval (NY, Texas2k)

Linear (delta-method) sd B of each statistic from the four per-zone groups b (zone-sd units), log s, 1/nu, g (rho, nug not included), combined independently (B_ind, as results/<case>_nested/nested_all_T/delta.parquet pooled over those groups) and with the measured same-zone correlation matrix of the tracking errors (B_corr, var = g^T D C D g; 1/nu - g set to 0, between-zone cross terms 0). The groups are per zone, so r is applied within each zone only. Source of r: results/{nyiso,ercot}_cross_tracking/corr.parquet (primary noise method, target ii, zones pooled). Runs: results/{ny,texas2k}_nested/nested_all_T (the summer 16-19 correlation fit, n = 100000 theta0 samples, no new OPF solves). B^2 debiased for gradient noise in both forms.
se: bootstrap over samples (gradients) and r ~ N(r, se) jointly; se_g, se_r each alone. 'cross share' = 2 r_ab sum_z sd sd g g / B_ind^2 of the pair (plug-in), the dominant pair is the one with the largest |share|.

## ny (scores reproduce delta.parquet to 2.3e-10; r matrix PSD: True)

r (target ii): {'bias|log_s': 0.048, 'bias|inv_nu': -0.203, 'log_s|inv_nu': -0.458, 'bias|g': -0.045, 'log_s|g': -0.135}

| statistic | B_ind | B_corr | ratio ± se | se_g | se_r | dominant pair | cross share of dominant |
|---|---|---|---|---|---|---|---|
| E[λ1486] | 2.278 | 1.79 | 0.786 ± 0.088 | 0.083 | 0.051 | log_s|inv_nu | -0.330 |
| E[λ1493] | 2.114 | 1.665 | 0.788 ± 0.088 | 0.082 | 0.050 | log_s|inv_nu | -0.328 |
| P(λ1486>c) | 0.04109 | 0.03983 | 0.969 ± 0.014 | 0.009 | 0.010 | log_s|inv_nu | -0.024 |
| P(λ1493>c) | 0.05665 | 0.0565 | 0.997 ± 0.021 | 0.009 | 0.021 | bias|log_s | +0.026 |
| P(shed) | 0.0006637 | 0.0003673 | 0.553 ± 0.160 | 0.155 | 0.117 | log_s|inv_nu | -0.767 |
| excess1486 | 2.281 | 1.795 | 0.787 ± 0.088 | 0.083 | 0.050 | log_s|inv_nu | -0.330 |
| excess1493 | 2.114 | 1.663 | 0.787 ± 0.088 | 0.083 | 0.050 | log_s|inv_nu | -0.330 |
| T1486 | 20.58 | 16.73 | 0.813 ± 0.085 | 0.085 | 0.036 | log_s|inv_nu | -0.330 |
| T1493 | 12.17 | 6.992 | 0.575 ± 0.145 | 0.158 | 0.114 | log_s|inv_nu | -0.785 |

## texas2k (scores reproduce delta.parquet to 4.7e-12; r matrix PSD: True)

r (target ii): {'bias|log_s': 0.209, 'bias|inv_nu': 0.101, 'log_s|inv_nu': -0.376, 'bias|g': -0.014, 'log_s|g': -0.218}

| statistic | B_ind | B_corr | ratio ± se | se_g | se_r | dominant pair | cross share of dominant |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 186.1 | 194.7 | 1.047 ± 0.037 | 0.008 | 0.038 | bias|log_s | +0.120 |
| E[λ7049] | 87.83 | 91.89 | 1.046 ± 0.037 | 0.008 | 0.038 | bias|log_s | +0.119 |
| P(λ7293>c) | 0.04867 | 0.04893 | 1.005 ± 0.027 | 0.017 | 0.019 | log_s|g | -0.043 |
| P(λ7049>c) | 0.1097 | 0.1138 | 1.038 ± 0.029 | 0.004 | 0.030 | bias|log_s | +0.095 |
| P(shed) | 0.02468 | 0.02577 | 1.044 ± 0.039 | 0.009 | 0.040 | bias|log_s | +0.122 |
| excess7293 | 183.9 | 192.5 | 1.047 ± 0.037 | 0.008 | 0.038 | bias|log_s | +0.120 |
| excess7049 | 86.86 | 90.9 | 1.046 ± 0.037 | 0.008 | 0.038 | bias|log_s | +0.120 |
| T7293 | 1473 | 1535 | 1.043 ± 0.033 | 0.009 | 0.032 | bias|log_s | +0.101 |
| T7049 | 325.9 | 344.5 | 1.057 ± 0.058 | 0.034 | 0.052 | bias|log_s | +0.154 |
