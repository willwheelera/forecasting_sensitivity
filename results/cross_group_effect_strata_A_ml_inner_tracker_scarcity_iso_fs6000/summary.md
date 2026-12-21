# Effect of correlated parameter-group errors on the linear interval (NY, Texas2k)

Linear (delta-method) sd B of each statistic from the four per-zone groups b (zone-sd units), log s, 1/nu, g (rho, nug not included), combined independently (B_ind, as results/<case>_nested/<tag>/delta.parquet pooled over those groups) and with the measured same-zone correlation matrix of the tracking errors (B_corr, var = g^T D C D g; 1/nu - g set to 0, between-zone cross terms 0). The groups are per zone, so r is applied within each zone only. Source of r: results/{nyiso,ercot}_cross_tracking/corr.parquet (primary noise method, target ii, zones pooled). Runs: results/ny_nested/mixbus_T_B2000_ml, results/texas2k_nested/mixbus_T_B2000_ml (the summer 16-19 correlation fit, n = 100000 theta0 samples, no new OPF solves). B^2 debiased for gradient noise in both forms.
se: bootstrap over samples (gradients) and r ~ N(r, se) jointly; se_g, se_r each alone. 'cross share' = 2 r_ab sum_z sd sd g g / B_ind^2 of the pair (plug-in), the dominant pair is the one with the largest |share|.

## texas2k (scores reproduce delta.parquet to 3.2e-12; r matrix PSD: True)

r (target ii): {'bias|log_s': 0.209, 'bias|inv_nu': 0.101, 'log_s|inv_nu': -0.376, 'bias|g': -0.014, 'log_s|g': -0.218}

| statistic | B_ind | B_corr | ratio ± se | se_g | se_r | dominant pair | cross share of dominant |
|---|---|---|---|---|---|---|---|
| E[λ7293] | 7.615 | 8.046 | 1.057 ± 0.051 | 0.024 | 0.046 | bias|log_s | +0.123 |
| E[λ7049] | 6.184 | 6.529 | 1.056 ± 0.046 | 0.020 | 0.042 | bias|log_s | +0.130 |
| E[λ7337] | 6.163 | 6.46 | 1.048 ± 0.043 | 0.019 | 0.038 | bias|log_s | +0.116 |
| E[λ6320] | 8.499 | 8.98 | 1.057 ± 0.040 | 0.013 | 0.039 | bias|log_s | +0.123 |
| P(λ7293>c) | 0.04209 | 0.04335 | 1.030 ± 0.038 | 0.019 | 0.033 | log_s|inv_nu | +0.123 |
| P(λ7049>c) | 0.09395 | 0.0982 | 1.045 ± 0.036 | 0.004 | 0.039 | bias|log_s | +0.113 |
| P(λ7337>c) | 0.09736 | 0.1002 | 1.030 ± 0.023 | 0.005 | 0.023 | bias|log_s | +0.071 |
| P(λ6320>c) | 0.1047 | 0.1109 | 1.060 ± 0.039 | 0.003 | 0.041 | bias|log_s | +0.132 |
| P(shed) | 0.000165 | 0.0002097 | 1.271 ± 0.530 | 0.430 | 0.450 | log_s|g | -1.618 |
| excess7293 | 6.941 | 7.369 | 1.062 ± 0.050 | 0.022 | 0.046 | bias|log_s | +0.138 |
| excess7049 | 5.558 | 5.911 | 1.064 ± 0.053 | 0.026 | 0.048 | bias|log_s | +0.146 |
| excess7337 | 5.314 | 5.653 | 1.064 ± 0.053 | 0.026 | 0.047 | bias|log_s | +0.144 |
| excess6320 | 7.267 | 7.727 | 1.063 ± 0.045 | 0.018 | 0.043 | bias|log_s | +0.135 |
| T7293 | 58.89 | 61.96 | 1.052 ± 0.046 | 0.024 | 0.039 | bias|log_s | +0.124 |
| T7049 | 25.49 | 28.99 | 1.137 ± 0.148 | 0.116 | 0.092 | bias|log_s | +0.314 |
| T7337 | 27.2 | 30.26 | 1.113 ± 0.101 | 0.075 | 0.078 | bias|log_s | +0.245 |
| T6320 | 34.96 | 38.84 | 1.111 ± 0.085 | 0.063 | 0.067 | bias|log_s | +0.222 |
