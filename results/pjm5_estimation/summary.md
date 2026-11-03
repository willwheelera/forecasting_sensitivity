# Price risk under estimation error (PJM 5-bus)

Gradients from results/pjm5_risk (every saved block). Each parameter's reference size is its maximum-likelihood standard error from n days of errors, sqrt((I^-1)_jj / n), I the Fisher information of one day's error (262144 samples of the model's scores). Main tables at n = 90; every entry scales as 1/sqrt(n).

## How to read this

- **Reference sizes**: the standard error of each fitted parameter, in its own units: MW for a bias, log units for the spread (0.1 is about 10%), correlation units for rho, degrees of freedom for nu.
- **Contribution of a parameter** to a quantity Q: |dQ/dtheta_j| x its reference size, in Q's units ($/MWh for E, excess and CVaR; probability for P(>c)): how much Q moves under a change in that parameter as large as its estimation error.
- **total**: sqrt(g^T I^-1 g / n), the sd of Q when every parameter is estimated together (the parameters' estimates are correlated, so it is not the sum of the contributions). **rel**: total / |Q|.
- **bias 0.67 sd**: change in Q from a bias of 0.67 sd at every uncertain bus together, the size seen in real day-ahead load forecasts (hodge2013), against which estimation error is small.
- Derivatives come with Monte Carlo standard errors (results/pjm5_risk/summary.md); contributions of a few percent of the total are within that noise.

## Reference sizes: estimation standard errors of the parameters

| dim | model | n = 30 | n = 90 | n = 365 |
|---|---|---|---|---|
| 1 | Gaussian, rho 0 | bias_B 6.56, log_s 0.129 | bias_B 3.79, log_s 0.0742 | bias_B 1.88, log_s 0.0369 |
| 1 | t4, rho 0 | bias_B 5.49, log_s 0.283, nu 3 | bias_B 3.17, log_s 0.163, nu 1.73 | bias_B 1.58, log_s 0.0811, nu 0.861 |
| 2 | Gaussian, rho 0 | bias_B 6.57, bias_D 4.02, log_s 0.0912, rho 0.182 | bias_B 3.79, bias_D 2.32, log_s 0.0527, rho 0.105 | bias_B 1.88, bias_D 1.15, log_s 0.0262, rho 0.0522 |
| 2 | Gaussian, rho 0.5 | bias_B 6.57, bias_D 4.02, log_s 0.102, rho 0.137 | bias_B 3.79, bias_D 2.32, log_s 0.0588, rho 0.079 | bias_B 1.88, bias_D 1.15, log_s 0.0292, rho 0.0392 |
| 2 | Gaussian, rho 0.9 | bias_B 6.55, bias_D 4.01, log_s 0.122, rho 0.0345 | bias_B 3.78, bias_D 2.31, log_s 0.0706, rho 0.0199 | bias_B 1.88, bias_D 1.15, log_s 0.035, rho 0.00989 |
| 2 | t4, rho 0 | bias_B 5.5, bias_D 3.36, log_s 0.203, rho 0.183, nu 2.16 | bias_B 3.18, bias_D 1.94, log_s 0.117, rho 0.106, nu 1.25 | bias_B 1.58, bias_D 0.964, log_s 0.0583, rho 0.0526, nu 0.621 |
| 2 | t4, rho 0.5 | bias_B 5.4, bias_D 3.3, log_s 0.213, rho 0.137, nu 2.08 | bias_B 3.12, bias_D 1.91, log_s 0.123, rho 0.0789, nu 1.2 | bias_B 1.55, bias_D 0.947, log_s 0.061, rho 0.0392, nu 0.598 |
| 2 | t4, rho 0.9 | bias_B 5.18, bias_D 3.16, log_s 0.245, rho 0.0347, nu 2.05 | bias_B 2.99, bias_D 1.83, log_s 0.141, rho 0.02, nu 1.18 | bias_B 1.48, bias_D 0.907, log_s 0.0703, rho 0.00994, nu 0.587 |
| 2 | t4 elliptical, rho 0 | bias_B 5.36, bias_D 3.28, log_s 0.222, rho 0.21, nu 2.18 | bias_B 3.1, bias_D 1.89, log_s 0.128, rho 0.121, nu 1.26 | bias_B 1.54, bias_D 0.939, log_s 0.0637, rho 0.0603, nu 0.625 |
| 3 | Gaussian, rho 0 | bias_B 6.58, bias_C 4.01, bias_D 4.02, log_s 0.0746, rho 0.105 | bias_B 3.8, bias_C 2.32, bias_D 2.32, log_s 0.0431, rho 0.0608 | bias_B 1.89, bias_C 1.15, bias_D 1.15, log_s 0.0214, rho 0.0302 |
| 3 | Gaussian, rho 0.5 | bias_B 6.56, bias_C 4.01, bias_D 4.02, log_s 0.0912, rho 0.105 | bias_B 3.79, bias_C 2.32, bias_D 2.32, log_s 0.0527, rho 0.0609 | bias_B 1.88, bias_C 1.15, bias_D 1.15, log_s 0.0262, rho 0.0302 |
| 3 | Gaussian, rho 0.9 | bias_B 6.57, bias_C 4.02, bias_D 4.02, log_s 0.12, rho 0.0294 | bias_B 3.79, bias_C 2.32, bias_D 2.32, log_s 0.0691, rho 0.017 | bias_B 1.88, bias_C 1.15, bias_D 1.15, log_s 0.0343, rho 0.00843 |
| 3 | t4, rho 0 | bias_B 5.49, bias_C 3.36, bias_D 3.36, log_s 0.163, rho 0.105, nu 1.74 | bias_B 3.17, bias_C 1.94, bias_D 1.94, log_s 0.0941, rho 0.0604, nu 1 | bias_B 1.57, bias_C 0.963, bias_D 0.962, log_s 0.0467, rho 0.03, nu 0.499 |
| 3 | t4, rho 0.5 | bias_B 5.32, bias_C 3.25, bias_D 3.25, log_s 0.189, rho 0.106, nu 1.73 | bias_B 3.07, bias_C 1.87, bias_D 1.87, log_s 0.109, rho 0.061, nu 1 | bias_B 1.53, bias_C 0.931, bias_D 0.931, log_s 0.0541, rho 0.0303, nu 0.496 |
| 3 | t4, rho 0.9 | bias_B 4.92, bias_C 3, bias_D 3, log_s 0.234, rho 0.0296, nu 1.72 | bias_B 2.84, bias_C 1.73, bias_D 1.73, log_s 0.135, rho 0.0171, nu 0.994 | bias_B 1.41, bias_C 0.861, bias_D 0.861, log_s 0.0672, rho 0.00849, nu 0.494 |
| 3 | t4 elliptical, rho 0 | bias_B 5.27, bias_C 3.22, bias_D 3.22, log_s 0.2, rho 0.12, nu 1.85 | bias_B 3.05, bias_C 1.86, bias_D 1.86, log_s 0.115, rho 0.0691, nu 1.07 | bias_B 1.51, bias_C 0.923, bias_D 0.922, log_s 0.0572, rho 0.0343, nu 0.53 |

## 1-D, n = 90: contributions in the units of each quantity

| model | quantity | value | total | rel | bias_B | log_s | nu | largest | bias 0.67 sd |
|---|---|---|---|---|---|---|---|---|
| Gaussian, rho 0 | E | 23.6 | 0.26 | 1.1% | 0.26 | 0.043 |  | bias_B | 1.6 |
| Gaussian, rho 0 | P(>25) | 0.1613 | 0.031 | 19.4% | 0.026 | 0.018 |  | bias_B | 0.16 |
| Gaussian, rho 0 | P(>30) | 3.702e-05 | 4.9e-05 | 131.0% | 1.6e-05 | 4.6e-05 |  | log_s | 0.0001 |
| Gaussian, rho 0 | P(>35) | 0 | 0 | nan% | 0 | 0 |  |  | 0 |
| Gaussian, rho 0 | excess>25 | 0.5133 | 0.1 | 19.5% | 0.082 | 0.057 |  | bias_B | 0.52 |
| Gaussian, rho 0 | excess>30 | 0.0001298 | 0.00017 | 131.0% | 5.7e-05 | 0.00016 |  | log_s | 0.00036 |
| Gaussian, rho 0 | excess>35 | 0 | 0 | nan% | 0 | 0 |  |  | 0 |
| Gaussian, rho 0 | CVaR0.9 | 28.18 | 0.0028 | 0.0% | 0.00095 | 0.0026 |  | log_s | 0.0061 |
| Gaussian, rho 0 | CVaR0.99 | 28.2 | 0.028 | 0.1% | 0.0095 | 0.026 |  | log_s | 0.061 |
| t4, rho 0 | E | 23.61 | 0.17 | 0.7% | 0.17 | 0.029 | 0.056 | bias_B | 1.3 |
| t4, rho 0 | P(>25) | 0.1172 | 0.026 | 22.1% | 0.017 | 0.032 | 0.027 | log_s | 0.13 |
| t4, rho 0 | P(>30) | 0.002564 | 0.0027 | 103.7% | 0.00021 | 0.0015 | 0.0013 | log_s | 0.0016 |
| t4, rho 0 | P(>35) | 3.221e-05 | 9e-05 | 278.1% | 9.1e-07 | 2.1e-05 | 7.2e-05 | nu | 6.9e-06 |
| t4, rho 0 | excess>25 | 0.406 | 0.11 | 27.6% | 0.057 | 0.12 | 0.033 | log_s | 0.43 |
| t4, rho 0 | excess>30 | 0.02825 | 0.066 | 234.9% | 0.0012 | 0.018 | 0.051 | nu | 0.0092 |
| t4, rho 0 | excess>35 | 0.01921 | 0.057 | 297.2% | 0.00049 | 0.012 | 0.047 | nu | 0.0037 |
| t4, rho 0 | CVaR0.9 | 28.51 | 0.71 | 2.5% | 0.016 | 0.21 | 0.54 | nu | 0.12 |
| t4, rho 0 | CVaR0.99 | 31.49 | 7.1 | 22.6% | 0.16 | 2.1 | 5.4 | nu | 1.2 |

## 2-D, n = 90: contributions in the units of each quantity

| model | quantity | value | total | rel | bias_B | bias_D | log_s | rho | nu | largest | bias 0.67 sd |
|---|---|---|---|---|---|---|---|---|---|---|
| Gaussian, rho 0 | E | 22.62 | 0.37 | 1.6% | 0.29 | 0.2 | 0.024 | 0.12 |  | bias_B | 3.1 |
| Gaussian, rho 0 | P(>25) | 0.1602 | 0.029 | 17.8% | 0.026 | 0.00026 | 0.012 | 0.00028 |  | bias_B | 0.16 |
| Gaussian, rho 0 | P(>30) | 0.01189 | 0.0059 | 49.4% | 0.0023 | 0.0022 | 0.0031 | 0.0038 |  | rho | 0.00095 |
| Gaussian, rho 0 | P(>35) | 0 | 0 | nan% | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0 | excess>25 | 0.574 | 0.11 | 19.5% | 0.094 | 0.011 | 0.056 | 0.02 |  | bias_B | 0.53 |
| Gaussian, rho 0 | excess>30 | 0.0417 | 0.021 | 49.4% | 0.0081 | 0.0076 | 0.011 | 0.013 |  | rho | 0.0033 |
| Gaussian, rho 0 | excess>35 | 0 | 0 | nan% | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0 | CVaR0.9 | 28.83 | 0.32 | 1.1% | 0.13 | 0.12 | 0.17 | 0.21 |  | rho | 0.054 |
| Gaussian, rho 0 | CVaR0.99 | 33.51 | 0 | 0.0% | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.5 | E | 22.18 | 0.4 | 1.8% | 0.26 | 0.19 | 0.04 | 0.05 |  | bias_B | 2.9 |
| Gaussian, rho 0.5 | P(>25) | 0.1612 | 0.029 | 18.2% | 0.026 | 4.2e-05 | 0.014 | 7.8e-05 |  | bias_B | 0.16 |
| Gaussian, rho 0.5 | P(>30) | 0.00078 | 0.00064 | 81.9% | 0.00027 | 0.00027 | 0.00042 | 0.00063 |  | rho | 1.4e-06 |
| Gaussian, rho 0.5 | P(>35) | 0 | 0 | nan% | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.5 | excess>25 | 0.5171 | 0.094 | 18.3% | 0.083 | 0.0013 | 0.047 | 0.0032 |  | bias_B | 0.52 |
| Gaussian, rho 0.5 | excess>30 | 0.002735 | 0.0022 | 81.9% | 0.00095 | 0.00095 | 0.0015 | 0.0022 |  | rho | 5e-06 |
| Gaussian, rho 0.5 | excess>35 | 0 | 0 | nan% | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.5 | CVaR0.9 | 28.22 | 0.035 | 0.1% | 0.015 | 0.015 | 0.023 | 0.034 |  | rho | 0.00029 |
| Gaussian, rho 0.5 | CVaR0.99 | 28.61 | 0.35 | 1.2% | 0.15 | 0.15 | 0.23 | 0.34 |  | rho | 0.0029 |
| Gaussian, rho 0.9 | E | 21.98 | 0.42 | 1.9% | 0.25 | 0.18 | 0.044 | 0.0087 |  | bias_B | 2.7 |
| Gaussian, rho 0.9 | P(>25) | 0.1612 | 0.031 | 19.1% | 0.026 | 7.8e-06 | 0.017 | 3.6e-06 |  | bias_B | 0.16 |
| Gaussian, rho 0.9 | P(>30) | 1.818e-11 | 5.8e-11 | 318.7% | 2.8e-11 | 2.8e-11 | 5.2e-11 | 7.6e-11 |  | rho | 2.9e-12 |
| Gaussian, rho 0.9 | P(>35) | 0 | 0 | nan% | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.9 | excess>25 | 0.513 | 0.098 | 19.1% | 0.082 | 2.5e-05 | 0.054 | 1.1e-05 |  | bias_B | 0.52 |
| Gaussian, rho 0.9 | excess>30 | 6.375e-11 | 2e-10 | 318.7% | 9.7e-11 | 9.9e-11 | 1.8e-10 | 2.7e-10 |  | rho | 1e-11 |
| Gaussian, rho 0.9 | excess>35 | 0 | 0 | nan% | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.9 | CVaR0.9 | 28.18 | 4.8e-09 | 0.0% | 2.4e-09 | 2.4e-09 | 4.4e-09 | 6.3e-09 |  | rho | 2.2e-10 |
| Gaussian, rho 0.9 | CVaR0.99 | 28.18 | 4.8e-08 | 0.0% | 2.4e-08 | 2.4e-08 | 4.4e-08 | 6.3e-08 |  | rho | 2.2e-09 |
| t4, rho 0 | E | 22.72 | 0.29 | 1.3% | 0.21 | 0.16 | 0.082 | 0.1 | 0.1 | bias_B | 2.9 |
| t4, rho 0 | P(>25) | 0.1162 | 0.022 | 18.7% | 0.017 | 0.00015 | 0.022 | 0.00036 | 0.019 | log_s | 0.13 |
| t4, rho 0 | P(>30) | 0.00902 | 0.0043 | 48.2% | 0.0011 | 0.0011 | 0.0041 | 0.0027 | 0.0014 | log_s | 0.00048 |
| t4, rho 0 | P(>35) | 3.322e-05 | 6.9e-05 | 207.4% | 9.1e-07 | 1.7e-07 | 1.5e-05 | 8.2e-07 | 5.6e-05 | nu | 8.2e-06 |
| t4, rho 0 | excess>25 | 0.4387 | 0.1 | 22.9% | 0.061 | 0.0053 | 0.1 | 0.013 | 0.033 | log_s | 0.42 |
| t4, rho 0 | excess>30 | 0.05206 | 0.054 | 103.7% | 0.0045 | 0.0037 | 0.024 | 0.0089 | 0.032 | nu | 0.0061 |
| t4, rho 0 | excess>35 | 0.02038 | 0.045 | 219.2% | 0.0005 | 8.1e-05 | 0.0095 | 0.00043 | 0.037 | nu | 0.0044 |
| t4, rho 0 | CVaR0.9 | 28.87 | 0.6 | 2.1% | 0.067 | 0.057 | 0.31 | 0.14 | 0.29 | log_s | 0.071 |
| t4, rho 0 | CVaR0.99 | 35.05 | 5.9 | 16.8% | 0.63 | 0.54 | 3 | 1.3 | 3 | log_s | 0.69 |
| t4, rho 0.5 | E | 22.37 | 0.33 | 1.5% | 0.2 | 0.16 | 0.11 | 0.039 | 0.14 | bias_B | 2.8 |
| t4, rho 0.5 | P(>25) | 0.1172 | 0.023 | 19.3% | 0.017 | 3.3e-06 | 0.024 | 1.9e-05 | 0.019 | log_s | 0.13 |
| t4, rho 0.5 | P(>30) | 0.0009928 | 0.00087 | 87.7% | 0.00013 | 0.00016 | 0.0006 | 0.00052 | 0.00032 | log_s | 0.00025 |
| t4, rho 0.5 | P(>35) | 3.882e-05 | 7.7e-05 | 198.9% | 1e-06 | 1.8e-07 | 1.9e-05 | 1.2e-06 | 6.1e-05 | nu | 9.4e-06 |
| t4, rho 0.5 | excess>25 | 0.4023 | 0.095 | 23.5% | 0.055 | 0.00076 | 0.091 | 0.0017 | 0.018 | log_s | 0.42 |
| t4, rho 0.5 | excess>30 | 0.02776 | 0.053 | 192.5% | 0.001 | 0.00044 | 0.014 | 0.00081 | 0.042 | nu | 0.0047 |
| t4, rho 0.5 | excess>35 | 0.02422 | 0.051 | 209.7% | 0.00059 | 0.00013 | 0.012 | 0.001 | 0.041 | nu | 0.0055 |
| t4, rho 0.5 | CVaR0.9 | 28.48 | 0.55 | 1.9% | 0.013 | 0.0076 | 0.15 | 0.018 | 0.42 | nu | 0.042 |
| t4, rho 0.5 | CVaR0.99 | 31.15 | 5.5 | 17.6% | 0.13 | 0.076 | 1.5 | 0.18 | 4.2 | nu | 0.42 |
| t4, rho 0.9 | E | 22.21 | 0.34 | 1.6% | 0.19 | 0.15 | 0.12 | 0.0061 | 0.16 | bias_B | 2.7 |
| t4, rho 0.9 | P(>25) | 0.1172 | 0.024 | 20.4% | 0.016 | 5.4e-06 | 0.027 | 6.3e-06 | 0.019 | log_s | 0.13 |
| t4, rho 0.9 | P(>30) | 4.992e-05 | 9.8e-05 | 195.6% | 1.6e-06 | 8.2e-07 | 2.7e-05 | 4.5e-06 | 7.7e-05 | nu | 6.1e-06 |
| t4, rho 0.9 | P(>35) | 4.404e-05 | 8.6e-05 | 195.1% | 1.1e-06 | 1.4e-07 | 2.5e-05 | 1.5e-07 | 6.5e-05 | nu | 9.9e-06 |
| t4, rho 0.9 | excess>25 | 0.405 | 0.11 | 27.5% | 0.053 | 0.00014 | 0.11 | 0.00054 | 0.01 | log_s | 0.42 |
| t4, rho 0.9 | excess>30 | 0.03201 | 0.065 | 201.9% | 0.00072 | 0.00016 | 0.018 | 0.00055 | 0.049 | nu | 0.0071 |
| t4, rho 0.9 | excess>35 | 0.03177 | 0.064 | 201.9% | 0.00071 | 0.00016 | 0.018 | 0.00057 | 0.049 | nu | 0.007 |
| t4, rho 0.9 | CVaR0.9 | 28.5 | 0.65 | 2.3% | 0.0072 | 0.0016 | 0.18 | 0.0054 | 0.49 | nu | 0.071 |
| t4, rho 0.9 | CVaR0.99 | 31.39 | 6.5 | 20.6% | 0.072 | 0.016 | 1.8 | 0.054 | 4.9 | nu | 0.71 |
| t4 elliptical, rho 0 | E | 22.88 | 0.3 | 1.3% | 0.2 | 0.15 | 0.073 | 0.13 | 0.14 | bias_B | 2.8 |
| t4 elliptical, rho 0 | P(>25) | 0.116 | 0.022 | 19.0% | 0.017 | 0.00014 | 0.024 | 0.00021 | 0.02 | log_s | 0.13 |
| t4 elliptical, rho 0 | P(>30) | 0.01301 | 0.0054 | 41.8% | 0.0013 | 0.0011 | 0.0049 | 0.0031 | 0.00098 | log_s | 0.0013 |
| t4 elliptical, rho 0 | P(>35) | 3.286e-05 | 6.9e-05 | 209.4% | 8.6e-07 | 1.5e-07 | 1.7e-05 | 2.3e-06 | 5.4e-05 | nu | 7.9e-06 |
| t4 elliptical, rho 0 | excess>25 | 0.4608 | 0.11 | 24.2% | 0.061 | 0.0054 | 0.11 | 0.014 | 0.03 | log_s | 0.43 |
| t4 elliptical, rho 0 | excess>30 | 0.06735 | 0.061 | 90.7% | 0.005 | 0.0038 | 0.028 | 0.0093 | 0.035 | nu | 0.0094 |
| t4 elliptical, rho 0 | excess>35 | 0.02167 | 0.048 | 220.0% | 0.00052 | 0.0001 | 0.011 | 0.0017 | 0.038 | nu | 0.0048 |
| t4 elliptical, rho 0 | CVaR0.9 | 29.1 | 0.69 | 2.4% | 0.074 | 0.059 | 0.37 | 0.15 | 0.33 | log_s | 0.12 |
| t4 elliptical, rho 0 | CVaR0.99 | 35.68 | 4.8 | 13.4% | 0.052 | 0.01 | 1.1 | 0.17 | 3.8 | nu | 0.48 |

## 3-D, n = 90: contributions in the units of each quantity

| model | quantity | value | total | rel | bias_B | bias_C | bias_D | log_s | rho | nu | largest | bias 0.67 sd |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Gaussian, rho 0 | E | 22.52 | 0.39 | 1.7% | 0.28 | 0.17 | 0.19 | 0.017 | 0.098 |  | bias_B | 4.1 |
| Gaussian, rho 0 | P(>25) | 0.1825 | 0.03 | 16.5% | 0.025 | 0.011 | 0.00024 | 0.01 | 0.0056 |  | bias_B | 0.24 |
| Gaussian, rho 0 | P(>30) | 0.01178 | 0.0046 | 39.4% | 0.0022 | 0.00041 | 0.0022 | 0.0025 | 0.0023 |  | log_s | 0.0028 |
| Gaussian, rho 0 | P(>35) | 0 | 0 | nan% | 0 | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0 | excess>25 | 0.6446 | 0.11 | 17.2% | 0.093 | 0.039 | 0.011 | 0.046 | 0.0052 |  | bias_B | 0.77 |
| Gaussian, rho 0 | excess>30 | 0.04129 | 0.016 | 39.4% | 0.0078 | 0.0014 | 0.0077 | 0.0088 | 0.0082 |  | log_s | 0.0097 |
| Gaussian, rho 0 | excess>35 | 0 | 0 | nan% | 0 | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0 | CVaR0.9 | 28.82 | 0.25 | 0.9% | 0.12 | 0.022 | 0.12 | 0.13 | 0.13 |  | log_s | 0.15 |
| Gaussian, rho 0 | CVaR0.99 | 33.51 | 0 | 0.0% | 0 | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.5 | E | 22.04 | 0.45 | 2.1% | 0.23 | 0.15 | 0.17 | 0.031 | 0.034 |  | bias_B | 3.5 |
| Gaussian, rho 0.5 | P(>25) | 0.2204 | 0.034 | 15.6% | 0.024 | 0.011 | 5.4e-05 | 0.012 | 0.0038 |  | bias_B | 0.22 |
| Gaussian, rho 0.5 | P(>30) | 0.0006757 | 0.00043 | 63.7% | 0.00022 | 3.4e-05 | 0.00025 | 0.00033 | 0.00043 |  | rho | 7.7e-05 |
| Gaussian, rho 0.5 | P(>35) | 0 | 0 | nan% | 0 | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.5 | excess>25 | 0.7051 | 0.11 | 15.6% | 0.078 | 0.035 | 0.0012 | 0.04 | 0.0098 |  | bias_B | 0.71 |
| Gaussian, rho 0.5 | excess>30 | 0.002369 | 0.0015 | 63.7% | 0.00078 | 0.00012 | 0.00086 | 0.0012 | 0.0015 |  | rho | 0.00027 |
| Gaussian, rho 0.5 | excess>35 | 0 | 0 | nan% | 0 | 0 | 0 | 0 | 0 |  |  | 0 |
| Gaussian, rho 0.5 | CVaR0.9 | 28.22 | 0.024 | 0.1% | 0.012 | 0.0019 | 0.014 | 0.018 | 0.024 |  | rho | 0.0044 |
| Gaussian, rho 0.5 | CVaR0.99 | 28.56 | 0.24 | 0.8% | 0.12 | 0.019 | 0.14 | 0.18 | 0.24 |  | rho | 0.044 |
| Gaussian, rho 0.9 | E | 21.87 | 0.49 | 2.2% | 0.22 | 0.14 | 0.15 | 0.044 | 0.0058 |  | bias_B | 3.2 |
| Gaussian, rho 0.9 | P(>25) | 0.2423 | 0.037 | 15.1% | 0.023 | 0.01 | 3.9e-05 | 0.015 | 0.00084 |  | bias_B | 0.21 |
| Gaussian, rho 0.9 | P(>30) | 1.162e-11 | 2.7e-11 | 235.9% | 1.7e-11 | 1.5e-12 | 1.9e-11 | 3.4e-11 | 4.2e-11 |  | rho | 1.2e-12 |
| Gaussian, rho 0.9 | P(>35) | 5.3e-17 | 2.6e-16 | 489.8% | 3.2e-17 | 1.5e-17 | 9.1e-19 | 2.4e-16 | 2.2e-17 |  | log_s | 3e-16 |
| Gaussian, rho 0.9 | excess>25 | 0.7709 | 0.12 | 15.1% | 0.074 | 0.033 | 0.00012 | 0.048 | 0.0027 |  | bias_B | 0.68 |
| Gaussian, rho 0.9 | excess>30 | 4.074e-11 | 9.6e-11 | 235.9% | 6e-11 | 5.1e-12 | 6.6e-11 | 1.2e-10 | 1.5e-10 |  | rho | 4.2e-12 |
| Gaussian, rho 0.9 | excess>35 | 2.601e-15 | 1.3e-14 | 489.8% | 1.5e-15 | 7.2e-16 | 4.5e-17 | 1.2e-14 | 1.1e-15 |  | log_s | 1.5e-14 |
| Gaussian, rho 0.9 | CVaR0.9 | 28.18 | 2.3e-09 | 0.0% | 1.5e-09 | 1.2e-10 | 1.6e-09 | 2.8e-09 | 3.5e-09 |  | rho | 8.5e-11 |
| Gaussian, rho 0.9 | CVaR0.99 | 28.18 | 2.3e-08 | 0.0% | 1.5e-08 | 1.2e-09 | 1.6e-08 | 2.8e-08 | 3.5e-08 |  | rho | 8.5e-10 |
| t4, rho 0 | E | 22.6 | 0.32 | 1.4% | 0.22 | 0.14 | 0.16 | 0.058 | 0.087 | 0.074 | bias_B | 4 |
| t4, rho 0 | P(>25) | 0.1432 | 0.024 | 17.1% | 0.019 | 0.0085 | 0.00011 | 0.02 | 0.0049 | 0.016 | log_s | 0.21 |
| t4, rho 0 | P(>30) | 0.009342 | 0.0035 | 37.3% | 0.0012 | 0.00022 | 0.0011 | 0.0034 | 0.0017 | 0.0011 | log_s | 0.002 |
| t4, rho 0 | P(>35) | 3.494e-05 | 5.9e-05 | 168.9% | 9.6e-07 | 4.9e-07 | 1.5e-07 | 1.3e-05 | 2e-06 | 4.8e-05 | nu | 1.2e-05 |
| t4, rho 0 | excess>25 | 0.5274 | 0.1 | 19.4% | 0.067 | 0.029 | 0.0056 | 0.089 | 0.0077 | 0.025 | log_s | 0.68 |
| t4, rho 0 | excess>30 | 0.05415 | 0.046 | 84.7% | 0.0046 | 0.0011 | 0.0038 | 0.02 | 0.0047 | 0.028 | nu | 0.014 |
| t4, rho 0 | excess>35 | 0.02134 | 0.038 | 179.1% | 0.00053 | 0.0003 | 6.3e-05 | 0.008 | 0.0011 | 0.031 | nu | 0.0068 |
| t4, rho 0 | CVaR0.9 | 28.9 | 0.51 | 1.8% | 0.068 | 0.015 | 0.059 | 0.26 | 0.079 | 0.26 | log_s | 0.18 |
| t4, rho 0 | CVaR0.99 | 35.31 | 5 | 14.1% | 0.64 | 0.14 | 0.56 | 2.5 | 0.74 | 2.6 | nu | 1.7 |
| t4, rho 0.5 | E | 22.18 | 0.38 | 1.7% | 0.2 | 0.13 | 0.15 | 0.068 | 0.026 | 0.11 | bias_B | 3.7 |
| t4, rho 0.5 | P(>25) | 0.1751 | 0.029 | 16.5% | 0.019 | 0.0084 | 1.4e-05 | 0.024 | 0.003 | 0.018 | log_s | 0.21 |
| t4, rho 0.5 | P(>30) | 0.001018 | 0.00072 | 70.9% | 0.00013 | 1.3e-05 | 0.00016 | 0.00054 | 0.0004 | 0.00028 | log_s | 0.00018 |
| t4, rho 0.5 | P(>35) | 6.679e-05 | 0.00011 | 161.5% | 1.9e-06 | 8.5e-07 | 2.4e-07 | 3.1e-05 | 7.2e-06 | 7.9e-05 | nu | 2.4e-05 |
| t4, rho 0.5 | excess>25 | 0.6037 | 0.13 | 21.2% | 0.061 | 0.027 | 0.00071 | 0.098 | 0.013 | 0.0036 | log_s | 0.69 |
| t4, rho 0.5 | excess>30 | 0.04499 | 0.073 | 163.2% | 0.0015 | 0.00058 | 0.00042 | 0.022 | 0.0038 | 0.054 | nu | 0.013 |
| t4, rho 0.5 | excess>35 | 0.04132 | 0.071 | 172.1% | 0.0011 | 0.00053 | 0.00015 | 0.02 | 0.0052 | 0.053 | nu | 0.014 |
| t4, rho 0.5 | CVaR0.9 | 28.65 | 0.75 | 2.6% | 0.018 | 0.006 | 0.0074 | 0.23 | 0.03 | 0.54 | nu | 0.13 |
| t4, rho 0.5 | CVaR0.99 | 32.88 | 7.5 | 22.7% | 0.18 | 0.06 | 0.074 | 2.3 | 0.3 | 5.4 | nu | 1.3 |
| t4, rho 0.9 | E | 22.1 | 0.42 | 1.9% | 0.17 | 0.11 | 0.13 | 0.048 | 8e-05 | 0.18 | nu | 3.5 |
| t4, rho 0.9 | P(>25) | 0.1912 | 0.03 | 15.9% | 0.017 | 0.0077 | 3.5e-05 | 0.029 | 0.00055 | 0.02 | log_s | 0.21 |
| t4, rho 0.9 | P(>30) | 0.0001522 | 0.00022 | 141.9% | 4.1e-06 | 1.8e-06 | 3.3e-07 | 8.2e-05 | 2.1e-06 | 0.00014 | nu | 4.7e-05 |
| t4, rho 0.9 | P(>35) | 0.0001474 | 0.00021 | 142.0% | 3.7e-06 | 1.8e-06 | 2.3e-07 | 8e-05 | 4.2e-06 | 0.00014 | nu | 4.9e-05 |
| t4, rho 0.9 | excess>25 | 0.7213 | 0.21 | 29.7% | 0.057 | 0.026 | 0.0004 | 0.15 | 0.0068 | 0.047 | log_s | 0.71 |
| t4, rho 0.9 | excess>30 | 0.1125 | 0.17 | 147.3% | 0.0025 | 0.0013 | 0.00052 | 0.062 | 0.005 | 0.11 | nu | 0.037 |
| t4, rho 0.9 | excess>35 | 0.1118 | 0.16 | 147.4% | 0.0025 | 0.0013 | 0.00052 | 0.061 | 0.005 | 0.11 | nu | 0.036 |
| t4, rho 0.9 | CVaR0.9 | 29.31 | 1.7 | 5.7% | 0.025 | 0.013 | 0.0052 | 0.62 | 0.05 | 1.1 | nu | 0.37 |
| t4, rho 0.9 | CVaR0.99 | 39.46 | 17 | 42.1% | 0.25 | 0.13 | 0.052 | 6.2 | 0.5 | 11 | nu | 3.7 |
| t4 elliptical, rho 0 | E | 22.78 | 0.32 | 1.4% | 0.2 | 0.13 | 0.15 | 0.061 | 0.1 | 0.13 | bias_B | 3.9 |
| t4 elliptical, rho 0 | P(>25) | 0.1345 | 0.024 | 17.6% | 0.017 | 0.0078 | 0.00012 | 0.023 | 0.0054 | 0.019 | log_s | 0.2 |
| t4 elliptical, rho 0 | P(>30) | 0.01293 | 0.0045 | 34.6% | 0.0012 | 0.00024 | 0.0011 | 0.0043 | 0.0019 | 0.00083 | log_s | 0.0027 |
| t4 elliptical, rho 0 | P(>35) | 4.944e-05 | 8.4e-05 | 169.2% | 1.3e-06 | 6.4e-07 | 2.2e-07 | 2.2e-05 | 7.5e-06 | 6.4e-05 | nu | 1.7e-05 |
| t4 elliptical, rho 0 | excess>25 | 0.5296 | 0.12 | 22.4% | 0.063 | 0.027 | 0.0054 | 0.11 | 0.012 | 0.019 | log_s | 0.66 |
| t4 elliptical, rho 0 | excess>30 | 0.07743 | 0.069 | 88.7% | 0.005 | 0.0012 | 0.0037 | 0.03 | 0.0016 | 0.042 | nu | 0.02 |
| t4 elliptical, rho 0 | excess>35 | 0.03202 | 0.057 | 179.1% | 0.00074 | 0.00038 | 0.00016 | 0.015 | 0.0052 | 0.044 | nu | 0.01 |
| t4 elliptical, rho 0 | CVaR0.9 | 29.2 | 0.75 | 2.6% | 0.072 | 0.017 | 0.058 | 0.38 | 0.052 | 0.4 | nu | 0.25 |
| t4 elliptical, rho 0 | CVaR0.99 | 36.72 | 5.7 | 15.7% | 0.075 | 0.038 | 0.016 | 1.5 | 0.52 | 4.5 | nu | 1 |

## Simulation check: maximum-likelihood fits to synthetic data

200 data sets of n days per model, each drawn from the model and fitted by maximum likelihood. **sim / formula**: the standard deviation of the fitted values over the reference size; 1 means the formula is right. **Q**: the same for g . (theta_hat - theta_0), against the total. **nu 5-95%**: the range of the fitted nu; **nu > 20**: the share of fits that make the errors effectively Gaussian (the likelihood is so flat there that the fit stops anywhere up to the bound).

### 3-D Gaussian, rho 0.5

| n | bias_B | bias_C | bias_D | log_s | rho | Q E | Q P(>35) | Q excess>35 | Q CVaR0.99 |
|---|---|---|---|---|---|---|---|---|---|
| 30 | 0.94 | 1.01 | 1.11 | 1.00 | 0.96 | 1.00 |  |  | 1.01 |
| 90 | 0.96 | 0.90 | 0.95 | 1.06 | 1.06 | 0.97 |  |  | 0.95 |
| 365 | 1.05 | 1.04 | 0.99 | 0.97 | 0.98 | 1.03 |  |  | 0.96 |

### 3-D t4, rho 0.5

| n | bias_B | bias_C | bias_D | log_s | rho | nu | Q E | Q P(>35) | Q excess>35 | Q CVaR0.99 | nu 5-95% | nu > 20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 30 | 1.08 | 1.02 | 1.01 | 1.32 | 1.05 | 14.01 | 4.07 | 10.38 | 10.52 | 10.34 | 2.3-27.2 | 6.5% |
| 90 | 0.96 | 0.94 | 1.04 | 1.05 | 0.98 | 1.56 | 1.01 | 1.38 | 1.38 | 1.38 | 3.0-7.9 | 0.0% |
| 365 | 0.92 | 1.05 | 0.96 | 1.13 | 0.99 | 1.21 | 0.97 | 1.19 | 1.19 | 1.19 | 3.3-5.3 | 0.0% |

