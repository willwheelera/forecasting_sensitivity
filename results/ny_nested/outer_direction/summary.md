# Direction of high battery value across independent outer draws (NY, bus 1486)

Runs: first = nested_all_T_corr3, second = nested_all_T_corr3_s2 (same settings, different outer seed). V = R at c0 = 34.99 $/MWh, $/day per MWh. Fit: log(V - 31.9) on parameters standardized with the pooled mean and sd of both runs (per-draw zone means of the changes from theta0: total bias MW, log s, 1/nu, g, Fisher z of rho); OLS with intercept. Coefficient: per pooled sd of the parameter. se: bootstrap over draws (1000 resamples, seed 20262100).

| set | B | min V | R^2 | intercept | total bias | log s | 1/nu | g | rho |
|---|---|---|---|---|---|---|---|---|---|
| first | 100 | 32.00 | 0.61 | 1.27 +- 0.13 | 1.07 +- 0.15 | 0.78 +- 0.13 | 0.75 +- 0.13 | 0.44 +- 0.14 | 0.45 +- 0.15 |
| second | 100 | 32.00 | 0.55 | 1.24 +- 0.15 | 0.97 +- 0.13 | 0.83 +- 0.14 | 0.60 +- 0.13 | 0.39 +- 0.12 | 0.46 +- 0.17 |
| all | 200 | 32.00 | 0.58 | 1.25 +- 0.10 | 1.02 +- 0.09 | 0.80 +- 0.09 | 0.67 +- 0.10 | 0.42 +- 0.09 | 0.45 +- 0.11 |

Cosine similarity of the first and second fitted slope vectors: 0.996 (bootstrap se 0.024, 5-95% 0.918 to 0.994, the resampled fits are noisier than the point fit; both halves resampled independently).

Spearman correlation of V with each parameter:

| set | total bias | log s | 1/nu | g | rho |
|---|---|---|---|---|---|
| first | 0.58 | 0.31 | 0.28 | 0.33 | 0.21 |
| second | 0.50 | 0.40 | 0.07 | 0.29 | 0.17 |
| all | 0.54 | 0.36 | 0.18 | 0.32 | 0.19 |
