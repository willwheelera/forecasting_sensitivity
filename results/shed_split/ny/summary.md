# Shed split, ny strata_A_ml_inner_tracker

System-wide (total load > total capacity 34224 MW; forecast total load 29800 MW) versus local shedding, from results/ny_nested/strata_A_ml_inner_tracker/inner.parquet (studied bus lmp, VOLL 2000 $/MWh); no solves for the split. Total loads regenerated from the recorded seeds (experiments/shed_split.py rebuild). Check shed >= max(0, load - capacity): theta0 100000 samples, violations 0 (max 0 MW); inner 6042620 samples, violations 0 (max 0 MW). theta0 = plain samples, se = sd / sqrt(n); nested = mean over the parameter draws (stratified, W_h / n_h, nested.is_mean_var centred at theta0, bootstrap within strata 1000, seed [20261900, 33]), se from the bootstrap. D = max(0, load - capacity), system shed min(shed, D), local shed - system. absurd = total load > 1.5 x forecast total. Shed in MW, E[lam] in $/MWh (min(lmp, VOLL)), P unitless; '; absurd' = statistic times 1{absurd}.

| statistic | theta0 ± se | nested mean ± se |
|---|---|---|
| P(shed>0) | 0.00085 ± 9.2e-05 | 0.001234 ± 2.4e-05 |
| P(D>0) | 0.00012 ± 3.5e-05 | 0.0002453 ± 5.8e-06 |
| P(lmp>=VOLL) | 0.00084 ± 9.2e-05 | 0.001173 ± 2.3e-05 |
| P(lmp>=VOLL, D>0) | 0.00012 ± 3.5e-05 | 0.0002449 ± 5.9e-06 |
| P(shed>0, D=0) | 0.00073 ± 8.5e-05 | 0.000989 ± 1.8e-05 |
| E[shed] | 0.2796 ± 0.042 | 0.4773 ± 0.011 |
| E[shed system] | 0.04752 ± 0.02 | 0.122 ± 0.0036 |
| E[shed local] | 0.232 ± 0.031 | 0.3553 ± 0.0082 |
| P(absurd) | 0 ± 0 | 9.431e-09 ± 1.5e-09 |
| E[lam] | 34.58 ± 0.19 | 35.41 ± 0.055 |
| E[lam; absurd] | 0 ± 0 | 1.886e-05 ± 2.9e-06 |
| E[shed; absurd] | 0 ± 0 | 0.0001325 ± 2.2e-05 |
| E[shed; not absurd] | 0.2796 ± 0.042 | 0.4771 ± 0.011 |
| E[shed system; not absurd] | 0.04752 ± 0.02 | 0.1218 ± 0.0034 |
| E[shed local; not absurd] | 0.232 ± 0.031 | 0.3553 ± 0.008 |
