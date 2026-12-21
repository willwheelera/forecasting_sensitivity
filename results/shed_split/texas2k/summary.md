# Shed split, texas2k strata_A_ml_inner_tracker

System-wide (total load > total capacity 90636 MW; forecast total load 85759 MW) versus local shedding, from results/texas2k_nested/strata_A_ml_inner_tracker/inner.parquet (studied bus lmp, VOLL 5000 $/MWh); no solves for the split. Total loads regenerated from the recorded seeds (experiments/shed_split.py rebuild). Check shed >= max(0, load - capacity): theta0 100000 samples, violations 0 (max 0 MW); inner 1316990 samples, violations 318 (max 2.97e+06 MW). theta0 = plain samples, se = sd / sqrt(n); nested = mean over the parameter draws (stratified, W_h / n_h, nested.is_mean_var centred at theta0, bootstrap within strata 1000, seed [20261950, 33]), se from the bootstrap. D = max(0, load - capacity), system shed min(shed, D), local shed - system. absurd = total load > 1.5 x forecast total. Shed in MW, E[lam] in $/MWh (min(lmp, VOLL)), P unitless; '; absurd' = statistic times 1{absurd}.

| statistic | theta0 ± se | nested mean ± se |
|---|---|---|
| P(shed>0) | 0.01815 ± 0.00042 | 0.02967 ± 0.00042 |
| P(D>0) | 0.00597 ± 0.00024 | 0.01239 ± 0.00022 |
| P(lmp>=VOLL) | 0.01664 ± 0.0004 | 0.0268 ± 0.00038 |
| P(lmp>=VOLL, D>0) | 0.00596 ± 0.00024 | 0.01202 ± 0.00022 |
| P(shed>0, D=0) | 0.01218 ± 0.00035 | 0.01731 ± 0.00022 |
| E[shed] | 10.94 ± 0.4 | 24.33 ± 0.47 |
| E[shed system] | 5.102 ± 0.29 | 13.88 ± 0.32 |
| E[shed local] | 5.84 ± 0.16 | 10.45 ± 0.16 |
| P(absurd) | 0 ± 0 | 1.034e-06 ± 7.6e-07 |
| E[lam] | 283.8 ± 2 | 337.2 ± 2 |
| E[lam; absurd] | 0 ± 0 | 0.000611 ± 0.00019 |
| E[shed; absurd] | 0 ± 0 | 0.003084 ± 0.00048 |
| E[shed; not absurd] | 10.94 ± 0.4 | 24.33 ± 0.46 |
| E[shed system; not absurd] | 5.102 ± 0.29 | 13.87 ± 0.32 |
| E[shed local; not absurd] | 5.84 ± 0.16 | 10.45 ± 0.16 |
