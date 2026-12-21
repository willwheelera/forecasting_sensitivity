# Shed split, texas2k strata_A_ml_inner_tracker_fs6000

System-wide (total load > total capacity 96669 MW; forecast total load 85759 MW) versus local shedding, from results/texas2k_nested/strata_A_ml_inner_tracker_fs6000/inner.parquet (studied bus lmp, VOLL 5000 $/MWh); no solves for the split. Total loads regenerated from the recorded seeds (experiments/shed_split.py rebuild). Check shed >= max(0, load - capacity): theta0 100000 samples, violations 0 (max 0 MW); inner 1316990 samples, violations 0 (max 0 MW). theta0 = plain samples, se = sd / sqrt(n); nested = mean over the parameter draws (stratified, W_h / n_h, nested.is_mean_var centred at theta0, bootstrap within strata 1000, seed [20261950, 33]), se from the bootstrap. D = max(0, load - capacity), system shed min(shed, D), local shed - system. absurd = total load > 1.5 x forecast total. Shed in MW, E[lam] in $/MWh (min(lmp, VOLL)), P unitless; '; absurd' = statistic times 1{absurd}.

| statistic | theta0 ± se | nested mean ± se |
|---|---|---|
| P(shed>0) | 0.00016 ± 4e-05 | 0.0008924 ± 3.4e-05 |
| P(D>0) | 0 ± 0 | 7.137e-05 ± 3.8e-06 |
| P(lmp>=VOLL) | 2e-05 ± 1.4e-05 | 0.0002173 ± 1e-05 |
| P(lmp>=VOLL, D>0) | 0 ± 0 | 6.815e-05 ± 3.6e-06 |
| P(shed>0, D=0) | 0.00016 ± 4e-05 | 0.0008211 ± 3.2e-05 |
| E[shed] | 0.03364 ± 0.013 | 0.4622 ± 0.021 |
| E[shed system] | 0 ± 0 | 0.1376 ± 0.008 |
| E[shed local] | 0.03364 ± 0.013 | 0.3246 ± 0.013 |
| P(absurd) | 0 ± 0 | 6.549e-08 ± 1e-08 |
| E[lam] | 192.1 ± 0.13 | 192.7 ± 0.14 |
| E[lam; absurd] | 0 ± 0 | 0.000327 ± 5.2e-05 |
| E[shed; absurd] | 0 ± 0 | 0.003228 ± 0.00049 |
| E[shed; not absurd] | 0.03364 ± 0.013 | 0.459 ± 0.02 |
| E[shed system; not absurd] | 0 ± 0 | 0.1345 ± 0.0077 |
| E[shed local; not absurd] | 0.03364 ± 0.013 | 0.3245 ± 0.014 |
