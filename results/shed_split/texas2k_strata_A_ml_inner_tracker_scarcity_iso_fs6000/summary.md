# Shed split, texas2k strata_A_ml_inner_tracker_scarcity_iso_fs6000

System-wide (total load > total capacity 96669 MW; forecast total load 85759 MW) versus local shedding, from results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/inner.parquet (studied bus lmp, VOLL 5000 $/MWh); no solves for the split. Total loads regenerated from the recorded seeds (experiments/shed_split.py rebuild). Regenerated inner log weights match the saved logw on all 1316990 samples (max |diff| 0). Check shed >= max(0, load - capacity): theta0 100000 samples, violations 0 (max 0 MW); inner 1316990 samples, violations 0 (max 0 MW). theta0 = plain samples, se = sd / sqrt(n); nested = mean over the parameter draws (stratified, W_h / n_h, nested.is_mean_var centred at theta0, bootstrap within strata 1000, seed [20261950, 33]), se from the bootstrap. D = max(0, load - capacity), system shed min(shed, D), local shed - system. absurd = total load > 1.5 x forecast total. Shed in MW, E[lam] in $/MWh (min(lmp, VOLL)), P unitless; '; absurd' = statistic times 1{absurd}.

| statistic | theta0 ± se | nested mean ± se |
|---|---|---|
| P(shed>0) | 0.0002 ± 4.5e-05 | 0.0009454 ± 3.2e-05 |
| P(D>0) | 0 ± 0 | 7.037e-05 ± 3.4e-06 |
| P(lmp>=VOLL) | 0.0001 ± 3.2e-05 | 0.0005073 ± 1.9e-05 |
| P(lmp>=VOLL, D>0) | 0 ± 0 | 6.346e-05 ± 3.2e-06 |
| P(shed>0, D=0) | 0.0002 ± 4.5e-05 | 0.000875 ± 3e-05 |
| E[shed] | 0.05498 ± 0.018 | 0.5792 ± 0.024 |
| E[shed system] | 0 ± 0 | 0.1349 ± 0.0078 |
| E[shed local] | 0.05498 ± 0.018 | 0.4443 ± 0.017 |
| P(absurd) | 0 ± 0 | 5.827e-08 ± 8.9e-09 |
| E[lam] | 196.1 ± 0.23 | 201.8 ± 0.26 |
| E[lam; absurd] | 0 ± 0 | 0.0002912 ± 4.7e-05 |
| E[shed; absurd] | 0 ± 0 | 0.00288 ± 0.00043 |
| E[shed; not absurd] | 0.05498 ± 0.018 | 0.5763 ± 0.024 |
| E[shed system; not absurd] | 0 ± 0 | 0.1321 ± 0.0075 |
| E[shed local; not absurd] | 0.05498 ± 0.018 | 0.4442 ± 0.017 |
