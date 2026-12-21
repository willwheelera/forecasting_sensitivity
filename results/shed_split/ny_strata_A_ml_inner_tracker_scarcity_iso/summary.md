# Shed split, ny strata_A_ml_inner_tracker_scarcity_iso

System-wide (total load > total capacity 34224 MW; forecast total load 29800 MW) versus local shedding, from results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/inner.parquet (studied bus lmp, VOLL 2000 $/MWh); no solves for the split. Total loads regenerated from the recorded seeds (experiments/shed_split.py rebuild). Regenerated inner log weights match the saved logw on all 6042620 samples (max |diff| 0). Check shed >= max(0, load - capacity): theta0 100000 samples, violations 0 (max 0 MW); inner 6042620 samples, violations 0 (max 0 MW). theta0 = plain samples, se = sd / sqrt(n); nested = mean over the parameter draws (stratified, W_h / n_h, nested.is_mean_var centred at theta0, bootstrap within strata 1000, seed [20261900, 33]), se from the bootstrap. D = max(0, load - capacity), system shed min(shed, D), local shed - system. absurd = total load > 1.5 x forecast total. Shed in MW, E[lam] in $/MWh (min(lmp, VOLL)), P unitless; '; absurd' = statistic times 1{absurd}.

| statistic | theta0 ± se | nested mean ± se |
|---|---|---|
| P(shed>0) | 0.00054 ± 7.3e-05 | 0.0007988 ± 1.7e-05 |
| P(D>0) | 0.00012 ± 3.5e-05 | 0.0002448 ± 5.8e-06 |
| P(lmp>=VOLL) | 0.00054 ± 7.3e-05 | 0.0007678 ± 1.7e-05 |
| P(lmp>=VOLL, D>0) | 0.00012 ± 3.5e-05 | 0.0002436 ± 5.7e-06 |
| P(shed>0, D=0) | 0.00042 ± 6.5e-05 | 0.0005541 ± 1.2e-05 |
| E[shed] | 0.163 ± 0.032 | 0.3212 ± 0.0083 |
| E[shed system] | 0.04752 ± 0.02 | 0.1218 ± 0.0036 |
| E[shed local] | 0.1154 ± 0.021 | 0.1994 ± 0.0052 |
| P(absurd) | 0 ± 0 | 9.995e-09 ± 1.5e-09 |
| E[lam] | 58.28 ± 0.41 | 62.82 ± 0.25 |
| E[lam; absurd] | 0 ± 0 | 1.999e-05 ± 2.8e-06 |
| E[shed; absurd] | 0 ± 0 | 0.0001403 ± 2.2e-05 |
| E[shed; not absurd] | 0.163 ± 0.032 | 0.3211 ± 0.0082 |
| E[shed system; not absurd] | 0.04752 ± 0.02 | 0.1217 ± 0.0034 |
| E[shed local; not absurd] | 0.1154 ± 0.021 | 0.1994 ± 0.005 |
