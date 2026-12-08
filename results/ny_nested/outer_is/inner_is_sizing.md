# Inner importance sampling sizing, NY battery payoff V (bus 1486)

c0 = 34.99 $/MWh; V in $/day per MWh. Test draws (pooled index; 0-99 nested_all_T_corr3, 100-199 _s2): [162, 73, 51, 84, 191, 92, 139, 93], top half of the direction score, evenly spaced in p_ref. Theta check: max |params - stored| 0; plain reproduction (draw 162, first 40 samples): max |lmp - stored| 0 $/MWh.
IS: shared-design mixture (mix_bus_proposal, bus 1486, event lambda > c0, alpha 0.5, symmetric t4 components), N = 100 solves per replicate (R = 100), 50 replicates per draw. One-off scan 2648 + pilot 2000 solves (6 s with 4 workers), K = 29 components; amortised over 3100 draws: 1.50 solves per draw (factor 0.9852 on the variance ratio). Estimates unnormalised (mean(w f)); V_sn self-normalised.
Plain reference: the 1000 stored plus 20000 new plain samples per draw (n_ref, seed [SEED, 64, d]); V_ref from them, se by bootstrap; V_1000 from the stored 1000 only. Plain sd at R: 4000 resamples of R from the n_ref samples. pshed = P(lambda > 1000 $/MWh), plain and IS. z = (V_IS - V_ref) / sqrt(se_IS^2 + se_ref^2). ratio = sd_plain^2 / sd_IS^2 at equal solves (se from the chi-square of the IS variance). sd_delta: rms of the per-replicate delta-method se. floor: share of replicates / resamples with no exceedance (V = 32).

|   draw |   n_ref |   p_ref |   pshed_ref |   pshed_IS |   V_1000 |   V_ref |   V_ref_se |   V_IS |   V_IS_se |      z |   sd_plain |   sd_IS |   ratio |   ratio_se |   sd_delta |   V_sn |   sd_sn |   ess |   floor_IS |   floor_plain |   shed_reps |
|-------:|--------:|--------:|------------:|-----------:|---------:|--------:|-----------:|-------:|----------:|-------:|-----------:|--------:|--------:|-----------:|-----------:|-------:|--------:|------:|-----------:|--------------:|------------:|
|    162 | 2.1e+04 | 0.00124 |    9.52e-05 |   0.0001   |     32.9 |    33.2 |      0.589 |   33.1 |    0.0479 | -0.189 |        8.9 |   0.338 |   691   |     140    |      0.336 |   33.1 |   0.354 | 0.57  |          0 |       0.883   |           1 |
|     73 | 2.1e+04 | 0.00529 |    0.000476 |   0.00061  |     40.9 |    37.4 |      1.23  |   38.4 |    0.275  |  0.729 |       18.7 |   1.94  |    92.4 |      18.7  |      2.08  |   38.4 |   2.02  | 0.595 |          0 |       0.569   |           1 |
|     51 | 2.1e+04 | 0.0112  |    0.001    |   0.00073  |     32.2 |    42.8 |      1.8   |   40.5 |    0.319  | -1.25  |       25.2 |   2.25  |   125   |      25.3  |      2.51  |   40.5 |   2.31  | 0.597 |          0 |       0.318   |           1 |
|     84 | 2.1e+04 | 0.0099  |    0.000857 |   0.000936 |     44.8 |    41.6 |      1.7   |   42.4 |    0.397  |  0.419 |       24.3 |   2.81  |    75.2 |      15.2  |      2.81  |   42.3 |   2.97  | 0.627 |          0 |       0.374   |           1 |
|    191 | 2.1e+04 | 0.00995 |    0.000333 |   0.000535 |     44.7 |    37.1 |      1.07  |   38.8 |    0.242  |  1.56  |       15.1 |   1.71  |    77.9 |      15.7  |      1.69  |   38.9 |   1.81  | 0.606 |          0 |       0.356   |           1 |
|     92 | 2.1e+04 | 0.0207  |    0.000952 |   0.00103  |     37.7 |    44.4 |      1.78  |   45.3 |    0.558  |  0.467 |       24.7 |   3.95  |    39.3 |       7.94 |      3.71  |   45.3 |   4.17  | 0.637 |          0 |       0.126   |           1 |
|    139 | 2.1e+04 | 0.037   |    0.00495  |   0.00474  |     99.1 |    81.7 |      3.76  |   80.8 |    1.8    | -0.218 |       54.2 |  12.8   |    18   |       3.64 |     12.5   |   81.4 |  14.2   | 0.676 |          0 |       0.022   |           1 |
|     93 | 2.1e+04 | 0.0558  |    0.00862  |   0.00782  |     87.4 |   114   |      4.78  |  109   |    2.9    | -0.916 |       69   |  20.5   |    11.3 |       2.29 |     20     |  110   |  22.1   | 0.708 |          0 |       0.00225 |           1 |

Quantiles of V_d at R over replicates (IS) and resamples (plain):

|   draw |   p_ref |   V_ref |   q10_IS |   q50_IS |   q90_IS |   q10_pl |   q50_pl |   q90_pl |
|-------:|--------:|--------:|---------:|---------:|---------:|---------:|---------:|---------:|
|    162 | 0.00124 |    33.2 |     32.6 |     33.1 |     33.5 |     32   |     32   |     32.1 |
|     73 | 0.00529 |    37.4 |     36.1 |     38.2 |     41.1 |     32   |     32   |     40.2 |
|     51 | 0.0112  |    42.8 |     37.6 |     40.3 |     43.4 |     32   |     32.3 |     73.4 |
|     84 | 0.0099  |    41.6 |     38.8 |     42.3 |     46.1 |     32   |     32.2 |     49.5 |
|    191 | 0.00995 |    37.1 |     36.6 |     38.6 |     41.1 |     32   |     32.2 |     39.7 |
|     92 | 0.0207  |    44.4 |     40.5 |     45   |     50.6 |     32   |     34.9 |     54.9 |
|    139 | 0.037   |    81.7 |     67.5 |     78.5 |     95.1 |     33.1 |     48.9 |    139   |
|     93 | 0.0558  |   114   |     87.6 |    103   |    137   |     39.7 |    116   |    204   |

Median variance ratio (equal solves) 76.6; with the scan amortised 75.4. Median sd_IS at R = 100: 2.53.
Serial timing (one process, draw 191, 1000 samples each; ms per sample, draw generation + OPF): plain 0.23 + 1.85, IS 1.39 + 3.80; equal-time median ratio 30.3.
R with IS so the median inner sd is 0.25 / 0.1 sigma_dist (= 18.65): 30 / 184.
Total wall time 67 s; OMP_NUM_THREADS=1.
