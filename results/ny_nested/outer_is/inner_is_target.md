# Inner IS retargeted toward shedding, NY battery payoff V (bus 1486)

c0 = 34.99 $/MWh; V in $/day per MWh; R = 100 solves per replicate, 50 replicates per (draw, setting). a: lambda > c0 mixture, alpha 0.5 (inner_is_sizing). b_<alpha>: full deterministic mixture alpha p_theta + 0.7 (1 - alpha) G_shed + 0.3 (1 - alpha) G_c0, fixed counts; G_shed placed for lambda > 1000 $/MWh. Weights w = p_theta / Q over the full mixture.
Shedding proposal: scan 940 + pilot 2000 extra solves (556 pilot hits, K = 29), 0.95 solves per draw amortised over 3100 draws (on top of a's 2648 + 2000).
Scans and pilots in one pool (terminated after); replicate solves in a fresh pool per draw.
V_ref, V_ref_se and the plain sd at R from inner_is_sizing_meta (21000 plain samples). ratio_plain = sd_plain^2 / sd_IS^2, ratio_a = sd_a^2 / sd_IS^2 at equal solves (relative se of each ratio ~ ratio_se_rel); ratio_a_time = ratio_a times the serial cost ratio. shed / modest per 100: raw counts of lambda > 1000 and c0 < lambda <= 1000 per 100 samples.

|   draw | setting   |   V_ref |   V_ref_se |   V_IS |   V_IS_se |       z |   sd_IS |   ratio_plain |   ratio_a |   ratio_se_rel |   ess |   max_w |   shed_per100 |   modest_per100 |   ms_per_sample |   ratio_a_time |
|-------:|:----------|--------:|-----------:|-------:|----------:|--------:|--------:|--------------:|----------:|---------------:|------:|--------:|--------------:|----------------:|----------------:|---------------:|
|    139 | a         |    81.7 |       3.76 |   80.8 |     1.8   | -0.218  |   12.8  |          18   |     1     |          0.202 | 0.676 |    1.85 |          13.7 |            15.2 |            7.07 |          1     |
|    139 | b_0.5     |    81.7 |       3.76 |   82   |     1.6   |  0.0625 |   11.3  |          22.8 |     1.27  |          0.202 | 0.608 |    1.92 |          27.3 |            12.3 |            9.37 |          0.957 |
|    139 | b_0.3     |    81.7 |       3.76 |   80.3 |     1.38  | -0.359  |    9.73 |          31   |     1.72  |          0.202 | 0.418 |    3.03 |          38.8 |            15.3 |            9.83 |          1.24  |
|    139 | b_0.2     |    81.7 |       3.76 |   82   |     1.23  |  0.0879 |    8.7  |          38.8 |     2.15  |          0.202 | 0.323 |    4.28 |          43.4 |            17.4 |            9.77 |          1.56  |
|     93 | a         |   114   |       4.78 |  109   |     2.9   | -0.916  |   20.5  |          11.3 |     1     |          0.202 | 0.708 |    1.81 |          13.2 |            16.4 |            7.07 |          1     |
|     93 | b_0.5     |   114   |       4.78 |  111   |     2.54  | -0.628  |   17.9  |          14.8 |     1.31  |          0.202 | 0.629 |    1.9  |          26.9 |            13.6 |            9.37 |          0.985 |
|     93 | b_0.3     |   114   |       4.78 |  113   |     2.26  | -0.191  |   16    |          18.7 |     1.65  |          0.202 | 0.437 |    2.96 |          37.6 |            17.8 |            9.83 |          1.19  |
|     93 | b_0.2     |   114   |       4.78 |  112   |     2.19  | -0.334  |   15.5  |          19.9 |     1.75  |          0.202 | 0.341 |    4.11 |          43.7 |            18.4 |            9.77 |          1.27  |
|     51 | a         |    42.8 |       1.8  |   40.5 |     0.319 | -1.25   |    2.25 |         125   |     1     |          0.202 | 0.597 |    1.93 |          17.8 |            14.6 |            7.07 |          1     |
|     51 | b_0.5     |    42.8 |       1.8  |   41.4 |     0.332 | -0.783  |    2.35 |         116   |     0.922 |          0.202 | 0.559 |    1.96 |          30   |            11.4 |            9.37 |          0.696 |
|     51 | b_0.3     |    42.8 |       1.8  |   41.5 |     0.259 | -0.73   |    1.83 |         189   |     1.51  |          0.202 | 0.366 |    3.19 |          42.9 |            14.3 |            9.83 |          1.09  |
|     51 | b_0.2     |    42.8 |       1.8  |   40.7 |     0.244 | -1.16   |    1.73 |         213   |     1.7   |          0.202 | 0.265 |    4.64 |          47.5 |            17.7 |            9.77 |          1.23  |

Serial ms per sample (draw 93, 1000 samples, generation + OPF): a 1.35 + 5.72; b_0.5 1.56 + 7.81; b_0.3 1.54 + 8.28; b_0.2 1.48 + 8.29.
Total wall time 291 s; OMP_NUM_THREADS=1.
