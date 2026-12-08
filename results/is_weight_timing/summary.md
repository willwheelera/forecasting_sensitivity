# IS draws and weights: time per sample, exact against grid

118-bus IS mixture of experiments/case118_is (production α, c, γ = (0.95, 0.27, 1.0); 21 components over 45 buses from the scan, 318 scan OPF solves, untimed). Families t and skew-t (case118_is_prod.family_model). Quantile method 'grid' for the target cells in every path. Times in µs per sample, median of 3 repetitions, serial, one thread (OMP/OpenBLAS 1). Seeds (np.random.default_rng): inner samples θ0 20261700 (t) / 20261701 (skew-t), nested 20261710 / 20261711; θ draws 20269100 / 20270100 (the first 50 draws of the allbus runs, as in case118_is). Mixture weights π per draw computed outside the timed part (as in case118_is).

Paths (case118_is.sample_mixture(weights=...)): **exact** = heavier cells by the exact inverse, weight scores by the incomplete beta (nested runs before 2026-11-17; `--nested-weights exact`); **table** = per-shape score tables (θ0 and known runs before 2026-11-17, `--weights table`; one table per distinct shape, so not for shapes that change every draw); **grid** = quantile grid for heavier cells and scores, closed-form log f (**the production path of every run, θ0, known, settings study and nested, since 2026-11-17**); **plain** = plain grid draw at the same shapes (no weights; reference); **plain v1** = the same with 'grid-v1', the grid before 2026-11-17 (1/ν_L,R in [0.03, 0.45], lighter shapes drawn exactly). Target cells in every IS path use the current grid ('grid', 1/ν_L,R in [0.002, 0.45], 73 shape nodes, c = 0.003).

## Draws + weights per sample (µs)

| case | family | samples | exact | table | grid (production) | plain draw | plain draw, v1 | exact / grid | grid − plain |
|---|---|---|---|---|---|---|---|---|---|
| theta0 | t | 100,000 | 75.0 | 32.8 | 22.7 | 10.5 | 9.9 | 3.3 | 12.2 |
| theta0 | skewt | 100,000 | 74.8 | 32.6 | 23.3 | 10.1 | 9.8 | 3.2 | 13.2 |
| nested (50 θ × 1000) | t | 50,000 | 64.1 | – | 15.9 | 7.4 | 8.8 | 4.0 | 8.5 |
| nested (50 θ × 1000) | skewt | 50,000 | 63.9 | – | 15.9 | 7.6 | 12.5 | 4.0 | 8.3 |

## Weight calculation alone (µs per sample, same E)

Old: mixture_log_weight_sets (exact scores, or score tables at θ0 with a cold cache). Grid: mixture_log_weight_latent including building q's grid evaluator and slicing p's (in the full path q's evaluator is shared with the heavier draws, so this is an upper bound).

| case | family | exact | table | grid | exact / grid |
|---|---|---|---|---|---|
| theta0 | t | 62.3 | 21.6 | 11.0 | 5.7 |
| theta0 | skewt | 61.7 | 21.3 | 11.2 | 5.5 |
| nested | t | 53.2 | – | 8.1 | 6.6 |
| nested | skewt | 53.7 | – | 7.9 | 6.8 |

## Stages (µs per sample)

| case | family | path | rng + Cholesky | target cells (grid) | heavier cells | weights |
|---|---|---|---|---|---|---|
| theta0 | t | exact | 1.5 | 8.6 | 1.3 | 62.3 |
| theta0 | t | table | 1.5 | 9.6 | 0.2 | 21.6 |
| theta0 | t | grid | 1.5 | 8.8 | 0.2 | 11.0 |
| theta0 | skewt | exact | 1.5 | 8.5 | 1.4 | 61.7 |
| theta0 | skewt | table | 1.5 | 9.7 | 0.1 | 21.3 |
| theta0 | skewt | grid | 1.5 | 8.3 | 0.2 | 11.2 |
| nested | t | exact | 1.4 | 5.9 | 2.8 | 53.2 |
| nested | t | grid | 1.4 | 5.9 | 1.1 | 8.1 |
| nested | skewt | exact | 1.5 | 6.0 | 2.8 | 53.7 |
| nested | skewt | grid | 1.4 | 5.8 | 1.1 | 7.9 |

Target cells: shapes outside the grid's range are drawn exactly; per θ draw 0.0 (t) / 0.0 (skew-t) of the 99 buses on average with the current grid, 1.4 / 2.9 with grid-v1 (1/ν_L or 1/ν_R < 0.03), each costing R exact inverses. This part is shared with plain drawing (plain draw against plain draw, v1).

## Files

`timing.parquet`: case, family, path, stage, rep, samples, seconds (one row per timed piece).
