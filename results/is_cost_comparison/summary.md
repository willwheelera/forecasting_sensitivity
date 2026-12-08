# Importance sampling against plain MC at equal error (118-bus, P(any shedding))

Same code for both: grid quantiles (JFGrid, 1/ν in [0.002, 0.45]), region walk (case118_sampling.Walk), IS with grid weights. IS: results/case118_is; plain: results/case118_nested/allbus_*_B1000 (θ0 = the delta run, 100k samples; nested = variant 'all', 1000 θ draws × 1000, the same θ draws as IS). All times serial, one process. No new samples: everything is computed from the saved runs.

**Method.** G = plain variance per sample / IS variance per sample, so plain needs G × n_IS samples to reach the IS run's standard error. Plain time at n samples = n × (draw + look-up per sample) + mean solve time × S(n), with S(n) the plain run's OPF solves by sample n (solve_log.parquet), extrapolated past the run as S ∝ n^β (β fitted on the last decade). IS time = the run's sampling + weights, look-up and solves, plus the scan (333 OPF solves and the QPs, 5.5 s), counted in full for each run. θ0 gain: exact binomial plain variance p(1 − p) at the IS estimate p, Poisson-bootstrap 95% interval (4000 resamples). Nested gain (same R, more draws): observed = ratio of the paired per-draw variances; modelled = plain per-draw variance implied by the IS run [(p − E p_θ²)/R + Var p_θ] over the IS per-draw variance (does not rest on the plain run's few hits). Nested intervals: bootstrap over draws (4000). Seeds: 20261800 + 1/2 (θ0 t / skew-t), + 11/12 (nested).

## Equal-error time

| run | gain definition | P (IS) ± se | IS hits / plain hits | G (95%) | plain samples needed | plain OPF solves needed (β) | plain time | IS time | plain / IS time (95%) |
|---|---|---|---|---|---|---|---|---|---|
| theta0 t | exact binomial | 7.15e-06 ± 1.5e-06 | 36 / 0 | 32.54 (28.41–39.32) | 3,254,056 | 9,163 (extrap.) (0.53) | 178.2 s | 15.4 s | **11.57** (10.25–13.72) |
| nested t | observed | 4.68e-05 ± 4.9e-06 | 353 / 69 | 3.50 (2.21–5.61) | 3,495,840 | 18,769 (extrap.) (0.58) | 198.3 s | 118.9 s | **1.67** (1.14–2.48) |
| nested t | modelled | 4.68e-05 ± 4.9e-06 | 353 / 69 | 2.14 (1.82–2.65) | 2,141,677 | 14,132 (extrap.) (0.58) | 132.9 s | 118.9 s | **1.12** (0.98–1.33) |
| theta0 skewt | exact binomial | 1.03e-05 ± 3.7e-06 | 33 / 1 | 7.54 (4.35–32.66) | 754,112 | 3,723 (extrap.) (0.55) | 40.5 s | 14.8 s | **2.74** (1.74–9.76) |
| nested skewt | observed | 6.96e-05 ± 7.2e-06 | 359 / 67 | 1.39 (0.90–2.21) | 1,385,068 | 10,329 (extrap.) (0.55) | 84.3 s | 116.6 s | **0.72** (0.52–1.05) |
| nested skewt | modelled | 6.96e-05 ± 7.2e-06 | 359 / 67 | 1.59 (1.33–1.98) | 1,592,495 | 11,160 (extrap.) (0.55) | 94.0 s | 116.6 s | **0.81** (0.70–0.96) |

## Cost parts

| run | IS: sampling + weights | IS: look-up | IS: solves (count) | scan | plain: per sample (draw + look-up) | plain: time per solve | plain at equal error: draws + look-ups | plain at equal error: solves |
|---|---|---|---|---|---|---|---|---|
| theta0 t | 2.2 s | 2.2 s | 5.5 s (1,415) | 5.5 s | 42.5 µs | 4.34 ms | 138.4 s | 39.8 s |
| nested t | 17.9 s | 20.5 s | 36.1 s (9,524) | 5.5 s | 33.4 µs | 4.34 ms | 116.8 s | 81.5 s |
| theta0 skewt | 2.2 s | 1.8 s | 5.2 s (1,289) | 5.5 s | 34.1 µs | 3.97 ms | 25.7 s | 14.8 s |
| nested skewt | 18.1 s | 19.8 s | 34.3 s (9,075) | 5.5 s | 31.2 µs | 3.97 ms | 43.2 s | 41.0 s |

Plain per-sample cost sources: theta0 — draw: is_weight_timing plain θ0; look-up: delta run; nested — plain nested run total minus its solve time (draws, look-up, θ draws; IS total holds the same parts). Last two columns at the first gain definition of each run.

`comparison.parquet`: one row per run and gain definition (all the numbers above). `solve_curves.parquet`: method, run, n, solves (cumulative OPF solves by sample n, from the solve logs).
