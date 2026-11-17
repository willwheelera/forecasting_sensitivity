# Topic queue

Open discussion topics, raised one per reply in order.
When a topic is covered it is removed; when a new result is ready to report it is added at the end.

## Open

1. **Result: switchable inverse-CDF methods for the skew-t errors.** `lmpsens/quantile.py`: `quantile_method(name)` with `direct`, `table` (default, bit-identical to before) and `grid`; `--quantile` on `case118_nested.py`, `case118_is.py`, `case118_is_prod.py`. Grid: asinh of T scaled by its exact quantiles T(0), T(±1), on 201 z × 40 × 40 nodes in (1/ν_L, 1/ν_R) over 0.03–0.45 (log-spaced), Lagrange in shape, Hermite in z with exact dT/dz; exact outside the range or |z| > 7.5. Per θ draw (k = 99, R = 60): table 63 ms, direct 15 ms, grid 1.5 ms (0.6 s one-off build). Max relative error: table 2.6e-5 (3.3e-7 at base shape; the old "~1e-8" claim was wrong), grid 6.1e-8, direct exact. Small nested run (B = 100): 24.5 / 12.5 / 7.8 s wall; Q̄ bit-identical across methods. Fallback: 2.3% of values exact per draw (4.1% of per-side shapes below 0.03, 1.2% at the 0.002 clip under the default step). Score derivatives read off the grid: 4e-8 at base but up to 6.6e-6 in far tails vs 1.8e-8 from finite differences, so keep `_jf_cdf_ab`. Default not switched yet. 146 tests pass. Files: `results/jf_quantile/summary.md`; check runs in `results/case118_nested/quantile_check/` (deletable).

## Running (added to Open when the result is ready)

- (none)

## Deferred (older)

- Mean-shift proposal components for events rarer than about 1e-7 (declined 2026-11-16: more complexity, no benefit seen now)
- Likelihood-ratio reweighting comparison
- Bias options 2 and 3
- κ / km scale
- xie2025 citation
- Spill-change follow-ups
- README results update
- Importance-sampling write-up in the notes
- Importance sampling for sensitivities
- Normal-score table that also spans the shape parameters, for the nested runs
