# Speed-improvement ideas

Ideas tested or sketched that are not in the production code yet, kept until they become relevant.
Each entry says what it is, what was measured, and when it would pay.

## Removing redundant rows from stored price regions

- **What.** Each stored region is a set of about 465 linear inequalities (rows) from the OPF basis. Only about 257 of them form the region's boundary; the rest are redundant. Lookup cost scales with the rows tested. Finding the boundary rows costs about 0.5 s per region (`facet_rows_fast` in `experiments/region_lookup.py`).
- **Measured** (118-bus, 200k samples, all regions stored, path-following lookup from the forecast): reducing the 10 regions holding at least 1% of samples cuts the lookup from 3.5 s to 2.7 s for 5 s one-off, paying back after about 1.2M samples. More regions add little. Reducing during a run that starts with no regions stored never paid at 200k. See `results/region_lookup/summary.md`, the section "Walk (K = 0) with facet reduction above a probability threshold".
- **When it pays.** When regions are already stored and reused, e.g. collecting more samples or running another calculation with the same stored regions. Then reduce the most-visited few regions, at least the forecast region.
- **Forecast region before sampling.** Every path starts in the forecast region, so it is tested once per sample (200k times per 200k samples), though it ranks 2nd by count (14% of samples; the top region holds 18%). Reducing only it (465 → 255 rows, 0.5 s) cuts the lookup with all regions stored by 0.3–0.5 s per 200k, paying back after 0.2–0.33M samples; the top 5 (1.9 s) after 0.45–0.63M; the 10 above 1% after about 1.2M. Reduced before a run that starts with no regions stored, it pays back after about 0.34–0.40M samples; wall time at 200k is unchanged within noise. So: worth doing once for any run of about 1M samples or more. Section "Walk (K = 0) with facet reduction above a probability threshold" (2026-11-16).

## Batching samples from several parameter draws into one region lookup

- **What.** The lookup handles all samples of one call together: samples in the same region are tested with one matrix product, so a call costs a fixed Python overhead per group of samples. Price regions don't depend on the forecast-error parameters θ, so samples from several θ draws can share one call.
- **Measured** (200k samples, all regions stored): 10.1 s at 25 samples per call, 3.7 s at 1,000, 3.1 s at 10,000. At 25 per call there is about one group per sample, i.e. no batching. See `results/region_lookup/summary.md`, the section "Walk (K = 0) against samples per look-up call".
- **Decision (2026-11-16): batch.** Target about 10,000 samples per call; it was the fastest size tested (sizes tried: 2,500, 10,000, 40,000, so the optimum may be somewhat above or below). Samples per θ draw will likely be around 60 for the tail questions (n* = 61 for the tail probability in the Gaussian run), so about 170 draws per call.

## Error sampling when the shape parameters move per draw

- **What.** When a θ draw changes the tail heaviness (1/ν) or skew (g), `QuantileTable` is rebuilt: the skew-t inverse CDF evaluated exactly at 301 grid points × 99 buses (≈ 30,000 `betaincinv` calls), then a cubic spline. The draw's samples are read off the spline.
- **Measured** (2026-11-16, one draw, 99 buses): table build 59.6 ms, of which inverse CDF 58.9 ms and spline fit 1.1 ms; 60 samples from a built table 0.4 ms; Cholesky of R 0.02 ms. Draws that move only bias, spread or correlation reuse one table and cost about 0.4 ms.
- **Options.** (a) At about 60 samples per draw, evaluate the inverse CDF directly at the 60 × 99 ≈ 6,000 sampled points instead of the 30,000 grid points (about 5× fewer calls; no spline error). (b) One table that also spans the shape parameters (in the deferred list), built once per run.
