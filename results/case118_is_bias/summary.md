# Bias and skew of the production importance sampler on single-bus tails (118-bus, θ0)

Production mixture of experiments/case118_is (α, c, γ = (0.95, 0.27, 1.0)), drawn by the production call (sample_mixture, table_scores=True, quantile method 'grid'). Pool of N = 5,000,000 samples per model at θ0, in chunks of 100,000; no OPF (scan only, 318 solves, for the thresholds and components). Seeds (np.random.default_rng): pool t / skew-t 20261701 / 20261702 (spawned per chunk), bootstrap 20261710 / 20261711. Exact: the marginal Jones-Faddy tail; 'any' exact = sum of the axis-scan single-bus tails (an upper bound on the union). Errors in units of the bus's base sd (MW).

Pool: estimate = mean(w f), se = sd(w f)/√N, se boot = sd of a Poisson(1) bootstrap of the pool (4000 resamples); z = (estimate − exact)/se.

Single run of n = 100,000 (the production θ0 size): Poisson bootstrap with rate n/N, 4000 resamples; mean and median of the run estimate over exact, P(run < exact), P(run < pool estimate) (skew alone), P(z < 0) and P(|z| > 2) with each resample's own se, P(no hit).

| model | event | exact | pool hits | pool estimate / exact | z | se boot / se | run hits | run mean / exact | run median / exact | P(run < exact) | P(run < pool) | P(z < 0) | P(abs z > 2) | P(no hit) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| t | x112 > 6 sd | 6.912e-05 | 4,782 | 1.0022 ± 0.0189 | +0.12 | 0.993 | 95.6 | 0.999 | 0.996 | 0.512 | 0.518 | 0.512 | 0.051 | 0.000 |
| t | x112 > 9.5 sd | 2.694e-06 | 1,528 | 1.0039 ± 0.0346 | +0.11 | 0.972 | 30.6 | 1.008 | 0.998 | 0.504 | 0.512 | 0.504 | 0.067 | 0.000 |
| t | x112 > 9.36 sd (scan threshold) | 3.009e-06 | 1,586 | 1.0043 ± 0.0340 | +0.13 | 1.007 | 31.7 | 0.999 | 0.983 | 0.530 | 0.535 | 0.530 | 0.061 | 0.000 |
| t | any scan threshold (exact = sum, upper bound) | 3.217e-06 | 1,617 | 1.0107 ± 0.0385 | +0.28 | 0.999 | 32.3 | 1.014 | 0.989 | 0.516 | 0.532 | 0.516 | 0.071 | 0.000 |
| skewt | x112 > 6 sd | 9.932e-05 | 5,118 | 0.9875 ± 0.0178 | -0.71 | 0.974 | 102.4 | 0.987 | 0.983 | 0.550 | 0.512 | 0.550 | 0.054 | 0.000 |
| skewt | x112 > 9.5 sd | 4.517e-06 | 1,629 | 0.9962 ± 0.0324 | -0.12 | 0.983 | 32.6 | 0.993 | 0.980 | 0.529 | 0.526 | 0.529 | 0.068 | 0.000 |
| skewt | x112 > 9.36 sd (scan threshold) | 5.02e-06 | 1,685 | 0.9879 ± 0.0317 | -0.38 | 0.996 | 33.7 | 0.988 | 0.978 | 0.537 | 0.514 | 0.537 | 0.067 | 0.000 |
| skewt | any scan threshold (exact = sum, upper bound) | 5.437e-06 | 1,723 | 1.0024 ± 0.0397 | +0.06 | 0.993 | 34.5 | 1.005 | 0.968 | 0.553 | 0.556 | 0.553 | 0.076 | 0.000 |

Mean weight over the pool (should be 1): t 0.99967, skewt 1.00032. Sampling time: t 163 s, skewt 164 s (serial).

`hits.parquet`: model, event, sample (index in the pool), w, one row per pool sample in the event.
