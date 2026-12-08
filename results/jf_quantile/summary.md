# Jones-Faddy quantile methods: accuracy and time per θ draw

T(z; ν, g) = F⁻¹(Φ(z)), the Jones-Faddy value behind every copula error x_i = b_i sd_i + s_i sd_i (T_i − m_i)/st_i. Methods in `lmpsens.quantile`; seeds: test shapes 20261116, θ draws 20261117, samples 20261118.

Accuracy: 168 shapes (u_L, u_R) = (1/ν_L, 1/ν_R) (99 theta draw, 40 uniform, 20 near 0, 8 clip edge, 1 base), z on [−9, 9] (4201 points, 4001 in [−7.5, 7.5]); exact reference `_jf_from_score`, 705,768 values in 1.3 s. Errors are those of the standardised value (T − m)/st that enters x: **abs** = |ΔT|/st (sd units), **rel** = |ΔT| / max(st, |T − m|) (relative, floored at 1 sd); max over shapes and |z| ≤ 7.5; 'beyond' = max rel over 7.5 < |z| ≤ 9. Clip box of the runs: u_L, u_R ∈ [0.002, 0.45].

Timing (serial, one thread, median over 40 θ draws): `for_shapes` + `copula_sample` for k = 99 buses and R = 60 samples per draw ('T only': the quantile evaluation without the Cholesky and moments). θ draws: `draw_theta`, all groups moving, allbus skew-t settings (`case118_is_prod.family_model('skewt')`); over the 40 draws u_L, u_R span [0.0020, 0.3292], 11 bus-values clipped. Build = once per run (grid) or inside each draw (table).

Fallback: buses with u_L or u_R outside the grid's range (default below 0.03) and |z| > 7.5 are computed exactly; 'fallback' = share of the k R values per draw, and the mean time of that exact part alone (included in ms per draw). Share of bus shapes with min(u_L, u_R) < 0.03: 2.3% in the timed draws (allbus settings, Δ_tail 0.045, Δ_skew 0.029); 4.1% under the case118_nested defaults (Δ_tail 0.052, Δ_skew 0.019, r = 0.3; 1000 draws × 99 buses, seed 20261119), 1.2% there at the 0.002 clip.

| method / design | build (s) | ms per draw | ms T only | fallback share | fallback ms | max rel | max rel, θ-draw shapes | max abs (sd) | max rel beyond | worst (u_L, u_R), z |
|---|---|---|---|---|---|---|---|---|---|---|
| direct | 0.00 | 15.22 | 15.02 | - | - | 0 | 0 | 0 | 0 | - |
| table | 0.00 | 63.39 | 63.17 | - | - | 2.6e-05 | 1.9e-06 | 1.1e+01 | 0 | (0.0020, 0.4500), z = +7.48 |
| raw T, uniform u, N=40 | 0.57 | 1.01 | 0.80 | 2.3% | 0.22 | 2.8e-03 | 2.4e-03 | 2.9e+02 | 0 | (0.0552, 0.0336), z = -1.03 |
| mean/sd, asinh, uniform u, N=40 | 0.57 | 1.21 | 1.00 | 2.3% | 0.22 | 8.5e-05 | 2.5e-06 | 1.2e+00 | 0 | (0.4251, 0.0335), z = +7.50 |
| mean/sd, asinh, log u, N=40 | 0.59 | 1.21 | 0.96 | 2.3% | 0.21 | 6.7e-04 | 1.3e-07 | 2.2e+02 | 0 | (0.4362, 0.1933), z = -4.50 |
| quantile, none, log u, N=40 | 0.61 | 1.49 | 1.29 | 2.3% | 0.21 | 3.0e-03 | 9.8e-05 | 9.7e+02 | 0 | (0.4362, 0.1933), z = -7.50 |
| quantile, asinh, uniform u, N=40 | 0.59 | 1.57 | 1.35 | 2.3% | 0.22 | 4.1e-05 | 3.4e-06 | 1.2e-04 | 0 | (0.4251, 0.0335), z = +7.50 |
| quantile, asinh, log u, N=10 | 0.04 | 1.56 | 1.37 | 2.3% | 0.23 | 1.1e-03 | 7.1e-05 | 2.8e+01 | 0 | (0.4251, 0.0335), z = +7.50 |
| quantile, asinh, log u, N=20 | 0.15 | 1.39 | 1.23 | 2.3% | 0.22 | 9.6e-06 | 6.0e-07 | 5.0e-01 | 0 | (0.4251, 0.0335), z = +7.50 |
| quantile, asinh, log u, N=30 | 0.32 | 1.52 | 1.33 | 2.3% | 0.22 | 3.4e-07 | 5.0e-08 | 3.4e-02 | 0 | (0.3967, 0.4322), z = +2.55 |
| quantile, asinh, log u, N=40, p=4 | 0.61 | 1.14 | 0.99 | 2.3% | 0.20 | 7.6e-06 | 2.5e-06 | 2.5e+00 | 0 | (0.4362, 0.1933), z = -7.50 |
| quantile, asinh, log u, N=40, n_z=101 | 0.31 | 1.45 | 1.22 | 2.3% | 0.23 | 9.5e-07 | 2.5e-07 | 5.1e-03 | 0 | (0.4251, 0.0335), z = -0.83 |
| chosen: quantile, asinh, log u, N=40, p=6, n_z=201 | 0.61 | 1.47 | 1.27 | 2.3% | 0.22 | 6.1e-08 | 1.6e-08 | 5.1e-03 | 0 | (0.4251, 0.0335), z = -0.86 |
| quantile, asinh, log u, N=40, n_z=301 | 0.91 | 1.66 | 1.43 | 2.3% | 0.21 | 4.4e-08 | 8.6e-09 | 5.1e-03 | 0 | (0.3967, 0.4322), z = +2.48 |
| quantile, asinh, log u, N=60 | 1.35 | 1.71 | 1.46 | 2.3% | 0.22 | 6.1e-08 | 1.6e-08 | 2.2e-04 | 0 | (0.4251, 0.0335), z = -0.86 |
| full clip box u >= 0.002, N=40 | 0.50 | 1.32 | 1.16 | 0.0% | 0.00 | 1.8e-06 | 9.2e-08 | 6.5e-02 | 0 | (0.0023, 0.0028), z = +7.50 |
| full clip box u >= 0.002, N=60 | 1.16 | 1.42 | 1.19 | 0.0% | 0.00 | 1.2e-06 | 1.6e-08 | 4.7e-03 | 0 | (0.0023, 0.0028), z = +7.50 |
| per-side 2-D (other side's u at base) | 0.63 | - | - | - | - | 6.7e+01 | 2.4e+00 | 5.4e+05 | 3.1e+00 | (0.0020, 0.0020), z = +0.00 |

By shape kind, max rel (chosen grid / table):

| shapes | chosen grid | table |
|---|---|---|
| theta draw | 1.6e-08 | 1.9e-06 |
| uniform | 6.1e-08 | 2.3e-05 |
| near 0 | 1.6e-08 | 2.0e-08 |
| clip edge | 4.5e-08 | 2.6e-05 |
| base | 6.4e-09 | 3.3e-07 |

Grid design (lmpsens.quantile.JFGrid): stores V = asinh((T − T(0)) / (T(1) − T(−1))) and dV/dz (exact, dT/dz = φ(z)/f(T)) on 201 z × 40 u_L × 40 u_R nodes; u ∈ [0.03, 0.45], nodes uniform in log(u + 0.01); 6-point Lagrange in each u, cubic Hermite in z, then sinh (included in the timings); T(0), T(±1) exact per shape (three betaincinv). Exact outside the u range and for |z| > 7.5.

## CDF shape derivatives for the scores

The scores use dF/da / φ(z) and dF/db / φ(z) at T(z) (`copula_score_parts`); `_jf_cdf_ab` takes central differences of the CDF (h = 1e-5 a). From the grid instead: at fixed z, F(T(z; a, b); a, b) = Φ(z), so dF/da / φ = −(dT/da) f(T) / φ(z), with dT/da from the derivative of the 6-point Lagrange interpolant in u (u = 1/(2a)) and Richardson central differences of the exact anchors T(0), T(±1) (`grid_cdf_ab`). Reference: Richardson-extrapolated central differences of the smaller tail (h = 1e-3 a and h/2, error O(h⁴)). Error = max over |z| ≤ 7.5 (1501 points) of |error| / max_z |reference|, the larger of the a and b parts; shapes (u_L, u_R): 0: (0.1250, 0.1345), 1: (0.0500, 0.0500), 2: (0.0300, 0.2000), 3: (0.3000, 0.1000), 4: (0.1000, 0.4000), 5: (0.4400, 0.4400) (0 = base).

| method | grid nodes N | shape 0 | shape 1 | shape 2 | shape 3 | shape 4 | shape 5 |
|---|---|---|---|---|---|---|---|
| _jf_cdf_ab / phi (current) | - | 1.8e-08 | 1.9e-08 | 1.9e-08 | 1.8e-08 | 1.8e-08 | 1.7e-08 |
| grid, -(dT/da) f / phi | 40 | 4.3e-08 | 3.0e-08 | 6.6e-06 | 3.8e-07 | 8.3e-07 | 1.1e-07 |
| grid, -(dT/da) f / phi | 60 | 9.4e-09 | 8.0e-09 | 9.3e-07 | 1.9e-08 | 3.5e-08 | 1.8e-07 |
| grid, -(dT/da) f / phi | 80 | 5.8e-09 | 7.8e-09 | 2.3e-07 | 2.5e-08 | 4.6e-08 | 1.4e-07 |

## Files

`accuracy.parquet`: design, method, shape, kind, u_L, u_R, max_abs_sd, max_rel, z_at_max, max_rel_beyond (one row per design and shape). `timing.parquet`: design, method, draw, t_draw, t_T, t_fallback (s), frac_fallback. `cdf_ab.parquet`: method, n_shape, shape, u_L, u_R, param, max_rel, z_at_max.
