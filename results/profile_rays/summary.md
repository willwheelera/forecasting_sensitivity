# Ray method benchmark: PJM 5-bus 3-D, 128 rotations x 12 directions per model

Wall-clock seconds per stage (perf_counter, no profiler). 'terms' is ray_terms without its OPF solves (walk, volume and flux terms); 'solve' is the OPF solves. 'us/ray' is total / rays.

| pass | model | rays | new solves | crossings per ray | grids | stop | terms | solve | total | us/ray |
|---|---|---|---|---|---|---|---|---|---|---|
| cold | Gaussian rho 0.5 | 1536 | 8 | 2.12 | 0.000 | 0.007 | 0.008 | 0.003 | 0.019 | 12 |
| cold | t4 rho 0.5 | 1536 | 44 | 4.85 | 0.000 | 0.056 | 0.136 | 0.015 | 0.207 | 135 |
| cold | t4 elliptical rho 0 | 1536 | 125 | 7.57 | 0.000 | 0.010 | 0.076 | 0.037 | 0.123 | 80 |
| warm | Gaussian rho 0.5 | 1536 | 0 | 2.11 | 0.000 | 0.007 | 0.008 | 0.000 | 0.015 | 10 |
| warm | t4 rho 0.5 | 1536 | 1 | 4.88 | 0.000 | 0.054 | 0.127 | 0.001 | 0.182 | 119 |
| warm | t4 elliptical rho 0 | 1536 | 4 | 7.60 | 0.000 | 0.010 | 0.075 | 0.002 | 0.087 | 56 |

Totals: cold 0.35 s (177 solves, 0.06 s of them), warm 0.28 s.
Warm cost 62 us per ray, averaged over the three models: 1e5 rays take about 6 s once the map is built.

## Profile of a warm pass, top 15 functions by own time

```
ncalls  tottime  percall  cumtime  percall filename:lineno(function)
       19    0.060    0.003    0.060    0.003 _continuous_distns.py:8080(_sf)
     3803    0.039    0.000    0.039    0.000 {method 'reduce' of 'numpy.ufunc' objects}
        8    0.025    0.003    0.149    0.019 distributions.py:341(scores)
        3    0.022    0.007    0.241    0.080 regions.py:630(ray_terms)
     2880    0.015    0.000    0.030    0.000 regions.py:467(contains)
        8    0.015    0.002    0.030    0.004 distributions.py:236(scores)
       35    0.014    0.000    0.053    0.002 regions.py:484(locate)
       10    0.012    0.001    0.012    0.001 _continuous_distns.py:8067(t_logpdf)
        3    0.010    0.003    0.068    0.023 regions.py:527(walk)
      145    0.009    0.000    0.009    0.000 {built-in method numpy._core._multiarray_umath.c_einsum}
      197    0.007    0.000    0.008    0.000 _linalg.py:374(solve)
       20    0.005    0.000    0.024    0.001 _distn_infrastructure.py:2093(logpdf)
       10    0.005    0.000    0.005    0.000 _continuous_distns.py:378(_norm_ppf)
       21    0.004    0.000    0.073    0.003 regions.py:600(sh)
        8    0.004    0.000    0.004    0.000 distributions.py:119(_t_dnu_logpdf)
```

Seed 20261102.
