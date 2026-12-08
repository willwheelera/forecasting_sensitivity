# Region look-up benchmark, 118-bus nested runs

PGLib IEEE 118-bus, k = 99 loaded buses, errors ξ in MW, prices in $/MWh. Samples: first 200 θ draws × R = 1000 of (plain) the plain nested Student-t 'all' run (results/case118_nested/allbus_t_B1000; θ seed 20269100, inner seed 20269200) and (is) the importance-sampling nested t run (results/case118_is; θ seed 20269100, inner seed 20261610; defensive mixture from that run's design.parquet). Every method is called once per draw (1000 samples), as in production. Serial, one thread (OMP/OpenBLAS 1, Gurobi Threads 1), one configuration at a time, nothing else heavy running; i9-13900H (hybrid CPU), WSL2.

Check of the regenerated samples (method A, cold) against the saved runs: plain: max |LMP − saved| 6e-12 $/MWh over 200,000 samples; is: max |LMP − saved| 2e-10 $/MWh over 200,000 samples, region keys differing 0.

Region identity: basis and nonpositive-load key, with the flows of the identical parallel lines (0-based Network lines 65/66 and 97/98) merged. When such a pair is at its limit either line's flow can be the basic variable: two keys for one region (same polytope and LMPs), and which one a solve returns depends on the warm start. Samples assigned to a different region than A (cold): 0 over all runs; differing from A only by such a parallel-line swap: 73 (sample-runs).

Repeat timings (same configuration rerun before a facet reduction; wall s, first / repeat): plain A K -1 cold 16.77–16.86; plain A K -1 warm 10.89–11.13; plain batch-region K -1 cold 25.02–25.52; plain batch-region K -1 warm 22.99–23.05; plain loop-basis K 100 cold 7.56–7.58; plain loop-basis K 100 warm 6.25–6.71; plain loop-walk K 0 cold 11.97–12.09; plain loop-walk K 0 warm 3.64–3.69.

## Region concentration

| data | regions | in one sample only | top 10 / 100 / 200 mass | samples outside the top 100 |
|---|---|---|---|---|
| is | 1393 | 705 | 0.867 / 0.976 / 0.986 | 0.024 |
| plain | 1289 | 647 | 0.867 / 0.978 / 0.988 | 0.022 |

## Unit costs

Basis-only OPF solve (Network.solve + VBasis key): 0.57 ms. Region solve with polytope (Network.region, or Regions.add for A): 4.27 ms. Least squares over the warm loop runs (lookup = c_iter · iterations + c_row · sample-row tests): c_iter = 26.9 µs per loop iteration, c_row = 4.17 ns per sample-row (≈ 1.94 µs per sample per 465-row region).


## Timings, is

lookup = wall − solve time; solve = all OPF time (region solves incl. polytope; basis solves). iterations = Python region-test iterations (head loop, batch blocks, walk groups, adjacency checks); median per draw in brackets. walk: samples walked / mean steps.

| method | rows | cache | wall (s) | lookup (s) | solve (s) | region solves | basis solves | iterations (median/draw) | leftovers | walk | stack (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A (Cache.assign) | full | cold | 17.3 | 11.3 | 6.03 | 1393 | 0 | 178,204 (962) | 2,332 | - | - |
| A (Cache.assign) | full | warm | 11.6 | 11.6 | 0.00 | 0 | 0 | 196,308 (1013) | 0 | - | - |
| loop K 0 + basis | full | cold | 110.3 | 0.61 | 109.7 | 0 | 200,000 | 0 (0) | 200,000 | - | - |
| loop K 0 + basis | full | warm | 114.2 | 0.64 | 113.6 | 0 | 200,000 | 0 (0) | 200,000 | - | - |
| loop K 5 + basis | full | cold | 37.8 | 1.55 | 36.2 | 6 | 64,507 | 995 (5) | 64,507 | - | - |
| loop K 5 + basis | full | warm | 38.5 | 1.57 | 36.9 | 0 | 63,834 | 1,000 (5) | 63,834 | - | - |
| loop K 10 + basis | full | cold | 17.8 | 1.83 | 16.0 | 12 | 27,396 | 1,990 (10) | 27,396 | - | - |
| loop K 10 + basis | full | warm | 19.2 | 1.88 | 17.4 | 0 | 26,585 | 2,000 (10) | 26,585 | - | - |
| loop K 20 + basis | full | cold | 10.8 | 2.13 | 8.66 | 25 | 14,776 | 3,980 (20) | 14,776 | - | - |
| loop K 20 + basis | full | warm | 11.2 | 2.15 | 9.09 | 0 | 13,857 | 4,000 (20) | 13,857 | - | - |
| loop K 50 + basis | full | cold | 8.12 | 2.83 | 5.30 | 77 | 8,636 | 9,950 (50) | 8,636 | - | - |
| loop K 50 + basis | full | warm | 7.78 | 2.88 | 4.90 | 0 | 7,591 | 10,000 (50) | 7,591 | - | - |
| loop K 100 + basis | full | cold | 7.87 | 3.71 | 4.16 | 172 | 5,900 | 19,891 (100) | 5,900 | - | - |
| loop K 100 + basis | full | warm | 6.88 | 3.73 | 3.15 | 0 | 4,740 | 20,000 (100) | 4,740 | - | - |
| loop K 200 + basis | full | cold | 8.78 | 5.03 | 3.75 | 322 | 4,036 | 39,464 (200) | 4,036 | - | - |
| loop K 200 + basis | full | warm | 6.87 | 5.04 | 1.84 | 0 | 2,745 | 40,000 (200) | 2,745 | - | - |
| loop K 0 + walk | full | cold | 12.8 | 3.85 | 8.97 | 2233 | 0 | 31,943 (150) | 200,000 | 200,000 / 1.64 | - |
| loop K 0 + walk | full | warm | 3.76 | 3.75 | 0.01 | 3 | 0 | 34,173 (158) | 200,000 | 200,000 / 1.64 | - |
| loop K 5 + walk | full | cold | 12.8 | 3.69 | 9.13 | 2230 | 0 | 32,904 (154) | 64,429 | 64,429 / 2.27 | - |
| loop K 5 + walk | full | warm | 3.57 | 3.56 | 0.01 | 2 | 0 | 35,136 (163) | 63,834 | 63,834 / 2.28 | - |
| loop K 10 + walk | full | cold | 13.1 | 3.73 | 9.41 | 2228 | 0 | 33,406 (156) | 27,331 | 27,331 / 2.73 | - |
| loop K 10 + walk | full | warm | 3.49 | 3.49 | 0.00 | 0 | 0 | 35,635 (166) | 26,585 | 26,585 / 2.75 | - |
| loop K 20 + walk | full | cold | 13.1 | 3.71 | 9.35 | 2229 | 0 | 32,101 (153) | 14,695 | 14,695 / 2.85 | - |
| loop K 20 + walk | full | warm | 3.61 | 3.61 | 0.00 | 0 | 0 | 34,318 (160) | 13,857 | 13,857 / 2.89 | - |
| loop K 50 + walk | full | cold | 13.4 | 4.06 | 9.38 | 2220 | 0 | 30,748 (144) | 8,554 | 8,554 / 2.92 | - |
| loop K 50 + walk | full | warm | 3.95 | 3.95 | 0.00 | 0 | 0 | 32,832 (155) | 7,591 | 7,591 / 3.01 | - |
| loop K 100 + walk | full | cold | 14.0 | 4.70 | 9.27 | 2192 | 0 | 35,581 (172) | 5,821 | 5,821 / 3.01 | - |
| loop K 100 + walk | full | warm | 4.58 | 4.57 | 0.01 | 2 | 0 | 37,410 (177) | 4,738 | 4,738 / 3.16 | - |
| loop K 200 + walk | full | cold | 14.9 | 5.86 | 9.00 | 2131 | 0 | 50,705 (248) | 3,941 | 3,941 / 3.11 | - |
| loop K 200 + walk | full | warm | 5.73 | 5.71 | 0.02 | 5 | 0 | 52,402 (253) | 2,743 | 2,743 / 3.39 | - |
| batch K all, m 0.1 + region | full | cold | 32.9 | 26.7 | 6.24 | 1393 | 0 | 4,384 (20) | 2,332 | - | 9.30 |
| batch K all, m 0.1 + region | full | warm | 32.3 | 32.3 | 0.00 | 0 | 0 | 3,213 (16) | 0 | - | 13.17 |
| batch K all, m 0.01 + region | full | cold | 28.3 | 21.8 | 6.46 | 1393 | 0 | 6,669 (32) | 2,332 | - | 8.78 |
| batch K all, m 0.01 + region | full | warm | 26.1 | 26.1 | 0.00 | 0 | 0 | 5,413 (27) | 0 | - | 12.56 |
| double cap 256, mass 0.99 + basis | full | cold | 13.1 | 9.37 | 3.72 | 357 | 3,679 | 1,731 (9) | 3,679 | - | 1.88 |
| double cap 256, mass 0.99 + basis | full | warm | 10.8 | 9.47 | 1.36 | 0 | 2,229 | 1,799 (9) | 2,229 | - | 1.89 |
| double cap 256, mass 0.999 + basis | full | cold | 13.4 | 9.60 | 3.84 | 390 | 3,583 | 1,779 (9) | 3,583 | - | 2.01 |
| double cap 256, mass 0.999 + basis | full | warm | 11.2 | 9.75 | 1.41 | 0 | 2,229 | 1,799 (9) | 2,229 | - | 1.98 |
| double cap 1024, mass 0.99 + basis | full | cold | 13.5 | 9.65 | 3.81 | 374 | 3,593 | 1,731 (9) | 3,593 | - | 2.04 |
| double cap 1024, mass 0.99 + basis | full | warm | 11.7 | 10.3 | 1.40 | 0 | 2,073 | 1,799 (9) | 2,073 | - | 2.17 |
| double cap 1024, mass 0.999 + basis | full | cold | 25.7 | 19.6 | 6.17 | 1061 | 2,457 | 2,519 (13) | 2,457 | - | 7.01 |
| double cap 1024, mass 0.999 + basis | full | warm | 21.3 | 21.0 | 0.31 | 5 | 411 | 2,750 (14) | 411 | - | 7.79 |
| double cap 2048, mass 0.99 + basis | full | cold | 13.5 | 9.66 | 3.86 | 374 | 3,593 | 1,731 (9) | 3,593 | - | 1.95 |
| double cap 2048, mass 0.99 + basis | full | warm | 11.3 | 9.87 | 1.46 | 0 | 2,073 | 1,799 (9) | 2,073 | - | 2.00 |
| double cap 2048, mass 0.999 + basis | full | cold | 26.3 | 19.7 | 6.67 | 1192 | 2,441 | 2,530 (13) | 2,441 | - | 7.16 |
| double cap 2048, mass 0.999 + basis | full | warm | 22.3 | 22.1 | 0.25 | 1 | 334 | 2,776 (14) | 334 | - | 8.36 |

## Timings, plain

lookup = wall − solve time; solve = all OPF time (region solves incl. polytope; basis solves). iterations = Python region-test iterations (head loop, batch blocks, walk groups, adjacency checks); median per draw in brackets. walk: samples walked / mean steps.

| method | rows | cache | wall (s) | lookup (s) | solve (s) | region solves | basis solves | iterations (median/draw) | leftovers | walk | stack (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A (Cache.assign) | full | cold | 16.8 | 10.8 | 5.95 | 1289 | 0 | 163,268 (863) | 2,232 | - | - |
| A (Cache.assign) | full | warm | 11.1 | 11.1 | 0.00 | 0 | 0 | 177,982 (918) | 0 | - | - |
| loop K 0 + basis | full | cold | 111.2 | 0.64 | 110.5 | 0 | 200,000 | 0 (0) | 200,000 | - | - |
| loop K 0 + basis | full | warm | 112.3 | 0.75 | 111.6 | 0 | 200,000 | 0 (0) | 200,000 | - | - |
| loop K 5 + basis | full | cold | 37.3 | 1.55 | 35.8 | 5 | 64,804 | 995 (5) | 64,804 | - | - |
| loop K 5 + basis | full | warm | 36.8 | 1.52 | 35.2 | 0 | 64,166 | 1,000 (5) | 64,166 | - | - |
| loop K 10 + basis | full | cold | 17.3 | 1.84 | 15.4 | 12 | 27,412 | 1,990 (10) | 27,412 | - | - |
| loop K 10 + basis | full | warm | 18.6 | 1.87 | 16.7 | 0 | 26,581 | 2,000 (10) | 26,581 | - | - |
| loop K 20 + basis | full | cold | 10.6 | 2.20 | 8.42 | 22 | 14,585 | 3,980 (20) | 14,585 | - | - |
| loop K 20 + basis | full | warm | 11.0 | 2.23 | 8.74 | 0 | 13,682 | 4,000 (20) | 13,682 | - | - |
| loop K 50 + basis | full | cold | 7.92 | 2.85 | 5.07 | 82 | 8,305 | 9,950 (50) | 8,305 | - | - |
| loop K 50 + basis | full | warm | 7.58 | 2.90 | 4.69 | 0 | 7,234 | 10,000 (50) | 7,234 | - | - |
| loop K 100 + basis | full | cold | 7.56 | 3.69 | 3.87 | 170 | 5,532 | 19,894 (100) | 5,532 | - | - |
| loop K 100 + basis | full | warm | 6.71 | 3.75 | 2.97 | 0 | 4,392 | 20,000 (100) | 4,392 | - | - |
| loop K 200 + basis | full | cold | 8.82 | 5.11 | 3.71 | 323 | 3,785 | 39,473 (200) | 3,785 | - | - |
| loop K 200 + basis | full | warm | 6.76 | 5.07 | 1.69 | 0 | 2,469 | 40,000 (200) | 2,469 | - | - |
| loop K 0 + walk | full | cold | 12.0 | 3.84 | 8.13 | 1985 | 0 | 30,941 (150) | 200,000 | 200,000 / 1.65 | - |
| loop K 0 + walk | full | warm | 3.69 | 3.67 | 0.02 | 4 | 0 | 32,922 (160) | 200,000 | 200,000 / 1.65 | - |
| loop K 5 + walk | full | cold | 11.7 | 3.60 | 8.11 | 1984 | 0 | 31,918 (155) | 64,718 | 64,718 / 2.27 | - |
| loop K 5 + walk | full | warm | 3.48 | 3.47 | 0.01 | 3 | 0 | 33,903 (165) | 64,166 | 64,166 / 2.28 | - |
| loop K 10 + walk | full | cold | 11.9 | 3.62 | 8.31 | 1983 | 0 | 32,433 (158) | 27,348 | 27,348 / 2.72 | - |
| loop K 10 + walk | full | warm | 3.48 | 3.47 | 0.01 | 2 | 0 | 34,411 (167) | 26,581 | 26,581 / 2.73 | - |
| loop K 20 + walk | full | cold | 11.9 | 3.67 | 8.23 | 1983 | 0 | 31,165 (152) | 14,499 | 14,499 / 2.84 | - |
| loop K 20 + walk | full | warm | 3.54 | 3.53 | 0.01 | 2 | 0 | 33,154 (160) | 13,682 | 13,682 / 2.88 | - |
| loop K 50 + walk | full | cold | 12.3 | 4.00 | 8.34 | 1977 | 0 | 29,791 (142) | 8,206 | 8,206 / 2.90 | - |
| loop K 50 + walk | full | warm | 3.89 | 3.88 | 0.01 | 2 | 0 | 31,632 (150) | 7,234 | 7,234 / 2.99 | - |
| loop K 100 + walk | full | cold | 12.8 | 4.60 | 8.18 | 1940 | 0 | 34,528 (165) | 5,438 | 5,438 / 3.01 | - |
| loop K 100 + walk | full | warm | 4.41 | 4.39 | 0.03 | 6 | 0 | 36,278 (173) | 4,392 | 4,392 / 3.20 | - |
| loop K 200 + walk | full | cold | 13.9 | 5.82 | 8.12 | 1872 | 0 | 49,805 (247) | 3,682 | 3,682 / 3.05 | - |
| loop K 200 + walk | full | warm | 5.56 | 5.53 | 0.03 | 7 | 0 | 51,242 (250) | 2,470 | 2,470 / 3.34 | - |
| batch K all, m 0.1 + region | full | cold | 30.2 | 24.4 | 5.72 | 1289 | 0 | 4,153 (19) | 2,232 | - | 8.13 |
| batch K all, m 0.1 + region | full | warm | 29.3 | 29.3 | 0.00 | 0 | 0 | 3,097 (16) | 0 | - | 11.63 |
| batch K all, m 0.01 + region | full | cold | 25.5 | 19.5 | 6.06 | 1289 | 0 | 6,513 (31) | 2,232 | - | 7.54 |
| batch K all, m 0.01 + region | full | warm | 23.0 | 23.0 | 0.00 | 0 | 0 | 5,272 (27) | 0 | - | 10.57 |
| batch K 20, m 0.1 + basis | full | cold | 10.8 | 2.71 | 8.05 | 22 | 14,585 | 1,588 (8) | 14,585 | - | 0.04 |
| batch K 20, m 0.1 + basis | full | warm | 10.3 | 2.72 | 7.54 | 0 | 13,682 | 1,600 (8) | 13,682 | - | 0.01 |
| batch K 20, m 0.01 + basis | full | cold | 10.6 | 2.48 | 8.14 | 22 | 14,585 | 3,030 (15) | 14,585 | - | 0.01 |
| batch K 20, m 0.01 + basis | full | warm | 10.2 | 2.50 | 7.73 | 0 | 13,682 | 3,000 (15) | 13,682 | - | 0.00 |
| batch K 50, m 0.1 + basis | full | cold | 9.67 | 4.60 | 5.07 | 82 | 8,305 | 1,589 (8) | 8,305 | - | 0.30 |
| batch K 50, m 0.1 + basis | full | warm | 9.35 | 4.66 | 4.69 | 0 | 7,234 | 1,600 (8) | 7,234 | - | 0.19 |
| batch K 50, m 0.01 + basis | full | cold | 8.64 | 3.56 | 5.08 | 82 | 8,305 | 3,632 (18) | 8,305 | - | 0.15 |
| batch K 50, m 0.01 + basis | full | warm | 8.25 | 3.47 | 4.78 | 0 | 7,234 | 3,600 (18) | 7,234 | - | 0.06 |
| batch K 100, m 0.1 + basis | full | cold | 12.2 | 8.18 | 3.98 | 170 | 5,532 | 1,596 (8) | 5,532 | - | 0.75 |
| batch K 100, m 0.1 + basis | full | warm | 11.7 | 8.72 | 2.98 | 0 | 4,392 | 1,610 (8) | 4,392 | - | 0.73 |
| batch K 100, m 0.01 + basis | full | cold | 8.86 | 4.86 | 4.01 | 170 | 5,532 | 3,992 (20) | 5,532 | - | 0.48 |
| batch K 100, m 0.01 + basis | full | warm | 8.10 | 4.97 | 3.13 | 0 | 4,392 | 4,000 (20) | 4,392 | - | 0.39 |
| batch K 200, m 0.1 + basis | full | cold | 15.9 | 12.2 | 3.69 | 323 | 3,785 | 1,900 (9) | 3,785 | - | 1.67 |
| batch K 200, m 0.1 + basis | full | warm | 15.1 | 13.4 | 1.67 | 0 | 2,469 | 2,064 (10) | 2,469 | - | 1.70 |
| batch K 200, m 0.01 + basis | full | cold | 10.7 | 7.06 | 3.63 | 323 | 3,785 | 4,193 (21) | 3,785 | - | 1.20 |
| batch K 200, m 0.01 + basis | full | warm | 8.73 | 7.02 | 1.71 | 0 | 2,469 | 4,198 (21) | 2,469 | - | 1.14 |
| batch K 20, m 0.01 + walk | full | cold | 12.4 | 4.11 | 8.33 | 1983 | 0 | 30,215 (148) | 14,499 | 14,499 / 2.84 | 0.01 |
| batch K 20, m 0.01 + walk | full | warm | 4.00 | 3.99 | 0.01 | 2 | 0 | 32,154 (155) | 13,682 | 13,682 / 2.88 | 0.00 |
| batch K 100, m 0.01 + walk | full | cold | 14.2 | 5.77 | 8.43 | 1940 | 0 | 18,620 (86) | 5,438 | 5,438 / 3.01 | 0.47 |
| batch K 100, m 0.01 + walk | full | warm | 5.52 | 5.50 | 0.03 | 6 | 0 | 20,278 (93) | 4,392 | 4,392 / 3.20 | 0.36 |
| double cap 256, mass 0.99 + basis | full | cold | 12.0 | 8.57 | 3.44 | 339 | 3,560 | 1,588 (8) | 3,560 | - | 1.73 |
| double cap 256, mass 0.99 + basis | full | warm | 10.1 | 8.92 | 1.23 | 1 | 2,066 | 1,600 (8) | 2,066 | - | 1.81 |
| double cap 256, mass 0.999 + basis | full | cold | 13.0 | 9.37 | 3.59 | 386 | 3,380 | 1,776 (9) | 3,380 | - | 2.06 |
| double cap 256, mass 0.999 + basis | full | warm | 10.7 | 9.42 | 1.24 | 0 | 2,012 | 1,799 (9) | 2,012 | - | 2.00 |
| double cap 1024, mass 0.99 + basis | full | cold | 12.4 | 8.88 | 3.55 | 339 | 3,560 | 1,588 (8) | 3,560 | - | 1.77 |
| double cap 1024, mass 0.99 + basis | full | warm | 10.6 | 9.22 | 1.41 | 1 | 2,066 | 1,600 (8) | 2,066 | - | 1.90 |
| double cap 1024, mass 0.999 + basis | full | cold | 23.7 | 17.8 | 5.86 | 1042 | 2,329 | 2,425 (13) | 2,329 | - | 6.59 |
| double cap 1024, mass 0.999 + basis | full | warm | 20.6 | 20.4 | 0.23 | 0 | 326 | 2,625 (14) | 326 | - | 7.67 |
| double cap 2048, mass 0.99 + basis | full | cold | 12.7 | 9.10 | 3.62 | 339 | 3,560 | 1,588 (8) | 3,560 | - | 1.77 |
| double cap 2048, mass 0.99 + basis | full | warm | 11.0 | 9.54 | 1.46 | 1 | 2,066 | 1,600 (8) | 2,066 | - | 1.93 |
| double cap 2048, mass 0.999 + basis | full | cold | 24.4 | 18.2 | 6.18 | 1084 | 2,324 | 2,425 (13) | 2,324 | - | 6.53 |
| double cap 2048, mass 0.999 + basis | full | warm | 20.6 | 20.3 | 0.26 | 5 | 326 | 2,625 (14) | 326 | - | 7.54 |
| A (Cache.assign) | facets top 200 (reduction 204 s) | warm | 8.65 | 8.65 | 0.00 | 0 | 0 | 175,749 (908) | 0 | - | - |
| loop K 0 + walk | facets top 200 (reduction 203 s) | warm | 2.51 | 2.48 | 0.02 | 5 | 0 | 32,921 (160) | 200,000 | 200,000 / 1.65 | - |
| loop K 100 + basis | facets top 200 (reduction 144 s) | warm | 4.69 | 2.15 | 2.54 | 0 | 4,381 | 20,000 (100) | 4,381 | - | - |
| batch K all, m 0.01 + region | facets top 200 (reduction 201 s) | warm | 18.3 | 18.3 | 0.00 | 0 | 0 | 5,243 (27) | 0 | - | 8.64 |

## Crossover and rarity threshold (loop K + basis)

Keeping region j at rank K in the searched list costs, per draw, one loop iteration while any sample is left plus one test per sample still unassigned; dropping it costs one basis solve per sample it holds. Over N samples in D = N / R draws: keep iff p_j N t_basis > D c_iter + N q_{j−1} c_row rows_j, i.e. p_j > p* = (c_iter / R + q_{j−1} c_row rows_j) / t_basis, q_{j−1} = mass outside the top j − 1.

| data | K* (model: last rank with p_j > p*) | p* at K* | samples per draw at p* | best K measured (cold / warm wall) |
|---|---|---|---|---|
| is | 134 | 1.12e-04 | 0.112 | 100 / 200 |
| plain | 139 | 1.04e-04 | 0.104 | 100 / 100 |

## Facets (non-redundant rows)

Top regions by count after A's cold pass. Rows = basis-derived rows with a nonzero ξ coefficient.

| data | regions | rows median (range) | facets median (range) | facets / rows | LPs per region | seconds per region |
|---|---|---|---|---|---|---|
| plain | 200 | 465 (463–465) | 257 (240–264) | 0.553 | 363 | 1.02 |

## Walk (K = 0) with facet reduction above a probability threshold

Rows of a region are replaced by its facets (facet_rows_fast: duplicate rows dropped, rays from the Chebyshev centre, then Clarkson LPs over the facets found so far) once its estimated probability (running count / samples so far) reaches the threshold. Online: from an empty cache, checked after every draw (count >= 5 as well), reduction time inside the wall time. Warm: one cold pass without reduction, then, largest threshold first, the extra regions reduced (one-off time, cumulative) and a timed pass over the same samples. Reference: the unreduced walk ('none'). lookup = wall − solve − in-run reduction.

Walk parts (share of the walk's own time, region solves excluded): matmul = X A^T for the samples in a region (shared by the containment test and the exit facet); contain = the row comparison; exit = ratio and argmin over rows; neighbour = polytope tests of the candidate regions just past the exit; other = Python overhead (grouping by region, loops over exit rows, adjacency look-ups).

Saving = lookup of the unreduced warm pass of the same run minus this pass's lookup (s per 200k); payback = one-off reduction time / saving per sample (samples needed before the reduction pays).

### is

Regions above each threshold at the end of the run (A's assignment): 1%: 10, 0.3%: 20, 0.1%: 32, 0.03%: 71.

| mode | threshold | cache | regions reduced | wall (s) | lookup (s) | solve (s) | reduction (s) | payback (samples) | walk: matmul / contain / exit / neighbour / other | mismatches |
|---|---|---|---|---|---|---|---|---|---|---|
| online | 1% | cold | 16 | 19.7 | 2.89 | 9.11 | 7.7 | - | 2.88 s: 27% / 8% / 18% / 25% / 22% | 0 |
| online | 0.3% | cold | 26 | 24.6 | 2.81 | 9.16 | 12.7 | - | 2.80 s: 28% / 7% / 16% / 25% / 24% | 0 |
| online | 0.1% | cold | 43 | 33.5 | 2.83 | 9.37 | 21.3 | - | 2.82 s: 27% / 8% / 16% / 24% / 24% | 0 |
| online | 0.03% | cold | 84 | 54.5 | 2.75 | 9.39 | 42.3 | - | 2.74 s: 27% / 8% / 16% / 24% / 25% | 0 |
| none | - | cold | 0 | 13.1 | 3.79 | 9.34 | 0.0 | - | 3.78 s: 31% / 8% / 16% / 27% / 18% | 0 |
| none | - | warm | 0 | 3.64 | 3.63 | 0.01 | 0.0 | - | 3.61 s: 32% / 8% / 15% / 29% / 16% | 0 |
| warm | 1% | warm | 10 | 2.77 | 2.75 | 0.02 | 5.0 (one-off, cumulative) | 1,150,378 | 2.74 s: 29% / 7% / 15% / 29% / 20% | 0 |
| warm | 0.3% | warm | 20 | 2.72 | 2.71 | 0.01 | 10.0 (one-off, cumulative) | 2,179,921 | 2.69 s: 29% / 7% / 16% / 28% / 20% | 0 |
| warm | 0.1% | warm | 32 | 2.64 | 2.63 | 0.01 | 16.0 (one-off, cumulative) | 3,192,137 | 2.61 s: 28% / 7% / 16% / 28% / 20% | 0 |
| warm | 0.03% | warm | 71 | 2.61 | 2.60 | 0.01 | 35.8 (one-off, cumulative) | 6,932,817 | 2.58 s: 28% / 8% / 17% / 27% / 21% | 0 |

Online reduction: 0.50 s per region (facet_rows_fast).


#### is: forecast region and top 5 regions reduced (separate run, 1000 samples per call)

The forecast region (region of ξ = 0, where every walk starts) is rank 2 by count: 14.2% of the samples (top region 18.0%). The walk tests it 200,000 times in the cold pass (200,000 samples walked): once per sample, as the start region, and never again.

| mode | cache | regions reduced (rows → facets) | one-off reduction (s) | wall (s) | lookup (s) | solve (s) | saving vs none (s) | payback (samples) | samples whose membership in a reduced region changes | mismatches |
|---|---|---|---|---|---|---|---|---|---|---|
| none | empty | 0 | - | 13.4 | 3.89 | 9.55 | - | - | - | 0 |
| none | full | 0 | - | 3.67 | 3.66 | 0.01 | - | - | - | 0 |
| forecast | full | 1 (465->255) | 0.54 | 3.35 | 3.34 | 0.01 | 0.32 | 334,215 | 0 | 0 |
| top 5 | full | 5 (465->255,465->254,463->255,465->259,463->259) | 1.92 | 3.06 | 3.05 | 0.01 | 0.61 | 628,641 | 0 | 0 |
| forecast reduced before sampling | empty | 1 | 0.54 | 13.2 | 3.62 | 9.59 | 0.27 | 398,910 | - | 0 |
### plain

Regions above each threshold at the end of the run (A's assignment): 1%: 10, 0.3%: 21, 0.1%: 31, 0.03%: 71.

| mode | threshold | cache | regions reduced | wall (s) | lookup (s) | solve (s) | reduction (s) | payback (samples) | walk: matmul / contain / exit / neighbour / other | mismatches |
|---|---|---|---|---|---|---|---|---|---|---|
| online | 1% | cold | 17 | 19.2 | 2.84 | 8.16 | 8.2 | - | 2.83 s: 27% / 8% / 18% / 24% / 22% | 0 |
| online | 0.3% | cold | 24 | 22.9 | 2.83 | 8.30 | 11.8 | - | 2.82 s: 28% / 7% / 16% / 25% / 24% | 0 |
| online | 0.1% | cold | 40 | 31.5 | 2.84 | 8.50 | 20.2 | - | 2.82 s: 27% / 8% / 16% / 24% / 24% | 0 |
| online | 0.03% | cold | 84 | 53.8 | 2.74 | 8.33 | 42.7 | - | 2.73 s: 27% / 8% / 17% / 24% / 24% | 0 |
| none | - | cold | 0 | 12.1 | 3.77 | 8.38 | 0.0 | - | 3.76 s: 31% / 8% / 16% / 27% / 18% | 0 |
| none | - | warm | 0 | 3.52 | 3.51 | 0.02 | 0.0 | - | 3.49 s: 32% / 8% / 15% / 29% / 16% | 0 |
| warm | 1% | warm | 10 | 2.72 | 2.71 | 0.02 | 5.0 (one-off, cumulative) | 1,243,368 | 2.69 s: 29% / 7% / 15% / 29% / 20% | 0 |
| warm | 0.3% | warm | 21 | 2.66 | 2.64 | 0.02 | 10.5 (one-off, cumulative) | 2,418,455 | 2.62 s: 29% / 7% / 16% / 28% / 20% | 0 |
| warm | 0.1% | warm | 31 | 2.59 | 2.58 | 0.02 | 15.5 (one-off, cumulative) | 3,338,362 | 2.56 s: 29% / 7% / 16% / 28% / 20% | 0 |
| warm | 0.03% | warm | 71 | 2.51 | 2.50 | 0.02 | 35.6 (one-off, cumulative) | 7,054,720 | 2.48 s: 28% / 8% / 17% / 27% / 20% | 0 |

Online reduction: 0.50 s per region (facet_rows_fast), against 1.02 s (median) for one LP per row (facets section).


#### plain: forecast region and top 5 regions reduced (separate run, 1000 samples per call)

The forecast region (region of ξ = 0, where every walk starts) is rank 2 by count: 14.1% of the samples (top region 17.8%). The walk tests it 200,000 times in the cold pass (200,000 samples walked): once per sample, as the start region, and never again.

| mode | cache | regions reduced (rows → facets) | one-off reduction (s) | wall (s) | lookup (s) | solve (s) | saving vs none (s) | payback (samples) | samples whose membership in a reduced region changes | mismatches |
|---|---|---|---|---|---|---|---|---|---|---|
| none | empty | 0 | - | 11.9 | 3.90 | 8.04 | - | - | - | 0 |
| none | full | 0 | - | 3.76 | 3.73 | 0.02 | - | - | - | 0 |
| forecast | full | 1 (465->255) | 0.49 | 3.28 | 3.26 | 0.02 | 0.47 | 208,772 | 0 | 0 |
| top 5 | full | 5 (465->255,465->254,463->255,465->259,463->259) | 1.90 | 2.91 | 2.89 | 0.02 | 0.84 | 452,044 | 0 | 0 |
| forecast reduced before sampling | empty | 1 | 0.52 | 12.1 | 3.59 | 8.49 | 0.31 | 336,705 | - | 0 |

## Walk (K = 0) against samples per look-up call

The same 200k samples in their original order, split into consecutive calls of each size (a call may span several θ draws; regions do not depend on θ). Per size a fresh cache: empty (cold), then the same samples again with every region stored (full), then with the regions above 1% estimated probability reduced to their facets (one-off reduction time in brackets, not in the pass). Times in s per 200k samples. Iterations = Python region-test groups (walk groups and neighbour checks).

### is

| samples per call | calls | cache | rows | wall | lookup | solve | iterations per call | iterations per sample | mean walk steps | mismatches |
|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 8,000 | empty | full | 20.5 | 10.9 | 9.62 | 25.2 | 1.006 | 1.64 | 0 |
| 25 | 8,000 | full | full | 10.5 | 10.5 | 0.02 | 25.4 | 1.018 | 1.64 | 0 |
| 25 | 8,000 | full | facets > 1% (10; 5.0 s) | 8.54 | 8.52 | 0.02 | 25.4 | 1.018 | 1.64 | 0 |
| 60 | 3,334 | empty | full | 17.4 | 7.75 | 9.64 | 36.7 | 0.612 | 1.64 | 0 |
| 60 | 3,334 | full | full | 7.26 | 7.24 | 0.02 | 37.4 | 0.623 | 1.64 | 0 |
| 60 | 3,334 | full | facets > 1% (10; 5.1 s) | 5.78 | 5.75 | 0.03 | 37.4 | 0.623 | 1.64 | 0 |
| 250 | 800 | empty | full | 14.6 | 5.11 | 9.53 | 74.8 | 0.299 | 1.64 | 0 |
| 250 | 800 | full | full | 4.75 | 4.73 | 0.02 | 77.6 | 0.310 | 1.64 | 0 |
| 250 | 800 | full | facets > 1% (10; 5.1 s) | 3.75 | 3.72 | 0.03 | 77.6 | 0.310 | 1.64 | 0 |
| 1,000 | 200 | empty | full | 13.3 | 3.86 | 9.42 | 159.7 | 0.160 | 1.64 | 0 |
| 1,000 | 200 | full | full | 3.68 | 3.67 | 0.01 | 170.9 | 0.171 | 1.64 | 0 |
| 1,000 | 200 | full | facets > 1% (10; 5.1 s) | 2.90 | 2.88 | 0.02 | 170.9 | 0.171 | 1.64 | 0 |
| 2,500 | 80 | empty | full | 12.9 | 3.53 | 9.40 | 280.6 | 0.112 | 1.64 | 0 |
| 2,500 | 80 | full | full | 3.35 | 3.34 | 0.01 | 308.4 | 0.123 | 1.64 | 0 |
| 2,500 | 80 | full | facets > 1% (10; 5.1 s) | 2.51 | 2.49 | 0.02 | 308.4 | 0.123 | 1.64 | 0 |
| 10,000 | 20 | empty | full | 12.6 | 3.21 | 9.41 | 610.3 | 0.061 | 1.64 | 0 |
| 10,000 | 20 | full | full | 3.23 | 3.21 | 0.01 | 721.8 | 0.072 | 1.64 | 0 |
| 10,000 | 20 | full | facets > 1% (10; 4.9 s) | 2.26 | 2.24 | 0.03 | 721.7 | 0.072 | 1.64 | 0 |
| 40,000 | 5 | empty | full | 13.4 | 3.60 | 9.78 | 1179.8 | 0.029 | 1.64 | 0 |
| 40,000 | 5 | full | full | 3.44 | 3.42 | 0.02 | 1626.2 | 0.041 | 1.64 | 0 |
| 40,000 | 5 | full | facets > 1% (10; 5.1 s) | 2.20 | 2.17 | 0.04 | 1625.6 | 0.041 | 1.64 | 0 |
### plain

| samples per call | calls | cache | rows | wall | lookup | solve | iterations per call | iterations per sample | mean walk steps | mismatches |
|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 8,000 | empty | full | 18.8 | 10.4 | 8.39 | 25.2 | 1.006 | 1.65 | 0 |
| 25 | 8,000 | full | full | 10.1 | 10.1 | 0.02 | 25.4 | 1.016 | 1.65 | 0 |
| 25 | 8,000 | full | facets > 1% (10; 4.9 s) | 8.10 | 8.09 | 0.02 | 25.4 | 1.016 | 1.65 | 0 |
| 60 | 3,334 | empty | full | 15.6 | 7.35 | 8.29 | 36.6 | 0.610 | 1.65 | 0 |
| 60 | 3,334 | full | full | 7.07 | 7.05 | 0.02 | 37.2 | 0.620 | 1.65 | 0 |
| 60 | 3,334 | full | facets > 1% (10; 5.0 s) | 5.56 | 5.54 | 0.02 | 37.2 | 0.620 | 1.65 | 0 |
| 250 | 800 | empty | full | 13.3 | 4.97 | 8.36 | 73.9 | 0.295 | 1.65 | 0 |
| 250 | 800 | full | full | 4.65 | 4.64 | 0.01 | 76.3 | 0.305 | 1.65 | 0 |
| 250 | 800 | full | facets > 1% (10; 5.0 s) | 3.57 | 3.56 | 0.01 | 76.3 | 0.305 | 1.65 | 0 |
| 1,000 | 200 | empty | full | 12.2 | 3.81 | 8.40 | 154.7 | 0.155 | 1.65 | 0 |
| 1,000 | 200 | full | full | 3.68 | 3.65 | 0.02 | 164.6 | 0.165 | 1.65 | 0 |
| 1,000 | 200 | full | facets > 1% (10; 5.0 s) | 2.78 | 2.76 | 0.02 | 164.6 | 0.165 | 1.65 | 0 |
| 2,500 | 80 | empty | full | 11.7 | 3.40 | 8.35 | 268.4 | 0.107 | 1.65 | 0 |
| 2,500 | 80 | full | full | 3.47 | 3.45 | 0.02 | 293.2 | 0.117 | 1.65 | 0 |
| 2,500 | 80 | full | facets > 1% (10; 5.0 s) | 2.40 | 2.38 | 0.02 | 293.2 | 0.117 | 1.65 | 0 |
| 10,000 | 20 | empty | full | 11.7 | 3.31 | 8.39 | 572.3 | 0.057 | 1.65 | 0 |
| 10,000 | 20 | full | full | 3.10 | 3.08 | 0.02 | 671.4 | 0.067 | 1.65 | 0 |
| 10,000 | 20 | full | facets > 1% (10; 5.0 s) | 2.12 | 2.10 | 0.02 | 671.4 | 0.067 | 1.65 | 0 |
| 40,000 | 5 | empty | full | 11.8 | 3.43 | 8.40 | 1078.8 | 0.027 | 1.65 | 0 |
| 40,000 | 5 | full | full | 3.23 | 3.21 | 0.02 | 1475.0 | 0.037 | 1.65 | 0 |
| 40,000 | 5 | full | facets > 1% (10; 5.1 s) | 2.09 | 2.07 | 0.02 | 1475.0 | 0.037 | 1.65 | 0 |

## Files

`timings.parquet`: one row per data, config, K (−1 = all), m, cache (cold / warm), rows (full / facets top N): wall, lookup, solve (s), n_region / t_region, n_basis / t_basis, iters, iters_median (per draw), tests (sample-region tests), row_tests, leftovers (samples past the head), walked, walk_steps, fallback, t_stack, regions (stored), mismatch (samples whose region key differs from A cold), t_reduce. `ranks_<data>.parquet`: per region of A's assignment, count, first sample, draws, rank, p, cum. `facets_<data>.parquet`: per reduced region rank, rows, facets, LPs, seconds. `check.parquet`: sample checks. `reducep_<data>.parquet`: walk (K = 0) with facet reduction above a probability threshold, one row per pass: mode (online / warm / none), threshold, cache, the timing columns above, t_reduce (in-run), t_reduce_oneoff (warm), n_reduced, reduced_total, and walk parts t_walk, t_mm, t_in, t_exit, t_cand (s). `callsize_<data>.parquet`: walk (K = 0) per samples per call (size, calls), cache, rows, the timing columns above.

