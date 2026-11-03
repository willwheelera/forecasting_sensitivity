# Process-pool throughput against the number of workers

952 blocks of 256 replicates (3-D, 7 models; iid and latent Burr 64 blocks each, the walk 8), on pools whose workers each first warmed their own map. 20 logical CPUs.

- **Throughput**: blocks per wall-clock second, and relative to 1 worker(s). Ideal scaling would equal the number of workers.
- **Task time**: mean seconds inside one block (OPF solves excluded), relative to the same with 1 worker(s): how much each task slows when cores are shared.
- Solves: OPF solves during the timed batch (cells the warm-up did not find).

| workers | wall s | blocks per s | throughput vs 1 | task time vs 1 | solves |
|---|---|---|---|---|---|
| 1 | 9.47 | 100.5 | 1.00 | 1.00 | 15 |
| 2 | 4.99 | 190.8 | 1.90 | 1.05 | 25 |
| 4 | 2.84 | 335.6 | 3.34 | 1.18 | 37 |
| 6 | 2.10 | 453.6 | 4.51 | 1.31 | 50 |
| 8 | 1.97 | 482.3 | 4.80 | 1.63 | 55 |
| 10 | 1.67 | 571.5 | 5.69 | 1.74 | 62 |
| 12 | 1.60 | 593.5 | 5.91 | 1.99 | 62 |
| 14 | 1.63 | 583.2 | 5.80 | 2.35 | 64 |
| 16 | 1.62 | 587.6 | 5.85 | 2.68 | 70 |
| 20 | 1.64 | 579.4 | 5.77 | 3.29 | 74 |
