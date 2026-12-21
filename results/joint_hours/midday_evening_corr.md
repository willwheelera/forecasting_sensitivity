# Normal-score correlation over hours 12-19 (summer Jun-Aug) vs AR(1)

Construction as `experiments/joint_hours.py --measure-rho`: rank-based normal scores per (year, hour, zone) cell of the raw ISO forecast error (actual - forecast, MW); per zone the 8x8 correlation matrix over hours 12-19 (days with all 8 hours), then the mean over zones. NYISO: 1932 days, 11 zones. ERCOT: 888 days, 9 zones. (One-off script; numbers below copied from its output.)

| | NYISO | ERCOT |
|---|---|---|
| mean lag-1 rho (7 pairs) | 0.944 | 0.943 |
| lag-1 across 15->16 | 0.940 | 0.948 |
| lag 2 / 3 / 4 / 7 (mean over pairs) | 0.865 / 0.784 / 0.709 / 0.558 | 0.865 / 0.783 / 0.708 / 0.555 |
| AR(1) prediction rho^l, l = 2 / 3 / 4 / 7 | 0.891 / 0.841 / 0.794 / 0.675 | 0.889 / 0.839 / 0.791 / 0.673 |
| mean (data - rho^|i-j|), pairs within one block | -0.015 | -0.019 |
| mean (data - rho^|i-j|), pairs across blocks (12-15 vs 16-19) | -0.078 | -0.073 |
| corr of block means (12-15 mean vs 16-19 mean of scores): data / AR(1) rho | 0.925 / 0.952 | 0.928 / 0.951 |

Examples (NY): corr(15,16) 0.940 (AR(1) 0.944); corr(14,17) 0.775 (0.840); corr(12,19) 0.558 (0.675); corr(15,17) 0.864 (0.891). TX: corr(14,17) 0.784, corr(12,19) 0.555.

Reading: there is no break at the 15->16 boundary (lag 1 is 0.94 there too). The data decay a little faster than rho^l beyond lag 2, so a single AR(1) overstates the long-lag dependence by up to 0.13 (12-19) and the correlation of the two block means by 0.03 (0.95 vs 0.925).

Decision: a single AR(1) over hours 12-19 with rho = the lag-1 value (NY 0.944, TX 0.943) and each block's own marginals (copula map of its own cell fit) is adequate for the midday-charge / evening-discharge example. It slightly overstates midday-evening dependence (mild, and the lag 1-2 pairs that matter most for 14-15 vs 16-17 are within 0.03: 0.85/0.86 vs 0.89, 0.78 vs 0.84 at lag 3). A cheaper-to-defend alternative is not needed; if a closer fit is wanted, rho = 0.93 matches lags 2-7 to about 0.03 but understates lag 1 (0.93 vs 0.944).

## Drawing theta for two blocks

`zone_theta.tracker_law(case, zones)` is defined for the summer 16-19 cell only: per-zone bias range from `results/<dataset>_bias_tracking/delta.parquet` (daily 16-19 tracker, target i) and shape centre shifts from `results/tracker_range/<case>/shifts.parquet`. Within a cell `zone_theta` draws all parameters of all zones together from one latent (zones correlated through C, parameters per group). There is no midday tracker law (no tracker predictions, no tracker_range shifts for hours 12-15), and nothing in the repository couples the parameter errors of two different cells. So for a two-block day the parameter draws of the two blocks are not defined yet: (a) shared latent (the drift of the tracker error is common to adjacent blocks; perfectly correlated parameter errors, the conservative end) or (b) independent; the truth is between. Measuring it needs the daily tracker errors of both blocks (the bias tracker run on hours 12-15 as well), which do not exist. Not a blocker for the evening-block runs.
