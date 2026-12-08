# Bias-spread correlation in the 118-bus linear-response band
Experiment: experiments/case118_bias_spread_corr.py; library: lmpsens/bandcorr.py; data: cross.parquet. Samples and regions reused from results/case118_nested/allbus_{gauss,t,skewt}_B1000 (seeds gauss: 20268000, t: 20269000, skewt: 20270000; n = 100,000 each). New OPF solves: 0. Prices $/MWh.

Model: Cov(b) = Delta_b^2 C (Delta_b = 0.2988), Cov(log s) = Delta_s^2 E (Delta_s = 0.1793, E equicorrelated 0.0738), cross block Cov(b, log s) = r Delta_b Delta_s C^(1/2) E^(1/2). Settings: 'r = x' uses r = x directly; 'same-bus x' uses r = x / median(diag(C^(1/2) E^(1/2))), so the median same-bus correlation is x. B^2_with = B^2_all + T, T = 2 g_b^T Sbs g_s with the noise term tr(Sbs Cov(g_s, g_b)) subtracted. se(T) analytic (influence function plus the O(1/n^2) noise-squared term); se(B^2 with) from the summed influence of B^2_all (recomputed per group) and T, plus the second-order terms of each.

Source of r = -0.46: results/nyiso_params/summary.md, section 'Year-to-year departures' (experiments/departures.py), table 'Between parameters, same zone-month-year': b - log_s = -0.46 +- 0.10 (annual means -0.50 +- 0.10). Definition mismatch: that is the correlation of year-to-year departures of the per-zone-month-year fits of b and log s from the seasonal curve (net of sampling-error correlation), not of tracking errors of b and log s; the Delta_b and Delta_s used here are tracking-error sd.

## Checks
| run | setting | r | min eig Sigma | same-bus corr median [min, max] |
|---|---|---|---|---|
| gauss | r = -0.46 | -0.4600 | 2.074e-02 | -0.457 [-0.459, -0.453] |
| gauss | same-bus -0.46 | -0.4630 | 2.065e-02 | -0.460 [-0.461, -0.456] |
| t | r = -0.46 | -0.4600 | 2.074e-02 | -0.457 [-0.459, -0.453] |
| t | same-bus -0.46 | -0.4630 | 2.065e-02 | -0.460 [-0.461, -0.456] |
| skewt | r = -0.46 | -0.4600 | 2.074e-02 | -0.457 [-0.459, -0.453] |
| skewt | same-bus -0.46 | -0.4630 | 2.065e-02 | -0.460 [-0.461, -0.456] |

| run | min eig (r = 0) | max abs(g_b - saved) / max abs(saved) | max rel diff bias B_naive | max rel diff spread B_naive | max abs diff B^2_all / max B^2_all | max rel diff se(B^2_all) |
|---|---|---|---|---|---|---|
| gauss | 2.978e-02 | 1.9e-16 | 4.9e-15 | 6.0e-15 | 1.4e-16 | 3.9e-16 |
| t | 2.978e-02 | 4.5e-09 | 6.4e-09 | 1.0e-08 | 1.3e-08 | 1.3e-08 |
| skewt | 2.978e-02 | 4.4e-09 | 6.5e-09 | 8.6e-09 | 1.3e-08 | 2.5e-08 |

## E[lambda49] and P(lambda49 > 35)
| run | setting | statistic | B without | B with | change % | T | se(T) | se(B^2 with) |
|---|---|---|---|---|---|---|---|---|
| gauss | r = -0.46 | E[λ49] | 0.8967 | 0.8734 | -2.60 | -4.12e-02 | 5.7e-03 | 7.1e-03 |
| gauss | r = -0.46 | P(λ49>35) | 0.0323 | 0.0276 | -14.53 | -2.81e-04 | 1.4e-05 | 2.1e-05 |
| gauss | same-bus -0.46 | E[λ49] | 0.8967 | 0.8732 | -2.61 | -4.15e-02 | 5.7e-03 | 7.1e-03 |
| gauss | same-bus -0.46 | P(λ49>35) | 0.0323 | 0.0276 | -14.63 | -2.82e-04 | 1.4e-05 | 2.1e-05 |
| t | r = -0.46 | E[λ49] | 0.9021 | 0.8738 | -3.14 | -5.04e-02 | 4.8e-03 | 7.2e-03 |
| t | r = -0.46 | P(λ49>35) | 0.0305 | 0.0262 | -13.94 | -2.41e-04 | 1.1e-05 | 2.1e-05 |
| t | same-bus -0.46 | E[λ49] | 0.9021 | 0.8736 | -3.16 | -5.07e-02 | 4.8e-03 | 7.2e-03 |
| t | same-bus -0.46 | P(λ49>35) | 0.0305 | 0.0262 | -14.04 | -2.42e-04 | 1.1e-05 | 2.1e-05 |
| skewt | r = -0.46 | E[λ49] | 0.9034 | 0.8742 | -3.23 | -5.18e-02 | 4.8e-03 | 7.4e-03 |
| skewt | r = -0.46 | P(λ49>35) | 0.0304 | 0.0261 | -14.02 | -2.40e-04 | 1.1e-05 | 2.0e-05 |
| skewt | same-bus -0.46 | E[λ49] | 0.9034 | 0.8740 | -3.25 | -5.22e-02 | 4.8e-03 | 7.4e-03 |
| skewt | same-bus -0.46 | P(λ49>35) | 0.0304 | 0.0261 | -14.12 | -2.42e-04 | 1.1e-05 | 2.0e-05 |

## All statistics (with B > 0)
| run | setting | n stats | median change % | min | max | T < 0 | T > 0 | median abs(T) / se(T) |
|---|---|---|---|---|---|---|---|---|
| gauss | r = -0.46 | 140 | -2.47 | -14.69 | +17.31 | 120 | 20 | 7.1 |
| gauss | same-bus -0.46 | 140 | -2.49 | -14.79 | +17.41 | 120 | 20 | 7.1 |
| t | r = -0.46 | 155 | -3.07 | -14.05 | +16.30 | 138 | 17 | 10.4 |
| t | same-bus -0.46 | 155 | -3.09 | -14.15 | +16.40 | 138 | 17 | 10.4 |
| skewt | r = -0.46 | 151 | -3.17 | -14.29 | +16.79 | 135 | 16 | 10.7 |
| skewt | same-bus -0.46 | 151 | -3.19 | -14.39 | +16.90 | 135 | 16 | 10.7 |
