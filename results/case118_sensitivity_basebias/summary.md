# Parameter sensitivity vs sampling error, PGLib IEEE 118-bus

**Base point: raw-forecast base point (bias b).** Every bus has mean error mu_i = b sd_i (MW; error = actual − raw ISO forecast), b = +0.3097 (units of sd), the load-weighted mean over NYISO zones of the per-zone b in the season = summer, hour block = 16-19 cell (results/nyiso_params/variation.parquet, grouping 'season', parameter 'b', column 'mean'; weights results/nyiso_distance/zone_load.parquet MW). The bias perturbation moves b by ±Δ_b from this value. Compare the existing run in results/case118_sensitivity (bias-corrected (zero-bias) base point, mu = 0); comparison table below.

Case: PGLib-OPF v23.07 pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd (4242 MW). All 99 loaded buses uncertain, sd 10% of each forecast load (0.2 to 27.7 MW). Models: gauss = independent Gaussian; tcopula = t marginals nu = 4 with the same sd, Gaussian copula R = I. 1,000,000 plain iid samples per model, seeds gauss 20261120, tcopula 20261121 (np.random.default_rng). Price regions (LP bases) cached as in case118_sampling; one OPF solve per new cache entry. Statistics Q at MATPOWER buses 49 and 10: E[λ] ($/MWh), P(λ > c), E[(λ − c)+] ($/MWh), c in $/MWh. Standard errors (iid) in brackets.

Parameters and reference changes Δ (one-year change sd, NYISO season cells pooled over zones; results/nyiso_params/step_sizes.parquet): bias b_i (mean shift in units of bus i's sd) 0.342; log s_i (log sd, at fixed correlation and ν; at fixed b, i.e. the mean b sd_i scales with sd, when b ≠ 0) 0.152; equicorrelation ρ (Gaussian copula correlation for tcopula) 0.091 at ρ = 0; 1/ν 0.017 at fixed sd (tcopula only). Derivatives by likelihood ratio on the same samples (lmpsens.estimators.score_function, closed-form scores `scores`, checked against lmpsens.distributions in tests/test_case118_sensitivity.py).

Band: B² = Σ_groups B_g², B_g² = (1 − r) Σ_j g_j² + r (Σ_j g_j)², g_j = ∂Q/∂θ_j · Δ_j. r across buses for bias and log s: indep r = 0; common r = 1 (one shared change); zone r = between-zone correlation of NYISO departures, same month-year, net of sampling noise (results/nyiso_params/departure_corr.parquet, kind 'zones'): bias 0.07 (0.07), log s 0.27 (0.06). This is the correlation of departures from the seasonal curve, used as a stand-in for the correlation of their one-year changes, which the file does not give. Groups are combined as independent (the NYISO b – log s correlation, about −0.46, is ignored). Noise in the 99 per-bus derivatives inflates Σ g_j² by Σ var(g_j); B is reported with that expected inflation subtracted (B_naive in bands.parquet keeps it). se(B) by the delta method.

n* = (σ_Q / B)², σ_Q the per-sample sd of the statistic: with more than n* plain samples the MC se of Q is below the band B, so further sampling does not sharpen the answer. ∞ = no sample moved the statistic.

The family choice (Gaussian vs t) is discrete and is compared separately (case118_sampling, Part A below); it is not part of B.

## Check against exact derivatives

LR estimates of the derivatives (per unit parameter) of f = 1{x_j > 1.5 sd_j} at bus 49 (closed-form marginal; 1/ν by central difference of scipy's t sf at fixed sd) and, for gauss, of f = 1{Σx > 1.5 sd_T}, over all 200 parameters (exact 0 for most):

| model | statistic | max abs z over parameters | z for nonzero exact (param: est / exact) |
|---|---|---|---|
| gauss | 1{x_j > 1.5 sd_j} | 2.31 | b40: 0.1296 / 0.1295 (z +0.21); logs40: 0.235 / 0.2344 (z +0.60) |
| gauss | 1{sum x > 1.5 sd_T} | 3.67 | 199 nonzero, max abs z 3.67 |
| tcopula | 1{x_j > 1.5 sd_j} | 2.70 | b40: 0.08066 / 0.08057 (z +0.27); logs40: 0.1461 / 0.1458 (z +0.51); inv_nu: -0.1078 / -0.1036 (z -1.17) |

max abs z over 200 parameters is the max of ~200 roughly normal z: about 2.5 to 3.5 expected.

## gauss: Q, band B by group, break-even n*

B by group (independent across buses for bias and log s); combined B for indep / zone / common; n* for indep / common. se in brackets; * = relative se of B > 20%.

| Q | value (se) | σ_Q | B bias | B logs | B rho | B all indep | B all zone | B all common | n* indep / common |
|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 32.52 (0.0021) | 2.0527 | 0.5333 (0.0011) | 0.0443 (0.00047) | 1.1882 (0.02) | 1.3032 (0.018) | 1.5639 (0.016) | 3.4122 (0.013) | 2.5 / 0.36 |
| P(λ49>30) | 0.8731 (0.00033) | 0.3328 | 0.0710 (0.00017) | 0.0079 (8.5e-05) | 0.3746 (0.0029) | 0.3814 (0.0029) | 0.3980 (0.0028) | 0.5671 (0.0028) | 0.76 / 0.34 |
| P(λ49>35) | 0.0748 (0.00026) | 0.2630 | 0.0481 (0.00016) | 0.0183 (9.7e-05) | 0.3067 (0.0026) | 0.3110 (0.0026) | 0.3220 (0.0026) | 0.4236 (0.0026) | 0.72 / 0.39 |
| P(λ49>100) | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[(λ49-30)+] | 2.8269 (0.0013) | 1.3328 | 0.3557 (0.00073) | 0.0450 (0.00036) | 0.1961 (0.013) | 0.4087 (0.0062) | 0.7114 (0.0039) | 2.1453 (0.0059) | 11 / 0.39 |
| E[(λ49-35)+] | 0.0733 (0.00026) | 0.2579 | 0.0472 (0.00016) | 0.0180 (9.5e-05) | 0.3009 (0.0026) | 0.3051 (0.0026) | 0.3159 (0.0025) | 0.4155 (0.0026) | 0.71 / 0.39 |
| E[(λ49-100)+] | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[λ10] | 29.11 (0.00098) | 0.9848 | 0.2493 (0.00053) | 0.0189 (0.00022) | 0.7073 (0.0094) | 0.7502 (0.0089) | 0.8516 (0.0081) | 1.6536 (0.0067) | 1.7 / 0.35 |
| P(λ10>30) | 0.0748 (0.00026) | 0.2630 | 0.0481 (0.00016) | 0.0183 (9.7e-05) | 0.3067 (0.0026) | 0.3110 (0.0026) | 0.3220 (0.0026) | 0.4236 (0.0026) | 0.72 / 0.39 |
| P(λ10>35) | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| P(λ10>100) | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[(λ10-30)+] | 0.0380 (0.00013) | 0.1337 | 0.0245 (8.2e-05) | 0.0093 (4.9e-05) | 0.1559 (0.0013) | 0.1581 (0.0013) | 0.1637 (0.0013) | 0.2154 (0.0013) | 0.72 / 0.39 |
| E[(λ10-35)+] | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[(λ10-100)+] | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |

Bias and log s groups when the change is common (r = 1) or zone-correlated, and the bus with the largest share of Σ g_j² (independent case):

| Q | B bias zone | B bias common | top bus (share) | B log s zone | B log s common | top bus (share) |
|---|---|---|---|---|---|---|
| E[λ49] | 1.0011 (0.0024) | 3.1812 (0.0086) | 59 (0.36) | 0.1779 (0.0024) | 0.3330 (0.0045) | 49 (0.08) |
| P(λ49>30) | 0.1336 (0.00038) | 0.4251 (0.0014) | 59 (0.35) | 0.0137 (0.00034) | 0.0228 (0.00072) | 59 (0.77) |
| P(λ49>35) | 0.0895 (0.00034) | 0.2834 (0.0012) | 59 (0.37) | 0.0402 (0.00031) | 0.0710 (0.00062) | 59 (0.69) |
| P(λ49>100) | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |
| E[(λ49-30)+] | 0.6668 (0.0016) | 2.1178 (0.0057) | 59 (0.36) | 0.1517 (0.0016) | 0.2811 (0.003) | 59 (0.30) |
| E[(λ49-35)+] | 0.0878 (0.00034) | 0.2780 (0.0012) | 59 (0.37) | 0.0395 (0.00031) | 0.0696 (0.00061) | 59 (0.69) |
| E[(λ49-100)+] | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |
| E[λ10] | 0.4682 (0.0012) | 1.4880 (0.0041) | 59 (0.36) | 0.0752 (0.0011) | 0.1406 (0.0022) | 49 (0.06) |
| P(λ10>30) | 0.0895 (0.00034) | 0.2834 (0.0012) | 59 (0.37) | 0.0402 (0.00031) | 0.0710 (0.00062) | 59 (0.69) |
| P(λ10>35) | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |
| P(λ10>100) | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |
| E[(λ10-30)+] | 0.0455 (0.00017) | 0.1441 (0.0006) | 59 (0.37) | 0.0205 (0.00016) | 0.0361 (0.00031) | 59 (0.69) |
| E[(λ10-35)+] | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |
| E[(λ10-100)+] | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |

## tcopula: Q, band B by group, break-even n*

B by group (independent across buses for bias and log s); combined B for indep / zone / common; n* for indep / common. se in brackets; * = relative se of B > 20%.

| Q | value (se) | σ_Q | B bias | B logs | B rho | B inv_nu | B all indep | B all zone | B all common | n* indep / common |
|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 32.55 (0.002) | 1.9902 | 0.4938 (0.0012) | 0.0407 (0.00036) | 1.1921 (0.019) | 0.0049 (0.00056) | 1.2910 (0.018) | 1.5186 (0.016) | 3.1910 (0.014) | 2.4 / 0.39 |
| P(λ49>30) | 0.8837 (0.00032) | 0.3206 | 0.0669 (0.00018) | 0.0058 (5.9e-05) | 0.3585 (0.0029) | 0.0016 (8.8e-05) | 0.3647 (0.0028) | 0.3801 (0.0028) | 0.5374 (0.0028) | 0.77 / 0.36 |
| P(λ49>35) | 0.0675 (0.00025) | 0.2508 | 0.0423 (0.00016) | 0.0154 (6.9e-05) | 0.2723 (0.0026) | 0.0012 (6.9e-05) | 0.2760 (0.0025) | 0.2857 (0.0025) | 0.3748 (0.0026) | 0.83 / 0.45 |
| P(λ49>100) | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[(λ49-30)+] | 2.8373 (0.0013) | 1.2804 | 0.3261 (0.00077) | 0.0410 (0.00027) | 0.2515 (0.013) | 0.0016 (0.00037)* | 0.4139 (0.0077) | 0.6751 (0.005) | 1.9741 (0.0066) | 9.6 / 0.42 |
| E[(λ49-35)+] | 0.0669 (0.00028) | 0.2765 | 0.0415 (0.00017) | 0.0152 (7.2e-05) | 0.2669 (0.0028) | 0.000814 (0.0001) | 0.2705 (0.0028) | 0.2800 (0.0028) | 0.3675 (0.0028) | 1 / 0.57 |
| E[(λ49-100)+] | 0.0000 (0) | 0.0000 | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[λ10] | 29.14 (0.0013) | 1.3091 | 0.2328 (0.00072) | 0.0178 (0.00028) | 0.6994 (0.01) | 0.0055 (0.00053) | 0.7374 (0.0097) | 0.8272 (0.0089) | 1.5569 (0.008) | 3.2 / 0.71 |
| P(λ10>30) | 0.0675 (0.00025) | 0.2510 | 0.0423 (0.00016) | 0.0154 (6.9e-05) | 0.2723 (0.0026) | 0.0012 (6.9e-05) | 0.2760 (0.0025) | 0.2857 (0.0025) | 0.3749 (0.0026) | 0.83 / 0.45 |
| P(λ10>35) | 8.4e-05 (9.2e-06) | 0.0092 | 0.0000 (nan) | 2.488e-05 (4.4e-06) | 0.0000 (nan) | 3.558e-05 (4.8e-06) | 0.0000 (nan) | 0.0000 (nan) | 5.407e-05 (5.6e-05)* | ∞ / 2.9e+04 |
| P(λ10>100) | 3e-05 (5.5e-06) | 0.0055 | 0.0000 (nan) | 1.007e-05 (3.5e-06)* | 0.0000 (nan) | 1.411e-05 (3.1e-06)* | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[(λ10-30)+] | 0.0406 (0.00088) | 0.8795 | 0.0224 (0.00047) | 0.0089 (0.0003) | 0.1355 (0.0045) | 0.0021 (0.00046)* | 0.1376 (0.0045) | 0.1429 (0.0044) | 0.1900 (0.0045) | 41 / 21 |
| E[(λ10-35)+] | 0.0057 (0.00084) | 0.8355 | 0.0000 (nan) | 0.0020 (0.00052)* | 0.0000 (nan) | 0.0025 (0.00044) | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |
| E[(λ10-100)+] | 0.0022 (0.00047) | 0.4721 | 0.0000 (nan) | 0.0007653 (0.00039)* | 0.0000 (nan) | 0.0009111 (0.00023)* | 0.0000 (nan) | 0.0000 (nan) | 0.0000 (nan) | ∞ / ∞ |

Bias and log s groups when the change is common (r = 1) or zone-correlated, and the bus with the largest share of Σ g_j² (independent case):

| Q | B bias zone | B bias common | top bus (share) | B log s zone | B log s common | top bus (share) |
|---|---|---|---|---|---|---|
| E[λ49] | 0.9266 (0.0027) | 2.9441 (0.0097) | 59 (0.35) | 0.1631 (0.0018) | 0.3051 (0.0035) | 54 (0.08) |
| P(λ49>30) | 0.1257 (0.00043) | 0.3997 (0.0015) | 59 (0.35) | 0.0127 (0.00027) | 0.0224 (0.00055) | 59 (0.65) |
| P(λ49>35) | 0.0788 (0.00037) | 0.2498 (0.0013) | 59 (0.36) | 0.0352 (0.00024) | 0.0625 (0.00047) | 59 (0.64) |
| P(λ49>100) | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |
| E[(λ49-30)+] | 0.6112 (0.0018) | 1.9414 (0.0063) | 59 (0.36) | 0.1374 (0.0012) | 0.2545 (0.0023) | 59 (0.31) |
| E[(λ49-35)+] | 0.0774 (0.00039) | 0.2452 (0.0014) | 59 (0.36) | 0.0346 (0.00026) | 0.0614 (0.00051) | 59 (0.64) |
| E[(λ49-100)+] | 0.0000 (nan) | 0.0000 (nan) | - | 0.0000 (nan) | 0.0000 (nan) | - |
| E[λ10] | 0.4361 (0.0017) | 1.3847 (0.0059) | 59 (0.35) | 0.0706 (0.0013) | 0.1321 (0.0025) | 42 (0.10) |
| P(λ10>30) | 0.0788 (0.00037) | 0.2499 (0.0013) | 59 (0.36) | 0.0352 (0.00024) | 0.0626 (0.00047) | 59 (0.64) |
| P(λ10>35) | 3.199e-06 (6.5e-05) | 4.723e-05 (3.9e-05) | 54 (0.08) | 2.98e-05 (7.7e-06) | 4.006e-05 (1.7e-05) | 42 (0.44) |
| P(λ10>100) | 0.0000 (nan) | 0.0000 (nan) | 29 (0.08) | 8.722e-06 (3.9e-06) | 2.927e-06 (2.2e-05) | 42 (0.35) |
| E[(λ10-30)+] | 0.0409 (0.00099) | 0.1286 (0.0036) | 59 (0.36) | 0.0197 (0.00086) | 0.0347 (0.0017) | 59 (0.55) |
| E[(λ10-35)+] | 0.0000 (nan) | 0.0000 (nan) | 29 (0.07) | 0.0020 (0.00075) | 0.0020 (0.0018) | 42 (0.46) |
| E[(λ10-100)+] | 0.0000 (nan) | 0.0000 (nan) | 29 (0.08) | 0.0007934 (0.00057) | 0.000864 (0.0013) | 42 (0.41) |

## Linearity check: one reference change made directly

ΔQ from direct runs at the base parameters moved by +Δ / −Δ (bias and log s changed at every bus together, ρ by +0.091 only, since ρ < 0 is not positive definite at k = 99), on the same uniforms as the base run (common random numbers; se of the paired difference), against the linear prediction ±Σ_j g_j. Linear = the derivative times Δ; the band B uses these. Statistics that no run moved are left out. Where the direct ΔQ differs from the linear one by more than a few se, B is a local slope only: a shared bias change of 0.342 sd moves total load by 0.342 Σ sd_i (MW), and ρ = 0.091 raises the total-load sd from sqrt(Σ sd_i²) to sqrt(Σ sd_i² + 0.091 ((Σ sd_i)² − Σ sd_i²)).

**gauss**

| Q | bias common linear | bias common +Δ | bias common −Δ | logs common linear | logs common +Δ | logs common −Δ | rho linear | rho +Δ |
|---|---|---|---|---|---|---|---|---|
| E[λ49] | 3.1812 (0.0086) | 2.6139 (0.0016) | -4.4383 (0.0022) | 0.3330 (0.0045) | 0.3761 (0.0011) | -0.2950 (0.0011) | -1.1884 (0.02) | -0.5552 (0.0029) |
| P(λ49>30) | 0.4251 (0.0014) | 0.1262 (0.00033) | -0.6894 (0.00046) | 0.0228 (0.00072) | 0.0205 (0.00014) | -0.0269 (0.00016) | -0.3747 (0.0029) | -0.1613 (0.00042) |
| P(λ49>35) | 0.2834 (0.0012) | 0.6427 (0.00048) | -0.0745 (0.00026) | 0.0710 (0.00062) | 0.0897 (0.00029) | -0.0511 (0.00022) | 0.3067 (0.0026) | 0.1623 (0.0004) |
| E[(λ49-30)+] | 2.1178 (0.0057) | 2.3046 (0.0013) | -2.2785 (0.0013) | 0.2812 (0.003) | 0.3301 (0.00094) | -0.2334 (0.0008) | -0.1965 (0.013) | 0.0061 (0.0019) |
| E[(λ49-35)+] | 0.2780 (0.0012) | 0.6307 (0.00047) | -0.0730 (0.00026) | 0.0696 (0.00061) | 0.0880 (0.00028) | -0.0501 (0.00022) | 0.3009 (0.0026) | 0.1593 (0.0004) |
| E[λ10] | 1.4880 (0.0041) | 1.0722 (0.00078) | -2.1939 (0.0011) | 0.1406 (0.0022) | 0.1554 (0.00049) | -0.1289 (0.00049) | -0.7074 (0.0094) | -0.3375 (0.0014) |
| P(λ10>30) | 0.2834 (0.0012) | 0.6427 (0.00048) | -0.0745 (0.00026) | 0.0710 (0.00062) | 0.0897 (0.00029) | -0.0511 (0.00022) | 0.3067 (0.0026) | 0.1623 (0.0004) |
| E[(λ10-30)+] | 0.1441 (0.0006) | 0.3268 (0.00024) | -0.0379 (0.00013) | 0.0361 (0.00031) | 0.0456 (0.00015) | -0.0260 (0.00011) | 0.1559 (0.0013) | 0.0825 (0.00021) |

Combined band with shared changes (common), linear vs from the direct runs (per group the larger of |ΔQ(+Δ)| and |ΔQ(−Δ)|), and n* from each:

| Q | σ_Q | B common linear | B common direct | n* linear | n* direct |
|---|---|---|---|---|---|
| E[λ49] | 2.0527 | 3.4122 (0.013) | 4.4886 | 0.36 | 0.21 |
| P(λ49>30) | 0.3328 | 0.5671 (0.0028) | 0.7085 | 0.34 | 0.22 |
| P(λ49>35) | 0.2630 | 0.4236 (0.0026) | 0.6689 | 0.39 | 0.15 |
| E[(λ49-30)+] | 1.3328 | 2.1453 (0.0059) | 2.3281 | 0.39 | 0.33 |
| E[(λ49-35)+] | 0.2579 | 0.4155 (0.0026) | 0.6564 | 0.39 | 0.15 |
| E[λ10] | 0.9848 | 1.6536 (0.0067) | 2.2252 | 0.35 | 0.2 |
| P(λ10>30) | 0.2630 | 0.4236 (0.0026) | 0.6689 | 0.39 | 0.15 |
| E[(λ10-30)+] | 0.1337 | 0.2154 (0.0013) | 0.3401 | 0.39 | 0.15 |

OPF solves per direct run: bias common -1 22, bias common +1 13, logs common -1 15, logs common +1 23, rho +1 22.

**tcopula**

| Q | bias common linear | bias common +Δ | bias common −Δ | logs common linear | logs common +Δ | logs common −Δ | rho linear | rho +Δ | inv_nu linear | inv_nu +Δ | inv_nu −Δ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | 2.9442 (0.0097) | 2.6116 (0.0016) | -4.5169 (0.0022) | 0.3051 (0.0035) | 0.3491 (0.0011) | -0.2662 (0.001) | -1.1923 (0.019) | -0.5376 (0.0029) | 0.0050 (0.00056) | 0.0066 (0.00043) | -0.0046 (0.00037) |
| P(λ49>30) | 0.3997 (0.0015) | 0.1138 (0.00032) | -0.7136 (0.00045) | 0.0224 (0.00055) | 0.0190 (0.00014) | -0.0256 (0.00016) | -0.3585 (0.0029) | -0.1580 (0.00042) | 0.0016 (8.8e-05) | 0.0019 (6.1e-05) | -0.0015 (5.9e-05) |
| P(λ49>35) | 0.2498 (0.0013) | 0.6626 (0.00047) | -0.0658 (0.00025) | 0.0625 (0.00047) | 0.0832 (0.00028) | -0.0438 (0.0002) | 0.2724 (0.0026) | 0.1544 (0.0004) | -0.0012 (6.9e-05) | -0.0013 (5.3e-05) | 0.0011 (5.2e-05) |
| P(λ49>100) | 0.0000 (0) | 3e-06 (1.7e-06) | 0.0000 (0) | 0.0000 (0) | 2e-06 (1.4e-06) | 0.0000 (0) | 0.0000 (0) | 1e-06 (1e-06) | 0.0000 (0) | 2e-06 (1.4e-06) | 0.0000 (0) |
| E[(λ49-30)+] | 1.9414 (0.0063) | 2.3283 (0.0013) | -2.3246 (0.0012) | 0.2545 (0.0023) | 0.3071 (0.00094) | -0.2080 (0.00077) | -0.2518 (0.013) | -0.0073 (0.0019) | 0.0016 (0.00036) | 0.0026 (0.00032) | -0.0016 (0.00025) |
| E[(λ49-35)+] | 0.2452 (0.0014) | 0.6511 (0.00055) | -0.0646 (0.00025) | 0.0614 (0.00051) | 0.0826 (0.00034) | -0.0433 (0.00022) | 0.2669 (0.0028) | 0.1521 (0.00045) | -0.0008203 (0.0001) | -0.0005053 (0.00021) | 0.000718 (9.1e-05) |
| E[(λ49-100)+] | 0.0000 (0) | 0.0003086 (0.00019) | 0.0000 (0) | 0.0000 (0) | 0.0001182 (8.5e-05) | 0.0000 (0) | 0.0000 (0) | 0.0001304 (0.00013) | 0.0000 (0) | 0.0001255 (9.1e-05) | 0.0000 (0) |
| E[λ10] | 1.3847 (0.0059) | 1.0680 (0.00089) | -2.2386 (0.0011) | 0.1321 (0.0025) | 0.1513 (0.00084) | -0.1201 (0.00064) | -0.6995 (0.01) | -0.3205 (0.0017) | 0.0056 (0.00053) | 0.0068 (0.00052) | -0.0048 (0.00038) |
| P(λ10>30) | 0.2499 (0.0013) | 0.6627 (0.00047) | -0.0658 (0.00025) | 0.0626 (0.00047) | 0.0833 (0.00028) | -0.0438 (0.0002) | 0.2724 (0.0026) | 0.1544 (0.0004) | -0.0012 (6.9e-05) | -0.0013 (5.3e-05) | 0.0010 (5.1e-05) |
| P(λ10>35) | 5.85e-05 (3.5e-05) | 7.9e-05 (8.9e-06) | -3.1e-05 (5.6e-06) | 4.328e-05 (1.6e-05) | 0.000103 (1e-05) | -4.1e-05 (6.4e-06) | -3.97e-05 (6.1e-05) | 8.1e-05 (1.2e-05) | 3.59e-05 (4.8e-06) | 4.6e-05 (6.8e-06) | -2.9e-05 (5.4e-06) |
| P(λ10>100) | 1.067e-06 (2.2e-05) | 2.2e-05 (4.7e-06) | -9e-06 (3e-06) | 9.488e-06 (9e-06) | 3.3e-05 (5.7e-06) | -1.3e-05 (3.6e-06) | -1.769e-05 (2.8e-05) | 2.7e-05 (6.7e-06) | 1.444e-05 (3.1e-06) | 1.7e-05 (4.1e-06) | -1e-05 (3.2e-06) |
| E[(λ10-30)+] | 0.1287 (0.0036) | 0.3413 (0.00054) | -0.0356 (0.00036) | 0.0348 (0.0017) | 0.0494 (0.00071) | -0.0252 (0.00044) | 0.1356 (0.0045) | 0.0837 (0.00097) | 0.0021 (0.00045) | 0.0026 (0.00049) | -0.0016 (0.00034) |
| E[(λ10-35)+] | 0.0012 (0.0034) | 0.0039 (0.00047) | -0.0019 (0.00032) | 0.0026 (0.0016) | 0.0064 (0.00067) | -0.0026 (0.00041) | -0.0028 (0.0041) | 0.0047 (0.00092) | 0.0026 (0.00043) | 0.0030 (0.00047) | -0.0019 (0.00033) |
| E[(λ10-100)+] | -0.0010 (0.002) | 0.0011 (0.00031) | -0.0006467 (0.00022) | 0.0013 (0.00098) | 0.0023 (0.00046) | -0.0009141 (0.00027) | -0.0013 (0.0022) | 0.0017 (0.00058) | 0.0009395 (0.00023) | 0.0012 (0.00036) | -0.0006783 (0.00023) |

Combined band with shared changes (common), linear vs from the direct runs (per group the larger of |ΔQ(+Δ)| and |ΔQ(−Δ)|), and n* from each:

| Q | σ_Q | B common linear | B common direct | n* linear | n* direct |
|---|---|---|---|---|---|
| E[λ49] | 1.9902 | 3.1910 (0.014) | 4.5622 | 0.39 | 0.19 |
| P(λ49>30) | 0.3206 | 0.5374 (0.0028) | 0.7313 | 0.36 | 0.19 |
| P(λ49>35) | 0.2508 | 0.3748 (0.0026) | 0.6854 | 0.45 | 0.13 |
| E[(λ49-30)+] | 1.2804 | 1.9741 (0.0066) | 2.3485 | 0.42 | 0.3 |
| E[(λ49-35)+] | 0.2765 | 0.3675 (0.0028) | 0.6737 | 0.57 | 0.17 |
| E[λ10] | 1.3091 | 1.5569 (0.008) | 2.2665 | 0.71 | 0.33 |
| P(λ10>30) | 0.2510 | 0.3749 (0.0026) | 0.6855 | 0.45 | 0.13 |
| P(λ10>35) | 0.0092 | 5.407e-05 (5.6e-05) | 0.0001598 | 2.9e+04 | 3.3e+03 |
| P(λ10>100) | 0.0055 | 0.0000 (nan) | 5.09e-05 | ∞ | 1.2e+04 |
| E[(λ10-30)+] | 0.8795 | 0.1900 (0.0045) | 0.3549 | 21 | 6.1 |
| E[(λ10-35)+] | 0.8355 | 0.0000 (nan) | 0.0094 | ∞ | 8e+03 |
| E[(λ10-100)+] | 0.4721 | 0.0000 (nan) | 0.0033 | ∞ | 2.1e+04 |

OPF solves per direct run: bias common -1 1060, bias common +1 662, inv_nu -1 746, inv_nu +1 968, logs common -1 654, logs common +1 1146, rho +1 1271.

## Part A (tcopula): core vs far regions

Core = the 18 price regions (LP bases) the gauss run visits; far = the rest. P(far) under tcopula = 0.00128 (0.00004). Q = core + far, with core = E[f 1_core], far = E[f 1_far]. Excess = Q − E[f | core]: how much the far regions move Q relative to spreading their mass like the core. B far = combined band (independent, debiased) from the far part of the derivatives alone; compare with the total B above.

| Q | Q (se) | core (se) | far (se) | excess (se) | B all indep | B far | far / se(Q) | far / B |
|---|---|---|---|---|---|---|---|---|
| E[λ49] | 32.55 (0.002) | 32.50 (0.0023) | 0.0435 (0.0012) | 0.0019 (0.00022) | 1.2910 (0.018) | 0.0281 | 22 | 0.034 |
| P(λ49>30) | 0.8837 (0.00032) | 0.8825 (0.00032) | 0.0011 (3.4e-05) | 3.673e-06 (1.1e-05) | 0.3647 (0.0028) | 0.0005094 | 3.5 | 0.0031 |
| P(λ49>35) | 0.0675 (0.00025) | 0.0668 (0.00025) | 0.000661 (2.6e-05) | 0.0005755 (2.4e-05) | 0.2760 (0.0025) | 0.0008842 | 2.6 | 0.0024 |
| P(λ49>100) | 0.0000 (0) | 0.0000 (0) | 0.0000 (0) | 0.0000 (0) | 0.0000 (nan) | 0.0000 | nan | nan |
| E[(λ49-30)+] | 2.8373 (0.0013) | 2.8312 (0.0013) | 0.0061 (0.00023) | 0.0025 (0.00016) | 0.4139 (0.0077) | 0.0037 | 4.7 | 0.015 |
| E[(λ49-35)+] | 0.0669 (0.00028) | 0.0655 (0.00024) | 0.0014 (0.00013) | 0.0013 (0.00013) | 0.2705 (0.0028) | 0.0007012 | 5 | 0.0051 |
| E[(λ49-100)+] | 0.0000 (0) | 0.0000 (0) | 0.0000 (0) | 0.0000 (0) | 0.0000 (nan) | 0.0000 | nan | nan |
| E[λ10] | 29.14 (0.0013) | 29.09 (0.0014) | 0.0440 (0.0015) | 0.0068 (0.0009) | 0.7374 (0.0097) | 0.0240 | 34 | 0.06 |
| P(λ10>30) | 0.0675 (0.00025) | 0.0668 (0.00025) | 0.000732 (2.7e-05) | 0.0006465 (2.5e-05) | 0.2760 (0.0025) | 0.0008911 | 2.9 | 0.0027 |
| P(λ10>35) | 8.4e-05 (9.2e-06) | 0.0000 (0) | 8.4e-05 (9.2e-06) | 8.4e-05 (9.2e-06) | 0.0000 (nan) | 4.342e-05 | 9.2 | nan |
| P(λ10>100) | 3e-05 (5.5e-06) | 0.0000 (0) | 3e-05 (5.5e-06) | 3e-05 (5.5e-06) | 0.0000 (nan) | 1.734e-05 | 5.5 | nan |
| E[(λ10-30)+] | 0.0406 (0.00088) | 0.0340 (0.00013) | 0.0066 (0.00087) | 0.0066 (0.00087) | 0.1376 (0.0045) | 0.0036 | 7.5 | 0.048 |
| E[(λ10-35)+] | 0.0057 (0.00084) | 0.0000 (0) | 0.0057 (0.00084) | 0.0057 (0.00084) | 0.0000 (nan) | 0.0032 | 6.8 | nan |
| E[(λ10-100)+] | 0.0022 (0.00047) | 0.0000 (0) | 0.0022 (0.00047) | 0.0022 (0.00047) | 0.0000 (nan) | 0.0012 | 4.7 | nan |

## Comparison with the zero-bias run

B (units of Q; $/MWh or probability) at corr = zone, se in brackets. 'zero-bias' = bias-corrected (zero-bias) base point (results/case118_sensitivity); 'raw' = raw-forecast base point (bias b) (this run). Zero-bias run: n per model {'gauss': 1000000, 'tcopula': 1000000}, seed gauss 20261120; this run: n 1,000,000, seed gauss 20261120. Log s is taken at fixed b in the raw run (mean scales with sd).

| model | Q | group | B zero-bias | B raw | ratio raw / zero-bias | sigma_Q raw |
|---|---|---|---|---|---|---|
| gauss | E[λ49] | bias | 1.421 (0.0024) | 1.001 (0.0024) | 0.704 | 2.053 |
| gauss | P(λ49>30) | bias | 0.1985 (0.00039) | 0.1336 (0.00038) | 0.673 | 0.3328 |
| gauss | P(λ49>35) | bias | 0.001141 (5.2e-05) | 0.0895 (0.00034) | 78.4 | 0.263 |
| gauss | P(λ49>100) | bias | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ49-30)+] | bias | 0.5951 (0.0012) | 0.6668 (0.0016) | 1.12 | 1.333 |
| gauss | E[(λ49-35)+] | bias | 0.001119 (5.1e-05) | 0.08777 (0.00034) | 78.5 | 0.2579 |
| gauss | E[(λ49-100)+] | bias | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[λ10] | bias | 0.7109 (0.0012) | 0.4682 (0.0012) | 0.659 | 0.9848 |
| gauss | P(λ10>30) | bias | 0.001141 (5.2e-05) | 0.0895 (0.00034) | 78.4 | 0.263 |
| gauss | P(λ10>35) | bias | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | P(λ10>100) | bias | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ10-30)+] | bias | 0.0005802 (2.7e-05) | 0.0455 (0.00017) | 78.4 | 0.1337 |
| gauss | E[(λ10-35)+] | bias | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ10-100)+] | bias | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[λ49] | logs | 0.07708 (0.0026) | 0.1779 (0.0024) | 2.31 | 2.053 |
| gauss | P(λ49>30) | logs | 0.02128 (0.00042) | 0.0137 (0.00034) | 0.644 | 0.3328 |
| gauss | P(λ49>35) | logs | 0.0006041 (3.5e-05) | 0.04025 (0.00031) | 66.6 | 0.263 |
| gauss | P(λ49>100) | logs | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ49-30)+] | logs | 0.06525 (0.0013) | 0.1517 (0.0016) | 2.33 | 1.333 |
| gauss | E[(λ49-35)+] | logs | 0.0005921 (3.5e-05) | 0.03946 (0.00031) | 66.6 | 0.2579 |
| gauss | E[(λ49-100)+] | logs | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[λ10] | logs | 0.03837 (0.0013) | 0.07518 (0.0011) | 1.96 | 0.9848 |
| gauss | P(λ10>30) | logs | 0.0006041 (3.5e-05) | 0.04025 (0.00031) | 66.6 | 0.263 |
| gauss | P(λ10>35) | logs | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | P(λ10>100) | logs | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ10-30)+] | logs | 0.0003071 (1.8e-05) | 0.02046 (0.00016) | 66.6 | 0.1337 |
| gauss | E[(λ10-35)+] | logs | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ10-100)+] | logs | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[λ49] | all | 1.866 (0.014) | 1.564 (0.016) | 0.838 | 2.053 |
| gauss | P(λ49>30) | all | 0.3964 (0.0028) | 0.398 (0.0028) | 1 | 0.3328 |
| gauss | P(λ49>35) | all | 0.008677 (0.00052) | 0.322 (0.0026) | 37.1 | 0.263 |
| gauss | P(λ49>100) | all | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ49-30)+] | all | 1.206 (0.0086) | 0.7114 (0.0039) | 0.59 | 1.333 |
| gauss | E[(λ49-35)+] | all | 0.008507 (0.00051) | 0.3159 (0.0025) | 37.1 | 0.2579 |
| gauss | E[(λ49-100)+] | all | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[λ10] | all | 0.9316 (0.0069) | 0.8516 (0.0081) | 0.914 | 0.9848 |
| gauss | P(λ10>30) | all | 0.008677 (0.00052) | 0.322 (0.0026) | 37.1 | 0.263 |
| gauss | P(λ10>35) | all | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | P(λ10>100) | all | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ10-30)+] | all | 0.004411 (0.00026) | 0.1637 (0.0013) | 37.1 | 0.1337 |
| gauss | E[(λ10-35)+] | all | 0 (nan) | 0 (nan) | nan | 0 |
| gauss | E[(λ10-100)+] | all | 0 (nan) | 0 (nan) | nan | 0 |
| tcopula | E[λ49] | bias | 1.436 (0.0029) | 0.9266 (0.0027) | 0.645 | 1.99 |
| tcopula | P(λ49>30) | bias | 0.2004 (0.00047) | 0.1257 (0.00043) | 0.627 | 0.3206 |
| tcopula | P(λ49>35) | bias | 0.002217 (7.3e-05) | 0.07881 (0.00037) | 35.5 | 0.2508 |
| tcopula | P(λ49>100) | bias | 0 (nan) | 0 (nan) | nan | 0 |
| tcopula | E[(λ49-30)+] | bias | 0.6042 (0.0014) | 0.6112 (0.0018) | 1.01 | 1.28 |
| tcopula | E[(λ49-35)+] | bias | 0.002214 (0.00017) | 0.07735 (0.00039) | 34.9 | 0.2765 |
| tcopula | E[(λ49-100)+] | bias | 0 (nan) | 0 (nan) | nan | 0 |
| tcopula | E[λ10] | bias | 0.7182 (0.0017) | 0.4361 (0.0017) | 0.607 | 1.309 |
| tcopula | P(λ10>30) | bias | 0.002238 (7.3e-05) | 0.07885 (0.00037) | 35.2 | 0.251 |
| tcopula | P(λ10>35) | bias | 0 (nan) | 3.199e-06 (6.5e-05) | nan | 0.009165 |
| tcopula | P(λ10>100) | bias | 0 (nan) | 0 (nan) | nan | 0.005477 |
| tcopula | E[(λ10-30)+] | bias | 0 (nan) | 0.04089 (0.00099) | nan | 0.8795 |
| tcopula | E[(λ10-35)+] | bias | 0 (nan) | 0 (nan) | nan | 0.8355 |
| tcopula | E[(λ10-100)+] | bias | 0.0003615 (0.0021) | 0 (nan) | 0 | 0.4721 |
| tcopula | E[λ49] | logs | 0.07702 (0.002) | 0.1631 (0.0018) | 2.12 | 1.99 |
| tcopula | P(λ49>30) | logs | 0.02055 (0.00032) | 0.01272 (0.00027) | 0.619 | 0.3206 |
| tcopula | P(λ49>35) | logs | 0.001152 (3.9e-05) | 0.0352 (0.00024) | 30.6 | 0.2508 |
| tcopula | P(λ49>100) | logs | 0 (nan) | 0 (nan) | nan | 0 |
| tcopula | E[(λ49-30)+] | logs | 0.06464 (0.00098) | 0.1374 (0.0012) | 2.13 | 1.28 |
| tcopula | E[(λ49-35)+] | logs | 0.001203 (9.1e-05) | 0.03458 (0.00026) | 28.7 | 0.2765 |
| tcopula | E[(λ49-100)+] | logs | 0 (nan) | 0 (nan) | nan | 0 |
| tcopula | E[λ10] | logs | 0.03888 (0.0013) | 0.07062 (0.0013) | 1.82 | 1.309 |
| tcopula | P(λ10>30) | logs | 0.00117 (4e-05) | 0.03524 (0.00024) | 30.1 | 0.251 |
| tcopula | P(λ10>35) | logs | 1.26e-05 (3.9e-06) | 2.98e-05 (7.7e-06) | 2.36 | 0.009165 |
| tcopula | P(λ10>100) | logs | 8.656e-06 (4.5e-06) | 8.722e-06 (3.9e-06) | 1.01 | 0.005477 |
| tcopula | E[(λ10-30)+] | logs | 0.001878 (0.00076) | 0.01967 (0.00086) | 10.5 | 0.8795 |
| tcopula | E[(λ10-35)+] | logs | 0.001323 (0.00073) | 0.002003 (0.00075) | 1.51 | 0.8355 |
| tcopula | E[(λ10-100)+] | logs | 0.0007811 (0.00054) | 0.0007934 (0.00057) | 1.02 | 0.4721 |
| tcopula | E[λ49] | all | 1.908 (0.014) | 1.519 (0.016) | 0.796 | 1.99 |
| tcopula | P(λ49>30) | all | 0.4071 (0.0028) | 0.3801 (0.0028) | 0.934 | 0.3206 |
| tcopula | P(λ49>35) | all | 0.01316 (0.00065) | 0.2857 (0.0025) | 21.7 | 0.2508 |
| tcopula | P(λ49>100) | all | 0 (nan) | 0 (nan) | nan | 0 |
| tcopula | E[(λ49-30)+] | all | 1.251 (0.0089) | 0.6751 (0.005) | 0.54 | 1.28 |
| tcopula | E[(λ49-35)+] | all | 0.01309 (0.0014) | 0.28 (0.0028) | 21.4 | 0.2765 |
| tcopula | E[(λ49-100)+] | all | 0 (nan) | 0 (nan) | nan | 0 |
| tcopula | E[λ10] | all | 0.9494 (0.0074) | 0.8272 (0.0089) | 0.871 | 1.309 |
| tcopula | P(λ10>30) | all | 0.01319 (0.00065) | 0.2857 (0.0025) | 21.7 | 0.251 |
| tcopula | P(λ10>35) | all | 0 (nan) | 0 (nan) | nan | 0.009165 |
| tcopula | P(λ10>100) | all | 0 (nan) | 0 (nan) | nan | 0.005477 |
| tcopula | E[(λ10-30)+] | all | 0.003198 (0.003) | 0.1429 (0.0044) | 44.7 | 0.8795 |
| tcopula | E[(λ10-35)+] | all | 0 (nan) | 0 (nan) | nan | 0.8355 |
| tcopula | E[(λ10-100)+] | all | 0.001139 (0.0021) | 0 (nan) | 0 | 0.4721 |

Sample-mean check (x.mean(0) vs mu0, max over buses of |z|, z = mean / (sd/sqrt(n))): gauss 2.72, tcopula 2.64 (asserted < 5.5).


## Timing (serial, one thread)

| model | OPF solves (cache entries) | solve time | region look-up | sampling | scores (n × 200) |
|---|---|---|---|---|---|
| gauss | 18 | 0.1 s | 3.4 s | 2.8 s | 1.5 s |
| tcopula | 863 | 3.8 s | 15.0 s | 8.0 s | 31.0 s |

Bands, derivatives and Part A for both models: 98.5 s.

## Files

`samples.parquet`: model, sample, region (cache entry), basis_id (price region), core (basis visited by gauss), lmp_49, lmp_10 ($/MWh). Errors and scores are not stored; they regenerate from the seeds.

`derivatives.parquet`: model, q, group, bus (MATPOWER, -1 for rho and 1/ν), delta, estimate (∂Q/∂θ · Δ, units of Q), se.

`bands.parquet`: model, q, group (bias, logs, rho, inv_nu, all), corr (indep, zone, common), r, B, B_naive, se_B, sigma_Q, n_star, top_bus / top_share (bus with the largest share of Σ g_j²).

`partA.parquet`: q, Q, core, far, excess, their se, B_far (tcopula).

`secant.parquet`: model, param, sign, q, secant (ΔQ from the direct run, se_secant), linear (±Σ g_j, se_linear), solves (OPF solves of that run).

