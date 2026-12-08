# Three error models across 118-bus prices

## 1. Bus selection

θ0 samples of the Gaussian base model (experiments/case118_buses.py select, n = 100,000, seed 20263500); each cached price region (LP basis) gives the LMP at every bus. Per bus: price sd ($/MWh), price levels, R² of λ_i on total load (linear), on the best single bus load and the best 3 (forward selection, first 20,000 samples), and on all 99 loads. 1 of 118 buses never move. Most moving buses are system-driven: R² on total load 0.70 (median; prices are steps in total load, so a linear R² tops out near 0.7–0.8). Chosen: bus 49 (system reference), two more system buses spanning price sd, and buses whose price depends on few loads or nonlinearly on them (low R² on total load).

| bus | role | price sd | levels | R² total load | R² best load (bus) | R² best 3 (buses) | R² all loads | c ($/MWh) | P(λ > c) |
|---|---|---|---|---|---|---|---|---|---|
| 49 | system (reference) | 3.38 | 25 | 0.71 | 0.25 (59) | 0.39 (59,49,54) | 0.78 | 35 | 0.0481 |
| 10 | system | 1.66 | 25 | 0.70 | 0.25 (59) | 0.39 (59,49,54) | 0.78 | 30 | 0.0481 |
| 75 | system, low variability | 0.32 | 25 | 0.71 | 0.25 (59) | 0.40 (59,49,54) | 0.79 | 26.6 | 0.0480 |
| 106 | mixed: total load and bus-59 load | 0.54 | 37 | 0.33 | 0.10 (59) | 0.18 (59,112,49) | 0.43 | 28.13 | 0.0476 |
| 112 | congestion, nonlinear in loads 112 / 110 / 59 | 0.57 | 37 | 0.12 | 0.06 (112) | 0.12 (112,110,104) | 0.25 | 28.45 | 0.0476 |
| 89 | congestion: load pocket at bus 90 | 0.99 | 12 | 0.23 | 0.33 (90) | 0.48 (90,88,85) | 0.62 | 27.25 | 0.0356 |
| 103 | congestion: price drops in 3.5% of samples | 0.63 | 18 | 0.04 | 0.06 (112) | 0.11 (112,110,104) | 0.19 | 28 | 0.9505 |

Thresholds sit between two price levels with P(λ > c) near 4% at θ0. Bus 103 has no upper tail (its price is at the top level 96.5% of the time and drops otherwise), so its event is P(λ103 > 28) ≈ 0.965; its band equals that of the 3.5% drop event. At buses 49, 10, 75, 106 and 112 the 4% event is the same set of price regions (the two highest-load regions), so those P rows share one band; bus 89's event (3.0%) is one of the two.

## 2. Runs

experiments/case118_nested.py, tags gauss = results/case118_nested/buses_gauss/, t = results/case118_nested/buses_t/, skewt = results/case118_nested/buses_skewt/; B = 100 θ draws × R = 1,000, delta run n = 100,000, variants all and bias; seeds in each summary.md (base 20264000 / 20265000 / 20266000). Parameter-uncertainty sizes, identical for every model: bias Δ_b from nyiso_param_table 'b, zones pooled', Cov(b) = Δ_b² C; bias Δ_b 0.299 (Cov ∝ C), spread Δ_s 0.179 on log s, r 0.074, ρ Fisher z Δ_z 0.113 scaled by a_i a_j, between-pair 0.29 (run record rc.parquet = cn.grid_reference_changes(): nyiso_param_table/tracking.parquet, nyiso_spread_tracking hour_pooled, rho_delta); tail Δ(1/ν) 0.0601, r 0.29, skew Δg 0.0239, r 0.35 (nyiso_shape_tracking; t and skew-t only). Base shapes: ν 7.708 (t, skew-t), g 0.0095 (skew-t).

## 3. Per bus

Q(θ0) ± se; B corrected (delta method) in total and by group; σ_I nested with the total-bias control variate; n* = (σ_Q / B)². Flag: t or skew-t differs from Gaussian by more than 2 combined se in Q(θ0) (Q) or in total B (B).

| Q | model | Q(θ0) | B total | bias | spread | ρ | tail | skew | σ_I CV | n* | flag |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E[λ49] | gauss | 29 ± 0.011 | 0.897 ± 0.0032 | 0.895 | 0.0547 | 0.0316 | - | - | 0.866 ± 0.037 | 14 |  |
| E[λ49] | t | 29 ± 0.011 | 0.901 ± 0.0035 | 0.899 | 0.052 | 0.0296 | 0 | - | 0.88 ± 0.04 | 14 |  |
| E[λ49] | skewt | 29 ± 0.011 | 0.909 ± 0.0035 | 0.906 | 0.0544 | 0.0314 | 0.0094 | 0.0144 | 0.869 ± 0.032 | 14 | B |
| P(λ49>35) | gauss | 0.0481 ± 0.00068 | 0.032 ± 0.00046 | 0.0299 | 0.0102 | 0.00543 | - | - | 0.0363 ± 0.0031 | 45 |  |
| P(λ49>35) | t | 0.0462 ± 0.00066 | 0.0303 ± 0.00044 | 0.0284 | 0.0094 | 0.00507 | 0.000711 | - | 0.0394 ± 0.004 | 48 | B |
| P(λ49>35) | skewt | 0.0483 ± 0.00068 | 0.031 ± 0.00044 | 0.0289 | 0.00982 | 0.00528 | 0.000662 | 0.00134 | 0.0342 ± 0.0025 | 48 |  |
| E[λ10] | gauss | 27.4 ± 0.0053 | 0.438 ± 0.0015 | 0.437 | 0.0236 | 0.0138 | - | - | 0.422 ± 0.017 | 14 |  |
| E[λ10] | t | 27.4 ± 0.0052 | 0.441 ± 0.0016 | 0.44 | 0.0227 | 0.013 | 0 | - | 0.429 ± 0.019 | 14 |  |
| E[λ10] | skewt | 27.4 ± 0.0053 | 0.444 ± 0.0017 | 0.443 | 0.0235 | 0.0137 | 0.00133 | 0.00656 | 0.417 ± 0.016 | 14 | B |
| P(λ10>30) | gauss | 0.0481 ± 0.00068 | 0.032 ± 0.00046 | 0.0299 | 0.0102 | 0.00543 | - | - | 0.0363 ± 0.0031 | 45 |  |
| P(λ10>30) | t | 0.0462 ± 0.00066 | 0.0303 ± 0.00044 | 0.0284 | 0.0094 | 0.00507 | 0.000711 | - | 0.0394 ± 0.004 | 48 | B |
| P(λ10>30) | skewt | 0.0483 ± 0.00068 | 0.031 ± 0.00044 | 0.0289 | 0.00982 | 0.00528 | 0.000596 | 0.00136 | 0.0342 ± 0.0025 | 48 |  |
| E[λ75] | gauss | 26.1 ± 0.001 | 0.0839 ± 0.00032 | 0.0836 | 0.00596 | 0.00342 | - | - | 0.0813 ± 0.0036 | 14 |  |
| E[λ75] | t | 26.1 ± 0.00099 | 0.0842 ± 0.00035 | 0.0839 | 0.00564 | 0.0032 | 6.48e-05 | - | 0.0827 ± 0.0039 | 14 |  |
| E[λ75] | skewt | 26.1 ± 0.001 | 0.0848 ± 0.00036 | 0.0845 | 0.00591 | 0.00337 | 0.000215 | 0.00107 | 0.08 ± 0.0031 | 14 |  |
| P(λ75>26.6) | gauss | 0.048 ± 0.00068 | 0.032 ± 0.00046 | 0.0298 | 0.0101 | 0.00543 | - | - | 0.0363 ± 0.0032 | 45 |  |
| P(λ75>26.6) | t | 0.0461 ± 0.00066 | 0.0303 ± 0.00044 | 0.0283 | 0.00937 | 0.00507 | 0.000794 | - | 0.0391 ± 0.004 | 48 | Q B |
| P(λ75>26.6) | skewt | 0.0482 ± 0.00068 | 0.0309 ± 0.00044 | 0.0288 | 0.00982 | 0.00526 | 0.000627 | 0.00134 | 0.034 ± 0.0025 | 48 |  |
| E[λ106] | gauss | 27.6 ± 0.0017 | 0.106 ± 0.001 | 0.103 | 0.0217 | 0.00108 | - | - | 0.116 ± 0.0064 | 26 |  |
| E[λ106] | t | 27.6 ± 0.0018 | 0.105 ± 0.001 | 0.103 | 0.0218 | 0.000974 | 0.00184 | - | 0.126 ± 0.012 | 31 |  |
| E[λ106] | skewt | 27.6 ± 0.0018 | 0.106 ± 0.0011 | 0.104 | 0.0219 | 0.00103 | 0.00143 | 0.00529 | 0.115 ± 0.0072 | 29 |  |
| P(λ106>28.13) | gauss | 0.0476 ± 0.00067 | 0.0317 ± 0.00046 | 0.0296 | 0.01 | 0.00543 | - | - | 0.0355 ± 0.0031 | 45 |  |
| P(λ106>28.13) | t | 0.0457 ± 0.00066 | 0.03 ± 0.00044 | 0.0281 | 0.00916 | 0.00508 | 0.000692 | - | 0.0384 ± 0.004 | 48 | Q B |
| P(λ106>28.13) | skewt | 0.0479 ± 0.00068 | 0.0307 ± 0.00044 | 0.0287 | 0.00967 | 0.00527 | 0.000566 | 0.00134 | 0.0337 ± 0.0025 | 48 |  |
| E[λ112] | gauss | 28.2 ± 0.0018 | 0.0901 ± 0.0015 | 0.084 | 0.0325 | 0.0035 | - | - | 0.116 ± 0.0093 | 40 |  |
| E[λ112] | t | 28.2 ± 0.014 | 0.0867 ± 0.035 | 0.0786 | 0.0194 | 0.00396 | 0.0309 | - | 0.132 ± 0.02 | 2562 |  |
| E[λ112] | skewt | 28.2 ± 0.0019 | 0.0878 ± 0.0015 | 0.0813 | 0.0324 | 0.00333 | 0.000221 | 0.0068 | 0.155 ± 0.043 | 46 |  |
| P(λ112>28.45) | gauss | 0.0476 ± 0.00067 | 0.0317 ± 0.00046 | 0.0296 | 0.01 | 0.00543 | - | - | 0.0355 ± 0.0031 | 45 |  |
| P(λ112>28.45) | t | 0.0457 ± 0.00066 | 0.03 ± 0.00044 | 0.0281 | 0.00916 | 0.00508 | 0.000661 | - | 0.0384 ± 0.004 | 48 | Q B |
| P(λ112>28.45) | skewt | 0.0479 ± 0.00068 | 0.0307 ± 0.00044 | 0.0287 | 0.00967 | 0.00527 | 0.000566 | 0.00134 | 0.0337 ± 0.0025 | 48 |  |
| E[λ89] | gauss | 25.6 ± 0.0031 | 0.236 ± 0.00083 | 0.235 | 0.0123 | 0.00731 | - | - | 0.251 ± 0.016 | 18 |  |
| E[λ89] | t | 25.6 ± 0.0031 | 0.243 ± 0.00088 | 0.243 | 0.00971 | 0.00682 | 0.00187 | - | 0.231 ± 0.014 | 16 | B |
| E[λ89] | skewt | 25.6 ± 0.0031 | 0.245 ± 0.00089 | 0.244 | 0.0103 | 0.00695 | 0.00157 | 0.0122 | 0.234 ± 0.016 | 16 | B |
| P(λ89>27.25) | gauss | 0.0356 ± 0.00059 | 0.0241 ± 0.00041 | 0.0226 | 0.0071 | 0.00445 | - | - | 0.0251 ± 0.002 | 59 |  |
| P(λ89>27.25) | t | 0.0338 ± 0.00057 | 0.0227 ± 0.0004 | 0.0214 | 0.00616 | 0.00412 | 0.000348 | - | 0.028 ± 0.0032 | 64 | Q B |
| P(λ89>27.25) | skewt | 0.0349 ± 0.00058 | 0.0229 ± 0.00039 | 0.0215 | 0.00675 | 0.00423 | 0.000317 | 0.00051 | 0.0251 ± 0.0022 | 64 | B |
| E[λ103] | gauss | 28.5 ± 0.002 | 0.0917 ± 0.0018 | 0.0826 | 0.0394 | 0.00512 | - | - | 0.126 ± 0.012 | 48 |  |
| E[λ103] | t | 28.5 ± 0.0021 | 0.0868 ± 0.0017 | 0.0778 | 0.0384 | 0.00461 | 0 | - | 0.133 ± 0.021 | 60 |  |
| E[λ103] | skewt | 28.5 ± 0.0021 | 0.0876 ± 0.0017 | 0.078 | 0.039 | 0.00485 | 0 | 0.00776 | 0.102 ± 0.0097 | 56 |  |
| P(λ103>28) | gauss | 0.951 ± 0.00069 | 0.0336 ± 0.00048 | 0.0305 | 0.014 | 0.00148 | - | - | 0.045 ± 0.0043 | 42 |  |
| P(λ103>28) | t | 0.952 ± 0.00068 | 0.0312 ± 0.00045 | 0.0283 | 0.0132 | 0.00131 | 0.000344 | - | 0.043 ± 0.0061 | 47 | B |
| P(λ103>28) | skewt | 0.953 ± 0.00067 | 0.0315 ± 0.00046 | 0.0284 | 0.0135 | 0.00128 | 0.000688 | 0.00208 | 0.0352 ± 0.0035 | 45 | Q B |

## Files

`selection.parquet`: every bus's diagnostics. `compare.parquet`: tidy per bus, model, q and group: B, se_B, Q0, se_Q0, sigma_Q; for group all also sigma_I (plain and CV) ± se, n_star, n_star_cv, mean shift ± se.

