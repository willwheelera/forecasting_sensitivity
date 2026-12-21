# Short-term locational marginal price forecasting and distribution sensitivity

## Motivation

In power grid operation, uncertainty in weather and power demand makes generation levels and prices hard to predict.
Weather and power demand are forecast hours to a day ahead, and forecast errors are modelled as probability distributions.
These distributions can be propagated to distributions of LMPs, which battery operators use to plan charging and discharging.
There has been work on calculating this LMP uncertainty.

If the distribution itself is uncertain (the shape of the tail, or a parameter fitted from data), the LMP carries an additional uncertainty.
Standard tools for distributional sensitivity are likelihood-ratio reweighting between two distributions and the expectation of a log derivative (the score) for the sensitivity to a parameter.
This project applies them to LMP distributions.

## Research question

Which features of the forecast-error distribution determine battery-relevant price risk at a node, and how much does uncertainty in that distribution move the price statistics?

The quantities that matter to a battery are:
- the expected price E[λ],
- spike probabilities P(λ > c) and the probability of load shedding P(shed),
- the expected excess E[(λ − c)⁺] and the tail mean T = E[λ | λ > c],
- the value of a charging decision.

The uncertain features of the error model in scope are bias, spread, tail weight, skew, spatial correlation, and the error family.
Out of scope is uncertainty in the price map itself: outages, line ratings, offers, unit commitment, scarcity-pricing rules, and the battery's own effect on price.

## Perspective

With linear or piecewise-linear costs, the LMP is piecewise constant in net load (Ji–Thomas–Tong critical regions).
Gradients of sampled prices are zero almost everywhere, so sensitivity has to come from probability moving across the boundaries where the price jumps:

    ∂E_θ[λ]/∂θ = Σ_boundaries (price jump) × (probability flux across the boundary under a change in θ)

The price outcome depends on the error distribution only near a few constraint transitions, weighted by their price jumps.
Model-based price forecasting propagates an assumed error distribution through the OPF and treats it as correct.
This project instead treats the error distribution as uncertain and asks how far that moves the price statistics.

Related but different: value-oriented and decision-focused forecasting (e.g. Sang et al. 2022) target the forecast, not the error model.

## State of the research (as of Oct 2026)

**Statistical / ML price forecasting** is the largest body of work. Price is treated as a time series with exogenous features (load, wind, solar forecasts, fuel, lags).
Reviews: Weron 2014; Nowotarski & Weron 2018 (probabilistic); Lago et al. 2021 (LEAR/DNN benchmarks, `epftoolbox`); O'Connor et al. 2026 (probabilistic, through conformal prediction).
Probabilistic methods include quantile regression averaging, distributional neural networks (Marcjasz et al. 2023), and conformal prediction (Kath & Ziel 2021; AgACI; EnbPI/SPCI).
Nearly all of it targets zonal or system day-ahead prices, not nodal real-time LMPs, and there are no standard nodal benchmarks.

**Model-based nodal LMP forecasting** propagates input uncertainty through OPF or economic dispatch.
Monte Carlo with load uncertainty (Bo & Li 2009); global sensitivity and congestion pattern forecasting (Zhou, Tesfatsion & Liu 2010, 2011).
The closest prior work is Ji, Thomas & Tong 2017: multiparametric programming partitions the uncertainty space into critical regions, each with a single LMP vector, so the LMP forecast reduces to region probabilities.
Nesti et al. 2021 ("Large Fluctuations in LMPs") studies the piecewise-affine map from renewable injections to LMPs and the resulting spikes.

**Surrogate OPF models** (GNN / DNN proxies; Zhang, Karve & Mahadevan 2025; Fioretto et al. 2020) speed up Monte Carlo but mostly predict dispatch and cost. Accurate duals (LMPs), especially near region boundaries, are less developed.

**Uncertainty-aware pricing** (Mieth, Kim & Dvorkin 2020; Mieth & Dvorkin 2020) derives prices from chance-constrained OPF. This is market design rather than forecasting, but it shapes the prices being forecast.

**Storage-oriented forecasting**: arbitrage under DA/RT price uncertainty (Krishnamurthy et al. 2018), decision-focused price prediction for storage (Sang et al. 2022), forecasts combined with deep RL control (Sage et al. 2024).

## Open problems relevant to batteries

1. **Tails / spikes.** RT spikes (scarcity, ramp shortfalls, constraint penalty prices) drive most arbitrage revenue but are poorly calibrated; CRPS is insensitive to tail errors.
2. **Discontinuity / multimodality.** With stepwise offers, LMP is piecewise constant in net load, so the price distribution is lumpy and multimodal.
3. **Joint distributions.** Batteries care about intra-day spreads, i.e. temporal dependence; most probabilistic work gives per-hour marginals.
4. **Information asymmetry.** Participants lack the network model, outages and offers; structural models assume ISO-level knowledge, ML models ignore physics.
5. **Input error model uncertainty.** Errors are correlated across sites and hours and fitted from short histories. How errors in the *error model* propagate to the LMP distribution, and which features of it matter for prices, is largely unstudied. **This is the question this project targets.**
6. **Nonstationarity.** Storage buildout changes price formation, so historical models drift.
7. **Evaluation.** No nodal RT benchmarks; forecast skill is rarely tied to decision value.

## Methods

Setup: forecast errors ξ ~ p_θ (load, by bus and hour); λ(ξ) = LMPs from a DC-OPF (power-balance duals).
Every price statistic uses the capped price min(λ, VOLL); the raw LMP stays in the sample files.

- **Exact answers in low dimension, as ground truth.** In 1-D the price map is a step function (`lmpsens.exact1d`); in 2-D the regions are polygons and the statistics are integrals of p_θ over them.
- **Likelihood ratio (score function).** ∂_θ E_θ[λ] = E_θ[(λ(ξ) − b) ∂_θ log p_θ(ξ)]. It treats the OPF as a black box and gives every parameter from the same solves.
- **Local interval B.** A linear sensitivity: the likelihood-ratio gradient times how far each parameter group moves. It is cheap but heuristic, not an sd.
- **Nested simulation (reference).** Outer draws of θ from the distribution of parameter drift, inner OPF samples at each θ. The sd over outer draws is the nested sd. Outer draws are stratified; inner samples use importance sampling.
- **Importance sampling** for rare shedding: a mixture proposal along zone directions, built from a scan from the forecast.
- **Reweighting.** Solve once and reweight to other p_θ, only from a heavier-tailed proposal; ESS does not detect the wrong direction.
- **Data sampling.** The bootstrap of historical errors (years, then days) as the nonparametric alternative to the fitted model.
- **Error model.** Per zone, a Jones–Faddy skew-t with its own mean and sd, all parameters fitted together by maximum likelihood (`results/tailfront_fits/zone_fits.parquet`), plus bus correlation (rho) and a bus nugget (nug). Parameter groups: bias, spread (log s), tail (1/ν), skew (g), rho, nug.

**Limits.** A test-system dispatch is not the ISO's offer-based clearing, and price-map uncertainty is out of scope.

## Plan

1. **3-bus toy. Done.** Exact answers, estimators compared, reweighting checked.
2. **The 5-bus example (PJM 5-bus, modified from Li 2007). Done as a methods testbed.** Boundary flux, the sampling estimator, price risk and estimation error, in `notes/lmp_sensitivity.tex`.
3. **Measured errors and forecast models (NYISO, ERCOT). Done.** Parameter fits and their year-to-year variation; a reference forecast.
4. **Grids (New York, Texas 2k). Paper in progress** (`notes/paper_outline.tex`): intervals on price statistics from parameter drift and the error family, against data sampling and sampling error.
5. **Battery decision. Pending:** commit-vs-keep at TX bus 7293, waiting on the TX `strata_A_ml_inner` run (`notes/job_queue.md`).
6. **Next paper:** parameter estimation for every ISO with public data.

Open decisions are in `notes/topic_queue.md`.

## Results

Units: prices and price statistics in $/MWh, probabilities unitless, loads and errors in MW.
Errors are raw ISO day-ahead forecast errors (actual − ISO forecast) unless stated.
Every MC number is ±1 se.

### 3-bus toy (methods check)

Source: `results/toy_3bus/summary.md` (`experiments/toy_3bus.py`, ~11 s). Net load 200 MW + ξ, error sd 30 MW; bus-3 LMP 0 / 20 / 80 / 1000 (VOLL).
- Pathwise gradients are exactly zero: on 2000 LP solves the sampled price derivative was never nonzero, while the true ∂E[λ]/∂μ = 0.99.
- The likelihood ratio converges to the exact gradient, and needs about 7× fewer solves than finite differences for the tail index ν.
- Reweighting 20,000 solves reproduces 38 error models within about 1 se, but only from a heavier-tailed proposal. The reverse direction gives 11× the error and 67% coverage of ±2 se intervals while ESS looks healthy.
- At small n most failures come from missing the VOLL region (`results/toy_3bus_smalln/`).

### The 5-bus example (methods testbed)

Sources: `results/pjm5_flux/`, `results/pjm5_compare/`, `results/pjm5_risk/`, `results/pjm5_estimation/`; write-up in `notes/lmp_sensitivity.tex`.
- Boundary-flux sensitivities match exact region integrals in 2-D and spherical-radial integrals in 3-D, with one OPF solve per region visited.
- The latent Burr sampling estimator is unbiased against the exact references and gives trustworthy standard errors where plain sampling of Student-t models does not.
- E barely responds to the error model; the tail statistics respond strongly, to the spread, the tail weight and the correlation.

### Measured error parameters

Source: `results/nyiso_params/summary.md` (NYISO, 11 zones, Mar 2005 – Feb 2026, 21 season-years) and `results/ercot_params/summary.md` (ERCOT, 8 zones, season-years 2017/18 – 2025/26). τ is the sd of a parameter across years, net of sampling noise.
- Only winter tail weight varies from year to year. NYISO τ of the Student-t 1/ν is 0.058 in winter, 0.011 in spring and 0.000 in summer and autumn. On synthetic data with constant 1/ν the same pipeline gives τ = 0.025, so only winter clears that floor.
- The difference in spread between midday and night is marginal. NYISO summer log s (log of sd over load) is −3.031 at hours 12–15 and −3.239 at hours 0–3, with τ 0.143–0.198 in those blocks.
- ERCOT year-to-year τ: bias/sd 0.497, log s 0.140, rho 0.074, 1/ν 0.047 (one-year se 0.064).

### Forecast models

Sources: `results/{nyiso,ercot}_forecast_{harmonic,gas}/summary.md`, `results/{ny,texas2k}_buscorr_pooled/summary.md`; 0 OPF solves. Score = mean log predictive density per zone-hour, paired by test year against the hour-block model, ±1 se over years (NYISO 16 test years, ERCOT 4).
- A daily-cycle profile fitted on recent history (harm_blend) beats hour blocks in every test year: NYISO +0.1155 ± 0.0124, ERCOT +0.1947 ± 0.0281.
- A score-driven (GAS) update on top of it (gas_both_harm_blend) is the reference forecast: NYISO +0.1243 ± 0.0134, ERCOT +0.2036 ± 0.0295.
- Bus correlation uses ns_exp_size (per-zone length scales): χ²/dof 4.76 (NY) and 6.69 (TX). Median off-diagonal bus ρ is 0.00401 (NY) and 0.00379 (TX).

### Grids: New York and Texas 2k

The New York case has 1446 loaded buses in 11 zones (summer hours 16–19), VOLL 2000 $/MWh; the Texas 2k case has 1165 loaded buses in 8 zones, VOLL 5000 $/MWh.
The threshold c is the 0.9 quantile at the fitted θ0 from the centre run `mixbus_T_B2000_ml`: 32.49 at NY bus 1486, 235.42 at TX bus 7293.

**Parameter drift gives a wide spread of price statistics, far above sampling error.**
Sources: `results/ny_nested/strata_A_ml/error_table.md` (2000 θ draws, 6,042,620 OPF solves) and `results/texas2k_nested/strata_A_ml/error_table.md` (2000 θ draws, 1,316,990 OPF solves).

| statistic | Q0 at θ0 | nested mean | nested sd | fixed-θ0 se at equal solves |
|---|---|---|---|---|
| NY E[λ1486] | 34.6 ± 0.19 | 36 ± 0.068 | 4.63 ± 0.16 | 0.024 |
| NY P(λ1486 > 32.49) | 0.0994 ± 0.00095 | 0.117 ± 0.0013 | 0.05 ± 0.001 | |
| NY P(shed) | 0.00085 ± 9.2e-05 | 0.00147 ± 2.7e-05 | 0.00192 ± 6.5e-05 | |
| NY T(λ1486 > 32.49) | 55.9 ± 1.8 | 63 ± 0.41 | 30.2 ± 0.64 | |
| TX E[λ7293] | 284 ± 2 | 382 ± 3 | 252 ± 6.5 | 0.56 |
| TX P(λ7293 > 235.42) | 0.0998 ± 0.00095 | 0.122 ± 0.0018 | 0.0817 ± 0.0015 | |
| TX P(shed) | 0.0181 ± 0.00042 | 0.0389 ± 0.00063 | 0.0518 ± 0.0014 | |
| TX T(λ7293 > 235.42) | 1.13e3 ± 18 | 1.58e3 ± 29 | 1.28e3 ± 24 | |

- The nested mean sits above Q0 on both grids: averaging over drift raises the expected price and the shedding probability.
- The distribution over draws is skewed. The 95% quantile of E[λ] over draws is 45.2 ± 0.37 (NY 1486) and 905 ± 17 (TX 7293).
- Fewer draws give the same sds. With 200 draws (`strata_A_ml_subset200`; 604,140 and 130,790 solves) the E and P(shed) sds agree with the 2000-draw run within 1 se: NY E[λ1486] 4.85 ± 0.62, TX E[λ7293] 265 ± 26.
- The plain nested runs (`results/{ny,texas2k}_nested/mixbus_T_B2000_ml/summary.md`, 3,000,000 solves each) agree: NY E[λ1486] sd 5.07 ± 0.33, TX E[λ7293] sd 240 ± 8.3.
- TX T7293 is not settled. Its nested sd is 1.28e3 ± 24 (half-sample se), 1.16e3 ± 24 (10-group jackknife, `strata_A_ml_jk10`) and 1.04e3 ± 14 in the plain run. This is under investigation.

**The local interval B is a separate, cheaper number, not an sd.**
Source: `results/cross_group_effect_strata_A_ml/summary.md` (no OPF solves).
- B with independent groups: 2.523 for NY E[λ1486], 140.8 for TX E[λ7293].
- On TX the linear interval Q0 ± 1.645 B runs negative at three buses (`results/texas2k_nested/strata_A_ml/summary.md`); the nested 5–95% range of E[λ7293] is 193–905.

**Correlation between parameter groups matters on NY, little on TX.**
Source as above. B with correlated groups over B with independent groups: NY E[λ1486] 0.722 ± 0.077, NY P(shed) 0.356 ± 0.176, NY T1486 0.772 ± 0.069; TX E[λ7293] 1.047 ± 0.038, T7293 1.042 ± 0.033. The dominant NY pair is log s with 1/ν; the dominant TX pair is bias with log s.

**The error family matters little next to parameter drift.**
Sources: `results/{ny,texas2k}_family_paired_four/summary.md` (300,000 solves each; skew-t, JSU and NIG, each from its own maximum-likelihood fit, common random numbers).
- NY E[λ1486]: JSU − skew-t 0.237 ± 0.039, NIG − skew-t 0.131 ± 0.025, against a nested sd of 4.63.
- TX E[λ7293]: JSU − skew-t 5.92 ± 0.38, NIG − skew-t 1.38 ± 0.17, against a nested sd of 252.
- P(shed), JSU − skew-t: NY 0.00011 ± 3.3e-05, TX 0.00105 ± 0.0001.

**Data sampling agrees with the fitted model on E[λ] and P(shed).**
Sources: `results/ny_bootstrap/summary.md` (7728 historical hours, 21 years, 7728 solves, shed in 4 hours) and `results/texas2k_bootstrap/summary.md` (3308 hours, 9 years, 3308 solves, shed in 63 hours). Data sampling se is clustered by year; the fitted value is Q0 at θ0.
- NY E[λ1486]: 33.99 ± 0.77 against 34.58 ± 0.19. TX E[λ7293]: 291.3 ± 22 against 283.8 ± 2.
- TX P(shed): 0.01904 ± 0.0047 against 0.01815 ± 0.00042.
- TX P(λ7293 > 235.42) is higher in the data: 0.1415 ± 0.013 against 0.09982 ± 0.00095.
- The bootstrap 5–95% interval of the tail mean T is 37.88–72.55 (NY 1486) and 585.8–1279 (TX 7293).

**Importance sampling cuts the variance of P(shed).**
Sources: `results/{ny,texas2k}_is_zone/ml/summary.md`. Variance ratio of plain to IS per sample: 280.4 ± 3.4 (NY), 23.6 ± 0.1 (TX); at equal total solves including the scan: 234.6 ± 2.9 (NY, 107,541 solves), 20.0 ± 0.1 (TX, 106,102 solves).

**n\*, the sample size beyond which parameter uncertainty exceeds sampling error,** is being recomputed for the maximum-likelihood fit; the existing `nstar.md` files predate it.

**Battery decision.** Commit-vs-keep at TX bus 7293 is pending on the TX `strata_A_ml_inner` run.

## Repository layout

- `lmpsens/`: the library. `dcopf.py` (DC-OPF on a persistent Gurobi model, capped prices), `distributions.py` (error models with scores), `exact1d.py` and `regions.py` (exact 1-D and region-based references), `estimators.py` (likelihood ratio, reweighting, KL), `nested.py`, `outer_strata.py`, `inner_is.py`, `importance.py` (nested simulation and importance sampling), `bootstrap.py` (data sampling), `crossgroup.py` (correlated groups), `harmonic.py`, `gas.py`, `buscorr.py` (forecast and correlation models), `matpower.py` (case files).
- `experiments/`: data generation; each writes `results/<experiment>/summary.md`.
  - Toy and the 5-bus example: `toy_3bus*.py`, `pjm5_*.py`.
  - Measured errors and forecasts: `params.py`, `zone_fits.py`, `forecast_*.py`.
  - Grids: `grid_cases.py` (case setup, thresholds, capped statistics), `nested.py` (nested runs, `--case ny` or `texas2k`), `family_paired.py`, `ny_bootstrap.py` (data sampling), `cross_group_effect.py`, `nstar_grids.py`, `battery_threshold.py`.
- `data_prep/`: downloads and conversion of NYISO and ERCOT data into `data/`.
- `figures/`: `plots.py` (general plot types), `style.py` (palette), one script per experiment.
- `notes/`: `lmp_sensitivity.tex` (methods notes, the 5-bus example, Appendix A the toy), `paper_outline.tex` (the paper), `topic_queue.md`, `job_queue.md`. Build with `latexmk -pdf`.
- `tests/`: `uv run pytest` (slow tests: `-m slow`).

## Environment notes

- Managed with uv: `uv sync` (installs this project in editable mode), then `uv run ...`. Gurobi academic license at `~/gurobi.lic`.
- Egret comes from PyPI (`gridx-egret`). `Egret/` is a separate local clone, not installed.
- All LPs use Gurobi. `lmpsens.dcopf` builds the model once and only updates load and bounds between solves.

## References

Full entries are in `references.bib`, exported from Zotero. Citations in the text are author-year.
