# Short-term locational marginal price forecasting and distribution sensitivity

## Motivation

In power grid operation, uncertainty in weather and power demand lead to challenges in predicting generation levels and prices.
Weather and power demand are forecasted hours to a day ahead and forecast errors are modeled as probability distributions.
These distributions can be propagated to distributions in LMPs, which are important for battery operators to plan charging and discharging.
There has been work on calculating this LMP uncertainty.

If the distribution itself is uncertain, for example the shape of the tail, or a parameter that was empirically fit, there is an additional uncertainty on the LMP.
There are some methods for calculating distributional sensitivity.
Straightforward approaches are weighting samples by likelihood ratios to compare two different distributions, or taking the expectation of a log derivative to get the sensitivity to a distribution parameter.
These methods could be applied to sensitivity of LMP distributions.

## Research question

Which features of the forecast-error distribution determine battery-relevant price risk at a node, and how should error models be evaluated and fit given that?

Expected-price sensitivity is one tool for this, not the goal. The quantities that matter to a battery are:
- price spreads across hours,
- spike probabilities P(λ > c) and upper quantiles,
- the value of an actual charging strategy.

The uncertain features of the error model in scope are:
- spread,
- tail shape,
- spatial correlation (load and wind at different buses),
- temporal correlation (across hours),
- estimation error from short histories.

Out of scope for now is uncertainty in the price map itself: outages, line ratings, offers, unit commitment, scarcity-pricing rules, and the battery's own effect on price.

## Perspective

With linear or piecewise-linear costs, the LMP is piecewise constant in net load (Ji–Thomas–Tong critical regions). Gradients of sampled prices are zero, so sensitivity has to be computed from probability moving across the boundaries where the price jumps:

    ∂E_θ[λ]/∂θ = Σ_boundaries (price jump) × (probability flux across the boundary under a change in θ)

The price outcome therefore depends on the error distribution only near a few constraint transitions, weighted by their price jumps. Model-based price forecasting propagates an assumed error distribution through the OPF and treats it as correct. This view suggests three things we have not yet found in the literature:

1. **Price-relevant evaluation of error models.** Error models are fit and scored by global accuracy (likelihood, MAE), but only the probability near a few boundaries matters for prices. A price-relevant score would weight errors by the price jumps of the boundaries they affect.
2. **Attribution to constraints.** Each boundary is a specific constraint transition (a line congesting, scarcity starting). Splitting the sensitivity by boundary tells an operator which forecast risk drives their price risk.
3. **Robustness bounds.** KL intervals bound price outcomes over all error models near the fitted one, not just within one parametric family.

Related but different: value-oriented and decision-focused forecasting (e.g. Sang et al. 2022) target the forecast, not the error model. Before claiming novelty, run a targeted literature search for price-relevant scoring of error models.

## State of the research (as of Oct 2026)

**Statistical / ML price forecasting** is the largest body of work. Price is treated as a time series with exogenous features (load, wind, solar forecasts, fuel, lags).
Reviews: Weron 2014; Nowotarski & Weron 2018 (probabilistic); Lago et al. 2021 (LEAR/DNN benchmarks, `epftoolbox`); O'Connor et al. 2026 (probabilistic, through conformal prediction).
Probabilistic methods include quantile regression averaging, distributional neural networks (Marcjasz et al. 2023), and conformal prediction (Kath & Ziel 2021; AgACI; EnbPI/SPCI).
Nearly all of it targets zonal/system day-ahead prices, not nodal real-time LMPs, and there are no standard nodal benchmarks.

**Model-based nodal LMP forecasting** propagates input uncertainty through OPF / economic dispatch.
Monte Carlo with load uncertainty (Bo & Li 2009); global sensitivity and congestion pattern forecasting (Zhou, Tesfatsion & Liu 2010, 2011).
The most relevant prior work is Ji, Thomas & Tong 2017: multiparametric programming partitions the uncertainty space into critical regions, each with a single LMP vector, so the LMP forecast reduces to computing region probabilities.
Nesti et al. 2021 ("Large Fluctuations in LMPs") studies the piecewise-affine map from renewable injections to LMPs and the resulting spikes.

**Surrogate OPF models** (GNN / DNN proxies; Zhang, Karve & Mahadevan 2025; Fioretto et al. 2020) speed up Monte Carlo, but mostly predict dispatch/cost. Accurate duals (LMPs), especially near region boundaries, are less developed.

**Uncertainty-aware pricing** (Mieth, Kim & Dvorkin 2020; Mieth & Dvorkin 2020) derives prices from chance-constrained OPF. This is market design rather than forecasting, but it shapes the prices being forecast.

**Storage-oriented forecasting**: arbitrage under DA/RT price uncertainty (Krishnamurthy et al. 2018), decision-focused price prediction for storage (Sang et al. 2022), forecasts combined with deep RL control (Sage et al. 2024).

## Open problems relevant to batteries

1. **Tails / spikes.** RT spikes (scarcity, ramp shortfalls, constraint penalty prices) drive most arbitrage revenue but are poorly calibrated; CRPS is insensitive to tail errors.
2. **Discontinuity / multimodality.** With stepwise offers, LMP is piecewise constant in net load, so the price distribution is lumpy and multimodal; smooth parametric output models are structurally wrong.
3. **Joint distributions.** Batteries care about intra-day spreads, i.e. temporal dependence; most probabilistic work gives per-hour marginals.
4. **Information asymmetry.** Participants lack the network model, outages, and offers; structural models assume ISO-level knowledge, ML models ignore physics.
5. **Input error model uncertainty.** NWP ensembles are under-dispersive; errors are correlated across sites and hours and fit empirically from short histories. How errors in the *error model* propagate to the LMP distribution, and which features of it matter for prices, is largely unstudied. **This is the gap this project targets.**
6. **Nonstationarity.** Rapid storage buildout changes price formation (spreads flatten), so historical models drift.
7. **Evaluation.** No nodal RT benchmarks; forecast skill rarely tied to decision value.

## Methods

Setup: forecast errors ξ ~ p_θ (load and wind, by bus and hour); λ(ξ) = LMPs from DC-OPF / economic dispatch (power-balance duals).

- **Exact answers in low dimension, as ground truth.** In 1-D the price map is a step function, and `lmpsens.exact1d` finds the breakpoints and gives E[λ] and its gradient from the CDF. In 2-D the critical regions are polygons, so the same quantities are integrals of p_θ over polygons.
- **Likelihood ratio (score function).** ∂_θ E_θ[λ] = E_θ[(λ(ξ) − b) ∂_θ log p_θ(ξ)]. It treats the OPF as a black box, needs no boundaries, and gives every parameter from the same solves. Its variance grows with dim ξ.
- **Line-conditional estimator (hypothesis, to be tested).** For each sample, pick a direction, find the price breakpoints along that line by parametric LP, and integrate exactly along it. This is `exact1d` applied one random line at a time. It should be unbiased with much lower variance, and it attributes sensitivity to specific boundaries for free.
- **Solve once, reweight many.** Sample from a broad, heavier-tailed proposal, store λ and active sets, and reweight to any p_θ. Only reweight toward lighter tails; ESS does not detect the wrong direction.
- **KL robustness intervals** (Lam 2016): sup over KL(Q‖P) ≤ η of E_Q[λ], by exponential tilting of the samples. The intervals are asymmetric when VOLL is in reach, so the √(2η Var) approximation fails. Wasserstein balls are degenerate here because λ has no useful Lipschitz constant.
- **Estimation error → price uncertainty**, by the delta method (Var ≈ gᵀ Cov(θ̂) g) or a parametric bootstrap. The delta method understates it for short histories.
- **Price-relevant scoring and calibration** of error models: weight by the price jumps at boundaries, or fit θ to observed prices or battery value using likelihood-ratio gradients.

**Risks.**
- The variance of every sample-based estimator is dominated by rare, high-jump boundaries (scarcity), so importance sampling toward them will be needed.
- A test-system dispatch is not the ISO's offer-based clearing.
- Price-map uncertainty (outages, offers) is out of scope; state this explicitly in any result.

## Plan

Stay with toy systems until the methods and the perspective are clear.

1. **1-D toy. ✅ Done** ([results](#step-1-results-3-bus-toy), [notes](notes/lmp_sensitivity.pdf), Appendix A). 3-bus system, one load error. Exact answers, estimators compared, reweighting and KL intervals checked.
2. **1-D, 2-D and 3-D load errors on the PJM 5-bus system (modified from Li 2007). In progress** ([notes](notes/lmp_sensitivity.pdf), Sections 1–5).
   - One network throughout; the problems are nested by which loads are uncertain: B; B and D; B, C and D. The price tracked is the LMP at bus B.
   - Errors: std 10% of each bus load (32 MW at B); in 2-D and 3-D equicorrelated with ρ = 0, 0.5, 0.9. Gaussian, or Student-t (ν = 4) marginals joined by a Gaussian copula (independent Student-t at ρ = 0), plus the elliptical Student-t at ρ = 0, whose shared χ² scale makes large errors coincide across buses.
   - Setup ("the base case"): Li's network with Solitude (bus C) offering $100/MWh instead of $30, so scarcity prices appear inside the plausible range. Li's 900 MW case is used only to check the network (dispatch and LMPs match his). The earlier setup (Solitude $30, forecast 360/220/220 MW) is kept as case `solitude30`, results in `results/*_solitude30/`; with it LMP_B never exceeded $33.51.
   - Operating point: 800 MW forecast, 320/220/260 MW at B/C/D. Here two expensive regions appear, at $84.08 and $119.87/MWh at bus B, 2.15 and 3.00 sd from the forecast in 3-D. B's price can exceed every marginal offer because line A–B is binding in a meshed network. In the forecast region (LMP_B $23.68, Sundance + Brighton marginal, line D–E binding) Sundance is 1.0 sd from zero output, line A–B 2.1 sd from its limit and Brighton 2.7 sd from its maximum. The largest region holds 0.67–0.88 of the probability over the 2-D and 3-D models (3-D Gaussian ρ = 0: 0.82).
   - Correlation moves the price regions in opposite directions in 2-D and 3-D. E[LMP_B] (Gaussian) goes 23.542 → 23.255 → 23.077 $/MWh for ρ = 0, 0.5, 0.9 in 2-D but 23.901 → 24.754 → 25.796 in 3-D. The A–B facet normal is (0.55, 0.40, 0.00) in (B, C, D), so correlating B with C raises the sd of the A–B flow error and makes the $84.08 and $119.87 regions likelier (3-D Gaussian: 0.0144 → 0.0287 and 0.0014 → 0.0219 from ρ = 0 to 0.9). In 2-D (B, D) the normal's D weight is 0.00, so the A–B flow error does not depend on ρ.
   - Done: network and error models (including the Gaussian-copula Student-t, tested against exact densities), validity checks (1-D exact = quasi-Monte Carlo), and the region geometry (regions are fixed polyhedra in load space; the forecast only moves the point).
   - Boundary-flux sensitivity (preliminary; [notes](notes/lmp_sensitivity.pdf), Section 4):
     - Regions are found outward from the forecast, each read from the optimal LP basis with one solve: 62 regions / 62 solves in 2-D, 201 / 201 in 3-D.
     - Bias and spread sensitivities from facet masses match exact region integrals to 2e-6 relative in 2-D (Gaussian 1e-14), and spherical-radial integration within 3.1 se in 3-D. At 1% se the likelihood ratio needs 2.7×10^5–1.0×10^6 samples for a bias and 4.9×10^5–7.5×10^6 for the spread, but only one OPF solve per region visited (8 in 2-D), since results are cached by region. At equal time the two are similar near 1%; beyond that the flux wins by orders of magnitude (results/pjm5_compare/).
     - Bias matters most per plausible change. In 3-D Gaussian, dE[LMP_B]/dμ_B = 0.0907 $/MWh per MW, so a 1 sd (32 MW) bias at B moves E by about 2.9 $/MWh. Compare dE/ds = +3.83 $/MWh per unit s (a 10% wider error gives about +0.38), and dE/dρ = +0.861 (2-D: −0.661).
     - The spread is a difference of large terms, 2-D Gaussian ρ = 0: the Brighton boundary $30 → $84.08 (+2.85) against Brighton $21.74 → $15 (−1.19) and Sundance at zero (−0.47), total +1.71. The forecast region's own facets give −0.10 in 2-D and +0.11 of 3.83 in 3-D.
   - Next for the flux method:
     - Facet terms for ρ and ν, which need a velocity field (the copula has a natural coordinate-wise one).
     - Above 3-D: S_f = (density of n·ξ at d) × P(inside facet | on its hyperplane), the second factor by sampling the conditional distribution on the hyperplane.
     - Test the truncation bound from 1-D projected tails, P(n·ξ > d); at our threshold it never bound.
   - Sampling estimator ([notes](notes/lmp_sensitivity.pdf), Section 2; `experiments/pjm5_sampling.py`, ~50 s):
     - **Latent Burr**: draw w = r u in a standard-normal latent space and map x = T(w) (Cholesky, the t copula's marginal maps, or the elliptical t's radial map). One replicate is a fixed direction grid under one random rotation, with radii stratified in a heavy-tailed Burr XII law (tail 3, scale √k) and weighted χ_k / q. Defaults: 16 directions × 16 radii in 2-D; in 3-D the 32-point grid (icosahedron and dodecahedron, weights 5/14 and 9/14, exact to degree 9) × 8 radii.
     - It is unbiased against the exact (2-D) and spherical-radial (3-D) references: largest |dev| 2.6 and largest block-variance spread 1.3 over all models. Plain iid sampling of the t models has spreads of up to 516 (2-D t4 at ρ = 0.9), so its standard errors are not trustworthy.
     - Speed-up over iid sampling (iid's variance × seconds over the method's; higher is faster), 3-D: 7.4–26.6 over the models and the E, bias, s and ρ quantities (E alone 7.5–20.9), and 8.7–171 for ν.
     - Directions matter less than radii: at 8 radii the 6-, 12-, 20- and 32-point grids reach 5.2, 12.4, 13.2 and 14.3 for E (median over models), and the 32-point grid at 2, 4, 8 and 16 radii reaches 4.3, 6.4, 14.3 and 28.0. Stratified directions, which lose the grids' antipodal pairs, reach 4.5 at 32 × 8.
     - Literature: the same construction as Genz & Monahan's stochastic spherical-radial rules (genz1998, genz1999 in `notes/literature.md`), whose radial rules and degree-3/5 simplex grids we do not use.
   - Price risk at bus B ([notes](notes/lmp_sensitivity.pdf), Section 5; `experiments/pjm5_risk.py`, 6 s for 448 blocks; 16 blocks of 256 replicates per model):
     - LMP_B takes one value per region, so its distribution is the level probabilities p_v = P(LMP_B = v), all estimated with their gradients from the same samples. Quantities: E, spike probabilities P(LMP_B > c), the expected excess E[(LMP_B − c)⁺] (what selling 1 MWh whenever the price is above c earns over c; c = 25, 50, 100 $/MWh) and CVaR.
     - Checked for all 28 models (1-D to 3-D; the pjm5_flux models plus the t copula at ρ = 0 with ν = 6, 8, 16 and 32) against exact (1-D, 2-D) and spherical-radial (3-D) references: largest |dev| 3.57 over all quantities and derivatives, and no model's CVaR quantile level disagrees with its reference. 1666 OPF solves in 3-D, 689 in 2-D, 151 in 1-D.
     - Spike risk now responds to the tail index across the board (3-D, ρ = 0): P(>100) is 0.001351 for the Gaussian and 0.001751 / 0.002199 / 0.003322 / 0.004139 / 0.005546 for t copulas with ν = 32 / 16 / 8 / 6 / 4. P(>25) moves little (0.0175 Gaussian, 0.0203 at ν = 4).
     - CVaR's quantile sits on a price level, so its derivatives vanish while α stays inside that level (3-D Gaussian ρ = 0.5 and 0.9: CVaR0.99 = 119.87 with every derivative 0; at ρ = 0 it is 88.92). The expected excess has no quantile and no such problem.
     - E barely responds to the error model; the tails respond strongly. 3-D, ρ = 0, a 10% wider error (first order): E +1.6% (Gaussian) / +1.3% (t4), P(>25) +52% / +32%, P(>100) +99% / +38%, CVaR0.99 +5.4% / +7.6%.
     - The Gaussian does see spikes: in 3-D its P(>100) is 0.0014 and its excess over 100 is 0.027 $/MWh, against 0.0055 and 0.12 under the t4 copula (0.0064 and 0.15 under the elliptical t4). The family is still a discrete choice to compare separately, and the difference is a factor of about 4 at ρ = 0.
     - Correlation and tails interact (3-D, ρ = 0 / 0.5 / 0.9): Gaussian P(>100) 0.00135 / 0.0102 / 0.0219, t4 copula 0.0055 / 0.0138 / 0.0225. Correlation raises spike risk under both and closes the gap between them (4.1× at ρ = 0, 1.03× at ρ = 0.9).
   - Estimation error as a common scale ([notes](notes/lmp_sensitivity.pdf), Section 5; `experiments/pjm5_estimation.py`, ~30 s). Each parameter's reference size is its maximum-likelihood standard error from n days of errors, √((I⁻¹)_jj / n), I the Fisher information; a quantity's estimation sd is √(gᵀ I⁻¹ g / n). 3-D, n = 90:
     - E: sd 0.41–1.4 $/MWh (1.7–5.5%; 0.41–0.47 at ρ = 0), from bias at B and the spread. A systematic bias of 0.67 sd at every bus (hodge2013) moves E by 2.8–7.4 $/MWh, about 5–10 times the estimation error.
     - Moderate tails (P(>25), P(>50), excess over 25 and 50): sd 30–41% of the value, mostly from the spread and bias at B.
     - Deep tail: P(>100) sd 37–77% and excess over 100 sd 43–77% of the value. CVaR0.99 sd 3.3 $/MWh (Gaussian ρ = 0), 12 (t4 ρ = 0) and 4.5–11 (t4 ρ = 0.5, 0.9), from the spread and ν; the bias marker moves it by 16 (Gaussian) and 26 (t4) $/MWh, so here estimation error is smaller than the bias. Where CVaR0.99 sits on the 119.87 level (Gaussian ρ = 0.5, 0.9) its sd is 0.
     - Which statistic is sensitive to which parameter, in $/MWh (3-D, ρ = 0, Gaussian / t4): E sd 0.41 / 0.45 (bias 0.38 / 0.25, spread 0.17 / 0.30); excess over 25 sd 0.38 / 0.50 on a value of 0.99 / 1.35; excess over 100 sd 0.018 / 0.078 on 0.027 / 0.12; CVaR0.99 sd 3.3 / 12, from spread (2.1 / 7.5), ρ (2.0 / 2.9) and for t4 ν (5.0).
     - Against tail weight 1/ν: the relative sd of P(>100) is 77 / 71 / 63 / 58 / 52% for ν = 32 / 16 / 8 / 6 / 4 (Gaussian 68%), and ν's own sd from 90 days is 52 at ν = 32, 13 at ν = 16 and 1.0 at ν = 4: near the Gaussian the data cannot place the tail index. That now costs less than before, since P(>100) differs by only a factor 4 between the Gaussian and ν = 4.
     - Check by fitting synthetic data (200 data sets per n; 3-D Gaussian and t4 at ρ = 0.5): the formula's standard errors hold within ~10% for the biases and ρ, and within 13% for the spread from 90 days on (1.29× at 30 days), but not for ν at small n: the spread of fitted ν is 14.6× the formula's at 30 days (fitted ν from 2.3 to 27.4, 5–95%), 1.56× at 90 and 1.21× at 365.
   - Next: recompute the tail quantities at fitted θ̂ (reweighting, no new solves) instead of extrapolating linearly; entropic (tilted) tail measures, noted with the Legendre-transform view of the tail measures in `notes/literature.md`.
   - Measured errors (`data_prep/nyiso_download_errors.py`, ~80 s including the one-time download; `experiments/params.py`, ~10 s; notes Section 6): NYISO day-ahead zonal load forecasts (issued ~07:30 the day before), raw ISO forecast errors (actual − forecast, MW), 11 zones, Mar 2005 – Feb 2026 (21 season-years, 7627 days; seasons are meteorological, winter = Dec–Feb, 21 years each). Zone sd 3.43–8.45% of load (model: 10%); bias/sd 0.11–2.00 by zone (reference: 0.67); actual exceeds forecast by 1.59–3.27% of load at every hour of the day (cause not established). Zones do not share one bias or sd. Spread is larger at midday than at night, by more than its year-to-year variation.
   - Year-to-year sd σ_yr of each parameter (same season, net of sampling noise; standard errors from the day-to-day autocorrelation of each day's value, checked on synthetic data; the monthly values are also fitted to a smooth seasonal curve and σ_yr is measured from the departures): bias/sd 0.344–0.381 (MHKVL alone 0.797), s 0.143–0.193, ρ 0.081–0.105, maximum-likelihood 1/ν 0.000–0.058 (kurtosis-based 1/ν_k 0.000–0.042), skew 0.524–0.968. Sampling se over σ_yr is 0.42 for the bias and 0.71–3.86 for the other parameters. The bias varies 3.9–5.2 times its 90-day estimation sd; spread, ρ and 1/ν about as much or less. The excess-kurtosis moment is too unstable to use (σ_yr 0.000–14.539). The earlier 7-day block bootstrap was dropped because its standard error keeps growing with block length. Skew and kurtosis from moments are rough; a Jones–Faddy skew-t likelihood fit in `lmpsens` is to replace them.
   - Tail weight (notes Section 6.5): 1/ν is estimated by maximum likelihood pooled over the 11 years of a season, not over zones (zones differ, Q 23.4–166.1 by season, 215.3 for the year, against 18.3). On synthetic ν = 8 data the pooled estimate is 0.117 (se about 0.013 per zone) against the true 0.125. On the data, 1/ν is 0.150–0.185 over a whole day and 0.103–0.185 by 4-hour block (ν about 5–10), below the model's 0.25; by zone and season it runs 0.062–0.298, and only LONGIL and NYC in autumn exceed 0.25. Whole-day values exceed every block because hours with different spread are mixed, so the per-hour model should use block values. Year-to-year σ_yr of 1/ν is 0.058, 0.011, 0.000 and 0.000 by season against a synthetic floor of 0.025, so only winter and autumn exceed it.
   - Still to add to the error models: a third family with a skew parameter (measured skew by zone −1.34 to +0.35 above; hodge2013 in `notes/literature.md`). Every family already has a bias at each bus. The model set is then Gaussian (baseline), Student-t (tails) and a skewed family (asymmetry).
3. **Two hours and a battery.** Add temporal correlation of errors. Targets: the spread distribution, the value of a battery strategy, and their sensitivity to the temporal correlation.
4. **Price-relevant scoring in the toy.** Does a jump-weighted score select a different error model than likelihood does, and does that change battery value?
5. **Scale up to RTS-GMLC.**
   - Data: the Egret parser and RTS-GMLC's DA/RT forecasts and actuals, which give real empirical errors.
   - Simulation: Prescient for the DA UC → RT ED loop.
   - ARPA-E PERFORM datasets for ISO-scale probabilistic inputs.

## Step 1 results (3-bus toy)

`uv run python experiments/toy_3bus.py` (~11 s) writes `results/toy_3bus/summary.md` and `data.npz`. Then `uv run python figures/toy_3bus.py` (~1 s) draws the four figures from `data.npz` as PDFs; add `--png` for PNG copies. Write-up: Appendix A of `notes/lmp_sensitivity.tex`.

Net load at bus 3 is 200 MW + ξ with forecast-error std 30 MW. Bus-3 LMP is 0 / 20 / 80 / 1000 (VOLL) $/MWh, with breakpoints at 50 / 180 / 280 MW.

This step is a test harness for the methods, not a research finding:
- **Methods.**
  - Pathwise gradients are exactly zero: on 2000 LP solves the sampled price derivative was never nonzero, while the true ∂E[λ]/∂μ = 0.99.
  - The likelihood ratio converges to the exact gradient. Per solve it matches FD + CRN for the error's standard deviation and needs about 7× fewer solves for the tail index ν.
  - Reweighting 20,000 solves reproduces 38 error models within about 1 se, but only from a heavier-tailed proposal. The reverse direction gives 11× the error and 67% coverage of ±2 se intervals, while ESS looks healthy.
- **Toy-specific findings, to test at scale.**
  - The $920 VOLL jump dominates the sensitivity even at below 1% probability.
  - At equal variance, a Student-t (ν = 4) error model raises E[λ] from 68.4 to 77.0 $/MWh.
  - That tail-shape effect (8.6) exceeds the parameter-estimation uncertainty from 30 / 90 / 365 errors (sd 6.8 / 3.6 / 1.6).
  - The KL interval at the Student-t model's distance is [53.7, 112.6], strongly asymmetric.
- **Small n** (`experiments/toy_3bus_smalln.py`, ~50 s, 1000 replications for n = 10–1000; per-replication estimates saved as parquet, so any n can be re-plotted with `figures/toy_3bus_smalln.py`, and the raw draws of the first 20 replications; all draws are reproducible from the seed).
  - Most failures come from missing the VOLL region: with probability (1 − q(R))ⁿ no sample lands there, and the estimate then shifts by Δ_R, which its se cannot see. Sampling the Student-t model directly (Δ_R = 9.1 $/MWh) covers 58% at n = 30 and reaches 90% only at n = 447.
  - Reweighting from the heavier t3 proposal covers 93% already at n = 10 and halves the RMSE of sampling the target itself.
  - The normalised error bar √n·se exposes the same failure without knowing the answer: sampling the Student-t model directly, its median is 25 $/MWh at n = 10–30 against a population value of 95, and it jumps near n = 70.
  - LR sensitivities still cover only 0.89 (std) and 0.84 (ν) at n = 1000.
  - The t3 proposal dominates every target (weights ≤ 2.53). Light-tail check, kept separate: from the lighter Gaussian proposal coverage stays near 0.7 at n = 1000, the median ESS/n is 0.94 and the median Pareto k̂ stays below 0.5 until n = 1000; only √n·se drifts (35 → 110 $/MWh) and never levels off.
- **Facet by facet from the forecast region** (`experiments/toy_3bus_facets.py`, step 1). For a location-scale error the flux across each facet is jump × facet mass × (orientation, or signed distance / σ). The two facets of the forecast region give every 1-D sensitivity to within 0.6%. For ν, three quarters comes from the near $60 facet, not the VOLL facet.
- **Not new.** A piecewise-constant price is a portfolio of digital options on net load, and likelihood-ratio sensitivities of digital options are standard in finance.

## Forecast-model results (NYISO, ERCOT)

`experiments/forecast_harmonic.py` and `experiments/forecast_gas.py` write `results/{nyiso,ercot}_forecast_{harmonic,gas}/` (deterministic, 0 OPF solves); `uv run python figures/forecast_harmonic.py` draws `results/forecast_harmonic/forecast_harmonic.pdf` (`--png` for a copy).
Raw ISO day-ahead load-forecast errors (actual − forecast, MW). Score = mean log predictive density (per MW) per zone-hour, zones pooled, paired by test year against the hour-block model. Every reported difference is in nats per zone-hour, averaged over zone-hours within a year and then over years; ±1 se over years. NYISO: 16 test years (2010–2025); ERCOT: 4 (2022–2025).

- **Harmonic.** Replacing the hour blocks by a daily-cycle (Fourier) profile for the bias and log scale, fitted on a recent window or exponentially weighted history, improves the score in every test year.
  - harm_blend also mixes in the season profile (blend weight w 0.25 on it, the rest on the recent-history fit).
  - NYISO, harm_blend minus block: +0.1155 ± 0.0124 (16/16 years). ERCOT: +0.1947 ± 0.0281 (4/4).
  - Most of this is the recent-history fit, not the cycle shape: block_recent (same recent weights, hour blocks) gives +0.1001 ± 0.0134 in NYISO, and harm_blend adds +0.0155 ± 0.0017 over it (15/16 years). The season-only profile gives just +0.0174 ± 0.0038.
- **GAS on harmonic (reference forecast).** A score-driven update of the bias and scale on top of harm_blend (gas_both_harm_blend) is the best variant in both datasets and is the adopted reference forecast.
  - NYISO vs block: +0.1243 ± 0.0134 (16/16); gas_both_kalman (GAS without the harmonic): +0.1039 ± 0.0145 (16/16).
  - ERCOT vs block: +0.2036 ± 0.0295 (4/4); gas_both_kalman: +0.184 ± 0.0296 (4/4).
- **Bus-level correlation.** The pooled fit adopts ns_exp_size (nonstationary exponential, per-zone length scales plus one size parameter κ) over exp_size, which has one length scale.
  - NYISO: 12 parameters, χ²/dof 4.76 (exp_size 17.61); leave-one-year-out loss 1.29 (exp_size 1.90). ERCOT (Texas 2k): 9 parameters, χ²/dof 6.69 (14.14); LOYO 2.36 (3.34).
  - A very large or 1 km-floor length scale acts as a decoupling factor for that zone, not a physical length. Median off-diagonal bus ρ: 0.00401 (NY), 0.00379 (TX).

## Grid results (New York, Texas 2k)

Details and tables are in notes Section "Grids and error model" and its subsections; numbers come from `results/ny_nested/nested_all_T_corr3`, `results/texas2k_nested/nested_all_T2`, `results/*_is_prod`, `results/*_is_zone`, `results/family_paired` and `results/texas2k_bootstrap`.
- **Sensitivity intervals.** Linear interval B by group (bias, spread, tail, skew, rho, nug) against a nested simulation of 100 draws of 1000 samples. NY nested draws are correlated (same-zone log spread and bias with 1/nu).
- **Importance sampling** is a methods tool (prior work: hesterberg1995, owen2019). The zone-direction mixture reaches variance ratios 237.0 ± 26.4 (NY) and 13.4 ± 0.1 (TX) in the notes tables.
- **Data sampling** is the empirical family. It buys no accuracy and is worse in the tail (3308 hours, 63 shed).
- **Open (waiting on the mix_bus runs):** nested tail mean T at four buses per grid, n*, and the battery K example. The TX skew-t sd-ratio failure is sampling noise.

## Repository layout

- `lmpsens/dcopf.py`: small B-theta DC-OPF returning LMPs, on a persistent Gurobi model (~0.03 ms per re-solve); `three_bus()` and `pjm5bus()` test systems.
- `lmpsens/distributions.py`: Gaussian and Student-t error models with scores and CDF parameter gradients; multivariate Gaussian, elliptical Student-t and Gaussian-copula Student-t, with scores by central differences of the exact log-density (`numerical_score`).
- `lmpsens/regions.py`: price regions in error space found outward from the forecast (`explore`; each region from the OPF basis via `Network.region`), facet masses and boundary fluxes, polar quadrature over polygons, and spherical-radial integrals over the regions.
- `lmpsens/exact1d.py`: breakpoint tabulation of a piecewise-constant price map; exact E[λ] and boundary-flux gradients.
- `lmpsens/estimators.py`: likelihood-ratio gradients (unbiased leave-one-out baseline), importance reweighting with ESS and Pareto k̂, KL worst case.
- `experiments/toy_3bus.py`: step 1 experiment (data generation only).
- `experiments/toy_3bus_smalln.py`: step 1b, estimator failure at small n; writes `estimates.parquet` (every replication), `samples.parquet` (draws of the first 20) and `exact_values.parquet` to `results/toy_3bus_smalln/` (~11 MB).
- `experiments/toy_3bus_facets.py`: sensitivity facet by facet from the forecast region (summary only).
- `experiments/pjm5_models.py`: step 2 model problems on the PJM 5-bus system (~1 min): region probabilities, facet normals, operating-point scan and 2-D maps; writes `regions.parquet`, `maps.parquet`, `normals.parquet`, `scan.parquet` and `candidate_maps.parquet` to `results/pjm5_models/`.
- `experiments/pjm5_flux.py`: boundary-flux sensitivities in 2-D and 3-D, checked against exact (2-D), spherical-radial (3-D) and likelihood-ratio values (~10 min); writes `regions.parquet`, `facets.parquet`, `sensitivities.parquet`, `contributions.parquet` and `masses.parquet` to `results/pjm5_flux/`.
- `experiments/pjm5_risk.py`: price risk at bus B in 1-D to 3-D (E, P(LMP > c), CVaR) and its sensitivity to every error-model parameter, from level probabilities P(LMP_B = v) by the latent Burr estimator, checked against exact (1-D, 2-D) and spherical-radial (3-D) references (~5 s per 16 blocks); saved blocks accumulate in `results/pjm5_risk/runs/`, and `--blocks N` computes only the missing ones.
- `experiments/pjm5_estimation.py`: puts pjm5_risk's sensitivities on a common scale, each parameter's maximum-likelihood standard error from n days of errors (Fisher information), with a misspecification marker (bias 0.67 sd), the sd of every quantity from each parameter group (`groups.parquet`), and a check by fitting synthetic data (~20 s); run pjm5_risk first.
- `figures/plots.py`: reusable plot types (price map, 2-D region map with pastel price-level colors, grouped signed bars, stacked level-probability bars, 2-D density contours, error densities, estimator convergence, curves and step curves, quantile boxes, reweighting sweep, KL robustness interval).
- `figures/style.py`: shared palette and axis style; `paper_fonts()` for figures drawn at the notes' 6.5 in text width, included without scaling.
- `figures/toy_3bus.py`: step 1 figures, built from `results/toy_3bus/data.npz` with the functions in `figures/plots.py`.
- `figures/toy_3bus_smalln.py`: step 1b figures from `estimates.parquet`; `--n-max` limits the plotted range.
- `figures/pjm5_models.py`: step 2 region maps at the candidate operating points, an illustration of the Gaussian copula, and the level probabilities of LMP_B under each 3-D model.
- `figures/pjm5_flux.py`: each boundary's contribution to the 2-D sensitivities, by layer, accuracy against OPF solves, and the sensitivities of E[LMP_B] against the error correlation.
- `figures/pjm5_risk.py`: exceedance curves P(LMP_B > c) over the tail index and the correlation, the estimation error of the tail quantities by parameter against the threshold (results/pjm5_risk/), the synthetic-fit check, a matrix of which statistic is sensitive to which parameter in $/MWh, and the tail quantities against 1/ν with their estimation bars (results/pjm5_estimation/). Run after `experiments/pjm5_risk.py` and `experiments/pjm5_estimation.py`.
- `notes/lmp_sensitivity.tex`: working notes. Section 1 sets out the methods, Section 2 the 5-bus system, Section 3 the boundary-flux sensitivities, Section 4 the sampling estimator, price risk and estimation error; Appendix A is the step 1 write-up of the 3-bus toy. Build with `latexmk -pdf lmp_sensitivity.tex` in `notes/`.
- `tests/`: `uv run pytest`. Includes a check that the LP's LMPs match Egret's `solve_dcopf`.

## Environment notes

- Managed with uv (Python 3.14): `uv sync` (which also installs this project in editable mode), then `uv run ...`. Gurobi 13 academic license at `~/gurobi.lic`.
- Egret comes from PyPI (`gridx-egret` 0.6.2). `Egret/` is a separate local clone of grid-parity-exchange/Egret, not installed. Use `uv add --editable ./Egret` if we need to modify it.
- All LPs use Gurobi. `lmpsens.dcopf` builds the model once and only updates load and bounds between solves (~0.03 ms per solve on the 3-bus toy, vs ~2.8 ms through Egret + Pyomo).

## References

Full entries are in `references.bib`, exported from Zotero. Citations in the text are author-year.


