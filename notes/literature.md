# Literature notes

What we took from papers we have read in full, for quick recall. One section per paper, keyed by its `references.bib` key. For each: what it does, what we use from it, and what it does not do. Step-1 numbers refer to `results/toy_3bus/summary.md`.

## li2007a — Li, Continuous Locational Marginal Pricing (CLMP), IEEE TPWRS 2007

**What it is.** A deterministic *pricing rule*. There is no probability or load distribution anywhere in the paper.
- Load grows along one fixed pattern (proportional to base-case load).
- At current load D0, find the previous critical load level D⁻ (where the current binding set began) and the next one D⁺ (where a new limit binds).
- The current LMP⁻ holds on [D⁻, D⁺); LMP⁺ applies just above D⁺.
- CLMP is linear interpolation: `CLMP(D0) = LMP⁻ + (LMP⁺ − LMP⁻)(D0 − D⁻)/(D⁺ − D⁻)`.
- "Future Limit Risk" price: `FLR = CLMP − LMP`, proposed as a fourth LMP component.

**Test system.** The PJM 5-bus system from PJM's training materials (LMP 101), modified "for better illustration":
- Alta's limit cut from 110 to 40 MW; Park City's raised from 100 to 170 MW.
- Sundance's offer raised from \$30 to \$35/MWh, to separate it from Solitude.
- Line A–B given a 400 MW limit.

The aim was "reasonably more binding limits within the investigated range of load levels". The base case has 300 MW at each of B, C, D, and load is varied along that pattern. We use this network unchanged in `lmpsens.dcopf.pjm5bus()`, with our own forecast of 360/220/220 MW at B/C/D.

**Useful to us: the distance to the next jump and its size (Sec. IV, eqs. 9–25).**
1. Solve the OPF at D0. Read off the marginal units M (strictly between their limits) and the binding lines J; |M| = |J| + 1.
2. Load moves along a direction β (participation factors), so ΔD_i = β_i ΔD. While the region holds:
   - energy balance gives Σ_{k∈M} Δg_k = ΔD;
   - each binding line stays at its limit: Σ_k GSF_jk Δg_k = Σ_i GSF_ji β_i ΔD.

   Solving this (|J|+1)-square system gives the rates s_k = Δg_k/ΔD, constant within the region (eqs. 14–15).
3. Ratio test.
   - Each non-binding line: its flow changes at rate Σ_k GSF_jk s_k − Σ_i GSF_ji β_i. Distance = remaining capacity / rate (eq. 20).
   - Each marginal unit: distance = headroom / s_k (eq. 21).
   - The minimum of these is ΔD⁺. Downward, only marginal units hitting their limits need checking (eq. 22). A line stops binding exactly when a marginal unit drops out.
4. Jump size: re-solve the OPF at D⁺ + ε. Li uses this one extra solve; the same information is available from a dual-simplex pivot.

With linear costs only these primal events occur. The duals (LMPs) depend on the basis, not on load, so no multiplier reaches zero inside a region.

**Toy check** (200 MW forecast).
- Marginal units are generators 1 and 2, with line 1–3 binding. The rates are s₂ = +2 and s₁ = −1 per MW at bus 3.
- Upward: g₂ = 2(D − 180) hits 200 MW at D = 280.
- Downward: g₂ hits 0 at D = 180, where line 1–3 also stops binding.
- Re-solving past each level gives \$1000 above and \$20 below.
- Then E[λ] ≈ 80 + 920·P(ξ > 80) − 60·P(ξ < −20) = 68.37 (exact: 68.374). The next region out (λ = 0 below 50 MW) has probability Φ(−5) ≈ 3e−7.
- **Same motivation as ours.** Short-term traders "gamble whether the congestion will occur … in the next 5 min". A forecast step at 95 MW vs. an actual one at 100 MW gives a large price error.
- **Step changes are not a DC-OPF artifact.** Section VI-D argues they come from marginal pricing itself and also occur under AC-OPF.

**Not a smoothed price forecast.** The slope is the jump divided by the width of the current region, so it ignores how uncertain the load is.
- In the step-1 toy at a 200 MW forecast: D⁻ = 180, LMP⁻ = 80, D⁺ = 280, LMP⁺ = 1000.
- That gives CLMP = 80 + 920·20/100 = **264 \$/MWh**, slope 9.2 \$/MWh per MW, whatever the error std is.
- The expected price under the error model is 68.4 (Gaussian, std 30 MW) or 77.0 (t4), with dE/dμ = 0.99.
- The probabilistic analogue is E_θ[λ(D0 + ξ)]. It is also continuous in D0, but the ramp around each boundary has width set by the forecast-error spread, not by the region width.

**Does not do.** Uncertainty, multiple load directions, the probability of reaching D⁺.

## khanpour2026 — Khanpour, Talkington, Molzahn, Congestion structure and exceedance bounds for LMEs, arXiv:2609.16513

**Setting.**
- Locational marginal emissions, not prices.
- Strictly convex quadratic costs, so prices and LMEs vary continuously inside a region. Our linear costs make prices piecewise constant.
- One hour. Nodal load errors only: independent Gaussian with std 0.2–1 % of load, plus equicorrelation ρ.
- PGLib systems from 14 to 1354 buses.

**Results we use.**
1. **Congestion basis.** With the active set fixed, the sensitivity vector lies in span[1, H_Jᵀ] (uniform vector + PTDF rows of the binding lines). Its rank r ≤ q + 1 for q binding lines, and r = 2–15 on all systems. The same structure as the LMP energy + congestion decomposition.
2. **Critical region as a polytope** in error space: R = {ξ : F_jᵀξ ≤ τ_j}.
   - Facets are either inactive constraints becoming binding or active multipliers reaching zero. The construction is in Appendix B.
   - **Margin** of a facet: κ_j = τ_j / √(F_jᵀΣF_j), its distance from the forecast in standard deviations of the projected error F_jᵀξ.
3. **Concentration.** Systems have 46–4239 facets, yet the nearest facet carries > 0.93 of the Gaussian exit probability on 8 of 10 systems (Table 6). This is evidence for "a few boundaries dominate", but only for leaving the nominal region.
4. **Correlation rule** (Appendix D). With Σ_ρ = ρσσᵀ + (1−ρ)diag(σ²):
   - κ_j(ρ) = κ_j(0)/√(1 − ρ + ρa_j), where a_j = (σᵀF_j)² / Σ_i(σ_i F_ji)² ∈ [0, n].
   - a_j > 1 (common-mode facet): correlation shrinks the margin. a_j < 1 (differential facet): correlation grows it. See the glossary below.
   - Nine of ten systems lose margin.
5. **κ_min ranges from 0.21 to 26.7, unrelated to network size.** Local geometry must be checked at the operating point.
6. **The error model is the weak point.** The subgaussian bound overshoots the empirical exit frequency by up to 5×, while the exact Gaussian facet probabilities match it. Their words: "the distributional assumption, not the facet union, causes the loosest exit bounds."
7. **Degeneracy.** Four systems, including the 73-bus RTS, were excluded. Their active sets were degenerate at the operating point. Expect the same on RTS-GMLC; linear costs make it more likely.

**Does not do.**
- Heavy tails: Student-t is not subgaussian, so it lies outside the bound.
- Treats leaving the region as a failure to be bounded. With linear costs, crossing a facet *is* the price risk.
- Several hours, wind errors, realistic correlation structure.
- Estimating the error model from short histories. Their "estimation error" is recovery of the LME vector from noisy simulator runs.

**Code.** Julia, at github.com/cameronkhanpour/LMEs-and-Carbon-Concentration.

## narayan2011 — Narayan, Xiu, Distributional sensitivity for uncertainty quantification, Commun. Comput. Phys. 2011

**What it is.** It defines *distributional sensitivity* (DS): how a quantity of interest changes when the probability distribution of the inputs changes. It contrasts this with classical sensitivity, which is about changes in the input values. Its motivation is ours: epistemic uncertainty, meaning too little data to pin down the input distribution.

**Notation.** In the paper, ξ is the quantity of interest and Z the random input. In our notation these are E[λ] and the error ξ.

**Definitions** (inputs Z ∈ R^D with nominal measure ν, density ρ = dν/dλ; quantity of interest ξ_ν = E_ν f(u(Z)), eq. 2.2):
- **Distance (Def. 2.1).** Any distance d(ν, η) between measures, possibly non-symmetric:
  - L1 between densities;
  - Hellinger;
  - KL as E_η log(dη/dν), i.e. KL(η‖ν), the same direction as our KL band.

  Their numerical results use L1 only, and they report the choice matters little.
- **Continuous DS (Def. 2.2).** The modulus of the Gâteaux derivative along a direction Δν:

      DS~_ξ[ν; Δν] = | lim_{ε→0} (ξ_{ν+εΔν} − ξ_ν)/ε |

  It is generally *not* Fréchet differentiable: the result depends on the direction of the perturbation (the saddle shapes in Figs. 1, 6, 8).
- **Discrete DS (Def. 2.3).** The one used in the rest of the paper:

      DS_ξ[ν, η] = |ξ_ν − ξ_η| / d(ν, η)

  This is a finite difference over distributions. ν and η need not share a parametric family.
- **Bound (eq. 2.6).** With the L1 distance, DS ≤ E_ρ|f(u)|, where ρ = |dη − dν| / ‖dη − dν‖₁ is the normalised density of the difference.
- **Parametric DS.** If the density is g_α, then DS = |∫ f(u) ∂_α g_α dλ|, which equals the continuous DS. Writing ∂_α g = g ∂_α log g makes this the score-function (likelihood-ratio) estimator; the authors say it is preferred when a parameterisation exists. Our dE/dθ (step-1 Fig. 2) is this quantity without the modulus.

**Computation.** One forward stochastic solve under ν, then post-processing only:
- **gPC route.** Fit a polynomial surrogate u_N (Galerkin or collocation), then integrate it under η.
- **Sampling route (eq. 4.2).** Samples z_j ~ ν give E_η f ≈ Σ_j f(u_j) ω_j · (dη/dν)(z_j). This is our "solve once, reweight many" (step-1 Fig. 3). It requires η ≪ ν, and they warn it is inaccurate if dη/dν is not smooth.

**Accuracy (Props. 3.1–3.3).**
- If the surrogate is within ε of u in L1(ν) (or L2, L∞), the computed DS of the mean is within 2ε/d(η, ν). There is a similar result for the variance.
- Two consequences:
  1. The error is divided by d. For small perturbations, a discrete DS amplifies surrogate or Monte Carlo error.
  2. The results assume the η-norm is dominated by the ν-norm, ‖·‖_{L1(η)} ≤ K‖·‖_{L1(ν)}, i.e. dη/dν is bounded. This is the formal version of our rule "reweight from heavier to lighter tails".
- They also note mean-squared error ~ N^(−2/3) for Monte Carlo finite-difference sensitivities (Zazanis and Suri 1993, their ref. [19]).

**Useful to us.**
- **Vocabulary.** DS is our object. Classical sensitivity is the pathwise gradient, which is zero almost everywhere for LMPs. The paper notes that large classical sensitivity does not imply large DS, nor the reverse; our prices are an extreme case.
- **Rankings depend on the quantity of interest (Example 2.1).** Which input matters most changed between the mean and the variance. For us, the error-model feature that matters may differ between E[λ], spike probability and spread.
- **Discrete DS of step 1 with KL:** |77.012 − 68.374| / 0.0838 ≈ 103 \$/MWh per nat. Note that the KL band (Fig. 4) is the worst case of |ξ_η − ξ_ν| over d ≤ η, i.e. a worst-case discrete DS.

**Does not do.**
- Discontinuous outputs. All examples are smooth, where gPC converges spectrally. For piecewise-constant prices, polynomial surrogates converge slowly (Gibbs oscillation), so the sampling route or the local-facet route is the one for us.
- Worst-case or robust bounds, or any guidance on which perturbation directions Δν are meaningful.
- Estimating the error model from data.

## hodge2013 — Hodge, Lew, Milligan, Short-term load forecast error distributions and implications for renewable integration studies, IEEE GreenTech 2013, doi:10.1109/GreenTech.2013.73

Read the NREL preprint (NREL/CP-5500-57340). In Zotero since 2026-11-13, with the published text in `references/text/hodge2013.txt`.

**Data.** Day-ahead hourly load forecast errors over 2010 for whole ISOs, and two-day-ahead for CAISO. Errors are in MW; the ratios to mean load below are ours.

| Forecast | σ (MW) | Mean load (MW) | σ / mean | Bias (MW) | Skewness | Excess kurtosis |
|---|---|---|---|---|---|---|
| CAISO day-ahead | 851 | 26,186 | 3.3% | −85 | 0.44 | 0.92 |
| CAISO two-day-ahead | 880 | 26,186 | 3.4% | −182 | 0.03 | 1.46 |
| NYISO day-ahead | 665 | 18,664 | 3.6% | −447 | 0.38 | 3.80 |

**Shape.** Errors are not normal (Shapiro–Wilk rejects strongly): the peak is higher, the shoulders narrower and the tails heavier than a normal with the same σ. A hyperbolic distribution fits well. CAISO day-ahead errors reach +4.16 and −3.84 GW, that is 4.9σ and 4.5σ. The bias is negative, meaning load is under-forecast on average, especially during the morning ramp.

**What we use.**
- Size: system-level σ is about 3.5% of load for whole ISOs.
- Tails: a t with the same excess kurtosis 6/(ν − 4) has ν ≈ 10.5 (CAISO) and ν ≈ 5.6 (NYISO). Our ν = 4 is heavier than either, which is conservative.

**Does not do.** Bus-level errors, correlation between locations, or hour-ahead errors.

## sevlian2014 — Sevlian, Patel, Rajagopal, Distribution system load and forecast model, arXiv:1407.3322 (2014)

A short note on day-ahead forecasts of PG&E customers at different aggregation levels. Not peer reviewed. Its scaling law comes from Sevlian & Rajagopal, arXiv:1404.0058.

- **Scaling law.** The relative forecast error (RMSE / mean, "CV") is CV(W) = √(3562/W + 41.9) %, with W the mean load. It falls with aggregation to a floor of **6.5%**, and the authors say it flattens beyond about 1 MWh.
- **Shape.** Residuals pass a normality test beyond about 500 customers.
- **Correlation.** Residuals are nearly uncorrelated *in time*. Correlation between locations is not studied.

**What we use.** A bus serving 300 MW sits at the floor, so a simple day-ahead forecaster has about 6.5% error per bus. Bus errors are larger than the ISO-wide 3.5% of hodge2013 because they are less aggregated. A 10% bus-level σ is therefore at the high end. Neither paper measures how bus errors are correlated.

## triebe2025 — Triebe et al., Extending load forecasting from zonal aggregates to individual nodes for TSOs, arXiv:2510.14983 (2025)

Point forecasting of MISO hourly net load at zone and bus level with one global additive model (hits-GAM). 37 zones; buses for one anonymous zone (about 100 buses, 0.16 to 37 MWh/h each), Jan 2018 to Sep 2021, test on the first 9 months of 2021. No coordinates or network data. Full summary: `papers/Triebe2025_summary.md`.

- **Top-down fails.** Splitting the zone forecast by historical bus proportions gives bus RMSE 7.88 and MASE 2.06 (worse than seasonal naive); direct bus forecasts give RMSE 0.58, MASE 0.86 (Table 3, p. 15).
- **Bottom-up works.** Summing bus forecasts matches or beats the direct zone forecast (zone RMSE 17.72 vs 18.68, Table 2, p. 14).
- **Error co-movement.** On hours with the largest zone errors most bus residuals have the same sign. A few buses are strongly aligned with the zone error, others are large contributors but less aligned, and bus errors can cancel (Figs 7-8, pp. 15-16). Qualitative only.

**What we use.** Supporting evidence that proportional splitting of a zone error is a poor bus error model, and that bus errors share sign within a zone but keep a bus-specific part. This is consistent with our distance correlation plus nugget share.

**Does not do.** No correlation matrix, distance dependence, or nugget share; residuals are of their own forecaster, not ISO forecast errors; one zone only; no joint bus distribution. The authors list error-cancellation uncertainty and spatial patterns as future work (p. 21). Nothing to check our fitted (ell, nug) against.

## Idea (ours, untested): local-facet expectation

Li's method gives the jump on the far side of a facet; Khanpour's gives the probability of crossing it. Li's ratio test is Khanpour's Appendix B construction along a single ray: G = ∂g/∂d holds Li's rates for every bus direction, and each candidate constraint gives a facet (F_j, τ_j). Combined:

    E[λ_i] ≈ λ_i,0 + Σ_j Δλ_ij · P_θ(F_jᵀξ > τ_j)

- **Cost:** one solve at the forecast, plus one solve (or pivot) per relevant facet.
- **What it needs from the error model:** only the 1-D distribution of each projection F_jᵀξ. That is closed form for elliptical models (Gaussian, multivariate t), and estimable from data otherwise.
- **Sensitivity:** analytic, Σ_j Δλ_ij · ∂_θ P_θ(F_jᵀξ > τ_j), with no dimension-dependent likelihood-ratio variance.

**What it leaves out:**
- probability of crossing two facets (double counting near corners);
- regions further out, e.g. congestion then scarcity, which need stepping into the neighbour and repeating;
- degenerate operating points;
- coupling across hours.

**To test (step-2 toy).** Compare the likelihood ratio and this local method at equal OPF-solve budgets. Check both against the exact answer, which in a 2-D error space comes from numerically integrating the error density over each constant-price polygon. Patching the local method's omissions with Monte Carlo is a possible later hybrid.

## Idea (ours): region-indicator expansion as the "chaos basis" for prices

Polynomial chaos expands the output in a fixed basis once. Every new input distribution then costs only integrals of the basis functions. For piecewise-constant LMPs the exact expansion is known in form:

    λ_i(ξ) = Σ_r λ_{i,r} 1[ξ ∈ R_r]   ⇒   E_η[λ_i] = Σ_r λ_{i,r} η(R_r),   ∂_θ E[λ_i] = Σ_r λ_{i,r} ∂_θ P_θ(R_r)

- The R_r are critical regions (polyhedra) and λ_{i,r} is the price in each, one OPF solve per region.
- The basis is discovered by the solver, not fixed in advance. The local-facet formula is its truncation to the forecast region and its neighbours.
- The truncation error is at most (max jump) × P(error lands beyond the first neighbours). That is a candidate proposition.

**Fixed multiresolution bases.** Haar or multiwavelet chaos, multi-element gPC and sparse grids represent jumps only along axis-aligned dyadic cells.
- Our boundaries are oblique hyperplanes (F_jᵀξ = τ_j). Resolving a boundary to level j takes ~2^{j(D−1)} cells, so the cost grows exponentially with the error dimension D.
- Methods that adapt to the discontinuity are closer in spirit: simplex stochastic collocation, edge detection on sparse grids.

## Glossary: common-mode vs. differential facets

The normal F_j says how much an error at each bus pushes the system toward facet j.
- **Common-mode facet** (a_j large, up to n). Every bus pushes the same way.
  - Example: total load reaching the last generator's limit, or scarcity. An extra MW anywhere counts the same.
  - Positively correlated errors add up: n buses with std σ give projected std σ√n if independent, σn if fully correlated.
  - So the facet is fewer standard deviations away: it **loses margin** (κ falls) and is crossed more often.
- **Differential facet** (a_j small, down to 0). Buses push in opposite directions.
  - Example: a line between two areas. Load in area A raises its flow, load in area B lowers it.
  - Correlated errors cancel. For F = (1, −1), the projected std is σ√2 if independent and 0 if fully correlated.
  - The margin grows and the facet is crossed less often.
- **Wind** is a negative load. A wind error positively correlated with a load error at the same location therefore *cancels* in net load.

## Idea (ours, side question 2026-11-03): tail measures as a Legendre pair

Prompted by CVaR's derivatives getting stuck when its quantile sits on a price level (experiments/pjm5_risk.py). Not used yet; noted to discuss.

**The pair.** The excess function φ(c) = E[(λ − c)⁺] is convex in the price threshold c, with slope φ'(c) = −P(λ > c) and φ'' = Σ_v p_v δ(c − v). Rockafellar–Uryasev's CVaR_α = min_c [c + φ(c)/(1 − α)] then reads, with β = 1 − α the tail probability,

    g(β) := β CVaR_{1−β} = min_c [β c + φ(c)] = −φ*(−β),

a Legendre–Fenchel transform (φ* the convex conjugate). g(β) is the integral of the top β of the quantile function, and g'(β) is the quantile. So **price threshold c and tail probability β are conjugate variables**, like volume and pressure.

**Discrete prices as first-order transitions.**

| φ(c) (threshold side) | g(β) (probability side) | thermodynamic analogue |
|---|---|---|
| kink at each price level v (slope jumps by p_v) | straight segment over β ∈ [P(λ > v), P(λ ≥ v)], slope v | first-order transition: coexistence over a range of the conjugate variable; p_v as the "latent heat" |
| straight between levels (no probability there) | kink at β = P(λ > v): the quantile jumps | |
| — | inside a segment, β CVaR = (mass above v)(mean above v) + (β − P(λ > v)) v | lever rule |

The "stuck" quantile is the coexistence region. Its width p_v is how far θ must move before the quantile jumps, which is the meaningful quantile sensitivity.

**Sensitivities follow the envelope theorem**, as for thermodynamic potentials (∂F/∂θ at fixed T = ∂E/∂θ at fixed S): d g(β)/dθ at fixed β = ∂φ(c)/∂θ at c = q. This is the CVaR derivative formula used in pjm5_risk.

**Second link: KL bands and free energy.** Λ(t) = log E[e^{tλ}] plays the log partition function (t an inverse temperature). The KL worst case of README / Lam 2016, sup over KL(Q‖P) ≤ η of E_Q[λ], is a variational (Gibbs / Donsker–Varadhan) dual of Λ, and exponential tilting is the Boltzmann reweighting. As t → ∞ the tilted law collapses onto the top price level, a ground state. lmpsens.estimators.kl_worst_case's kl_max = −log P(top level) is that zero-temperature limit. A finite t would give a smooth tail measure in θ, an "entropic" risk measure; look up the risk-measure literature on this before citing anything.

**Link to LP duality (user's question).** The OPF cost C(d) is convex piecewise linear in load, and the LMP is its slope: load and price are conjugate, the same transform. In the tail pair, price threshold and probability are conjugate, so tail probability plays the role of a quantity. Read economically: a unit with marginal cost c sells when λ > c; φ(c) is its expected surplus per MW, and −φ'(c) = P(λ > c) its expected output (Hotelling's lemma: the profit function's slope is the supply). A battery discharging above c has exactly this profit function.

**Possible uses.**
- Report quantile sensitivity as the coexistence width (distance to the next jump).
- Use a finite-temperature (tilted) tail measure if a smooth surrogate for the maximum price is wanted.

## Two papers on input uncertainty (read 2026-11-13)

Input uncertainty (IU) is the extra variance in a simulation output caused by fitting the input model's parameters from finite data. For us it is the band B from the error-model parameters θ, set against the Monte Carlo standard error σ_Q/√n. Summaries are in `references/summaries/feng2019.md` and `song2014.md`, with the full text in `references/text/` (`feng2019.txt`, `somg2014.txt`; local, gitignored). Equation numbers are the papers' own.

### What this means for our questions

| Question | Answer from the papers | Source |
|---|---|---|
| A. Split into input and simulation parts | Var[Ȳ(θ̂)] = Var[μ(θ̂)] + (1/R) E[Var(ε \| θ̂)]. The first term is IU and does not shrink with R. Estimated by the spread of μ over bootstrapped θ (nested, needs noise separated out), by a metamodel, or by the delta method | song2014 Eq 1–2; feng2019 Eq 1 |
| B. When more simulation stops helping | γ = σ_I/(σ/√n): large γ means data, not simulation, is the limit. Our inference: γ = √(n/n*), the same as our break-even. Feng & Song only need R = ω(m) | song2014 Sec 3.3, Eq 13; feng2019 Prop 3 |
| C. Nonlinearity in θ | Local metamodel linear in each input's mean and variance (not global, independent univariate inputs only); direct bootstrap; reweighting at each bootstrapped θ with no linearisation | song2014 Eq 7–11; feng2019 Eq 2–3 |
| D. Reweighting and degeneracy | Weights f_θ/f_θs on shared paths. The mixture denominator (MLR) has variance no larger than the individual ratio (ILR). Finite variance needs 2θ* − θs in the natural parameter space (exponential families). No ESS reported; two parameters tested | feng2019 Eq 3, Lemma 3, Prop 1 |
| E. Budget split B vs R | Song et al.: B > 2L + 2 + √((2L+2)/δ), R = N/B (B = 80, R = 125 for N = 10,000, L = 9). Feng & Song: B costs only weight evaluations, R is the simulation budget; no allocation rule | song2014 Eq 12; feng2019 Sec 5 |
| F. Our case | Our weights are one k-dimensional density ratio on ξ, not a product over a long path (our inference). Neither paper treats discontinuous outputs, correlated or high-dimensional inputs, or rare events; reweighting needs only finite variance, not smoothness | feng2019 Assump 2; song2014 Sec 5 |

### feng2019 — Feng, Song, efficient input uncertainty quantification via green simulation using sample path likelihood ratios, WSC 2019, pp. 3693–3704
- **Method (Alg 2):** draw R paths once at parameters θs, then reweight for each of B bootstrapped θ*_b. Percentile CI from the B estimates is asymptotically valid if R = ω(m), m the data size (Thm 3), though the B estimates share paths.
- **Estimators:** ILR (Eq 2) and MLR (Eq 3) are both unbiased given θ*_b, with variance O(1/R) (Prop 2). Requires the same support for all θ (Assump 1).
- **Experiment:** M/M/1/10 queue, budget 1000, m = 50, 90% target.

| Method | B | Coverage | CI width |
|---|---|---|---|
| Oracle | 1000 | 89.97% | 6.04 |
| Nested plain MC, R = 1 | 1000 | 97.53% | 8.38 |
| MLR, R = 1000 | 1000 | 89.85% | 6.05 |
| MLR, R = 100 | 1000 | 90.26% | 6.72 |
| ILR, R = 100 | 1000 | 83.89% | 10.71 |

- **What it doesn't do:** no ESS or weight diagnostics, no rule for choosing θs beyond Prop 1, no scores or derivatives, no high-dimensional θ, proofs omitted. Weight evaluation can cost more than the simulation (36 s against 1.6 s at R = B = 1000).

### song2014 — Song, Nelson, Pegden, advanced tutorial: input uncertainty quantification, WSC 2014, pp. 162–176
- **Definition:** σ_I² = Var[η(F̂)] (Eq 1), with the delta-method form ∇ηᵀ Var[θ̂] ∇η (Eq 2). E[η(F̂)] differs from η(F_c) when η is nonlinear (p. 165).
- **Metamodel diagnostic (Sec 4.1):** bootstrap B input sets, R runs each, regress on each input's mean and variance (Eq 7–11). It gives each input's contribution V_l, sample-size sensitivities dV_l/dm_l = −V_l/m_l, and γ.
- **Adjusted CI (Eq 13):** Ȳ ± q σ̂/√n · √(1 + γ̂²). In their example γ̂ = 17.48 widened a ±0.04 s interval to ±0.63 s.
- **What it doesn't do:** no reuse of samples, no correlated or high-dimensional inputs (stated as open), nothing beyond local metamodels, no rare events. Derivations of Eq 10 and 12 are in an unpublished working paper.

### zouaoui2003 — Zouaoui, Wilson, accounting for parameter uncertainty in simulation input modeling, IIE Trans. 2003, doi:10.1080/07408170304413 (journal version read, as the 31-page author manuscript dated June 2001; see references/summaries/zouaoui2003_summary.md. 2003 page and eq. numbers: Fig. 1 algorithm p. 12; V_par = S_B² − V_sto eq. 10, pp. 7-10; Theorem 2 and σ̂² eqs. 16-18, pp. 13-14; examples pp. 21-27. The bullets below keep the WSC 2001 numbering, doi:10.1109/wsc.2001.977300)
- **Method:** outer posterior draws of θ, inner replications at each draw. The variance from parameter uncertainty is V_par = S_B² − V_sto (Eq 9, p. 356), the spread of run means minus the simulation noise.
- **Estimator:** random-effects model, σ̂² = between-run mean square minus within-run mean square / m (Eq 15–17, p. 358). This is the same subtraction as our inner-noise correction, so our nested sd is their estimator.
- **Quote (p. 354):** fixing the parameters "underestimates the overall (unconditional) uncertainty ... sometimes to a dramatic extent".
- **What we use:** the estimator and the quote, for motivating the nested reference.
- **What it doesn't do:** M/M/1 example only; no drift in θ; no reuse of inner samples; no discontinuous outputs.

### xu2020 — Xu, Glynn, Zheng, joint resource allocation for input data collection and simulation, WSC 2020, doi:10.1109/wsc48552.2020.9384050
- **Problem:** split a budget between collecting input data and running simulation, to select the better of two systems.
- **Result (Thm 3, p. 2136):** total variance = input term ∝ 1/(data share) + simulation term ∝ 1/(simulation share).
- **Assumption (p. 2126, 2130):** iid data from a fixed true θ*, so input error falls as c^(−1/2) in the data budget. No drift.
- **What we use:** the framing of data against simulation budget, which is our n*.
- **What it doesn't do:** no experiments; no non-stationary inputs; no discontinuous outputs.

## Five papers on tracking forecast bias (read 2026-11-13)

The question is how to estimate today's forecast-error bias from errors up to day t−2, and how wrong that estimate is.
Summaries are in `references/summaries/` (`cui2012.md`, `dellemonache2011.md`, `mobius2025.md`, `devilmarest2022.md`, `xie2025.md`, with the questions A–G in `BRIEF_bias.md`), with the full text in `references/text/` (local, gitignored).
Equation numbers are the papers' own.

### What this means for our questions

| Question | Answer from the papers | xie2025 | Source |
|---|---|---|---|
| A. Estimator | Constant-gain EWMA, B(t) = (1−w)B(t−1) + w b(t) (Cui). Kalman local-level filter, random-walk bias, adaptive gain (Delle Monache). Rolling hour-of-week mean + SARMA (Möbius). Kalman on regression coefficients (de Vilmarest) | XGBoost (20 trees, depth 3) on recent errors, plus AR(1) decay of the latest error; no recursive gain | cui2012 Eq 1–3; dellemonache2011 Eq 1–5; mobius2025 Eq 4–5; devilmarest2022 Sec IV ; xie2025 Sec 5 |
| B. Window or half-life | Cui: w = 2% best at short lead, 0.25% in week 2, 10% in the tropics; curves close together. Möbius: 1 year best of 3, 6, 12 months. Delle Monache: 7-day window, sensitivity not shown. de Vilmarest: larger Q wins in unstable periods | One rolling 3-month window, no sweep | cui2012 Sec 4a; mobius2025 Sec 5.1; devilmarest2022 Sec V-B ; xie2025 Sec 5 |
| C. Error of the bias estimate | Not measured against truth in any paper. Delle Monache's p_t and de Vilmarest's x'Px are model-based and never checked against realised error | None; RMSE before and after only | dellemonache2011 Eq 5; devilmarest2022 Sec IV-B ; xie2025 Sec 7 |
| D. Seasonal curve plus recent data | Möbius combines a weekly mean with SARMA; de Vilmarest fixes seasonal terms and filters departures; Cui compares a climatological bias with the EWMA but does not combine them. Delle Monache's filter fails on abrupt changes | Partly: rolling window and monthly retraining catch regime shifts; no seasonal curve | cui2012 Figs 7–8; dellemonache2011 Fig 4 ; xie2025 Sec 4 |
| E. Spread | Only de Vilmarest (Viking, log-variance random walks), not checked for calibration. The other three correct the mean only | No; mean only | devilmarest2022 Sec IV-C ; xie2025 |
| F. Spatial | None pools or correlates bias corrections across sites | None; each zone corrected alone (our inference) | all four; xie2025 |
| G. Load or price | Möbius only: load RMSE −21.5%, price MSE −1.75% overall and about −15% in the 60–80% price quantiles | Load only, PJM 10 zones, 2015–2024. Dominion RMSE −17%; whole-PJM day-0 RMSE −10% | mobius2025 Tables 2–3, Fig 8 ; xie2025 Table 2, Fig 5 |

### cui2012 — Cui, Toth, Zhu, Hou, bias correction for global ensemble forecast, Weather and Forecasting 27(2), 2012, doi:10.1175/WAF-D-11-00011.1
- **Method:** the NCEP decaying average, run operationally since 2006. B(t) = (1−w)B(t−1) + w b(t) with b = forecast − analysis (Eq 1–3). w is fixed, not fitted. Operational w = 2%, about 50–60 days of memory; the half-life is ln 2/0.02 ≈ 35 days (our inference).
- **Results:** w = 2%, 1%, 0.5%, 0.25% all beat raw at all leads, with close curves (Fig 2). Absolute bias of 500-hPa height falls by up to 75% (days 0–3). A 31-day centred mean (oracle) is only slightly better than the 2% average to day 4. A 25-year climatological bias beats the 2% average after day 10 (Figs 7–8).
- **We use:** the 35-day half-life as an operational check on our 30 days; the oracle as an empirical bound on any bias estimate.
- **What it doesn't do:** no variance of the bias estimate, no spread correction, no seasonal curve combined with the EWMA, no spatial structure, no load or prices. One year, 2.5° grid, scored against the analysis.

### dellemonache2011 — Delle Monache, Nipen, Liu, Roux, Stull, Kalman filter and analog schemes to postprocess numerical weather predictions, Monthly Weather Review 139, 2011, doi:10.1175/2011MWR3653.1
- **Method:** a Kalman local-level filter on the bias (Eq 1–5), with x_t a random walk and y_t = x_t + ε_t. The gain K_t comes from σ²_η and σ²_ε estimated online (method in the 2006 paper, not here). p_t is the model's expected MSE of the bias estimate. The analog methods are outside our problem.
- **Results:** 400 stations, 10-m wind speed. Ranking by CRMSE: AN, ANKF, KF, 7-day, raw. The KF's residual bias is about 0.1 m/s. KF and 7-day beat raw by 40% and 30% when the day-to-day error change is zero, and are worse than raw when it exceeds about 3 m/s (Fig 4).
- **We use:** the same model as our Kalman filter. The split of p_t from σ²_ε mirrors Δ² = MSE − noise variance (our inference).
- **What it doesn't do:** p_t is not compared with realised estimation error. No spread tracking, no seasonal curve (random walk, so no reversion), no spatial pooling, no load or prices.

### mobius2025 — Möbius, Watermeyer, Grothe, Müsgens, enhancing energy system models using better load forecasts, Energy Systems 16, 2025, doi:10.1007/s12667-023-00590-3
- **Method:** the ENTSO-E day-ahead forecast for Germany-Luxembourg, 2016–2019. Error = rolling hour-of-week mean + SARMA(1,1)×(1,1)₂₄ remainder, refit daily (Eq 4–5). Window fixed at 1 year after comparing 3, 6 and 12 months.
- **Results:** the TSO error has mean +881 MWh (yearly 1555, 447, 299, 1223) and sd about 2150 MWh. Out of sample (2017–2019): mean error 656 → −99 MWh, RMSE 2225 → 1747 MWh (−21.5%). Price MSE falls only 1.75% overall (RMSE 9.53 → 9.44 EUR/MWh), but about 15% in the 60–80% price quantiles; low-price quantiles get worse (Table 3, Fig 8).
- **We use:** evidence that bias persists across years (the 2016 bias carried into early 2017) and that price gains are concentrated where the merit-order curve is steep.
- **What it doesn't do:** no uncertainty on the bias estimate (residual mean −99 MWh is not separated from noise), no spread tracking (error sd varies 1747–2342 by year, ignored), no Kalman or decay comparison, one zone with no network, no price bands. The paper's own MSE gain is inconsistent (38.35% in the table, 26% in the introduction).

### devilmarest2022 — de Vilmarest, Goude, state-space models for online post-Covid electricity load forecasting competition, IEEE OAJPE 9, 2022, doi:10.1109/OAJPE.2022.3141883
- **Method:** Kalman filter on regression coefficients, θ_t − θ_{t−1} ~ N(0, Q_t), so the predictive variance is σ² + x'Px. Q/σ² is set by hand, by break dates, or by greedy search on the training likelihood; EM is rejected. Viking puts random walks on the log variances (Sec IV-C).
- **Results:** the best was a constant Q proportional to I, beating Viking and the likelihood-tuned Q in the unstable post-Covid period (not so on pre-Covid data). Competition MAE 10.84 MW on a 1.1 GW load. The MAE tables are not in the extracted text.
- **We use:** the trade-off between a Q fitted on stable data and a larger Q after a shift, which is our half-life trade-off (our inference); the separation of x'Px from σ².
- **What it doesn't do:** no check of P_t or the Viking variances against truth, no guidance on a decay or window, no spatial pooling, no prices. Targets the load, not its forecast error.

### xie2025 — Xie, Giacomoni, Deng, Wu, bias calibration and error propagation adjustment for ML load forecasts (PJM, Virginia data centres), preprint submitted to Energy, 15 Aug 2025
- **Method:** two stages on top of any base model. Bias calibration fits a small XGBoost model (20 trees, depth 3) of recent errors on the point forecast, using a rolling 3-month window. Error propagation then applies AR(1) decay to the latest error, ξ̂_t = ρ̂^(t−t0) ξ_{t0}. Error is split as bias, input-forecast error and white noise (Eq 9).
- **Data and results:** PJM hourly load, 2015–2024, 10 zones, 7-day horizon, test April 2023 to May 2024. Dominion (data centres) XGBoost RMSE falls 17% with bias calibration; other zones change little. Whole-PJM day-0 RMSE falls 10.22% (bias calibration plus error propagation); bias calibration alone gives −3.97% on day 0 and −1% to −2% after. Error propagation helps mostly in hours 1–6.
- **We use:** evidence that a bias drift exists and can be learned from a few months of errors; the 3-month window as one more point beside our 30-day half-life.
- **What it doesn't do:** no uncertainty on the bias estimate, no window sweep, no spread tracking, no spatial pooling, no seasonal curve, no prices, no comparison with EWMA or Kalman filtering. Test period is about 13 months.

### Comparison with our NYISO result
Our best estimator is the seasonal curve plus an EWMA of departures with a 30-day half-life, with Δ ≈ 0.15–0.17 error-sd for the NYISO total, and a Kalman filter fitted on training years gives the same.
NCEP's fixed 2% weight is a half-life of about 34 days, so our optimum sits where the operational choice does, and Cui finds the same broad optimum.
Möbius's yearly window is longer than any half-life we would pick, and de Vilmarest finds that faster adaptation wins only after a shift.
Delle Monache's filter and ours are the same model, but they omit the seasonal curve.
None of the five (xie2025 included) quantifies the remaining error in the bias estimate against truth, and none tracks the spread (de Vilmarest's Viking does so without a calibration check); this is what our analysis adds.

## Load-forecast error statistics: NYISO and similar data (read 2026-11-13)

The question is what is known about the distribution of load-forecast errors in NYISO-like data.
Summaries are in `references/summaries/` (`hodge2013.md`, `costilla-enriquez2026.md`, `liang2022.md`, `dowell2016.md`, with the questions A–F in `BRIEF_errors.md`).
A search found no paper that analyses NYISO's published *zonal* day-ahead errors; zone-level errors must be computed from NYISO's own data.

| Question | hodge2013 | costilla-enriquez2026 | liang2022 | dowell2016 |
|---|---|---|---|---|
| A. Data | Real NYISO and CAISO, 2010, hourly, system level, day-ahead and two-day-ahead | Synthetic ARPA-E dataset based on NYISO, 2019, 11 zones plus total, hourly; not NYISO's published forecasts | NREL WIND Toolkit wind speed, Feb 2013; NYISO load used only as the SCUC load, no forecast product; synthetic 1819-bus network | Review, no data; cites GB, ERCOT, Portugal, DK1; no NYISO |
| B. Statistics | Mean, sd, skew, excess kurtosis (MW) for three series; Shapiro-Wilk rejects normality | None reported | No load-error statistics; wind error sd, bias, kurtosis not reported in the text | None; no sd, bias, skew or kurtosis |
| C. Dependence | None | Load, wind, solar errors within a zone nearly uncorrelated (max abs. 0.09); no cross-zone or cross-hour | Across 21 weather features (PCA); inter-temporal ignored; load-wind not modelled | Load and generation errors depend on weather, so not independent; spatial correlation flagged |
| D. Time variation | Hour-by-month heat maps; one year only | Spread varies with forecast level, change and hour; one year only | Single days only; error distributions differ by weather cluster | Historic error is an average and misses the uncertainty of a specific forecast; no numbers |
| E. Distributions | Hyperbolic fitted, normal benchmark, judged by eye | Nonparametric k-NN; Gaussian benchmark only | distfit best fit per speed interval, families not readable; empirical quantiles for risk reserve | Parametric (normal) or quantile density forecasts; normal inadequate for Matos and Bessa; no fit test |
| F. Use | None (future work) | Reserve sizing; Gaussian underestimates tail risk; no prices | Reserve in SCUC; weather-driven vs ignorant cost gap about 0.1%; no prices | Reserve where marginal cost equals VoLL times LOLP; savings size not known |

### hodge2013
Read earlier; the full entry is above under "hodge2013". Re-read from the published version on 2026-11-13: it confirms the numbers there. It also adds that the NYISO hyperbolic parameters look poorly identified, and that the text has two internal inconsistencies (see `references/summaries/hodge2013.md`).

### liang2022 — Liang, Mieth, Dvorkin, Ortega-Vazquez, weather-driven flexibility reserve procurement: a NYISO offshore wind case study, arXiv:2209.00707 (2022)
- **Load errors:** none. NYISO data supplies the load in the SCUC, and load enters reserve only through an extent-based term; load forecast errors are called "negligible" next to wind errors (Sec IV-B), qualitatively.
- **Data:** wind forecast errors from NREL WIND Toolkit (Feb 2013), sampled per forecast-speed interval and power-curve region; 1000 scenarios; synthetic 1819-bus NYISO network.
- **Results:** weather-driven vs weather-ignorant real-time cost 3983.84 vs 3987.91 $M, about 0.1% (Table III). No standard errors, seeds or repeated samples.
- **What it doesn't do:** no load error model, no tail indices, no zonal correlation, no validation against NYISO forecasts, no significance test of the cost differences.

### dowell2016 — Dowell, Hawker, Bell, Gill, a review of probabilistic methods for defining reserve requirements (2016)
- **What it is:** a review with no data and no fitted model, sorting heuristic rules (ERCOT, GB, ENTSO-E) from probabilistic ones (density and scenario forecasts). Its argument is that marginal historic errors miss the weather-dependent uncertainty of a specific forecast.
- **Quantitative items:** TSO target levels only: ERCOT 98.8th percentile, GB all but one day a year, ENTSO-E 99.9% of hours. Matos and Bessa found a normal distribution gave a "higher than acceptable" LOLE.
- **We use:** background that the error distribution choice changes the risk index; the size of the cost savings is stated as unknown.
- **What it doesn't do:** no error statistics, no distribution fits, no network constraints, no NYISO.

### costilla-enriquez2026 — Costilla-Enriquez, Ortega-Vazquez, Tuohy, Ela, arXiv:2608.08217 (Aug 2026)
- **Data:** a synthetic ARPA-E dataset based on NYISO (high-VRES scenario from 2019 weather and load), not NYISO's published forecasts. One year, hourly, 11 zones (A–K) plus total.
- **Results:** within-zone correlations among load, wind and solar errors have max magnitude 0.09 and mean −0.0152 (Table I). Gaussian reserves underestimate risk in most zones, and up and down reserves are asymmetric, which the authors read as skew.
- **We use:** support for heavier-than-Gaussian tails, as a qualitative statement only.
- **What it doesn't do:** no error statistics, no parametric tail or skew fits, no cross-zone or temporal correlation, no multi-year analysis, no prices.

## To read (identifiers checked 2026-10-28)

**Worth having:**
- He, Tsang, Chen (2024), *Is locational marginal price all you need for locational marginal emission?* arXiv:2411.12104. LMP maps inside critical regions; the closest to our region-by-region view of prices.
- Genz (1992), *Numerical computation of multivariate normal probabilities*, J. Comput. Graph. Stat. doi:10.1080/10618600.1992.10477010. The standard method for P(Gaussian ∈ polytope), the integral each region needs once more than one facet matters.
- Jakeman, Archibald, Xiu (2011), *Characterization of discontinuities in high-dimensional stochastic problems on adaptive sparse grids*, J. Comput. Phys. doi:10.1016/j.jcp.2011.02.022. Finds discontinuities from samples alone. Relevant if a market simulator is a black box whose regions cannot be read off the LP.
- To search (2026-11-03): work since Genz & Monahan (1999) on more efficient spherical rules and randomised spherical-radial rules in high dimension: fewer points per degree, positive weights, spherical designs above 3-D. See "Two papers on stochastic spherical-radial rules" below.

**Input uncertainty (added 2026-11-13):**
- Cheng, Holland (1997), *Sensitivity of computer simulation experiments to errors in input data*, J. Stat. Comput. Simul. doi:10.1080/00949659708811809. Origin of the delta-method IU band; no open copy found.
- Barton, Nelson, Xie (2014), *Quantifying input uncertainty via simulation confidence intervals*, INFORMS J. Comput. doi:10.1287/ijoc.2013.0548. Metamodel-assisted CI that Song et al. only cite. No access (user, 2026-12-16); don't search for it.
- Feng, Song (2025), *Efficient nested simulation experiment design via the likelihood ratio method*, INFORMS J. Comput. doi:10.1287/ijoc.2022.0392. Splitting a budget between outer θ draws and inner samples when inner samples are reused by likelihood ratios. No access (user, 2026-12-16); don't search for it.

**Load-forecast errors (added 2026-11-13):**
- Brown (2014), Iowa State WESEP 594 course report, https://home.engineering.iastate.edu/~jdm/wesep594/NickBrownPaperSpring2014.pdf. Not peer reviewed, unread, no DOI. Appears to use the same data as hodge2013 (NYISO and CAISO, 2010, day-ahead and two-day-ahead); that is our inference.

**Cite only if needed** (one sentence on why fixed multiresolution bases don't fit oblique boundaries):
- Le Maître, Knio, Najm, Ghanem (2004), *Uncertainty propagation using Wiener–Haar expansions*, J. Comput. Phys. doi:10.1016/j.jcp.2003.11.033

**Low priority:**
- Baker, Gangammanavar (2024), *Locational marginal prices obey DC circuit laws*, arXiv:2403.19032 (Khanpour cites it as PowerUp 2026). Structure of LMP vectors.
- Nilges, Haese, Reinert, von der Assen (2025), *Validity ranges of locational marginal emission factors*, Applied Energy 380:125069. doi:10.1016/j.apenergy.2024.125069. Deterministic validity ranges, which Khanpour already extends.
- Chévere-González, DeMarco (2009), *Admissible locational marginal prices via Laplacian structure in network constraints*, IEEE TPWRS 24(1):125–133. doi:10.1109/TPWRS.2008.2008677

**Dropped:** Le Maître et al. (2004b, multi-resolution analysis), Wan & Karniadakis (2005), Witteveen & Iaccarino (2012). These are axis-aligned or low-dimensional discontinuity methods, superseded for us by the region-indicator view.

## Literature check for the boundary-flux method (2026-10-30)

A search for prior work on each piece of step 1 (README plan). These papers have **not been read in full**; the notes below come from abstracts and a skim. Identifiers checked against CrossRef or the arXiv API on 2026-10-30. Papers marked *new* were not in Zotero then; all have since been added (2026-11-02), and the ten main ones are read below.

| Piece of our method | Already done by | Our difference |
|---|---|---|
| Price regions as polyhedra; probabilistic LMP from region probabilities | bo2009, ji2015, ji2017 (in Zotero); Li & Bo (2009) *new* | They give the LMP distribution; none differentiates it with respect to error-model parameters |
| Finding regions by stepping across each facet and re-solving | Borrelli, Bemporad, Morari (2003) *new*; Gal & Nedoma (1972, by pivots) *new* | Standard multiparametric LP; we start at the forecast and stop by probability |
| Gradient of a probability over a set as a surface integral with a velocity field | Uryas'ev (1994) *new*; Kibzun & Uryasev (1998) *new*; Marti (1995) *new* | Classical formula; we weight boundaries by price jumps |
| Gaussian polyhedron probabilities and their gradients; spherical-radial integration | Henrion & Möller (2012) *new*; van Ackooij & Henrion (2014, 2017) *new*; genz1992 | Our 3-D reference is their spherical-radial method; the facet terms are their lower-dimensional integrals |
| Likelihood ratio; boundary sampling for discontinuous integrands | Glynn (1990), Mohamed et al. (2020), Fu & Hu (1997), Peng et al. (2018), Ren & Fu (2025) *new*; graphics: Li et al. (2018), Loubet et al. (2019), Bangaru et al. (2020), Zhang et al. (2020) *new* | Established; not applied to LMPs or OPF regions |
| Half-space and union bounds on leaving a polytope | khanpour2026, roald2015; Calafiore & El Ghaoui (2006), Vandenberghe, Boyd, Comanor (2007) *new* | We use them to stop the search, not as chance constraints |

**Verdict.** The pieces are known. Differentiating the expected LMP with respect to the error model's parameters, with boundaries found from the LP basis and weighted by price jumps, was not found.

**Identifiers to add to Zotero** (most relevant first):
- Uryas'ev (1994), *Derivatives of probability functions and integrals over sets given by inequalities*, J. Comput. Appl. Math. 56. doi:10.1016/0377-0427(94)90388-3
- Henrion, Möller (2012), *A gradient formula for linear chance constraints under Gaussian distribution*, Math. Oper. Res. 37(3). doi:10.1287/moor.1120.0544
- van Ackooij, Henrion (2014), *Gradient formulae for nonlinear probabilistic constraints with Gaussian and Gaussian-like distributions*, SIAM J. Optim. 24(4). doi:10.1137/130922689
- van Ackooij, Henrion (2017), *(Sub-)gradient formulae for probability functions of random inequality systems under Gaussian distribution*, SIAM/ASA J. Uncertain. Quantif. 5(1). doi:10.1137/16M1061308
- Borrelli, Bemporad, Morari (2003), *Geometric algorithm for multiparametric linear programming*, J. Optim. Theory Appl. 118(3). doi:10.1023/B:JOTA.0000004869.66331.5c
- Li, Bo (2009), *Congestion and price prediction under load variation*, IEEE TPWRS. doi:10.1109/TPWRS.2009.2016599
- Mohamed, Rosca, Figurnov, Mnih (2020), *Monte Carlo gradient estimation in machine learning*, JMLR. arXiv:1906.10652
- Peng, Fu, Hu, Heidergott (2018), *A new unbiased stochastic derivative estimator for discontinuous sample performances with structural parameters*, Oper. Res. 66(2). doi:10.1287/opre.2017.1674
- Li, Aittala, Durand, Lehtinen (2018), *Differentiable Monte Carlo ray tracing through edge sampling*, ACM TOG 37(6). doi:10.1145/3272127.3275109
- Bangaru, Li, Durand (2020), *Unbiased warped-area sampling for differentiable rendering*, ACM TOG 39(6). doi:10.1145/3414685.3417833
- Ren, Fu (2025), *Generalizing the GLR method through a push-out Leibniz integration approach*, arXiv:2504.19366

**Second tier:** Kibzun & Uryasev (1998) doi:10.1080/07362999808809581; Marti (1995) doi:10.1016/0898-1221(95)00113-1; Gal & Nedoma (1972) doi:10.1287/mnsc.18.7.406; Jones, Kerrigan, Maciejowski (2007, degeneracy in mpLP) doi:10.1016/j.automatica.2007.03.008; Glynn (1990) doi:10.1145/84537.84552; Fu & Hu (1997) doi:10.1007/978-1-4615-6293-1; Loubet, Holzschuch, Jakob (2019) doi:10.1145/3355089.3356510; Zhang et al. (2020) doi:10.1145/3386569.3392383; Calafiore & El Ghaoui (2006) doi:10.1007/s10957-006-9084-x; Vandenberghe, Boyd, Comanor (2007) doi:10.1137/S0036144504440543.

**To read first:** Uryas'ev (1994) for the general formula and its conditions (corners, where facets meet), and Henrion & Möller (2012) for the Gaussian case, which may give the facet integrals in closed form.

## Ten papers on boundary terms, rays and region finding (read 2026-11-02)

Read in full by summary agents working from text extracted with `mutool`. Equation and page numbers are the papers' own. "(our inference)" marks a step the paper does not state. The longer summaries are in `references/summaries/<key>.md`, and the full text, which can be grepped, is in `references/text/` (both local and gitignored).

### What this means for our method

| Our question | Answer from the papers | Source |
|---|---|---|
| Ray weighting of boundary terms | The offset derivative is an integral over directions, with χ(ρ)/(A_j L v) at the crossing (χ is the radial density, including r^(k−1)). That is our r^(k−1)/\|u·n\| weight. They cover one convex region containing the origin and count only the first crossing; summing many crossings weighted by price jumps is our extension, still to be checked | vanackooij2014 Cor 3.5, Thm 3.10; vanackooij2017 Cor 5.2 |
| Student-t along rays | Same formula, with the radius following an F(k, ν) law | vanackooij2014 Thm 4.4, Cor 4.5 |
| Gaussian facet terms above 3-D | Facet term = density of a_j·ξ at the plane × the probability of an (s−1)-dimensional Gaussian polytope (ξ given that it lies on the plane). This is our planned "density × P(in facet \| on plane)", in closed form. Mean shift: our inference is dP/dμ = −Aᵀ∇_b P. Not given for covariance or the Student-t | henrion2012 Thm 3.3, Lemma 3.1, Thm 4.2 |
| Facet terms for ρ, ν | Velocity s = J_g⁻¹ ∂_θ g for any smooth map ξ = g(z, θ) of a fixed-law z. Our inference for ρ: ξ = μ + L(ρ)z gives the linear field v = L′(ρ)L(ρ)⁻¹(ξ − μ). For ν in the copula, the marginal quantile map gives a coordinate-wise field. For ν in the elliptical Student-t, the radial quantile map gives a radial field, so the angle cancels as it does for the scale. No paper works ρ or ν | ren2024 Thm 2, Eq 7 |
| Corners and degeneracy | Corners don't matter if any two active rows are linearly independent (directions hitting a corner have measure zero). Parallel facets can make the probability nonsmooth. The origin must be strictly inside its region. Dual-degenerate LPs can give overlapping regions, so probabilities must be deduplicated | vanackooij2017 Lemma 4.3, Ex 1.1; henrion2012 Def 3.1; borrelli2003 Remark 3.4 |
| Map-free estimators (checks) | GLR: for affine ξ = A(θ)z + B(θ) the weight is closed form and needs no boundary locations. Our inference: for a Gaussian it reduces to the likelihood-ratio score, so no variance gain. The measure-valued estimator needs only price evaluations, is unbiased for piecewise-constant prices, and is advised when parameters are few. With a region map, both cost no OPF solves | peng2018 Thm 2; mohamed2020 Sec 6.3, 10.1 |
| Sampling facets at scale | Edge sampling needs the explicit edge list, chosen in proportion to length or through a hierarchy. Warped-area sampling avoids the list by turning the boundary term into an area integral through a continuous warp field. For mean and scale the field is already continuous, so that area form is just our volume (score) form (our inference). Rays sample boundaries without a list, so they are our route | li2018 Eq 10, Sec 4; bangaru2020 Eq 5, Sec 3.2 |
| Finding regions | Borrelli et al. split the space outside a region into ≤ m pieces and solve one LP in each: no probe points, but it maps a whole window, not outward by probability. Li & Bo walk one load direction with a ratio test, one pivot per boundary: our ray walk in 1-D. Ji et al. find regions only as Monte Carlo samples land in them (solving only on a miss), which is our lazy map with samples in place of rays. Ng et al. and Misra et al. store only the basis (active set), test stored ones for feasibility, and stop learning when new bases become rare in a window of samples (a rate-of-discovery bound); they give no LMPs and no timings | borrelli2003 Thm 3.1, Alg 3.3; li2009 Sec V; ji2017 Sec V, Eq 18; ng2018 Thm 2; misra2022 Alg 1 |

Nobody differentiates with respect to covariance or ν, or sums jump-weighted terms over many regions. That remains the gap noted in the 2026-10-30 check.

### henrion2012 — Henrion, Möller, gradient formula for linear chance constraints under Gaussian distribution, Math. Oper. Res. 2012
- **Main result (Thm 3.3):** ∂P(Aξ ≤ z)/∂z_j = f_j(z_j) · P(A^(j) L^(j) η ≤ z^(j) − A^(j) w^(j)), with η ~ N(0, I_{s−1}).
  - f_j is the density of a_jᵀξ.
  - w^(j) and S^(j) = L^(j) L^(j)ᵀ are the mean and covariance of ξ given a_jᵀξ = z_j (Lemma 3.1).
  - The same polytope-probability code (Genz, Deák) therefore gives both values and gradients.
  - An error ε in the probabilities gives at most f_j(z_j)·ε in the derivative (Eq 23).
- **Conditions:** needs nondegeneracy (Def 3.1: the active rows are linearly independent for every active set). The surface-integral form (Thm 4.2) needs a compact polytope.
- **What it doesn't do:** only the right-hand side z is differentiated: no covariance, ν or non-Gaussian laws. It treats one polytope at a time.

### vanackooij2014 — van Ackooij, Henrion, gradient formulae for nonlinear probabilistic constraints with Gaussian and Gaussian-like distributions, SIAM J. Optim. 2014
- **Spherical-radial form:** ξ = η L ζ, with η chi-distributed (k degrees of freedom) and ζ uniform on the sphere. Then φ(x) = ∫ F_η(ρ(x, v)) dμ_ζ(v), where ρ is the single crossing of a convex constraint (Eq 3.2–3.3).
- **Gradient:**
  - Gaussian (Thm 3.10, Eq 3.14): ∇φ = −∫ χ(ρ) ∇_x g / ⟨∇_z g, Lv⟩ dμ_ζ.
  - Student-t (Thm 4.4, Cor 4.5): the radial law is F(m, ν); valid for any ν ≥ 1 on bounded sets.
- **Variance:** the sphere estimator's variance is at most crude Monte Carlo's (Eq 1.5). The sphere integral is done by Deák's method or QMC; no sample counts are given.
- **Conditions:** needs g(x, 0) < 0, i.e. the origin strictly inside. The weight is bounded by ρχ(ρ)/|g(x, 0)|, so it blows up as a boundary approaches the centre (our inference).
- **What it doesn't do:** differentiates only x, not μ, Σ or ν. Has no numerical experiments.

### vanackooij2017 — van Ackooij, Henrion, (sub-)gradient formulae for probability functions of random inequality systems under Gaussian distribution, SIAM/ASA JUQ 2017
- **Inequality systems:** the 2014 method extended to systems, with ρ = the first crossing over all constraints.
- **Differentiability:** if directions with ≥ 2 constraints active at the crossing have measure zero, φ is Fréchet differentiable (Thm 4.1). Pairwise linear independence of the active rows (R2CQ) is enough (Lemma 4.3).
- **Polytope case (Cor 5.2):** ∂φ/∂x_j = ∫ over rays whose first hit is facet j of χ(ρ)/(A_j L v) dμ. Coefficient derivatives are in Thm 5.1.
- **Nonsmooth cases:** parallel or duplicate rows give a nonsmooth φ (Ex 1.1), handled with subdifferentials (Thm 3.6, Thm 6.1).
- **What it doesn't do:** no covariance or ν derivatives, no truncation bounds, no experiments, and no regions that don't contain the mean.

### peng2018 — Peng, Fu, Hu, Heidergott, unbiased derivative estimator for discontinuous sample performances (GLR), Oper. Res. 2018
- **The estimator:** d/dθ E[φ(g(X; θ))] = E[φ(g) ω], with ω = ∂_θ ln f + d(x; θ) (Thm 2, Eq 11).
  - φ need only be continuous almost everywhere, and the discontinuity locations are not needed.
  - Affine case: d = −tr(A⁻¹ ∂_θ A) − (∂_θ A x + ∂_θ B)ᵀ A⁻¹ ∇_x ln f.
- **Bias of the naive estimator:** it equals a jump-weighted surface integral over the discontinuity set (Sec 2.3), which is our facet flux.
- **What it doesn't do:** no variance bounds, and no Student-t or correlation examples. The authors leave reducing GLR's variance to future work.

### ren2024 — Ren, Fu, generalizing GLR through a push-out Leibniz integration approach, WSC 2024 (arXiv:2504.19366)
- **Main result (Thm 2, Eq 7):** change variables to remove θ from φ, then apply the transport theorem. The result is a volume term ∫ φ(g)(d + l) f plus a surface term on ∂Ω with velocity s = J_g⁻¹ ∂_θ g.
  - The surface term can be moved into the volume only for an φ differentiable almost everywhere (Sec 2.2). That doesn't fit a piecewise-constant price (our inference).
- **Evidence:** a 1-D toy only. No ρ, ν, multivariate or polyhedral cases.

### mohamed2020 — Mohamed, Rosca, Figurnov, Mnih, Monte Carlo gradient estimation in machine learning, JMLR 2020
- **Survey:** covers score-function, pathwise and measure-valued estimators.
  - Pathwise needs a differentiable f, so it is biased for our prices.
  - The score function's variance grows with dimension (Eq 17, 21).
- **Measure-valued:**
  - Gaussian mean: ∂_μ E f = (σ√(2π))⁻¹ (E_W f(μ + σy) − E_W f(μ − σy)), with Rayleigh W (Eq 38–39). The scale uses a double-sided Maxwell, whose formula is garbled in the extraction.
  - It stays unbiased when the discontinuities have measure zero (Sec 6.3.2, citing Pflug).
  - Coupling (common random numbers) reduces its variance (Eq 43, Sec 7.2).
  - Advised over the score function when parameters are few (Sec 10.1).
- **What it doesn't do:** weak derivatives are given only for univariate families, so none for the Student-t, ρ or ν.

### li2018 — Li, Aittala, Durand, Lehtinen, differentiable Monte Carlo ray tracing through edge sampling, ACM TOG 2018
- **Approach:** the gradient of an integrand that jumps at edges becomes an integral over the edges (Eq 6–7, with Jacobian 1/|∇α|).
- **Sampling:** pick an edge with probability P(E) (∝ length, or through BVHs with lightcuts-style bounds), pick a point on it, and weight by ‖E‖/P(E) (Eq 10; extraction noisy).
- **Limits:** needs the explicit edge list, and makes only qualitative variance comparisons.

### bangaru2020 — Bangaru, Li, Durand, unbiased warped-area sampling for differentiable rendering, ACM TOG 2020
- **Approach:** the boundary term ∮ f (∂_θ s · n) becomes ∬ ∇·(f V_θ) through the divergence theorem (Eq 5).
- **Conditions on the warp V_θ:** it must be continuous and equal the boundary velocity on the boundary (Sec 3.2).
- **No edge list:** they build the warp from a local boundary test at each sample (harmonic-weighted, with von Mises–Fisher auxiliary samples).
- **Estimator:** consistent; an unbiased variant uses Russian roulette.
- **Variance:** higher in the interior. Fixed with antithetic sampling and a control variate (Sec 4.2).

### borrelli2003 — Borrelli, Bemporad, Morari, geometric algorithm for multiparametric LP, JOTA 2003
- **Algorithm (Alg 3.3):**
  - Solve the primal and dual at an interior point and read the active set, which gives the critical region (Eq 10–11).
  - Split the window outside that region into ≤ m polyhedra (Thm 3.1) and recurse on each.
  - One LP per region; no step size or rays; the window can be any polyhedron.
- **Degeneracy:**
  - Primal degenerate: lower-dimensional regions, fixed by a random perturbation (Eq 15).
  - Dual degenerate: regions can overlap (Remark 3.4).
- **What it doesn't do:** no probabilities, no stopping bound, no solve-count bound.

### li2009 — Li, Bo, congestion and price prediction under load variation, IEEE TPWRS 2009
- **Method:**
  - From a solved DC-OPF, a ratio test along one load-growth direction gives the next critical load level (Sec V-A).
  - The new marginal unit comes from the smallest positive incremental-cost ratio (Sec V-B), with one variable changing per level.
- **Results:**
  - Speedup up to 51.6 on IEEE 118-bus.
  - On PJM 5-bus (their load pattern, not ours), the first critical level is 963.94 MW, where A–B binds.
- **What it doesn't do:** 1-D only, no load distribution, and no expected LMP or gradients.

### ji2017 — Ji, Thomas, Tong, probabilistic forecasting of real-time LMP and network congestion, IEEE TPWRS 2017 (read 2026-11-02)
- **Setup:** single-interval DC-OPF as a multiparametric LP or QP, with θ = (load, −wind) on the right-hand side; time enters only through known changes in limits (Eq 5), with no ramping.
  - Critical region from the basis (Thm 3, Eq 18): {θ : A_{J^c} A_J⁻¹ (b_J + E_J θ) < b_{J^c} + E_{J^c} θ}. This is the same construction as `Network.region`.
- **Finding regions ("DCRG", Sec V):** test each Monte Carlo sample against the stored regions; on a miss, solve one DC-OPF and build that region. There is no outward search and no stopping rule; they rely on load being "bounded and concentrated" (p. 836).
  - The alternative is an offline full partition with MPT3 (Borrelli's algorithm).
- **Probabilities:** Gaussian forecast errors (random walk or AR(1) growth of the covariance with lead time, Eqs 8–14). Region probabilities by Monte Carlo, with importance sampling shifted to the mean of each region's vertices at the same covariance (Eq 16). There are no ESS or weight diagnostics.
  - Closed form only in 1-D, plus a Gaussian mixture for the LMP under quadratic cost (Eq 17).
- **Results:**
  - **3-bus case:** linear cost, 1-D, three regions on (0,130), (130,170) and (170,200) MW.
  - **IEEE 118-bus case:** quadratic cost, 12 uncertain wind buses. The possible regions number up to 2^115 (printed "2115"). The offline partition has 273 regions on the wind box, but 10^4 samples hit only 17, and more than 99% fall in 3 (Fig 8).
  - **Cost:** DCRG needs more than 3 orders of magnitude fewer DC-OPF solves than plain Monte Carlo (Fig 9). For 10^4 samples it took 23.6 s against 52,022 s (Table II).
- **Degeneracy:** assumed away (Lemma 1); a "consistent tie-breaking rule" is mentioned without detail (p. 834).
- **What it doesn't do:**
  - no gradient or sensitivity to bias, variance or correlation (only the Brier score is compared as the covariance changes, Fig 4);
  - no non-Gaussian errors and no quadrature or analytic region probabilities;
  - no bound on the mass left out;
  - no reuse of regions across error models or time steps;
  - the 118-bus case uses quadratic cost, not our linear cost.

### ng2018 — Ng, Misra, Roald, Backhaus, statistical learning for DC optimal power flow, 2018 (read 2026-11-12)
Summary: `references/summaries/ng2018.md`; text: `references/text/ng2018.txt`. Venue and pages are not in the text, so check CrossRef before citing.
- **Setup:** linear-cost DC-OPF with load error in the right-hand side. Each optimal basis gives an affine policy, valid where the active constraints stay the same.
- **Reuse:** store only the basis. For a new load error, evaluate each stored policy, keep those that are feasible, and return the cheapest (Eq 7). There is no fallback solve on a miss.
- **Stopping rule (Thm 2):** stop when the rate of discovery of new bases in a window of W > (8/ε) log(1/δ) samples is below ε/2.
- **Results:** independent normal errors with sd 3% of load. At 5000 samples, 4 of the 7 systems in Table II have at most 10 bases (1 for the 5-bus case); case200 and case240 pserc have 180 and 1114.
- **What it doesn't do:** no LMPs, no timings, no region inequalities, no correlated or heavy-tailed errors.

### misra2022 — Misra, Roald, Ng, learning for constrained optimization: identifying optimal active constraint sets, 2022 (read 2026-11-12)
Summary: `references/summaries/misra2022.md`; text: `references/text/misra2022.txt` (arXiv:1802.09639v4). Venue and pages are not in the text, so check CrossRef before citing.
- **Setup:** same idea as Ng et al., with a streaming algorithm (DiscoverMass) that records the active sets seen.
- **Stopping rule (Alg 1, Thm 2):** stop when the rate of discovery falls below α − ε. Then, with probability at least 1 − δ, the observed sets hold mass at least 1 − α. Each check costs at least W solves (more than 13,000 at α = 0.05, δ = 0.01, ε = 0.04).
- **Results:** 15 PGLib cases, errors normal with sd 3% of load. Most systems have fewer than 10 active sets, found within 200 samples (Table 1). The 5-bus case has 1.
- **What it doesn't do:** no LMPs, no timings, no stored solution map, no non-Gaussian or correlated errors. The bound is on the probability of an unseen set, not on mass left out of an integral.
- **What we use:** confirms the lazy map (solve only on a miss) and the basis region. The 17-of-273 figure is evidence that the regions holding real mass stay few even with 12 uncertain injections. Our differences: the outward search with a stopping rule, region integrals with no counting noise, and gradients with respect to the error model.

## Six papers on OPF under uncertainty (read 2026-11-23)

Read in full by summary agents (brief: `references/summaries/BRIEF_opf.md`). Summaries are in `references/summaries/{bienstock2014,lubin2016,li2019,yi2025,fang2019,roald2023}.md`. The summary of Yi et al. is `yi2025.md`; its BibTeX key is yi2026. Several of these assume a Gaussian error distribution, and the same distribution could be pushed through the OPF to any output (price, cost, violation probability, emissions). So for each paper the question is what it does with the error distribution and whether it tests a wrong or different one.

### What this means for our questions

| Our question | What these papers do | Source |
|---|---|---|
| Test a wrong distribution | Only bienstock2014 swaps in other families after fixing the dispatch (Laplace, logistic, Weibull, t, Cauchy), matching mean and sd. yi2026 fits Gaussian mixtures to Cauchy data. fang2019 compares three moment-based settings on CAISO errors | bienstock2014 Fig. 3.8; yi2026 Fig. 4; fang2019 Tables IV–VI |
| Wrong parameters | Bienstock gives a first-order bound and a 25% sweep; Lubin and Li et al. use uncertainty sets on moments or the mode. All are sweeps or bounds, none a derivative from samples | bienstock2014 eqs. 2.39–2.48; lubin2016 eq. 36–37; li2019 Tables III–IV |
| Sampling checks | Out-of-sample Monte Carlo of violation frequency in four papers, none with standard errors or solve counts | see each paper |
| Review | roald2023 lists pointers on propagating error distributions and on wrong distributions | roald2023 Sec. II-D, V, VII-B |

### bienstock2014 — Bienstock, Chertkov, Harnett, chance-constrained optimal power flow: risk-aware network control under uncertainty, SIAM Review 56(3), 461–495 (2014), doi:10.1137/130910312 (arXiv:1209.5779)
- **Error distribution:** independent Gaussian wind injections (sd 30% of mean on the BPA case), chosen on physical grounds and for tractability. Line-overload chance constraints become a second-order cone program (Lemma 2.4, eq. 2.24). No fit to data is reported.
- **Wrong distribution tested:** yes. With the dispatch fixed, 10,000 Monte Carlo samples are drawn from Laplace, logistic, Weibull (k = 1.2, 2, 4), t (ν = 2.5) and Cauchy, matched in mean and sd (Cauchy: 95th percentile). Target maximum violation 0.0227; realised: Normal 0.0227, Laplace 0.0297, logistic 0.0132, Weibull k = 1.2 0.0457, k = 2 0.0355, k = 4 0.0216, t 0.0165, Cauchy 0.0276 (Fig. 3.8, p. 31).
- **Wrong parameters:** first-order bound ε̃ = ε + O(V) + O(M) for relative errors V in variance and M in mean (eqs. 2.39–2.48). Scaling the means by 25% raises the maximum overload probability to 15%; scaling the sds by 25% raises it to under 6% (Fig. 3.9). A data-robust version uses mean and variance sets (eqs. 2.49–2.52).
- **Test systems:** IEEE 118-bus, 9-bus, Polish cases (2746 buses), BPA (2209 buses, 18 wind sources).
- **What it doesn't do:** no fit of an error model to forecast-error data, no skew or bias, no load error, no likelihood-ratio estimator, no importance sampling, no standard errors. Wind only, quadratic cost, one period.

### lubin2016 — Lubin, Dvorkin, Backhaus, a robust approach to chance-constrained optimal power flow with renewable generation, IEEE TPWRS 31(5), 3840–3849 (2016), doi:10.1109/TPWRS.2015.2499753 (arXiv:1504.06011)
- **Error distribution:** Gaussian, independent across farms, zero mean nominally; the mean and variance of each farm may lie in Bertsimas–Sim budget sets (eq. 36–37). The intervals come from a data-driven method (Dvorkin et al.) that fits wind-speed errors to a generalised normal, on BPA hour-ahead forecasts against 5-minute data. No fit check is shown here.
- **Wrong parameters:** central. Sweeping the budget Γ changes realised cost from 112.2 M$ (Γ = 0) to 108.7 M$ (Γ = 0.6, minimum) and 114.9 M$ (Γ = 1) against 115.6 M$ for deterministic OPF (Table I, p. 7). Ramp-violating generators: 11 (Γ = 0), 4 (0.2), 2 (1), 39 deterministic.
- **Wrong distribution tested:** no; the Gaussian form is kept and only the moments vary. The authors say the sets have no rigorous probabilistic interpretation (p. 5).
- **Sampling check:** quasi-static simulation of four months of realised 5-minute data; violation frequencies compared with ε (about 0.013 on line 1813 against 0.0025). No standard errors.
- **Test system:** BPA, 2209 buses, 24 wind farms.
- **What it doesn't do:** no heavy-tailed or skewed families, no rare-event estimation, no output change per unit change in a parameter. Γ is tuned on realised cost, not tied to estimated year-to-year changes.

### li2019 — Li, Jiang, Mathieu, distributionally robust chance-constrained optimal power flow assuming unimodal distributions with misspecified modes, IEEE TCNS 6(3), 1223–1234 (2019), doi:10.1109/TCNS.2019.2930872 (arXiv:1809.07254)
- **Error distribution:** no parametric family. The chance constraint must hold for every distribution with given mean and second moment, α-unimodal, with the mode anywhere in a set Ξ estimated from data (eqs. 4–6, 9–10, p. 3–4). Wind errors, 10,000 samples from an MCMC mechanism based on German data; unimodality is checked only by histograms (15 bins; at 30 bins they are no longer unimodal, Fig. 4).
- **Wrong distribution tested:** the mode estimate is the misspecified quantity. The fixed-mode solution varies strongly with the mode estimate (Table III), and the minimum joint reliability drops to 82.60% against 99.46% for moments only and about 95.6–95.7% for the mode-set version (Table IV, as read from garbled columns).
- **Sampling check:** 20 samples of 5000 errors, min, mean and max reliability reported; moments treated as exact.
- **Test system:** modified IEEE 30-bus, ε = 5%, two wind plants.
- **What it doesn't do:** no parametric tails (Student-t, skew-t), no sensitivity to parameters, no shedding probabilities, no standard errors or solve counts.

### yi2026 — Yi, Maldonado, Subramanyam, chance-constrained DC optimal power flow using constraint-informed statistical estimation, arXiv:2508.21687 (v2, March 2026)
Summary file: `references/summaries/yi2025.md`.
- **Error distribution:** instead of fitting a |B|-dimensional distribution, it fits Gaussian mixtures (EM, K chosen by BIC) to the 1-D aggregate error Ω = 1ᵀξ and the 2-D line errors that enter the constraints (eqs. 1, 12–17). For a Gaussian the two routes coincide (Sec. III-C).
- **Different distribution tested:** yes. Synthetic Gaussian and Cauchy data, and NordPool wind errors (15 days, 1,440 samples). For Cauchy the classical fit-then-transform BIC is 44009 (K = 9) against 8986 (K = 4); NordPool 5722 against 5517 (Table III). Worst-case out-of-sample violation at ε = 0.05 is about 0.2 (classical) against just under 0.1 (Fig. 4, p. 9). The classical method is infeasible in all 10 runs on the Polish system.
- **Sampling check:** violation frequency on a 2,000-sample holdout, over 10 synthetic datasets. No standard errors.
- **Test systems:** IEEE 118-bus, Polish 2746-bus.
- **What it doesn't do:** load error is deterministic (wind only), no sensitivity to distribution parameters, no skew-t, no shedding, no reweighting. The mixture constraints need tied covariances and zero-mean components, which may hurt for skewed data.

### fang2019 — Fang, Hodge, Du, Kang, Li, introducing uncertainty components in locational marginal prices for pricing wind power and load uncertainties, IEEE TPWRS 34(3), 2013–2024 (2019), doi:10.1109/TPWRS.2018.2881131
- **Error distribution:** only the mean and covariance of wind and load errors enter. The chance-constraint tightening is K_ε = Φ⁻¹(1 − ε) for Gaussian (Eq. 23), √((1 − ε)/ε) for any distribution (Eq. 26) and √(1/(2ε)) for any symmetric one (Eq. 27). Mean, sd and correlation (0.836 for wind) come from one year (8760 h) of CAISO hourly errors. No family is fitted and there is no goodness-of-fit check.
- **Different distribution tested:** yes, as three assumptions. Realised flows and generator outputs from the CAISO errors give violation probabilities for each (Tables IV–VI, Figs. 4–6, 9–11). Reserve revenue rises from $1,095.5 (Gaussian) to $4,139.7 (distributionally robust), +277.9%. The authors note the robust answer can be over-conservative.
- **Output:** uncertainty-contained LMPs, the usual LMP plus a line-overload term and a generator-limit term (Eq. 32). They are dual variables of the chance-constrained model and depend on the distribution only through K_ε, Σ and the error-sd ratios. They are not a distribution of realised prices.
- **Test systems:** PJM 5-bus (300 MW wind at B and C, ε = 5%) and IEEE 118-bus.
- **What it doesn't do:** no Student-t or skew, no parameter perturbation or derivative, no shedding or importance sampling, no standard errors or solve counts.

### roald2023 — Roald, Pozo, Papavasiliou, Molzahn, Kazempour, Conejo, power systems optimization under uncertainty: a review of methods and applications, Electric Power Systems Research 214, 108725 (2023), doi:10.1016/j.epsr.2022.108725
- **Content:** a review with no new results. Ambiguity sets are moment-based (inexact moments, unimodality) or metric-based (Wasserstein); a bigger set is more conservative (Sec. III-C, VII-B). Short-term renewable variation "may be well represented by a Gaussian", long-term Weibull (Sec. II-C).
- **Propagation:** Sec. II-D says input uncertainty is easier to estimate than output uncertainty, and that propagation is hard even for linear models. If ξ is multivariate normal and enters linearly, outputs are normal (Sec. II-E).
- **Checking a solution:** out-of-sample evaluation (eq. 33, pp. 16–17) compares in-sample and out-of-sample cost on K ≫ M unseen samples. Sec. IV-D notes empirical and true violation probabilities can differ. Sec. XIV calls solution evaluation "vitally important" for judging which modelling assumptions are reasonable.
- **Pointers (as printed):** wrong distribution, refs 137–146 and 10–11 (Lubin et al., Wang, Zhang, Mieth, Wasserstein papers, Esteban-Perez and Morales); propagation and sampling, refs 30, 31, 69, 68, 33, 76. Not read by us.
- **What it doesn't do:** no propagation of an error distribution to a specific output, no sensitivity or reweighting, no rare-event estimation beyond a mention of importance-sampling-inspired scenario selection.

## Nineteen papers on propagating and misspecifying error distributions (read 2026-11-23)

Read in full by summary agents. Summaries are in `references/summaries/{ordoudis2016,lowery2012,hobbs1999,schellenberg2005,li2007,bo2012,sundar2019,muhlpfordt2019,gonzalezcastellanos2021,zhang2013,bruninx2014,hou2020,mieth2018,xie2020,ranaweera1997,douglas1998,billinton2008,mcgarrigle2015,wang2016}.md`; each ends with a claim check against the reason we listed the paper (`lit_shortlist.md`). Any propagated quantity counts the same (cost, violations, prices, reserves). The question for each paper is which property of the error distribution it changes, and how much the output moves.

### What this means for our questions

| Paper | What is propagated | Property varied | Outcome | Effect size |
|---|---|---|---|---|
| ordoudis2016 | Beta wind power through day-ahead and balancing clearing | mean, variance, spatial correlation (each × 0.6–1.4) | system cost, expected profits | mean +40%: cost +11.7% (ConvD), +6% (ImpD), +2.5% (StochD); mean −40%: +3.2%, +1.8%, +1.7%; variance flat for ConvD and ImpD (Figs. 1–2) |
| lowery2012 | wind error scenario trees through stochastic UC | variance, skew, kurtosis (× 0.5, × 2); not the mean | system cost | variance the largest single factor; no numbers in the text |
| hobbs1999 | rescaled real load-forecast errors through deterministic UC | error scale and sign (one scalar λ) | production cost | +0.1–0.25% at MAPE 3%, +0.35–0.85% at MAPE 5%; under-forecasts cost 1.5–4× more than over-forecasts |
| schellenberg2005 | Gaussian or gamma load through a linearised OPF (cumulants) | family, but as two separate demonstrations | generator output, flows, voltages, cost | not compared |
| li2007 | deterministic load sweep through DCOPF | none (load level) | LMPs | step at Bus B load 346.50–347.25 MW |
| bo2012 | normal load through the AC LMP–load curve | sd (5%, 3%, 1% of load) | LMP distribution | E[LMP] 20.78 vs deterministic 22.03 $/MWh at 730 MW; 25.13 vs 24.01 at 900 MW |
| sundar2019 | Gaussian-designed CC-UC dispatch, tested under other families | family (Laplace, logistic, Weibull) at matched mean and sd | maximum violation probability | worst Weibull k = 1.2: lines 0.2531%, generators 0.0212%, against targets 10% and 1% |
| muhlpfordt2019 | Beta/Normal loads through CC AC-OPF by polynomial chaos | sd (× 0.5, 1, 1.5); family (uniform, Beta(3,3)) at matched moments | constraint satisfaction, AC power-flow accuracy | satisfaction above 95% at 0.5 s, below the 85% target at 1.5 s; target met only for the right family; figures only |
| gonzalezcastellanos2021 | Gaussian and truncated-normal wind errors through a CC market | symmetric vs asymmetric treatment; mean set to zero | LMPs, reserve prices, payments | up to 9% lower consumer payments with asymmetric node-to-node policy |
| zhang2013 | wind power through economic dispatch | family (versatile, Gaussian, Beta) | schedule, cost | $1.04 per 10-min interval at forecast 0.2 p.u.; schedules otherwise in figures only |
| bruninx2014 | wind errors through quantile reserve sizing | family (Gaussian, beta, α-stable) | realised vs design reliability | Gaussian under-covers above design reliability about 60%; Table I not extractable |
| hou2020 | Gaussian-form CC-OPF tuned on samples | family (Gaussian vs mixture plus uniform) | violation frequency, cost | tuned s 1.3376 vs Gaussian 1.2816 at ε = 0.10; 2.2844 vs 2.3263 at ε = 0.01 |
| mieth2018 | Gaussian net load through CC AC OPF on a radial feeder | variance (three out-of-sample shifts) | voltage violation frequency | roughly 2.0–4.0% at target 3% and 3.5–6.0% at target 5% (read from Fig. 6) |
| xie2020 | wind through stochastic UC, posterior predictive vs plug-in | estimation error in the mean (m = 1, 5, 10 days of history) | expected cost | savings 8.8–15.4% (6-bus); 118-bus 8.22–20.59% at m = 1, 0.11–2.60% at m = 10 |
| ranaweera1997 | Normal or Uniform load error (mean zero) through UC and dispatch, 20-unit system | sd (1, 2, 3, 5% of load); Normal vs Uniform at the same sd | monthly operating cost | cutting sd from 5% to 1% saves about 0.3% of operating cost (summer); table values not recoverable |
| douglas1998 | Bayesian Normal load forecast, three-point discretisation, through production-cost simulation | sd, only through lead time and season | expected cost of uncertainty, $/MWh (a price adder, not a market price) | figures only; at most 1% of production cost |
| billinton2008 | Normal peak-load error through sequential Monte Carlo reliability simulation | sd (0, 5, 10% of forecast peak); bus load correlation | loss of load and energy not supplied | sd 10% raises indices by over 150% (HLI) and 50–100% (HLII) against sd 0 |
| mcgarrigle2015 | ARMA wind forecast errors through day-ahead UC (Irish system, PLEXOS) | error size (MAE 2–10%) | cost, curtailment, OCGT dispatch; no prices | MAE 8% to 4%: cost 1.64% lower (deterministic), 0.50% (stochastic) |
| wang2016 | wind forecasts moved toward the actual by set percentages through multi-timescale UC (118-bus) | forecast quality (20–100% improvement); the method is not stated | production cost, curtailment, reliability | cost down 0.50–5.84% at penetration levels 14–15 (about 40–52% wind) penetration; no prices |

- **Bias.** Only ordoudis2016 and xie2020 move the mean on its own; bienstock2014 (above) scales the means. Each finds the mean error the larger effect, or a large one. hobbs1999 has no separate bias test, but under-forecast days carry most of its penalty. lowery2012, sundar2019, muhlpfordt2019, mieth2018, hou2020 and gonzalezcastellanos2021 hold the mean fixed (most at zero).
- **Family.** sundar2019, muhlpfordt2019, hou2020, zhang2013 and bruninx2014 change the family. Effects show up in violation rates and reserve coverage; sundar2019's stay far below target.
- **Spread.** mieth2018 and muhlpfordt2019 find violation rates sensitive to the sd; ordoudis2016 finds cost insensitive to the variance except under stochastic clearing.
- **The five added later (ranaweera1997, douglas1998, billinton2008, mcgarrigle2015, wang2016) never vary the bias.** The first four hold the error mean at zero by construction (mcgarrigle2015 also rescales the median forecast to the actual annual capacity factor); wang2016 does not say which moments its "improvement" changes, so we cannot say bias is held fixed. All five vary the error size and report cost or reliability.
- **Prices.** None of the five reports market prices. mcgarrigle2015 cites Higgins et al. 2014 (its ref. [28]) for scaled errors and market prices; not read.
- **Sampling checks.** None reports Monte Carlo standard errors; hobbs1999 gives regression standard errors and p-values. ranaweera1997 uses about 500 samples per month, billinton2008 8000–20,000 simulated years, mcgarrigle2015 ten runs per accuracy level, wang2016 one simulated year per case; none gives standard errors for the effect sizes (mcgarrigle2015 shows standard deviations for total cost only).

### ordoudis2016 — Ordoudis, Pinson, impact of renewable energy forecast imperfections on market-clearing outcomes, ENERGYCON 2016, doi:10.1109/ENERGYCON.2016.7513962
- **Key results:** wind output Beta with realised μ* = 0.55, σ²* = 0.05, ρ* = 0.35; the estimated mean, variance or correlation is scaled by ε ∈ {0.6, …, 1.4} (p. 3). Cost is minimal at ε = 1. Mean overestimated by 40%: cost +11.7% (ConvD), +6% (ImpD), +2.5% (StochD); underestimated by 40%: +3.2%, +1.8%, +1.7% (Fig. 1, p. 4). Variance mismatch leaves ConvD and ImpD cost unchanged; StochD is sensitive (Fig. 2). Under StochD a 10% mean overestimate gives Unit 2 negative expected profit (Figs. 4–5, p. 5).
- **What we use:** a direct mean-versus-variance comparison on market cost; overestimation is worse, driven by shedding at $1000/MWh.
- **What it doesn't do:** only mean, variance and spatial correlation are tested, on wind not load. Perturbation sizes are multiplicative and not matched in a common unit. One system (IEEE RTS), 1000 scenarios, no standard errors, no skew or tails.
- **Claim check:** partly supported. The mean dominates cost and cost recovery, but only against variance and correlation.

### lowery2012 — Lowery, O'Malley, impact of wind forecast error statistics upon unit commitment, IEEE TSTE 3(4), 760–768 (2012), doi:10.1109/TSTE.2012.2210150
- **Key results:** moment-matched scenario trees fed to WILMAR stochastic UC on a 2020 Irish system (6000 MW wind). Variance has the largest individual impact (abstract; conclusion p. 767). Variance plus skew without kurtosis gives the highest cost of the three Case I runs (Fig. 3, p. 764). A 25% variance overestimate costs about the same as the true value (p. 766). Kurtosis misstatement "will exacerbate the effects of inaccurate variance" (p. 765). No cost numbers are in the text.
- **What we use:** ranking of variance, skew and kurtosis for an operating outcome.
- **What it doesn't do:** the mean is never varied (the forecast is the tree centre). Skew and kurtosis are not shown to be negligible. Few scenarios per stage, one system, no standard errors.
- **Claim check:** partly supported. Variance matters most; "skew and kurtosis matter little" is not supported.

### hobbs1999 — Hobbs, Jitprapaikulsarn, Konda, Chankong, Loparo, Maratukulam, analysis of the value for unit commitment of improved load forecasts, IEEE TPWRS 14(4), 1342–1348 (1999), doi:10.1109/59.801894
- **Key results:** forecasts LF' = LT + λ(LF − LT), λ from −2 to 2 (Eq. 1, p. 1343). Cost penalty +0.1% to +0.25% at MAPE 3% and +0.35% to +0.85% at MAPE 5% (Fig. 3, pp. 1345–1346); a 1% MAPE change costs 0.12–0.3% of variable cost. Under-forecasts cost 1.5 to 4 times more than over-forecasts for MAPE 3–5% (Eqs. 2–3); 65% of the penalty falls on under-forecast days at MAPE 5.4% (Fig. 5, p. 1347). Under 5% of days give half the annual penalty (Fig. 4).
- **What we use:** real load-forecast errors, about 440 days per utility; the over/under asymmetry.
- **What it doesn't do:** no separate mean shift: λ scales the whole error series, so bias and spread move together. Deterministic UC only.
- **Claim check:** partly supported. Accuracy value is direct; bias only through the post-hoc over/under split.

### schellenberg2005 — Schellenberg, Rosehart, Aguado, cumulant-based probabilistic optimal power flow (P-OPF) with Gaussian and gamma distributions, IEEE TPWRS 20(2), 773–781 (2005), doi:10.1109/TPWRS.2005.846184
- **Key results:** load cumulants mapped through the inverse Hessian of the interior-point problem (Eq. 34), output densities by Gram–Charlier/Edgeworth series (Eqs. 1, 14–18). Gaussian loads: means within 1% of Monte Carlo on the 9-bus case and 1.5% on the 118-bus case, variances within 2–8.01%. Gamma loads (9-bus only) give lopsided output densities that Gaussian methods "would be unable to accurately model" (p. 778).
- **What we use:** a cumulant propagation method for non-Gaussian loads.
- **What it doesn't do:** Gaussian and gamma are separate demonstrations, not compared on the same output. Linearisation at one operating point, so switches of the active set are not captured.
- **Claim check:** not supported. It computes no LMPs and makes no Gaussian-versus-gamma comparison.

### li2007 — Li, Bo, DCOPF-based LMP simulation: algorithm, comparison with ACOPF, and sensitivity, IEEE TPWRS 22(4), 1475–1485 (2007), doi:10.1109/TPWRS.2007.907924
- **Key results:** PJM 5-bus load swept 1.0–1.3 p.u. in 0.0025 steps (Sundance at $35/MWh). LMPs jump at critical load levels where the marginal unit changes (Fig. 12: step at Bus B load 346.50 to 347.25 MW). Lossless: LMP unchanged for small demand changes with no new marginal unit; with losses, linear between steps (Secs. V.C, VI.B). The step also occurs under ACOPF.
- **What we use:** the observation behind our piecewise-constant prices, on the same PJM 5-bus system.
- **What it doesn't do:** no theorem; load is deterministic.
- **Claim check:** partly supported. Step-wise LMPs are an observation with a numerical example, not a proof; piecewise constant only without losses.

### bo2012 — Bo, Li, probabilistic LMP forecasting under AC optimal power flow framework: theory and applications, Electric Power Systems Research 88, 16–24 (2012), doi:10.1016/j.epsr.2012.01.013
- **Key results:** normal load, sd 5% of mean (Eqs. 1–3), pushed through a piecewise-linear AC LMP–load curve (Eqs. 4–5). The LMP is a mixed random variable; CDF Eqs. 7–14, PDF Eq. 15, E[LMP] Eqs. 16–19, derivative of E[LMP] in the forecast mean Eq. 20. Modified PJM 5-bus, Bus B at 730 MW: 25.11% in 15.0–15.3, 30.88% in 22.0–22.1, 39.42% in 23.9–24.1 $/MWh (Table 3). E[LMP] 20.78 vs deterministic 22.03 $/MWh at 730 MW, 25.13 vs 24.01 at 900 MW (Table 4).
- **What we use:** an analytic 1-D precedent for exact expectations of a step-wise price, and a derivative in the forecast mean (Eq. 20), which is the bias parameter in our terms.
- **What it doesn't do:** one normal law; sd changed only across three cases (Sec. 4.1.5); no Monte Carlo check; single scalar load.
- **Claim check:** supported. "A single normal distribution does not fit well the actual distribution of probabilistic LMP."

### sundar2019 — Sundar, Nagarajan, Roald, Misra, Bent, Bienstock, chance-constrained unit commitment with N-1 security and wind uncertainty, IEEE TCNS 6(3) (2019), doi:10.1109/TCNS.2019.2919210 (arXiv:1703.05206)
- **Key results:** Gaussian wind deviations, SOC chance constraints with targets 1% (generators) and 10% (lines). Out of sample on 1000 draws from each family, mean and sd matched to the fitted normal (Table III, p. 9), maximum violation (%): Laplace 0.0052 / 0.0910, logistic 0.0015 / 0.0732, Weibull k = 1.2 0.0212 / 0.2531, k = 2 0.0181 / 0.1999 (generators / lines).
- **What we use:** an out-of-sample family test with matched first two moments.
- **What it doesn't do:** no mean error and no skewed family; violations stay far below target, and the in-sample Gaussian rate is not reported. 1000 draws, no standard errors.
- **Claim check:** partly supported. Violations change across families, but the size of the change is not shown to matter.

### muhlpfordt2019 — Mühlpfordt, Roald, Hagenmeyer, Faulwasser, Misra, chance-constrained AC optimal power flow: a polynomial chaos approach, IEEE TPWRS 34(6) (2019), doi:10.1109/TPWRS.2019.2918363 (arXiv:1903.11337)
- **Key results:** moment-based chance constraints with λ_Φ(ε) = Φ⁻¹(1 − ε) used as a heuristic for non-Gaussian outputs (Sec. IV, pp. 5–6). Out of sample on 10,000 draws (Sec. V-C, pp. 8–9, Table VI): with sd scaled to 0.5 s, s, 1.5 s, AC power-flow error stays near 1E-6 but constraint satisfaction falls as s grows (above 95% at 0.5 s); with uniform or Beta(3,3) at matched moments, the 0.85 target is met only when the true and modelled laws coincide.
- **What we use:** a family-versus-sd comparison on constraint satisfaction.
- **What it doesn't do:** the mean is not perturbed; effects are read from figures; sd changes of ±50%.
- **Claim check:** partly supported. "More sensitive to the family than to the parameters" refers to AC power-flow accuracy; violation probability is sensitive to the sd.

### gonzalez-castellanos2021 — Gonzalez-Castellanos, Hinneck, Mieth, Pozo, Dvorkin, electricity and reserve pricing in chance-constrained electricity markets with asymmetric balancing reserve policies, arXiv:2106.05999 (2021)
- **Key results:** errors split into one-sided parts with E[ω⁺] = −E[ω⁻] = μ_u; any systematic error is assumed corrected so the imbalance is zero-mean (Eqs. 1–3). Chebyshev tightening √((1 − ε)/ε) ≈ 9.95 at 1 − ε = 0.99. Asymmetric balancing prices carry a term in μ_u (Eqs. 10b–10c, 16d–16e). Up to 9% lower consumer payments under asymmetric node-to-node policy (Table IV, Fig. 4). IEEE 118-bus, 11 wind farms, ENTSO-E 2020 sds.
- **What we use:** price formulas in which a one-sided error mean enters; Fig. 1 shows a strongly skewed Italian wind node.
- **What it doesn't do:** the error is zero-mean by assumption; no wrong-distribution test; skew comes from truncation, not from fitted skewness.
- **Claim check:** partly supported. Skew motivates the model; bias is only a remark.

### zhang2013 — Zhang, Sun, Gao, Lin, Cheng, a versatile probability distribution model for wind power forecast errors and its application in economic dispatch, IEEE TPWRS 28(3), 3114–3125 (2013), doi:10.1109/TPWRS.2013.2249596
- **Key results:** versatile, Gaussian and Beta laws fitted per forecast bin (25 bins) to one 150 MW farm's 2008 data; CDF RMSE "much smaller" for versatile (Table II, p. 3118, numbers not extracted). Dispatch with versatile is "almost the same" as with the empirical law; Gaussian and Beta schedules "have errors" (Figs. 4–5). At forecast 0.2 p.u. versatile saves $1.04 per 10-min interval over Gaussian (p. 3121).
- **What we use:** an example of the family changing a dispatch.
- **What it doesn't do:** one cost number at one forecast level; the benchmark is the in-sample histogram; no parameter perturbation; no network.
- **Claim check:** partly supported. Family changes dispatch, but cost evidence is one number.

### bruninx2014 — Bruninx, Delarue, a statistical description of the error on wind power forecasts for probabilistic reserve sizing, IEEE TSTE 5(3), 995–1001 (2014), doi:10.1109/TSTE.2014.2320193
- **Key results:** Belgian wind errors in 40 bins: bias per bin −0.0388 to 0.0448 p.u. (average 0.0034), kurtosis 2.6257 to 16.5707; fitted stable α 1.012 to 2, average 1.638 (p. 999). Reserves sized as quantiles at a design reliability; on 58,407 samples the Gaussian meets the design level only at about 60% and below, the stable law at higher levels (Table I, p. 1001).
- **What we use:** evidence of nonzero bias and heavy tails in day-ahead wind errors; Gaussian reserve quantiles under-cover.
- **What it doesn't do:** no reserve MW or cost by family in the text; reliability checked on the fitting data; even the stable fit misses the 99th percentile.
- **Claim check:** partly supported. Supported as a reliability shortfall, not as a change in reserve size or cost.

### hou2020 — Hou, Roald, chance constraint tuning for optimal power flow, PMAPS 2020, doi:10.1109/PMAPS47429.2020.9183552 (arXiv:2005.13428)
- **Key results:** replace Φ⁻¹(1 − ε) by a safety parameter s (Eq. 9), tuned by bisection on sampled violation frequency (Eqs. 10–13). RTS-96 24-bus, 20 replications, 10,000 tuning and 100,000 test samples (Table I): non-Gaussian data give s = 1.3376 / 1.6677 / 2.2844 against Gaussian 1.2816 / 1.6449 / 2.3263 at ε = 0.10 / 0.05 / 0.01, with test violation 0.1007 / 0.0495 / 0.0095.
- **What we use:** sampled violation frequency as the measure of a wrong family.
- **What it doesn't do:** the untuned Gaussian s is never run on the non-Gaussian data, so the size of the error is not stated; zero mean; no standard errors.
- **Claim check:** partly supported. It corrects the safety parameter; the effect of the wrong assumption is only implied by the s values.

### mieth2018 — Mieth, Dvorkin, data-driven distributionally robust optimal power flow for distribution systems, IEEE Control Syst. Lett. 2(3) (2018), doi:10.1109/LCSYS.2018.2836870 (arXiv:1803.04912)
- **Key results:** zero-mean Gaussian net-load errors; variance from N = 100 samples with a chi-square interval (Eq. 20); worst-case variance in cost and chance constraints (Eq. 22). Out of sample, the true variance is moved by 0.2δ, 0.5δ, 0.8δ toward the interval's upper end (Fig. 5, p. 4), 750 samples each. The plain chance-constrained OPF violates its limit in all cases except when the variance is right; violations about 2.0–4.0% at target 3% and 3.5–6.0% at target 5% (read from Fig. 6).
- **What we use:** violation frequency against the size of a variance error.
- **What it doesn't do:** the mean is fixed at zero; the true law is always Gaussian; three variance points; synthetic data; no standard errors.
- **Claim check:** supported, with the true law moved only in variance.

### xie2020 — Xie, Yi, Zhou, Wang, data-driven stochastic optimization for power grids scheduling under high wind penetration, Energy Systems 14(1) (2021), doi:10.1007/s12667-021-00486-0 (arXiv:2002.00275)
- **Key results:** scenarios drawn from the posterior predictive N(x̄, (1 + 1/m)φ²) instead of the plug-in N(x̄, φ²), with the mean estimated from m days and φ known (Sec. 5.1.1, p. 14). 6-bus, m = 1: savings 8.8% / 14.1% / 15.4% for φ = 5 / 10 / 20% of μ (Table 6). 118-bus: 8.22–20.59% at m = 1, 1.26–12.36% at m = 5, 0.11–2.60% at m = 10 (Table 9, p. 20). Shedding at $3500/MWh.
- **What we use:** a cost effect of estimation error in the mean, shrinking as history grows.
- **What it doesn't do:** no distribution of the outcome over parameter draws; normal with known φ; loads deterministic; no standard errors.
- **Claim check:** supported.

### ranaweera1997 — Ranaweera, Karady, Farmer, economic impact analysis of load forecasting, IEEE TPWRS 12(3), 1388–1392 (1997), doi:10.1109/59.630486
- **Key results:** forecast = actual + R(0, σ), R Normal or Uniform, σ = 1, 2, 3, 5% of hourly load (p. 1388, Sec. 3.1 p. 1390). UC scheduled on the forecast, dispatched against the actual load, generic 20-unit system with Arizona loads; outcome is cost with forecast UC minus cost with actual-load UC. Summer month: cutting σ from 5% to 1% saves about 0.3% of operating cost (p. 1390; optimal cost $4.4e6 summer, $2.68e6 winter). The impact is Normal; about 500 samples per month suffice. Yearly impact rises slowly with σ and then sharply past a break point (Fig. 5).
- **What we use:** an early cost-versus-error-sd study with Monte Carlo.
- **What it doesn't do:** "the mean value of this distribution is zero" (p. 1388), so no bias; no heavy tails or fitted family; cost only, no prices. Table 2 values are not recoverable from the text; no standard errors reported.
- **Claim check:** partly supported. Cost against error sd is estimated by simulation; the family comparison is Normal against Uniform only.

### douglas1998 — Douglas, Breipohl, Lee, Adapa, risk due to load forecast uncertainty in short term power system planning, IEEE TPWRS 13(4), 1493–1499 (1998), doi:10.1109/59.736296
- **Key results:** hourly load Normal with Bayesian forecast mean and sd (Sec. III B, p. 1496), cut into three strata with probabilities 0.2, 0.6, 0.2 (low, medium, high = f − 1.39 s, f, f + 1.39 s, eq. 4). The expected cost of uncertainty is the best fixed commitment's expected cost minus the clairvoyant expected cost (eqs. 5–7, p. 1497), an upper bound; the true value is about 15% lower and under 1% of production cost (p. 1498). A price adder follows from it (eq. 8, 30% margin). Temperature-forecast sd grows with lead time in winter and flattens after day 2–3 in other seasons (Figs. 2–5). Results are in Figs. 10–13 only, in $/MWh against lead time.
- **What we use:** a load-error distribution carried to a cost risk measure in $/MWh; temperature uncertainty as a source of load error.
- **What it doesn't do:** no wrong or alternative distributions; only the sd moves, through lead time and season. Nine simulations per horizon, no sampling error, no market prices.
- **Claim check:** partly supported. It propagates a Bayesian Normal load forecast to cost risk; it does not compare distributions.

### billinton2008 — Billinton, Huang, effects of load forecast uncertainty on bulk electric system reliability evaluation, IEEE TPWRS 23(2), 418–425 (2008), doi:10.1109/TPWRS.2008.920078
- **Key results:** Normal peak-load error, mean the forecast, sd 0, 5, 10% (Sec. II, pp. 418–419), sampled by a tabulated inverse CDF with M = 500 intervals; bus correlation by Cholesky. RBTS, 20,000 simulated years (generation only, HLI) and 8000 (composite, HLII). Zero-loss-of-load years: 62.15%, 57.63%, 55.67% at sd 0, 5, 10% (p. 420). The sd 10% case raises indices over 150% (HLI) and 50–100% (HLII) (p. 420). Largest ENS 1860, 2160, 10,920 MWh/yr at sd 0, 5, 10% (p. 421). Fully correlated buses give the largest indices (Table VII, p. 424).
- **What we use:** shedding (loss of load) as a function of the error sd; Normal is "the most common practice" because data are too scarce to fit (p. 418).
- **What it doesn't do:** annual peak planning, not day-ahead; the mean is the forecast, so no bias; no other family; no prices. No standard errors; most table values are not in the text.
- **Claim check:** partly supported. Normal only, indices grow with sd; the load is a discretised Normal (M = 500), and bus correlation is also varied.

### mcgarrigle2015 — Mc Garrigle, Leahy, quantifying the value of improved wind energy forecasts in a pool-based electricity market, Renewable Energy 80, 517–524 (2015), doi:10.1016/j.renene.2015.02.023
- **Key results:** ARMA errors X(t) = aX(t−1) + Z(t) + bZ(t−1), Z Normal, a = 0.99, b = −0.1 (Eq. 4, p. 520); only the noise sd s_z is varied (0.390 to 2.695 for MAE 2 to 10%). Errors are added to actual wind, clipped to 0–100% capacity, and the median forecast is rescaled to hit the MAE and the actual annual capacity factor (p. 521), so the annual mean error is forced to zero. Stochastic scheduling uses five empirical quantiles (5, 27.4, 50, 72.6, 95%). MAE 8% to 4%: total cost 1.64% lower (deterministic), 0.50% (stochastic), about EUR 4.5 m and EUR 1.2 m per year per MAE point (p. 523); curtailment 8% to 7.25%; OCGT generation down 23% (deterministic) and 8% (stochastic). Stochastic over deterministic at today's accuracy saves 2.46%. Ten runs per level.
- **What we use:** a study that scales error size and measures a market outcome, with a non-Gaussian-aware stochastic scheduler.
- **What it doesn't do:** no bias, skew or tail variation; the stochastic UC is told the true quantiles, so no misspecification; no standard errors beyond total cost.
- **Claim check:** not supported for prices. It reports cost, curtailment, dispatch and OCGT starts, no LMPs. The introduction (p. 518) cites Higgins et al. 2014 (its ref. [28]) for scaling errors and market prices; not read.

### wang2016 — Wang, Brancucci Martinez-Anido, Wu, Florita, Hodge, quantifying the economic and grid reliability impacts of improved wind power forecasting, IEEE TSTE 7(4), 1525–1537 (2016), doi:10.1109/TSTE.2016.2560628
- **Key results:** PLEXOS day-ahead UC, 4-hour-ahead UC and real-time dispatch for a year on a modified IEEE 118-bus system with CAISO, ISO-NE and MISO mixes, 15 wind penetrations (5.87–51.64%), forecasts improved by 20–100% (270 runs). The forecast is moved toward the actual "in the fashion of uniform improvements" (Sec. II, p. 1526); no formula is given. Cost reduction (Table VI, p. 1531): CAISO #14 (about 40% wind) 1.40% at 20% improvement, 5.84% at 100%; MISO #15 0.94% to 4.33%; ISO-NE #15 0.50% to 2.25%. At low penetration 0.05–0.80% and non-monotone, within the 0.1% MIP gap. Cost reduction per MWh of wind 0.03–3.56 $/MWh (Table VII). One-week FESTIV run (CAISO #14), 40% improvement: CPS2 violations 52 to 43 (Table XV).
- **What we use:** a cost-versus-forecast-quality study across penetration levels.
- **What it doesn't do:** RMSE is the only error statistic; the text does not say which moments change or whether bias is kept. LMPs are shown only to validate PLEXOS against FESTIV on one day. One simulated year per case, no standard errors. Isolated system, so savings are likely overstated.
- **Claim check:** partly supported. Cite as "forecast quality improved by set percentages"; do not call it error-sd scaling or say bias is held fixed.

## Fifteen method papers (read 2026-11-23)

Read in full by summary agents. Summaries are in `references/summaries/{sun2011,glynn1990,hesterberg1995,flanders1973,hong2010,uryasev1994,vehtari2024,stock1998,patton2011,fayherriot1979,cheng2004,chetty2014,pesaran2007,lang2020}.md`; each ends with a claim check against the reason we listed the paper (`lit_shortlist.md`).

### What this means for our questions

| Paper | Method | What we cite it for | Limit for our use |
|---|---|---|---|
| sun2011 | nested simulation for the variance of a conditional expectation | unbiased ANOVA estimator (Eqs. 8–9) and optimal inner size n* (Eq. 12) | our R* omits the +1 and the kurtosis term of n* |
| glynn1990 | likelihood-ratio (score) gradient | standard exposition, Eqs. 3.1–3.7 | not the origin; credits Rubinstein 1986 and Reiman–Weiss 1989 |
| hesterberg1995 | defensive mixture importance sampling | weight bound W ≤ 1/λ (Eq. 6.2) | recommends integration or regression estimates, not the plain ratio estimate |
| flanders1973 | differentiation under the integral with moving boundaries | plane and space rules (3.3), (4.1), general (7.2) | smooth boundaries; corners not treated |
| hong2010 | probability sensitivity as a conditional expectation on the boundary | representation p_y' = −f(y, θ) E[L' \| L = y] (Eqs. 1–2) | the estimator needs a nonzero pathwise L', which is zero a.e. for LMPs |
| uryasev1994 | derivative of a probability over a set given by k inequalities | Theorem 3.1 (eq. 54, p. 216): volume term minus facet surface integrals, corners allowed | bounded set (A2) and linearly independent active gradients (A7); price regions are unbounded; expectations of prices are our inference |
| vehtari2024 | Pareto-smoothed importance sampling | k̂ thresholds 0.7 and min(1 − 1/log10 S, 0.7) | does not state that ESS can look healthy while the estimate is wrong |
| stock1998 | median-unbiased estimation of a small parameter variance | pile-up at zero (Table 1) | median-unbiased removes the bias, not the zeros |
| patton2011 | loss functions robust to a noisy volatility proxy | ranking under MSE and QLIKE (Prop. 1) | no formula for correcting MSE levels for proxy noise; points to Andersen, Bollerslev and Meddahi (2005), unread |
| fayherriot1979 | area-level model, between-area variance by a weighted moment equation | noise-corrected dispersion and truncation at zero | weighted (eq. 2.21), not literally "observed minus known variance"; cross-sectional |
| cheng2004 | delta-method, bootstrap and two-point input-uncertainty intervals | checked statement of V = gᵀVg (eq. 10) and its estimator (eq. 15) | credits the formula to Cheng and Holland 1997; smooth response, asymptotic in n |
| chetty2014 | drift of noisy yearly estimates from autocovariance by lag | noise only at lag 0, so drift is estimated without known sampling variances | stationarity (excludes a random walk); lag 0 not identified for one class per year |
| pesaran2007 | estimation window in the presence of a break | bias² plus variance trade-off over window length (eqs. 7–10); rolling-origin cross-validation | one abrupt break, not drift; exogenous regressors |
| lang2020 | time-adaptive training for non-homogeneous regression (EMOS) | long training with seasonal terms beats a 40-day sliding window | one short window length; temperature, not load or price errors |

### sun2011 — Sun, Apley, Staum, efficient nested simulation for estimating the variance of a conditional expectation, Operations Research 59(4), 998–1007 (2011), doi:10.1287/opre.1110.0932
- **Key results:** unbiased ANOVA estimator of the variance of a conditional mean from k outer and n inner draws (Eqs. 8–9). Optimal inner size n* = 1 + sqrt(2E[V²]/(σ_M⁴(κ_M − 1))) (Eq. 12, p. 1001), with V the inner variance, σ_M² the variance of the conditional mean and κ_M its kurtosis; asymptotics in Theorem 1 (p. 1002); pilot rule Eq. 15. Heavier-tailed conditional means give smaller n* (Fig. 2, κ = 3, 9, 251).
- **What we use:** the estimator and the optimal split for the delta band.
- **What it doesn't do:** outer sampling cost taken as zero; equal n for every outer draw.
- **Claim check:** partly supported. For a Gaussian conditional mean and constant inner variance n* = 1 + σ_Q²/σ_I² in our notation; our R* = σ_Q²/σ_I² lacks the +1 and the kurtosis term, so it is not new.

### glynn1990 — Glynn, likelihood ratio gradient estimation for stochastic systems, Communications of the ACM 33(10), 75–84 (1990), doi:10.1145/84537.84552
- **Key results:** α'(θ) = E[X'] + E[X H] with H the score when the support does not depend on θ (Eqs. 3.1–3.7, pp. 77–78); the zero-variance sampling density is proportional to |X f'| (Eq. 3.5); Markov-chain form Eq. 4.4.
- **What we use:** the score estimator for our parameter sensitivities, valid for piecewise-constant outputs.
- **What it doesn't do:** it is a standard exposition, not the origin; it credits Rubinstein (1986) and Reiman and Weiss (1989) "in less general settings".
- **Claim check:** partly supported. Cite as a standard reference alongside the earlier sources.

### hesterberg1995 — Hesterberg, weighted average importance sampling and defensive mixture distributions, Technometrics 37(2), 185–194 (1995), doi:10.1080/00401706.1995.10484303
- **Key results:** ratio estimate (Eq. 3.1); defensive mixture λf + (1 − λ)g (Eq. 6.1) bounds the weight by 1/λ (Eq. 6.2), so the variance is at most 1/λ times that of plain Monte Carlo (p. 189); λ between 0.1 and 0.5 suggested (Sec. 6.2). For small probabilities it recommends the integration estimate and otherwise the regression estimate; the ratio estimate can be worse (Sec. 5).
- **What we use:** the defensive mixture and its weight bound.
- **What it doesn't do:** gradient estimation.
- **Claim check:** supported, with the estimator recommendation above.

### flanders1973 — Flanders, differentiation under the integral sign, American Mathematical Monthly 80(6), 615–627 (1973), doi:10.1080/00029890.1973.11993339
- **Key results:** plane rule (3.3) and space rule (4.1), p. 620; general moving-domain rule (7.2), p. 624, in differential forms. Proofs are a "physicist's" argument for smooth moving boundaries.
- **What we use:** the flux (boundary) term in our derivative of a price-region probability.
- **What it doesn't do:** corners and non-smooth boundaries, which our polyhedral regions have.
- **Claim check:** supported.

### hong2010 — Hong, Liu, pathwise estimation of probability sensitivities through terminating or steady-state simulations, Operations Research 58(2), 357–370 (2010), doi:10.1287/opre.1090.0739
- **Key results:** p_y'(θ) = −f(y, θ) E[L'(θ) | L(θ) = y] (Eqs. 1–2, p. 359); kernel estimator M_n (Eqs. 5–6, p. 360) converging at best at rate n^{-2/5}; with importance sampling n^{-1/2} (Sec. 5).
- **What we use:** the boundary representation of a probability derivative, the indicator version of our flux.
- **What it doesn't do:** the estimator needs a nonzero pathwise derivative L'; LMPs have L' = 0 almost everywhere.
- **Claim check:** supported for the representation only.

### uryasev1994 — Uryas'ev, derivatives of probability functions and integrals over sets given by inequalities, J. Comput. Appl. Math. 56, 197–223 (1994), doi:10.1016/0377-0427(94)90388-3
- **Key results:** Theorem 3.1 (eq. (54), p. 216): for F(x) = ∫ over {y : f_i(x,y) ≤ 0, i = 1..k} of p(x,y) dy, ∇ₓF = ∫ ∇ₓp dy − Σᵢ ∫ over facet i of p ∇ₓfᵢ/‖∇_y fᵢ‖ dS, a volume term minus surface integrals over the facets. Corners are allowed (Example 2.2, rectangle, pp. 201–202). The volume-only alternative (Theorem 3.3, Corollary 3.4, p. 217) needs a full-row-rank gradient matrix, so k ≤ m.
- **What we use:** the formula for the derivative of a price-region probability when the error-model parameter moves the facets.
- **What it doesn't do:** conditions A1–A7 (p. 200) bind us: every constraint active (A1), bounded set (A2; our price regions are unbounded, so truncate or control the tails), C¹ density (A3–A5), linearly independent active gradients (A7; excludes degenerate vertices). It does not treat expectations of piecewise-constant prices; summing region derivatives with price weights is our inference.
- **Claim check:** supported for the boundary-flux part.

### vehtari2024 — Vehtari, Simpson, Gelman, Yao, Gabry, Pareto smoothed importance sampling, JMLR 25 (2024) (arXiv:1507.02646)
- **Key results:** Algorithm 1 threshold min(1 − 1/log10 S, 0.7), equal to 0.7 for S above 2000 (Sec. 3.1, p. 7); Eq. 13 gives 0.5, 0.67, 0.72, 0.75, 0.8 at S = 100, 1000, 4000, 10,000, 100,000; minimum sample size 10^{1/(1 − k)}. Example 2 (Sec. 3.3, Fig. 5, pp. 15–16) shows k̂ tracking ESS collapse.
- **What we use:** k̂ as the diagnostic beside ESS.
- **What it doesn't do:** it does not state that ESS can look healthy while the estimate is wrong; that is only illustrated.
- **Claim check:** partly supported. Thresholds confirmed.

### stock1998 — Stock, Watson, median unbiased estimation of coefficient variance in a time-varying parameter model, JASA 93(441), 349–358 (1998), doi:10.1080/01621459.1998.10474116
- **Key results:** pile-up at zero (Sec. 1, p. 350). Probability the estimate is 0 (Table 1, p. 353): at λ = 0, MPLE .96, MMLE .66, median-unbiased .50; at λ = 5, .65, .35, about .24–.26. Median-unbiased estimator Eq. 10 with lookup Table 3 (p. 355); QLR statistic recommended (Sec. 5).
- **What we use:** the pile-up explains zero drift estimates in our tracking fits.
- **What it doesn't do:** the median-unbiased estimator still returns zero half the time at λ = 0.
- **Claim check:** supported.

### patton2011 — Patton, volatility forecast comparison using imperfect volatility proxies, Journal of Econometrics 160(1) (2011), doi:10.1016/j.jeconom.2010.03.034
- **Key results:** read from the published in-press copy, which has running page headers, so the page numbers below are our reading of them and may be off. Definition 1: a loss is robust if the ranking of two forecasts by expected loss is the same under the true variance and under any conditionally unbiased proxy. Assumptions A1–A5 (pp. 5–6). Of nine common losses only MSE (eq. 5) and QLIKE (eq. 6) qualify (Sec. 2). Prop. 1 (eq. 23, p. 6): under A1–A5, a loss is robust iff L(σ̂², h) = C̃(h) + B(σ̂²) + C(h)(σ̂² − h) with C strictly decreasing. Prop. 2: MSE is the only robust loss depending only on σ̂² − h, QLIKE the only one depending only on σ̂²/h. Prop. 3: homogeneous losses are invariant to rescaling the data. Prop. 4: the family indexed by b, with b = 0 MSE and b = −2 QLIKE.
- **What we use:** ranking forecasts by MSE against a noisy proxy.
- **What it doesn't do:** no formula for correcting MSE levels for proxy noise. It says the level of expected loss with a proxy "will be larger" than with the true variance (Sec. 2, p. 3) and refers to Andersen, Bollerslev and Meddahi (2005, Econometrica 73(1), 279–296) for a method to estimate the distortion; not read. The identity E[(σ̂² − h)²] = E[(σ² − h)²] + Var(σ̂² − σ²) under A1 is not stated (our inference). The target must be a positive variance (A2); extension to targets on the whole real line is said to be easy but not done, and our parameters such as bias live on the real line.
- **Differences from the 2005 draft, which this entry replaces:** proposition numbering changed (old Prop. 1, eq. 24, is now Prop. 1, eq. 23, now with proofs in the appendix); old Prop. 2 is replaced by Props. 2–4; the tests of equal predictive ability are absent; nine common losses, not eight.
- **Claim check:** partly supported. Ranking supported; our noise-subtraction step is not, with the pointer above.

### fayherriot1979 — Fay, Herriot, estimates of income for small places: an application of James–Stein procedures to census data, JASA 74(366), 269–277 (1979), doi:10.1080/01621459.1979.10482505
- **Key results:** Y_i ~ N(θ_i, D_i) with D_i known and θ_i ~ N(X_iβ, A), A unknown (p. 271). Moment identity E[Σ(Y_i − Y_i*)²/(A + D_i)] = k − p (eq. 2.20, p. 272), turned into the estimating equation Σ(Y_i − Y_i*)²/(A* + D_i) = k − p (eq. 2.21, p. 272), solved with the weighted regression (eq. 2.19). A* = 0 "when no positive solution could be found" (p. 272). Shrinkage estimator eq. 2.22. Newton iteration in Appendix A1 (p. 276); a maximum-likelihood alternative in A2, not preferred.
- **What we use:** the principle that observed dispersion minus known sampling variance estimates the true dispersion, and truncation at zero (matches the pile-up of drift estimates at zero).
- **What it doesn't do:** it is a weighted moment equation, not literally "observed variance minus known variance". With equal D_i and no regressors it reduces to A* = Σ(Y_i − Ȳ)²/(k − 1) − D (our inference; the paper does not write this form). The bias of truncation is not discussed. Cross-sectional, D_i treated as known although estimated, normal.
- **Claim check:** partly supported. Same moment principle as our noise-corrected MSE, not the same estimator (ours has differences in time, v_t + v_{t+1}, and local-level drift).

### cheng2004 — Cheng, Holland, calculation of confidence intervals for simulation output, ACM TOMACS 14(4), 344–362 (2004), doi:10.1145/1029174.1029176
- **Key results:** Var[y(u, θ̂)] = V_p + V_s + R′ with V_p = g(θ₀)ᵀ V(θ₀) g(θ₀) = O(n⁻¹) (eq. 10, p. 347) and V_s = τ₀²/m. Estimator σ̂_y = {ĝᵀV̂ĝ + t₀²}^{1/2} (eqs. 11, 15), with g by finite differences with common random numbers at p + 1 design points (eqs. 12–14). Also a two-point delta variant (eqs. 16–19), a parametric bootstrap (Sec. 3) and a direct two-point method (Sec. 4) that is conservative (intervals 5–6 times wider, 165 times less effort in example 2). Bootstrap and delta agree in the examples.
- **What we use:** a checked statement of the delta-method band and of the parameter/simulation variance split, the analogue of our outer/inner decomposition.
- **What it doesn't do:** it does not derive V = gᵀVg; it credits it to Cheng and Holland 1997 ("Cheng and Holland [1997] show that", p. 347) and the estimators to Cheng and Holland 1998. Needs smooth η(θ) and asymptotically normal θ̂; examples are queueing systems. Finite differences of piecewise-constant outputs need common random numbers.
- **Claim check:** supported, with the credit caveat. Cite with cheng1997 (unread); our score estimates could supply g (our inference).

### chetty2014 — Chetty, Friedman, Rockoff, measuring the impacts of teachers I: evaluating bias in teacher value-added estimates, American Economic Review 104(9), 2593–2632 (2014), doi:10.1257/aer.104.9.2593
- **Key results:** class-mean scores Ā_jt = μ_jt + noise, stationary with covariance σ_As depending only on the lag (Assumption 1, eq. 3, p. 2598; p. 2600). Optimal linear forecast μ̂_jt = ψ′Ā_j,−t with ψ = Σ_A⁻¹γ (eqs. 6–7, pp. 2600–2601). If the shocks are iid, noise enters only lag 0, so σ_μ = √σ_A0 where lag 0 is identified (middle school: 0.098 English, 0.134 math); with one class per year (elementary) lag 0 is not identified, so they bound σ_μ ≥ √σ_A1 (0.113, 0.149) or extrapolate the log autocovariances quadratically to lag 0 (0.124, 0.163) (pp. 2608–2609). Elementary math autocovariance falls from 0.022 at lag 1 to 0.013 at lag 7 and 0.012 at lag 10 (Fig. 1, Table 2, pp. 2609–2610); the decay lasts 5–7 years, then flattens.
- **What we use:** estimating drift from autocovariance at lags of at least one, as an alternative to subtracting known v_t + v_{t+1}; it needs no sampling variances.
- **What it doesn't do:** it does not test random-walk against mean-reverting drift; it reads decay then plateau as a permanent plus a transitory component. Stationarity excludes a random walk (our inference). Applied to first differences of a local-level series, lag 0 would be 2σ²_drift plus noise and lag 1 would be −v (our inference). Needs many teachers for replication; we have one series per parameter, so pooling across hours or ISOs. Fails if estimation errors are correlated across periods, as with overlapping windows (our inference). Autocovariances beyond lag 7 are noisy.
- **Claim check:** partly supported. Unrestricted drift estimated from autocovariance by lag is supported; the noise/drift split needs iid shocks, and lag 0 is not identified for elementary school.

### pesaran2007 — Pesaran, Timmermann, selection of estimation window in the presence of breaks, Journal of Econometrics 137(1), 134–161 (2007), doi:10.1016/j.jeconom.2006.03.010
- **Key results:** one break in the coefficients at T1, variance shifting from σ₁² to σ₂² (eq. 1, p. 134). Conditional MSFE(m | X_T) = σ₂²(1 + B_m + E_m), squared bias plus an efficiency term (eqs. 7–10, pp. 136–137); B_m − B_{m+1} ≥ 0 (eq. 14), so bias rises as the window starts earlier, and E_m falls when σ₁² ≤ σ₂² (eq. 13). Prop. 1 (p. 138): the optimal pre-break fraction is higher with a small mean break, a variance increase at the break, or a short post-break window. Cross-validation over the last ō observations, ω = 10% and ō = 25% of the sample (eqs. 19–21, pp. 141–142, 144); weighted and pooled window averages (eqs. 22–25, pp. 142–143). No break: expanding window best, cross-validation and pooling lose 2–3% (p. 146). Under large breaks the full-sample window is worst; pooling works best for small breaks (p. 155).
- **What we use:** the bias–variance structure for year-versus-month tracking windows; eq. 19 as a rolling-origin cross-validation template; window averaging (eq. 25) as a comparator.
- **What it doesn't do:** one abrupt break (a multiple-break extension in Sec. 3.6), not continuous drift; no local-level or drift-variance formula. Strictly exogenous regressors (eq. 4); quadratic loss; estimated breaks are noisy, so the trade-off estimator may not beat post-break-only data (p. 155). The trade-off estimator (eq. 18) and the Prop. 2 fraction are garbled in the text and were not used.
- **Claim check:** partly supported. Read "drift" as break size (our inference: drift variance plays the role of break size squared).

### lang2020 — Lang, Lerch, Mayr, Simon, Stauffer, Zeileis, remember the past: a comparison of time-adaptive training schemes for non-homogeneous regression, Nonlinear Processes in Geophysics 27, 23–34 (2020), doi:10.5194/npg-27-23-2020
- **Key results:** four schemes (Table 1, Fig. 2, p. 28): a 40-day sliding window; a regularised window (one BFGS step warm-started from the previous day); sliding window plus 81-day intervals centred on the same calendar day in up to 4 previous years; and a smooth model on all 4 training years with cyclic splines on day of year (eqs. 6–7, pp. 26–27). Scored by CRPS skill (Fig. 5, p. 32; boxplots over 5 stations, +12 to +72 h). One number: "overall improvement of about 3%–5% (in median)" for the multi-year schemes (Conclusion, p. 31); other sizes only from Fig. 5, which we did not view. The classical sliding window gives "very strong outliers and an unstable temporal evolution", especially in the scale parameter (Sec. 3.1, p. 29). Alpine stations in the data set with an EPS change: multi-year schemes no longer beat the reference (p. 29).
- **What we use:** evidence that long history with seasonal terms gives more stable scale and bias estimates than a short window; "reducing the variance … appears to be more important than reducing its bias" (abstract, p. 23).
- **What it doesn't do:** one short window length (40 d), not a range; Gaussian temperature post-processing with ensemble covariates, not load or price errors; the benefit is not uniform; no standard errors beyond boxplot spread; no drift variance.
- **Claim check:** partly supported. Long training with seasonal terms beats the 40-day window, with the caveats above.

## Two papers on stochastic spherical-radial rules (read 2026-11-03)

Read in full by a summary agent, the 1998 paper from page images (its PDF text has no digits or maths) and the 1999 paper from text extracted with `mutool`. Page numbers are the 1998 manuscript's (13 pages) and the 1999 journal's. Summaries are in `references/summaries/genz1998.md` and `genz1999.md`; text and page images are in `references/text/` (local, gitignored). Both are now in Zotero (keys genz1998, genz1999).

### What this means for our method

| Our question | Answer from the papers | Source |
|---|---|---|
| Direction grids in k dimensions | Degree 3: the 2k points ±e_j, or the 2(k+1) vertices ±v_j of a regular simplex, equal weights. Degree 5: simplex vertices plus normalised edge midpoints, (k+1)(k+2) points, two unequal weights; the vertex weight ∝ (7 − k) is negative for k > 7 (our inference from the formula). Degree 7: (k+1)(k²+8k+6)/3 points. So points grow as k, k², k³ for degree 3, 5, 7 | genz1998 pp. 5–6; genz1999 p. 74 |
| Random rotation | Any spherical rule under a uniform (Haar) random orthogonal Q is unbiased, and keeps its degree. Q is built from random reflectors in O(k³) flops, O(k²) normals | genz1998 p. 5, p. 11; genz1999 p. 76 |
| Radii | Not stratified or importance-sampled: a few random radii with interpolatory weights, so the radial rule is exact for polynomials of degree 2n + 1 in r. Degree 3: one radius ~ χ_{k+2} plus the centre point; degree 5: two linked radii from χ_{2k+7} and a Beta(k+2, 3/2) angle. Weights can be negative. Higher degrees: density conjectured, hard to sample | genz1998 Thm 1, Prop 1, pp. 3–5, 10; genz1999 p. 73 |
| Directions vs radii, error estimates | No variance formula or allocation advice. Error = standard error over independent rule applications; runs combined by inverse-variance weights | genz1998 p. 8; genz1999 pp. 76–77 |
| Does degree pay off? | Smooth test integrands only (k = 7, 8; 90–360). Degree 5 was no better than degree 3 for the nonlinear and posterior cases, and degree 5 needs 131,769 evaluations per rule at k = 180 | genz1998 pp. 11–12; genz1999 p. 78 |
| Student-t weight | Degree 3 needs ν > 2 (radius from a Beta transform); degree 5 needs ν > 4 and has no sampler | genz1998 pp. 8–9, 11 |

None of this covers piecewise-constant integrands, heavy-tailed radius proposals, or stratified or QMC direction designs. Our measurements (results/pjm5_sampling) differ from their degree-5 remark: in 3-D the 32-point degree-9 grid is 1.5–1.7× faster than the 12- and 20-point degree-5 grids for E and about 4× for ρ, at 8 radii per direction. Their high-dimensional rules are the candidate grids above 3-D; the point counts make degree 5 (k² points) affordable to k ≈ 30–50 and degree 7 only to k ≈ 10 (our inference).

### genz1998 — Genz, Monahan, stochastic integration rules for infinite regions, SIAM J. Sci. Comput. 19 (1998), doi:10.1137/S1064827595286803
- **Rules:** unbiased randomised product rules for ∫ w(‖x‖) f(x) dx over R^k, with normal or Student-t weight: a stochastic radial rule (random nodes, Lagrange-interpolatory weights, degree 2n + 1, Thm 1) times a Haar-rotated spherical rule (Thm 2: unbiased for any integrable f, exact to the lower degree).
- **Spherical rules (pp. 5–6):** ±z; ±e_j (2k); ±simplex vertices (2(k+1)); Mysovskikh's degree 5 (simplex vertices and edge midpoints, (k+1)(k+2)); Stroud's degree 5 with ±e_j and permutations of (1/√2, 1/√2, 0, …).
- **Radial rules (pp. 3–5):** unbiased node densities proved for n = 1, 2, conjectured beyond (extending Siegel & O'Brien).
- **Examples (pp. 11–12):** an 8-D smooth integrand, where degree 5 has σ about 100× below plain Monte Carlo at equal evaluations; a 7-D Bayesian posterior, about 4× more efficient than Monte Carlo, degree 5 no better than 3.
- **What it doesn't do:** discontinuous integrands, radial importance weighting, variance expressions, allocation between directions and radii.

### genz1999 — Genz, Monahan, stochastic algorithm for high-dimensional integrals over unbounded regions with Gaussian weight, J. Comput. Appl. Math. 112 (1999), doi:10.1016/S0377-0427(99)00214-9
- **Code:** RANRTH (Fortran), Gaussian weight, simplex-vertex spherical rules of degree 1, 3, 5, 7; evaluations per rule 2, 1 + 2(k+1), 1 + 2(k+1)(k+2), 1 + 2(k+1)(k²+8k+6)/3 (p. 75).
- **Random Q (p. 76):** random reflectors applied directly to the simplex matrix, O(k³) per rule; overhead per integrand value O(k²) at degree 3, O(k) at degree 5 and above.
- **Example (pp. 77–80):** a mortgage-backed-security integral at k = 90, 180, 360: far better than plain Monte Carlo and comparable to quasi-Monte Carlo; degree 5 no better than degree 3 in the nonlinear case.
- **Not reproduced:** the degree-7 and SR(5,5) weight formulas are garbled in the text extraction; read them from the PDF if needed.

### jones2003 — Jones, Faddy, a skew extension of the t-distribution, with applications, J. R. Stat. Soc. B 65(1), 159–174 (2003), doi:10.1111/1467-9868.00378 (read 2026-11-16)
The skew-t family our error models use. Full summary: `references/summaries/jones2003.md`; text: `references/text/jones2003.txt`.

| Topic | What the paper gives | Where |
|---|---|---|
| Density and Beta link | f(t; a, b) ∝ (1 + t/r)^{a+1/2} (1 − t/r)^{b+1/2}, r = √(a+b+t²); T = √(a+b)(2B − 1)/(2√(B(1−B))) with B ~ Beta(a, b); also from two χ² or one F variate | eq. 1–3, pp. 159–160 |
| CDF | F(t) = I_x(a, b), x = (1 + t/r)/2 (regularised incomplete beta) | p. 161 |
| Tails | left |t|^{−(2a+1)}, right t^{−(2b+1)}: tail indices 2a (left) and 2b (right), as in our (ν, g) map; a = b gives Student-t with 2a; a > b skews right | p. 163 |
| Moments | E T^r exists iff a, b > r/2; closed-form mean and E T² (Gamma functions); mode closed form | Result 1, eq. 5, p. 162 |
| Quantiles, sampling | No closed-form quantile; sampling by transforming Beta, χ² or F variates. Inverse-CDF sampling via the inverse incomplete beta (what we do) is not discussed | p. 160 |
| Inference | Reparameterisation p = 2/(a+b), q = (a−b)/√(ab(a+b)) makes the likelihood regular at the normal limit; likelihood unimodal in their trials; scores and information in App. B–C (garbled in the text, read the PDF) | eq. 7–8, pp. 163–164, 171–173 |
| Comparison | Azzalini skew-t: intractable CDF; Fernández–Steel two-piece: non-smooth at the mode | Section 5, pp. 169–170 |

What it doesn't do for us: no derivatives of the CDF or quantile in (a, b) at fixed t (we use finite differences), no fast quantile or tabulation, no copula or multivariate version with these marginals, no mean-0 sd-1 parameterisation.

### lambert2023 — Lambert, Hamrouche, de Vilmarest, frugal day-ahead forecasting of multiple local electricity loads by aggregating adaptive models, Sci. Rep. 13, 15784 (2023), doi:10.1038/s41598-023-42488-1 (read 2026-12-04)
Low value for us. Summary: `papers/Lambert2023_summary.md`.
- Key results: 1344 French substations (30-min, 2014 to 2021). Adaptive GAM + Kalman models fitted on about 78 substations are transferred to all by aggregation of experts and match fully individual models at far lower cost. Median NMAE 5.33% in 2021, worse in rural areas (Fig. 11, p. 13).
- What we use: only the loose fact that local loads are much noisier than aggregates, as motivation for a bus-specific share.
- What they don't do: no zone-to-node spread, no cross-node error correlation or distance decay, no idiosyncratic share, no check against aggregate or zone errors. Spatial content is nearest-weather-station pairing and an NMAE map.

### owen2019 — Owen, Maximov, Chertkov, Importance sampling the union of rare events with an application to power systems analysis, Electron. J. Stat. 13(1), 231–254 (2019), doi:10.1214/18-EJS1527
Summary: papers/owen2019_summary.md (read through p. 20; the Lemma 1 and Thm 2 proofs were not read).
- **Key results:** ALOE picks one failure event j with probability P_j / mubar, samples x conditional on it, and estimates mu = (mubar/n) sum_i 1/S(x_i), where S counts the events occurring at x_i (Eqs 4–5, p. 235). Var ≤ mu(mubar − mu)/n, so the relative error stays bounded as mu → 0 (Thm 1, Eq 7). This needs exact P_j and exact conditional sampling, which Gaussian injections with linear constraints provide. On the Polish winter peak grid (2383 buses, J = 5772 constraints) it reaches mu = 3.7e-23 with se/muhat = 0.0024 at n = 1e4 (Table 2, p. 246).
- **What we use:** the closest prior work to our shedding sampler. One mixture component per failure event and the balance-heuristic denominator (Eq 4) are already in ALOE.
- **What it doesn't do:** no defensive component, no heavy-tailed or skewed errors, no components placed by a scan, no price (LMP) events from an OPF, no parameter uncertainty or outer loop. It is Gaussian and DC with fixed linear constraints.

## Twenty-nine papers for the introduction (read 2026-12-11)

Summaries are in `references/summaries/<file>.md`. "Statement n" refers to the six statements at the top of the introduction in `notes/paper_outline.tex`. li2007a, khanpourCongestionStructureExceedance2026, narayan2011 and patton2011 already have entries above; their new summaries add page and equation pointers only.

### stott2009 — Stott, Jardim, Alsaç, DC power flow revisited, IEEE TPWRS 2009
Summary: `references/summaries/stott2009.md`.
- **Key results:** DC power flow accuracy "varies enormously" across systems, loadings and elements; no ranking of DC models is possible (Sec. X-A, p. 1295).
- **What we use:** background for the DC model choice (method). Not under any statement.

### wheelerCongestionPriceUncertainty2026 — Wheeler, Chevalier, Pandey, congestion price uncertainty from interconnection queue by Monte Carlo sampling (2026)
Summary: `references/summaries/wheelerCongestionPriceUncertainty2026.md`.
- **Key results:** price standard errors fall as 1/sqrt(N), from 10 to 10,240 samples; at 10,240 samples, se of $100/MWh threshold probabilities below 1% (Sec. III.B).
- **What we use:** statements 3 and 6.

### zhou2010 — Zhou, Tesfatsion, Liu, global sensitivity analysis for short-term prediction of system variables (2010)
Summary: `references/summaries/zhou2010.md`.
- **Key results:** under a regularity condition, each system pattern has one sensitivity matrix J_s and system variables are affine in load within it; nine patterns on the 5-bus AMES case from 365 days.
- **What we use:** statement 2 (price regions).

### zhou2011 — Zhou, Tesfatsion, Liu, short-term congestion forecasting in wholesale power markets, IEEE TPWRS 2011
Summary: `references/summaries/zhou2011.md`.
- **Key results:** load space is covered by convex polytopes, one per pattern (Prop. 1, p. 2187); QuickHull regions and point-inclusion probabilities give congestion forecasts (pp. 2190–2191); the actual pattern is always among the four most probable (Table III, p. 2192).
- **What we use:** statements 2 and 6.

### zaffran2022 — Zaffran et al., adaptive conformal predictions for time series, ICML 2022
Summary: `references/summaries/zaffran2022.md`.
- **Key results:** ACI update alpha_{t+1} = alpha_t + gamma(alpha − 1{miss}) (eq. 2); AR(1) toy coverage 72.6% at gamma = 0, about 90% at gamma = 0.01 (Sec. 2, Fig. 1).
- **What we use:** bottom list (adaptive intervals, method).

### oconnor2026 — O'Connor et al., the evolution of probabilistic price forecasting techniques: a review, Energies 19(8) 1929 (2026), doi:10.3390/en19081929
Summary: `references/summaries/oconnor2026.md`. Bib key oconnor2026a has the same title and DOI; likely a Zotero duplicate.
- **Key results:** quantile price forecasts used with MILP battery trading (p. 18); Bayesian and Monte Carlo methods give full predictive distributions but are costly (Sec. 4.2.1, p. 26).
- **What we use:** statement 6.

### oconnor2025 — O'Connor et al., probabilistic price forecasting and battery trading (2025)
Summary: `references/summaries/oconnor2025.md`.
- **Key results:** battery trading profit depends on the probabilistic method: BM average profit QR 9,873 against SCP 4,952 (Table 6, p. 11); Winkler scores differ much less (Tables 2–5).
- **What we use:** statement 6 (interval quality and trading value differ).

### pinson2009 — Pinson, Madsen, Nielsen, Papaefthymiou, Klöckl, from probabilistic forecasts to statistical scenarios of short-term wind power production, Wind Energy 12(1), 51–62 (2009), doi:10.1002/we.284
Summary: `papers/pinson_2009_scenarios_summary.md`.
- **Key results:** per-horizon quantile forecasts are mapped to N(0,1) by the probability integral transform and probit. The joint error is then multivariate Gaussian with one K×K covariance (eqs. 6, 8–9, p. 6). The covariance is a sample estimate updated recursively with exponential forgetting, lambda = 0.995, set by hand. There is no AR or decay form.
- **Validation:** moments and PIT histograms of the marginals. Joint paths are not checked.
- **What we use:** the standard practice for dependence across hours (a Gaussian copula); we use an AR(1) within a block instead.
- **What they don't do:** the covariance is used as a point estimate and its estimation uncertainty is not propagated (reader's interpretation).

### hirsch2026 — Hirsch, Ziel, probabilistic forecasting for day-ahead electricity prices, battery trading strategies and the economic evaluation of predictive accuracy, arXiv:2604.19580 (April 2026)
- **Key results:** German day-ahead prices, 2018-12-27 to 2023-12-31. A Gaussian copula across 24 hours with three variants: independent (IND), empirical correlation (DEP), and one correlation per weekday (DWD). Remark 1 (p. 6): a quantile based trading rule ignores dependence across hours.
- Battery model: 10 MWh, efficiency 0.952, 1, 2 or 4 h, 1–2 cycles per day. Scenarios feed a stochastic program (MILP with HiGHS, and DP) that maximises expected profit or CVaR.
- Risk neutral optimal bids depend only on the means (p. 19). Dependence matters more for CVaR and for batteries of 4 h or more (pp. 20–21). A simplified one pair DP overstates the value of modelling dependence (p. 23). Scores and decision quality disagree (p. 26).
- **What we use:** joint multi hour scenarios are the expected input for storage decisions; risk neutral value depends only on means.
- **What they don't do:** parameter uncertainty. Footnote 2 (p. 8) says the bids are random because they depend on learned parameters, but treats them as deterministic. Remark 2 (p. 9) leaves the distribution of optimal bids to future work, citing Kan and Zhou (2007) on portfolio parameter uncertainty.

### nikseresht2026 — Nikseresht, physics informed fractional load forecasting with memory aware break detection for reserve scheduling, arXiv:2611.19970 (15 November 2026)
- **Key results:** a joint predictive law for hourly day-ahead load errors, used to size the energy headroom of pumped storage. Data: ISO-NE (GEFCom2017, Northfield Mountain 2015–16) and PJM (Bath County 2019–21). The errors are residuals of the author's own model, not ISO forecasts.
- Dependence is measured by the inflation factor sqrt(V24/V24_ind) of the daily error sum: 3.36 for ISO-NE and 3.85 for PJM (p. 5). Long memory parameter d = 0.10 and 0.20.
- Energy violations: joint model 4.1% and 8.5% of days, diagonal model 36.7% and 57.5% (Table VI, p. 9). Power violations are about 5–6% either way.
- **What we use:** a storage sizing example where ignoring dependence across hours changes the answer a lot.
- **What they don't do:** parameters are point estimates used as known (pp. 4–5).
- **Flags (reader's):** Gaussian chance constraints; an assumed penalty ($1000/MWh) and storage price; the predicted failure rate of 56% and 61% in Section V differs from Table VI.

### morgan2016 — Morgan, Titman, Worthington, Nelson, input uncertainty quantification for simulation models with piecewise constant non stationary Poisson arrival processes, 2016 Winter Simulation Conference, doi:10.1109/WSC.2016.7822104
- **Key results:** each interval has its own arrival rate, estimated by maximum likelihood from counts. Intervals come from change point analysis (96 fifteen minute intervals merged to 8); change point uncertainty is ignored.
- The interval estimates are independent by construction ("Observed arrival counts in each interval are independent implying no dependence", p. 6), so the variance matrix is diagonal. This is not tested.
- Input uncertainty variance Var[E(Y | lambda_hat, theta_hat)] is estimated by the delta method with a gradient from an internal regression, or by a mean variance metamodel on bootstrap runs.
- Outputs aggregate several intervals, so the total input uncertainty is the sum of per interval contributions. One interval can dominate (call centre interval 6, Table 3, p. 11). Cross interval covariance is not studied.
- **What we use:** the closest analogue to per block parameters with nested input uncertainty.
- **Difference (reader's):** their interval estimates are independent by construction; our block fits use the same days and may be correlated.

### guo2018a — Guo, Baker, Dall'Anese, Hu, Summers, data-based distributionally robust stochastic OPF, Part II: case studies, arXiv:1804.06384
Summary: `references/summaries/guo2019b.md`.
- **Key results:** larger Wasserstein balls raise cost and lower voltage-violation CVaR with 30 samples (Sec. II-B); DC OPF with 1000 MC scenarios (Sec. III).
- **What we use:** bottom list (robust OPF, discussion).

### mieth2020risk — Mieth, Kim, Dvorkin, risk- and variance-aware electricity pricing, arXiv:1910.05409
Summary: `references/summaries/mieth2020risk.md`.
- **Key results:** energy prices under generation chance constraints do not depend explicitly on risk parameters (Prop. 1); the balancing price does (Prop. 2); variance penalties add terms (Props. 3–4).
- **What we use:** bottom list (discussion).

### mieth2020distribution — Mieth, Dvorkin, distribution electricity pricing under uncertainty (2020)
Summary: `references/summaries/mieth2020distribution.md`.
- **Key results:** net demand error with mean 0 and covariance Sigma; normal quantile Phi^{-1}(1 − eps) (Sec. II-A, II-C, eq. 6); prices form a competitive equilibrium (Thm. 1).
- **What we use:** statement 1.

### dudek2026 — Dudek et al., review of probabilistic forecast evaluation for energy (2026)
Summary: `references/summaries/dudek2026.md`. The two PDFs are identical.
- **Key results:** better CRPS, pinball or interval score "does not automatically imply higher trading profit or lower operational risk" (Sec. 7.5, pp. 22–23); decision-oriented evaluation needed for storage and trading (Sec. 6.7).
- **What we use:** statement 6.

### hong2016_GEF_competition — Hong et al., GEFCom2014, Int. J. Forecasting 2016
Summary: `references/summaries/hong2016_GEF_competition.md`.
- **Key results:** 581 contestants; pinball loss over percentiles 1 to 99 (p. 900); price track forecasts 24-hour zonal LMP distributions (pp. 904–905).
- **What we use:** statement 6.

### taylor2007 — Taylor, short-term forecasting of European electricity demand (2007)
Summary: `references/summaries/taylor2007.md`.
- **Key results:** double seasonal Holt–Winters best on 10 series; 20-week estimation window, not varied (pp. 2213–2219).
- **What we use:** bottom list (reviews).

### fan2012 — Fan, Hyndman, short-term load forecasting based on a semi-parametric additive model, IEEE TPWRS 2012
Summary: `references/summaries/fan2012.md`.
- **Key results:** normality of forecast errors rejected by Anderson–Darling and chi-square tests (p. 135); intervals by a modified bootstrap of residuals (pp. 136–137).
- **What we use:** statement 5.

### bentaieb2016 — Ben Taieb et al., forecasting uncertainty in electricity smart meter data by boosting additive quantile regression, IEEE TSG 2016
Summary: `references/summaries/bentaieb2016.md`.
- **Key results:** normal fits poorly for single meters but has better CRPS for sums of 1000 meters (pp. 2453–2454).
- **What we use:** statement 5.

### chertkov2011 — Chertkov, Pan, Stepanov, predicting failures in power grids: the case of static overloads, IEEE TSG 2011 (not in Zotero)
Summary: `references/summaries/chertkov2011.md`.
- **Key results:** most likely load-shedding configurations ("instantons") under independent Gaussian demand (eq. 8, p. 3); footnote 1 warns conclusions may depend on the Gaussian form.
- **What we use:** bottom list (discussion).

### dvorkin2020b — Dvorkin, producers estimating error statistics from their own samples (2020, not in Zotero)
Summary: `references/summaries/dvorkin2020b.md`.
- **Key results:** variance and range estimates differ between producers at small sample sizes (10 to 10^4, Fig. 4); ML-fitted beta errors improve reliability (Fig. 5).
- **What we use:** bottom list (discussion).

### khanpourCongestionStructureExceedance2026 — see khanpour2026 above
Summary: `references/summaries/khanpourCongestionStructureExceedance2026.md`. Used under statement 2 (Lemma 1, Cor. 1; 24 solves on the 300-bus case).

### diks2011 — Diks, Panchenko, van Dijk, likelihood-based scoring rules for comparing density forecasts in tails, J. Econometrics 2011
Summary: `references/summaries/diks2011.md`.
- **Key results:** the weighted log score is improper (eq. 4, Example 1); the conditional and censored likelihood scores are proper (eqs. 9, 11).
- **What we use:** bottom list (tail fit checks, method).

### gneiting2014 — Gneiting, Katzfuss, probabilistic forecasting, Annu. Rev. Stat. Appl. 2014
Summary: `references/summaries/gneiting2014.md`.
- **Key results:** maximise sharpness subject to calibration; proper scoring rules (Def. 4, p. 133); a "paradigm shift" to probabilistic forecasts, with renewable energy among applications (Sec. 1.1, p. 126).
- **What we use:** statement 1.

### hyndman2011 — Hyndman et al., optimal combination forecasts for hierarchical time series, CSDA 2011
Summary: `references/summaries/hyndman2011.md`.
- **Key results:** revised forecasts S P Y_hat are unbiased iff SPS = S (eq. 5); variance S P Sigma_h P' S' (eq. 6).
- **What we use:** bottom list (pooling across zones and buses).

### narayan2011 — see the entry above
Summary: `references/summaries/narayan2011.md`. Used under statement 4 (Def. 2.3, eq. 2.4, p. 145).

### patton2011 — see the entry above
Summary: `references/summaries/patton2011.md`. Not in Zotero; bottom list (forecast evaluation).

### creal2013 — Creal, Koopman, Lucas, generalized autoregressive score models, J. Appl. Econometrics 2013
Summary: `references/summaries/creal2013.md`.
- **Key results:** parameters updated by the scaled score (eqs. 2, 4–5); Gaussian case gives GARCH(1,1); Student-t updates react less to large errors (eq. 8).
- **What we use:** statement 5 (slowly varying parameters).

### rigby2005 — Rigby, Stasinopoulos, GAMLSS, J. R. Stat. Soc. C 2005
Summary: `references/summaries/rigby2005.md`.
- **Key results:** all distribution parameters modelled by regression (eq. 1, p. 509), fitted by penalised likelihood (eq. 5, p. 510).
- **What we use:** statement 5.

### gelman2006 — Gelman, prior distributions for variance parameters in hierarchical models, Bayesian Analysis 2006
Summary: `references/summaries/gelman2006.md`.
- **Key results:** half-t priors for group sd (p. 520); uniform prior on log sigma gives an improper posterior (pp. 520–521).
- **What we use:** bottom list (pooling and priors).

### brock2025 — Brock et al., distributionally robust chance constraints with relative entropy ambiguity (2025, not in Zotero)
Summary: `references/summaries/brock2025.md`.
- **Key results:** with an ambiguity set of radius r around S samples, true violation at most eps + exp[−rS + o(S)] (Thm. 1, eq. 5, p. 4).
- **What we use:** statement 4 (wrong distributions in power system decisions).

### caputo2023 — Caputo et al., graph Laplacian eigenvalues (2023, not in Zotero)
Summary: `references/summaries/caputo2023.md`.
- **Key results:** Laplacian eigenvalues of unweighted graphs are integers or irrational (Thm. 2.10); classification up to six vertices.
- **What we use:** not relevant.

### li2007a — see the entry at the top of this file
Summary: `references/summaries/li2007a.md`. Used under statement 2 (Sec. II, pp. 1639–1640).

## Risk-averse hedging sources (read 2026-12-23; summaries in references/summaries/)
- Bessembinder & Lemmon 2002, J. Finance 57(3):1347-1382, 10.1111/1540-6261.00463. Producers maximize E[profit] - (A/2)Var; optimal forward sale eq. 9 (p.1357) = (P_F - E P_W)/(A Var P_W) + hedge term; standard form from Anderson & Danthine 1980, Rolfo 1980. Single period. Use: source for the mean-variance day-ahead share.
- Yurdakul & Billimoria 2023, IEEE PESGM, 10.1109/PESGM52003.2023.10253330. CVaR self-scheduling of storage, NEM forecast-error scenarios; risk aversion makes dispatch myopic, lowers profit. Real-time only. Calls operator risk aversion non-observable.
- Wang & Udell 2026, arXiv 2606.14050 (preprint). Mean-CVaR day-ahead battery bidding, CAISO 2024; theta 1 to 0.7 costs <5% mean revenue, improves tail. No real-time leg.
- None of the three treats uncertainty in the price/error distribution itself, and none cites evidence that real storage operators are risk averse.
