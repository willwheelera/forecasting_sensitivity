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

Read the NREL preprint (NREL/CP-5500-57340). **Not in Zotero yet.**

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

A short note on day-ahead forecasts of PG&E customers at different aggregation levels. Not peer reviewed. Its scaling law comes from Sevlian & Rajagopal, arXiv:1404.0058. **Not in Zotero.**

- **Scaling law.** The relative forecast error (RMSE / mean, "CV") is CV(W) = √(3562/W + 41.9) %, with W the mean load. It falls with aggregation to a floor of **6.5%**, and the authors say it flattens beyond about 1 MWh.
- **Shape.** Residuals pass a normality test beyond about 500 customers.
- **Correlation.** Residuals are nearly uncorrelated *in time*. Correlation between locations is not studied.

**What we use.** A bus serving 300 MW sits at the floor, so a simple day-ahead forecaster has about 6.5% error per bus. Bus errors are larger than the ISO-wide 3.5% of hodge2013 because they are less aggregated. A 10% bus-level σ is therefore at the high end. Neither paper measures how bus errors are correlated.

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

## To read (identifiers checked 2026-10-28)

**Worth having:**
- He, Tsang, Chen (2024), *Is locational marginal price all you need for locational marginal emission?* arXiv:2411.12104. LMP maps inside critical regions; the closest to our region-by-region view of prices.
- Genz (1992), *Numerical computation of multivariate normal probabilities*, J. Comput. Graph. Stat. doi:10.1080/10618600.1992.10477010. The standard method for P(Gaussian ∈ polytope), the integral each region needs once more than one facet matters.
- Jakeman, Archibald, Xiu (2011), *Characterization of discontinuities in high-dimensional stochastic problems on adaptive sparse grids*, J. Comput. Phys. doi:10.1016/j.jcp.2011.02.022. Finds discontinuities from samples alone. Relevant if a market simulator is a black box whose regions cannot be read off the LP.
- To search (2026-11-03): work since Genz & Monahan (1999) on more efficient spherical rules and randomised spherical-radial rules in high dimension: fewer points per degree, positive weights, spherical designs above 3-D. See "Two papers on stochastic spherical-radial rules" below.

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
| Finding regions | Borrelli et al. split the space outside a region into ≤ m pieces and solve one LP in each: no probe points, but it maps a whole window, not outward by probability. Li & Bo walk one load direction with a ratio test, one pivot per boundary: our ray walk in 1-D. Ji et al. find regions only as Monte Carlo samples land in them (solving only on a miss), which is our lazy map with samples in place of rays | borrelli2003 Thm 3.1, Alg 3.3; li2009 Sec V; ji2017 Sec V, Eq 18 |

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
- **What we use:** confirms the lazy map (solve only on a miss) and the basis region. The 17-of-273 figure is evidence that the regions holding real mass stay few even with 12 uncertain injections. Our differences: the outward search with a stopping rule, region integrals with no counting noise, and gradients with respect to the error model.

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
