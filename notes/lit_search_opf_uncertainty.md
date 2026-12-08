# Literature search: uncertainty in DC-OPF and AC-OPF (2026-11-23)

Scope: who puts uncertainty into OPF (chance-constrained, stochastic, robust, distributionally robust; probabilistic OPF and probabilistic LMP), which uncertainty sources they use, how they model the error distribution, and whether anyone studies the sensitivity of prices or dispatch to the error-model parameters.
Focused search only. Nothing was read in full. Summaries come from titles, abstracts and general knowledge of the papers. Details marked "(check)" are from memory, so check them before citing.
All DOIs and arXiv IDs below were checked against CrossRef or the arXiv API on 2026-11-23 (title, venue, year, authors match). Citation counts are CrossRef's on that date.
Not repeated from `literature.md` / `references.bib`: bo2009, ji2015, ji2017, li2009, mieth2020 (risk- and variance-aware pricing), mieth2020a (distribution pricing under uncertainty), liang2022, roald2015 (arXiv:1508.06061), ng2018, misra2022, henrion2012.

## 1. Reviews

### roald2023 — Roald, Pozo, Papavasiliou, Molzahn, Kazempour, Conejo, Power systems optimization under uncertainty: a review of methods and applications, EPSR 214, 2023, doi:10.1016/j.epsr.2022.108725
- Does: reviews stochastic, chance-constrained, robust and distributionally robust optimization for UC, OPF and markets (324 citations). Covers how uncertainty is represented: scenarios, parametric (mostly Gaussian) laws, moment sets, Wasserstein balls.
- Could use / relation to us: the standard entry point and vocabulary. Our question (how outputs depend on the chosen error law) is the "which model of uncertainty" step that this literature mostly treats as an input.

### aien2016 — Aien, Hajebrahimi, Fotuhi-Firuzabad, A comprehensive review on uncertainty modeling techniques in power system studies, RSER 57, 2016, doi:10.1016/j.rser.2015.12.070
- Does: reviews uncertainty propagation methods (Monte Carlo, point estimate, cumulants, fuzzy, interval) and the input laws used (normal for load, Weibull for wind speed, beta for solar).
- Could use / relation to us: confirms that the default input laws are textbook choices (load: normal) rather than fitted to operator forecast errors.

### kuhn2025 — Kuhn, Shafiee, Wiesemann, Distributionally robust optimization, Acta Numerica 34, 2025, doi:10.1017/s0962492924000084
- Does: survey of DRO: ambiguity sets (moment, phi-divergence including KL, Wasserstein), duality, and links to robust statistics.
- Could use / relation to us: the theory behind our KL robustness bands; the KL-ball worst-case expectation by exponential tilting is a standard result here.

## 2. Chance-constrained OPF (DC and AC)

### bienstock2014 — Bienstock, Chertkov, Harnett, Chance-constrained optimal power flow: risk-aware network control under uncertainty, SIAM Review 56(3), 2014, doi:10.1137/130910312
- Does: DC-OPF with Gaussian wind forecast errors and affine generator response; line chance constraints become second-order cone constraints, solved by cutting planes (420 citations). Includes a "robust" variant with uncertain means and variances, and tests showing that a wrong standard deviation or a non-Gaussian true law changes the realised overload risk (check).
- Could use / relation to us: the nearest classic example of asking what happens when the error model is wrong, but for line-overload risk, not prices. Their mean/variance robustness is a crude version of our parameter sensitivity.

### roald2018 — Roald, Andersson, Chance-constrained AC optimal power flow: reformulations and efficient algorithms, IEEE TPWRS 33(3), 2018, doi:10.1109/TPWRS.2017.2745410
- Does: AC-OPF with chance constraints on voltages and currents under wind/load forecast errors, assumed Gaussian; iterative tightening of constraints by "uncertainty margins" (248 citations).
- Could use / relation to us: the margins are quantile times standard deviation, so dispatch depends on the error law only through sd and quantile; a clean statement of what Gaussian CC-OPF throws away (tails, skew).

### vrakopoulou2013 — Vrakopoulou, Margellos, Lygeros, Andersson, A probabilistic framework for reserve scheduling and N-1 security assessment of systems with high wind penetration, IEEE TPWRS 28(4), 2013, doi:10.1109/TPWRS.2013.2272546
- Does: scenario approach for chance constraints: draws wind forecast error scenarios and gives a priori guarantees on violation probability with no parametric assumption.
- Could use / relation to us: the distribution-free alternative. The guarantee holds for the sampled law, so it inherits whatever error model generated the scenarios; our sensitivity question applies to it too.

### muhlpfordt2019 — Mühlpfordt, Roald, Hagenmeyer, Faulwasser, Misra, Chance-constrained AC optimal power flow: a polynomial chaos approach, IEEE TPWRS 34(6), 2019, doi:10.1109/TPWRS.2019.2918363
- Does: represents uncertain injections and the OPF response by polynomial chaos expansions; handles non-Gaussian (e.g. beta) inputs through the matching orthogonal basis.
- Could use / relation to us: PCE assumes a smooth response; LMPs are piecewise constant, which is why we use region indicators instead (see `literature.md`, "chaos basis" idea). Read 2026-11-23: its finding that accuracy is more sensitive to the family than to the parameters refers to AC power-flow accuracy; out-of-sample violation probability is sensitive to the sd (Table VI).

### yi2025 — Yi, Maldonado, Subramanyam, Chance-constrained DC optimal power flow using constraint-informed statistical estimation, arXiv:2508.21687, 2025
- Does: instead of fitting a high-dimensional law to all nodal injections, estimates only the one-dimensional projections of the uncertainty that enter each line or generator constraint.
- Could use / relation to us: closest in spirit to our "price-relevant evaluation" idea: fit the error model where the constraints are. They target constraint satisfaction, not prices or parameter sensitivity. Read in full.

## 3. Robust and distributionally robust OPF

### jabr2013 — Jabr, Adjustable robust OPF with renewable energy sources, IEEE TPWRS 28(4), 2013, doi:10.1109/TPWRS.2013.2275013
- Does: DC-OPF with renewable output in a polyhedral uncertainty set and affine recourse; worst case over the set (348 citations).
- Could use / relation to us: the robust end of the spectrum: no distribution at all, only a set whose size is a modelling choice.

### bertsimas2013 — Bertsimas, Litvinov, Sun, Zhao, Zheng, Adaptive robust optimization for the security constrained unit commitment problem, IEEE TPWRS 28(1), 2013, doi:10.1109/TPWRS.2012.2205021
- Does: two-stage robust SCUC with nodal net-load uncertainty sets with a budget parameter; tested on ISO New England (1493 citations, the most cited here).
- Could use / relation to us: one of few ISO-scale studies with load (net-load) uncertainty rather than wind only. Budget of uncertainty is chosen, not fitted.

### lubin2016 — Lubin, Dvorkin, Backhaus, A robust approach to chance constrained optimal power flow with renewable generation, IEEE TPWRS 31(5), 2016, doi:10.1109/TPWRS.2015.2499753
- Does: CC-OPF where the mean and variance of wind forecast errors are themselves uncertain within intervals, robust over that family; Gaussian or moment-based (check); parameters estimated from real wind data (BPA, check).
- Could use / relation to us: the closest existing treatment of parameter uncertainty in the error model. They protect dispatch against it with a worst case; we measure how prices move with it. Read in full.

### dvorkin2016 — Dvorkin, Lubin, Backhaus, Chertkov, Uncertainty sets for wind power generation, IEEE TPWRS 31(4), 2016, doi:10.1109/TPWRS.2015.2476664
- Does: builds uncertainty sets for robust UC/OPF from wind forecast error data (BPA, check), with the set size tied to a target probability.
- Could use / relation to us: an example of fitting the uncertainty model to operator data; set calibration plays the role our parametric fit plays.

### xie2018 — Xie, Ahmed, Distributionally robust chance constrained optimal power flow with renewables: a conic reformulation, IEEE TPWRS 33(2), 2018, doi:10.1109/TPWRS.2017.2725581
- Does: DR chance constraints over all laws with given mean and covariance; exact second-order cone reformulation.
- Could use / relation to us: moment ambiguity sets mean only bias and covariance matter by construction; tails and skew are dropped. Our results on tail and skew sensitivity test whether that is safe for prices.

### duan2018 — Duan, Fang, Jiang, Yao, Liu, Distributionally robust chance-constrained approximate AC-OPF with Wasserstein metric, IEEE TPWRS 33(5), 2018, doi:10.1109/TPWRS.2018.2807623
- Does: Wasserstein ball around the empirical law of wind forecast errors; linearised AC-OPF (326 citations).
- Could use / relation to us: data-driven ambiguity sets. We note in README that Wasserstein balls are degenerate for the price because λ has no useful Lipschitz constant; this paper shows why they suit constraint violation instead.

### guo2019 — Guo, Baker, Dall'Anese, Hu, Summers, Data-based distributionally robust stochastic optimal power flow, Part I: methodologies, IEEE TPWRS 34(2), 2019, doi:10.1109/TPWRS.2018.2878385
- Does: Wasserstein DRO for OPF with CVaR of constraint violations, built from forecast error samples; Part II gives case studies.
- Could use / relation to us: shows the out-of-sample trade-off as the ball radius grows; a template for reporting robustness against data size.

### li2019 — Li, Jiang, Mathieu, Distributionally robust chance-constrained optimal power flow assuming unimodal distributions with misspecified modes, IEEE TCNS 6(3), 2019, doi:10.1109/tcns.2019.2930872
- Does: adds unimodality (and an uncertain mode) to moment ambiguity sets to reduce conservatism; motivates it by poor reliability when the distribution estimate is biased.
- Could use / relation to us: explicitly about a misspecified location parameter (mode), the nearest to our bias sensitivity, but for constraint reliability and cost rather than prices.

### arrigo2022 — Arrigo, Ordoudis, Kazempour, De Grève, Toubeau, Vallée, Wasserstein distributionally robust chance-constrained optimization for energy and reserve dispatch: an exact and physically-bounded formulation, EJOR 296(1), 2022, doi:10.1016/j.ejor.2021.04.015
- Does: exact Wasserstein DR chance-constrained energy and reserve dispatch with bounded wind support; market-clearing setting.
- Could use / relation to us: shows how dispatch and cost change with the ball radius, a one-parameter sensitivity of a market outcome to the uncertainty model.

### esfahani2018 — Mohajerin Esfahani, Kuhn, Data-driven distributionally robust optimization using the Wasserstein metric: performance guarantees and tractable reformulations, Math. Program. 171, 2018, doi:10.1007/s10107-017-1172-1
- Does: foundational Wasserstein DRO paper (1689 citations): finite-sample guarantees and convex reformulations.
- Could use / relation to us: background for any Wasserstein comparison with our KL bands.

## 4. Stochastic market clearing and prices under uncertainty

### wong2007 — Wong, Fuller, Pricing energy and reserves using stochastic optimization in an alternative electricity market, IEEE TPWRS 22(2), 2007, doi:10.1109/TPWRS.2007.894867
- Does: two-stage stochastic clearing with scenario-based prices for energy and reserves.
- Could use / relation to us: early statement that the clearing price depends on the scenario probabilities, i.e. on the error model.

### pritchard2010 — Pritchard, Zakeri, Philpott, A single-settlement, energy-only electric power market for unpredictable and intermittent participants, Oper. Res. 58(4), 2010, doi:10.1287/opre.1090.0800
- Does: stochastic market design whose day-ahead prices equal expected real-time prices under the scenario distribution.
- Could use / relation to us: in this design the day-ahead price is literally E[λ] under the error law, so ∂E[λ]/∂θ is the sensitivity of the cleared price itself.

### morales2012 — Morales, Conejo, Liu, Zhong, Pricing electricity in pools with wind producers, IEEE TPWRS 27(3), 2012, doi:10.1109/TPWRS.2011.2182622
- Does: stochastic day-ahead/real-time clearing with wind scenarios; studies revenue adequacy and cost recovery of the resulting prices.
- Could use / relation to us: scenario sets come from a wind model; prices and revenues inherit it, unexamined.

### dvorkin2020 — Dvorkin, A chance-constrained stochastic electricity market, IEEE TPWRS 35(4), 2020, doi:10.1109/TPWRS.2019.2961231
- Does: CC market clearing with Gaussian wind errors; derives prices that include a balancing/reserve component depending on the error covariance.
- Could use / relation to us: prices depend on σ in closed form, so a price sensitivity to σ exists implicitly; not studied as forecasting uncertainty, and no tails.

### fang2019 — Fang, Hodge, Du, Kang, Li, Introducing uncertainty components in locational marginal prices for pricing wind power and load uncertainties, IEEE TPWRS 34(3), 2019, doi:10.1109/tpwrs.2018.2881131
- Does: DR chance-constrained DC-OPF with wind and load uncertainty using only first and second moments; LMP gains "uncertainty marginal price" terms for line overload and generation violation (114 citations).
- Could use / relation to us: one of few that includes load uncertainty and prices it nodally. The uncertainty price depends only on the moments by construction, so it cannot see tail or skew effects.

### conejo2005 — Conejo, Castillo, Mínguez, Milano, Locational marginal price sensitivities, IEEE TPWRS 20(4), 2005, doi:10.1109/TPWRS.2005.857918
- Does: closed-form sensitivities of LMPs to loads and other OPF parameters from the KKT system.
- Could use / relation to us: deterministic, local sensitivities; zero almost everywhere for linear costs (our point), and nothing on the error distribution.

## 5. Probabilistic OPF and probabilistic LMP

### schellenberg2005 — Schellenberg, Rosehart, Aguado, Cumulant-based probabilistic optimal power flow (P-OPF) with Gaussian and gamma distributions, IEEE TPWRS 20(2), 2005, doi:10.1109/TPWRS.2005.846184
- Does: propagates Gaussian and gamma load uncertainty through OPF by cumulants and series expansions to get distributions of generator outputs, flows, voltages and cost. Read 2026-11-23: it computes no LMPs.
- Could use / relation to us: Gaussian and gamma are separate demonstrations, not compared on the same output, so it gives no family sensitivity; relies on a linearisation that fails across critical-region boundaries.

### verbic2006 — Verbič, Cañizares, Probabilistic optimal power flow in electricity markets based on a two-point estimate method, IEEE TPWRS 21(4), 2006, doi:10.1109/TPWRS.2006.881146
- Does: two-point estimate method for P-OPF with uncertain loads (normal), giving LMP means and spreads with few OPF solves (294 citations).
- Could use / relation to us: an early probabilistic-LMP paper with load uncertainty. Point estimates match moments and are wrong for discontinuous λ near boundaries; a useful baseline to beat.

### morales2007 — Morales, Pérez-Ruiz, Point estimate schemes to solve the probabilistic power flow, IEEE TPWRS 22(4), 2007, doi:10.1109/TPWRS.2007.907515
- Does: general 2m and 2m+1 point estimate schemes for probabilistic power flow using input moments up to kurtosis (640 citations).
- Could use / relation to us: uses skewness and kurtosis of inputs explicitly, so in principle shows output dependence on higher moments; smooth-map assumption again.

## 6. Where the error distributions come from

### bludszuweit2008 — Bludszuweit, Domínguez-Navarro, Llombart, Statistical analysis of wind power forecast error, IEEE TPWRS 23(3), 2008, doi:10.1109/TPWRS.2008.922526
- Does: fits beta distributions to wind power forecast errors conditional on forecast level, from Spanish wind farm data (658 citations).
- Could use / relation to us: the standard argument that wind errors are non-Gaussian and bounded; the wind counterpart of our load-error fitting.

### hodgemilligan2011 — Hodge, Milligan, Wind power forecasting error distributions over multiple timescales, IEEE PES GM 2011, doi:10.1109/PES.2011.6039388
- Does: fits error distributions to ERCOT and other wind forecast data at several horizons; errors are heavy-tailed (hyperbolic or Cauchy-like fit better than normal) (check).
- Could use / relation to us: same group and data style as hodge2013 (load); supports a Student-t or skew-t family for the wind part if we add wind.

## 7. Plain uncertainty propagation (Monte Carlo / probabilistic LMP)

Added 2026-11-23 (follow-up search). Same rules as above: abstracts and general knowledge only, "(check)" marks details from memory. All identifiers below checked against CrossRef (and arXiv where given) on 2026-11-23; citation counts are CrossRef's.
Papers here push a fixed forecast-error law through DC/AC OPF or market clearing and estimate a quantity (LMP distribution, violation or failure probability, cost); none makes a robust or chance-constrained decision.

**Step-wise LMPs and probabilistic LMP**

### li2007 — Li, Bo, DCOPF-based LMP simulation: algorithm, comparison with ACOPF, and sensitivity, IEEE TPWRS 22(4), 2007, doi:10.1109/TPWRS.2007.907924
- Does: iterative DCOPF with loss factors for LMP simulation; sweeps system load and shows LMPs change step-wise at critical load levels where the binding set changes (349 citations).
- Could use / relation to us: the deterministic origin of the staircase LMP-versus-load curve behind bo2009 and li2009; our piecewise-constant λ is the multi-dimensional version.

### bo2012 — Bo, Li, Probabilistic LMP forecasting under AC optimal power flow framework: theory and applications, EPSR 88, 2012, doi:10.1016/j.epsr.2012.01.013
- Does: extends bo2009 to AC OPF; derives the LMP PDF/CDF from Gaussian load uncertainty via critical load levels, and shows LMP is not normal even when load is (step changes, plus a continuous loss/voltage component) (10 citations).
- Could use / relation to us: closest analytic precedent for exact 1-D expectations under AC; one fixed Gaussian load law, no dependence on its parameters or family.

### zhou2009 — Zhou, Tesfatsion, Liu, Scenario generation for price forecasting in restructured wholesale power markets, IEEE/PES PSCE 2009, doi:10.1109/PSCE.2009.4840062
- Does: generates load scenarios and maps them to LMP scenarios for short-term price forecasting in an ISO-style DC-OPF market (4 citations; details check).
- Could use / relation to us: same group as zhou2010/zhou2011 (already cited); the scenario-generation step is where our error-model choice enters.

### xu2013 — Xu, Hu, Li, Probabilistic model of payment cost minimization considering wind power and its uncertainty, IEEE TSTE 4(3), 2013, doi:10.1109/TSTE.2013.2242908
- Does: normal wind-speed forecast error, Monte Carlo over the resulting wind power, expected probabilistic LMP inside a payment-cost-minimising clearing; reports lower/upper bounds on LMP sensitivity (82 citations; check).
- Could use / relation to us: a market-clearing P-LMP with wind instead of load; Gaussian only.

### pham2021 — Pham, Probabilistic locational marginal price by Monte Carlo simulation with Latin hypercube sampling and scenario reduction techniques, Smart Systems and Devices (JST) 31(1), 2021, doi:10.51316/jst.150.ssad.2021.31.1.6
- Does: P-LMP by Monte Carlo with LHS plus fast-forward scenario reduction on IEEE 6- and 24-bus systems, compared with simple random sampling (0 citations).
- Could use / relation to us: minor venue; a variance-reduction baseline (LHS) for P-LMP at equal solve budgets.

### geng2017 — Geng, Xie, Learning the LMP-load coupling from data: a support vector machine based approach, IEEE TPWRS 32(2), 2017, doi:10.1109/TPWRS.2016.2572138, arXiv:1603.07276
- Does: multiparametric programming gives a one-to-one map from load to LMP through "system pattern regions"; learns the regions from historical load/price data with SVMs (3-bus and IEEE 118-bus) (17 citations).
- Could use / relation to us: same critical-region geometry as ji2017; a data route to region boundaries without the network model. No error distribution.

### radovanovic2019 — Radovanovic, Nesti, Chen, A holistic approach to forecasting wholesale energy market prices, IEEE TPWRS 34(6), 2019, doi:10.1109/TPWRS.2019.2921611, arXiv:1807.07120
- Does: recovers OPF market structure from public data (generation mix, system load, prices) and predicts SPP nodal prices; notes all methods fail on large spikes (30 citations).
- Could use / relation to us: point forecasts, not distributions; shows the OPF-structure view is usable on real ISO data.

**Probabilistic OPF by sampling, PCE and analytic approximations**

### ke2016 — Ke, Chung, Sun, A novel probabilistic optimal power flow model with uncertain wind power generation described by customized Gaussian mixture model, IEEE TSTE 7(1), 2016, doi:10.1109/TSTE.2015.2489201
- Does: fits a Gaussian mixture to wind power, which makes the probabilistic load flow analytic inside a P-OPF with wind and load uncertainty (102 citations).
- Could use / relation to us: explicitly replaces the Gaussian with a fitted non-Gaussian family; compares with Monte Carlo (check whether outputs are compared across families).

### aien2014 — Aien, Fotuhi-Firuzabad, Rashidinejad, Probabilistic optimal power flow in correlated hybrid wind–photovoltaic power systems, IEEE TSG 5(1), 2014, doi:10.1109/TSG.2013.2293352
- Does: unscented transform for P-OPF with correlated wind and PV inputs; compares with Monte Carlo (194 citations; check).
- Could use / relation to us: another moment-matching method; same smooth-map caveat as verbic2006.

### xieji2018 — Xie, Ji, Li, Wu, Quasi-Monte Carlo based probabilistic optimal power flow considering the correlation of wind speeds using copula function, IEEE TPWRS 33(2), 2018, doi:10.1109/TPWRS.2017.2737580
- Does: copula models for correlated wind speeds; quasi-Monte Carlo P-OPF; compares accuracy and cost with crude Monte Carlo (209 citations).
- Could use / relation to us: the dependence structure (copula) is a model choice that changes outputs; QMC is a cheap baseline for our 118-bus runs.

### sun2019 — Sun, Zamani, Zhang, Li, Probabilistic optimal power flow with correlated wind power uncertainty via Markov chain quasi-Monte-Carlo sampling, IEEE TII 15(11), 2019, doi:10.1109/TII.2019.2928054, arXiv:1809.05228
- Does: multivariate Gaussian mixture for correlated wind; Markov-chain QMC sampling for P-OPF (51 citations).
- Could use / relation to us: GMM input family again; sampling efficiency, not sensitivity.

### ni2017 — Ni, Nguyen, Cobben, Basis-adaptive sparse polynomial chaos expansion for probabilistic power flow, IEEE TPWRS 32(1), 2017, doi:10.1109/TPWRS.2016.2558622
- Does: sparse PCE surrogate for probabilistic power flow with many uncertain inputs (114 citations).
- Could use / relation to us: power flow, not OPF; PCE converges poorly on discontinuous outputs such as LMPs.

### metivier2020 — Métivier, Vuffray, Misra, Efficient polynomial chaos expansion for uncertainty quantification in power systems, EPSR 189, 2020, doi:10.1016/j.epsr.2020.106791, arXiv:1910.06498
- Does: sparse PCE ("SPICE") to propagate injection uncertainty through power flow at scale (33 citations).
- Could use / relation to us: as ni2017; the smooth-surrogate assumption is what fails at critical-region boundaries.

### safta2017 — Safta, Chen, Najm, Pinar, Watson, Efficient uncertainty quantification in stochastic economic dispatch, IEEE TPWRS 32(4), 2017, doi:10.1109/TPWRS.2016.2615334
- Does: PCE with sparse quadrature to estimate expected cost of stochastic economic dispatch under wind uncertainty (Karhunen–Loève wind model); orders of magnitude cheaper than Monte Carlo (45 citations).
- Could use / relation to us: cost is continuous in load, so PCE works there; LMPs are not, which is our reason for flux terms.

**Failure, overload and shedding probabilities**

### chertkov2011 — Chertkov, Pan, Stepanov, Predicting failures in power grids: the case of static overloads, IEEE TSG 2(1), 2011, doi:10.1109/TSG.2010.2090912, arXiv:1006.0671
- Does: finds the most probable load configurations ("instantons") that cause line overloads under DC power flow with OPF re-dispatch; failures are sparse in the buses involved (62 citations).
- Could use / relation to us: most-likely-boundary-point view of rare events; relevant to our shedding importance sampling.

### owen2019 — Owen, Maximov, Chertkov, Importance sampling the union of rare events with an application to power systems analysis, Electron. J. Stat. 13(1), 2019, doi:10.1214/18-EJS1527, arXiv:1710.06965
- Does: ALOE importance sampler for the probability that at least one of many linear constraints is violated under Gaussian injections; probabilities below 1e-22 on a large grid (32 citations).
- Could use / relation to us: union-of-halfspaces geometry matches our violation/shedding events; Gaussian input only (check whether a heavier-tailed case is treated).

**Sensitivity to the error model (forecast-improvement studies)**

### wang2016 — Wang, Martinez-Anido, Wu, Florita, Hodge, Quantifying the economic and grid reliability impacts of improved wind power forecasting, IEEE TSTE 7(4), 2016, doi:10.1109/TSTE.2016.2560628
- Does: multi-timescale UC/ED production-cost simulation with wind forecast errors scaled down by set percentages; reports cost, reserve and reliability changes (96 citations; scaling method check).
- Could use / relation to us: one of the few studies that varies an error-model parameter (error size) and measures a market outcome; cost, not price distributions. Read 2026-11-23: forecasts are moved toward the actual by set percentages with no formula given and RMSE as the only error statistic, so we cannot say which moments change or whether bias is kept; LMPs appear only in a one-day validation; cost falls 0.50–5.84% at the highest penetrations.

### martinezanido2016 — Brancucci Martinez-Anido, Botor, Florita, Draxl, Lu, Hamann, Hodge, The value of day-ahead solar power forecasting improvement, Solar Energy 129, 2016, doi:10.1016/j.solener.2016.01.049
- Does: same simulation approach for solar day-ahead forecast improvements (ISO-NE case, check); savings show diminishing returns (198 citations).
- Could use / relation to us: as wang2016; error-size sensitivity of cost, not of LMP distributions, and no tail or skew change.

## 8. Sensitivity of outcomes to the error distribution

Added 2026-11-23 (third search). Same rules: abstracts and general knowledge only, "(check)" marks details from memory. Identifiers checked against CrossRef or the arXiv API on 2026-11-23; citation counts are CrossRef's.
Papers here change the forecast-error law (a different family, a wrong mean or variance, or an out-of-sample test under another law) and measure what happens to an outcome: cost, prices, reserves, violations, reliability.
Papers already listed above that also belong here: bienstock2014 (out-of-sample under Laplace, logistic, Weibull, t, Cauchy; scaling the mean by 25% raises the maximum overload probability to 15%, scaling the sd by 25% to under 6%), lubin2016 (uncertain mean and variance), li2019 (misspecified mode), muhlpfordt2019 (AC power-flow accuracy more sensitive to the family than to parameter estimates; violation probability sensitive to the sd), fang2019 (Gaussian, symmetric and moment-only sets change U-LMPs and reserve revenue), schellenberg2005 (cumulant P-OPF with Gaussian or gamma loads; no LMPs, no comparison), arrigo2022, wang2016, martinezanido2016, yi2025.

**Mean (bias) and error statistics in market and unit-commitment outcomes**

### ordoudis2016 — Ordoudis, Pinson, Impact of renewable energy forecast imperfections on market-clearing outcomes, ENERGYCON 2016, doi:10.1109/ENERGYCON.2016.7513962
- Does: perturbs the predictive distributions used in deterministic and stochastic clearing away from the true law; a mismatch in the mean is the most influential factor for system cost and generator cost recovery (4 citations).
- Relation to us: the closest bias result. Read 2026-11-23: only mean, variance and spatial correlation of Beta wind were tested; mean overestimates of 40% raise cost by 2.5–11.7% while variance mismatch leaves two of three designs flat (Figs. 1–2).

### lowery2012 — Lowery, O'Malley, Impact of wind forecast error statistics upon unit commitment, IEEE TSTE 3(4), 2012, doi:10.1109/TSTE.2012.2210150
- Does: builds scenario trees from wind error distributions with different variance, skewness and kurtosis and compares UC cost; variance matters most, and adding skew and kurtosis gives the lowest cost (108 citations).
- Relation to us: direct test of which moments matter for an outcome. Read 2026-11-23: the mean is not varied, and skew and kurtosis are not shown to be negligible (kurtosis misstatement worsens variance errors, p. 765).

### hobbs1999 — Hobbs, Jitprapaikulsarn, Konda, Chankong, Loparo, Maratukulam, Analysis of the value for unit commitment of improved load forecasts, IEEE TPWRS 14(4), 1999, doi:10.1109/59.801894
- Does: simulates UC with load forecasts of different error levels at several utilities; a 1% MAPE reduction cuts variable generation cost by about 0.1–0.3% (214 citations). Read 2026-11-23: no separate bias test (errors are scaled by one factor), but under-forecasts cost 1.5–4 times more than over-forecasts.
- Relation to us: early load-error value study; error size, with bias only through the over/under split.

### ranaweera1997 — Ranaweera, Karady, Farmer, Economic impact analysis of load forecasting, IEEE TPWRS 12(3), 1997, doi:10.1109/59.630486
- Does: estimates the operating-cost increase caused by load forecast errors through UC and dispatch simulation as a function of error statistics (check) (128 citations).
- Relation to us: cost of load-forecast error as a function of its statistics. Read 2026-11-23: Normal or Uniform errors with mean zero and sd 1–5% of load; cutting sd from 5% to 1% saves about 0.3% of operating cost; no bias, cost only.

### douglas1998 — Douglas, Breipohl, Lee, Adapa, Risk due to load forecast uncertainty in short term power system planning, IEEE TPWRS 13(4), 1998, doi:10.1109/59.736296
- Does: propagates a Bayesian load-forecast distribution (driven by temperature-forecast uncertainty) through short-term scheduling and reports the cost risk (check) (77 citations).
- Relation to us: one of the earliest load-error-distribution-to-outcome studies. Read 2026-11-23: a Normal load forecast cut into three strata gives an expected cost of uncertainty in $/MWh, a cost-based price adder and not a market price; only the sd varies (with lead time), and results are in figures only.

### mcgarrigle2015 — Mc Garrigle, Leahy, Quantifying the value of improved wind energy forecasts in a pool-based electricity market, Renewable Energy 80, 2015, doi:10.1016/j.renene.2015.02.023
- Does: scales wind forecast errors in a model of the Irish pool market and reports system cost and market prices (check) (42 citations).
- Relation to us: one of few error-size studies that reports prices. Read 2026-11-23: it reports no prices, only cost, curtailment and OCGT dispatch (MAE 8% to 4% lowers cost 1.64% deterministic, 0.50% stochastic); the error mean is forced to zero, and it cites Higgins et al. 2014 for market prices (unread).

### wang2011 — Wang, Botterud, Bessa, Keko, Carvalho, Issicaba, Sumaili, Miranda, Wind power forecasting uncertainty and unit commitment, Applied Energy 88(11), 2011, doi:10.1016/j.apenergy.2011.04.011
- Does: compares UC under different representations of wind forecast uncertainty (point forecast, quantile-based reserves, scenarios) and reports cost and reliability (291 citations).
- Relation to us: changes the error representation, not its parameters.

### schulze2016 — Schulze, McKinnon, The value of stochastic programming in day-ahead and intra-day generation unit commitment, Energy 101, 2016, doi:10.1016/j.energy.2016.01.090
- Does: finds that stochastic UC pays off only when its scenarios match the true error statistics (check) (43 citations).
- Relation to us: misspecified scenarios as a cost driver.

**Family choice for dispatch and reserves**

### zhang2013 — Zhang, Sun, Gao, Lin, Cheng, A versatile probability distribution model for wind power forecast errors and its application in economic dispatch, IEEE TPWRS 28(3), 2013, doi:10.1109/TPWRS.2013.2249596
- Does: proposes a versatile distribution for wind errors and shows that economic dispatch cost differs from the Gaussian and beta versions (220 citations).
- Relation to us: family choice changes the dispatch. Read 2026-11-23: the cost evidence is one number ($1.04 per 10-min interval at one forecast level), against an in-sample benchmark.

### bruninx2014 — Bruninx, Delarue, A statistical description of the error on wind power forecasts for probabilistic reserve sizing, IEEE TSTE 5(3), 2014, doi:10.1109/TSTE.2014.2320193
- Does: fits Lévy α-stable laws to wind errors and shows that Gaussian or beta assumptions misjudge reserve requirements (158 citations). Read 2026-11-23: shown as under-coverage of the Gaussian quantile above a design reliability of about 60%, in sample; no reserve MW or cost reported.
- Relation to us: tails matter for reserve quantiles; our results suggest they matter less for expected prices.

### billinton2008 — Billinton, Huang, Effects of load forecast uncertainty on bulk electric system reliability evaluation, IEEE TPWRS 23(2), 2008, doi:10.1109/TPWRS.2008.920078
- Does: models load-forecast error as a discretised normal and shows how reliability indices (loss of load, energy not supplied) grow with its sd (99 citations).
- Relation to us: shedding as a function of the error sd; Gaussian only. Read 2026-11-23: annual-peak planning study with a Normal error sampled by a 500-interval tabulated inverse CDF; sd 10% raises indices over 150% (HLI) and 50–100% (HLII); no bias, and bus correlation is also varied.

**Out-of-sample tests of CC and DRO OPF under another law**

### sundar2019 — Sundar, Nagarajan, Roald, Misra, Bent, Bienstock, Chance-constrained unit commitment with N-1 security and wind uncertainty, IEEE TCNS 6(3), 2019, doi:10.1109/TCNS.2019.2919210, arXiv:1703.05206
- Does: designs a Gaussian CC-UC and tests it out of sample with non-Gaussian (e.g. Laplace, logistic) wind errors (68 citations).
- Relation to us: violation rates under a wrong family. Read 2026-11-23: mean and sd matched to the fitted normal, no bias test; maximum violations stay far below the 1% and 10% targets (Table III).

### mieth2018 — Mieth, Dvorkin, Data-driven distributionally robust optimal power flow for distribution systems, IEEE Control Syst. Lett. 2(3), 2018, doi:10.1109/LCSYS.2018.2836870, arXiv:1803.04912
- Does: reports out-of-sample voltage violations as the true variance moves away from the estimated one (76 citations). Read 2026-11-23: zero-mean Gaussian throughout; only the variance is moved.
- Relation to us: outcome vs distance between assumed and true laws.

### guo2019b — Guo, Baker, Dall'Anese, Hu, Summers, Data-based distributionally robust stochastic OPF, Part II: case studies, IEEE TPWRS 34(2), 2019, doi:10.1109/TPWRS.2018.2878380, arXiv:1804.06384
- Does: compares Gaussian CC and Wasserstein DRO OPF out of sample on real data as sample size and radius vary (63 citations).
- Relation to us: Gaussian vs data-driven laws, cost and violations.

### hou2020 — Hou, Roald, Chance constraint tuning for optimal power flow, PMAPS 2020, doi:10.1109/PMAPS47429.2020.9183552, arXiv:2005.13428
- Does: tunes the CC safety parameter from samples so violation targets hold when the Gaussian assumption is wrong (8 citations).
- Relation to us: corrects the effect of a wrong family on violations. Read 2026-11-23: the untuned Gaussian is never run on the non-Gaussian data, so the size of the effect is only implied by the tuned safety parameters.

### brock2025 — Brock, Zhang, Lavaei, Sojoudi, Distributionally robust joint chance-constrained OPF using relative entropy, arXiv:2501.03543
- Does: ambiguity set as a KL ball around a nominal law; trades cost against robustness to misspecification (check). Journal version not verified.
- Relation to us: KL distance between laws, like our parameter shifts.

**Prices and estimation error in the input law**

### dvorkin2020b — Dvorkin, Kazempour, Pinson, Chance-constrained equilibrium in electricity markets with asymmetric forecasts, PMAPS 2020, doi:10.1109/PMAPS47429.2020.9183423
- Does: market equilibrium when participants hold different forecast distributions; shows how prices and profits change (check) (1 citation).
- Relation to us: prices under differing error laws.

### gonzalezcastellanos2021 — Gonzalez-Castellanos, Hinneck, Mieth, Pozo, Dvorkin, Electricity and reserve pricing in chance-constrained electricity markets with asymmetric balancing reserve policies, arXiv:2106.05999
- Does: CC market with asymmetric reserves, motivated by skewed real errors; derives energy and reserve prices. Read 2026-11-23: errors are assumed corrected to zero mean (eq. 3), bias is only a remark, and no wrong-distribution test is run. Journal version not verified.
- Relation to us: prices in which a one-sided error mean enters; not a bias study.

### xie2020 — Xie, Yi, Zhou, Wang, Data-driven stochastic optimization for power grids scheduling under high wind penetration, Energy Systems 14(1), 2021, doi:10.1007/s12667-021-00486-0, arXiv:2002.00275
- Does: stochastic UC that accounts for input-model estimation error through a Bayesian posterior predictive law (4 citations).
- Relation to us: input uncertainty (estimation error in the mean, sd known) in power scheduling; links to our delta-method band.

## Not verified or minor (do not cite without checking)

- Characteristics of locational uncertainty marginal price for correlated uncertainties of variable renewable generation and demands, Applied Energy, about 2021 (ScienceDirect S0306261920314951). Authors and DOI not checked.
- OSTI report 1735640 on uncertainty-aware pricing (title not checked).
- Nezhad, Davari et al., EPECS 2009 (LMP as a random variable): treated as nonexistent; no record in CrossRef or in our searches.
- Verified but minor: Klöppel, Gabash, Geletu, Li (2013), CC-OPF with non-Gaussian wind, doi:10.1109/eeeic.2013.6549628; Chen, Zhang, Song (2022), CC DC-OPF with non-Gaussian uncertainties, IEEE PES GM, doi:10.1109/pesgm48719.2022.9916658; Li, Mathieu, Jiang (2018), DR CC-OPF assuming log-concave distributions, PSCC, doi:10.23919/pscc.2018.8442927.

## What this means for us

Framing: pushing any quantity (LMPs, cost, violations, shedding, emissions) through an error distribution is the same analysis. What matters is whether the paper changes the distribution and measures the effect.

- Background and motivation (sections 5 and 7): probabilistic LMP and plain propagation papers push one fixed law through OPF or market clearing, for any output. They show that outcome distributions are routinely computed and that LMPs are step-wise in load (li2007, bo2012); they do not ask what happens if the law is wrong.
- Closest prior work (section 8 plus bienstock2014, lubin2016, li2019, muhlpfordt2019, fang2019): these change the family, mean or variance, or test out of sample under another law, and measure cost, prices, reserves, violations or reliability. Our contribution has to be stated against them, not as "nobody looks at LMPs".
- Bias papers matter most, because our results depend mainly on bias and little on tails or skew. ordoudis2016 finds the mean mismatch dominates market cost and cost recovery (tested against variance and correlation only); bienstock2014 finds mean errors hurt reliability more than sd errors; xie2020 finds that ignoring estimation error in the mean costs 8.22–20.59% on the 118-bus case with one day of history (Table 9). hobbs1999 has no separate bias test but finds under-forecasts cost more; gonzalezcastellanos2021 assumes zero-mean errors. lowery2012 does not vary the mean, and finds variance matters most among the higher moments without showing skew and kurtosis negligible.
- Family-choice papers (zhang2013, bruninx2014, sundar2019, hou2020, muhlpfordt2019) show tails matter for quantiles, reserves and violation rates; this is the contrast to our finding that they matter less for expected prices.
- What differs in our work: sensitivities as derivatives with respect to fitted error-model parameters (mean, scale, tail, skew), estimated at a measured cost in OPF solves and validated against exact cases, and scaled by the size of real parameter errors from NYISO and ERCOT. The section 8 papers compare a few discrete alternatives instead.
- Estimation error in the law itself: xie2020 (posterior predictive UC, mean only) and mieth2018 (variance interval) are the nearest to our delta-method band.
- Uncertainty sources: most papers model wind errors; load errors fitted to ISO data are rare (hobbs1999, douglas1998, billinton2008, fang2019).
- Rare-event work (chertkov2011, owen2019) matches our shedding geometry but assumes Gaussian injections.
- Read in full (2026-11-23, see `literature.md`): ordoudis2016, lowery2012, hobbs1999, schellenberg2005, li2007, bo2012, sundar2019, muhlpfordt2019, gonzalezcastellanos2021, zhang2013, bruninx2014, hou2020, mieth2018, xie2020, plus bienstock2014, lubin2016, li2019, fang2019, roald2023, yi2025.
