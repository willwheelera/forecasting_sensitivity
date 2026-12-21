# Related work: comparison on the four points

Sources: the paper summaries in `references/summaries/` and `notes/literature.md` only.
"(our inference)" marks our own reading; "not stated in summary" means the summary does not settle the point.

Many power systems and battery papers show that the choice of error or price distribution changes an output: profit, cost, reserve size, load margin or constraint violation.
Almost all of them compare a few hand-picked models and report no Monte Carlo standard errors, so they cannot say whether a difference exceeds sampling noise (point 1) or how many samples are worth drawing (point 2).
These points are treated formally elsewhere: simulation input uncertainty (Song, Xie, Nelson, Barton, Lam) and data-driven optimisation (Elmachtoub, Lan, Guigues) set distribution or data error against statistical error, Song notes and Lan derives the shift of the expected output or decision under a wrong or uncertain distribution (point 3).
None of that work involves a network or prices.
A targeted search of power systems vocabulary (epistemic uncertainty, p-boxes, evidence theory, bootstrap intervals on adequacy indices) found adequacy work showing that a short data record gives wide intervals on LOLE (Dent, Zachary, Wilson), epistemic parameter uncertainty propagated to adequacy bounds (Li and Zio) and to reliability by nested sampling over an outage rate (Awadallah and Milanovic), and interval-valued distribution parameters carried through AC load flow (Amiri); none compares that spread with Monte Carlo error, states a useful sample count, or reaches prices.
No paper found propagates the set of distributions the data support through a DC OPF to the distribution of realised LMPs (point 4); the closest, Fang 2019, prices uncertainty through duals.

Point key: 1 = distribution effect set against sampling error; 2 = useful sample count; 3 = mean shift from distribution error; 4 = load error to LMPs through a network.

## Table

| Paper | Distributions compared, how chosen | Output | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|
| Wu 2025 | 6 price uncertainty sets, hand-picked | battery profit, NYC prices | no, no se | no | no | no, prices direct |
| Hirsch 2026 | 7 price forecast models incl. Student-t + Gaussian copula, hand-picked | battery profit, CVaR | no, no se | no | no | no, prices direct |
| Maciejowska 2025 | 192 point price forecasts | battery profit | no | no | no | no, point forecasts |
| Abramova 2019 | 7 skewed four-parameter families chosen per spread by pinball loss, vs normal | battery P&L | partly, P&L se and tests, not MC | no | no | no, prices direct |
| Shenoy 2014 | normal vs normal plus exponential tail, hand-picked | load margin | no | no | no | no |
| Lowery 2012 | moments of wind error dropped or scaled x0.5, x2 | UC system cost | no | no | partly, cost minimum at true variance | partly, system, no LMPs |
| Zhang 2013 | versatile vs Gaussian vs Beta, fitted | dispatch cost | no | no | no | no |
| Bruninx 2014 | Gaussian, beta, Levy stable, fitted per bin | reserve reliability | no | no | no | no |
| Dent 2013 | empirical demand and wind, bootstrap of the record | LOLE, EFC | partly, data interval, no MC | no | no | no, single area |
| Zachary 2014 | 3 demand-wind dependence treatments, hand-picked; bootstrap | LOLE, EEU, EFC | partly, data interval, no MC | no | partly, from model assumption, not data | no, single bus |
| Wilson 2019 | GPD tail vs empirical vs independence; bootstrap | LoLE, EEU | partly, data interval, no MC | no | partly, from model choice, not data | no, single area |
| Li and Zio 2012 | possibility distributions from experts, hand-set | adequacy belief and plausibility bounds | no | no | partly, interval not mean | no, feeder balance only |
| Awadallah and Milanovic 2013 | one outage rate, uniform ±20% assumed, not fitted | probability of load curtailment, IEEE-RTS | no, no standard errors | no | yes in the numbers, not discussed as a shift | no, reliability only |
| Amiri 2021 | assumed ±5-10% intervals on normal, Weibull and beta parameters | bounds on AC load flow output CDFs, IEEE 14 and 118-bus | no | partly, 100 outer draws judged enough | no, range of means, not their average | partly, flows through a network, no prices |
| Roald 2015 | 5 distributions or classes, hand-picked | SCOPF violation, cost | no, analytic | no | no, parameters exact | partly, network flows, no prices |
| Muhlpfordt 2019 | sd scaled, uniform and Beta at matched moments | CC AC-OPF violation | no, no se | no | no | partly, network, no prices |
| Sundar 2019 | Gaussian design, 3 others out of sample | CC UC violation | no | no | no | partly, network, no prices |
| Bienstock 2014 | Gaussian design; other distributions, means and sd scaled | CC DC-OPF overload | no | no | no | partly, network, no prices |
| Li 2019 | ambiguity sets; bootstrap of mode estimate | DRCC OPF cost, reliability | partly, bootstrap spread, no se | no | partly | partly, network, no LMPs |
| Fang 2019 | Gaussian vs symmetric vs moment-only | U-LMPs, reserve revenue | no | no | no | partly, duals not realised LMPs |
| Ordoudis 2016 | Beta wind, mean, variance, correlation scaled | market cost, profits | no | no | partly, mean error raises cost | partly, LMPs computed, not reported |
| Costilla-Enriquez 2026 | k-NN conditional vs Gaussian net load error | reserves, NYISO-like | no, no se | no | no | no |
| Xie 2020 SUC | posterior predictive vs plug-in, mean uncertain | stochastic UC cost | partly, SAA error bounded | no | yes, in decision form (our inference) | partly, network, cost only |
| Song 2014 | fitted inputs, propagated | generic simulation | yes | partly, gamma diagnostic, no sample count | partly, bias noted and estimated, size not reported | no |
| Xie, Nelson, Barton 2020 | fitted inputs, propagated | generic simulation | yes | yes, decision rule | not stated in summary | no |
| Lam 2018; Ungredda 2020; Song 2025 | fitted inputs, propagated | generic simulation | partly | partly, budget split | not stated in summary | no |
| Guigues 2016 | truncated normals, hand-picked | risk measure of SAA value | yes, test against sampling error | yes, N tabulated | no | no |
| Elmachtoub 2023 | well-specified vs misspecified model, hand-chosen | decision regret | no, data error only | partly, data size n | partly, regret does not vanish | no |
| Lan 2025 | hand-chosen local tilts of the model | decision bias, regret | partly, misspecification vs data error | no | yes, decision bias | no |

## Entries

**Wu 2025.** Battery arbitrage profit depends strongly on how price uncertainty is represented.
Similar: battery context, NYC zone prices, several uncertainty models.
Different: prices modelled directly, no network; six hand-picked sets, no standard errors.
Number: expected profit 67.56 (normal) vs 165.48 (lognormal) chance constraint, 2022, Gamma = 0.6 (Table I, p.4; $ per Fig. 2 axis).

**Hirsch 2026.** Better dependence structure in probabilistic price forecasts gives better risk control in battery trading.
Similar: Student-t marginals with a Gaussian copula, close to our model; battery output.
Different: prices modelled directly; M = 2500 scenarios per day with no standard errors on profit; risk-neutral profit identical across the copula variants.
Number: LEAR-BS VaR exceedance 11 to 23% above nominal (pp.20-21).

**Maciejowska 2025.** Common forecast accuracy measures predict battery profit poorly.
Similar: asks which forecast property matters for a battery.
Different: point forecasts, not distributions.
Number: Spearman correlation with profit, RMSE -0.20 vs correlation measure 0.86 (Table 5, p.15).

**Abramova 2019.** Skewed conditional densities of price spreads improve battery scheduling over a normal density.
Similar: battery; skew-t type families (ST5 most reliable in the tails, p.18); the family is chosen from data; P&L standard errors and significance tests.
Different: prices modelled directly; parameters treated as exact; the tests use backtest days, not Monte Carlo error.
Number: total P&L 17.4% higher than normal at 10 EUR/MWh round-trip cost, no significant difference at 5 EUR/MWh (pp.32-33).

**Shenoy 2014.** A heavy tail in load forecast errors calls for a larger forecast margin than a normal model.
Similar: load forecast errors; a heavy-tailed model fitted to a finite record.
Different: point estimates of the tail, no intervals; load margin only, no network or prices.
Number: average margin 0.5785 GW vs 0.3872 GW for the normal (Table III, p.919).

**Lowery 2012.** Which moments of wind forecast error matter for stochastic unit commitment cost.
Similar: misstated distribution parameters propagated through a system optimisation.
Different: moments set by hand, mean not varied; 0.1% duality gap and no standard errors limit precision; cost, not prices.
Number: none in text; a 25% variance overestimate costs about the same as the true variance (p.766).

**Zhang 2013.** A versatile distribution fits wind errors better than Gaussian or Beta and lowers dispatch cost.
Similar: fitted error distributions compared on an economic output.
Different: in-sample benchmark, single interval, no network, no standard errors.
Number: $1.04 saved per 10 min vs Gaussian at 0.2 p.u. (p.3121).

**Bruninx 2014.** Heavy-tailed Levy stable fits size wind reserves more reliably than Gaussian.
Similar: confidence intervals on fitted parameters and a bias per bin.
Different: reliability only; the parameter intervals are not propagated.
Number: fitted alpha averages 1.638 with CI width about 0.2 (p.999).

**Dent 2013.** A finite historical record of demand and wind makes capacity value estimates uncertain, measurable by bootstrap.
Similar: data sampling uncertainty of the input distribution carried to a system output, reported as intervals.
Different: empirical distribution, no fitted family; LOLE is a direct sum, so there is no Monte Carlo error to compare with; no network or prices.
Number: 95% intervals on hindcast LOLE span a factor 1.4 to 4.2 (p.5).

**Zachary 2014.** The short record used to estimate the joint demand and wind distribution gives wide intervals on adequacy indices.
Similar: block bootstrap of the data (1000 samples, pp.9-10) propagated to LOLE, EEU and EFC; compares the data spread with other input uncertainties in MW (pp.13-14).
Different: empirical marginals; single bus, ignoring transmission (p.3); no Monte Carlo error; the mean shift reported comes from a model assumption, not data uncertainty.
Number: upper to lower ratio of the hindcast LOLE 95% interval is 4.6 at 30 GW wind (Fig. 2, p.10).

**Wilson 2019.** Fitting an extreme value tail to demand net of wind gives adequacy estimates with narrower intervals than the empirical distribution.
Similar: a fitted tail family; bootstrap intervals from seven seasons of data; model choice shifts the mean.
Different: single area balance, no network or prices; no Monte Carlo error; the bootstrap is not shown to shift the mean.
Number: long-run LoLE 5.08 h/season (EVT, 95% CI 1.92 to 9.37) vs 5.27 (empirical, 1.97 to 9.79) (Table II, p.7).

**Li and Zio 2012.** Epistemic uncertainty from expert judgement, carried by possibility distributions, gives belief and plausibility bounds on distribution system adequacy.
Similar: an outer loop over uncertain inputs (1000 iterations, p.23) around a Monte Carlo inner loop; reports how far the bounds sit from the single probabilistic estimate.
Different: epistemic inputs set by experts, not fitted to data; fitted Beta and Weibull parameters are point values (pp.20-22); output is an interval, not a mean; no standard errors; system balance with no lines or prices (pp.4-5).

**Awadallah and Milanovic 2013.** Nested sampling over an uncertain outage rate gives a higher and wider probability of load curtailment (PLC) than the plug-in at the mean rate; it is the closest power paper to ours in structure.
Similar: an outer loop over the parameter (50 draws) around an inner Monte Carlo (10,000 samples) on IEEE-RTS (p.3); averaging over the parameter raises the mean PLC, which is our point 3 in numbers, though the paper reads the result only as underestimated uncertainty (p.4).
Different: the parameter uncertainty is assumed, uniform ±20% (0.016 to 0.024 per year) on one outage rate, not fitted to data (Table I, p.3); no Monte Carlo standard error and no sample count rule; no prices or LMPs.
Number: plug-in at rate 0.02 gives mean PLC 0.0047, sd 0.0008; averaged over the rate, mean 0.0069, sd 0.0021 (Table II, p.4); belief 0.0011 and plausibility 0.0239, taken as the min and max of the 50 inner means (Table III, p.5).
(our inference) With 10,000 inner draws and PLC near 0.005, the binomial standard error of one inner estimate is about sqrt(0.005/10000) ≈ 0.0007, close to the plug-in sd of 0.0008.
A 47% rise in the mean and a belief to plausibility range of 0.0011 to 0.0239 look large for a ±20% change in one rate, so part of what the paper attributes to the parameter may be Monte Carlo error.
Separating these two is what our n* does.

**Amiri 2021.** Interval-valued parameters of the input distributions (a parameterized p-box) give lower and upper bounds on the CDFs of AC load flow outputs, with far fewer solves than double-loop sampling.
Similar: load (and wind and solar) uncertainty propagated through a network; a double-loop reference with an outer loop over parameters (100 draws) and an inner Monte Carlo of up to 10,000 samples (pp.3-4; Tables 9-10, p.7).
Different: intervals assumed, ±10% on normal means and ±5% on Weibull and beta parameters, not fitted (p.4); output is the range of CDFs and means over the parameters, not their average, so no mean shift is computed; sampling error is neither reported nor compared with the parameter spread; outputs are flows, voltages and angles, not prices or LMPs (p.4).
Number: on the 118-bus case the range of output means "includes both negative and positive values" (p.5); the proposed method needs 69 solves per point for the 14-bus case and 215 for the 118-bus case (pp.4-5).

**Roald 2015.** Security constrained OPF with chance constraints under five distributional assumptions on the 118-bus system.
Similar: network; forecast error data; the assumed distribution changes cost and violations.
Different: mean and covariance taken as exact; analytic reformulation, no sampling; violations evaluated in sample (our inference, per summary); no prices.
Number: empirical violation probability at a 0.1 target ranges from 0.0025 to above 0.15 across the five assumptions (Fig. 3a, pp.5-6).

**Muhlpfordt 2019.** Polynomial chaos chance-constrained AC-OPF, tested out of sample.
Similar: network; out-of-sample tests under distributions other than the design one.
Different: constraint satisfaction, no prices, no standard errors.
Number: across the distributions tried (sd scaled by 0.5 and 1.5, uniform and Beta(3,3) at matched moments), satisfaction ranges from about 0.75 to 0.98 against a 0.85 target (Figs. 3-4, p.9).

**Sundar 2019.** Gaussian N-1 chance-constrained UC stays safe under other distributions with matched moments.
Similar: network, out-of-sample tests.
Different: violations only, 1000 samples, no standard errors; names parameter estimation error as future work.
Number: worst line violation 0.2531% (Weibull) and 0.0732% (Logistic), against a 10% target (Table III, p.9).

**Bienstock 2014.** Chance-constrained DC-OPF with Gaussian errors, tested under other distributions.
Similar: network; tests include shifted means and sd.
Different: overloads, not prices; no standard errors.
Number: at matched moments the overload probability ranges from 0.0165 to 0.0457 against a 0.0227 target (Fig. 3.8, p.31); with means or sd scaled by 25%, the maximum overload reaches up to 15% (Fig. 3.9).

**Li 2019.** Distributionally robust chance-constrained OPF with a misspecified mode.
Similar: bootstraps the estimated parameter (100 groups of 500) and shows its effect on cost and reliability on a 30-bus network.
Different: min/avg/max only, no standard errors; no LMPs.
Number: minimum joint reliability 82.60% at the lowest mode estimate vs a 95% target (Table IV).

**Fang 2019.** Uncertainty components of LMPs (U-LMPs) under distributionally robust chance constraints.
Similar: closest to point 4; prices on 5-bus and 118-bus networks from CAISO errors under three uncertainty models.
Different: prices are duals of the chance-constrained OPF, not a distribution of realised LMPs; no parameter perturbation; no standard errors.
Number: reserve revenue $1,095.5 (Gaussian) vs $4,139.7 (distributionally robust).

**Ordoudis 2016.** Errors in estimated wind mean, variance and correlation raise market cost, least under stochastic dispatch.
Similar: parameters scaled 0.6 to 1.4; LMPs computed under three market designs.
Different: LMPs reported only through profits; no standard errors.
Number: a 40% mean overestimate raises cost 11.7% (conventional design) (Fig. 1, p.4).

**Costilla-Enriquez 2026.** A Gaussian net load error model underestimates reserve risk compared with a conditional nonparametric model.
Similar: NYISO-based net load errors.
Different: synthetic data; reserves, no prices; averages over 100 splits, no standard errors.
Number: Gaussian underestimates risk by about 26 to 35% on average (Fig. 9, p.8).

**Xie 2020 SUC.** Scheduling with posterior predictive scenarios beats plugging in the fitted distribution.
Similar: propagates parameter uncertainty in the mean; the gain is point 3 in decision form (our inference); shrinks with more data.
Different: cost only, no LMPs.
Number: 8.8 to 15.4% savings on 6-bus with one data point (Table 6); 0.11 to 2.60% on 118-bus with ten (Table 9).

**Song 2014.** Tutorial on input uncertainty: fitted inputs add variance and bias to simulation output.
Similar: point 1; the diagnostic gamma = sigma_I/(sigma/sqrt n) gives input uncertainty in units of the simulation standard error (p.167, from Ankenman and Nelson 2012), and a large gamma means more data is needed (p.172).
The paper gives no sample count; n* = (sigma/sigma_I)^2, the n at which gamma = 1, is our inference.
Point 3 in part: the bias E[eta(F_hat)] - eta(F) is nonzero when eta is nonlinear (p.165); it is estimated as b* and used in a weight (p.172), but its size is not reported.
Different: independent univariate inputs; the metamodel and delta methods assume local linearity (p.170), and nothing is said about discontinuous outputs such as our piecewise constant prices; no network.
Number: gamma_hat = 17.48 widened a 0.99 ± 0.04 s interval to half-width 0.63 s.

**Xie, Nelson, Barton 2020.** Total variance splits into input and metamodel parts; collect data or simulate more depending on which dominates.
Similar: points 1 and 2; input uncertainty "can overwhelm the simulation error" (p.2).
Different: generic simulation, no network.

**Lam 2018; Ungredda 2020; Song 2025.** Budget split between data collection and simulation; the best split is interior and problem dependent.
Similar: point 2 loosely; Lam takes B/n to infinity so Monte Carlo error washes out against data error (p.24).
Different: no network, no prices.

**Guigues 2016.** Central limit theorems for estimated risk measures give tests that compare risk-averse programs under different distributions.
Similar: points 1 and 2; a difference between distributions counts only if it exceeds the sampling error of the estimate, and the sample size needed is tabulated.
Different: hand-picked truncated normals; no parameter uncertainty; no network.
Number: the nonasymptotic test needs N up to 110,000 for zero type II error (Table 5, p.28).

**Elmachtoub 2023.** Fitting a model then optimising beats sample average approximation when the model is right, and the order reverses when it is wrong.
Similar: a wrong distribution leaves a decision loss that does not vanish with more data (Thm 3, p.20).
Different: decision regret, not an expected output; data error only, no Monte Carlo error; no network.

**Lan 2025.** Under small misspecification, the choice of data-driven method is a tradeoff between decision bias and variance.
Similar: point 3; misspecification shifts the expected decision by an explicit bias (Thm 1, p.7); regimes are set by whether misspecification exceeds statistical error from finite data (Def. 2, p.6), which is data error, not Monte Carlo error (our inference).
Bias is zero when the perturbation lies in the span of the model's score (Thm 5, p.8).
Different: hand-chosen tilts; no network.

Also checked, same pattern as Bienstock (network, violations or cost, no prices, no standard errors): Lubin 2016, Mieth 2018, Yi 2025.

## To add

From `notes/lit_search_distribution_comparison.md`, not downloaded; each is described from its abstract (or a search snippet) only.

- Mauch et al., CMU CEIC-13-07: day-ahead reserves on ERCOT and MISO depend on wind and load forecast values. Abstract only; working paper marked "do not cite".
- Mauch et al., CMU CEIC-12-06: logit-normal model of wind forecast errors. Abstract only; same status.
- Xu, Wu, Yang, Wang, arXiv:1905.09480: Cauchy wind errors in chance-constrained dispatch; comparison with other distributions not seen. Abstract only, truncated.
- Chen, Zhang, Song, arXiv:2201.10336: Gaussian mixture chance-constrained DC-OPF for non-Gaussian errors; proposes a method, no comparison stated. Abstract only.
- Lebedev et al., arXiv:2509.19417: price forecast uncertainty from model and distribution choices; forecasting, no downstream output. Abstract only.
- Patron et al., arXiv:2510.27528: storage scheduling; a heavy-tailed Student-t raises CVaR compared with normal. Search snippet only; abstract not checked for this.
- Noori et al., arXiv:2409.00367: Wasserstein radius against cost and violation for storage; the abstract does not state the sweep. Abstract only.
- Khorramdel et al.: chance-constrained dispatch under several distributions. Title only; no open PDF found.

## How probabilistic LMP studies treat the input distribution (checked 2026-12-16)

Checked against references/summaries and references/text (quotes from text unless marked).

| Paper | Input distribution and parameter source | Parameter or family uncertainty | MC error | Output checked against realised prices |
|---|---|---|---|---|
| li2007, li2007a, libo2009 | Deterministic load (CLL sweeps) | No (libo2009 lists load uncertainty as future work, p. 921) | n/a | No |
| bo2012 | Normal, sd = 5% of forecast, assumed from prior work | sd swept over 5/3/1%; the deterministic-LMP bin probability "increases considerably with a smaller standard deviation" | Analytic, no sampling | No |
| ji2017 | Gaussian random walk or AR(1) wind, covariance assumed | σ² sweep only (Brier, reliability diagrams); "good resolution at the expense of reliability" | 10^4 samples, no se | Against simulated realisations only |
| zhou2010 | Deterministic map only | No | n/a | Point prediction against simulated LMPs |
| zhou2011 | Empirical SPR frequencies weighted around a point forecast (NYISO) | No | No sampling | RMSE and MAPE against actual; intervals plotted, not calibrated |
| fang2019 | Gaussian or moment-only, fitted to 8760 CAISO hours | Compares Gaussian, symmetric and distribution-free; "robust to the distribution uncertainty" | No se | Violation probabilities out of sample |
| khanpour2026 | Subgaussian or Gaussian demand error at 1% of demand, assumed (output is emissions, not LMP) | Scale swept 0.12% to over 4% | 5000 draws; "within Monte Carlo error" | No |
| wheeler2026 | Bernoulli or MRF queue, fitted to ERCOT queue; correlations set by hand | Fit spread shown separately, not propagated; "primary limitation ... is the reliability of the distribution characterization" | se reported, 1–3% | No |

Statistical price forecasting:
- oconnor2026 (review), §3: "This review focuses primarily on aleatoric uncertainty"; epistemic uncertainty is defined and set aside. Conformal coverage holds "under exchangeability", but "exchangeability is often violated" (l.1664-1672).
- hirsch2026: no parameter uncertainty analysis; CRPS, ES, VaR and Diebold-Mariano on realised prices; no MC se for its 2500 scenarios.
- maciejowska2025: "To reduce the uncertainty related to parameter estimation" uses a committee of 10 networks (l.337-339).
- oconnor2025: conformal and ensembles; parameter uncertainty not discussed.

Conclusion: model-based probabilistic LMP studies assume the error scale and sweep it over an arbitrary range, reporting a sensitivity, not an uncertainty. None ties the range to data or compares it with Monte Carlo error. Statistical forecasters set epistemic uncertainty aside and rely on calibration on realised prices, which needs exchangeability.
