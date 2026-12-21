# Literature search: comparing uncertainty models and the effect on a downstream outcome (2026-12-13)

All descriptions are from abstracts only (arXiv API text or the first page of the PDF).
Identifiers were verified against the arXiv API (arXiv entries) or CrossRef (Shenoy, Guigues).
Marks (a)-(d): (a) distribution error vs MC error, (b) how many samples, (c) expected value shifts, (d) load uncertainty to prices through a network.
Result: the search found few papers that match the brief closely. None of the abstracts suggests (a), (b) or (d). Several suggest (c) loosely.

## Downloaded

### roald2015.pdf
Roald, Oldewurtel, Van Parys, Andersson, "Security constrained optimal power flow with distributionally robust chance constraints", arXiv:1508.06061 (2015). Verified on arXiv API; the published venue was not checked.
- Compared: chance-constraint reformulations under different assumptions on the forecast error distribution (normal vs mean-covariance-only distributionally robust), IEEE 118-bus with European data.
- Outcome: empirical violation probability and operational cost.
- Finding: the reformulations are compared on both; line flows and generator outputs can be close to normal even when injections are not.
- Marks: loosely (c) (cost differs by assumption). Abstract only.

### abramova2019.pdf
Abramova, Bunn, "Estimating dynamic conditional spread densities to optimise daily storage trading of electricity", arXiv:1903.06668 (2019). Verified on arXiv API.
- Compared: dynamic skewed-t and similar densities for hourly price spreads, specification chosen by pinball loss.
- Outcome: optimal daily battery schedule and arbitrage risk.
- Abstract does not state a comparison with a normal density or a profit figure. A search snippet said backtests show higher profit than normal densities; I did not verify that in the paper.
- Marks: none confirmed from the abstract.

### elmachtoub2023.pdf
Elmachtoub, Lam, Zhang, Zhao, "Estimate-then-optimize versus integrated-estimation-optimization versus sample average approximation: a stochastic dominance perspective", arXiv:2304.06833 (2023). Verified on arXiv API.
- Compared: fitting a parametric model then optimizing, vs integrated estimation, vs SAA, under well-specified and misspecified model classes.
- Outcome: regret of the decision.
- Finding: estimate-then-optimize beats the others asymptotically when the model class is well specified; SAA does best under misspecification, and the reverse holds when well specified.
- Marks: none of (a)-(d); the clearest stochastic-programming result on the family-vs-parameter question.

### lan2025.pdf
Lan, Liao, Elmachtoub, Kroer, "The bias-variance tradeoff in data-driven optimization: a local misspecification perspective", arXiv:2510.18215 (2025). Verified on arXiv API.
- Compared: SAA, integrated and estimate-then-optimize when the model is nearly well specified.
- Outcome: decision bias, variance, regret.
- Finding: a bias-variance tradeoff whose balance depends on the degree of misspecification; explicit expressions identify which misspecification directions matter.
- Marks: loosely (c) (decision bias from misspecification).

### guigues2016.pdf
Guigues, Krätschmer, Shapiro, "Statistical inference and hypotheses testing of risk averse stochastic programs", arXiv:1603.07384 (2016); published as SIAM J. Optim. 2018, doi:10.1137/16M1104639 (CrossRef verified; title changed).
- Compared: optimal values of risk-averse stochastic programs under several candidate input distributions, via CLT-based tests.
- Outcome: SAA optimal value, with sampling-error-aware tests.
- Finding: the tests are used to choose among distributions; asymptotic tests beat non-asymptotic ones in simulations.
- Marks: (a) loosely, since the tests separate distribution differences from sampling noise.

### shenoy2014.pdf
Shenoy, Gorinevsky, "Risk adjusted forecasting of electric power load", 2014 American Control Conference, doi:10.1109/ACC.2014.6859465 (CrossRef verified). Open PDF from the author's Stanford page.
- Compared: extreme-value long-tail model vs normal model of load forecast errors, US utility data.
- Outcome: forecast margin needed for one exceedance event per year.
- Finding: the long-tail model yields a 50% larger margin than the normal model.
- Marks: loosely (c) (tail statistic shifts with family). Load, not prices.

### qin2013.pdf
Qin, Zhang, Rajagopal, "Risk limiting dispatch with ramping constraints", arXiv:1305.4372 (2013). Verified on arXiv API.
- Compared: chance-constrained dispatch vs MPC controller on real renewable data.
- Outcome: dispatch performance.
- Finding: the chance-constrained dispatch is robust to changes in the probability distribution of the renewables.
- Marks: weak match; abstract only.

## Found, no download needed
Already have: Wu 2025 (wu2025.pdf), Hirsch and Ziel 2026 (arXiv:2604.19580), Maciejowska 2025 (arXiv:2511.13616; BESS income only weakly correlated with RMSE/MAE), Lowery 2012, Zhang 2013, Bruninx 2014, Mühlpfordt 2019, Sundar 2019, Costilla-Enriquez 2026 (arXiv:2608.08217: nonparametric vs Gaussian reserves, tail-risk distortion), Li 2019, Hodge 2013 (NREL load error distributions), Ordoudis 2016, Bienstock 2014, Bo and Li 2009/2012 (LMP not normal even when load is normal).

## Relevant but skipped
- Mauch, Apt, Carvalho, Jaramillo, CMU working paper CEIC-13-07 (day-ahead reserves, ERCOT/MISO; abstract: required capacity depends on wind and load forecast values). Marked "do not cite"; no open journal version seen.
- Mauch et al., CEIC-12-06 (logit-normal model of wind forecast errors; abstract only). Same status.
- Xu, Wu, Yang, Wang, arXiv:1905.09480 (Cauchy wind errors in chance-constrained dispatch; abstract truncated, comparison with other families not seen).
- Chen, Zhang, Song, arXiv:2201.10336 (Gaussian mixture CC-DC-OPF for non-Gaussian errors; abstract proposes a method, no comparison).
- Lebedev et al., arXiv:2509.19417 (price forecast uncertainty from model and distributional choices; forecasting, not downstream outcome).
- Patrón et al., arXiv:2510.27528 (storage scheduling; a search snippet says a heavy-tailed Student-t raises CVaR vs normal; abstract not checked for that).
- Noori et al., arXiv:2409.00367 (Wasserstein radius vs cost and violation, storage; abstract does not state the sweep).
- Khorramdel et al., chance-constrained dispatch with several distributions (journal, no open PDF seen; title only).
- Bo and Li 2009 (Impact of load forecast uncertainty on LMP), PSCE; already in references as Li_Bo_2009 / Bo2012.
