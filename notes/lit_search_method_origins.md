# Literature search: where each of our methods comes from (2026-11-23)

Scope: original and standard references, plus key modern ones, for the five methods used in `lmp_sensitivity.tex`: boundary flux, likelihood ratio, delta method, nested simulation, importance sampling.
Nothing was read in full at first; one-line summaries come from titles, abstracts and general knowledge of the papers, so check each before citing.
Read in full on 2026-11-23 (see `literature.md`, "Fifteen method papers"): sun2011, glynn1990, hesterberg1995, flanders1973, hong2010, uryasev1994, vehtari2024, stock1998, patton2011, cheng2004, fayherriot1979, chetty2014, pesaran2007, lang2020 (cheng1997 is unread). Corrections from that reading are marked "Read 2026-11-23".
All DOIs below were checked against CrossRef on 2026-11-23 (title, venue, year, authors match); the PSIS paper was checked against the arXiv API.
Books carry a DOI where CrossRef has one, otherwise publisher and year.
Not repeated from `literature.md` (already summarised there): henrion2012, vanackooij2014/2017, peng2018, ren2024, mohamed2020, song2014, feng2019.
Listed in `literature.md` only as identifiers, and given a short entry here because they are the standard citations: Glynn (1990), Cheng & Holland (1997), Zouaoui & Wilson (2003), Feng & Song (2025).

How the notes use each method (from `lmp_sensitivity.tex`): the boundary flux is the facet-integral derivative from the region map (Sec. on regions, lines ~1290–1330); the likelihood ratio and importance reweighting are the sampling estimators (lines ~620–660); the delta method gives the parameter-uncertainty band $B$ and nested sampling estimates $\sigma_I$ directly (lines ~3494–3545); importance sampling with a defensive mixture targets load shedding (lines ~3890–3975).

## 1. Boundary flux (transport theorem, smoothed perturbation analysis, weak derivatives, push-out)

### flanders1973 — Flanders, Differentiation under the integral sign, Amer. Math. Monthly 80(6):615–627, 1973, doi:10.1080/00029890.1973.11993339
- Does: expository account of the Leibniz rule in n dimensions, i.e. the Reynolds transport theorem: derivative of an integral over a moving region = volume term + surface integral of the integrand times the normal boundary velocity.
- Relation to us: a citable mathematical source for the identity behind our facet flux ($\partial_\theta E[\pi] = $ sum over facets of price jump × density × normal velocity). Reynolds' own 1903 text is a book with no checkable identifier (see the unverified list).

### gong1987 — Gong, Ho, Smoothed (conditional) perturbation analysis of discrete event dynamical systems, IEEE TAC 32(10):858–866, 1987, doi:10.1109/TAC.1987.1104464
- Does: introduces smoothed perturbation analysis (SPA): condition on part of the randomness so the sample performance becomes smooth, then differentiate; this recovers the jump contributions that infinitesimal perturbation analysis misses.
- Relation to us: the simulation-literature origin of "derivative of a discontinuous performance = conditional jump × crossing rate". Our facet flux is SPA with the conditioning done exactly by the region map.

### glasserman1990 — Glasserman, Gong, Smoothed perturbation analysis for a class of discrete-event systems, IEEE TAC 35(11):1218–1230, 1990, doi:10.1109/9.59807
- Does: general conditions under which SPA is unbiased, for a class of discrete-event systems.
- Relation to us: conditions for unbiasedness to cite alongside our own regularity assumptions (non-degenerate facets, smooth density).

### fu2013 — Fu, Gong, Hu, Li, Smoothed perturbation analysis: a retrospective and prospective look, in Stochastic Simulation Optimization for Discrete Event Systems (World Scientific), pp. 25–44, 2013, doi:10.1142/9789814513012_0002
- Does: review of SPA over 25 years and its relation to other gradient estimators.
- Relation to us: one modern pointer for SPA, if a single review is wanted.

### rubinstein1992 — Rubinstein, Sensitivity analysis of discrete event systems by the "push out" method, Ann. Oper. Res. 39(1):229–250, 1992, doi:10.1007/BF02060943
- Does: moves the parameter out of the performance function and into the density by a change of variables, after which the score function applies.
- Relation to us: origin of the "push-out" idea that ren2024 generalises; it is the bridge between our flux form and our likelihood-ratio form.

### pflug1996 — Pflug, Optimization of Stochastic Models: The Interface Between Simulation and Optimization, Kluwer, 1996, doi:10.1007/978-1-4613-1449-3
- Does: book treatment of weak (measure-valued) derivatives: $\partial_\theta f_\theta = c_\theta (f^+_\theta - f^-_\theta)$, giving an unbiased gradient from two ordinary expectations.
- Relation to us: standard source for the measure-valued estimator that mohamed2020 recommends when parameters are few; it needs only price evaluations, so it is a candidate check on the flux.

### heidergott2008 — Heidergott, Vázquez-Abad, Measure-valued differentiation for Markov chains, JOTA 136(2):187–209, 2008, doi:10.1007/s10957-007-9297-7
- Does: weak-derivative gradient estimation for Markov chains, with conditions and variance comparisons.
- Relation to us: modern statement of measure-valued differentiation; less relevant than heidergott2010 for a static problem.

### heidergott2010 — Heidergott, Vázquez-Abad, Pflug, Farenhorst-Yuan, Gradient estimation for discrete-event systems by measure-valued differentiation, ACM TOMACS 20(1):1–28, 2010, doi:10.1145/1667072.1667077
- Does: practical measure-valued estimators for standard distributions, with common-random-number coupling.
- Relation to us: the modern citation for weak derivatives as an estimator.

### hong2009 — Hong, Estimating quantile sensitivities, Oper. Res. 57(1):118–130, 2009, doi:10.1287/opre.1080.0531
- Does: writes the derivative of a quantile through the derivative of a probability, and the latter as a conditional expectation on the boundary.
- Relation to us: relevant if we report sensitivities of price quantiles (battery operators' tails) rather than means.

### hong2010 — Hong, Liu, Pathwise estimation of probability sensitivities through terminating or steady-state simulations, Oper. Res. 58(2):357–370, 2010, doi:10.1287/opre.1090.0739
- Does: $\partial_\theta P(h(X,\theta) \le y) = -\partial_y E[\partial_\theta h \cdot 1\{h \le y\}]$: the boundary term turned into a derivative in the threshold, estimated pathwise.
- Relation to us: the probability (indicator) version of our flux; each price region's probability derivative has this form. Read 2026-11-23: the representation is $p_y' = -f(y,\theta) E[L' \mid L = y]$ (Eqs. 1–2, p. 359); the estimator needs a nonzero pathwise derivative $L'$, which is zero almost everywhere for LMPs, so cite it for the boundary representation only.

### liu2011 — Liu, Hong, Kernel estimation of the Greeks for options with discontinuous payoffs, Oper. Res. 59(1):96–108, 2011, doi:10.1287/opre.1100.0844
- Does: estimates sensitivities of expectations of discontinuous payoffs by kernel-smoothing the boundary term.
- Relation to us: closest analogue in finance to a piecewise-constant price; a map-free alternative to our flux that trades bias for variance.

### fu2006 — Fu, Gradient estimation, Ch. 19 in Handbooks in OR & MS 13 (Simulation), Elsevier, pp. 575–616, 2006, doi:10.1016/S0927-0507(06)13019-4
- Does: standard survey of IPA, SPA, LR/score function, weak derivatives and finite differences.
- Relation to us: one survey citation covering methods 1 and 2 together.

## 2. Likelihood ratio / score-function gradient estimators

### rubinstein1986 — Rubinstein, The score function approach for sensitivity analysis of computer simulation models, Math. Comput. Simul. 28(5):351–379, 1986, doi:10.1016/0378-4754(86)90072-8
- Does: the score function method: $\partial_\theta E_\theta[Y] = E_\theta[Y \partial_\theta \ln f_\theta]$ for simulation outputs.
- Relation to us: one of the two Western origins of our likelihood-ratio estimator (with Glynn).

### glynn1987 — Glynn, Likelihood ratio gradient estimation (CrossRef title has a typo), Proc. WSC 1987, pp. 366–375, doi:10.1145/318371.318612
- Does: early overview of likelihood-ratio gradients for stochastic simulation.
- Relation to us: earlier conference version; cite glynn1990 instead.

### reiman1989 — Reiman, Weiss, Sensitivity analysis for simulations via likelihood ratios, Oper. Res. 37(5):830–844, 1989, doi:10.1287/opre.37.5.830
- Does: likelihood-ratio derivatives for simulations, including regenerative and queueing settings.
- Relation to us: the standard co-citation for the method.

### glynn1990 — Glynn, Likelihood ratio gradient estimation for stochastic systems, Commun. ACM 33(10):75–84, 1990, doi:10.1145/84537.84552
- Does: the standard reference: LR gradients for static and dynamic systems, variance growth with horizon, conditions for unbiasedness.
- Relation to us: primary citation for our likelihood-ratio estimator. Its unbiasedness needs no smoothness of the output, which is why it works for piecewise-constant prices. Read 2026-11-23: it is a standard exposition, not the origin; it credits Rubinstein (1986) and Reiman and Weiss (1989) as earlier sources "in less general settings", so cite those alongside it.

### lecuyer1990 — L'Ecuyer, A unified view of the IPA, SF, and LR gradient estimation techniques, Manage. Sci. 36(11):1364–1383, 1990, doi:10.1287/mnsc.36.11.1364
- Does: shows IPA, score function and LR as cases of one framework, differing in what depends on the parameter (the sample path or the measure).
- Relation to us: justifies treating our flux (parameter in the boundary) and likelihood ratio (parameter in the density) as two representations of the same derivative.

### glynn1995 — Glynn, L'Ecuyer, Likelihood ratio gradient estimation for stochastic recursions, Adv. Appl. Probab. 27(4):1019–1053, 1995, doi:10.2307/1427933
- Does: LR gradients for Markov recursions, with conditions and variance results.
- Relation to us: only if the forecast-error model becomes a time series (AR errors); otherwise background.

### williams1992 — Williams, Simple statistical gradient-following algorithms for connectionist reinforcement learning, Mach. Learn. 8(3–4):229–256, 1992, doi:10.1007/BF00992696
- Does: REINFORCE, the same score-function estimator, in machine learning.
- Relation to us: name clash only ("REINFORCE" = likelihood ratio); cite if readers come from ML.

### asmussen2007 — Asmussen, Glynn, Stochastic Simulation: Algorithms and Analysis, Springer, 2007, doi:10.1007/978-0-387-69033-9
- Does: textbook; Ch. VII covers derivative estimation (LR, IPA, weak derivatives); Ch. V–VI importance sampling and rare events.
- Relation to us: one textbook covering methods 1, 2 and 5.

### glasserman2003 — Glasserman, Monte Carlo Methods in Financial Engineering, Springer, 2003, doi:10.1007/978-0-387-21617-1
- Does: textbook; Ch. 7 on sensitivity estimates (pathwise vs. likelihood ratio, failure of pathwise for discontinuous payoffs); Ch. 4.6 importance sampling.
- Relation to us: the standard source for "pathwise derivatives fail for discontinuous payoffs; use LR", the same point as our zero-almost-everywhere LMP gradients.

## 3. Delta method and input uncertainty

### oehlert1992 — Oehlert, A note on the delta method, Am. Stat. 46(1):27–29, 1992, doi:10.1080/00031305.1992.10475842
- Does: short statement of the first- and second-order delta method and when it fails.
- Relation to us: a short citable statement for the linearisation $Q(\hat\theta) - Q(\theta_0) \approx g^\top(\hat\theta - \theta_0)$.

### verhoef2012 — Ver Hoef, Who invented the delta method?, Am. Stat. 66(2):124–127, 2012, doi:10.1080/00031305.2012.687494
- Does: history; traces the method to the 1930s–40s (per its abstract, Dorfman 1938, before Cramér 1946).
- Relation to us: only if an origin footnote is wanted.

### vandervaart1998 — van der Vaart, Asymptotic Statistics, Cambridge University Press, 1998, doi:10.1017/CBO9780511802256
- Does: textbook; Ch. 3 gives the delta method with conditions.
- Relation to us: the standard textbook citation for the delta method.

### cheng1997 — Cheng, Holland, Sensitivity of computer simulation experiments to errors in input data, J. Stat. Comput. Simul. 57(1–4):219–241, 1997, doi:10.1080/00949659708811809
- Does: origin of the delta-method input-uncertainty band: variance of the simulation output from estimated input parameters is $g^\top \Sigma_\theta g$, with $g$ estimated by simulation.
- Relation to us: exactly our band $B$; primary citation for the delta method in the input-uncertainty sense. Read 2026-11-23: not read; cheng2004 states the formula (eq. 10, p. 347) and credits it to this paper.

### cheng2004 — Cheng, Holland, Calculation of confidence intervals for simulation output, ACM TOMACS 14(4):344–362, 2004, doi:10.1145/1029174.1029176
- Does: compares delta-method, bootstrap and two-point methods for intervals that include input uncertainty.
- Relation to us: support for comparing our delta band against nested sampling, which this paper does with bootstrap. Read 2026-11-23: it states V_p = gᵀVg (eq. 10, p. 347) and the estimator (eq. 15) with g by finite differences, but credits the derivation to Cheng and Holland 1997; so cite it as the checked statement of the formula, together with cheng1997.

### zouaoui2003 — Zouaoui, Wilson, Accounting for parameter uncertainty in simulation input modeling, IIE Trans. 35(9):781–792, 2003, doi:10.1080/07408170304413
- Does: Bayesian model averaging: draw input parameters from the posterior, run replications at each, split output variance into parameter and stochastic parts.
- Relation to us: the input-uncertainty source of our nested decomposition $\operatorname{Var} = \sigma_I^2 + \sigma_Q^2/R$.

### barton2012 — Barton, Tutorial: input uncertainty in output analysis (CrossRef title has a typo), Proc. WSC 2012, pp. 1–12, doi:10.1109/WSC.2012.6465266
- Does: tutorial on input uncertainty: delta method, bootstrap, Bayesian approaches.
- Relation to us: alternative tutorial citation to song2014.

### lin2015 — Lin, Song, Nelson, Single-experiment input uncertainty, J. Simul. 9(3):249–259, 2015, doi:10.1057/jos.2015.2
- Does: estimates the input-uncertainty variance from one experiment with a fitted metamodel, avoiding nested runs.
- Relation to us: the same aim as our delta band from one set of OPF solves.

### song2015 — Song, Nelson, Quickly assessing contributions to input uncertainty, IIE Trans. 47(9):893–909, 2015, doi:10.1080/0740817X.2014.980869
- Does: attributes input-uncertainty variance to each input distribution.
- Relation to us: the per-group split we do (bias only vs. all groups) in the 118-bus runs.

### lam2016 — Lam, Advanced tutorial: input uncertainty and robust analysis in stochastic simulation, Proc. WSC 2016, pp. 178–192, doi:10.1109/WSC.2016.7822088
- Does: tutorial linking input uncertainty to robust (worst-case over a divergence ball) analysis.
- Relation to us: connects the band $B$ to the KL worst-case bounds in `lmpsens/estimators.py`.

### corlu2020 — Corlu, Akcay, Xie, Stochastic simulation under input uncertainty: a review, Oper. Res. Perspect. 7:100162, 2020, doi:10.1016/j.orp.2020.100162
- Does: review of frequentist and Bayesian input-uncertainty methods.
- Relation to us: one modern review citation.

## 4. Nested simulation (outer parameter draws, inner Monte Carlo)

Name clash: "nested sampling" in statistics is Skilling's evidence algorithm (skilling2006 below), unrelated to ours. The simulation literature calls our scheme **nested simulation** (or two-level simulation). The notes, slides and outline were renamed to "nested simulation" on 2026-11-23.

### lee2003 — Lee, Glynn, Computing the distribution function of a conditional expectation via Monte Carlo: discrete conditioning spaces, ACM TOMACS 13(3):238–258, 2003, doi:10.1145/937332.937334
- Does: outer draws of a conditioning variable, inner samples of the output; bias from inner noise and the optimal outer/inner split.
- Relation to us: an origin of the nested scheme; our outer variable is $\theta$.

### gordy2010 — Gordy, Juneja, Nested simulation in portfolio risk measurement, Manage. Sci. 56(10):1833–1848, 2010, doi:10.1287/mnsc.1100.1213
- Does: nested simulation for VaR/ES; bias of order 1/(inner sample size); optimal inner size grows as the budget to the 1/3 power; jackknife bias correction.
- Relation to us: the standard nested-simulation citation; their allocation is for tail risk, not variance.

### sun2011 — Sun, Apley, Staum, Efficient nested simulation for estimating the variance of a conditional expectation, Oper. Res. 59(4):998–1007, 2011, doi:10.1287/opre.1110.0932
- Does: estimates $\operatorname{Var}(E[Y \mid \theta])$ by outer draws and inner replications, with the ANOVA bias correction (subtract mean within-variance / $R$), and derives the budget split between outer and inner samples.
- Relation to us: this is our estimator $\sigma_I^2 = \operatorname{Var}_k(\bar Q_k) - \overline{s_k^2}/R$ and our $R^*$ question. Primary citation for the nested band; compare their optimal split with our $R^* = \sigma_Q^2/\sigma_I^2$ before claiming it as new. Read 2026-11-23: their optimal inner size is $n^* = 1 + \sqrt{2E[V^2]/(\sigma_M^4(\kappa_M - 1))}$ (Eq. 12, p. 1001), with $V$ the inner variance and $\sigma_M^2$, $\kappa_M$ the variance and kurtosis of the conditional mean. For a Gaussian conditional mean and constant inner variance this is $1 + \sigma_Q^2/\sigma_I^2$ in our notation, so our $R^*$ is their special case without the $+1$ and the kurtosis term; not new.

### broadie2011 — Broadie, Du, Moallemi, Efficient risk estimation via nested sequential simulation, Manage. Sci. 57(6):1172–1194, 2011, doi:10.1287/mnsc.1110.1330
- Does: allocates inner samples adaptively to outer scenarios near the risk threshold.
- Relation to us: relevant if the band is wanted for a tail probability (where our nested band exceeded the delta band).

### hong2017 — Hong, Juneja, Liu, Kernel smoothing for nested estimation with application to portfolio risk measurement, Oper. Res. 65(3):657–673, 2017, doi:10.1287/opre.2017.1591
- Does: replaces inner averages by kernel regression across outer scenarios, so few inner samples suffice.
- Relation to us: an alternative to our control variate; pools information across $\theta$ draws.

### andradottir2016 — Andradóttir, Glynn, Computing Bayesian means using simulation, ACM TOMACS 26(2):1–26, 2016, doi:10.1145/2735631
- Does: the posterior mean of a simulation output via outer posterior draws and inner replications; allocation results.
- Relation to us: the Bayesian reading of our nested run ($\theta$ drawn from its estimation distribution).

### feng2025 — Feng, Song, Efficient nested simulation experiment design via the likelihood ratio method, INFORMS J. Comput. 37(3):723–742, 2025, doi:10.1287/ijoc.2022.0392
- Does: reuses inner samples across outer draws by likelihood-ratio weights and designs the outer/inner budget.
- Relation to us: combines methods 4 and 5; the direct follow-up to feng2019 already in `literature.md`.

### skilling2006 — Skilling, Nested sampling for general Bayesian computation, Bayesian Anal. 1(4):833–859, 2006, doi:10.1214/06-BA127
- Does: Bayesian evidence by shrinking likelihood contours.
- Relation to us: unrelated method with the same name; cite only to flag the clash, if at all.

## 5. Importance sampling: rare events and reweighting across parameters

### kahn1953 — Kahn, Marshall, Methods of reducing sample size in Monte Carlo computations, J. Oper. Res. Soc. Am. 1(5):263–278, 1953, doi:10.1287/opre.1.5.263
- Does: early systematic statement of importance sampling, including the zero-variance proposal $q \propto |h| p$.
- Relation to us: origin citation for importance sampling.

### siegmund1976 — Siegmund, Importance sampling in the Monte Carlo study of sequential tests, Ann. Stat. 4(4):673–684, 1976, doi:10.1214/aos/1176343541
- Does: exponential tilting for rare-event probabilities and its asymptotic efficiency.
- Relation to us: origin of rare-event IS by tilting; our shedding proposal tilts tails instead (heavier $1/\nu$).

### glynn1989 — Glynn, Iglehart, Importance sampling for stochastic simulations, Manage. Sci. 35(11):1367–1392, 1989, doi:10.1287/mnsc.35.11.1367
- Does: IS for stochastic processes (Markov chains, regenerative), with conditions and variance.
- Relation to us: standard simulation-side IS citation.

### bucklew2004 — Bucklew, Introduction to Rare Event Simulation, Springer, 2004, doi:10.1007/978-1-4757-4078-3
- Does: textbook on rare-event IS via large deviations.
- Relation to us: book citation for rare-event IS; Asmussen & Glynn (2007) also covers it.

### beckman1987 — Beckman, McKay, Monte Carlo estimation under different distributions using the same simulation, Technometrics 29(2):153–160, 1987, doi:10.1080/00401706.1987.10488206
- Does: reweights one set of simulation outputs by density ratios to estimate expectations under other input distributions.
- Relation to us: origin of our importance reweighting across error models from one set of OPF solves.

### hesterberg1995 — Hesterberg, Weighted average importance sampling and defensive mixture distributions, Technometrics 37(2):185–194, 1995, doi:10.1080/00401706.1995.10484303
- Does: defensive mixture $q = \alpha p + (1-\alpha) g$, which bounds the weight by $1/\alpha$; also self-normalised (weighted-average) IS.
- Relation to us: origin of our Definition (defensive mixture) and the bound $q \ge (1-\alpha) p$ in the notes (our $\alpha$ is the weight on the shedding components). Primary citation. Read 2026-11-23: the bound is $W \le 1/\lambda$ (Eq. 6.2), variance at most $1/\lambda$ times plain Monte Carlo (p. 189); the paper recommends the integration estimate for small probabilities and the regression estimate otherwise, not the plain ratio estimate (Sec. 5).

### veach1995 — Veach, Guibas, Optimally combining sampling techniques for Monte Carlo rendering, Proc. SIGGRAPH 1995, pp. 419–428, doi:10.1145/218380.218498
- Does: multiple importance sampling; the balance heuristic, which divides by the full mixture density, is near-optimal.
- Relation to us: justifies weighting by $p/q_{\text{mixture}}$ rather than per-component ratios (the MLR vs. ILR result of feng2019).

### owen2000 — Owen, Zhou, Safe and effective importance sampling, JASA 95(449):135–143, 2000, doi:10.1080/01621459.2000.10473909
- Does: defensive mixtures with the mixture components used as control variates; the estimator is never much worse than plain MC.
- Relation to us: a cheap improvement to the shedding estimator (mixture components as control variates); a candidate topic, not a task.

### kong1994 — Kong, Liu, Wong, Sequential imputations and Bayesian missing data problems, JASA 89(425):278–288, 1994, doi:10.1080/01621459.1994.10476469
- Does: introduces the effective sample size $(\sum w)^2/\sum w^2$ for weighted samples.
- Relation to us: citation for the ESS we report.

### chatterjee2018 — Chatterjee, Diaconis, The sample size required in importance sampling, Ann. Appl. Probab. 28(2):1099–1135, 2018, doi:10.1214/17-AAP1326
- Does: IS needs about $\exp(\mathrm{KL}(p\|q))$ samples; ESS can look healthy while the estimate is wrong.
- Relation to us: theoretical backing for the CLAUDE.md rule "don't trust ESS alone".

### ionides2008 — Ionides, Truncated importance sampling, J. Comput. Graph. Stat. 17(2):295–311, 2008, doi:10.1198/106186008X320456
- Does: truncates large weights at a level growing with $n$; consistent with a bias–variance trade-off.
- Relation to us: precursor of PSIS.

### vehtari2024 — Vehtari, Simpson, Gelman, Yao, Gabry, Pareto smoothed importance sampling, JMLR 25(72):1–58, 2024, arXiv:1507.02646
- Does: fits a generalised Pareto to the largest weights; $\hat k$ diagnoses the weight tail ($\hat k > 0.7$: unreliable) and smoothing stabilises the estimate.
- Relation to us: source of the Pareto $\hat k$ in `lmpsens/estimators.py`. Primary citation for that diagnostic. Read 2026-11-23: thresholds confirmed, 0.7 and the sample-size rule $\min(1 - 1/\log_{10} S, 0.7)$ (Algorithm 1, Sec. 3.1). That $\hat k$ flags a misleading ESS is only illustrated (Example 2, Fig. 5), not stated.

### feng2017 — Feng, Staum, Green simulation: reusing the output of repeated experiments, ACM TOMACS 27(4):1–28, 2017, doi:10.1145/3129130
- Does: reuses outputs from earlier parameter settings by likelihood-ratio (mixture) weights.
- Relation to us: modern simulation-side name ("green simulation") for our reweighting across error models; feng2019 builds on it.

## Not verified (no identifier found or checked)

- Reynolds (1903), *Papers on Mechanical and Physical Subjects*, vol. 3, Cambridge University Press. Origin of the transport theorem; publisher and year from general knowledge, not checked.
- Aleksandrov, Sysoyev, Shemeneva (1968), the Soviet origin of the score-function method (cited by Rubinstein); no identifier found.
- Pflug (1988), weak-derivative concepts, Lecture Notes in Control and Information Sciences 103; not checked; cite pflug1996 instead.
- Dorfman (1938), *Biometric Bulletin*; delta-method origin per Ver Hoef (2012); no identifier.
- Kahn, Harris (1951), NBS Applied Mathematics Series 12; early IS; no DOI.
- Kong (1992), ESS technical report, University of Chicago; cite kong1994 instead.
- Owen (2013), *Monte Carlo Theory, Methods and Examples*, online book (artowen.su.domains/mc), no publisher or ISBN; Ch. 9 covers defensive mixtures and control variates.

## What this means for us

| Method | Primary citation | Secondary / modern |
|---|---|---|
| Boundary flux | uryasev1994 (already cited) for the formula (Read 2026-11-23: Theorem 3.1, eq. 54, p. 216, needs a bounded set and independent active gradients, A2 and A7; the extension to price expectations is our inference); flanders1973 for the transport theorem | gong1987 (SPA origin), hong2010 (probability sensitivities as boundary terms), fu2006 (survey); pflug1996 / heidergott2010 if the weak-derivative check is used |
| Likelihood ratio | glynn1990 (standard exposition) with rubinstein1986, reiman1989 (earlier sources it credits) | lecuyer1990 (flux and LR as one framework); glasserman2003 Ch. 7 (pathwise fails for discontinuous payoffs) |
| Delta method band | cheng1997 for the input-uncertainty band; vandervaart1998 for the method | song2014 (already cited), zouaoui2003, corlu2020 |
| Nested simulation | sun2011: same estimator ($\sigma_I^2$ with the $\overline{s^2}/R$ correction) and the same budget-split question | lee2003, gordy2010 (origins); feng2025 (LR reuse). Consider calling it "nested simulation" to avoid the clash with skilling2006 |
| Importance sampling | kahn1953 (origin); hesterberg1995 (defensive mixture, our Definition) | beckman1987 (reweighting across parameters), veach1995 (mixture denominator), owen2000, chatterjee2018 (ESS caveat), vehtari2024 ($\hat k$) |

Checked 2026-11-23: sun2011's optimal inner size (Eq. 12) reduces to $1 + \sigma_Q^2/\sigma_I^2$ for a Gaussian conditional mean with constant inner variance, so our $R^* = \sigma_Q^2/\sigma_I^2$ (lines ~3534–3545 of the notes) is not new and lacks the $+1$ and kurtosis term.
