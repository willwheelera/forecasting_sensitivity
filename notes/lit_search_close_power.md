# Literature search: power systems papers that propagate uncertainty in the fitted distribution (2026-12-14)

All descriptions are from abstracts only (arXiv API text, CrossRef, or a web-search snippet of the abstract page where noted).
Identifiers were verified against the arXiv API or CrossRef.
Marks: (a) distribution uncertainty vs Monte Carlo error, (b) number of MC samples follows, (c) expected value shifts (mean over plausible distributions vs value at the fit), (d) load/wind distribution uncertainty carried through a network model to LMPs or prices.

**Result: no paper covers (d).
None states (b).
The nearest are in generation adequacy (Dent, Zachary, Wilson), which cover (a)-like comparisons of data (sampling) uncertainty in LOLE, and in epistemic/p-box power flow (Li and Zio; Amiri), which carry uncertain distribution parameters to outputs but with intervals or evidence theory, not a mean over plausible distributions.**

## Closest first

### 1. Dent and Zachary, "Capacity value of additional generation: probability theory and sampling uncertainty", arXiv:1305.6479 (2013). PDF: dent2013.pdf. Abstract only.
- Uncertainty modelled: estimation (sampling) uncertainty of the joint demand and wind distribution from limited historical years, by bootstrap resampling.
- Output: hindcast LOLE and capacity value.
- Finding in abstract: very large sampling uncertainty when the result is dominated by extremes of demand minus wind; "some form of statistical smoothing will be required in distribution estimation".
- Marks: (a)-like in spirit (data uncertainty size reported, though not compared with MC simulation error), none of (b)-(d). Close in idea, no network.
- Closeness: partial.

### 2. Zachary and Dent, "Estimation of joint distribution of demand and available renewables for generation adequacy assessment", arXiv:1412.1786 (2014). PDF: zachary2014.pdf. Abstract only.
- Uncertainty modelled: sampling uncertainty of the estimated distribution, via bootstrap; compares hindcast with a rescaled-marginal model that trades sampling uncertainty for a structural assumption.
- Output: LOLE, capacity value.
- Marks: (a)-like; the bias/variance trade-off between families (c)-adjacent. No (b), (d).
- Closeness: partial.

### 3. Wilson and Zachary, "Using extreme value theory for the estimation of risk metrics for capacity adequacy assessment", arXiv:1907.13050 (2019). PDF: wilson2019.pdf. Abstract only.
- Compares empirical, EVT peaks-over-threshold and independence models for demand-net-of-wind; EVT gives similar risk estimates with smaller sampling uncertainty; independence assumption over- or under-estimates.
- Marks: (a)-like and family-vs-family difference in the output. No (b), (d).
- Closeness: partial.

### 4. Li and Zio, "Uncertainty analysis of the adequacy assessment model of a distributed generation system", arXiv:1206.1204 (2012). PDF: li2012.pdf. Abstract only.
- Uncertainty modelled: epistemic uncertainty in the parameters of renewable generator distributions (possibility distributions) alongside aleatory uncertainty; hybrid propagation with evidence theory (belief and plausibility).
- Output: adequacy values on an IEEE 34-node feeder (feeder model, not market prices).
- Marks: the propagation of parameter uncertainty to an output is exactly our topic; no MC comparison (a), no (b), no mean shift (c) (gives bounds), no (d).
- Closeness: partial (concept close, method and output different).

### 5. Amiri, Mohammadi, Karimi, Rastegar, Rostami, "Probabilistic load flow based on parameterized probability-boxes for systems with insufficient information", IEEE Access 9 (2021), doi:10.1109/ACCESS.2021.3131241 (CrossRef verified; CC BY). No PDF obtained (publisher host blocked from the sandbox; open access, fetch by hand). Description from a web-search summary of the abstract, not the paper.
- Uncertainty modelled: distribution family known, some parameters given as intervals (p-box); Cornish-Fisher expansion for probability bounds; loads, solar, wind on IEEE 14 and 118 bus.
- Output: bus voltages / flows bounds; checked against double-loop sampling.
- Marks: parameter uncertainty propagated through a network model; (d) in part but power flow, not LMP; no (a), (b), (c).
- Closeness: partial.

### 6. Awadallah and Milanovic, "Quantification of aleatory and epistemic uncertainty in bulk power system reliability evaluation", IEEE Grenoble PowerTech 2013, doi:10.1109/ptc.2013.6652164 (CrossRef verified). No open PDF found. Abstract seen only via a repository summary (HBKU record).
- Uncertainty modelled: mixed aleatory-epistemic model of component outage uncertainty; second-order probability and evidence theory; non-sequential MC on IEEE-RTS.
- Output: reliability indices; "more detailed uncertainty estimate than purely aleatory".
- Marks: second-order treatment of an uncertain input model; no (a)-(d) stated in the summary I saw.
- Closeness: partial.

### 7. Huang and Billinton, "Aleatory and epistemic uncertainty considerations in power system reliability evaluation", PMAPS 2008. No DOI verified (only an ISC index record found; CrossRef lookup returned the companion NAPS 2008 paper, doi:10.1109/naps.2008.5307340, "Load forecast uncertainty considerations in bulk electric system reliability assessment"). No open PDF. Title and index record only; not described beyond that.
- Related: Billinton2008 (Effects of load forecast uncertainty ...) is already in references/.
- Closeness: partial (title only).

### 8. Li and Zhao, "A probability box representation method for power flow analysis considering both interval and probabilistic uncertainties", IJEPES 142 (2022), doi:10.1016/j.ijepes.2022.108371 (CrossRef verified). No open PDF. Title only; abstract not seen.
- Closeness: distant to partial; same p-box thread as Amiri.

## Distant (abstract seen, general or not power-system)

- Crowder and Moyer, "A two-stage Monte Carlo approach to the expression of uncertainty with finite sample sizes", Sandia SAND2005-2750C (conference, doi:10.1109/amuem.2005.1594604). OSTI abstract: standard MC treats fitted input distributions as exact; a two-stage MC includes finite-sample parameter uncertainty and checks coverage of confidence intervals. Covers (a) and (c)-type ideas in metrology, not power. No PDF obtained (OSTI servlet gave none).
- McFarland and DeCarlo, "A Monte Carlo framework for probabilistic analysis and variance decomposition with distribution parameter uncertainty", Reliability Eng. Syst. Safety 197 (2020), doi:10.1016/j.ress.2020.106807 (CrossRef verified). No abstract text retrieved; description from a search summary only. General reliability engineering. No open PDF.
- Nickelsen and Mueller, "Bayesian hierarchical probabilistic forecasting of intraday electricity prices", arXiv:2403.05441 (2024). Abstract: parameter uncertainty enters the forecast as posterior predictive distributions. Price forecasting only; no downstream network or storage output.
- Esteban-Perez and Morales, "Distributionally robust optimal power flow with contextual information", arXiv:2109.07896 (2021). Abstract: ambiguity set for incomplete knowledge of the conditional wind error distribution from a finite sample; IEEE 118-bus; compares expected cost and reliability. A DRO formulation, not a parameter-uncertainty propagation.
- Ji, Thomas, Tong, "Probabilistic forecast of real-time LMP and network congestion", arXiv:1503.06171 (2015; already in references as Ji2017). Abstract: multiparametric programming gives the LMP conditional distribution given a forecast; no uncertainty about the error model.
- Bo and Li (Li_Bo_2009, Bo2012), Fang et al. (fang2019): treat the load distribution as given; the abstracts or summaries I saw (Bo and Li via a search summary) do not treat its parameters as uncertain.
- Capacity-value style studies: Gaussian-process emulator for stochastic economic dispatch (IEEE TSTE 2021, via arXiv:1909.09266): emulator of the dispatch response, not parameter uncertainty (search summary only).

## Search queries run
CrossRef and arXiv API keyword searches (each query run on both):
- epistemic aleatory uncertainty probabilistic power flow
- imprecise probability probabilistic power flow p-box
- parameter uncertainty forecast error distribution optimal power flow
- Bayesian probabilistic power flow posterior distribution parameters
- uncertainty of uncertainty power system
- confidence interval reliability indices LOLE uncertainty in input data limited data
- uncertainty in reliability indices parameter uncertainty failure rates Monte Carlo adequacy
- uncertainty of LOLE estimation load model uncertainty resource adequacy
- locational marginal price uncertainty distribution parameters estimation
- probabilistic locational marginal price load uncertainty distribution
- model risk electricity price distribution battery storage value misspecification
- bootstrap forecast errors unit commitment uncertainty distribution estimation sample size
- distribution estimation error stochastic economic dispatch finite samples wind forecast error

Web searches (standard mode):
- parameter uncertainty in PPF, wind forecast error from limited data, confidence interval of results
- uncertainty in LOLE/EENS due to limited data, MC sampling error vs input uncertainty
- Bayesian posterior over forecast error parameters propagated to market clearing price or dispatch cost
- "distribution uncertainty" load forecast error probabilistic LMP, MC samples required
- Awadallah and Milanovic abstract
- PLF probability box with distribution parameters not precisely known
- Dent Zachary adequacy sampling uncertainty bootstrap
- Bayesian inference stochastic OPF/dispatch with uncertain error distribution parameters, cost shift
- battery arbitrage value uncertainty from estimated price-model parameters
- Gaussian process emulator stochastic economic dispatch
- second-order probability / double-loop MC power system epistemic
- uncertainty of LMP due to uncertain load error distribution or variance
- number of MC samples with parameter uncertainty and sampling error in adequacy

Coverage gaps: IEEE Xplore, ScienceDirect and Scopus were not searched directly (only through CrossRef and general web search), so conference papers in PMAPS, PSCC and PES General Meeting may be missing.
No search was run on UC with Bayesian wind error posteriors beyond the queries above.
