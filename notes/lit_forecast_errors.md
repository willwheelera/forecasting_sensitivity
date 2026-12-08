# Literature search: load-forecast error time series, drift, pooling (2026-11-18)

Scope: focused search only. Nothing was read in full; one-line summaries come from titles, abstracts and general knowledge of the papers, so check each before citing.
All DOIs below were checked against CrossRef on 2026-11-18 (title, journal, year, authors match).
No NYISO-specific source was found beyond those already in `literature.md` (hodge2013, liang2022).
Not repeated from `literature.md`: hodge2013, devilmarest2022, cui2012, dellemonache2011.

## 1. Time-series models of load forecast errors

### taylor2007 — Taylor, McSharry, Short-term load forecasting methods: an evaluation based on European data, IEEE TPWRS 22(4), 2007, doi:10.1109/TPWRS.2007.907583
- Does: compares ARIMA, double-seasonal exponential smoothing, PCA regression and a neural net for hourly load, up to a day ahead.
- Could use: benchmark for how much of a day-ahead error is recoverable from the latest observed error (our lag-1 autocorrelation of 0.93); seasonal (24 h) AR terms on residuals.

### fan2012 — Fan, Hyndman, Short-term load forecasting based on a semi-parametric additive model, IEEE TPWRS 27(1), 2012, doi:10.1109/TPWRS.2011.2162082
- Does: additive model for half-hourly load on temperature and calendar terms, plus an AR model on the residuals (Australian NEM).
- Could use: a template for "forecast, then AR on the residual", our error-correction step; shows lagged residuals matter most at short horizons.

### dordonnat2016 — Dordonnat, Pichavant, Pierrot, GEFCom2014 probabilistic electric load forecasting using time series and semi-parametric regression models, IJF 32(3), 2016, doi:10.1016/j.ijforecast.2015.11.010
- Does: GEFCom2014 load track entry that builds a point forecast and models its residual with time-series structure to get quantiles.
- Could use: example of turning a residual time-series model into a predictive distribution, which is what we need to condition our location-scale law on recent errors.

## 2. Probabilistic load forecasting reviews and competitions

### hong2016 — Hong, Fan, Probabilistic electric load forecasting: a tutorial review, IJF 32(3), 2016, doi:10.1016/j.ijforecast.2015.11.011
- Does: the standard review (about 1400 citations): scenario, quantile and density methods, residual simulation, evaluation by pinball loss and CRPS.
- Could use: vocabulary and the standard score set; positions "residual distribution fitted per season/hour" as a recognised approach, so our model is a known type, and lists what drives error variance.

### hong2016b — Hong, Pinson, Fan, et al., Probabilistic energy forecasting: Global Energy Forecasting Competition 2014 and beyond, IJF 32(3), 2016, doi:10.1016/j.ijforecast.2016.02.001
- Does: summarises GEFCom2014 (load, price, wind, solar) and the winning methods.
- Could use: pinball-loss evaluation protocol for our fitted distributions against held-out years.

### gneiting2014 — Gneiting, Katzfuss, Probabilistic forecasting, Annu. Rev. Stat. Appl. 1, 2014, doi:10.1146/annurev-statistics-062713-085831
- Does: review of calibration, sharpness and proper scoring rules (log score, CRPS).
- Could use: model selection by out-of-sample log score or CRPS across years, in place of p-value tests.

## 3. Time-varying parameters of error distributions

### rigby2005 — Rigby, Stasinopoulos, Generalized additive models for location, scale and shape, JRSS C 54(3), 2005, doi:10.1111/j.1467-9876.2005.00510.x
- Does: every distribution parameter (location, scale, shape) gets its own additive model; includes Student-t and skewed families.
- Could use: put bias, sd and tail index on smooth functions of hour, season and year instead of separate cells; model selection by information criteria (GAIC).

### creal2013 — Creal, Koopman, Lucas, Generalized autoregressive score models with applications, J. Appl. Econometrics 28(5), 2013 (online 2012), doi:10.1002/jae.1279
- Does: parameters of a non-Gaussian conditional density evolve by an autoregression driven by the score of the density.
- Could use: a principled "step" model: next-period bias and scale updated from the score of the Student-t likelihood, replacing the year-to-year drift read off re-estimates. Same score-function ideas already used in the project.

### bentaieb2016 — Ben Taieb, Huser, Hyndman, et al., Forecasting uncertainty in electricity smart meter data by boosting additive quantile regression, IEEE Trans. Smart Grid 7(5), 2016, doi:10.1109/TSG.2016.2527820
- Does: quantile regression with additive terms in time of day and weather; avoids a parametric error law.
- Could use: a distribution-free check on our Student-t tails (compare fitted and empirical quantiles by season and block).

## 4. Pooling and partition structure

### gelman2006 — Gelman, Prior distributions for variance parameters in hierarchical models, Bayesian Analysis 1(3), 2006, doi:10.1214/06-BA117A
- Does: practical guidance for the between-group sd in hierarchical (partial-pooling) models; half-t and half-Cauchy priors.
- Could use: treat the 4-h block or zone effects on bias and sd as draws from a common distribution, so the data set how much cells are pooled. This replaces a hard pool / don't-pool decision.

### hyndman2011 — Hyndman, Ahmed, Athanasopoulos, et al., Optimal combination forecasts for hierarchical time series, CSDA 55(9), 2011, doi:10.1016/j.csda.2011.03.006
- Does: reconciles forecasts across a hierarchy (e.g. zone to state) by regression.
- Could use: consistency between zonal and total-NYISO error laws; a way to share information across zones, rather than treating zone cells independently.

## Ranked method ideas

1. Partial pooling (Gelman 2006): zone, season and block effects as random effects on bias and log-sd with a shrinkage prior. Replaces the chi-square homogeneity test with p >= 0.01. Best value: removes the arbitrary threshold and the pooled/unpooled jump.
2. Proper-score model selection (Gneiting 2014, Hong 2016): choose partitions by out-of-sample log score or CRPS on held-out years, or by AIC/BIC for nested structures. Replaces the same test; also validates pooling directly on the forecast task.
3. AR error correction (Fan 2012, Taylor 2007): fit an AR (plus 24 h seasonal term) on errors and condition the location on the latest known errors. Replaces treating each hour as independent; our 1.4 percent gain for the real day-ahead information set suggests it is small, so low priority unless an intraday setting is wanted.
4. Score-driven parameters (Creal 2013): replace the year-to-year step by GAS updates of bias, scale and tail index. Replaces the re-estimate-each-year drift.
5. GAMLSS smoothers (Rigby 2005): hour and season as smooth terms and year as a trend for bias, sd and tail index. Replaces the 4-h block grid and season cells.
6. Hierarchical reconciliation (Hyndman 2011): impose consistency between zone and total error laws. Replaces the independent per-zone fit; lowest priority.
