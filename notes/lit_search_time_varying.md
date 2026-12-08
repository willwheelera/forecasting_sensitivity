# Literature search: time-varying parameters, drift versus noise, recalibration (2026-11-23)

Scope: who estimates distribution parameters that change over time, and who separates true parameter drift from estimation noise, as in our tracking-error study (NYISO zones 2005–2026, ERCOT weather zones; bias, spread, tail index, skew by season and hour).
Focused search only. Nothing was read in full; summaries come from titles, abstracts and general knowledge of the papers, so check each before citing.
All DOIs below were checked against CrossRef on 2026-11-23 (title, venue, year, first authors match).
Not repeated from `literature.md` or `lit_forecast_errors.md`: creal2013, rigby2005, gelman2006, gneiting2014, cui2012, dellemonache2011, devilmarest2022, song2014, feng2019.

## 1. State-space models with time-varying parameters

### durbin2012 — Durbin, Koopman, Time Series Analysis by State Space Methods (2nd ed.), Oxford University Press, 2012, doi:10.1093/acprof:oso/9780199641178.001.0001
- Does: standard reference for the local-level model y_t = μ_t + ε_t, μ_{t+1} = μ_t + η_t, the Kalman filter and smoother, and maximum-likelihood estimation of the signal-to-noise ratio q = σ_η²/σ_ε²; multivariate versions with common trends.
- Could use / relation to us: our fitted parameter per period is y_t, sampling noise is ε_t (variance known from the fit), and drift is η_t. Our noise-corrected tracking MSE is a moment estimate of σ_η² (times the step length); cross-zone drift correlation is the off-diagonal of a multivariate Var(η). The filter would also give the optimal weighting of past periods instead of "previous year only".

### stock1998 — Stock, Watson, Median unbiased estimation of coefficient variance in a time-varying parameter model, JASA 93(441), 1998, doi:10.1080/01621459.1998.10474116
- Does: when the random-walk parameter variance is small relative to noise, ML estimates "pile up" at zero; proposes median-unbiased estimators based on parameter-constancy test statistics.
- Could use / relation to us: directly our problem for the tail index and skew, where drift is small next to estimation noise and the noise-corrected MSE can come out near zero or negative. Gives a principled estimate and confidence interval for drift size instead of truncating at zero. Read 2026-11-23: pile-up confirmed (Table 1, p. 353): at zero true drift the estimate is exactly 0 with probability .96 (MPLE), .66 (MMLE) and .50 (median-unbiased). The median-unbiased estimator (Eq. 10, lookup Table 3) removes the bias, not the zeros.

### koopman2016 — Koopman, Lucas, Scharth, Predicting time-varying parameters with parameter-driven and observation-driven models, Review of Economics and Statistics 98(1), 2016, doi:10.1162/REST_a_00533
- Does: compares state-space (parameter-driven) and score-driven (observation-driven) models for predicting time-varying parameters, including volatility and heavy-tailed cases; finds score-driven models nearly as accurate and far cheaper.
- Could use / relation to us: the choice between a Kalman-type drift model and a GAS update for our bias, scale and tail index; supports GAS as a cheap default.

### nyblom1989 — Nyblom, Testing for the constancy of parameters over time, JASA 84(405), 1989, doi:10.1080/01621459.1989.10478759
- Does: locally most powerful (LM) test of constant parameters against a random-walk alternative, built from cumulative sums of scores.
- Could use / relation to us: a formal test of "drift = 0" per parameter and zone, using the same score functions we already have for the Student-t and skew-t. Complements the noise-corrected MSE with a p-value.

## 2. Score-driven (GAS / DCS) models

### harvey2013 — Harvey, Dynamic Models for Volatility and Heavy Tails, Cambridge University Press, 2013, doi:10.1017/CBO9781139540933
- Does: the dynamic conditional score (DCS) framework: location, scale and shape of Student-t and skewed-t laws updated by the score; asymptotics for ML.
- Could use / relation to us: the book-length version of score-driven location, scale and tail index for exactly our families; skewed and heavy-tailed updates are robust to outliers.

### harveyluati2014 — Harvey, Luati, Filtering with heavy tails, JASA 109(507), 2014, doi:10.1080/01621459.2014.887011
- Does: score-driven filter for a time-varying location under Student-t noise; the update downweights outliers automatically.
- Could use / relation to us: a robust tracker for the bias of heavy-tailed load-forecast errors; contrasts with the Gaussian EWMA and Kalman bias trackers in cui2012 and dellemonache2011.

### blasques2015 — Blasques, Koopman, Lucas, Information-theoretic optimality of observation-driven time series models for continuous responses, Biometrika 102(2), 2015, doi:10.1093/biomet/asu076
- Does: shows score-driven updates locally reduce the Kullback–Leibler distance to the true time-varying density, whatever the true dynamics.
- Could use / relation to us: justification for score-driven tracking when we do not know the drift process; KL divergence is also a natural single measure of tracking error across parameters.

## 3. Local (kernel / window) estimation and window choice

### dahlhaus1997 — Dahlhaus, Fitting time series models to nonstationary processes, Annals of Statistics 25(1), 1997, doi:10.1214/aos/1034276620
- Does: defines locally stationary processes and estimates parameters by local (windowed) likelihood, with rates depending on window width.
- Could use / relation to us: the theory for "fit on a window, parameters vary slowly"; window width trades bias from drift against variance from noise.

### giraitis2014 — Giraitis, Kapetanios, Yates, Inference on stochastic time-varying coefficient models, J. Econometrics 179(1), 2014, doi:10.1016/j.jeconom.2013.10.009
- Does: kernel-weighted estimates of coefficients that follow random walks or other persistent stochastic processes; asymptotic theory and optimal bandwidth.
- Could use / relation to us: replaces our hard previous-year window with a kernel over past days, with bandwidth set by the drift-to-noise ratio we already estimate.

### pesaran2007 — Pesaran, Timmermann, Selection of estimation window in the presence of breaks, J. Econometrics 137(1), 2007, doi:10.1016/j.jeconom.2006.03.010
- Does: derives the MSE-optimal estimation window when parameters break; shows using some pre-break data can help; proposes cross-validated window choice and forecast averaging across windows.
- Could use / relation to us: the closest formal statement of our year-versus-month question: tracking MSE = drift bias² + estimation variance, minimised over window length. Read 2026-11-23: the break is one abrupt shift, not drift, and regressors are strictly exogenous; eqs. 7–10 give the bias-squared plus variance trade-off and eq. 19 the cross-validation template.

### hubicka2019 — Hubicka, Marcjasz, Weron, A note on averaging day-ahead electricity price forecasts across calibration windows, IEEE Trans. Sustainable Energy 10(1), 2019, doi:10.1109/TSTE.2018.2869557
- Does: averages forecasts from models calibrated on short and long windows; the mix beats any single window for day-ahead prices.
- Could use / relation to us: energy-market evidence that combining a short and a long window works; cheap alternative to choosing one tracking window.

### rossi2021 — Rossi, Forecasting in the presence of instabilities: how we know whether models predict well and how to improve them, J. Economic Literature 59(4), 2021, doi:10.1257/jel.20201479
- Does: survey of parameter instability in forecasting: tests, rolling versus recursive windows, time-varying parameter models, forecast evaluation under instability.
- Could use / relation to us: one entry point to the econometrics vocabulary for our problem; good for the related-work paragraph.

## 4. Change points and regime switching

### baiperron1998 — Bai, Perron, Estimating and testing linear models with multiple structural changes, Econometrica 66(1), 1998, doi:10.2307/2998540
- Does: least-squares estimation of multiple break dates, with tests for the number of breaks.
- Could use / relation to us: test whether NYISO bias moves in steps (e.g. forecast-vendor or model changes) rather than drifting smoothly; steps would argue for change-point detection over random-walk tracking.

### killick2012 — Killick, Fearnhead, Eckley, Optimal detection of changepoints with a linear computational cost, JASA 107(500), 2012, doi:10.1080/01621459.2012.737745
- Does: PELT, exact penalised-likelihood change-point search in linear time.
- Could use / relation to us: practical tool to locate breaks in 20 years of hourly errors per zone, for mean, variance or both.

### hamilton1989 — Hamilton, A new approach to the economic analysis of nonstationary time series and the business cycle, Econometrica 57(2), 1989, doi:10.2307/1912559
- Does: Markov-switching autoregression; filter for regime probabilities.
- Could use / relation to us: alternative if error laws switch between a few states (e.g. heat-wave versus normal days) rather than drift; lower priority since our drift is across years.

## 5. Separating drift from sampling noise (measurement-error-corrected variance)

### fayherriot1979 — Fay, Herriot, Estimates of income for small places: an application of James–Stein procedures to census data, JASA 74(366a), 1979, doi:10.1080/01621459.1979.10482505
- Does: area-level model: direct estimate = true value + sampling error with known variance; between-area variance estimated by moments (observed variance minus mean sampling variance); shrinkage estimates.
- Could use / relation to us: the same subtraction as our noise-corrected MSE, with "areas" replaced by successive periods or zones; also gives the shrinkage weight for combining last-period and long-run parameters. Read 2026-11-23: the moment equation is weighted, Σ(Y_i − Y_i*)²/(A* + D_i) = k − p (eq. 2.21, p. 272); it reduces to observed variance minus known variance only with equal D_i and no regressors (our inference); negative solutions are truncated to A* = 0.

### chetty2014 — Chetty, Friedman, Rockoff, Measuring the impacts of teachers I: evaluating bias in teacher value-added estimates, American Economic Review 104(9), 2014, doi:10.1257/aer.104.9.2593
- Does: lets teacher quality drift across years; estimates the drift from the autocovariance of noisy yearly estimates at each lag (noise only enters lag 0), then forms optimal forecasts.
- Could use / relation to us: a clean applied equivalent of our method. Autocovariance by lag separates noise from drift without needing known sampling variances, and shows whether drift is random-walk-like or mean-reverting. Worth copying for multi-year lags in NYISO. Read 2026-11-23: noise enters only lag 0 under stationarity and iid shocks; for one class per year lag 0 is not identified, so they bound σ_μ by the lag-1 autocovariance or extrapolate to lag 0; a random walk is excluded by stationarity (our inference).

### patton2011 — Patton, Volatility forecast comparison using imperfect volatility proxies, J. Econometrics 160(1), 2011, doi:10.1016/j.jeconom.2010.03.034
- Does: when the target (true volatility) is only seen through a noisy proxy, rankings of forecasts remain valid for a class of loss functions (Prop. 1); of eight common losses only MSE and QLIKE qualify. Read 2026-11-23 from the 7 Feb 2005 working paper; the published version is needed for page numbers.
- Could use / relation to us: our next-period fit is a noisy proxy for the next-period parameter. Supports comparing tracking rules (year vs month) by raw MSE against the noisy proxy. It gives no formula for correcting MSE levels for proxy noise, so it does not support our noise-subtraction step; cite durbin2012 or fayherriot1979 for that. Read 2026-11-23 again from the published in-press copy: Prop. 1 is now eq. 23 with Props. 2–4 added (MSE and QLIKE uniquely robust in two senses, homogeneity, the b family), nine common losses; it points to Andersen, Bollerslev and Meddahi (2005, unread) for the distortion of loss levels.

## 6. Forecast calibration and adaptive recalibration in weather and energy

### gneiting2005 — Gneiting, Raftery, Westveld, Goldman, Calibrated probabilistic forecasting using ensemble model output statistics and minimum CRPS estimation, Monthly Weather Review 133(5), 2005, doi:10.1175/MWR2904.1
- Does: EMOS: Gaussian predictive law with mean and variance linear in ensemble statistics, refitted daily on a sliding training window (about 40 days) by minimum CRPS.
- Could use / relation to us: the operational standard for rolling-window recalibration of location and scale; the training-window length is their version of our tracking window.

### lang2020 — Lang, Lerch, Mayr, Simon, Remember the past: a comparison of time-adaptive training schemes for non-homogeneous regression, Nonlinear Processes in Geophysics 27(1), 2020, doi:10.5194/npg-27-23-2020
- Does: compares sliding windows, seasonal windows, all past data with smooth seasonal terms, and adaptive updating for EMOS-type models.
- Could use / relation to us: the closest empirical study of our design choice; long training with seasonal terms tends to beat short sliding windows, which bears on year-versus-month tracking. Read 2026-11-23: four schemes with one 40-day window length; only number given is a 3–5% median CRPS skill gain for the multi-year schemes, and the benefit is not uniform (alpine stations, EPS change).

### vannitsem2021 — Vannitsem, Bremnes, Demaeyer, Evans, et al., Statistical postprocessing for weather forecasts: review, challenges, and avenues in a big data world, BAMS 102(3), 2021, doi:10.1175/BAMS-D-19-0308.1
- Does: review of post-processing, including training-window choice, reforecasts and model changes that break stationarity.
- Could use / relation to us: background on why operational forecast-error statistics drift (model upgrades), relevant to step changes in NYISO bias.

### pinson2012 — Pinson, Very-short-term probabilistic forecasting of wind power with generalized logit–normal distributions, JRSS C 61(4), 2012, doi:10.1111/j.1467-9876.2011.01026.x
- Does: recursive maximum-likelihood with exponential forgetting for location and scale of a transformed wind-power law.
- Could use / relation to us: energy example of online tracking of distribution parameters; the forgetting factor is an alternative to fixed windows.

### obst2021 — Obst, de Vilmarest, Goude, Adaptive methods for short-term electricity load forecasting during COVID-19 lockdown in France, IEEE TPWRS 36(5), 2021, doi:10.1109/TPWRS.2021.3067551
- Does: Kalman-filter and online-learning adaptation of load models through an abrupt regime change.
- Could use / relation to us: shows how fast trackers react to a break; the 2020 lockdown is also in our NYISO sample and may dominate drift estimates.

## 7. Parameter uncertainty in predictive distributions (estimation risk)

### lawless2005 — Lawless, Fredette, Frequentist prediction intervals and predictive distributions, Biometrika 92(3), 2005, doi:10.1093/biomet/92.3.529
- Does: predictive distributions that account for parameter estimation, built from pivotals, with calibrated coverage.
- Could use / relation to us: the frequentist version of integrating parameter uncertainty into the error law before propagating to prices; our case adds drift to estimation noise.

### christoffersen2005 — Christoffersen, Gonçalves, Estimation risk in financial risk management, Journal of Risk 7(3), 2005, doi:10.21314/jor.2005.112
- Does: bootstrap confidence intervals for VaR and expected shortfall that reflect parameter estimation error in GARCH-type models; intervals are wide.
- Could use / relation to us: the finance analogue of our price-quantile band from parameter uncertainty; shows tail measures are most sensitive to estimation risk.

## Not verified

- Pástor, Stambaugh, "Are stocks really less volatile in the long run?", J. Finance 2012 (doi:10.1111/j.1540-6261.2012.01722.x expected): CrossRef returned an empty response twice and a title search failed. Not included above; parameter uncertainty in long-horizon predictive variance.

## What this means for us

- **Standard name.** Our noise-corrected tracking MSE is a method-of-moments estimate of the state (drift) variance in a local-level model where each period's fitted parameter is a noisy observation with known variance (durbin2012). The same subtraction appears as the between-area variance in Fay–Herriot small-area models (fayherriot1979) and, with drift across years, as "drift in value-added" estimated from autocovariances (chetty2014). Cross-zone drift correlation is the covariance of a multivariate random-walk state (common trends). There is no energy paper we found that does this for forecast-error distribution parameters.
- **Window choice is a known trade-off.** Year versus month is the estimation-window problem of pesaran2007 (drift bias against noise variance), studied empirically for EMOS in lang2020; combining windows (hubicka2019) or kernel weights (giraitis2014) are standard alternatives.
- **Small drift is hard to estimate.** For the tail index and skew, drift is small relative to noise; stock1998 shows naive estimates pile up at zero and gives median-unbiased alternatives, which remove the bias but still return zero half the time when the drift is zero. nyblom1989 gives a score-based test of zero drift using our existing scores.
- **Read in full (2026-11-23, see `literature.md`):** stock1998, patton2011 (ranking only; not the noise correction), fayherriot1979, chetty2014, pesaran2007, lang2020.
