# Paper skeleton (ranked, revised)

## Main points
1. The plausible distributions (error distributions consistent with the forecast-error record) change the estimated mean and sd of price statistics strongly: mean price, spike probability, hourly price sd. Averaged over them, the mean shifts upward. The effect persists across error families and between a moderate cap and the VOLL (robustness supports this point).
2. A Monte Carlo error bar from one fitted distribution understates the uncertainty once a run exceeds n* samples. Reporting the effect needs the nested estimator, and importance sampling makes the tail and shedding affordable. Detecting the effect in realised prices needs about 26 to 120 comparable hours.
3. Bias and spread of the error account for most of the local sensitivity of the mean price and of P(shed); the nugget dominates P(lambda_7293 > c).
4. Battery decisions are examples: the effect changes hold-or-commit and leaves the choice of evening hours unchanged.

## Section map
- I Introduction: operators plan with price statistics from an error distribution; the DC-OPF region structure shows how the distribution enters; related work; the four findings.
- II Method: parameter ranges from tracking errors, five statistics, nested estimator and n*, importance sampling for rare events.
- III Grids and Pricing: two synthetic grids (NY, TX, never pooled) and the stepped reserve price (error-model validation sits in Parameter Ranges); limits stated in one paragraph and the conclusion.
- IV Results: 4.1 spread against price (point 1), 4.2 robustness, including the price cap (point 1), 4.3 sample count and importance sampling (point 2), 4.4 sources (point 3).
- V Battery Examples: 5.1 hold or commit, 5.2 other decisions (point 4).
- VI Conclusion: the four points in rank order, then limits (including reserve revenue).

## Reverse outline (extracted from paper.tex: paragraph openings outside floats)
## \section{Introduction}
  - Operators plan with price statistics computed from a distribution of forecast errors.
  - The error distribution is an input to every such tool.
  - Spikes dominate the value of these plans.
  - The structure of DC optimal power flow (DC-OPF) shows how the distribution enters.
  - The shifted model puts much more probability on the highest-price regions than the fitted model does, through a bias and a larger spread.
## \subsection{Related Work}
  - Prior work propagates a fixed error distribution through the OPF, and input-uncertainty work in simulation carries the uncertainty of a fitted input distribution.
## \subsection{Contribution}
  - We measure how much uncertainty about the error distribution changes LMP statistics, and how it changes a market decision.
## \section{Method}
  - The method has four steps: parameters as the uncertain object, tracker error as their range, nested draws as propagation, and a corrected spread with n* as error control.
## \subsection{Price Statistics}
  - A price statistic is the quantity whose spread across plausible distributions we measure.
  - The price $\lambda$ is the LMP at one bus for one evening hour (hours 16 to 19 in summer), capped at the value of lost load (VOLL), so that 
## \subsection{Parameter Ranges}
  - The parameters to vary are those of the error model: a skew-Student-$t$ distribution per zone, with a zone correlation and a nugget.
  - The downstate New York 99th percentile of the error is 1440\,MW in the model against 1537 in the data, the 99.9th is 2071 against 1968, and 
  - A parameter's range $\Delta$ is the error with which a tracker predicts it one year ahead, where a tracker predicts the parameter from earli
  - Each $\Delta$ is 6.4 to 22.2 times its se, and the per-zone $\Delta'$ ranges from 0.142 to 0.394 on New York (11 zones) and 0.187 to 0.595 o
  - A held-out check supports tracking over fixed fits (Table~\ref{tab:longrecord}).
## \subsection{Nested Estimator}
  - The nested estimator draws $R=2000$ parameter vectors $\theta_r$ (outer draws), and, for each draw, estimates the statistic from inner price
  - $T$ and $P(\text{shed})$ are rare-event statistics.
## \section{Grids and Pricing}
  - We test the effect on two synthetic grids, with error parameters from NYISO and ERCOT records and a stepped reserve price.
  - New York (NYISO, 1446 loaded buses in 11 zones) has a capacity of 34224\,MW against a forecast load of 29800\,MW.
  - The primary pricing treatment is a stepped reserve curve, in which the price rises in steps as reserve falls, as in the ERCOT operating rese
  - Line penalty steps sit above VOLL on Texas (5251\,\$/MW), so the linear program sheds load rather than overloading a line, and New York line
## \section{Results}
  - ## \subsection{Spread Against Price}
  - The expected evening price depends strongly on the error distribution.
  - Table~\ref{tab:spread} gives the spread of each statistic as a share of its value, and Table~\ref{tab:T} gives the tail mean.
## \subsection{Robustness}
  - The effect persists when the price cap or the error family changes, and when the historical error years are resampled.
## \subsection{Sample Count}
  - Three counts follow from the spread: the number of samples after which the error bar of one fitted distribution is too small, the number of 
  - Realised prices need as many comparable hours to reveal the effect as simulation needs samples.
  - Importance sampling makes the tail mean and shedding affordable (Table~\ref{tab:gain}).
## \subsection{Sources of the Effect}
  - Bias and spread of the error account for most of the local sensitivity $B$ of the mean price and of $P(\text{shed})$ (Fig.~\ref{fig:budget},
  - Bias and spread carry most of $B^2$ for the mean price and $P(\text{shed})$, and the nugget carries most for $P(\lambda_{7293}>c)$.
## \section{Battery Examples}
  - A battery operator faces the distribution effect as a choice between holding and committing energy.
## \subsection{Hold or Commit}
  - The operator may commit 1\,MWh day-ahead at price $K$ or hold it for real time.
## \subsection{Other Decisions}
  - The distribution effect changes the hold-or-commit decision but not every decision.
  - Planning revenue carries the same spread.
## \section{Conclusion}
  - The forecast-error distribution is uncertain enough to move price statistics substantially, even when fitted to a long ISO record.
  - The main limit is scope: the results cover single-period DC-OPF without security constraints, load errors only, summer hours 16 to 19 and synthetic grids.

## Update 2026-12-21 (methods and results pass)
### Battery Examples, Setup paragraph
  - A battery operator faces the distribution effect as a choice between holding and committing energy.
  - The setup is a 2 MWh, 1 MW battery that sells in hours 16 to 19, with a threshold rule, a joint four-hour error process, and six operating points (hours 16 to 19 and charging hours 10 and 11).
### Results claim lines
  - Spread Against Price: the expected evening price depends strongly on the error distribution (sd 29% of the price on New York against Monte Carlo se under 1%).
  - Spike probability: sd as a share of P0 is 40% on New York, 111% and 60% on Texas.
  - Shift and shedding: averaging over plausible distributions raises the price.
  - Robustness: the effect on the expected price persists under cap, family and data sampling; takeaway in the price-cap bullet.
  - Sample Count: beyond n* the Monte Carlo error bar of one fitted distribution understates the uncertainty; spikes dominate hourly variance, so one hour is nearly uninformative.
  - Sources: a local computation identifies which groups matter at far lower cost; it does not replace the nested sd.

## Update 2026-12-21 (editor flags)
- Method opener: step 3 maps to Nested Estimator, step 4 to the new subsection Sampling Error (sec:samperr).
- Sampling Error: opens with importance sampling and jackknife for rare-event statistics (with the two-bus test), then subsubsections Sample Count n* and Local Sensitivity B.
- Price Statistics: P0 note in its own sentence; statistics taken at each bus studied.
- Parameter Ranges: year-to-year sentence first, then what the model-vs-data tail comparison checks; tracker defined before Delta.
