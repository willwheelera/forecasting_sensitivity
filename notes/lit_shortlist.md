# Literature shortlist

Built 2026-11-23 from `lit_search_opf_uncertainty.md` (sections 1–8), `lit_search_method_origins.md` and `lit_search_time_varying.md`.
Identifiers were checked against CrossRef or the arXiv API. The "in references.bib" column comes from `grep -i` on the DOI or arXiv id.
Verdict is the claim check from `references/summaries/<key>.md` (read 2026-11-23, see `literature.md`); "read earlier" means covered in an earlier section of `literature.md`.
"Free copy" gives an arXiv id where one exists; PDFs of the arXiv versions are in `references/<key>.pdf`.

## Likely cite

| key | identifier | reason | verdict | free copy | in references.bib |
|---|---|---|---|---|---|
| zouaoui2003 | doi:10.1080/07408170304413 (read WSC 2001 version, doi:10.1109/wsc.2001.977300) | nested estimator and inner-variance subtraction are theirs; quote on fixed parameters understating uncertainty | read | free (WSC) | yes |
| xu2020 | doi:10.1109/wsc48552.2020.9384050 | data vs simulation budget, frames n*; assumes fixed θ* | read | free (WSC) | yes |
| ordoudis2016 | doi:10.1109/ENERGYCON.2016.7513962 | mean mismatch raises cost and harms cost recovery more than variance or correlation mismatch; only those three tested, on wind | partly | paywalled | no |
| lowery2012 | doi:10.1109/TSTE.2012.2210150 | UC cost vs error variance, skew, kurtosis; variance matters most; mean not varied, skew and kurtosis not shown negligible | partly | paywalled (UCD repository copy exists) | no |
| bienstock2014 | doi:10.1137/130910312 | out-of-sample under non-Gaussian laws; mean errors hurt more than sd errors | read earlier | arXiv:1209.5779 | yes |
| lubin2016 | doi:10.1109/TPWRS.2015.2499753 | CC-OPF robust to uncertain mean and variance | read earlier | arXiv:1504.06011 | yes |
| li2019 | doi:10.1109/tcns.2019.2930872 | DR CC-OPF under a misspecified mode | read earlier | arXiv:1809.07254 | yes |
| sundar2019 | doi:10.1109/TCNS.2019.2919210 | Gaussian CC-UC tested out of sample under other families at matched mean and sd; violations stay far below target; no bias test | partly | arXiv:1703.05206 | no |
| hobbs1999 | doi:10.1109/59.801894 | value of load-forecast accuracy for UC cost; no separate bias test, but under-forecasts cost 1.5–4x more | partly | paywalled | no |
| fang2019 | doi:10.1109/tpwrs.2018.2881131 | uncertainty components in LMPs; changing the error set changes prices | read earlier | paywalled | yes |
| muhlpfordt2019 | doi:10.1109/TPWRS.2019.2918363 | CC AC-OPF out of sample under wrong sd and family; violation probability sensitive to sd; family-over-parameters refers to AC power-flow accuracy; evidence that people weigh distribution families | partly | arXiv:1903.11337 | no |
| schellenberg2005 | doi:10.1109/TPWRS.2005.846184 | propagates Gaussian and gamma load distributions through an OPF by one linearisation (cumulants + Gram-Charlier), checked against Monte Carlo; mapped densities ignore binding limits (Fig. 3, Sec. VI), why we use Monte Carlo; evidence of non-Gaussian families in use (no Gaussian-vs-gamma comparison, no LMPs) | partly (original claim not) | paywalled | no |
| roald2023 | doi:10.1016/j.epsr.2022.108725 | review of optimisation under uncertainty; framing | read earlier | paywalled (copy in references/) | yes |
| yi2025 | arXiv:2508.21687 | estimate only the constraint-relevant projections of the error law | read earlier | arXiv:2508.21687 | yes |
| li2007 | doi:10.1109/TPWRS.2007.907924 | step-wise LMP vs load on PJM 5-bus; observation, not a theorem; piecewise constant only without losses | partly | paywalled | no |
| bo2012 | doi:10.1016/j.epsr.2012.01.013 | analytic probabilistic LMP under AC; LMP non-normal under normal load; derivative of E[LMP] in the forecast mean | supported | paywalled | no |
| gonzalezcastellanos2021 | arXiv:2106.05999 | CC market prices with asymmetric reserves, motivated by skewed errors; errors assumed zero-mean, no wrong-distribution test | partly | arXiv:2106.05999 | no |
| zhang2013 | doi:10.1109/TPWRS.2013.2249596 | family (versatile vs Gaussian, beta) changes the dispatch; cost evidence is one number at one forecast level | partly | paywalled | no |
| bruninx2014 | doi:10.1109/TSTE.2014.2320193 | heavy-tailed, biased wind errors; Gaussian reserve quantiles under-cover; no reserve MW or cost | partly | paywalled | no |
| hou2020 | doi:10.1109/PMAPS47429.2020.9183552 | tunes the CC safety parameter from samples when the Gaussian assumption is wrong; uncorrected error size not reported | partly | arXiv:2005.13428 | no |
| mieth2018 | doi:10.1109/LCSYS.2018.2836870 | out-of-sample violations as the true variance moves from the estimate; mean fixed at zero | supported | arXiv:1803.04912 | no |
| xie2020 | doi:10.1007/s12667-021-00486-0 | cost of estimation error in the mean in stochastic UC; shrinks with more history | supported | arXiv:2002.00275 | no |
| sun2011 | doi:10.1287/opre.1110.0932 | nested simulation for variance of a conditional expectation; n* = 1 + sqrt(2E[V^2]/(sigma_M^4(kappa_M-1))) (Eq. 12) covers our R* | partly | paywalled | no |
| glynn1990 | doi:10.1145/84537.84552 | likelihood-ratio (score) gradient estimator; standard exposition, not the origin (credits rubinstein1986, reiman1989) | partly | paywalled | yes |
| cheng1997 | doi:10.1080/00949659708811809 | origin of the delta-method band for input uncertainty; unread, cite with cheng2004, which states the formula (eq. 10) and credits it to this paper | — | paywalled | yes |
| hesterberg1995 | doi:10.1080/00401706.1995.10484303 | defensive mixture IS, weight bound 1/λ; recommends integration or regression estimates over the plain ratio | supported | paywalled | no |
| flanders1973 | doi:10.1080/00029890.1973.11993339 | differentiation under the integral with moving boundary (flux term); smooth boundaries only | supported | paywalled | no |
| hong2010 | doi:10.1287/opre.1090.0739 | probability sensitivity as a boundary term; cite for the representation only, since the estimator needs a nonzero pathwise derivative | supported | paywalled | no |
| uryasev1994 | doi:10.1016/0377-0427(94)90388-3 | derivative of a probability over a set given by k inequalities (Theorem 3.1, eq. 54): volume term minus facet integrals; needs bounded set and independent active gradients; extension to price expectations is our inference | supported | paywalled | yes |
| vehtari2024 | arXiv:1507.02646 | Pareto-smoothed IS diagnostics; k-hat thresholds confirmed; ESS-misleading point only illustrated | partly | arXiv:1507.02646 | no |
| stock1998 | doi:10.1080/01621459.1998.10474116 | pile-up of time-varying-parameter variance estimates at zero (Table 1); median-unbiased estimator | supported | paywalled | no |
| patton2011 | doi:10.1016/j.jeconom.2010.03.034 | forecast ranking robust to a noisy proxy under MSE and QLIKE (Prop. 1, eq. 23, published version); does not support our noise subtraction; points to Andersen, Bollerslev and Meddahi (2005, unread) for the level distortion; page numbers only partly recoverable | partly | paywalled (2005 draft in references/) | no |
| ranaweera1997 | doi:10.1109/59.630486 | operating cost of load-forecast error by UC simulation against sd (1–5%), Normal vs Uniform; mean zero, cost only | partly | paywalled | no |
| douglas1998 | doi:10.1109/59.736296 | Bayesian Normal load forecast to a cost-risk adder in $/MWh; only sd varies (lead time); no wrong distribution | partly | paywalled | no |
| billinton2008 | doi:10.1109/TPWRS.2008.920078 | loss of load and energy not supplied against Normal peak-load sd (0, 5, 10%), HLI and HLII; mean is the forecast, planning horizon | partly | paywalled | no |
| wang2016 | doi:10.1109/TSTE.2016.2560628 | cost, curtailment and reliability against wind forecast quality (20–100% improvement); method of improvement and bias not stated; no price results | partly | paywalled | no |
| fayherriot1979 | doi:10.1080/01621459.1979.10482505 | between-area variance by weighted moment equation (eq. 2.21) with known sampling variances, truncated at zero; same principle as our noise-corrected MSE, not the same estimator | partly | paywalled (copy in references/) | no |
| cheng2004 | doi:10.1145/1029174.1029176 | checked citation for the delta-method band V = gᵀVg (eq. 10) and its estimator (eq. 15); credits the formula to cheng1997 (unread), cite both | supported | paywalled | no |
| chetty2014 | doi:10.1257/aer.104.9.2593 | drift of noisy yearly estimates from autocovariance by lag, no sampling variances needed; stationary, iid shocks, lag 0 not identified for one class per year | partly | paywalled | no |
| pesaran2007 | doi:10.1016/j.jeconom.2006.03.010 | bias-squared plus variance trade-off for the estimation window, cross-validation template; one abrupt break, not drift | partly | paywalled | no |
| lang2020 | doi:10.5194/npg-27-23-2020 | long training with seasonal terms beats a 40-day sliding window for scale and location (3–5% median CRPS skill); one short window length; weather data | partly | open access | no |

## Check before deciding

| key | identifier | reason | verdict | free copy | in references.bib |
|---|---|---|---|---|---|
| guo2019b | doi:10.1109/TPWRS.2018.2878380 | Gaussian CC vs Wasserstein DRO out of sample | — | arXiv:1804.06384 | no |
| dvorkin2020b | doi:10.1109/PMAPS47429.2020.9183423 | prices when participants hold different forecast laws | — | arXiv:2005.11749 | no |
| mcgarrigle2015 | doi:10.1016/j.renene.2015.02.023 | wind-error size (MAE 2–10%) vs cost, curtailment and OCGT dispatch; reports no prices (cites Higgins et al. 2014 for those, unread); mean forced to zero bias | not (prices) | paywalled | no |
| wang2011 | doi:10.1016/j.apenergy.2011.04.011 | UC cost under different uncertainty representations | — | paywalled; no access (user, 2026-12-16) | no |
| brock2025 | arXiv:2501.03543 | KL-ball DR CC-OPF; journal version not verified | — | arXiv:2501.03543 | no |
| chertkov2011 | doi:10.1109/TSG.2010.2090912 | most-likely failure point; matches shedding geometry | — | arXiv:1006.0671 | no |
| owen2019 | doi:10.1214/18-EJS1527 | IS for union-of-halfspaces failure probabilities | — | arXiv:1710.06965 | no |
