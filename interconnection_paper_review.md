Dear Author,
We regret to advise you that we are unable to accept this paper for publication in the IEEE Transactions on Energy Markets, Policy, and Regulation.

You will find below the comments of the reviewers and the recommendation of the editor.
I hope you will find these comments useful when submitting further work for publication.

Prof. Daniel S Kirschen, Editor in Chief,
IEEE Transactions on Energy Markets, Policy, and Regulation

RECOMMENDATION OF THE EDITOR:

Editor
Comments to the Author:
Dear Authors,

The paper addresses an interesting and timely topic, as the uncertainty of the interconnection queue has become a relevant concern for developers, investors, and planners.  The relevance of the topic is acknowledged in the reviews, together with the use of a fully enumerated case as a reference and the public availability of the code.

However, after carefully considering the three reviews and reading the manuscript in light of their comments, I believe the reviewers raise fundamental concerns regarding the strength of the manuscript contribution, the benchmark adopted, and the extent to which the numerical results support the conclusions.

At a general level, the reviewers consistently question the novelty of the contribution.  Monte Carlo sampling is a well-established technique for propagating uncertainties through optimal power flow models, and the reported reduction of the error with the number of samples is a direct consequence of the central limit theorem.  The reviewers also found the work insufficiently positioned relative to the existing literature.

A second recurring concern relates to the benchmark.  The three reviewers ask for evidence that the most probable and top-k configurations reflect established industry practice, without which the motivation for the comparison remains unclear.  Addditionally, it is noted that, at the shared budget of ten configurations, the top-k and Monte Carlo estimates are comparable, which is difficult to reconcile with the conclusion that sampling is superior.  The reviewers also point out that the estimators and the quantities being estimated are not formally defined, although the main claim of the paper is a statistical one.

I also share the reviewers’ concerns regarding the characterization of the uncertainty and the economic interpretation of the results.  The correlation parameters are synthetic rather than supported by data, the conclusion that Bernoulli distributions suffice in most cases appears broader than the evidence presented, and the larger case considers only independent projects.  Additionally, the analysis is based on the shadow prices of a few constraints, averaged over eight high-congestion hours and obtained from single-period models, and it is not clear how these quantities relate to the nodal prices over the year that are of interest to market participants.

Addressing these issues would require changes that go beyond the scope of a standard revision process.  Therefore, I cannot recommend the manuscript for publication in its current state.  

I encourage the authors to continue developing their work on this topic, particularly by clarifying the contribution relative to the existing literature, supporting the benchmark and the probability model with industry practice and data, and connecting the results to the prices and risks faced by market participants.  I hope the reviewers’ comments help the authors and serve as a starting point for strengthening their manuscript.


COMMENTS OF THE REVIEWERS:

Reviewer: 1

Comments to the Author
This paper proposes an approach based on Monte Carlo sampling to estimate the congestion price uncertainty in power systems due to the uncertain realization of projects in the interconnection queue.
The sampling approach is compared to a top-k approach which would only consider the k most probable configurations.
The favorable performance of the sampling approach is shown.

My main comments are the following:
1. My main comment pertains to the motivation of the paper. The paper compares the sampling approach to an approach based on averaging the top-k configurations. It is not clear why one should be interested in the average top-k configurations. The paper seems to suggest that this method is used in practice, and that a sampling approach would be more appropriate. If this is the case, more evidence would be necessary to show that the top-k approach has been used/discussed in practice, which would suggest that the sampling approach could be used instead and improve planning. Otherwise, again, it is not obvious why one should care about top-k.
2. My second comment relates to the strength of the contribution. The main result shows that the mean of congestion prices can be approximated fairly well with sampling, and that the error decreases as the number of sample increases, which is a direct application of the central limit theorem when the project relizations are independent. The paper should be more specific about the importance of their contribution in the context of interconnection projects in power systems.
3. The paper also mentions that, beyond approximating the mean of congestion prices, the probability distribution can also be well approximated. However, this claim is not really backed quantitatively and instead it is stated that "the distribution visually alings with the exact reference". A more quantitative approach would be useful, as it is rather hard to judge visually.
4. Looking at Figure 1 and particularly at line B, there seems to be quite some variance between sampling techniques, which seems to suggests, on the contrary, that the amount of correlation among projects is important. This would stress the importance of correctly estimate the interaction coefficient. I believe the paper would benefit in discussing this and performing sensitivity analysis on the coefficient of the MRF distribution.  
5. In the same vein, it is stated that the differences in distribution among the four sampling methods are small, which is a rather strong claim with which one might not necessarily agree based on Figure 2.
6. The paper focuses on forecasting the "mu" dual variables, i.e. the dual variables of the line capacity constraints whereas arguably, what market participants care about are the nodal prices. While I understand that the two are linearly related, it is not clear to me why the whole analysis has been based on mu and not lambda.
7. In section II.C., it is stated that quantities are averaged with respect to the eights most congested hours. This, however, only represents a small fraction of the price time series over a whole year, let alone the whole planning horizon. While anticipating prices for the most congested hours is definitely indicative for market participants, argualbly what they really care about is the whole distribution of the prices time series, which might be quite different than this price forecast and quite harder to approximate.
8. I think several aspects of the description of the model in section II could be made clearer:
   - In section II.C., the paper describes the modification of the queue. It is not clear what the following mean: "PTDF connections of at least 20 MW", constraints "accessible" to at least two projects, "target constraints".
   - In section II.D., it is not clear how sampling of the general MRF is performed , nor what is meant by "our reference calculations".
   - In section II.E., what are and how are the 604 configurations selected and why are only the generators that are used kept in the final computations ? Is it for computational reasons ?

Reviewer: 2

Comments to the Author
The manuscript addresses a timely and relevant topic that deserves increasing attention from the power systems research community worldwide. The uncertainty surrounding the completion of generation projects in interconnection queues and its implications for future network congestion constitute an important challenge for power system planning and investment decisions.
The reviewer acknowledges the authors’ efforts to investigate this problem from a probabilistic perspective. However, several concerns regarding the scientific contribution, methodological assumptions, numerical experiments, and interpretation of the results should be addressed.

1) The reviewer acknowledges the relevance of the application investigated in the manuscript. However, the methodological contribution is not sufficiently clear. The propagation of input uncertainties through optimal power flow models using Monte Carlo simulation (MCS) is a well-established approach. The authors are encouraged to better position their work within the existing literature. In particular, the manuscript should more clearly distinguish its general methodological contributions from the findings and insights specific to the (unique) case study.
The reviewer agrees with the authors in advocating probabilistic assessments, conducted through MCS, for instance, over deterministic assessments based on one or a few scenarios. However, the practical challenges of implementing such probabilistic approaches, as well as their associated costs and benefits, should be considered. Some of the findings presented in the manuscript reflect well-established benefits of MCS without adequately addressing the challenges associated with characterizing input uncertainties or establishing procedures for the practical adoption of the approach. The authors are therefore encouraged to clarify their methodological contributions.
For instance, in the 20-project study, complete enumeration of the state space enables direct sampling from the MRF distributions. However, the larger study involving 195 projects considers only independent Bernoulli variables. Consequently, the computational feasibility of the proposed framework for large interconnection queues with correlated project outcomes remains an open question. The potential challenges associated with MCMC sampling, including convergence, mixing, autocorrelation, and effective sample size, deserve further discussion.

2) The use of Markov random fields (MRFs) is an interesting aspect of the manuscript. However, the interaction parameters appear to be based on synthetic assumptions rather than empirical evidence. Additional justification for the selected parameter values and dependency structures would be appreciated. Furthermore, the procedure used to calibrate the remaining MRF parameters to preserve the marginal interconnection probabilities should be described.
This issue relates directly to the practical challenges of conducting probabilistic assessments, as discussed in Comment 1. The characterization of uncertainty in interconnection configurations can substantially influence the results and, consequently, the potential benefits of adopting the proposed approach. The reviewer therefore considers a more comprehensive discussion of this aspect particularly relevant.

3) The conclusion stated in the Abstract that “standard Bernoulli distributions suffice in most cases” appears broader than the numerical evidence presented. Only a limited number of synthetic dependency structures are investigated for a relatively small subset of projects. The authors are encouraged to provide a more systematic sensitivity analysis or qualify this conclusion accordingly.

4) An important concern regarding the proposed methodology relates to its temporal representation. The reviewer understands that the model characterizes the uncertainty associated with a particular configuration of generation projects being simultaneously in operation at some future point. However, what planning horizon is appropriate for this assessment? Would the project completion probabilities not depend on the adopted planning horizon?
Furthermore, the reviewer is concerned about the statement that the eight selected loading scenarios ultimately represent an aggregate over the full year. Since these scenarios correspond to high-congestion hours and are apparently equally weighted, their representativeness of annual operating conditions is unclear. It should also be noted that, under the adopted methodology, the selected snapshots determine the capacity factors of wind and solar power plants. The authors should clarify the intended temporal and economic interpretation of the resulting congestion prices and provide further justification for the selection and aggregation of these snapshots.
Additionally, the authors appear to scale the loads to 2025 levels while considering future generation configurations. Is this interpretation correct? If so, further discussion of the temporal consistency of this modeling assumption would be appreciated.
Although the reviewer understands the motivation for adopting independent single-period optimizations, the implications of this simplification deserve further discussion. This is particularly relevant given the inclusion of battery energy storage projects in the interconnection queue, whose operational decisions are inherently intertemporal. The potential effects of neglecting these constraints on the resulting congestion-price distributions should be discussed.

5) The probabilities assigned to individual generation projects are not explicitly presented. Providing their descriptive statistics would facilitate the interpretation of the numerical results. Furthermore, in connection with Comment 4, the reviewer could not clearly identify the planning horizon associated with these probabilities. Are they intended to represent the likelihood of project completion within a specified period or the likelihood of eventual project completion?

6) The manuscript would benefit considerably from a formal definition of the random variables and estimators underlying the numerical results. In particular, it is unclear whether the congestion prices presented in the figures correspond to the average of the absolute values of the dual variables across the eight loading scenarios or the absolute value of their average.
Furthermore, the probability that the average congestion price exceeds a given threshold is fundamentally different from the probability of experiencing congestion prices above that threshold under individual operating conditions. This distinction should be made explicit, particularly when interpreting Figures 6, 7, and 9.

7) Additional details regarding the preprocessing and contingency screening procedure described in Section II-E would be appreciated. In particular, it is unclear what the 32 configurations used for contingency screening represent, how they were selected, and why this number was considered appropriate. Further clarification would improve the reproducibility of the computational experiments.

8) Statements such as “A small fraction of total outcomes are sampled and yield good representations of the distributions” should be more carefully qualified. The favorable convergence behavior observed in the numerical experiments is not necessarily generalizable to other systems or probability distributions.
The number of samples required to achieve satisfactory statistical accuracy depends primarily on the statistical properties of the quantities being estimated and the prescribed accuracy, rather than directly on the cardinality of the state space. The authors are encouraged to distinguish the theoretical convergence properties of MCS from its problem-specific computational efficiency and to discuss the potential challenges involved in achieving satisfactory statistical accuracy.

9) The reviewer questions the methodological relevance of the benchmarks adopted in Figures 5 and 7. Selecting the highest-probability states does not necessarily yield representative estimates of the statistical properties of a random variable. Furthermore, the normalized probability-weighted estimates correspond to conditional quantities associated with the selected subset of configurations, rather than the unconditional quantities of interest. The authors are encouraged to provide evidence that these benchmarks reflect established industry practices.


Reviewer: 3
Congestion price uncertainty from interconnection queue by Monte
Carlo sampling
Comments to the Authors
The presented work develops a Monte Carlo method for estimating transmission congestion shadow prices
under uncertainty about which generation projects in the interconnection queue will connect. The authors
represent future generation buildouts as binary interconnection configurations and assign them completion
probabilities using independent Bernoulli and correlated Markov random field models. Then they compute
congestion shadow prices, under different sampling budgets, using security-constrained DC optimal power
flow (DCOPF) on a synthetic 2,000-bus ERCOT network. They compare price estimates based on the most
probable configuration, the k highest-probability configurations, and their Monte Carlo samples. A 20-entry
queue allows the authors to benchmark the estimates against a fully enumerated reference distribution, while
a 195-entry queue tests the sampling approach at a larger scale. Estimates based on the most likely buildouts
can differ from the exact results. The authors report that Monte Carlo sampling can perform at least as well
but has the benefit of quantifying errors. Larger Monte Carlo samples can yield more accurate estimates of
mean congestion prices and price exceedance probabilities.
Overall, the topic is relevant, since the uncertainty of the interconnection queue affects developers and
planners and is usually not considered in congestion price studies. Using the fully enumerated 20-entry
queue as a reference is a good choice, and the code is publicly available. However, the contribution of the
paper is not clear in its current form. Monte Carlo sampling is a standard technique, and here it is only
compared with the most probable configuration and with the top-k configurations. The paper does not
compare the approach with other studies or methods, and there is little formal analysis to support the main
claim, which is a statistical one. In addition, the comparison at the same sampling budget is limited to
k = 10, and the results depend on a probability model and on modeling assumptions that are not fully
described. These points are explained in the comments below.
Some major comments are:
1. The paper does not compare the proposed approach with other studies. Reference [18] already uses
Monte Carlo simulation for queue withdrawals in interconnection cost studies, but it is only cited as a
source of completion probabilities. Please explain what is new with respect to [14] and [18]. Also, the
comparison between the most probable configurations and Monte Carlo sampling is very similar to the
comparison between state enumeration and Monte Carlo simulation in composite reliability evaluation
(e.g., the work of Billinton and Li), and probabilistic LMP methods such as point estimate methods
or the critical region approach in [9] could also be applied to this problem. These should be discussed.
The statement in Section I that stakeholders routinely use the most likely configuration also needs a
reference. In practice, planners often include queued projects once they reach certain milestones (e.g.,
ERCOT Planning Guide Section 6.9). A comparison with a deterministic case of this type, and with a
case where the capacity of each project is scaled by its completion probability, would make the results
more convincing.
2. The main claim of the paper is that Monte Carlo estimates are more reliable than top-k estimates.
This is a statistical claim, but the estimators are not formally defined and their errors are not analyzed.
Please define the quantities being estimated (the mean and the exceedance probability, including how
the eight loading scenarios are weighted), the Monte Carlo and top-k estimators, and the standard
errors of the Monte Carlo estimates. It would also help to report the probability Pk covered by the
top-k configurations, since the error of the weighted top-k estimate is bounded by (1 − Pk) max |µl
|,
and to give a rule for the number of samples needed. This number does not depend on the size of the
queue, which would support the results for the 195-entry queue.
3. In figs. 5 and 7, top-10 is the only top-k estimate that can be compared to the Monte Carlo method
at a shared sampling budget (figs. 4 and 6). Please explain why the top-k averaging stops at k = 10
while the Monte Carlo sampling budget continues to increase, or include top-k estimates at comparable
values of k. Since all 220 configurations were already solved for the reference distribution, this does not
require new simulations. The text claims that adding more configurations to the top-k estimate does
not guarantee more reliable estimates, but this is not shown for k > 10. Also, the authors note that at
1
the shared budget of ten buildouts the top-k estimates are comparable to the Monte Carlo estimates,
and Section III-C states that 10 samples are not enough for a reliable error estimate. How can the
conclusions that the top-k estimates are inconsistent and that Monte Carlo sampling is superior be
justified with the current results?
4. Section III-C states that relying on a few highest-probability configurations becomes less reliable as
the queue grows. However, the 195-entry experiment compares Monte Carlo with only the single
most probable configuration, while the top-k comparisons in Section III-B are limited to the 20-entry
case. Please compare the two methods at matched sampling budgets for both queue sizes to support
the claim. For the Bernoulli case, the top-k configurations are easy to find, and the 256,000-sample
estimate can be used as the reference.
5. The results depend on the probability model, but it is not described in enough detail. Please explain
how the completion probabilities taken from [19] are obtained and give their values or range for the
20 projects. The MRF coefficients were set to 2.0 to make the differences visible, so the conclusion
that Bernoulli distributions are enough in most cases may not hold in general. Also, the MRF samples
were drawn from the fully enumerated distribution, while in practice MCMC would be needed, so the
performance of sampling with correlated distributions is not really tested. Finally, the 20-entry queue
was built by aggregating projects and selecting those likely to affect the target constraints, and this
should be taken into account when generalizing the results.
6. Please discuss how the simplifications in the DCOPF model may affect which transmission constraints
bind, how often they bind, and their congestion shadow prices. This includes the use of single-period
snapshots (in particular for the battery projects), the scaling of all wind and solar units with one
system-wide capacity factor, the relief generators (how often do they set the prices?), the change of
the emergency rating factor from 1.5 to 1.2, and the cap on the Far West load scaling factor. Please
clarify the implications for the reported congestion statistics.
7. In Section II-C (page 6, lines 65-70), please define the congestion metric used to select the eight highest congestion hours for the study and state how the hours are weighted for this study. Also, please clarify
how these hours represent the full year, since the abstract refers to the expected congestion over the
worst times of the year, which is not the same.
