# Literature search for intro statements 3 and 6 (abstract only, nothing read in full)

Identifiers verified against arXiv API or CrossRef on 2026-12-13.
All "supports" lines come from abstracts only.

## Statement 3: how many Monte Carlo samples are worth computing

1. Xie, Nelson, Barton (2020). Statistical Uncertainty Analysis for Stochastic Simulation. arXiv:2011.04207 (no journal DOI found). PDF: yes, references/xie_nelson_barton2020.pdf.
   Abstract: simulation uncertainty falls with more replications, input uncertainty only with more real-world data; ignoring either understates total error. Gives a confidence interval covering both.
2. Ungredda, Pearce, Branke (2022). Bayesian Optimisation vs. Input Uncertainty Reduction. ACM TOMACS, doi:10.1145/3510380 (CrossRef verified); arXiv:2006.00643. PDF: yes, references/ungredda2020.pdf.
   Abstract: user chooses between running simulations or collecting real data to improve the input estimate; value-of-information style allocation.
3. Song, Kim (2025). Optimizing Input Data Collection for Ranking and Selection. arXiv:2502.16659 (no DOI found). PDF: yes, references/song2025.pdf.
   Abstract: sequential algorithm that splits a budget between input data and simulation data, with epsilon-optimal static sampling ratios.
4. Xu, Glynn, Zheng (2020). Joint Resource Allocation for Input Data Collection and Simulation. WSC 2020, doi:10.1109/wsc48552.2020.9384050 (CrossRef verified; SSRN version 10.2139/ssrn.3658811). PDF: no (IEEE/SSRN, no open copy found). Abstract not read; known from a search snippet only (more data gives closer-to-reality models, more replications reduce stochastic error). Read 2026-12-16, see literature.md xu2020.
5. Mak, Morton, Wood (1999). Monte Carlo bounding techniques for determining solution quality in stochastic programs. Oper. Res. Lett., doi:10.1016/S0167-6377(98)00054-6 (CrossRef verified). PDF: no (paywalled). Abstract not read; title only.
   Statistical optimality-gap bounds from SAA batches.
6. Kleywegt, Shapiro, Homem-de-Mello (2002). The Sample Average Approximation Method for Stochastic Discrete Optimization. SIAM J. Optim., doi:10.1137/S1052623499363220 (CrossRef verified). PDF: no (paywalled). Abstract not read; title only.
7. Lam, Qian (2018). Bounding Optimality Gap in Stochastic Optimization via Bagging. arXiv:1810.02905. PDF: yes, references/lam2018.pdf.
   Abstract: bagged resampled SAA gives valid confidence bounds on optimal value and optimality gap, efficient in limited-data situations.
8. Wagner, Pandey, Jereminov (2018). Robust Probabilistic Analysis of Transmission Power Systems based on Equivalent Circuit Formulation. arXiv:1804.07794. PDF: not downloaded (weak fit).
   Abstract only describes simple random sampling Monte Carlo for probabilistic power flow. The stopping rule (confidence interval of an output measure, or max samples) came from a search-result excerpt of the body, not the abstract. Weak support for the power-system convergence criterion.

Gap: no power-system paper found whose abstract states a sample-size or convergence rule for probabilistic power flow or price simulation.

## Statement 6: distribution uncertainty in electricity markets, storage and trader price risk

1. Hirsch, Ziel (2026). Probabilistic Forecasting for Day-ahead Electricity Prices, Battery Trading Strategies and the Economic Evaluation of Predictive Accuracy. arXiv:2604.19580. PDF: yes, references/hirsch2026.pdf.
   Abstract: frames battery optimisation as a stochastic program on probabilistic forecasts and examines decision quality under different uncertainty models; shows quantile-based strategies ignore dependence structure. Closest to the statement.
2. Maciejowska, Lipiecki, Uniejewski (2026). Statistical and economic evaluation of forecasts in electricity markets: beyond RMSE and MAE. Energy Conversion and Management, doi:10.1016/j.enconman.2026.121408 (CrossRef verified); arXiv:2511.13616. PDF: yes, references/maciejowska2025.pdf.
   Abstract: 192 day-ahead price forecasts, two BESS configurations; accuracy metrics weakly correlated with BESS income, dispersion and association measures better.
3. Wu, Xu, Anderson (2025). Energy Storage Arbitrage Under Price Uncertainty: Market Risks and Opportunities. arXiv:2501.08472 (no DOI found). PDF: yes, references/wu2025.pdf.
   Abstract: compares polyhedral, ellipsoidal and probabilistic uncertainty representations for arbitrage, with risk-profit efficient frontiers; uses a robust or chance-constrained model, not a varied error family.
4. Mukherjee, Panda (2026). Forecast Projection and Decision Regret: Theory and Evidence from Battery Arbitrage. arXiv:2611.14030. PDF: no (weak fit, forecast level and clipping rather than distribution).
5. Hashmi et al. and Qin, Lestas, Xu (arXiv:2403.05705): seen in search results only, not screened; Qin et al. relate storage bids to the price uncertainty model (from a search snippet, not the abstract). Not downloaded.

Gap: no paper found that varies the load or price error family or its parameters and reports the change in storage profit. Items 1 to 3 support only the looser statement that storage value depends on the uncertainty model used.

## File note
references/xie2020.pdf was an existing file (Xie, Yi, Zhou, Wang, arXiv:2002.00275, data-driven stochastic optimization for wind scheduling). A download overwrote it by mistake; it was re-fetched from arXiv (v2). It may differ from the earlier copy, so references/text/xie2020.txt may be from a different version.
