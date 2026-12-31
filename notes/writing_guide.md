This file adds project vocabulary and worked examples to the global guide `~/.claude/guides/writing_guide.md`; read that first. Rule names below refer to its headings.

## Project vocabulary: "interval", not "band"

In these notes the ranges are called the "linear-response interval", "nested interval" and "robustness interval" (global guide, "Banned phrasing").

## Vocabulary

- **"Standardized coordinates."** Say it once where the transformation is defined; never "whitened". Afterwards use the variables. Use the defined term (flux $\Phi_f$, not "crossing rate").
- **"gap"** only for the degenerate-LMP price gap (no longer reported since 2026-12-08). Use "discrepancy" for differences between estimates, methods, or model vs data (e.g. linear vs nested interval), and otherwise "difference". The user had to repeat this several times (2026-12-04, 2026-12-10), so check every reply, note and queue entry for "gap" before sending.
- **The 5-bus example**: never "base case" (it is the base of nothing and nothing builds on it, so the name misleads; use neutral, accurate names and own the choices made in the notes) or "Li's case". It is modified from Li (2007); say "Li's network" only for the unmodified published system. Code config `PJM5_CASE=base`: Solitude at $100/MWh, forecast 320/220/260 MW. `solitude30` (Solitude $30, 360/220/220 MW) is the older setup, with results in `results/<experiment>_solitude30/`. The config name stays in code only.
- **"Data sampling"** is the name for sampling from the historical error record (the two-level Bayesian bootstrap over years and days, `experiments/ny_bootstrap.py`), not "direct sampling" or "nonparametric model".
- **Figures.** Prefer a probability-crossing figure (ordered continuous colour map with colorbar) over a table of facet distances. The 3-bus toy has its own document, `notes/toy_3bus.tex`; the main notes leave it out.

## One worked example

> A contribution is the change in $Q$ under a change in the model that $n$ days of data could barely detect.
> Estimation error is a floor: a systematic misspecification such as a persistent bias adds to it and does not shrink with $n$.
> As a marker of that, the figures also show the effect of a bias of 0.67 standard deviations at every bus, the size Hodge, Lew and Milligan report for NYISO day-ahead forecasts.
> $I$ is sampled from the model's own scores ($2^{18}$ samples, no OPF solves), checked against the Gaussian closed form.

- **Paragraph.** It has no point: the four sentences make four unrelated points. It also sits after an unrelated figure, away from the definitions it depends on.
- **Sentence 1.** It has no visible purpose, and "contribution" lacks its context.
- **Sentence 2.** The colon has no reason, and the main point is unclear.
- **Sentence 3.**
  - It opens with an imprecise phrase that points backward ("as a marker of that").
  - Prepositional phrases are chained (of … of … at).
  - The closing noun phrase ("the size …") could attach to "effect", "bias", "standard deviations" or "bus".
- **Sentence 4.** It uses the wrong verb, and "own" contrasts with nothing.

## Introducing an example by its purpose first

- Unfocused: "Choosing a family is itself uncertain, and parameter uncertainty is the special case of a fixed family. In the 5-bus example, swapping the skew-t for a Johnson SU ..."
- Focused: "Uncertainty in a distribution is very broad. To study a few canonical aspects, we pick one family whose familiar parameters can be differentiated; this greatly reduces the perturbations considered, and variations outside the family are not described. On the 5-bus example, we compare families with the same moments to illustrate the effect. The families are ..."

## Project example for the sentence checks

- Skeleton and interruptions: "Table 10 shows that the direction grid helps through its polynomial degree, not its size, and that stratified directions, which lack the grids' antipodal pairs, are far worse."

## Project examples from the paper draft (2026-12-22)

- **Opening that jumps into the middle.** The first sentence "Operators plan with price statistics computed from a distribution of forecast errors" needs context first: electricity markets, a battery in a wholesale market, why price statistics matter to it, and what forecast errors are (load and renewable forecasts used to clear the market). Then narrow to the paper's question. The "DC-OPF" sentence needs to say first that market prices come from it.
- **Defining by role.** "A price statistic is the quantity whose spread across plausible distributions we measure" fails; say what we measure (mean price, spike probability, ...) and why a price user cares about each. The statistics list needed an introducing sentence and no periods after fragments. The paragraph opened with a block of variables (price, units, θ, c) and put the statistics, the main content, at the end; fix: open with the task (what a price user needs to know), then each statistic with its reason, then conventions.
- **Parameter Ranges.** "with season-years pooled and each cell standardised" uses two internal labels and no reason; say what is done in plain terms (each summer's errors shifted and scaled to mean 0 and variance 1, then all summers fitted together) and why. "The model requires |g|<2/ν and 1/ν<1/2" states a constraint without its reason (tail weights positive for a density, below 1/2 for finite variance). Validation numbers (one zone's 99th percentiles) inside the model description look like fit targets; a goodness-of-fit check goes where model choice is tested, with its purpose stated. The model must capture mean, spread, tail and skew; buses are proportional to load because data exist only per zone.
- **Error model.** The error model is a parameterization that need not be exact, so there is no "true value" of a parameter. Distribution uncertainty is the plausible range of each error-model parameter. The method and statistics are general; the battery operator is the example.
- **Good passive voice.** The opening of the Error Model subsection (paper.tex, "The forecast error distribution is parameterized by an error model …", "A skew-Student-$t$ distribution is chosen …") is the model for the global "Voice" check. Keep those passive sentences; don't convert them to "We …".

## Present tense for the study, setup apart from results (user, 2026-12-31)

Every part of the study (model setup, choices, sampling, checks) is described in the present tense: "the buses are chosen by ranking", not "all buses were ranked". A setup paragraph says what is done and why; it does not interpret results ("a large effect at the ordinary bus means ..." belongs with the results). A reason for a choice may say what the choice is meant to test ("an ordinary bus tests whether the effect reaches participants away from congestion").

## A fact without context: move it or cut it, don't bolt on a reason (user, 2026-12-31)
When a sentence has no context where it sits, first ask whether the reader needs the fact here at all. A descriptive fact about a case (its load, its capacity) goes into the sentence that introduces the case, as plain description. A choice about what to present (which buses are shown) is not model setup; it goes where the results are presented, or is cut. Don't fix a stray sentence by prefixing a causal clause ("How often X depends on Y: ...", "Each bus has its own price, so ..."); that makes it longer without giving it a place.

## No "which is a pragmatic choice" labels (user, 2026-12-31)
Never tack a label like ", which is a pragmatic choice" or ", a pragmatic target" onto a sentence. If a choice has a reason, state the reason as a plain fact; if it has none worth giving, state the choice and stop.

## Each grid gets its own sentence (user, 2026-12-31)
Grids are never pooled in prose either: don't group buses or results from New York and Texas under one description ("two buses with high prices (NY 1486 and TX 7293)"). Describe each grid's choices in its own sentence.
