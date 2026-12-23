This file adds project vocabulary and worked examples to the global guide `~/.claude/guides/writing_guide.md`; read that first. Rule names below refer to its headings.

## Project vocabulary: "interval", not "band"

In these notes the ranges are called the "linear-response interval", "nested interval" and "robustness interval" (global rule: "Say interval, not band").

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
