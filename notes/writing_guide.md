This file adds project examples to the global guide `~/.claude/guides/writing_guide.md`; read that first.

## Project vocabulary: "interval", not "band"

In these notes the ranges are called the "linear-response interval", "nested interval" and "robustness interval".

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

## Openings that jump into the middle (paper draft, 2026-12-22)

The user found this pattern in every section and paragraph of the first draft: the opening sentence starts mid-thought, with no setup tying it to the bigger picture.
- Paper's first sentence: "Operators plan with price statistics computed from a distribution of forecast errors." It needs context first: electricity markets, who operates what (a battery in a wholesale market), why price statistics matter to them, and what forecast errors are (load and renewable forecasts used to clear the market). Then narrow to the paper's question.
- Second paragraph's first sentence: "The error distribution is an input to every such tool." "Every such" points into the previous paragraph, so the sentence belongs at the end of that paragraph. The next sentence opens the new paragraph, with "It" replaced by "The error distribution".
- "The structure of DC optimal power flow (DC-OPF) shows how the distribution enters." DC-OPF appears without saying that market prices come from it, which is why the paper uses it.

## Defining by role, and unintroduced lists (paper draft II.A, 2026-12-22)
- "A price statistic is the quantity whose spread across plausible distributions we measure." Grammatical but abstract, with unnatural word order, and it still doesn't say what a price statistic is. Fix: say what we measure (mean price, spike probability, ...) and why a price user cares about each.
- The bullet list of statistics followed unrelated sentences, was not introduced as the list of statistics, and ended fragments with periods. Fix: the sentence just before the list introduces it; fragments take no period.
- Second round on II.A: the paragraph opened with a dry block of variables (price, units, θ, c) and put the statistics, the section's main content, at the end with descriptions that read as afterthoughts; it never said why these statistics. Fix: open with the task (what a price user needs to know), introduce each statistic by why it matters, then conventions. A list that ends a paragraph needs punctuation like an equation (last item ends with a period) or a continuing sentence.
- Parameter Ranges, user's review (2026-12-22): "with season-years pooled and each cell standardised" uses two internal labels ("season-year", "cell") and gives no reason for the standardising; say what is done in plain terms (each summer's errors shifted and scaled to mean 0, sd 1, then all summers fitted together) and why. "The model requires |g|<2/ν and 1/ν<1/2" states a constraint without its reason (tail weights must be positive for a density, below 1/2 for finite variance). Validation numbers (one zone's 99th percentiles) placed inside the model description look like fit targets; a goodness-of-fit check goes where model choice is tested, with its purpose stated. The user's own edits lead with what the model must capture (mean, spread, tail, skew) and why buses are proportional to load (data exist only per zone).
- Follow-up (user): the suggested fix "Each zone's errors in each summer are first scaled ..., so that ...; all summers are then fitted together" was a run-on and mechanistic; reason first, then the step. "1/ν is the average ... and g their difference" states an equation in words and would start a sentence with a variable.

## The user's own edits to Parameter Ranges (paper draft, 2026-12-22)
Patterns from the user's rewrite of the first paragraph; apply them to new prose.
- Two short sentences that state one relation become one sentence that says the relation: "The error distribution is parameterized by an error model, where uncertainty in the forecast distribution is represented by distributions over each parameter."
- Define a technical term in parentheses at first use, in plain words: "$g$ controls skew (asymmetry between left and right tails)".
- State an effect directly instead of a counterfactual comparison: "aggregating raw errors over years results in artificially heavy tails", not "fitting ... would make the tails look heavier than in any one summer".
- Name the operation precisely: "shifted and scaled to mean 0 and variance 1", not "scale ... to mean 0 and standard deviation 1".
- Give only the condition the argument needs, as an equation, not the full set of definitions that lead to it.
- (user, 2026-12-22) The error model is a parameterization that need not be exact, so there is no "true value" of a parameter. Distribution uncertainty is described by the plausible range of each error-model parameter. The method and statistics are general; the battery operator is the example, so don't scope an opening sentence to the battery.

- 2026-12-22 (user): the opening of the Error Model subsection (paper.tex, "The forecast error distribution is parameterized by an error model …", "A skew-Student-$t$ distribution is chosen …") is a model of good passive voice: each sentence opens on the object under discussion and makes its point quickly. Keep the user's passive sentences; don't convert them to "We …".
