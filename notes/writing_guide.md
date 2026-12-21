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
