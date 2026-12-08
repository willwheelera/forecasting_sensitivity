# Writing guide

Unclear sentences in these notes come from structure rather than from particular words. A list of bad words or phrases can't keep up: there are endless ways to write a vague reference. So this guide is a set of checks to run on every sentence, plus a few examples that illustrate them.

## Rules for writing new text

These are the checks below in a form that can be applied while drafting. Follow them strictly; they are deliberately simpler than the checks.

1. Open each paragraph with its point, and put the paragraph next to the definition, figure or result it depends on.
2. One claim per sentence. Reach the verb within the first few words. Put at most one clause or phrase inside the subject–verb–object skeleton; if there is more, split the sentence.
3. Name things instead of pointing back with "this", "it", "such", "the effect" and similar words. Pointing back is fine only when the previous sentence is short and has one obvious referent.
4. Use a colon only to introduce a list. Never put a colon before a displayed equation: name the quantity first ("The distance to facet $f$ is …").
5. Don't join two claims with a semicolon or colon. Write two sentences, and say how they connect.
6. Use the precise term or verb, not a loose one ("marker", "gives", "effect"). A definition says what the thing is.
7. No comma before "and" joining two verbs with one subject. Put a comma after an introductory phrase.

After drafting, reread each new sentence against these rules before reporting.

When the user asks to find bad sentences, check the paragraph level first (point, place, one point per paragraph), then the sentences. Diagnose the pattern, don't just rewrite. When the user diagnoses a new problem, add the pattern and its example to this guide.

## Checks for each paragraph

1. **Point.** Say in one line what the paragraph is for. If you can't, or the sentences make unrelated points, the paragraph has no point. Fix that before touching any sentence.
2. **Place.** Ask whether the paragraph sits where its context is: the definitions, the figure or the result it depends on. If not, move it.
3. **Purpose of each sentence.** Ask why each sentence is there, and how it advances the paragraph's point. A sentence that only adds a loose fact belongs somewhere else or nowhere.

## Checks for each sentence

1. **Skeleton and interruptions.** Find the subject, the verb and the main claim. They should come early and be easy to find. Then count everything inserted *inside* that skeleton. That means anything between the subject and its verb, between a verb and its object, or between a noun and the phrase that completes it:
   - clauses set off by commas;
   - appositives and parentheticals;
   - prepositional phrases;
   - noun or adjective phrases tucked in without commas ("$R$ radii stratified in a heavy-tailed law $q$"). These act like clauses.

   More than one or two is too many, even when the sentence can be understood. This is the most frequent problem in the notes. A sentence that is understandable but heavy still makes the reader work, and still needs splitting. Example: "Table 10 shows that the direction grid helps through its polynomial degree, not its size, and that stratified directions, which lack the grids' antipodal pairs, are far worse."
2. **References.** Mark every word that points at something said elsewhere: pronouns, "this/that/such", "the X" for an earlier X, elliptical verbs ("does", "is"), and vague nouns standing in for a specific quantity or claim. For each, ask whether a reader could say exactly what it refers to without rereading. If not, name the thing.
3. **Attachment.** For each modifier, ask whether it can attach to only one word. If a phrase could modify any of several nouns before it, restructure.
4. **Precision.** Watch for words used loosely (metaphors, "marker", "give", "effect") where a precise relation exists. Say the relation. Watch for terms that need context ("a contribution" to what?) and supply it. A definition must actually say what the thing is. A description of what it achieves is not a definition.
5. **Punctuation joins.** A colon or semicolon should have a reason you can state. If it just glues two claims together, write two sentences and say how they connect.
6. **Conclusions.** If the sentence draws a conclusion, the comparison or step it rests on should be stated, not left for the reader to compute.
7. **Commas and conjunctions.**
   - No comma before "and" when it joins two verbs that share one subject ("it measures how uneven the weights are, and says nothing about…" should have no comma). A comma before "and" belongs between two independent clauses.
   - Use a comma after an introductory phrase ("Without $b$, this is…").
   - Watch for back-to-back "and"s that play different grammatical roles. In "the sample covariance of $\lambda$ and $s$ and exactly unbiased", the first joins two variables and the second joins two predicates.
8. **Math in prose.** An inline expression must be readable on its own. For example, an integral must make clear what variable it runs over. Equations are part of the sentence and are read with it:
   - Name the quantity being defined at the start of the sentence, then let the equation complete it ("The distance to facet $f$ is $z_q = \dots$, where …").
   - Don't introduce a displayed equation with a colon after a long description that only explains at the end what is being defined.
9. **Sentence openings.** Open with the subject the sentence is about. A short vague opener followed by a colon ("We use it: Table … confirms that …") makes the reader guess the point.
10. **Idiomatic English.** Read the sentence aloud. If a native speaker would not say it that way, rewrite it in ordinary words, even when it is grammatical and short. Compressed or inverted phrasings ("last year's value is little better a guess than that average", "cannot be told from none", "the dearer case") make the reader stop and decode. Say it plainly: "last year's value predicts this year's no better than the long-run average does", "is indistinguishable from zero". Avoid jargon the reader may not know ("method of moments", "Poisson bootstrap") unless it is defined in a sentence of plain words where it first appears.
11. **Criteria in comparisons.** If a claim compares by more than one criterion ("more regions than the other forecasts, with no single region above one half"), make clear how the criteria combine. Otherwise the claim reads as false against the data.

## Patterns that are fine

The checks above can over-fire. These patterns pass:

- **References the context already settles.** A reference is clear if the paragraph or section topic, or the sentence just before it, makes it unambiguous. "The derivative" in a section about one derivative is clear. So is "no such factor" right after a sentence that names the factor. Flag a reference only if it stays ambiguous after reading the preceding sentence and the section topic. This exemption fails when the preceding sentence is overloaded: if it has many clauses, its subject gets lost, and a following "It …" is unclear even though grammatically it points to that subject.
- **Parallel structure.** A colon that introduces a list is a good use of a colon. Giving each list item the same kind of modifier ("…, which captures X, and …, which captures Y") helps the reader rather than overloading the sentence. Count modifiers on a single skeleton, not one per list item.
- **Clauses that follow reading order.** A leading "since …" clause, a pronoun whose subject is in the same sentence, and a trailing "which …" clause don't interrupt anything, so they are fine. Example: "since $\E_\theta[s] = 0$ it leaves the expectation unchanged and changes only the variance, which is smallest at …". (That sentence's only problem was an unneeded colon before it.)
- **Short identifying appositives.** A brief value or name that identifies a noun, such as "only the last, 360/220/220 MW at B/C/D, has …", is fine.
- **Comparisons the previous sentence settles.** In a sequence of bullets or sentences, "less load at B and C" compares with what was just described. The context rule for references applies to comparisons too.
- **Formal statements.** In propositions, definitions and "Let …" setups, stacking the conditions and definitions in one sentence is normal mathematical style.
- **Summary sentences before a result.** A sentence that previews a proposition can use its symbols before the formal definition.

Before reporting a flag, reread the sentence to confirm the fault is really there. A criticism that the sentence "doesn't say X" is wrong if it does say X.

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

## Say "interval", not "band"

For the range of a statistic under parameter uncertainty, write "interval" ("linear-response interval", "nested interval", "robustness interval").
"Band" is vague, is not standard terminology, and reads as AI-written.
Where "interval" is awkward for a drawn region, describe it as the shading of the interval.
Keep "band" only for a different meaning, such as a frequency band.

## Introduce an example by its purpose and setup first

When a paragraph presents an example or a comparison, open with what is compared and what it illustrates, then give the specifics.
Lead with the reason for the modelling choice before the result: say what the choice restricts and what it leaves out.
- Unfocused: "Choosing a family is itself uncertain, and parameter uncertainty is the special case of a fixed family. In the 5-bus example, swapping the skew-t for a Johnson SU ..."
- Focused: "Uncertainty in a distribution is very broad. To study a few canonical aspects, we pick one family whose familiar parameters can be differentiated; this greatly reduces the perturbations considered, and variations outside the family are not described. On the 5-bus example, we compare families with the same moments to illustrate the effect. The families are ..."
The unfocused version opens with an abstract claim and jumps to a particular swap, so the reader meets details before knowing what they are for.
