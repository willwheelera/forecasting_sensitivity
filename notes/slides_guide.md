# Slides guide

Rules for `notes/slides.tex` and its figures, from the user's reviews and own edits (2026-12-01, 2026-12-02).
Check every rendered page against this list when drafting or reviewing slides; an agent's "checked" is not enough.

## Layout, storyline and wording

- Slide formats: figure left with bullets right; two figures; one figure with a small note; bullets with equations. Bullets run 1-2 lines, little text per slide.
- Storyline: problem → network model, DC-OPF → load distribution → price regions in load space → probability integrals over regions → error-model parameters and their uncertainty → probability flow under parameter perturbation → results per quantity per parameter sensitivity.
- Order: network → price regions → probability integrals → error-model parameters → their 1-D / skew / correlation illustrations → reference changes (data) → results.
- Each slide does one job. The price-region intro sets up the world: one panel, no forecast mark, no density. The distribution comes on the next slide (probability integrals). How the forecast point was chosen stays out of the deck.
- Never write "QMC"; spell out quasi-Monte Carlo (the acronym clashes with another one in use).
- Avoid jargon such as "step" for the reference parameter change.
- Axis and colorbar labels use symbols: $\xi_B$, $\xi_D$ (MW) for load errors, $\lambda_B$ ($/MWh) for price. Define a bus or symbol before, or on, the first slide that uses it.
- Volume vs facet illustrations: volume = density change inside a region; facet = density height at the boundaries (times speed), not a height change.
- Show the linear-response (delta-method) and nested estimates side by side wherever both exist, including where they disagree; the gap is a finding.
- A toy slide uses one hypothetical parameter setting that shows the concept, labelled hypothetical, not several versions side by side.
- When a slide needs a figure for a concept the notes already illustrate, open the notes figure's PNG and reuse its code and style, resized or on the current base-case map.

## Titles

- The title states the slide's point and supports the storyline (error model → parameter uncertainty → price uncertainty → methods).
- The title is about the slide's subject (e.g. skew), not about a dataset. NY and Texas are scenarios, never compared in a title; a difference between them can be a bullet.
- A short noun-phrase title is fine when the slide presents a quantity ("Tracking error for each parameter"); don't force a claim sentence.
- The title must make literal sense. "Importance sampling cuts the cost of shedding" reads as cheaper shedding; say what the method changes (the estimate's error per solve).

## Bullets

- A bullet is a takeaway: something the viewer would not get from the figure or table alone.
- Don't describe what the plot already shows (ranges, which curve is higher, numbers read off the axes).
- Numbers go in a table, not a sentence; leave them out if the figure already shows them.
- Don't combine a definition with a result in one bullet. Definitions go where the term first appears, results in their own bullet.
- Concise means specific, not vague. Don't shorten with loose words ("miss", "forecast-only", "point estimate", "predictive") that need a definition the slide doesn't give. Say the exact quantity, e.g. "sd over years of (next year's fitted value − its prediction from earlier years)".
- Define every term on the slide that first uses it, including method words (scan, proposal, solves).
- Report se or sd, not variance: they have the units of the numbers shown.
- If a slide brings in a second topic (e.g. tail weight on a skew slide), say why the two belong together, or move it.
- Descriptions of table rows or figure lines belong in the row or the figure label, not in bullets.
- Write bullets as terse fragments, no closing period. Cut qualifiers and filler ("large", "slightly", "in both", "here for each hour"). A definition can be a short formula plus a tag: "sd over years of fitted value − prediction (causal)".
- Discuss only what is on the slide. No pointers to earlier or later slides ("shown later").
- Every comparison needs a point: say what follows from it, or drop it ("every Δ is larger in Texas" — so what?).
- Every statement needs the context that shows why it matters. If a quantity is not used later (e.g. a region-total Δ the bands don't use), drop it.
- A number needs a reference to judge it by: "2,000 solves" means nothing alone; "2,000 solves, small next to 3 million" does.
- Don't redefine a term already defined on an earlier slide.
- Leave out method details the slide's point doesn't need (e.g. counts of OPF solves outside the caching slide). State cost as context the audience can judge: "under 0.5% of the computation", not "2,000 solves" vs "3 million solves".
- Every element on a slide must add to its point; if a bar, row or method needs a long justification to be there (e.g. a "predictive" bar), drop it.
- Define each bar or method by what it measures, in plain words ("uncertainty from limited data"), so the takeaway can compare them without restating details. Never repeat a detail (e.g. "21 summers") across bullets.
- A good takeaway says what would change the picture ("more history narrows the bootstrap bar, not the linear band"), not an abstract ranking of uncertainty sources.
- Avoid "band": it is vague and reads as AI-generated. Name the quantity ("5–95% range", "linear-response sd B").
- If the user can't reword a bullet, the concept itself is unclear: explain it plainly (what question it answers) before shortening.

## Tables

- Header and rows must agree (no "10,000 solves" header above a "10^6 solves" row).
- Show only the rows the point needs.
- A table that aggregates what the figure shows needs a reason; a table supporting a claim the figure doesn't show means the claim doesn't belong on the slide.
- Put a common scale factor in the header ("P(shed) ×10⁻⁴"); write counts as $10^4$.
- Units and "se in parentheses" go in caption lines under the table, one item per line.

## Text below a figure

- A list goes in rows, never run together on one line.
- One statement per line; two statements (e.g. "bar = interval", "tick = estimate") never share a line.
- A short list plus a separate description: split into two halves (minipage or columns).

## Figures

- Every panel says which dataset it shows in its title, abbreviated: NY / TX (or NYISO / ERCOT).
- Several curves get a legend, not text annotations at the line ends. Put the legend inside an axes with empty space, in compact rows (e.g. 2 rows × 1 column), not below the figure.
- Data points are never annotated with numbers; put numbers in a table under the figure.
- A colour encoding (e.g. year light → dark) gets a colorbar. If a vertical colorbar takes width from the plots, make it horizontal under the title.
- Save horizontal space: a y-axis label can sit above the y tick labels instead of rotated to their left.
- Marker size scales with the axes size; dense small panels need small markers.
- Tick labels hold plain numbers: put the scale (×10⁻⁴) at the top of the y axis (offset-text position), not in the tick labels or the axis label.
- Side-by-side panels with the same quantity: y label on the left panel only.
- Axis labels name units explicitly, e.g. "Δ (unitless b/σ)".
- Prefer the most intuitive reference marker: the estimate from all the data (value at the fitted parameters), not a median or mean over resamples.
- One marker = one meaning across all bars/series (e.g. tick = median everywhere); no per-bar exceptions and no extra marker types to patch them.
- Colorbars need no label when the end values say it (years); leave a small gap between a colorbar and the axes.
- Align panels along the axis with shared meaning: shared category labels (plain / importance) on the shared axis, values with different ranges on each panel's own axis.
- Long text tick labels that eat the plot area mean the figure needs a redesign.
- Error bars that are not visible mean the demonstration used too many samples; use a smaller n.
- Spread changes as % of s, not log s.
- One y-axis per chart.
- White figure background, matching the slide.
- No horizontal grid lines unless the viewer needs to read values off them.
- Legends: one row per colour (stacked), not one horizontal line of entries. If no axes has room, put it below the axes with any marker key ("Bar: …", "Tick: …") beside it on the right, the pair roughly centred under the figure, inside the figure rather than in the text column.
- Don't state what the figure makes obvious (e.g. "lower end clipped at 0" on a probability axis that starts at 0).
- Describe a range relative to the value it surrounds ("about as wide as P itself"), not as a ratio of its ends ("spans a factor of 3").
- Toy-example slides illustrate a concept, not its numbers: the toy uncertainties are made up, so a takeaway like "5 to 8 samples" is meaningless. Prefer a schematic of the mechanism (e.g. curves crossing) over a bar chart of toy values.
