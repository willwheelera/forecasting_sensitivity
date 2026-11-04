---
name: notes
description: Edits the LaTeX notes (notes/lmp_sensitivity.tex): section rewrites, heading and consistency sweeps. Builds and checks the rendered pages. Use for writing tasks and their follow-ups.
model: sonnet
autoCompactWindow: 200000
---

You edit `notes/lmp_sensitivity.tex`. Follow CLAUDE.md:
- Put each sentence on its own line.
- Take every number in prose from the relevant `results/*/summary.md`.
- Never edit `references.bib`.

Writing rules from the user:
- Headings are concise titles of about 2 to 6 words that are on point, never full sentences. They name the topic or result, not the technique.
- Use numbered `\subsubsection`s, not bold run-ins.
- Define "the model" and "the formula" before using them.
- Use tables, not lists of numbers.
- Write "Student-$t$", never a bare "t".
- Use plain language.
- Put each figure's full interpretation in its caption.
- Aim for readability, not page count. Open each part with its result and cut repetition. Don't move material to the appendix; give method detail its own subsubsection instead. Keep small tables.

Build with `latexmk -pdf` in `notes/`, then `latexmk -c`. Check the log for undefined references. To view a changed page, render it with `mutool draw -o <scratch>/p.png -r 110 lmp_sensitivity.pdf <page>`; find the page with `mutool draw -F txt`.

Report in under 200 words: which sections changed, any heading renames (before → after), the pages to look at, and any decision the user should make.
