# CLAUDE.md

Research code on distributional sensitivity of LMPs to forecast-error models. The aim is for battery operators to understand short-term (≤ 1 day) price uncertainty. `README.md` holds the motivation, literature, plan and results so far. Read it before starting new work.

## Environment

- Use **uv**, not conda or pip. Run everything as `uv run …`; system `python3` lacks the dependencies.
- Add packages with `uv add <pkg>`, or `uv add --dev <pkg>` for tooling. Never edit `uv.lock` by hand.
- Tests: `uv run pytest`, or `uv run pytest -x -q` for a quick check. Run them after any change to `lmpsens/`.
- `uv run python experiments/<name>.py` generates data, then `uv run python figures/<name>.py` plots it. The project is installed in editable mode (hatchling build in `pyproject.toml`), so `lmpsens`, `figures` and `experiments` import from any directory and `python -m experiments.<name>` also works.
- Solver: Gurobi for everything. The academic license is at `~/gurobi.lic` and expires 2027-05-27.
  - `lmpsens.dcopf.Network` keeps one gurobipy model and only updates load and bounds between solves. Use this pattern for any repeated Monte Carlo solves; rebuilding a model per sample is ~10× slower, and going through Egret + Pyomo ~100×.
  - Egret models use `"gurobi_direct"`.
- `Egret/` is a separate local git clone, gitignored and **not installed**. The project uses `gridx-egret` from PyPI. Don't edit `Egret/` unless asked.

## Layout

- `lmpsens/` is the reusable library: OPF wrappers, distributions with closed-form scores, exact 1-D expectations, and MC estimators.
- `experiments/` holds data-generation scripts. Each writes `summary.md` and its data (e.g. `data.npz`) to `results/<experiment>/`.
- `figures/` holds plotting code:
  - `plots.py` has general plot types (price map, densities, convergence, reweighting sweep, robustness band). Each draws on axes it is given and knows nothing about a particular case.
  - `style.py` has the palette and axis style.
  - `<experiment>.py` scripts load `results/<experiment>/` data, lay out figures, set case-specific titles and labels, and save the figures there as PDF. Saving is written inline (`fig.tight_layout()`, `fig.savefig(...)`), not through a helper, and the script ends with `plt.show()`. A `--png` flag also writes PNG copies. When running a figure script myself, set `MPLBACKEND=Agg` so `plt.show()` doesn't block.
  - When a new case needs a plot type that exists, reuse the function in `plots.py`; add a new general function there rather than plotting inline in a script.
- `notes/literature.md` records what we learned from papers read in full (key results, what we use, what they don't do) and a to-read list. Check it before re-reading a paper, and add a section after reading a new one.
- `notes/` holds LaTeX write-ups that include figure PDFs from `results/` via `\graphicspath`. Build with `latexmk -pdf`, then `latexmk -c` to remove auxiliary files.
- `tests/` holds pytest tests.
- `references.bib` is exported from the user's Zotero library and is the single source of references. Don't edit it by hand; Zotero overwrites it.

## Research rules

- **Validate every estimator against something exact before trusting it.** Use a closed form, a 1-D piecewise-constant expectation (`lmpsens.exact1d`), or a finite-difference check. Add a test when you add a distribution or estimator.
- Score functions and CDF gradients must pass a numerical-derivative test (see `tests/test_toy.py`).
- **Report Monte Carlo results with standard errors**, plus the number of OPF solves. Compare estimators at equal solve budgets.
- **Remember that pathwise gradients of LMPs are zero almost everywhere** under linear costs, because prices are piecewise constant in net load. Don't propose autodiff through the OPF as a sensitivity estimator without addressing this.
- **Don't trust ESS alone for importance reweighting.** A lighter-tailed proposal can show a healthy ESS and still be badly wrong. Prefer heavier-tailed proposals and check against a known case.
- **Seed all randomness** with `np.random.default_rng(seed)` and record the seeds, so results reproduce exactly.
- **State units explicitly:** $/MWh for prices and MW for loads and errors. Say whether a sensitivity is taken at fixed variance or fixed scale.
- Keep numbers in prose consistent with the generated `summary.md`. When an experiment is rerun, update README results from its output; never retype numbers from memory.
- Before citing a new paper, check its identifier against CrossRef (`api.crossref.org/works/<doi>`) or the arXiv API, then give the user the identifier to add to Zotero. Never cite from memory unverified.

## Code style

- Write small numpy-vectorised functions with a short docstring that states shapes (e.g. `(n, P)`) and the math being computed.
- Comment sparingly, on the *why* (e.g. the hand-derived region boundaries).
- Keep the library free of plotting. Data generation scripts belong in `experiments/`, plotting scripts belong in `figures/`.
- Figures:
  - Palette: C1 `#2a78d6`, C2 `#eb6834`, C3 `#1baf7a`, ink `#0b0b0b` / `#52514e`, grid `#e4e3df`, surface `#fcfcfb`.
  - One y-axis per chart.
  - Direct labels or a legend for ≥ 2 series.
  - Before reporting, run with `--png` and look at the PNG. PDFs are the deliverable, for papers, presentations and viewing; PNGs are only for quick checks or sharing remotely.
- Don't create new top-level files or directories without reason. `main.py` is an unused uv placeholder.

## Git

- Commit only when asked. Branch first if on the default branch.
- `results/` is regenerated by the experiments. Ask before committing large outputs.

## Latex documents

- Before writing or editing the notes, read `notes/writing_guide.md` (patterns of unclear writing, with examples) and check new text against it. Add new patterns there when the user diagnoses one.
- After new text is added to the notes, run the `editor` agent on the changed lines, send its flags back to the writer (the `notes` agent via SendMessage, or yourself) to fix, and only then report to the user. The user should not have to review the flags.
- Each sentence on its own line (usually); sometimes phrases or lists might get their own lines as well.
- Figures should try to be sized correctly in the original so that width and height do not need to be changed in includegraphics.
