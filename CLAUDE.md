# CLAUDE.md

Research code on distributional sensitivity of LMPs to forecast-error models. The aim is for battery operators to understand short-term (≤ 1 day) price uncertainty. `README.md` holds the motivation, literature, plan and results so far. Read it before starting new work.

## Environment

- Use **uv**, not conda or pip. Run everything as `uv run …`; system `python3` lacks the dependencies.
- Add packages with `uv add <pkg>`, or `uv add --dev <pkg>` for tooling. Never edit `uv.lock` by hand.
- Tests: `uv run pytest` (~76 s) skips tests marked `slow`. Run it after any change to `lmpsens/`.
  - Tests over 5 s carry the `slow` marker (synthetic-recovery checks in the tracking, families and importance scripts). Run `uv run pytest -m slow` after changing a script those tests cover, and the full suite `uv run pytest -m ""` before a commit.
- `uv run python experiments/<name>.py` generates data, then `uv run python figures/<name>.py` plots it. The project is installed in editable mode (hatchling build in `pyproject.toml`), so `lmpsens`, `figures` and `experiments` import from any directory and `python -m experiments.<name>` also works.
- **Memory, cores and timing.** WSL has 31 GB of RAM and 8 GB of swap, and the Windows C: drive that holds the WSL disk is nearly full. Six parallel `case118_nested` jobs once used about 30 GB and stalled the machine, so memory, not cores, limits parallel jobs.
  - Before running jobs in parallel, measure one job's peak memory on a small run (`/usr/bin/time -f "%M KB" …` at two sizes, then extrapolate). Also check how caches and accumulators grow with solves or regions (e.g. the region cache in `case118_sampling`), not just with n. Keep the total across concurrent jobs under **20 GB**. A full 118-bus run (`--buses all --B 1000 --R 1000`) peaks at about 7.5 GB, so run at most two at a time.
  - Start every long or parallel job under a per-process memory cap so that it fails with a MemoryError instead of stalling the machine: `(ulimit -v 10000000; uv run python …)` (the limit is in KB; 10000000 ≈ 10 GB). systemd `MemoryMax` is not enforced under this WSL.
  - Check `df -h /mnt/c` before a job that writes large files, and keep logs short (no per-sample output).
  - Agents running tests or jobs alongside other work use at most 4 cores; a single long production run off-hours uses about 12. (`nproc` shows 4 because `OMP_NUM_THREADS=4` is set; the machine has 20 logical CPUs.)
  - Time cost comparisons serially on a small set: task times in a parallel pool are inflated 2-8x and unevenly across methods. Use the pool for variances only. Set the BLAS thread environment variables before importing numpy.
  - Jobs of about 30 minutes or more run at lunch or 5pm-9am. List them in `notes/job_queue.md`; the user says when to start them. Short runs are fine anytime.
- Solver: Gurobi for everything. The academic license is at `~/gurobi.lic` and expires 2027-05-27.
  - `lmpsens.dcopf.Network` keeps one gurobipy model and only updates load and bounds between solves. Use this pattern for any repeated Monte Carlo solves; rebuilding a model per sample is ~10× slower, and going through Egret + Pyomo ~100×.
  - Egret models use `"gurobi_direct"`.
- `Egret/` is a separate local git clone, gitignored and **not installed**. The project uses `gridx-egret` from PyPI. Don't edit `Egret/` unless asked.

## Layout

- `lmpsens/` is the reusable library: OPF wrappers, distributions with closed-form scores, exact 1-D expectations, and MC estimators.
- `experiments/` holds data-generation scripts. Each writes `summary.md` and its data to `results/<experiment>/`. Save raw draws and per-replication estimates as tidy parquet, not only aggregates, so figures can re-slice N without rerunning; put the aggregation function in the experiment module and import it in the figure script. Size the saved data to the question (draws reproducible from a recorded seed need not be stored).
- `data/<source>/` holds processed data (parquet, cleaned tables), including converted raw data. `results/` is only for sampling, solving and time-series outputs. Scripts that download or convert data are not experiments; they live in `data_prep/`.
- `figures/` holds plotting code:
  - `plots.py` has general plot types (price map, densities, convergence, reweighting sweep, robustness band). Each draws on axes it is given and knows nothing about a particular case.
  - `style.py` has the palette and axis style.
  - `<experiment>.py` scripts load `results/<experiment>/` data, lay out figures, set case-specific titles and labels, and save the figures there as PDF. Saving is written inline (`fig.tight_layout()`, `fig.savefig(...)`), not through a helper, and the script ends with `plt.show()`. A `--png` flag also writes PNG copies. Scripts don't force a backend; set `MPLBACKEND=Agg` when running them non-interactively.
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
- **Label every error quantity** as the raw ISO forecast error (actual − ISO forecast) or the error of a modified (bias-corrected, tracked) forecast.
- **State units explicitly:** $/MWh for prices and MW for loads and errors. Say whether a sensitivity is taken at fixed variance or fixed scale.
- Keep numbers in prose consistent with the generated `summary.md`. When an experiment is rerun, update README results from its output; never retype numbers from memory.
- Before citing a new paper, check its identifier against CrossRef (`api.crossref.org/works/<doi>`) or the arXiv API, then give the user the identifier to add to Zotero. Never cite from memory unverified.

## Code style

- Write small numpy-vectorised functions with a short docstring that states shapes (e.g. `(n, P)`) and the math being computed.
- Comment sparingly, on the *why* (e.g. the hand-derived region boundaries).
- Name the library at the call, e.g. `scipy.spatial.HalfspaceIntersection(...)` or `stats.chi.isf(...)`, not a top-of-file `from scipy.spatial import ...`. A local import just before use is fine, and so is an exception where the qualified name won't fit on the line.
- Keep the library free of plotting. Data generation scripts belong in `experiments/`, plotting scripts belong in `figures/`.
- Figures:
  - Palette: C1 `#2a78d6`, C2 `#eb6834`, C3 `#1baf7a`, ink `#0b0b0b` / `#52514e`, grid `#e4e3df`, surface `#ffffff` (white, matching slides and pages).
  - One y-axis per chart.
  - Put series on the same axes only if the reader should compare them; give a quantity on a very different scale its own panel.
  - Save PDF with `pdf.fonttype = 42` (embedded TrueType fonts).
  - Direct labels or a legend for ≥ 2 series.
  - Before reporting, run with `--png` and look at the PNG. PDFs are the deliverable, for papers, presentations and viewing; PNGs are only for quick checks or sharing remotely.
- Don't create new top-level files or directories without reason. `main.py` is an unused uv placeholder.

## Discussing results (topic queue)

- Open discussion topics live in `notes/topic_queue.md`. Read it at the start of a session that continues earlier work.
- Each reply gives the user **one** topic to respond to, with at most one open question.
  - Carry out all requested tasks first, then report one topic.
  - Anything else that comes up (new results, side findings, follow-up ideas, further questions) goes into the queue and waits. Agent reports arriving in between don't each get their own reply topic.
- New topics go at the end of the queue. A topic directly relevant to the current conversation may go to the front instead.
- Remove a topic once it has been covered. Running jobs are listed under "Running" until their results are ready.
- Say "Good point to /clear" only at a natural break: a group of related topics is finished and the next topic needs a different set of files and background. A clear must also be safe: no background agents or jobs running, and every leftover from the session (including any open question to the user, with its context) written into the topic queue (or memory). Don't suggest a clear after a single topic, or while a question is waiting for an answer; mid-task, compact instead.

## Git

- Commit only when asked. Branch first if on the default branch.
- Don't commit PDFs (notes builds, result figures); commit code and `.tex`, README and CLAUDE.md sources. Leave the PDFs already tracked alone unless asked to untrack them.
- `results/` is regenerated by the experiments. Ask before committing large outputs.

## Latex documents

- Before drafting, editing or reviewing slides (`notes/slides.tex` and slide figures), read `notes/slides_guide.md` and check every rendered page against it. Add new rules there when the user gives slide feedback.

- Before writing or editing the notes, read `notes/writing_guide.md` (patterns of unclear writing, with examples) and check new text against it. Add new patterns there when the user diagnoses one.
- After new text is added to the notes, run the `editor` agent on the changed lines, send its flags back to the writer (the `notes` agent via SendMessage, or yourself) to fix, and only then report to the user. The user should not have to review the flags.
- Each sentence on its own line (usually); sometimes phrases or lists might get their own lines as well.
- Figures should try to be sized correctly in the original so that width and height do not need to be changed in includegraphics.
