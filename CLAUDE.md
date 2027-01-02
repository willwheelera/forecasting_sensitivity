# CLAUDE.md

Research code on distributional sensitivity of LMPs to forecast-error models. The aim is for battery operators to understand short-term (≤ 1 day) price uncertainty. `README.md` holds the motivation, literature, plan and results so far. Read it before starting new work.

## Environment

- Use **uv**, not conda or pip. Run everything as `uv run …`; system `python3` lacks the dependencies.
- Add packages with `uv add <pkg>`, or `uv add --dev <pkg>` for tooling. Never edit `uv.lock` by hand.
- Tests: `uv run pytest` (~135 s) skips tests marked `slow`; `uv run pytest -m ""` (the full suite) runs them too. After a change, including to `lmpsens/`, run only the tests it touches.
  - Tests over 5 s carry the `slow` marker (synthetic-recovery checks in the tracking, families and importance scripts). Run `uv run pytest -m slow` after changing a script those tests cover.
  - Run only the tests a change touches (e.g. `-k "joint_hours or grid_cases"`), also right before a commit, never the default or full suite (`-m ""`) before a commit. Run the full suite about once a week, on an evening (after 5pm) with no other jobs running, and record the date under "Weekly full test suite" in the job queue; otherwise only when the user asks. Coder briefs name the test files or keywords. The user has objected to full runs twice (2026-12-21, 2026-12-30).
- `uv run python experiments/<name>.py` generates data, then `uv run python figures/<name>.py` plots it. The project is installed in editable mode (hatchling build in `pyproject.toml`), so `lmpsens`, `figures` and `experiments` import from any directory and `python -m experiments.<name>` also works.
- **Memory, cores and timing.** WSL has 31 GB of RAM and 8 GB of swap, and the Windows C: drive that holds the WSL disk is nearly full. Six parallel `case118_nested` jobs once used about 30 GB and stalled the machine, so memory, not cores, limits parallel jobs.
  - Before running jobs in parallel, measure one job's peak memory on a small run (`/usr/bin/time -f "%M KB" …` at two sizes, then extrapolate). Also check how caches and accumulators grow with solves or regions (e.g. the region cache in `case118_sampling`), not just with n. Keep the total across concurrent jobs under **20 GB**. A full 118-bus run (`--buses all --B 1000 --R 1000`) peaks at about 7.5 GB, so run at most two at a time.
  - Start every long or parallel job under a per-process memory cap so that it fails with a MemoryError instead of stalling the machine: `(ulimit -v 10000000; uv run python …)` (the limit is in KB; 10000000 ≈ 10 GB). systemd `MemoryMax` is not enforced under this WSL.
  - Check `df -h /mnt/c` before a job that writes large files, and keep logs short (no per-sample output).
  - Agents running tests or jobs alongside other work use at most 4 cores; a single long production run off-hours uses about 12. (`nproc` shows 4 because `OMP_NUM_THREADS=4` is set; the machine has 20 logical CPUs.)
  - Time cost comparisons serially on a small set: task times in a parallel pool are inflated 2-8x and unevenly across methods. Use the pool for variances only. Set the BLAS thread environment variables before importing numpy.
  - The job queue is `notes/job_queue.md`.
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
- **Never mention case118.** It is not in the paper (NY and TX only; user, repeated 2026-12-08). Name runs by case ("the TX nested run"), not by script name (`case118_nested.py` and `case118_is_prod.py` run NY and TX), and don't propose case118 checks or results.
- **Grids are never pooled.** NY and TX are independent cases: no rank correlation, count ("33 of 34"), regression or fit across both. Compute each statistic per grid and report the two side by side. State "per grid" in briefs. (A pooled screening check on 2026-12-14 looked perfect only because TX values in $/MWh are 50 to 100 times NY's.)
- **Check the method before describing it.** Read `framing` and the Estimators subsection of `notes/paper_outline.tex` first; don't paraphrase from memory. The local method B is a heuristic sensitivity (a linear response scaled by Δ), not an sd, and has no distributional shape: for bounded quantities the local interval is drawn on a transformed scale (logit, log, shifted log). Never form a ratio of nested sd to B in text, tables or figures. Tables give nested sd and B as separate columns, plus sampling error, parameter (inferred distribution) error and the total, which is the most practical quantity for users.
- **Audit inputs before a run variant** (another season, grid, block, cap). List every fitted input the run reads (θ0 fits, tracker ranges Δ and Δ', outer law correlations, bus correlation, nugget, lag correlations, charging hour law, capacity factors, load ratios, fast start calibration) and confirm each is fitted for the variant. If any input is not, fit it first; reusing another variant's fit is not acceptable when the fit can be done. Put the audit table in the brief and report before asking the user to launch. An all year fit stays all year; a summer fit is refitted for winter, including the load level of the operating point. Apply this without asking (the winter runs of 2026-12-30 drew summer ranges, and the user objected).
- **Seed all randomness** with `np.random.default_rng(seed)` and record the seeds, so results reproduce exactly.
- **Label every error quantity** as the raw ISO forecast error (actual − ISO forecast) or the error of a modified (bias-corrected, tracked) forecast.
- **State units explicitly:** $/MWh for prices and MW for loads and errors. Say whether a sensitivity is taken at fixed variance or fixed scale.
- Keep numbers in prose consistent with the generated `summary.md`. When an experiment is rerun, update README results from its output; never retype numbers from memory.
- Before citing a new paper, check its identifier against CrossRef (`api.crossref.org/works/<doi>`) or the arXiv API, then give the user the identifier to add to Zotero.

## Code style

- Write small numpy-vectorised functions with a short docstring that states shapes (e.g. `(n, P)`) and the math being computed.
- Comment sparingly, on the *why* (e.g. the hand-derived region boundaries).
- Name the library at the call, e.g. `scipy.spatial.HalfspaceIntersection(...)` or `stats.chi.isf(...)`, not a top-of-file `from scipy.spatial import ...`. A local import just before use is fine, and so is an exception where the qualified name won't fit on the line.
- Keep the library free of plotting. Data generation scripts belong in `experiments/`, plotting scripts belong in `figures/`.
- Figures:
  - Palette: C1 `#2a78d6`, C2 `#eb6834`, C3 `#1baf7a`, ink `#0b0b0b` / `#52514e`, grid `#e4e3df`, surface `#ffffff` (white, matching slides and pages).
  - Save PDF with `pdf.fonttype = 42` (embedded TrueType fonts).
  - A legend for ≥ 2 series.
  - Before reporting, run with `--png` and look at the PNG. PDFs are the deliverable, for papers, presentations and viewing; PNGs are only for quick checks or sharing remotely.
- Scratch output goes to the session scratchpad, never the repo root (stray parquets, CSVs and a .npy once landed there, now in `results/stray_root_files_2026-12/`). Kept output goes through a script to `results/<experiment>/` or `data/<source>/`. Briefs for agents that may run inline Python say this, and after an agent finishes check `git status --short | grep '^??'` for new root files.
- Don't create new top-level files or directories without reason. `main.py` is an unused uv placeholder.

## Discussing results (topic queue)

- Open discussion topics live in `notes/topic_queue.md`. Read it at the start of a session that continues earlier work.
- Carry out all requested tasks first, then report one topic. Agent reports arriving in between don't each get their own reply topic.
- A topic directly relevant to the current conversation may go to the front of the queue instead of the end.
- Running jobs are listed under "Running" until their results are ready.

## Cluster jobs

- Jobs over about 4 to 6 hours go to the user's 40 core slurm cluster; Claude writes the submit script and gives it to the user. Shorter jobs run locally under the memory rules above. Cluster details (partition, account, environment, Gurobi) are in the `cluster-setup-details` memory; the pipeline is `experiments/cluster/submit.py` (see `experiments/cluster/README.md`).
- Request at least twice the estimated time; multi hour jobs ask the full 30 h cap (the TX winter plain run, given 3 h from a summer scaled guess, died at 228 of 2000 draws).
- Chain every pipeline step as slurm dependencies, including a backup `--resume` job (`afternotok`) after any step that may time out, so the user submits once.

## Git

- Commit only when asked. Commit to `main`; don't branch (single-user repo, and the cluster clones `main`). Right after a commit, push main to origin without asking. When the next step is a cluster submission that needs new code, commit and push the ready work without asking, then give the user the sync and submit steps. Still exclude PDFs, large results and raw downloads (e.g. `data/eia8602019*`). Report the commit (hash, file count) in one line.
- Don't commit PDFs (notes builds, result figures); commit code and `.tex`, README and CLAUDE.md sources. Leave the PDFs already tracked alone unless asked to untrack them.
- `results/` is regenerated by the experiments. Ask before committing large outputs.

## Latex documents

- Ignore page count while revising `notes/paper.tex` (user, 2026-12-28); the page cap is handled once the paper is in good shape. Don't offer merges or cuts to save pages or report page counts as an issue; the page-cap question stays in the topic queue for later.
- Never reword sentences the user edited by hand (global `CLAUDE.md`, "Writing style"); the editor and notes agents add new sentences and fix typos only.
- After new text is added to the notes, run the `editor` agent on the changed lines, send its flags back to the writer (the `notes` agent via SendMessage, or yourself) to fix, and only then report to the user. The user should not have to review the flags.
- Source and figure format rules are in `~/.claude/guides/writing_guide.md` ("LaTeX notes: format").

## Referee and paper notes

- Paper summaries are in `references/summaries/<stem>_summary.md` and extracted text in `references/text/<stem>.txt`; `notes/literature.md` is an index of what has been read. Generated results summaries are `results/*/summary.md`.
- Referee reports go to `notes/referee/<YYYY-MM-DD>_<short name>.md`. The previous paper's reviews are in `interconnection_paper_review.md`. The target venue is IEEE Transactions on Energy Markets, Policy and Regulation unless the brief says otherwise.
- Run two referees in parallel: one told to read `interconnection_paper_review.md` before reviewing and one after its draft (user, 2026-12-16), so one uses the real reviewers' view as perspective and one stays independent of it. The brief gives only what to review, the venue and the timing, with no account of our aims or contribution. Not run yet: the outline needs more work first.
- The referee agent skips the files that record the project's own framing: `README.md`, `notes/related_work_comparison.md`, `notes/lit_shortlist.md`, `notes/discussion_log.md`, the topic and job queues, and memory files.
- Library/solver details for agents: see Environment (uv, Gurobi, `lmpsens.dcopf.Network` updated in place instead of rebuilt per solve).
