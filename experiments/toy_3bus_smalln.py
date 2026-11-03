"""Step 1b: at what sample size do the estimators break? (3-bus toy)

Same network and error models as experiments/toy_3bus.py. For each of REPS
replications, N_MAX errors are drawn by inverse CDF from each sampler; the
estimate at sample size n uses the first n draws, so every n comes from the same
saved dataset (estimates at different n within one replication are nested, not
independent). Cases:

  sensitivities  dE/dstd (Gaussian) and dE/dnu at fixed std (t, nu=4):
                 likelihood ratio with and without baseline, FD + CRN
  expectations   E[LMP3] under a target model: sampled directly, or reweighted
                 from a proposal (plain and self-normalised importance sampling)

All sensitivity in this toy comes from the rare VOLL region (net load > 280 MW),
so each row also records how many of the n samples landed there.

Writes results/toy_3bus_smalln/:
  samples.parquet    the draws of the first SAVE_REPS replications (all are reproducible
                     from SEED): rep, i, sampler, u, xi (MW), lmp ($/MWh)
  estimates.parquet  one row per (rep, n, case, method), every replication: estimate, se
                     (float32), exact, evals, n_voll, ess, khat (float32)
  exact_values.parquet  one row per (case, method) for E, computed by integration:
                     the large-n value of sqrt(n)*se (the sd of one term) and the
                     weight bound sup p/q (inf if unbounded)
  summary.md

Run:  uv run python experiments/toy_3bus_smalln.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import integrate, stats

from experiments.toy_3bus import BUS, D_FORECAST, NU, STD, at_fixed_variance, t_var_matched
from lmpsens.dcopf import three_bus
from lmpsens.distributions import Gaussian, StudentT
from lmpsens.estimators import importance_weights, pareto_khat, reweighted_mean, score_function
from lmpsens.exact1d import find_breakpoints

OUT = Path(__file__).resolve().parents[1] / "results" / "toy_3bus_smalln"
SEED = 20261028
REPS = 1000
N_MAX = 1000
SAVE_REPS = 20  # replications whose raw draws are saved (2%; nothing reads them, all are reproducible)
N_TABLE = (10, 30, 100, 300, 1000)
N_GRID = np.union1d(np.round(np.logspace(1, 3, 41)).astype(int), N_TABLE)
H_STD, H_NU = 3.0, 0.2  # FD steps, as in toy_3bus section C
Z95 = stats.norm.ppf(0.975)

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def snis(f, w):
    """Self-normalised IS estimate sum(w f) / sum(w) and its delta-method standard error."""
    m = (w @ f) / w.sum()
    return m, np.sqrt((w**2) @ (f - m) ** 2) / w.sum()


def chi2_div(p, q):
    """chi^2(p || q) = E_q[(p/q)^2] - 1 by quadrature; infinite when p/q is not square-integrable."""
    val, _ = integrate.quad(lambda x: np.exp(2 * p.logpdf(x) - q.logpdf(x)), -np.inf, np.inf, limit=400)
    return val - 1.0


def population_sd(pc, p, q=None, self_norm=False):
    """Population value of sqrt(n)*se for E_p[lam], from region integrals of p^2/q (exact in 1-D).

    direct (q None): sd_p(lam). IS: sd_q(w lam). SNIS: sqrt(E_q[w^2 (lam - E)^2]).
    """
    lam = pc.levels[:, BUS]
    e = pc.region_probs(p) @ lam
    if q is None:
        return np.sqrt(pc.region_probs(p) @ (lam - e) ** 2)
    edges = np.concatenate([[-np.inf], pc.breakpoints, [np.inf]])
    m2 = np.array([integrate.quad(lambda x: np.exp(2 * p.logpdf(x) - q.logpdf(x)), a, b, limit=400)[0]
                   for a, b in zip(edges[:-1], edges[1:])])  # int_R p^2/q per region
    return np.sqrt(m2 @ (lam - e) ** 2) if self_norm else np.sqrt(m2 @ lam**2 - e**2)


def summarize(est, z=Z95):
    """Per (case, method, n) over replications: relative RMSE, coverage of estimate ± z se,
    fraction of replications with no VOLL sample, median ESS/n, median Pareto k-hat, and the
    median normalised error bar sqrt(n)*se, which settles at a constant once se is trustworthy."""
    est = est.assign(err=est["estimate"] - est["exact"], nse=np.sqrt(est["n"]) * est["se"])
    est["covered"] = est["err"].abs() <= z * est["se"]
    g = est.groupby(["case", "method", "n"], observed=True)
    return pd.DataFrame({
        "rel_rmse": g["err"].apply(lambda e: np.sqrt((e**2).mean())) / g["exact"].first().abs(),
        "coverage": g["covered"].mean(),
        "p_no_voll": g["n_voll"].apply(lambda c: (c == 0).mean()),
        "ess_frac": g["ess"].median() / g["n"].first(),
        "khat": g["khat"].median(),
        "nse": g["nse"].median(),
        "evals": g["evals"].first(),
    }).reset_index()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = three_bus()
    pc = find_breakpoints(lambda xi: net.solve([0.0, 0.0, D_FORECAST + xi]).lmp, -500.0, 500.0, n_grid=201)
    lam = lambda xi: pc(xi)[..., BUS]
    b_voll = pc.breakpoints[-1]  # error above which bus 3 sheds load

    G, T = Gaussian(0.0, STD), t_var_matched(NU)
    q_heavy = StudentT(0.0, 35.0, 3.0)
    ppf = {"Gaussian 30": lambda u: STD * stats.norm.ppf(u),
           "t4 std 30": lambda u: T.sigma * stats.t.ppf(u, NU),
           "t3 scale 35": lambda u: q_heavy.sigma * stats.t.ppf(u, q_heavy.nu)}
    dist_of = {"Gaussian 30": G, "t4 std 30": T, "t3 scale 35": q_heavy}

    rng = np.random.default_rng(SEED)
    u = {s: rng.uniform(size=(REPS, N_MAX)) for s in ppf}
    xi = {s: ppf[s](u[s]) for s in ppf}
    lmp = {s: lam(xi[s]) for s in ppf}
    # FD + CRN reuses the uniforms of the sampler at theta +- h
    fd = {"Gaussian 30": (lam((STD + H_STD) * stats.norm.ppf(u["Gaussian 30"]))
                          - lam((STD - H_STD) * stats.norm.ppf(u["Gaussian 30"]))) / (2 * H_STD),
          "t4 std 30": (lam(t_var_matched(NU + H_NU).sigma * stats.t.ppf(u["t4 std 30"], NU + H_NU))
                        - lam(t_var_matched(NU - H_NU).sigma * stats.t.ppf(u["t4 std 30"], NU - H_NU))) / (2 * H_NU)}
    score = {"Gaussian 30": G.score(xi["Gaussian 30"].ravel())[:, 1].reshape(REPS, N_MAX),
             "t4 std 30": at_fixed_variance(T.score(xi["t4 std 30"].ravel()), T)[0].reshape(REPS, N_MAX)}

    # (case, target model, sampler); reweighting cases name a proposal different from the target
    sens_cases = {"dE/dstd, Gaussian 30": ("Gaussian 30", pc.expectation_grad(G)[1, BUS]),
                  "dE/dnu, t4 std 30": ("t4 std 30", at_fixed_variance(pc.expectation_grad(T)[:, BUS], T)[0])}
    targets = {"Gaussian 15": Gaussian(0.0, 15.0), "Gaussian 30": G, "Gaussian 45": Gaussian(0.0, 45.0),
               "t4 std 30": T}
    rw_pairs = [("Gaussian 15", "t3 scale 35"), ("Gaussian 30", "t3 scale 35"), ("Gaussian 45", "t3 scale 35"),
                ("t4 std 30", "t3 scale 35"), ("t4 std 30", "Gaussian 30")]
    logw = {(t, s): targets[t].logpdf(xi[s]) - dist_of[s].logpdf(xi[s]) for t, s in rw_pairs}

    rows = []
    for rep in range(REPS):
        for n in N_GRID:
            sl = slice(0, n)
            for case, (s, exact) in sens_cases.items():
                f, sc = lmp[s][rep, sl], score[s][rep, sl, None]
                n_voll = int((xi[s][rep, sl] > b_voll).sum())
                for method, base in (("LR + baseline", True), ("LR, no baseline", False)):
                    est, se = score_function(f, sc, baseline=base)
                    rows.append((rep, n, case, method, est[0, 0], se[0, 0], exact, n, n_voll, np.nan, np.nan))
                d = fd[s][rep, sl]
                rows.append((rep, n, case, "FD + CRN", d.mean(), d.std(ddof=1) / np.sqrt(n), exact, 2 * n,
                             int((d != 0).sum()), np.nan, np.nan))
            for t in ("Gaussian 30", "t4 std 30"):
                f = lmp[t][rep, sl]
                rows.append((rep, n, f"E, {t}", "direct", f.mean(), f.std(ddof=1) / np.sqrt(n),
                             pc.expectation(targets[t])[BUS], n, int((xi[t][rep, sl] > b_voll).sum()), np.nan, np.nan))
            for t, s in rw_pairs:
                f, w = lmp[s][rep, sl], np.exp(logw[t, s][rep, sl])
                ess, khat = w.sum() ** 2 / (w**2).sum(), pareto_khat(w)
                n_voll = int((xi[s][rep, sl] > b_voll).sum())
                exact = pc.expectation(targets[t])[BUS]
                est, se = reweighted_mean(f, w)
                rows.append((rep, n, f"E, {t}", f"IS from {s}", est[0], se[0], exact, n, n_voll, ess, khat))
                est, se = snis(f, w)
                rows.append((rep, n, f"E, {t}", f"SNIS from {s}", est, se, exact, n, n_voll, ess, khat))
    est = pd.DataFrame(rows, columns=["rep", "n", "case", "method", "estimate", "se", "exact", "evals",
                                      "n_voll", "ess", "khat"])
    est = est.astype({"rep": "int16", "n": "int16", "evals": "int16", "n_voll": "int16",
                      "case": "category", "method": "category"})
    # saved in float32: coverage and RMSE need ~4 digits, and the file shrinks by half
    est.astype({c: "float32" for c in ("estimate", "se", "ess", "khat")}).to_parquet(
        OUT / "estimates.parquet", index=False, compression="zstd")
    m = SAVE_REPS * N_MAX
    samples = pd.concat([pd.DataFrame({"rep": np.repeat(np.arange(SAVE_REPS, dtype="int16"), N_MAX),
                                       "i": np.tile(np.arange(N_MAX, dtype="int16"), SAVE_REPS),
                                       "sampler": s, "u": u[s].ravel()[:m], "xi": xi[s].ravel()[:m],
                                       "lmp": lmp[s].ravel()[:m]})
                         for s in ppf], ignore_index=True).astype({"sampler": "category"})
    samples.to_parquet(OUT / "samples.parquet", index=False, compression="zstd")

    # population sqrt(n)*se and weight bound; Gaussian / t^2 is not integrable, so that pair is inf
    x = np.linspace(-2000.0, 2000.0, 400_001)
    pop = [(f"E, {t}", "direct", population_sd(pc, targets[t]), 1.0) for t in ("Gaussian 30", "t4 std 30")]
    for t, s in rw_pairs:
        dom = s == "t3 scale 35"
        w_max = np.exp(targets[t].logpdf(x) - dist_of[s].logpdf(x)).max() if dom else np.inf
        pop += [(f"E, {t}", f"IS from {s}", population_sd(pc, targets[t], dist_of[s]) if dom else np.inf, w_max),
                (f"E, {t}", f"SNIS from {s}", population_sd(pc, targets[t], dist_of[s], True) if dom else np.inf,
                 w_max)]
    pop = pd.DataFrame(pop, columns=["case", "method", "pop_nse", "w_max"])
    pop.to_parquet(OUT / "exact_values.parquet", index=False)

    # ------------------------------------------------------------------ summary
    report("# 3-bus toy: where do the estimators break at small N?\n")
    report(f"Seed {SEED}; {REPS} replications; n = first n of {N_MAX} draws per replication, "
           f"{len(N_GRID)} values of n from {N_GRID[0]} to {N_GRID[-1]}. Prices from the tabulated map "
           "(identical to the LP, checked in toy_3bus). FD steps: "
           f"{H_STD} MW (std), {H_NU} (nu). Intervals: estimate ± {Z95:.2f} se.\n")
    report("P(error > 80 MW, the VOLL region) under each sampler:")
    p_voll = {s: 1.0 - dist_of[s].cdf(b_voll) for s in ppf}
    for s, p in p_voll.items():
        report(f"- {s}: {p:.4f}")
    report("\nReweighting pairs, chi^2(target || proposal) and the population ESS fraction 1 / (1 + chi^2):")
    for t, s in rw_pairs:
        c = chi2_div(targets[t], dist_of[s]) if s == "t3 scale 35" else np.inf  # Gaussian / t^2 is not integrable
        report(f"- {t} from {s}: chi^2 = {c:.3f}, ESS/n = {1 / (1 + c):.3f}")

    stats_ = summarize(est)

    lam_r = pc.levels[-1, BUS]
    report("\nShift when no sample lands in the VOLL region R. Given a miss, plain or importance-sampling"
           " estimates are unbiased for E_p[lam] - Delta_R, Delta_R = E_p[lam] - (E_p[lam] - lam_R p(R)) / (1 - q(R)),"
           " and their se does not see Delta_R. P(miss) = (1 - q(R))^n:")
    for t, s in [("Gaussian 30", "Gaussian 30"), ("t4 std 30", "t4 std 30"), *rw_pairs]:
        e_p, p_r, q_r = pc.expectation(targets[t])[BUS], 1.0 - targets[t].cdf(b_voll), p_voll[s]
        delta = e_p - (e_p - lam_r * p_r) / (1.0 - q_r)
        report(f"- {t} sampled from {s}: E = {e_p:.2f}, Delta_R = {delta:.2f} $/MWh ({delta / e_p:.0%}); "
               "P(miss) at n = 10, 100, 1000: " + ", ".join(f"{(1 - q_r) ** n:.2f}" for n in (10, 100, 1000)))

    report(f"\n## Relative RMSE and coverage (± binomial se ~ {np.sqrt(0.95 * 0.05 / REPS):.3f} near 0.95)\n")
    report("| case | method | " + " | ".join(f"n={n}" for n in N_TABLE) + " |")
    report("|---|---|" + "---|" * len(N_TABLE))
    for (case, method), d in stats_.groupby(["case", "method"], observed=True):
        d = d.set_index("n").loc[list(N_TABLE)]
        report(f"| {case} | {method} | " + " | ".join(
            f"{r.rel_rmse:.2f} / {r.coverage:.2f}" for r in d.itertuples()) + " |")
    report("\nCells: relative RMSE / coverage. Columns are samples n; FD + CRN spends 2n price evaluations,"
           " the others n.")

    report("\n## Diagnostics for reweighting: median ESS/n, median Pareto k-hat, P(no VOLL sample)\n")
    report("| case | proposal | " + " | ".join(f"n={n}" for n in N_TABLE) + " |")
    report("|---|---|" + "---|" * len(N_TABLE))
    for (case, method), d in stats_[stats_.method.str.startswith("IS from")].groupby(["case", "method"], observed=True):
        d = d.set_index("n").loc[list(N_TABLE)]
        report(f"| {case} | {method[8:]} | " + " | ".join(
            f"{r.ess_frac:.2f} / {r.khat:.2f} / {r.p_no_voll:.2f}" for r in d.itertuples()) + " |")
    report("\nk-hat is undefined (nan) below n = 25, where the Pareto tail has fewer than 5 points.")

    report("\n## Normalised error bar sqrt(n)*se: median over replications, and its population value\n")
    report("If se is trustworthy, sqrt(n)*se is already near its population value. While it is still"
           " drifting, the samples have not yet seen the regions that set the variance. w_max = sup p/q bounds"
           " every weight (1 for direct sampling, inf for a lighter proposal).\n")
    report("| case | method | w_max | population | " + " | ".join(f"n={n}" for n in N_TABLE) + " |")
    report("|---|---|---|---|" + "---|" * len(N_TABLE))
    for r in pop.itertuples():
        d = stats_[(stats_.case == r.case) & (stats_.method == r.method)].set_index("n").loc[list(N_TABLE)]
        report(f"| {r.case} | {r.method} | {r.w_max:.2f} | {r.pop_nse:.1f} | "
               + " | ".join(f"{v:.1f}" for v in d["nse"]) + " |")

    report("\n## Smallest n with coverage >= 0.90 at that n and every larger n on the grid\n")
    report("| case | method | n* | expected VOLL samples at n* |")
    report("|---|---|---|---|")
    sampler_of = lambda case, method: (method.split(" from ")[1] if " from " in method
                                       else sens_cases[case][0] if case in sens_cases else case[3:])
    for (case, method), d in stats_.groupby(["case", "method"], observed=True):
        d = d.sort_values("n")
        bad = np.flatnonzero(d["coverage"].to_numpy() < 0.90)
        last_bad = bad[-1] if len(bad) else -1
        n_star = d["n"].iloc[last_bad + 1] if last_bad + 1 < len(d) else None
        p = p_voll[sampler_of(case, method)]
        report(f"| {case} | {method} | {n_star if n_star is not None else f'> {N_MAX}'} | "
               + (f"{n_star * p:.1f} |" if n_star is not None else "- |"))
    report("\nLocal method for reference: with the three breakpoints known, Eq. (1) is exact at any n;"
           " locating them by bisection costs about 30 solves each at 1e-9 MW tolerance.")

    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
