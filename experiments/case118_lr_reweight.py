"""Likelihood-ratio reweighting from one proposal sample set to many theta draws, 118-bus Gaussian model.

Checks the scaling argument: a proposal N(0, s^2 C0) heavy enough to keep the weights p_theta / q bounded loses
effective sample size roughly like (s^2 / sqrt(2 s^2 - 1))^d, d = 99 loaded buses (the brief's 118 counts all buses; the
error vector has 99 entries, so the prediction is evaluated at d = 99 and also at d = 118). Not a production method.

1. For s in S_GRID draw N errors x ~ N(0, s^2 C0) (C0 base covariance, MW^2), look up prices (case118_nested region walk;
   OPF solves counted).
2. For each of the 1000 theta draws of results/case118_nested/allbus_gauss_B1000 (regenerated from its seed) weights
   w = N(x; b sd, diag(s sd) R diag(s sd)) / N(x; 0, s_p^2 C0) in log space, self-normalised; ESS = (sum w)^2 / sum w^2.
3. Weight-only check, no OPF: E_q[w^2] for target = base against the formula.
4. Reweighted E[lambda_49] ($/MWh) and P(lambda_49 > 35) at every theta_k; interval = sd over k, raw and with the
   within-draw noise sum_i wn_i^2 (f_i - Qhat)^2 (delta method for a self-normalised mean) subtracted.

Run:  uv run python experiments/case118_lr_reweight.py [--n 10000]
"""
import argparse
import time

import numpy as np
import pandas as pd
import scipy.linalg

from experiments import case118_nested as cn

OUT = cn.ROOT / "results" / "case118_lr_reweight"
SRC = cn.ROOT / "results" / "case118_nested" / "allbus_gauss_B1000"
THETA_SEED = 20268000 + 100  # allbus_gauss_B1000: base 20268000, variant 'all' theta seed = base + 100
X_SEED = 20272000  # proposal samples for s index i: X_SEED + i; weight-only check: X_SEED + 100 + i
S_GRID = (1.0, 1.1, 1.2, 1.3)
S_CHECK = (1.0, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3)
THRESH = 35.0  # $/MWh


def logpdf_rows(x, mu, L):
    """(n,) log N(x; mu, L L^T) for rows of x (n, k); L (k, k) lower Cholesky factor."""
    z = scipy.linalg.solve_triangular(L, (x - mu).T, lower=True)
    return -0.5 * (z**2).sum(0) - np.log(np.diag(L)).sum() - 0.5 * x.shape[1] * np.log(2 * np.pi)


def normalised_weights(logw):
    """(n,) self-normalised weights from log weights (n,)."""
    w = np.exp(logw - logw.max())
    return w / w.sum()


def theta_draws(m, rc, n_draw):
    """Same 1000 theta draws as allbus_gauss_B1000 (the grid tracking model of cn.grid_reference_changes(), recorded in its rc.parquet), list of (b, s, R, ...)."""
    draws, _ = cn.draw_theta(np.random.default_rng(THETA_SEED), m, rc, cn.GROUPS, n_draw)
    return draws


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=10_000)
    ap.add_argument("--n-check", type=int, default=200_000)
    args = ap.parse_args()
    n = args.n
    OUT.mkdir(parents=True, exist_ok=True)

    inp = cn.nyiso_inputs()
    m = cn.base_model(inp)
    cn.load_run_rc(SRC, "gauss")
    rc = cn.grid_reference_changes()
    sd, R0 = m["sd"], m["R"]
    k = len(sd)
    C0 = np.outer(sd, sd) * R0
    L0 = np.linalg.cholesky(C0)
    draws = theta_draws(m, rc, 1000)
    dd = pd.read_parquet(SRC / "draws.parquet")
    dd = dd[dd.variant == "all"].sort_values("draw")
    b_all = np.array([d[0] for d in draws])
    assert np.allclose(b_all, dd[[f"b_{int(b)}" for b in inp["bus_ids"]]].to_numpy()), "theta draws do not match saved run"
    Ls = [np.linalg.cholesky(np.outer(d[1] * sd, d[1] * sd) * d[2]) for d in draws]
    mus = b_all * sd
    print(f"theta draws match {SRC.name}/draws.parquet", flush=True)

    # ---- (3) weight-only check, target = base
    rows3 = []
    for i, s in enumerate(S_CHECK):
        x = np.random.default_rng(X_SEED + 100 + i).standard_normal((args.n_check, k)) @ (s * L0).T
        lw = logpdf_rows(x, 0 * sd, L0) - logpdf_rows(x, 0 * sd, s * L0)
        w2 = np.exp(2 * lw)
        pred = lambda d_: (s**2 / np.sqrt(2 * s**2 - 1)) ** d_
        rows3.append(dict(s=s, N=args.n_check, obs=w2.mean(), se=w2.std(ddof=1) / np.sqrt(len(w2)),
                          pred_d99=pred(k), pred_d118=pred(118), ess_frac_obs=1 / w2.mean() if s > 1 else 1.0))
    t3 = pd.DataFrame(rows3)

    # ---- (1, 2, 4) reweighting
    case, table, bidx, loaded = cn.setup()
    rows, draw_rows, info = [], [], []
    for i, s in enumerate(S_GRID):
        t0 = time.perf_counter()
        x = np.random.default_rng(X_SEED + i).standard_normal((n, k)) @ (s * L0).T
        cache = cn.make_cache(table, "walk")
        reg, lmp = cn.lookup(cache, table, x, bidx, 0)
        lam = lmp[:, 0]  # bus 49, $/MWh
        f = np.column_stack([lam, (lam > THRESH).astype(float)])
        solves = len(cache.t_solve)
        lq = logpdf_rows(x, 0 * sd, s * L0)
        for j in range(1000):
            wn = normalised_weights(logpdf_rows(x, mus[j], Ls[j]) - lq)
            Qh = wn @ f
            noise = (wn**2) @ (f - Qh) ** 2
            draw_rows.append(dict(s=s, draw=j, ess=1 / (wn**2).sum(), ess_frac=1 / (wn**2).sum() / n, max_w=wn.max(),
                                  E_hat=Qh[0], P_hat=Qh[1], E_noise=noise[0], P_noise=noise[1]))
        info.append(dict(s=s, solves=solves, regions=len(set(reg.tolist())), seed=X_SEED + i, t=time.perf_counter() - t0))
        print(f"s={s}: {solves} solves, {info[-1]['t']:.1f} s", flush=True)
    D = pd.DataFrame(draw_rows)
    D.to_parquet(OUT / "draws.parquet", index=False)
    t3.to_parquet(OUT / "weight_check.parquet", index=False)

    # ---- tables
    nest = pd.read_parquet(SRC / "compare.parquet")
    nest = nest[nest.variant == "all"].set_index("q")
    dl = pd.read_parquet(SRC / "delta.parquet")
    dl = dl[dl.group == "all"].set_index("q")
    L = ["# Likelihood-ratio reweighting from one proposal, 118-bus Gaussian model\n",
         f"Proposal N(0, s^2 C0), C0 the base covariance (MW^2), N = {n} load samples per s, errors in MW, prices $/MWh. "
         f"Targets: the 1000 theta draws of {SRC.relative_to(cn.ROOT)} (variant 'all'; regenerated from theta seed {THETA_SEED}, "
         "checked equal to its draws.parquet in the bias columns). Error dimension d = 99 (loaded buses). "
         f"Seeds: proposal samples {X_SEED} + index of s in {S_GRID}; weight-only check {X_SEED + 100} + index.\n",
         "## ESS of the reweighting, over the 1000 theta draws (ESS = (sum w)^2 / sum w^2, of N)\n",
         "| s | ESS median | ESS p5 | ESS min | max normalised weight (max over draws) | median max weight | OPF solves |",
         "|---|---|---|---|---|---|---|"]
    for s, g in D.groupby("s"):
        i_ = next(r for r in info if r["s"] == s)
        L.append(f"| {s} | {g.ess.median():.1f} | {g.ess.quantile(.05):.1f} | {g.ess.min():.2f} | {g.max_w.max():.3f} | "
                 f"{g.max_w.median():.3f} | {i_['solves']} |")
    L += ["", "OPF solves: Walk solves for this s on a region table shared across s (regions found at smaller s are "
          "reused; count includes the forecast solve).\n",
          "## Weight-only check: E_q[w^2], target = base, proposal N(0, s^2 C0)\n",
          f"N = {args.n_check} samples; se is the sample se of w^2 (heavy right tail, so the observed value runs low "
          "once E[w^4] is large). Prediction (s^2 / sqrt(2 s^2 - 1))^d.\n",
          "| s | observed E[w^2] | se | predicted d = 99 | predicted d = 118 | N / E[w^2] observed |", "|---|---|---|---|---|---|"]
    for r in t3.itertuples():
        L.append(f"| {r.s} | {r.obs:.4g} | {r.se:.2g} | {r.pred_d99:.4g} | {r.pred_d118:.4g} | {args.n_check / r.obs:.0f} |")
    L += ["", "## Interval over theta draws: sd of the reweighted estimate over k\n",
          "raw = sd_k(Qhat_k); corrected = sqrt(var_k(Qhat_k) - mean_k(noise_k)) with noise_k = sum_i wn_i^2 (f_i - Qhat_k)^2 "
          "(delta-method variance of the self-normalised mean, ignores the weight-estimation bias). "
          "se of raw by sqrt(1/(2(K-1))) approximation, K = 1000. Nested and delta: results/case118_nested/allbus_gauss_B1000 "
          "(nested sigma_I, N = 1000 x 1000 = 1e6 samples; delta B, 1e5 samples), same seeds as that run.\n",
          "| quantity | s | raw sd | corrected sd | mean noise var | median ESS |", "|---|---|---|---|---|---|"]
    for q, col, nm in (("E[λ49]", "E_hat", "E[lambda_49] ($/MWh)"), ("P(λ49>35)", "P_hat", "P(lambda_49 > 35)")):
        nc = col[0] + "_noise"
        for s, g in D.groupby("s"):
            v, nz = g[col].var(ddof=1), g[nc].mean()
            raw = np.sqrt(v)
            cor = np.sqrt(v - nz) if v > nz else np.nan
            L.append(f"| {nm} | {s} | {raw:.4g} +- {raw / np.sqrt(2 * 999):.2g} | {cor:.4g} | {nz:.3g} | {g.ess.median():.1f} |")
        L.append(f"| {nm} | nested sigma_I | {nest.loc[q, 'sigI']:.4g} +- {nest.loc[q, 'se_sigI']:.2g} | | | |")
        L.append(f"| {nm} | delta B | {dl.loc[q, 'B']:.4g} +- {dl.loc[q, 'se_B']:.2g} | | | |")
    L += ["", "## Run", "", "| s | seed | OPF solves | regions visited | time (s) |", "|---|---|---|---|---|"]
    L += [f"| {r['s']} | {r['seed']} | {r['solves']} | {r['regions']} | {r['t']:.0f} |" for r in info]
    L += ["", "Files: draws.parquet (s, draw, ess, ess_frac, max_w, E_hat, P_hat, E_noise, P_noise), weight_check.parquet."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
