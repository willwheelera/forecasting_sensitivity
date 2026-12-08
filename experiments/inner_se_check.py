"""Check of the inner bootstrap se of V_d against the empirical spread of V_d at size R (no new OPF solves).
The 200 draws of nested_all_T_corr3 and _s2 keep 1000 inner samples each (lmp0 at bus 1486, $/MWh). For R = 100 and 250, each draw's
samples are split into 1000 // R disjoint random subsets (outer_sizing.subset_V): V on each subset and its bootstrap se (200
multinomial resamples, as in outer_is.run_method). The sample variance of V over a draw's disjoint subsets is unbiased for the variance
of V from R iid draws from that draw's 1000 samples (the negative covariance of a partition cancels the finite-population factor;
equal in expectation to mean (V_a - V_b)^2 / 2 over disjoint pairs). Ratio = sum_d empirical var / sum_d mean se^2, per quartile of
the direction score; se by bootstrap over draws within the quartile.
The direction score stands in for u_proj = u.z (the latent z of these draws is not stored): X @ beta of the fit of log(V - 31.9) on the
standardized PARAMS without the floor draws, the fit whose latent image is the production u (outer_is.direction_fits, fits[2]), so
u_proj = score / |A^T g| up to the clipping nonlinearity. Quartiles are the empirical quartiles of the score over the 200 draws, the
counterpart of the production strata (N(0,1) quartiles of s, s ~ N(0, 1) under the parameter distribution).
Implied production sigma_dist: sigma^2 = wvar(V) - sum_h W_h ratio_h mean_h(V_se^2) on results/ny_nested/outer_is/strata_K4_R100.parquet,
se from a joint bootstrap (production draws within strata, sizing draws within quartiles).
    uv run python experiments/inner_se_check.py
Seeds: default_rng([SEED, 50]) subsets and inner bootstrap, [SEED, 51] bootstrap. Writes results/ny_nested/outer_is/inner_se_check.md."""
import pathlib

import numpy as np
import pandas as pd

from experiments import outer_direction as od
from experiments import outer_is as eo
from experiments import outer_sizing as osz
from lmpsens import outer_is as oi

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results/ny_nested/outer_is"
SEED = 20263000
RS = [100, 250]
W = np.full(4, 0.25)


def direction_score(runs):
    """(B,) score X @ beta of the log(V - 31.9) fit without floor draws (standardized PARAMS, pooled runs) and the pooled V (B,)."""
    allx = pd.concat(runs, ignore_index=True)
    P = allx[od.PARAMS].to_numpy()
    X = (P - P.mean(0)) / P.std(0, ddof=1)
    k = allx.V.to_numpy() >= eo.FLOOR
    b, _ = od.fit(X[k], allx.V.to_numpy()[k])
    return X @ b[1:], allx.V.to_numpy()


def quartile_ratios(emp, boot, q, rng, nboot=1000):
    """emp, boot (B,) per-draw empirical var and mean bootstrap se^2, q (B,) quartile labels. Returns ratio (5,) per quartile and all,
    se (5,), and the bootstrap ratios (nboot, 5) (draws resampled within quartiles)."""
    pools = [np.flatnonzero(q == j) for j in range(4)]
    rat = lambda i: np.array([emp[i[j]].sum() / boot[i[j]].sum() for j in range(4)] + [emp[np.concatenate(i)].sum() / boot[np.concatenate(i)].sum()])  # noqa: E731
    pt = rat(pools)
    bb = np.array([rat([p[rng.integers(0, len(p), len(p))] for p in pools]) for _ in range(nboot)])
    return pt, bb.std(0, ddof=1), bb


def implied_sigma(v, se, h, ratio):
    """sigma_dist (scalar) of a stratified table (v, se, h with equal W) with the inner noise term of stratum j scaled by ratio[j]."""
    nh = np.bincount(h, minlength=4)
    w = (W / nh)[h]
    s2 = oi.wvar(v, w) - float(w @ (se**2 * ratio[h]))
    return np.sqrt(max(s2, 0.0))


def main():
    lmp, c0, Vref = osz.load_inner()
    runs = [od.load_run(t)[0].sort_values("draw") for t in osz.TAGS]
    score, Vrun = direction_score(runs)
    assert np.abs(Vrun - Vref).max() < 1e-9, "draw order of the runs differs from load_inner"
    q = np.searchsorted(np.quantile(score, [0.25, 0.5, 0.75]), score, side="right")
    rng, rb = np.random.default_rng([SEED, 50]), np.random.default_rng([SEED, 51])
    t = pd.read_parquet(OUT / "strata_K4_R100.parquet", columns=["stratum", "V", "V_se"])
    v, se, h = t.V.to_numpy(), t.V_se.to_numpy(), t.stratum.to_numpy()
    pools = [np.flatnonzero(h == j) for j in range(4)]
    sig0 = implied_sigma(v, se, h, np.ones(4))
    res = {}
    for R in RS:
        V, S = osz.subset_V(lmp, R, c0, rng)
        emp, bse2 = V.var(0, ddof=1), (S**2).mean(0)
        pt, sd, bb = quartile_ratios(emp, bse2, q, rb)
        sig = implied_sigma(v, se, h, pt[:4])
        sb = np.array([implied_sigma(v[i], se[i], h[i], r[:4]) for i, r in
                       ((np.concatenate([p[rb.integers(0, len(p), len(p))] for p in pools]), r) for r in bb)])
        res[R] = dict(pt=pt, sd=sd, sig=sig, sig_se=sb.std(ddof=1), floor=[np.mean(Vref[q == j] < eo.FLOOR) for j in range(4)],
                      emp=[emp[q == j].mean() for j in range(4)], bse2=[bse2[q == j].mean() for j in range(4)], nrep=len(V))
        print(f"R {R}: ratio " + ", ".join(f"{a:.3f}+-{b:.3f}" for a, b in zip(pt, sd)) + f"; implied sigma_dist {sig:.2f} +- {sb.std(ddof=1):.2f} (unscaled {sig0:.2f})")
    L = ["# Inner bootstrap se of V_d against the empirical spread at size R (offline, no new OPF solves)", "",
         f"200 draws of nested_all_T_corr3 and _s2, 1000 inner samples each (lmp0 at bus 1486, $/MWh), c0 = {c0:.2f} $/MWh; V in $/day per MWh. "
         f"For each R, 1000 // R disjoint random subsets per draw; empirical var = sample variance of V over a draw's subsets (unbiased for the variance at R iid samples "
         f"from the draw's 1000; same expectation as (V_a - V_b)^2 / 2 over disjoint pairs); bootstrap se^2 = mean over subsets of the squared se from 200 multinomial resamples "
         f"(as outer_is.run_method). Ratio = sum over draws of empirical var / sum of mean se^2. Quartiles: empirical quartiles over the 200 draws of the direction score "
         f"(X @ beta of the log(V - 31.9) fit without floor draws, the parameter-space form of the production u; stand-in for u_proj, whose z is not stored), "
         f"Q4 = highest. se: bootstrap over draws within quartiles (1000). Seeds [{SEED}, 50] subsets and inner bootstrap, [{SEED}, 51] bootstrap.", "",
         "| R | subsets | quartile | floor share | mean empirical var | mean bootstrap se^2 | ratio |", "|---|---|---|---|---|---|---|"]
    for R, r in res.items():
        for j in range(4):
            L.append(f"| {R} | {r['nrep']} | Q{j + 1} | {r['floor'][j]:.2f} | {r['emp'][j]:.2f} | {r['bse2'][j]:.2f} | {r['pt'][j]:.3f} +- {r['sd'][j]:.3f} |")
        L.append(f"| {R} | {r['nrep']} | all | {np.mean(Vref < eo.FLOOR):.2f} | {np.mean(r['emp']):.2f} | {np.mean(r['bse2']):.2f} | {r['pt'][4]:.3f} +- {r['sd'][4]:.3f} |")
    L += ["", "## Implied sigma_dist of the production run (strata_K4_R100, R = 100)", "",
          f"sigma_dist^2 = wvar(V) - sum_h W_h ratio_h mean_h(V_se^2), with the production strata matched to the quartiles above. Unscaled (ratio 1): {sig0:.2f}. "
          "se: joint bootstrap (production draws within strata, sizing draws within quartiles, 1000).", "",
          "| ratios from R | implied sigma_dist |", "|---|---|"]
    L += [f"| {R} | {r['sig']:.2f} +- {r['sig_se']:.2f} |" for R, r in res.items()]
    (OUT / "inner_se_check.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
