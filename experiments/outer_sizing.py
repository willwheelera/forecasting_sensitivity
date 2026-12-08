"""Offline sizing of a stratified nested run for the NY battery payoff V (bus 1486), no new OPF solves.
Check 1: inner samples per draw R. Disjoint random subsets of R of the 1000 inner samples (lmp0) of each of the 200 draws of
nested_all_T_corr3 and _s2 give V_d(R) = R_d(c0) and its inner bootstrap se (200 multinomial resamples), as in outer_is.run_method.
Compared with the full-R = 1000 values of the same draws: bias of V_d, bias of sigma_dist, and the sd of sigma_dist at the equal
budget 200 draws x 1000 (bootstrap over draws at B = 200, variance scaled by R / 1000 to B = 200000 / R draws).
The plain outer_is run (R = 250) stores only V and V_se, not its inner samples, so it is not used here.
Check 2: K equal-probability strata on s = u_proj (1000 plain draws of outer_is), gain var(plain) / var(design) at n = 200
(Neyman on the pilot sd, at least 2 per stratum), same bootstrap as experiments/outer_strata.py.
    uv run python experiments/outer_sizing.py
Seeds: default_rng([SEED, 30]) subsets and inner bootstrap, [SEED, 31] bootstrap over draws, [SEED, 32] check 2. Writes results/ny_nested/outer_is/sizing.md."""
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

from experiments import battery_threshold as bt
from experiments import outer_direction as od
from experiments import outer_strata as es
from lmpsens import outer_strata as os_

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results/ny_nested/outer_is"
SEED = 20263000
RS = [25, 50, 100, 250, 1000]
TAGS = ("nested_all_T_corr3", "nested_all_T_corr3_s2")
KS = [2, 3, 4, 5, 6, 8, 10]


def load_inner():
    """lmp (200, 1000) of the pooled draws at bus 1486 ($/MWh) and c0."""
    runs = [od.load_run(t) for t in TAGS]
    lmp = []
    for t, (_, c0) in zip(TAGS, runs):
        d = pd.read_parquet(ROOT / "results/ny_nested" / t / "nested_samples.parquet", columns=["draw", "sample", "lmp0"])
        lmp.append(d.sort_values(["draw", "sample"]).lmp0.to_numpy().reshape(-1, 1000))
    return np.concatenate(lmp), float(runs[0][1]), np.concatenate([r[0].V.to_numpy() for r in runs])


def subset_V(lmp, R, c0, rng, nb=200):
    """V (nrep, B), se (nrep, B) for nrep = 1000 // R disjoint random subsets of R samples of each draw (lmp (B, 1000));
    se = sd of nb multinomial resamples (as outer_is.run_method)."""
    B, nrep = len(lmp), 1000 // R
    V, S = np.empty((nrep, B)), np.empty((nrep, B))
    one, c = np.ones(R), np.array([c0])
    for d in range(B):
        sub = lmp[d, rng.permutation(1000)[: nrep * R]].reshape(nrep, R)
        for j in range(nrep):
            cnt = rng.multinomial(R, np.full(R, 1 / R), size=nb).astype(float)
            V[j, d] = bt.revenue_curve(sub[j], one, c)[0]
            S[j, d] = bt.revenue_curve(sub[j], one, c, counts=cnt)[:, 0].std(ddof=1)
    return V, S


def sig(v, se):
    """sigma_dist (..., ) from V, se (..., B): sqrt(max(var V - mean se^2, 0))."""
    return np.sqrt(np.maximum(v.var(-1, ddof=1) - (se**2).mean(-1), 0))


def check1(nboot=1000):
    lmp, c0, Vref = load_inner()
    rng = np.random.default_rng([SEED, 30])
    rb = np.random.default_rng([SEED, 31])
    res = {R: subset_V(lmp, R, c0, rng) for R in RS}
    V1, S1 = res[1000][0][0], res[1000][1][0]
    assert np.abs(V1 - Vref).max() < 1e-6, "V(1000) differs from the stored curves"
    ib = rb.integers(0, len(V1), (nboot, len(V1)))
    s_full = sig(V1, S1)
    rows = []
    for R in RS:
        V, S = res[R]
        dV = (V - V1).mean(0)  # (B,) per draw, mean over subsets
        bias_V = dV.mean()
        bias_V_se = dV.std(ddof=1) / np.sqrt(len(dV))
        s_R = sig(V, S).mean()
        sb = np.array([sig(V[:, i], S[:, i]).mean() - sig(V1[i], S1[i]) for i in ib])
        sd200 = np.mean([np.std([sig(V[j, i], S[j, i]) for i in ib]) for j in range(len(V))])
        rows.append(dict(R=R, nrep=len(V), EV=V.mean(), bias_V=bias_V, bias_V_se=bias_V_se, sigma=s_R, bias_sig=s_R - s_full,
                         bias_sig_se=sb.std(ddof=1), sd200=sd200, sd_eq=sd200 * np.sqrt(R / 1000)))
    return pd.DataFrame(rows), s_full, V1.mean(), c0


def check2(nboot=100):
    d = pd.read_parquet(OUT / "draws.parquet")
    p = d[d.method == "plain"]
    s, v, se = p.u_proj.values, p.V.values, p.V_se.values
    rng = np.random.default_rng([SEED, 32])
    designs = {f"K = {K}": [k / K for k in range(1, K)] for K in KS}
    designs["3 strata @0.3,0.6 (reference)"] = [0.3, 0.6]
    gain = lambda s_, v_, se_, nres: {n: es_gain(s_, v_, se_, c, rng, nres) for n, c in designs.items()}  # noqa: E731
    pt = gain(s, v, se, 3000)
    bs = [gain(s[i], v[i], se[i], 500) for i in (rng.integers(0, len(s), len(s)) for _ in range(nboot))]
    return {n: (pt[n], np.array([b[n] for b in bs]).std(0)) for n in designs}, np.array([np.array([b[n] for b in bs]).mean(0) for n in designs])


def es_gain(s, v, se, cuts, rng, nres):
    """(3,) variance ratios (E[V], sigma_dist, P(V>60)) of a Neyman-allocated stratified design at n = 200 (es.N)."""
    (dV, dI), _ = es.make_designs(s, v, cuts)
    a = os_.var_ratio(v, se, dV, es.N, nres, rng)
    b = os_.var_ratio(v, se, dI, es.N, nres, rng)
    return np.array([a[0], a[1], b[2]])


def main():
    t1, s_full, EV, c0 = check1()
    g, gmean = check2()
    best = max(g, key=lambda n: g[n][0][1])
    gs = g["3 strata @0.3,0.6 (reference)"][0][1] if False else g[best][0][1]
    L = ["# Sizing of a stratified nested run for V at bus 1486 (offline, no new OPF solves)", "",
         "## Check 1: inner samples per draw R", "",
         f"200 draws (nested_all_T_corr3 and _s2), 1000 inner samples each (lmp0 at bus 1486, $/MWh), c0 = {c0:.2f} $/MWh, V in $/day per MWh. "
         f"For each R, 1000 // R disjoint random subsets of each draw (seed [{SEED}, 30]); V_d(R) and se_d by 200 multinomial resamples as in outer_is. "
         f"Full R = 1000: E[V] = {EV:.2f}, sigma_dist = {s_full:.2f}. The plain outer_is run (R = 250) saves only V and V_se, not its inner samples, so it is not used. "
         f"Biases are relative to R = 1000 (which carries its own O(1/R) bias, so they are lower bounds), mean over draws and subsets; se by bootstrap over draws (1000, seed [{SEED}, 31]). "
         f"sd(sigma_dist) at equal budget: bootstrap sd over draws at B = 200, averaged over subsets, times sqrt(R / 1000) (B = 200000 / R draws, 1/B scaling).", "",
         "| R | subsets | E[V] | bias V_d | sigma_dist | bias sigma_dist | sd sigma_dist at B = 200 | sd sigma_dist at 200000 solves | relative |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in t1.itertuples():
        L.append(f"| {r.R} | {r.nrep} | {r.EV:.2f} | {r.bias_V:+.3f} +- {r.bias_V_se:.3f} | {r.sigma:.2f} | {r.bias_sig:+.2f} +- {r.bias_sig_se:.2f} | "
                 f"{r.sd200:.2f} | {r.sd_eq:.2f} | {r.sd_eq / s_full:.3f} |")
    L += ["", "## Check 2: number of equal-probability strata", "",
          "1000 plain draws of outer_is, s = u_proj; K strata with cuts at k/K of N(0,1); Neyman allocation at n = 200 on the pilot sd (sd(V) for E[V] and sigma_dist, sd(1(V>60)) for P), "
          "at least 2 per stratum; the pilot sd and the plain/stratified resampling (3000 resamples) use the same 1000 draws (in sample). +- is the sd over 100 bootstrap datasets of the plain draws "
          "(500 resamples each, pilot re-estimated in each), as in strata.md. As on the toy there, the resampling gain overstates the direct-simulation gain by about 10 to 15%.", "",
          "| design | E[V] | sigma_dist | P(V>60) |", "|---|---|---|---|"]
    for n, (pt, sd) in g.items():
        L.append(f"| {n} | " + " | ".join(f"{pt[k]:.2f} +- {sd[k]:.2f}" for k in range(3)) + " |")
    # recommendation: plain relative se of sigma_dist = sd_eq / sigma at 200000 solves scales as sqrt(200000 / solves) / gain
    L += ["", "## Draws needed for a 5% relative se of sigma_dist", "",
          f"Plain: B = 200 (sd at B = 200 from Check 1) scaled by 1/B. Stratified: divide the draws by the sigma_dist gain of the best K ({best}: {g[best][0][1]:.2f}, "
          f"taken at 0.87 of its value for the 10 to 15% overstatement: {0.87 * g[best][0][1]:.2f}). Gain measured at R = 250, assumed independent of R.", "",
          "| R | plain B | stratified B | OPF solves (stratified) | plain solves |", "|---|---|---|---|---|"]
    gg = 0.87 * g[best][0][1]
    for r in t1.itertuples():
        Bp = 200 * (r.sd200 / (0.05 * s_full)) ** 2
        L.append(f"| {r.R} | {Bp:.0f} | {Bp / gg:.0f} | {Bp / gg * r.R:.3g} | {Bp * r.R:.3g} |")
    (OUT / "sizing.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
