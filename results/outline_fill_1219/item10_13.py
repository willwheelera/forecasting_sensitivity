"""Items 10 and 13 (no OPF solves).
13: between-draw share Var_theta(E)/(E_theta[Var]+Var_theta(E)) with bootstrap-within-strata se (NB=1000), NY 1486 and TX 7049.
10: bootstrap se (300 resamples of whole outer draws within strata) of the equal-solves gain
    G = [sum_h W_h/n_h v_j/n_inner_j] / [sum W s2_j/R_j], v = plain per-sample variance (nested.plain_variance_table, P: Qbar(1-Qbar)),
    s2/R = IS variance of Qbar (saved); numerator and denominator resampled together. Plus IS weight diagnostics for TX 7293 from inner.parquet.
Run: uv run python -m results.outline_fill_1219.item10_13"""
import numpy as np, pandas as pd
from results.outline_fill_1219 import common as C
from experiments import nested as nst
from lmpsens import outer_is as oi

# ---- item 13
print("## item 13")
for case, bus in [("ny", "1486"), ("texas2k", "7049")]:
    g = C.nested_rows(case, f"E[λ{bus}]"); h = g.stratum.to_numpy(); K = 4
    v, se2, m2 = g.Qbar.to_numpy(), (g.s2 / g.R).to_numpy(), g.m2.to_numpy()
    pools = [np.flatnonzero(h == j) for j in range(K)]
    def est(i):
        w = C.strat_weights(h[i], K); vt = oi.sigma_dist2(v[i], np.sqrt(se2[i]), w); wi = float(w @ (m2[i] - v[i] ** 2 + se2[i]))
        return vt, wi, vt / (vt + wi)
    rng = np.random.default_rng([C.RUNS[case][4], 1219, 13])
    e0 = est(np.concatenate(pools)); B = np.array([est(np.concatenate([p[rng.integers(0, len(p), len(p))] for p in pools])) for _ in range(1000)])
    sd = B.std(0, ddof=1)
    print(f"{case} {bus}: Var_theta(E)={e0[0]:.1f}+-{sd[0]:.1f}  E[Var]={e0[1]:.1f}+-{sd[1]:.1f}  share={e0[2]:.4f}+-{sd[2]:.4f}")

# ---- item 10 bootstrap
print("## item 10 gains")
rows = []
for case in C.RUNS:
    per = pd.read_parquet(C.ROOT / "results" / C.RUNS[case][0] / "nested.parquet"); per = per[per.variant == "all"]
    V = nst.plain_variance_table(per)
    V["P(shed)"] = per[per.q == "P(shed)"].sort_values("draw").Qbar.pipe(lambda x: x * (1 - x)).to_numpy()
    d1 = per[per.q == per.q.iloc[0]].sort_values("draw"); h = d1.stratum.to_numpy(); n = d1.n_inner.to_numpy(); K = 4
    pools = [np.flatnonzero(h == j) for j in range(K)]
    rng = np.random.default_rng([C.RUNS[case][4], 1219, 10])
    idx = [np.concatenate([p[rng.integers(0, len(p), len(p))] for p in pools]) for _ in range(300)]
    for q in V.columns:
        if q.startswith("T(") or q.startswith("E[λ_"): continue
        s2 = per[per.q == q].sort_values("draw"); b = (s2.s2 / s2.R).to_numpy(); a = (V[q].to_numpy() / n)
        ok = np.isfinite(a) & np.isfinite(b)
        def G(i):
            i = i[ok[i]]; w = C.strat_weights(h[i], K); return (w @ a[i]) / (w @ b[i])
        g0 = G(np.concatenate(pools)); gb = np.array([G(i) for i in idx])
        rows.append((case, q, g0, gb.std(ddof=1), int(n.sum())))
df = pd.DataFrame(rows, columns=["case", "q", "G", "se", "solves"]); pd.set_option("display.width", 200); print(df.round(3).to_string()); df.to_parquet(C.OUT / "item10.parquet")

# ---- weight diagnostics TX 7293
print("## TX 7293 IS weights")
case = "texas2k"; c = 231.18; cap = 5000.0
inn = pd.read_parquet(C.ROOT / "results" / C.RUNS[case][0] / "inner.parquet")
s = C.samples(case)
th = inn[inn.variant == "theta0"].lmp.to_numpy()
for b in ["7293", "7049"]:
    print("inner lmp vs samples lmp_" + b, "match first 5:", np.allclose(np.minimum(th[:5], cap), s[f"lmp_{b}"].to_numpy()[:5]))
a = inn[inn.variant == "all"].copy(); a["lmp"] = np.minimum(a.lmp, cap); a["w"] = np.exp(a.logw)
print("theta0 frac > c:", (np.minimum(th, cap) > c).mean(), " mean min(lam,c):", np.minimum(th, c).mean(), " var min(lam,c):", np.minimum(th, c).var())
a["ind"] = a.lmp > c; a["mn"] = np.minimum(a.lmp, c); a["ex"] = np.maximum(a.lmp - c, 0)
g = a.groupby("draw")
def per_draw(d):
    w = d.w.to_numpy(); n = len(w); sw = w.sum()
    r = {"n": n, "ess_frac": sw ** 2 / (w ** 2).sum() / n, "frac_prop_above": d.ind.mean(), "w_mean_above": w[d.ind].mean() if d.ind.any() else np.nan,
         "w_mean_below": w[~d.ind].mean()}
    for nm, f in [("ind", d.ind.astype(float)), ("mn", d.mn), ("ex", d.ex), ("lam", d.lmp)]:
        f = f.to_numpy(); mu = (w * f).sum() / sw
        r["Qbar_" + nm] = mu; r["isvar_" + nm] = (w ** 2 * (f - mu) ** 2).sum() / sw ** 2 * n / (n)  # self-normalised var of the mean (x n gives per-sample var scale)
        r["plainvar_" + nm] = f.var()
        r["isvarps_" + nm] = ((w * (f - mu)) ** 2).mean() / w.mean() ** 2  # per-sample IS variance
    return pd.Series(r)
sel = np.random.default_rng(1).choice(a.draw.unique(), 150, replace=False)
pdw = a[a.draw.isin(sel)].groupby("draw").apply(per_draw, include_groups=False)
print(pdw.mean().round(4).to_string())
for nm in ["ind", "mn", "ex", "lam"]:
    print(nm, "per-sample variance ratio plain/IS (mean over draws):", round(pdw["plainvar_" + nm].mean() / pdw["isvarps_" + nm].mean(), 3))
print("prop cond: mean w above c", pdw.w_mean_above.mean(), "below", pdw.w_mean_below.mean())
