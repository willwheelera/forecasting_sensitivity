"""Per-draw statistics at the first test bus under a moderate price cap and under the VOLL cap, and exceedance curves P(min(lambda, VOLL) > x),
recomputed from the saved inner samples (inner.parquet of a stratified inner-IS run) with no OPF solves.
    uv run python -m experiments.moderate_cap_stats --case ny|texas2k [--tag ...] [--cap 1000]
Writes results/cap_sweep/<case>_<tag>/{moderate_cap_draws.parquet, exceed_draws.parquet}. Units: $/MWh and probability.
Statistics per cap c0: E = E[min(lam, c0)], P = P(min(lam, c0) > c), E+ = E[(min(lam, c0) - c)+], T = E+[min(lam, c0) | min(lam, c0) > c] as the ratio
of the IS means, Ps = P(shed_mw > 0); c is the run's threshold at the first bus (theta0 0.9 quantile of the reserve-curve run)."""
import argparse

import numpy as np
import pandas as pd

from experiments import cap_sweep as cs
from experiments import grid_cases as gc
from experiments import nested as nst
from lmpsens import nested as lnest

TAGS = {"ny": "strata_A_ml_inner_tracker_scarcity_iso", "texas2k": "strata_A_ml_inner_tracker_scarcity_iso_fs6000"}
FIRST_BUS = {"ny": 1486, "texas2k": 7293}  # price bus of the cap_sweep folder without a _bus suffix
MODERATE = {"ny": 1000.0, "texas2k": 1000.0}
JK = 10  # inner-sample groups of the jackknife of T (as nested --jk-groups)
NAMES = ["E", "P", "E+", "T*", "Ps", "Tl"]  # T* = E[lam 1{lam > c}] (numerator of T; T = T* / P); Tl = (x - T0) 1{x > c} / P0, whose IS mean has the linearised inner variance of T (centred at 0)


def threshold(case, tag, bus=None):
    """Threshold c of the run at bus (default the first price bus): the 0.9 sample quantile of min(lambda, VOLL) at theta0 (displayed rounded in the statistic names)."""
    return float(np.quantile(np.minimum(cs.load_run(case, tag, bus)["th0"], cs.VOLL[case]), 0.9))


def stats(lmp, shed, cap, c):
    """(..., 5) statistics of min(lmp, cap): E, 1{>c}, (.-c)+, . 1{>c}, 1{shed>0}; lmp, shed (..., N)."""
    x = np.minimum(lmp, cap)
    return np.stack([x, x > c, np.maximum(x - c, 0), x * (x > c), shed > 0], -1).astype(float)


def per_draw(case, tag, caps, xs, bus=None):
    """Dict: draws DataFrame (cap, stat, draw, stratum, Qbar, s2, Q0), exceed DataFrame (x, draw, stratum, Qbar, s2, Q0)."""
    d = gc.ROOT / "results" / f"{case}_nested" / tag
    inner = pd.read_parquet(d / "inner.parquet", columns=["variant", "draw", "sample", "shed_mw", "logw"])
    th0 = inner[inner.variant == "theta0"].sort_values("sample")
    inner = inner[inner.variant == "all"].sort_values(["draw", "sample"])
    run = cs.load_run(case, tag, bus)
    shed_all = inner.shed_mw.to_numpy(float)
    N = np.bincount(inner.draw.to_numpy())
    off = np.concatenate([[0], np.cumsum(N)])
    c = threshold(case, tag, bus)
    th_l, th_s = run["th0"], th0.shed_mw.to_numpy(float)
    rows, ex = [], []
    for cap in caps:
        Q0 = np.append(stats(th_l, th_s, cap, c).mean(0), 0.0)
        for draws, lmp, W, strat in run["groups"]:
            sel = off[draws][:, None] + np.arange(lmp.shape[1])
            R = run["meta"].set_index("draw").R.loc[draws].to_numpy()
            F = stats(lmp, shed_all[sel], cap, c)
            F = np.concatenate([F, ((F[..., 0] - Q0[3] / Q0[1]) * F[..., 1] / Q0[1])[..., None]], -1)
            qb, s2 = nst.is_mean_var(F, W, Q0, R[:, None], strat)
            for k, n in enumerate(NAMES):
                rows.append(pd.DataFrame(dict(cap=cap, stat=n, draw=draws, Qbar=qb[:, k], s2=s2[:, k], R=R, Q0=Q0[k])))
            # k-group jackknife of T = sum w lam 1 / sum w 1 (lmpsens.nested.jackknife_tail, as the tables); NaN draws (no exceeder in some leave-one-out set) dropped
            gS = lnest.group_tail_sums(W, np.minimum(lmp, cap)[..., None], c, strat, JK)
            _, tjk, vjk = lnest.jackknife_tail(*gS)
            rows.append(pd.DataFrame(dict(cap=cap, stat="Tjk", draw=draws, Qbar=tjk[:, 0], s2=vjk[:, 0] * R, R=R, Q0=Q0[3] / Q0[1])))
    voll = max(caps)
    Q0x = np.array([(np.minimum(th_l, voll) > x).mean() for x in xs])
    for draws, lmp, W, strat in run["groups"]:
        R = run["meta"].set_index("draw").R.loc[draws].to_numpy()
        F = (np.minimum(lmp, voll)[..., None] > np.asarray(xs)).astype(float)
        qb, s2 = nst.is_mean_var(F, W, Q0x, R[:, None], strat)
        for k, x in enumerate(xs):
            ex.append(pd.DataFrame(dict(x=x, draw=draws, Qbar=qb[:, k], s2=s2[:, k], R=R, Q0=Q0x[k])))
    meta = run["meta"][["draw", "stratum"]]
    return (pd.concat(rows).merge(meta, on="draw"), pd.concat(ex).merge(meta, on="draw"), c)


def wquantile(v, w, qs):
    """Weighted quantiles of v (n,) with weights w (n,): inverse of the weighted empirical CDF."""
    i = np.argsort(v)
    c = np.cumsum(w[i]) / w.sum()
    return np.interp(qs, c - w[i] / (2 * w.sum()), v[i])


def summarize(g):
    """Q0, weighted nested mean and nested 5% and 95% quantiles of the per-draw means Qbar of g (columns Qbar, stratum, Q0), weights 1/(K n_h) for
    K equal-probability strata with n_h draws each. The quantiles are of the draws shrunk toward the mean so that their sd is the nested sd net of inner noise (column sd)."""
    w = 1.0 / (4 * g.stratum.map(g.groupby("stratum").size()).to_numpy())
    v = g.Qbar.to_numpy()
    m = (v * w).sum() / w.sum()
    var = (w * (v - m) ** 2).sum() / w.sum()
    net = var - (w * (g.s2 / g.R).to_numpy()).sum() / w.sum()  # outer variance net of inner noise, as outer_is.sigma_dist2
    f = np.sqrt(max(net, 0.0) / var)  # shrink the draws toward the mean so their sd is the nested sd of the tables
    lo, hi = wquantile(m + (v - m) * f, w, [0.05, 0.95])
    return pd.Series(dict(Q0=g.Q0.iloc[0], mean=m, q05=lo, q95=hi, sd=np.sqrt(max(net, 0.0))))


def interval_table(draws):
    """Rows (cap, stat) in E, P, E+, T, Ps of summarize; T = the k-group jackknife T_jk of the ratio T* / P per draw (rows Tjk, variance v_jk; draws with
    NaN T_jk dropped), Q0 of T the ratio of the Q0 of T* and P. Same estimator as the T tables. Input: moderate_cap_draws.parquet frame."""
    out = {}
    for cap, d in draws.groupby("cap"):
        for k in ["E", "P", "E+", "Ps"]:
            out[(cap, k)] = summarize(d[d.stat == k])
        out[(cap, "T")] = summarize(d[d.stat == "Tjk"].dropna(subset=["Qbar"]))
    return pd.DataFrame(out).T.rename_axis(["cap", "stat"]).reset_index()


def interval_boot(draws, cap, nboot=300, seed=0):
    """Rows (stat) for one cap: summarize of each stat's draws plus bootstrap se of mean, q05, q95, sd (draws resampled within strata; seed fixed).
    Q0 has no se here (it is one number from the theta0 run)."""
    rng = np.random.default_rng(seed)
    rows = {}
    d = draws[draws.cap == cap]
    for k, key in [("E", "E"), ("P", "P"), ("E+", "E+"), ("Ps", "Ps"), ("T", "Tjk")]:
        g = d[d.stat == key].dropna(subset=["Qbar"]).reset_index(drop=True)
        base = summarize(g)
        idx = [np.flatnonzero(g.stratum.to_numpy() == h) for h in np.unique(g.stratum)]
        bs = pd.DataFrame([summarize(g.iloc[np.concatenate([rng.choice(i, len(i)) for i in idx])]) for _ in range(nboot)])
        rows[k] = pd.concat([base, bs[["mean", "q05", "q95", "sd"]].std(ddof=1).add_suffix("_se")])
    return pd.DataFrame(rows).T


def interval_md(out, draws, caps, nboot=300):
    """Write out/interval_cap<c>.md for each cap in caps from moderate_cap_draws.parquet (no solves)."""
    for cap in caps:
        t = interval_boot(draws, cap, nboot)
        f = lambda v, s: f"{v:.4g} ± {s:.2g}"  # noqa: E731
        L = [f"# Interval table at cap {cap:g} $/MWh (statistics use min(lambda, cap)), bootstrap se within strata, {nboot} resamples, seed 0", "",
             "| stat | Q0 | nested mean ± se | q05 ± se | q95 ± se | nested sd ± se |", "|---|---|---|---|---|---|"]
        for k, r in t.iterrows():
            L.append(f"| {k} | {r.Q0:.4g} | {f(r['mean'], r.mean_se)} | {f(r.q05, r.q05_se)} | {f(r.q95, r.q95_se)} | {f(r.sd, r.sd_se)} |")
        (out / f"interval_cap{cap:g}.md").write_text("\n".join(L) + "\n")


def cap_error_table(case, bus, cap, n0=100000):
    """Error table (columns as nested.error_table: q, Q0, Q0_se, nested_mean, nested_sd, sigma2_plain, n0) at cap $/MWh for one price bus, no solves.
    Q0, nested mean and sd are `summarize` of results/cap_sweep/<case>_<tag>[_bus<b>]/moderate_cap_draws.parquet (T = Tjk rows); Q0_se from
    delta_cap<c>.parquet of the nested run; sigma2_plain = E_theta sigma^2 (evar) from results/nstar_<tag>/nstar_<case>_cap<c>.parquet (NaN for T).
    Rows E, P, E+, T of the bus only; the statistic names come from the nstar table. n0 = theta0 samples behind Q0_se."""
    tag = TAGS[case]
    d = pd.read_parquet(gc.ROOT / "results" / "cap_sweep" / (f"{case}_{tag}" + ("" if bus == FIRST_BUS[case] else f"_bus{bus}")) / "moderate_cap_draws.parquet")
    d = d[d.cap == cap]
    ns = pd.read_parquet(gc.ROOT / "results" / f"nstar_{case}_{tag}" / f"nstar_{case}_cap{cap:g}.parquet")
    ns = ns[ns.bus.astype(str) == str(bus)].set_index("quantity")
    dl = pd.read_parquet(gc.ROOT / "results" / f"{case}_nested" / tag / f"delta_cap{cap:g}.parquet").groupby("q").se_Q.first()
    rows = []
    for q, key in zip([q for q in ns.index if q != "P(shed)"], ["E", "P", "E+", "Tjk"]):
        g = d[d.stat == key].dropna(subset=["Qbar"])
        r = summarize(g)
        rows.append(dict(q=q, Q0=r.Q0, Q0_se=dl[q], nested_mean=r["mean"], nested_sd=r.sd, sigma2_plain=ns.evar[q], n0=n0))
    return pd.DataFrame(rows)


def cap_B_table(case, cap):
    """Local sensitivity B and its se for every statistic q of results/<case>_nested/<tag>/delta_cap<c>.parquet (all buses; a sensitivity, not an sd).
    B = sqrt(sum over the nested groups of B2), se_B = sqrt(sum of se_B2^2) / (2 B): B is a smooth function of the group sums B2, so the se of the
    per-group B2 propagates by the delta method, as lmpsens.nested.nested_stats (no bootstrap). Returns DataFrame (q, B, B_se, Q0); NaN B where sum B2 <= 0."""
    delta = pd.read_parquet(gc.ROOT / "results" / f"{case}_nested" / TAGS[case] / f"delta_cap{cap:g}.parquet")
    delta = delta[delta.group.isin(nst.NESTED_GROUPS)]
    s = delta.assign(v2=delta.se_B2 ** 2).groupby("q", sort=False).agg(B2=("B2", "sum"), v2=("v2", "sum"), Q0=("Q0", "first"))
    B = np.sqrt(s.B2.where(s.B2 > 0))
    return pd.DataFrame(dict(q=s.index, B=B.to_numpy(), B_se=(np.sqrt(s.v2) / (2 * B)).to_numpy(), Q0=s.Q0.to_numpy()))


def curve_table(ex):
    """One row per threshold x: summarize of exceed_draws.parquet."""
    return pd.DataFrame({x: summarize(g) for x, g in ex.groupby("x")}).T.rename_axis("x").reset_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, choices=list(TAGS))
    ap.add_argument("--tag", default=None)
    ap.add_argument("--cap", type=float, default=None)
    ap.add_argument("--bus", type=int, default=None, help="price bus (default first; others need experiments.inner_buses output); output dir suffix _bus<id>")
    ap.add_argument("--btable", action="store_true", help="no recompute: write B_cap<c>.md (local B ± se of every statistic of delta_cap<c>.parquet) for --cap (default 1000)")
    ap.add_argument("--nx", type=int, default=27)
    ap.add_argument("--table", action="store_true", help="no recompute: write interval_cap<c>.md (bootstrap se) for the caps in the saved moderate_cap_draws.parquet")
    a = ap.parse_args()
    tag = a.tag or TAGS[a.case]
    voll = cs.VOLL[a.case]
    if a.btable:
        cap = a.cap or MODERATE[a.case]
        t = cap_B_table(a.case, cap)
        L = [f"# Local B ± se at cap {cap:g} $/MWh, {a.case} {tag}", "",
             "B = sqrt(sum over the groups bias, spread, tail, skew, rho, nug of B2) from results/<case>_nested/<run>/delta_cap<c>.parquet; se = sqrt(sum se_B2^2) / (2 B) "
             "(delta method on the group sums, no bootstrap). A sensitivity, not an sd. Units: $/MWh for E and E+ and T, probability for P.", "",
             "| statistic | Q0 | B ± se |", "|---|---|---|"]
        L += [f"| {r.q} | {r.Q0:.4g} | {r.B:.4g} ± {r.B_se:.2g} |" for r in t.itertuples()]
        out = gc.ROOT / "results" / "cap_sweep" / f"{a.case}_{tag}"
        (out / f"B_cap{cap:g}.md").write_text("\n".join(L) + "\n")
        print("\n".join(L))
        return
    if a.table:
        out = gc.ROOT / "results" / "cap_sweep" / f"{a.case}_{tag}{f'_bus{a.bus}' if a.bus else ''}"
        d = pd.read_parquet(out / "moderate_cap_draws.parquet")
        interval_md(out, d, sorted(d.cap.unique()))
        return
    c = threshold(a.case, tag, a.bus)
    xs = np.geomspace(c, voll, a.nx)
    draws, ex, c = per_draw(a.case, tag, [a.cap or MODERATE[a.case], voll], xs, a.bus)
    out = gc.ROOT / "results" / "cap_sweep" / f"{a.case}_{tag}{f'_bus{a.bus}' if a.bus else ''}"
    out.mkdir(parents=True, exist_ok=True)
    draws.to_parquet(out / "moderate_cap_draws.parquet"); ex.to_parquet(out / "exceed_draws.parquet")
    print("wrote", out, "threshold", c, "thresholds", len(xs))


if __name__ == "__main__":
    main()
