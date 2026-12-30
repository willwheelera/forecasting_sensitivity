"""Within-season (summer by default, LMPSENS_TRACK_SEASON=winter for Dec-Feb) framing check: do the nested runs (error-model parameters drawn around the season's 16-19 cell fit theta0 with the
year-to-year range Delta) still apply when the operator tracks the bias?  Step 1 (this file, `shifts`): refit the skew-t to the TRACKED
error (raw ISO error actual - ISO forecast, minus the causal prediction mu of the tracker forecast_skill.REF, MW) on the same
hours 16-19 of the season's months (summer Jun-Aug; winter Dec-Feb), zones and test years, standardised per (zone, season-year) as zone_fits, and report theta0' - theta0 per
parameter in units of the yearly Delta of that parameter (results/<dataset>_param_table/uncertainty.parquet).
Dataset from the environment (DATASET=nyiso|ercot).  Run: DATASET=nyiso uv run python -m experiments.tracker_range shifts
Step 2 (reweight the stored outer draws): DATASET=nyiso ... --case ny ;  DATASET=ercot ... --case tx"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

from experiments import forecast_skill as fs, zone_fits as zf
from experiments.dataset import NAME, ZONES, ROOT
from experiments.families import standardised
from experiments.period import SEASON

TRACK_SEASON = os.environ.get("LMPSENS_TRACK_SEASON", "")   # '' = summer cell (default); 'winter' = Dec-Feb cell, files get the suffix _winter
TRACK_SUFFIX = f"_{TRACK_SEASON}" if TRACK_SEASON else ""

CELL_MONTHS = [m for m, n in SEASON.items() if n == (TRACK_SEASON or "summer")]   # months of the cell: summer (6-8) unless LMPSENS_TRACK_SEASON is set

HOURS = (16, 19)   # cell hours (inclusive) of cell_fit / pred_mean_check; set by `shifts --hours H0 H1` (4-h blocks of families.standardised)


def tracked_rows():
    """DataFrame (zone, t, error, tracked) in MW of the rolling-origin test years fs.FIRST..fs.LAST_Y; tracked = error - causal mu of fs.REF."""
    data = fs.load()
    import pandas as pd
    pa = pd.read_parquet(fs.fg.OUT / "fitted_params.parquet").set_index(["year", "variant"])
    parts = []
    for Y in range(fs.FIRST, fs.LAST_Y + 1):
        t, pred = fs.predictions(data, pa, Y)
        mu = pred[fs.REF][0]
        parts.append(pd.DataFrame(dict(zone=np.asarray(ZONES)[data["zi"][t]], t=pd.DatetimeIndex(data["t"][t]), error=data["x"][t],
                                       tracked=data["x"][t] - mu)))
    return pd.concat(parts, ignore_index=True)


def cell_fit(df, col):
    """Per-zone parameters of column col: dict zone -> (b, log_sd, inv_nu, g, n_cells); b = mean over season-years of cell mean / cell sd
    (summer 16-19), log_sd = mean log cell sd (MW), (inv_nu, g) from the skew-t ML fit to the standardised errors (zone_fits.fit)."""
    d = df.assign(error=df[col])
    x, _ = standardised(d)
    w = d.pivot(index="t", columns="zone", values="error")[list(ZONES)].dropna()
    k = w.index.month.isin(CELL_MONTHS) & (w.index.hour >= HOURS[0]) & (w.index.hour <= HOURS[1])
    w, x = w[k], x[k]
    from experiments.period import season_cell
    cid = season_cell(w.index)
    out = {}
    for j, z in enumerate(ZONES):
        e = pd.Series(w[z].to_numpy())
        m, s = e.groupby(cid).mean(), e.groupby(cid).std(ddof=0)
        th, _, _ = zf.fit("skewt", x[:, j])
        out[z] = (float(np.mean(m / s)), float(np.mean(np.log(s))), 1 / (np.exp(th[2]) + 2), float(th[3]), len(m))
    return out


def pred_mean_check(df):
    """Per zone: (mean over season-year cells of mean(mu) / sd(error)) vs the cell b = mean(error) / sd(error) (summer 16-19 rows), mu =
    causal tracker prediction = error - tracked (MW). Returns dict zone -> (mu_b, b)."""
    from experiments.period import season_cell
    w = {c: df.pivot(index="t", columns="zone", values=c)[list(ZONES)].dropna() for c in ("error", "tracked")}
    k = w["error"].index.month.isin(CELL_MONTHS) & (w["error"].index.hour >= HOURS[0]) & (w["error"].index.hour <= HOURS[1])
    e, tr = w["error"][k], w["tracked"][k.copy()]
    cid = season_cell(e.index)
    out = {}
    for z in ZONES:
        s = e[z].reset_index(drop=True).groupby(cid).std(ddof=0)
        mu = (e[z] - tr[z]).reset_index(drop=True).groupby(cid).mean()
        b = e[z].reset_index(drop=True).groupby(cid).mean()
        out[z] = (float(np.mean(mu / s)), float(np.mean(b / s)))
    return out


def tracker_delta():
    """Per-zone bias range of the tracker (curve+ewma 14, target i; rms error about today's bias, target noise removed, sd units)
    from results/<NAME>_bias_tracking/delta.parquet: dict zone -> Delta'_b, and its zone rms."""
    t = pd.read_parquet(ROOT / "results" / f"{NAME}_bias_tracking" / "delta.parquet")
    t = t[(t.estimator == "curve+ewma 14") & (t.target == "i")].set_index("series").delta
    return {z: float(t[z]) for z in ZONES}


def shifts():
    """Table (zone, parameter, raw, tracked, shift_in_Delta): matched-year raw cell fit vs tracked cell fit, shift / yearly Delta."""
    df = tracked_rows()
    raw, trk = cell_fit(df, "error"), cell_fit(df, "tracked")
    u = pd.read_parquet(ROOT / "results" / f"{NAME}_param_table" / "uncertainty.parquet").set_index("parameter")
    dl = {"b": u.delta["b"], "log_sd": u.delta["log_s"], "inv_nu": u.delta["inv_nu"], "g": u.delta["g"]}
    rows = []
    for z in ZONES:
        for i, p in enumerate(["b", "log_sd", "inv_nu", "g"]):
            rows.append(dict(dataset=NAME, zone=z, parameter=p, raw=raw[z][i], tracked=trk[z][i], delta=float(dl[p]),
                             shift=(trk[z][i] - raw[z][i]) / float(dl[p])))
    return pd.DataFrame(rows)


CASES = dict(ny=dict(case="ny", dataset="nyiso", dir="results/ny_nested/nested_all_T_corr3", file="nested_capped.parquet", seed=20261900),
             tx=dict(case="texas2k", dataset="ercot", dir="results/texas2k_nested/strata_A_ml_inner", file="nested.parquet", seed=20261950,
                     R_strata="52,52,112,520"))
SHAPE = dict(log_sd=("log_s", 1), inv_nu=("inv_nu", 2), g=("g", 3))  # parameter -> (theta key, block index in p = (b, log_s, inv_nu, g))


def theta_map(m, rc, groups):
    """(m0 (4Z,), A (4Z, 4Z)): p = (b_zone, log_s, inv_nu, g) of zone_theta at latent z[:4Z] is m0 + A z before the shape clip,
    from zone_theta at 0 and at 1e-3 unit steps (affine, so exact up to the clip, which is inactive near theta0)."""
    from lmpsens import zone_theta as zth
    D, Z = zth.latent_dim(m, groups), m["Z"]
    k, eps = 4 * Z, 1e-3
    lat = np.zeros((k + 1, D))
    lat[1:, :k] = eps * np.eye(k)
    th = zth.zone_theta(np.random.default_rng(0), m, rc, groups, k + 1, latent=lat)
    P = np.hstack([th["b_zone"], th["log_s"], th["inv_nu"], th["g"]])
    return P[0], ((P[1:] - P[0]) / eps).T


def new_law(m, A, m0, dprime, shift):
    """(m1, Sigma1) of p: mean m0 + shape shifts (shift: dict key -> (Z,) tracked - raw), covariance T A A^T T with T scaling the bias coordinates
    by Delta'_z / Delta_b (bias covariances, within and across groups, are all linear in Delta_b of the zone)."""
    Z = m["Z"]
    m1, T = m0.copy(), np.ones(4 * Z)
    for key, (_, j) in SHAPE.items():
        m1[j * Z:(j + 1) * Z] += shift[key]
    T[:Z] = dprime / dprime_old(m)
    return m1, (T[:, None] * (A @ A.T)) * T[None, :]


def dprime_old(m):
    """Scalar bias Delta of the stored run (rc['delta']['bias'], set by new_law's caller)."""
    return m["_dbias_old"]


def run_case(key, nboot=500, seed_boot=20267001):
    """Reweight the stored outer draws of CASES[key] to the tracker framing; writes results/tracker_range/<key>/{summary.md, reweight.parquet}."""
    import types
    from experiments import grid_cases as gc, nested as ne, outer_strata as es
    from lmpsens import outer_reweight as orw, outer_is, zone_theta as zth
    cs = CASES[key]
    spec, seed = gc.CASES[cs["case"]], cs["seed"]
    c, net, zone_all = gc.load_network(cs["case"])
    m, rc, ks, dirs = ne.band_setup(cs["case"], "skewt", c, zone_all)
    if spec.get("corr_pairs"):
        ne.corr_pairs_setup(rc, spec, spec["corr_pairs"])
    m["_dbias_old"] = rc["delta"]["bias"]
    root = ROOT / cs["dir"]
    st = pd.read_parquet(root / cs["file"])
    d = pd.read_parquet(root / "delta.parquet")
    groups, vi = ne.nested_groups("all", d.group.unique()), ne.VARIANT_IDS.index("all")
    B = int(st.draw.nunique())
    first = st[st.q == st.q.iloc[0]].sort_values("draw")
    if key == "ny":
        z, stratum, Wh = zth.plain_latent([seed, 11, vi], m, rc, groups, B), None, None
        th = zth.zone_theta(np.random.default_rng([seed, 11, vi]), m, rc, groups, B)
        chk = float(np.abs(th["b_zone"].mean(1) - m["b_zone"].mean() - first.dbias_zmean.to_numpy()).max())
    else:
        a = types.SimpleNamespace(strata_from=str(ROOT / "results/texas2k_nested/mixbus_T_B2000_ml"), strata_K=4, strata_n=B, R_strata=cs["R_strata"])
        sd_ = ne.strata_setup(a, m, rc, seed, list(st.q.unique()[:4]), 4)  # names of the four E[lambda] rows, L = 4 price buses
        z, h = es.stratified_z(np.random.default_rng([seed, 31, vi]), sd_["u"], sd_["cuts"], sd_["nh"], interleave=True)
        stratum, Wh = h, sd_["W"]
        chk = float(np.abs(z @ sd_["u"] - first.u_proj.to_numpy()).max()) + float((h != first.stratum.to_numpy()).sum())
    assert chk < 1e-6, f"latent reconstruction does not match the stored columns ({chk})"
    # theta law
    m0, A = theta_map(m, rc, groups)
    Z = m["Z"]
    ok = z[:50, :4 * Z] * 0.05  # small enough that the shape clip stays inactive
    th = zth.zone_theta(np.random.default_rng(0), m, rc, groups, 50, latent=np.hstack([ok, z[:50, 4 * Z:]]))
    dif = np.abs(np.hstack([th["b_zone"], th["log_s"], th["inv_nu"], th["g"]]) - m0 - ok @ A.T).reshape(50, 4, Z).max((0, 2))
    assert dif.max() < 1e-6, f"theta map is not affine near theta0 (max diff per block b, log_s, inv_nu, g: {dif}; inv_nu0 {m0[2 * Z:3 * Z].round(4)}, g0 {m0[3 * Z:].round(3)})"
    zones = list(m["zones"])
    dp = tracker_delta()
    sh = pd.read_parquet(ROOT / "results" / "tracker_range" / key / "shifts.parquet")
    shift = {p: np.array([float(sh[(sh.zone == zn) & (sh.parameter == p)].eval("tracked - raw").iloc[0]) for zn in zones]) for p in SHAPE}
    dprime = np.array([dp[zn] for zn in zones])
    D = z.shape[1]
    Af = np.eye(D); Af[:4 * Z, :4 * Z] = A
    logq = orw.log_sampling(z, stratum, Wh)
    logw_old = orw.log_gauss(z, np.zeros(D), np.eye(D)) - logq
    w_old = outer_is.norm_weights(logw_old)
    names = [f"{g}:{zn}" for g in ("bias", "spread", "tail", "skew") for zn in zones] + ["rho"]
    rng = np.random.default_rng([seed_boot, 0 if key == "ny" else 1])
    laws = {"per-zone": dprime, "pooled rms": np.full(Z, float(np.sqrt(np.mean(dprime**2))))}
    rows, infos = [], {}
    for law, dpl in laws.items():
        m1, S1 = new_law(m, A, m0, dpl, shift)
        mu_f, S1f = np.zeros(D), np.eye(D)
        mu_f[:4 * Z] = m1 - m0
        S1f[:4 * Z, :4 * Z] = S1
        mu_z, Sig_z = orw.latent_gauss(Af, np.zeros(D), mu_f, S1f)
        lmin, ratio = orw.lighter_tail(np.eye(D), Sig_z)
        logw_new = orw.log_gauss(z, mu_z, Sig_z) - logq
        w_new = outer_is.norm_weights(logw_new)
        infos[law] = dict(ess=orw.ess(w_new), maxw=float(w_new.max()), lmin=lmin, mu_z=dict(zip(names, mu_z)), sig_z=dict(zip(names, np.sqrt(np.diag(Sig_z)))),
                          dp=dict(zip(zones, dpl)))
        for q, g in st.groupby("q", sort=False):
            g = g.sort_values("draw")
            Q, s2R = g.Qbar.to_numpy(), (g.s2 / g.R).to_numpy()
            r = dict(case=key, law=law, q=q, ess=infos[law]["ess"], max_w=infos[law]["maxw"], n_draws=B)
            for lab, w, lw in (("old", w_old, logw_old), ("new", w_new, logw_new)):
                r[f"mean_{lab}"], r[f"sd_{lab}"] = orw.nested_stats(Q, s2R, w)
                r[f"mean_{lab}_se"], r[f"sd_{lab}_se"] = orw.boot_stats(Q, s2R, lw, rng, nboot, stratum)
            rows.append(r)
    res = pd.DataFrame(rows)
    out = ROOT / "results" / "tracker_range" / key
    out.mkdir(parents=True, exist_ok=True)
    res.to_parquet(out / "reweight.parquet")
    write_summary(key, res, dict(ess_old=orw.ess(w_old), maxw_old=float(w_old.max()), B=B, laws=infos, dold=m["_dbias_old"], shift=shift,
                                 zones=zones, chk=chk, predcheck=pred_mean_check(tracked_rows())), out)
    return res


def write_summary(key, res, info, out):
    """results/tracker_range/<key>/summary.md from the reweight table and the diagnostics dict."""
    f = lambda x, e=None: f"{x:.4g}" + (f" ± {e:.2g}" if e is not None else "")
    L = [f"# Tracker framing for {key}: reweighted nested statistics", "",
         "Decision (fixed before the run): the bias range is the tracker's per-zone error about today's bias (curve+ewma 14, target i, "
         "results/<iso>_bias_tracking, sd units); the bias centre stays at theta0_b (the causal tracker prediction averages to the cell bias, "
         "see the check below); log s, 1/nu and g are centred at theta0 + (tracked fit - raw fit on the same rows) and keep their yearly Delta; "
         "the correlation (rho, nug) keeps theta0 and its yearly Delta (its shift was not measured); the cross-zone structure L (C, the "
         "correlated pairs) is kept. Only the outer weights change: per-draw Qbar and inner s2/R are the stored ones. Units: E and "
         "excess $/MWh (prices capped at VOLL), P unitless. se = bootstrap over outer draws (within strata for TX), seed 20267001. "
         "Two new laws: per-zone Delta' as measured, and one pooled rms Delta' for all zones (what the old scalar-Delta run would use).", "",
         f"Draws {info['B']}; stored design: ESS {info['ess_old']:.0f}, max normalised weight {info['maxw_old']:.4f}. Reconstructed latents match "
         f"the stored columns (max abs diff {info['chk']:.1e}). Old scalar bias Delta {info['dold']:.4f}.", "",
         "Check: mean causal tracker prediction over summer 16-19 rows (sd units) vs cell b of the same rows: " +
         ", ".join(f"{z} {a:+.2f} vs {b:+.2f}" for z, (a, b) in info["predcheck"].items()) + ".", ""]
    for law, I in info["laws"].items():
        L += [f"## Law: {law} bias Delta'", "", "Delta': " + ", ".join(f"{k} {v:.3f}" for k, v in I["dp"].items()) + ".",
              f"Outer ESS {I['ess']:.1f} of {info['B']}; max normalised weight {I['maxw']:.4f}. Min eigenvalue of Sigma_old - Sigma_new (latent) "
              f"{I['lmin']:.3g}: " + ("PSD, weights bounded." if I["lmin"] > -1e-9 else "not PSD, the new density is heavier-tailed than the sampling density "
              "in some direction (weights unbounded); mean shifts with unchanged variance are also unbounded."),
              "Coordinates with new sd / old sd > 1 or a mean shift: " + (", ".join(f"{k} (sd x{I['sig_z'][k]:.2f}, shift {I['mu_z'][k]:+.2f})" for k in I["mu_z"]
                  if I["sig_z"][k] > 1.0001 or abs(I["mu_z"][k]) > 0.05) or "none") + ".", "",
              "| quantity | mean old | mean new | nested sd old | nested sd new |", "|---|---|---|---|---|"]
        for r in res[res.law == law].itertuples():
            L.append(f"| {r.q} | {f(r.mean_old, r.mean_old_se)} | {f(r.mean_new, r.mean_new_se)} | {f(r.sd_old, r.sd_old_se)} | {f(r.sd_new, r.sd_new_se)} |")
        L.append("")
    (out / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "--case":
        run_case(sys.argv[2])
    elif sys.argv[1] == "check":
        df = tracked_rows()
        print({z: tuple(round(v, 3) for v in t) for z, t in pred_mean_check(df).items()})
    elif sys.argv[1] == "shifts":
        if "--hours" in sys.argv:      # e.g. --hours 12 15: writes results/tracker_range/<ny|tx>/shifts_12_15.parquet, 16-19 files untouched
            i = sys.argv.index("--hours")
            HOURS = (int(sys.argv[i + 1]), int(sys.argv[i + 2]))
        t = shifts()
        out = ROOT / "results" / "tracker_range" / f"shifts_{NAME}.parquet"
        if HOURS != (16, 19) or TRACK_SEASON:     # winter files: results/tracker_range/<ny|tx>/shifts_winter[_H0_H1].parquet
            out = ROOT / "results" / "tracker_range" / dict(nyiso="ny", ercot="tx")[NAME] / (
                f"shifts{TRACK_SUFFIX}" + ("" if HOURS == (16, 19) else f"_{HOURS[0]}_{HOURS[1]}") + ".parquet")
        out.parent.mkdir(parents=True, exist_ok=True)
        t.to_parquet(out)
        print(t.pivot(index="zone", columns="parameter", values="shift").round(2).to_string())
        print(t.groupby("parameter")[["raw", "tracked", "delta"]].mean().round(3).to_string())
