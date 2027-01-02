"""Zero-solve analysis of hourly battery runs (experiments/joint_hours.py outputs): hold value V, reversal shares, pair choice,
EVPI (raw and noise-corrected by extrapolation, lmpsens.joint_hours.simex_evpi) and the risk split.
Usage: python -m experiments.battery_analysis [RUN_DIR ...] [--sw RUNDIRNAME:BUS=VAL,SE ...] [--rho CASE=VAL ...] [--hour-corr R] [--out DIR]   (default: the four cap-1000 paper runs)
       python -m experiments.battery_analysis --check   (cap-1000 reruns vs the old VOLL-only prod runs, same seeds; writes consistency.md)
Output: results/battery_analysis/summary.md and stats.parquet (run, bus, level, quantity, value, se). $/MWh unless stated."""
import argparse
import json
import pathlib
import re
import zlib

import numpy as np
import pandas as pd

from lmpsens import joint_hours as jh

SEED = 20261230   # per-run rng: default_rng([SEED, crc32(run dir name)]), recorded in summary.md
REPS = 1000
B_NOISE = 10   # noise replicates per bootstrap sample in the EVPI extrapolation (fixed across bootstrap samples)
LAMS = (0, 1, 2, 3)   # extra inner-noise variance multiples; extrapolated to -1
KGRID = [0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5]
NGRID = [30, 90, 365]
LAG_DIR = dict(ny="nyiso_forecast_lag", texas2k="ercot_forecast_lag")   # results/<dir>/lag_corr_season.parquet written by forecast_lag.py


def lag_rho(case, season):
    """Within-season lag-24 correlation of the forecast errors at hours 16-19 (cell means removed), read from forecast_lag.py output; float."""
    import pandas as pd
    d = pd.read_parquet(pathlib.Path("results") / LAG_DIR[case] / "lag_corr_season.parquet")
    r = d[d.within & (d.hours == "16-19") & (d.lag_h == 24) & (d.season == season)]
    return float(r["corr"].iloc[0])
OUT = pathlib.Path("results/battery_analysis")
JH = pathlib.Path("results/joint_hours")
DEFAULT_RUNS = [f"ny_is_battery_hourly_cap1000_{w}scarcity_iso" for w in ["", "winterfit_winter_"]] + [
    "texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000", "texas2k_is_battery_hourly_cap1000_winterfit_winter_scarcity_iso_fs10000"]
# new run -> old VOLL-only run with the same seeds (validation reference; old unsuffixed columns = new _voll columns)
OLD_OF = {"ny_is_battery_hourly_cap1000_scarcity_iso": "ny_is_battery_hourly_prod_scarcity_iso",
          "ny_is_battery_hourly_cap1000_winter_scarcity_iso": "ny_is_battery_hourly_prod_winter_scarcity_iso",
          "texas2k_is_battery_hourly_cap1000_scarcity_iso_fs6000": "texas2k_is_battery_hourly_prod_scarcity_iso_fs6000"}
# summer s_w of the old runs from plain theta0 blocks (run dir name, bus) -> (value, se); used only by --check
OLD_SW = {("ny_is_battery_hourly_prod_scarcity_iso", 1486): (156.27, 7.7), ("ny_is_battery_hourly_prod_scarcity_iso", 1493): (151.60, 8.1),
          ("texas2k_is_battery_hourly_prod_scarcity_iso_fs6000", 7293): (129.65, 35.6), ("texas2k_is_battery_hourly_prod_scarcity_iso_fs6000", 7049): (120.79, 42.5)}


def run_info(run):
    """Header facts of a run: case, season, buses, solves, price-level labels."""
    txt = (run / "summary.md").read_text()
    head = txt.split("\n\n")[1]
    buses = [int(b) for b in re.search(r"buses \(([\d, ]+)\)", head).group(1).split(",")]
    solves = int(re.search(r"(\d+) OPF solves", head).group(1))
    cap = re.search(r"price cap ([\d.]+)", head)
    voll = re.search(r"VOLL ([\d.]+)", head)
    meta = json.loads((run / "meta.json").read_text())["settings"] if (run / "meta.json").exists() else {}
    case = meta.get("case") or re.search(r"# Joint hours 16-19, (\w+)", txt).group(1)
    season = meta.get("season") or ("summer" if run.name in OLD_OF.values() else None)   # the old VOLL-only prod runs (summer) predate the season option
    if season is None:
        raise ValueError(f"cannot determine the season of {run}: no season in meta.json")
    voll_v = float(voll.group(1)) if voll else 5000.0
    lab = {"": f"cap {float(cap.group(1)):.0f}" if cap else f"VOLL {voll_v:.0f}", "_voll": f"VOLL {voll_v:.0f}"}
    return dict(case=case, season=season, buses=buses, solves=solves, labels=lab)


def boot(fn, idx):
    """Bootstrap se of fn(i (n,)) -> array over the rows of idx (reps, n) (resampled draws, shared by every statistic of a bus and level);
    returns (values, se) arrays."""
    vals = np.array([fn(i) for i in idx])
    return fn(np.arange(idx.shape[1])), vals.std(0, ddof=1)


def analyse(d, j, lv, rc, info, sw_cli, rng, rho_case=None, hour_corr=0.0):
    """All quantities for bus slot j and level suffix lv; rng the run's generator; rho_case {case: lag-24 rho} of the risk split's f; hour_corr the
    assumed correlation of the inner noise of the four hour means in the pair EVPI extrapolation (the per-draw data hold only each hour's se, not
    the covariance; 0 = independent, which understates the noise of a pair sum when hours are positively correlated, so the correction is then a
    lower bound). Returns list of (quantity, value, se)."""
    t0, dr = d[d.theta == 0].iloc[0], d[d.theta != 0]
    n, c = len(dr), lambda s: f"{s}_{j}{lv}"
    V, V0 = dr[c("V")].values, t0[c("V")]
    se0 = t0[c("se_rev2")] / 2
    seV = dr[c("se_rev2")].values / 2
    out = []
    add = lambda q, v, s=np.nan: out.append((q, float(v), float(s)))
    sebar = V.std(ddof=1) / np.sqrt(n)
    add("V0", V0, se0), add("Vbar", V.mean(), sebar)
    idx = rng.integers(0, n, (REPS, n))   # one set of bootstrap samples for every statistic below
    sb, sb_se = boot(lambda i: jh.between_sd(V[i], seV[i]), idx)
    add("s_b", sb, sb_se), add("V_median", np.median(V)), add("V_q01", np.quantile(V, .01)), add("V_q99", np.quantile(V, .99))
    gse = np.hypot(se0, sebar)
    add("Vbar_minus_V0", V.mean() - V0, gse), add("Vbar_minus_V0_pct", 100 * (V.mean() - V0) / V0, 100 * gse / V0)
    for k in KGRID:
        r = rc.iloc[(rc.K_over_V0 - k).abs().argmin()]
        add(f"reversal_K{k}", r.share, r.se)
    ps = jh.pair_sums(dr[[c(f"pm{h}") for h in range(16, 20)]].values)
    ps0 = jh.pair_sums(t0[[c(f"pm{h}") for h in range(16, 20)]].values.astype(float)[None])[0]
    loss, ia, i0 = jh.fitted_pair_loss(ps, ps0)
    add("pair_fitted_index", i0), add("pair_averaged_index", ia)
    add("pair_loss", loss.mean(), loss.std(ddof=1) / np.sqrt(n)), add("pair_loss_pct_V0", 100 * loss.mean() / V0, 100 * loss.std(ddof=1) / np.sqrt(n) / V0)
    add("pair_theta0_gap", abs(ps0[ia] - ps0[i0]) / 2)
    K = np.array(KGRID) * V0
    q = len(K)
    stat = lambda i: np.concatenate([jh.hold_commit_evpi(V[i], K), jh.hold_commit_evpi(V[i], np.array([V[i].mean()])), [jh.pair_evpi(ps[i])]])
    v, s = boot(stat, idx)
    for k, a, b in zip(KGRID, v, s):
        add(f"evpi_K{k}", a, b)
    add("evpi_K_Vbar", v[-2], s[-2]), add("pair_evpi", v[-1], s[-1])
    # noise-corrected EVPI (extrapolation to zero inner noise), fixed noise draws z, resampled with the draws
    hm = dr[[c(f"pm{h}") for h in range(16, 20)]].values
    sehm = dr[[c(f"se_pm{h}") for h in range(16, 20)]].values
    zV, zP = jh.hour_noise(rng, B_NOISE, n, 1), jh.hour_noise(rng, B_NOISE, n, 4, hour_corr)
    fV = lambda X: np.concatenate([jh.hold_commit_evpi(X[..., 0], K), jh.hold_commit_evpi(X[..., 0], X[..., 0].mean(-1)[..., None])], -1)
    fP = lambda X: jh.pair_evpi(jh.pair_sums(X))[..., None]

    def corrected(i):
        a = jh.simex_evpi(fV, V[i][:, None], seV[i][:, None], zV[:, i])
        b = jh.simex_evpi(fP, hm[i], sehm[i], zP[:, i])
        return np.concatenate([np.concatenate([x_, y_]) for x_, y_ in zip(a, b)])  # (raw, lin, quad), each (q + 1 + 1)

    cv, cs = boot(corrected, idx)
    names = [f"evpi_K{k}" for k in KGRID] + ["evpi_K_Vbar", "pair_evpi"]
    for m, tag in ((1, "lin"), (2, "quad")):   # block 0 (lam = 0) is the raw columns above
        for nm, a, b in zip(names, cv[m * (q + 2):(m + 1) * (q + 2)], cs[m * (q + 2):(m + 1) * (q + 2)]):
            add(f"{nm}_corr_{tag}", a, b)
    rev = dr[c("rev")].values
    add("rev_theta0", t0[c("rev")], t0[c("se_rev")]), add("rev_mean", rev.mean(), rev.std(ddof=1) / np.sqrt(n))
    if c("sw") in d:
        sw, sw_se = t0[c("sw")], t0[c("se_sw")]
    else:
        sw, sw_se = sw_cli.get((info["name"], info["buses"][j]), (np.nan, np.nan))
    add("s_w", sw, sw_se)
    if np.isfinite(sw):
        rho = (rho_case or {}).get(info["case"], lag_rho(info["case"], info["season"]))
        fl = {"f1": 1.0, "lag24": (1 + rho) / (1 - rho)}
        nn = np.array(NGRID, float)
        swd = rng.normal(sw, sw_se, REPS)   # s_w ~ Normal(s_w, se_sw), paired with the bootstrap samples

        def rs(i, swv):
            """(f1 ratios at NGRID, lag24 ratios at NGRID, n*) at s_w = swv and the between sd of the draws i."""
            b = jh.between_sd(V[i], seV[i])
            with np.errstate(divide="ignore", invalid="ignore"):
                return np.concatenate([jh.risk_split_ratio(swv, b, nn, f) for f in fl.values()] + [[swv ** 2 / b ** 2]])
        sims = np.array([rs(i, s_) for i, s_ in zip(idx, swd)]).std(0, ddof=1)
        pt = rs(np.arange(n), sw)
        add("n_star", pt[-1], sims[-1])
        for (fn, f), blk in zip(fl.items(), range(2)):
            for m, nv in enumerate(NGRID):
                add(f"ratio_{fn}_n{nv}", pt[blk * 3 + m], sims[blk * 3 + m])
        # point values with s_w held fixed (se from draws only), for comparison
        fx = np.array([rs(i, sw) for i in idx]).std(0, ddof=1)
        for (fn, f), blk in zip(fl.items(), range(2)):
            for m, nv in enumerate(NGRID):
                add(f"ratio_{fn}_n{nv}_se_swfixed", pt[blk * 3 + m], fx[blk * 3 + m])
    return out


def check(out=OUT):
    """Compare each cap-1000 rerun's _voll columns with the old run's unsuffixed ones (draw by draw, then summary statistics
    and s_w). Writes OUT/consistency.md."""
    L = ["# Consistency of cap-1000 reruns (_voll columns) with the old VOLL-only runs (same seeds)\n"]
    Q = ["V0", "Vbar", "s_b", "evpi_K_Vbar", "pair_loss"]
    for new, old in OLD_OF.items():
        dn, do = (pd.read_parquet(JH / r / "draws.parquet") for r in (new, old))
        infn, info = run_info(JH / new), run_info(JH / old)
        infn["name"], info["name"] = new, old
        L.append(f"## {new} vs {old}\n\nrows {len(dn)} / {len(do)}; theta identical: {np.array_equal(dn.theta.values, do.theta.values)}\n")
        for j, bus in enumerate(infn["buses"]):
            cols = [f"{p}_{j}" for p in ("rev2", "se_rev2", "V")]
            diff = {c: np.abs(dn[c + "_voll"].values - do[c].values) for c in cols}
            L.append(f"- bus {bus}: max |new_voll - old| " + "; ".join(f"{c} {v.max():.3g}" for c, v in diff.items())
                     + f"; draws with rev2 diff > 1e-6: {(diff[cols[0]] > 1e-6).sum()}")
            R = {}
            for tag, d, inf, lv in (("new_voll", dn, infn, "_voll"), ("old", do, info, "")):
                rc = pd.read_parquet(JH / (new if tag == "new_voll" else old) / f"reversal_curve_{j}{lv}.parquet")
                R[tag] = {q: (v, s) for q, v, s in analyse(d, j, lv, rc, inf, {k: v for k, v in OLD_SW.items()}, np.random.default_rng(SEED))}
            for q in Q:
                (a, sa), (b, sb) = R["new_voll"][q], R["old"][q]
                L.append(f"  - {q}: new {a:.4f} (se {sa:.4f}), old {b:.4f} (se {sb:.4f}), diff {a - b:.2e}")
            if f"sw_{j}_voll" in dn:
                t0 = dn[dn.theta == 0].iloc[0]
                o = OLD_SW.get((old, bus))
                L.append(f"  - s_w new (sw columns, VOLL) {t0[f'sw_{j}_voll']:.2f} +- {t0[f'se_sw_{j}_voll']:.2f}" + (f"; old plain theta0 blocks {o[0]:.2f} +- {o[1]:.2f}" if o else "; old: n/a (winter, no plain blocks)"))
        L.append("")
    (out / "consistency.md").write_text("\n".join(L))
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="*")
    ap.add_argument("--check", action="store_true", help="compare cap-1000 reruns with the old prod runs; writes consistency.md only")
    ap.add_argument("--rho", action="append", default=[], help="CASE=VAL: lag-24 correlation of the risk split's f for ny or texas2k (default RHO)")
    ap.add_argument("--hour-corr", type=float, default=0.0, help="assumed correlation of the inner noise of the four hour means in the pair EVPI correction (default independent)")
    ap.add_argument("--out", default=str(OUT), help="output directory")
    ap.add_argument("--sw", action="append", default=[], help="RUNDIRNAME:BUS=VAL,SE for runs without sw columns")
    a = ap.parse_args()
    sw_cli = {(s.split(":")[0], int(s.split(":")[1].split("=")[0])): tuple(float(x) for x in s.split("=")[1].split(",")) for s in a.sw}
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rho_case = dict(**{k: float(v) for k, v in (x.split("=") for x in a.rho)})
    if a.check:
        return check(out)
    a.runs = a.runs or [str(JH / r) for r in DEFAULT_RUNS]
    rows, md = [], [f"# Battery analysis of hourly runs (zero solves)\n\n$/MWh unless stated; V = hold revenue per MWh (rev2/2); bootstrap {REPS} reps over draws, seed {SEED}. "
                    "Pair index: pairs of hours (16,17),(16,18),(16,19),(17,18),(17,19),(18,19) = 0..5. Risk split: s_w from the run's sw columns, else the CLI "
                    "(old runs: plain theta0 blocks; see OLD_SW). Ratio se: joint bootstrap of draws (s_b) and s_w ~ Normal(s_w, se_sw), "
                    "a stand-in for resampling the theta0 blocks (not stored); `_se_swfixed` rows hold s_w fixed. "
                    f"rho (lag 24) per run: --rho override {rho_case or 'none'}, else within-season hour 16-19 correlation from results/<case>_forecast_lag/lag_corr_season.parquet (within=True, lag 24, hours 16-19; ny {lag_rho('ny','summer'):.3f} summer {lag_rho('ny','winter'):.3f} winter, texas2k {lag_rho('texas2k','summer'):.3f} summer {lag_rho('texas2k','winter'):.3f} winter); f = (1+rho)/(1-rho). EVPI: raw columns and corrected by extrapolation to zero inner noise (extra noise "
                    f"lambda x se^2 for lambda in {LAMS}, {B_NOISE} noise replicates, line and quadratic fitted and evaluated at lambda = -1; hour means' noise correlation {a.hour_corr}; "
                    "bootstrap se covers the whole correction). Each run has its own rng default_rng([seed, crc32(run name)]).\n"]
    for r in a.runs:
        run = pathlib.Path(r)
        info = run_info(run)
        info["name"] = run.name
        d = pd.read_parquet(run / "draws.parquet")
        run_seed = [SEED, zlib.crc32(run.name.encode())]
        rng = np.random.default_rng(run_seed)
        md.append(f"# {run.name}: rng seed {run_seed}\n")
        ov = rho_case.get(info["case"])
        md.append(f"rho (lag 24) used: {ov if ov is not None else lag_rho(info['case'], info['season']):.3f}, source: "
                  + ("--rho override" if ov is not None else f"results/{LAG_DIR[info['case']]}/lag_corr_season.parquet, {info['season']}, within-season, hours 16-19") + "\n")
        for j, bus in enumerate(info["buses"]):
            for lv in ["", "_voll"]:
                if f"V_{j}{lv}" not in d:
                    continue
                rc = pd.read_parquet(run / f"reversal_curve_{j}{lv}.parquet")
                res = analyse(d, j, lv, rc, info, sw_cli, rng, rho_case, a.hour_corr)
                for q, v, s in res:
                    rows.append(dict(run=run.name, bus=bus, level=info["labels"][lv], quantity=q, value=v, se=s))
                D = {q: (v, s) for q, v, s in res}
                pr = lambda i: "(%d,%d)" % tuple(16 + x for x in jh.PAIRS[int(i)])
                f = lambda q, p=2: f"{D[q][0]:.{p}f} +- {D[q][1]:.{p}f}"
                md.append(f"## {run.name}, bus {bus}, {info['season']}, price level {info['labels'][lv]} ($/MWh)\n\n"
                          f"{len(d) - 1} draws, {info['solves']} OPF solves (run summary).\n")
                md.append(f"- V0 {f('V0')}; Vbar {f('Vbar')}; Vbar-V0 {f('Vbar_minus_V0')} = {f('Vbar_minus_V0_pct', 1)} % of V0")
                md.append(f"- s_b {f('s_b')}; median {D['V_median'][0]:.2f}; 1% {D['V_q01'][0]:.2f}; 99% {D['V_q99'][0]:.2f}")
                md.append("- reversal share at K/V0 " + "; ".join(f"{k}: {D[f'reversal_K{k}'][0]:.4f} +- {D[f'reversal_K{k}'][1]:.4f}" for k in KGRID))
                md.append(f"- pairs: fitted {pr(D['pair_fitted_index'][0])}, averaged {pr(D['pair_averaged_index'][0])}; loss {f('pair_loss', 4)} = {f('pair_loss_pct_V0')} % of V0; theta0 gap {D['pair_theta0_gap'][0]:.3f}")
                md.append("- EVPI at K/V0 " + "; ".join(f"{k}: {D[f'evpi_K{k}'][0]:.2f} ({D[f'evpi_K{k}'][1]:.2f})" for k in KGRID)
                          + f"; K=Vbar {f('evpi_K_Vbar')}; pair EVPI {f('pair_evpi', 3)}")
                md.append("- EVPI corrected (quadratic; line in stats.parquet) at K/V0 " + "; ".join(f"{k}: {D[f'evpi_K{k}_corr_quad'][0]:.2f} ({D[f'evpi_K{k}_corr_quad'][1]:.2f})" for k in KGRID)
                          + f"; K=Vbar {f('evpi_K_Vbar_corr_quad')}; pair EVPI {f('pair_evpi_corr_quad', 3)} (line {f('pair_evpi_corr_lin', 3)})")
                md.append(f"- rev ($/MW-day): theta0 {D['rev_theta0'][0]:.1f}, mean {D['rev_mean'][0]:.1f}")
                if np.isfinite(D["s_w"][0]):
                    md.append(f"- s_w {f('s_w')}; n* = s_w^2/s_b^2 {f('n_star', 1)}")
                    for fn in ["f1", "lag24"]:
                        md.append(f"- ratio {fn}: " + "; ".join(f"n={n_}: {D[f'ratio_{fn}_n{n_}'][0]:.3f} +- {D[f'ratio_{fn}_n{n_}'][1]:.3f} (s_w fixed {D[f'ratio_{fn}_n{n_}_se_swfixed'][1]:.3f})" for n_ in NGRID))
                else:
                    md.append("- risk split: n/a (no s_w for this run)")
                md.append("")
                print(f"{run.name} bus {bus} {info['labels'][lv]}: V0 {D['V0'][0]:.2f} Vbar {D['Vbar'][0]:.2f} s_b {D['s_b'][0]:.2f} pair EVPI {D['pair_evpi'][0]:.3f} -> corrected {D['pair_evpi_corr_quad'][0]:.3f}")
    (out / "summary.md").write_text("\n".join(md))
    pd.DataFrame(rows).to_parquet(out / "stats.parquet")


if __name__ == "__main__":
    main()
