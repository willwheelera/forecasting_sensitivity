"""Cross term of the 118-bus linear-response interval when bias and log-spread errors are correlated (r = -0.46).
Reuses the allbus delta runs' samples (same seeds, regions from delta_samples.parquet): 0 new OPF solves.
B^2_with = B^2_all + T, T = 2 g_b^T Sbs g_s (noise-corrected), Sbs = r Delta_b Delta_s C^{1/2} E^{1/2}.
Writes results/case118_bias_spread_corr/{summary.md, cross.parquet}."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import experiments.case118_nested as cn
from lmpsens.bandcorr import cross_terms, cross_term_exact, joint_covariance, cross_covariance
from lmpsens import copula as cop

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_bias_spread_corr"
RUNS = {"gauss": (20268000, "grid"), "t": (20269000, "table"), "skewt": (20270000, "table")}
R_BS = -0.46
DELTA_B, DELTA_S, R_S = None, None, None  # set in main() from cn.grid_reference_changes()


def equicorrelation(k, r):
    """(k, k) correlation matrix (1 - r) I + r 1 1^T of the spread changes."""
    return (1 - r) * np.eye(k) + r


def settings(C, E, rs, same_bus):
    """List of (label, r): the r values as given, and for each r0 in same_bus the r that makes the median of
    diag(C^{1/2} E^{1/2}) * r equal r0 (the median same-bus bias-log s correlation)."""
    import scipy.linalg
    dmed = float(np.median(np.diag(scipy.linalg.sqrtm(C).real @ scipy.linalg.sqrtm(E).real)))
    return [(f"r = {r:g}", r) for r in rs] + [(f"same-bus {r0:g}", r0 / dmed) for r0 in same_bus]


def run_family(family, rs, same_bus, batch=4000):
    """Cross-term table for one allbus run and each setting: DataFrame, plus dict of checks."""
    seed, quant = RUNS[family]
    d = ROOT / "results" / "case118_nested" / f"allbus_{family}_B1000"
    cn.SEED = seed
    cop.set_quantile(quant)
    inp = cn.nyiso_inputs()
    m = cn.base_model(inp)
    sd, R0 = m["sd"], m["R"]
    k = len(sd)
    n = 100_000
    cn.BUSES = tuple(int(b) for b in cn.pglib_case()[0].bus_ids)
    Sinv = np.linalg.inv(np.outer(sd, sd) * R0)
    m["family"] = family
    groups = ("bias", "spread", "rho") + {"gauss": (), "t": ("tail",), "skewt": ("tail", "skew")}[family]
    cn.load_run_rc(d, family)
    rc = cn.family_reference_changes(family)
    parts = None
    rng = np.random.default_rng(seed)
    if family == "gauss":
        x = rng.standard_normal((n, k)) @ np.linalg.cholesky(np.outer(sd, sd) * R0).T
    else:
        fits, nu_med, g_med = cn.shape_from_fits()
        m["nu"], m["g"] = np.full(k, nu_med), np.full(k, g_med if family == "skewt" else 0.0)
        tab0 = cop.shape_table(m["nu"][:1], m["g"][:1], gradients=True)
        x, z_, T_ = cop.copula_sample(rng.standard_normal((n, k)), 0.0, 1.0, sd, R0, tab0)
        parts = cop.copula_score_parts(z_, T_, R0, m["nu"], m["g"], tab0.dF_over_phi(z_))
    dvecs = cn.delta_vectors(m, rc)
    scorer = cn.make_scorer(m, x, Sinv, parts)
    reg = pd.read_parquet(d / "delta_samples.parquet").region.to_numpy()
    tab = pd.read_parquet(d / "regions.parquet")
    lmp0 = tab[[f"lmp_{b}" for b in cn.BUSES]].to_numpy()[reg]
    th = pd.read_parquet(d / "thresholds.parquet")
    cn.STATS, ev, _ = cn.all_bus_stats(lmp0, reg, np.array(cn.BUSES), dict(zip(th.bus.astype(int), th.c.astype(float))))
    cn.QNAMES = [s_[0] for s_ in cn.STATS]
    f = cn.statistics(lmp0)
    fc = (f - f.mean(0)) * n / (n - 1)
    C, E = R0, equicorrelation(k, R_S)
    sets = settings(C, E, rs, same_bus)
    Ms = [cross_covariance(C, E, DELTA_B, DELTA_S, r) for _, r in sets]
    outs = cross_terms(lambda lo, hi: scorer("bias", lo, hi), lambda lo, hi: scorer("spread", lo, hi), n, fc, Ms, batch, True)
    # pooled band of all groups with its per-sample influence (recomputed: only B^2 and se are saved)
    pool = cn.all_band(None, n, fc, m, rc, Sinv, dvecs, batch, scorer, True, groups=groups)
    infl_all, chi2_all = pool["infl"], pool["chi2"]
    B2 = pool["B2"]
    # checks against the saved delta run
    dl = pd.read_parquet(d / "delta.parquet")
    al = dl[dl.group == "all"].set_index("q").loc[cn.QNAMES]
    bg = pd.read_parquet(d / "bias_gradient.parquet")[cn.QNAMES].to_numpy()
    g_b, g_s = outs[0]["g_b"], outs[0]["g_s"]
    Sss = DELTA_S**2 * E
    ref = lambda grp: dl[dl.group == grp].set_index("q").loc[cn.QNAMES, "B_naive"].to_numpy()
    rel = lambda a, b: float(np.max(np.abs(a - b) / np.maximum(b, 1e-12)))
    chk = dict(bias_grad_maxdiff=float(np.abs(g_b - bg).max()), bias_grad_scale=float(np.abs(bg).max()),
               spread_Bnaive_maxreldiff=rel(np.sqrt(cross_term_exact(g_s, g_s, Sss) / 2), ref("spread")),
               bias_Bnaive_maxreldiff=rel(np.sqrt(cross_term_exact(g_b, g_b, DELTA_B**2 * C) / 2), ref("bias")),
               B2_all_maxabsdiff=float(np.abs(B2 - al.B2.to_numpy()).max()), B2_scale=float(np.abs(al.B2).max()),
               se_B2_all_maxreldiff=rel(pool["se_B2"], al.se_B2.to_numpy()))
    B0 = np.sqrt(np.maximum(B2, 0))
    dfs = []
    for (label, r), M, out in zip(sets, Ms, outs):
        B2w = B2 + out["T"]
        Bw = np.sqrt(np.maximum(B2w, 0))
        # B^2_all and T share the samples: se from the summed influence
        # plug-in influence variance minus its 2 chi2 upward bias (as in `band`), plus chi2 and T's second-order term
        se_w = np.sqrt(np.maximum((infl_all + out["infl"]).var(0, ddof=1) / n - 2 * chi2_all, 0.0) + chi2_all
                       + np.maximum(out["second"], 0.0))
        dfs.append(pd.DataFrame(dict(family=family, setting=label, r=r, q=cn.QNAMES, B2=B2, se_B2=al.se_B2.to_numpy(),
                                     T=out["T"], T_naive=out["T_naive"], noise=out["noise"], se_T=out["se_T"],
                                     B=B0, B_corr=Bw, pct=100 * (Bw / np.where(B0 > 0, B0, np.nan) - 1),
                                     se_B2_corr=se_w)))
        Sig = joint_covariance(C, E, DELTA_B, DELTA_S, r)
        diag = np.diag(M) / (DELTA_B * DELTA_S)  # same-bus correlation: C_ii = E_ii = 1
        chk[label] = dict(r=r, min_eig=float(np.linalg.eigvalsh(Sig).min()), corr_med=float(np.median(diag)),
                          corr_min=float(diag.min()), corr_max=float(diag.max()))
    chk["min_eig_no_cross"] = float(np.linalg.eigvalsh(joint_covariance(C, E, DELTA_B, DELTA_S, 0.0)).min())
    return pd.concat(dfs, ignore_index=True), chk


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--families", default="gauss,t,skewt")
    ap.add_argument("--r", type=float, nargs="*", default=[R_BS], help="r in Cov(b, log s) = r Delta_b Delta_s C^(1/2) E^(1/2)")
    ap.add_argument("--same-bus", type=float, nargs="*", default=[R_BS],
                    help="r0: r is scaled so the median same-bus correlation equals r0")
    args = ap.parse_args()
    global DELTA_B, DELTA_S, R_S
    rc0 = cn.grid_reference_changes()
    DELTA_B, DELTA_S, R_S = rc0["delta"]["bias"], rc0["delta"]["spread"], rc0["r"]["spread"]
    OUT.mkdir(parents=True, exist_ok=True)
    dfs, chks = [], {}
    for fam in args.families.split(","):
        df, chk = run_family(fam, args.r, args.same_bus)
        dfs.append(df)
        chks[fam] = chk
        print(fam, chk, flush=True)
    res = pd.concat(dfs, ignore_index=True)
    res.to_parquet(OUT / "cross.parquet", index=False)
    write_summary(res, chks)


def write_summary(res, chks):
    labels = list(res.setting.unique())
    L = ["# Bias-spread correlation in the 118-bus linear-response interval",
         "Experiment: experiments/case118_bias_spread_corr.py; library: lmpsens/bandcorr.py; data: cross.parquet. "
         "Samples and regions reused from results/case118_nested/allbus_{gauss,t,skewt}_B1000 (seeds "
         + ", ".join(f"{k}: {v[0]}" for k, v in RUNS.items()) + "; n = 100,000 each). New OPF solves: 0. Prices $/MWh.",
         "", f"Model: Cov(b) = Delta_b^2 C (Delta_b = {DELTA_B:.4f}), Cov(log s) = Delta_s^2 E (Delta_s = {DELTA_S:.4f}, E equicorrelated "
         f"{R_S:.4f}), cross block Cov(b, log s) = r Delta_b Delta_s C^(1/2) E^(1/2). Settings: 'r = x' uses r = x directly; "
         "'same-bus x' uses r = x / median(diag(C^(1/2) E^(1/2))), so the median same-bus correlation is x. "
         "B^2_with = B^2_all + T, T = 2 g_b^T Sbs g_s with the noise term tr(Sbs Cov(g_s, g_b)) subtracted. "
         "se(T) analytic (influence function plus the O(1/n^2) noise-squared term); se(B^2 with) from the summed "
         "influence of B^2_all (recomputed per group) and T, plus the second-order terms of each.",
         "", "Source of r = -0.46: results/nyiso_params/summary.md, section 'Year-to-year departures' "
         "(experiments/departures.py), table 'Between parameters, same zone-month-year': b - log_s = -0.46 +- 0.10 "
         "(annual means -0.50 +- 0.10). Definition mismatch: that is the correlation of year-to-year departures of the "
         "per-zone-month-year fits of b and log s from the seasonal curve (net of sampling-error correlation), not of "
         "tracking errors of b and log s; the Delta_b and Delta_s used here are tracking-error sd.",
         "", "## Checks", "| run | setting | r | min eig Sigma | same-bus corr median [min, max] |", "|---|---|---|---|---|"]
    for fam, c in chks.items():
        for lb in labels:
            x = c[lb]
            L.append(f"| {fam} | {lb} | {x['r']:.4f} | {x['min_eig']:.3e} | {x['corr_med']:.3f} [{x['corr_min']:.3f}, {x['corr_max']:.3f}] |")
    L += ["", "| run | min eig (r = 0) | max abs(g_b - saved) / max abs(saved) | max rel diff bias B_naive | max rel diff spread B_naive "
          "| max abs diff B^2_all / max B^2_all | max rel diff se(B^2_all) |", "|---|---|---|---|---|---|---|"]
    for fam, c in chks.items():
        L.append(f"| {fam} | {c['min_eig_no_cross']:.3e} | {c['bias_grad_maxdiff'] / c['bias_grad_scale']:.1e} | "
                 f"{c['bias_Bnaive_maxreldiff']:.1e} | {c['spread_Bnaive_maxreldiff']:.1e} | "
                 f"{c['B2_all_maxabsdiff'] / c['B2_scale']:.1e} | {c['se_B2_all_maxreldiff']:.1e} |")
    L += ["", "## E[lambda49] and P(lambda49 > 35)",
          "| run | setting | statistic | B without | B with | change % | T | se(T) | se(B^2 with) |", "|---|---|---|---|---|---|---|---|---|"]
    for fam in chks:
        for lb in labels:
            for q in ("E[λ49]", "P(λ49>35)"):
                r = res[(res.family == fam) & (res.setting == lb) & (res.q == q)].iloc[0]
                L.append(f"| {fam} | {lb} | {q} | {r.B:.4f} | {r.B_corr:.4f} | {r.pct:+.2f} | {r['T']:+.2e} | {r.se_T:.1e} | {r.se_B2_corr:.1e} |")
    L += ["", "## All statistics (with B > 0)",
          "| run | setting | n stats | median change % | min | max | T < 0 | T > 0 | median abs(T) / se(T) |", "|---|---|---|---|---|---|---|---|---|"]
    for fam in chks:
        for lb in labels:
            r = res[(res.family == fam) & (res.setting == lb) & (res.B > 0)]
            L.append(f"| {fam} | {lb} | {len(r)} | {r.pct.median():+.2f} | {r.pct.min():+.2f} | {r.pct.max():+.2f} | {(r['T'] < 0).sum()} | "
                     f"{(r['T'] > 0).sum()} | {(r['T'].abs() / r.se_T).median():.1f} |")
    (OUT / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
