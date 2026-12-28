"""Effect of correlated parameter-group errors on the linear (delta-method) interval, NY and Texas2k.

The delta interval of experiments/grid_cases combines the groups bias b (zone-sd units), log s, 1/nu, g (each per zone,
Delta and within-group between-zone r from rc) as independent: B^2 = sum_k g_k^T Sigma_k g_k. Here the four groups'
same-zone tracking errors are correlated with the measured r (results/<iso>_cross_tracking/corr.parquet, primary noise
method, target ii, zones pooled): Cov(a_z, b_z') = r_ab sd_a sd_b delta_zz' (lmpsens.crossgroup), 1/nu - g unmeasured: 0.
The groups are per zone, so r is applied within each zone only. B^2 is debiased (minus tr(Sigma V), V the covariance of
the gradient estimate) for both the independent and the correlated form. rho and nug (scalar groups) are left out.

No OPF solves: theta0 LMPs from results/<case>_nested/<tag>/samples.parquet, scores regenerated from the run's seed
(experiments/tail_band.regen_scores); the gradients, V and bootstrap gradients are cached in results/cross_group_effect/
<case>_grad.npz (--from-cache skips the score regeneration). Errors: raw ISO forecast errors (actual - ISO forecast, MW).
Statistics of the capped price min(lambda, VOLL), as the run: E[lambda] ($/MWh), P(lambda > c), excess E[(lambda - c)+] ($/MWh), T = c + excess / P ($/MWh), P(shed).
se of the ratio: bootstrap over samples (gradients, Bn replicates; T recomputed per replicate) and over r ~ N(r, se)
(independent per pair, matrices that are not PSD rejected); `se_g`, `se_r` each alone, `se` both. Seeds: bootstrap
20262100 + case index (np.random.default_rng), r draws 20262200 + case index.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from lmpsens import crossgroup as cg
from experiments import nested as nest
from lmpsens import nested as lnest
from lmpsens import opfpool as opool

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "cross_group_effect"
GROUPS = ("bias", "spread", "tail", "skew")
GNAME = {"bias": "b", "spread": "log s", "tail": "1/nu", "skew": "g"}
PAIRS = {"bias|log_s": (0, 1), "bias|inv_nu": (0, 2), "log_s|inv_nu": (1, 2), "bias|g": (0, 3), "log_s|g": (1, 3)}
CASES = {"ny": dict(iso="nyiso", tag="mixbus_T_B2000_ml", idx=0), "texas2k": dict(iso="ercot", tag="mixbus_T_B2000_ml", idx=1)}
STATS = ["E", "P", "excess", "T"]  # per bus, then P(shed)


def measured_r(iso):
    """dict pair -> (r, se): primary noise method, target ii, zones pooled (corr.parquet of the cross-tracking study)."""
    c = pd.read_parquet(ROOT / "results" / f"{iso}_cross_tracking" / "corr.parquet")
    c = c[c.primary & (c.target == "ii")].set_index("pair")
    return {p: (float(c.loc[p, "corr"]), float(c.loc[p, "se"])) for p in PAIRS}


def draw_r(case):
    """{pair: r} of the pairs correlated in the nested draws of `case` (grid_cases.CASES[case]['corr_pairs'], r measured_r);
    {} if the case draws its groups independently (Texas2k)."""
    from experiments import grid_cases as gc
    spec = gc.CASES[case]
    pairs = [p.replace(":", "|") for p in spec.get("corr_pairs", "").split(",") if p]
    mr = measured_r(spec["dataset"])
    return {p: mr[p][0] for p in pairs}


def _cache_name(q):
    """Name of statistic `q` (as in delta.parquet / nested.parquet) in the gradient cache; None if the cache has no
    gradient for it (E[lambda_up - lambda_dn]). E[lambda_up], E[lambda_dn] take the E[lambda] gradient (their B equals
    that of E[lambda] in every delta.parquet)."""
    import re
    for pat, fmt in ((r"E\[λ(\d+)\]$", "E[λ{}]"), (r"E\[λ_(?:up|dn) (\d+)\]$", "E[λ{}]"), (r"P\(λ(\d+)>", "P(λ{}>c)"), (r"E\[\(λ(\d+)−", "excess{}"),
                     (r"T\(λ(\d+)>", "T{}")):
        m = re.match(pat, q)
        if m:
            return fmt.format(m.group(1))
    return q if q == "P(shed)" else None


class CacheMismatch(ValueError):
    """The gradient cache was built from another run than the one asked for."""


def run_dir(case, tag=None):
    """results/<case>_nested/<tag> (tag None: CASES[case]['tag']; '' : results/<case>_nested itself, as nested.py)."""
    tag = CASES[case]["tag"] if tag is None else tag
    return ROOT / "results" / f"{case}_nested" / tag if tag else ROOT / "results" / f"{case}_nested"


def cache_path(case, tag=None):
    """Gradient cache file of the run `tag`: results/cross_group_effect_<tag>/<case>_grad.npz if it exists (the convention of the --out runs), else OUT."""
    if tag:
        f = ROOT / "results" / f"cross_group_effect_{tag}" / f"{case}_grad.npz"
        if f.exists():
            return f
    return OUT / f"{case}_grad.npz"


def load_cache(case, tag=None):
    """Gradient cache dict of results/cross_group_effect/<case>_grad.npz, checked against the run it summarises,
    run_dir(case, tag): raises CacheMismatch if the cache records another run, or if its sample count n or its thresholds
    (0.9 quantiles of the lmp columns) differ from that run's samples.parquet."""
    c = dict(np.load(cache_path(case, tag)))
    d = run_dir(case, tag)
    if "run" in c and str(c["run"]) != str(d.relative_to(ROOT)):
        raise CacheMismatch(f"{case}_grad.npz was built from {c['run']}, not {d.relative_to(ROOT)}; rerun experiments/cross_group_effect.py")
    smp = pd.read_parquet(d / "samples.parquet")
    thr = np.array([np.quantile(smp[f"lmp_{b}"].to_numpy(), 0.9) for b in c["buses"]])
    if int(c["n"]) != len(smp) or not np.allclose(c["thr"], thr, rtol=1e-9):
        raise CacheMismatch(f"{case}_grad.npz (n={int(c['n'])}, thr={c['thr']}) does not match {d.relative_to(ROOT)} (n={len(smp)}, "
                            f"thr={thr}); rerun experiments/cross_group_effect.py")
    return c


def _b2_ind_cross(case, names, r=None, groups=GROUPS, tag=None):
    """(B2_ind, cross) of the cache, each (len(names),), nan where the cache has no gradient. B2_ind is over all four GROUPS
    of the cache; cross over the pairs of r (default `draw_r(case)`) with both groups in `groups`. tag: the run (load_cache)."""
    r = draw_r(case) if r is None else r
    c = load_cache(case, tag)
    L, thr, sig = int(c["L"]), c["thr"], c["sigmas"]
    cn = list(c["names"]) + [f"T{b}" for b in c["buses"]]
    gA = with_T(c["grad"], c["Fmean"], L, thr)
    V = np.concatenate([c["V"], c["VT"]], 0)
    pr = {PAIRS[p]: v for p, v in r.items() if all(GROUPS[i] in groups for i in PAIRS[p])}
    R = cg.corr_matrix(pr, len(sig))
    ind = cg.corr_b2(gA, sig, np.eye(len(sig)), V)
    cross = cg.corr_b2(gA, sig, R, V) - ind
    idx = np.array([cn.index(k) if (k := _cache_name(q)) in cn else -1 for q in names])
    ok = idx >= 0
    return np.where(ok, ind[np.maximum(idx, 0)], np.nan), np.where(ok, cross[np.maximum(idx, 0)], np.nan)


def cross_b2(case, names, r=None, groups=GROUPS, tag=None):
    """Cross terms of the correlated linear variance, B2_corr - B2_ind = g^T (Sigma_corr - Sigma_ind) g - tr((..) V) (debiased
    as the B2 of delta.parquet), per statistic name (nan where the cache has no gradient): (len(names),). r: {pair: r} (default
    `draw_r(case)`); only pairs whose two groups are both in `groups` count. Gradients from results/cross_group_effect/<case>_grad.npz
    (regenerated scores of the theta0 samples, no OPF solves; checked by `load_cache` against run_dir(case, tag))."""
    return _b2_ind_cross(case, names, r, groups, tag)[1]


def linear_B(case, names, delta=None, groups=GROUPS):
    """The linear sd of the nested run's groups in the summary.md convention, one convention for every figure: per statistic
    DataFrame (index names) with B_ind = sqrt(sum_g B2_g) (signed B2 of `groups` from `delta`, nan if the sum is <= 0) and
    B_corr = sqrt(sum_g B2_g + cross terms of the pairs drawn jointly, `draw_r(case)`; = B_ind if none), nan if <= 0. A name
    not in `delta` (T rows) takes B2_ind of the gradient cache (four GROUPS). 0 solves."""
    ind, cross = _b2_ind_cross(case, names, groups=groups)
    if delta is not None:
        s = delta[delta.group.isin(groups)].groupby("q")["B2"].sum().reindex(names)
        ind = np.where(s.notna(), s, ind)
    cross = np.nan_to_num(cross) if not draw_r(case) else cross
    pos = lambda x: np.sqrt(np.where(x > 0, x, np.nan))
    return pd.DataFrame({"B_ind": pos(ind), "B_corr": pos(ind + cross)}, index=names)


def run_buses(smp):
    """Price buses of a nested run's samples.parquet, in column order: the b of the lmp_<b> columns (not lmp_up / lmp_dn)."""
    import re
    return [int(m.group(1)) for c in smp.columns if (m := re.fullmatch(r"lmp_(\d+)", c))]


def compute_grads(case, n_boot, seed, block=None, tag=None, scarcity=None, fast_start=None):
    """Regenerate scores and return the cache dict: grad (P, Q), V (Q, P, P), gboot (Bn, P, Q) of the unscaled
    gradients dQ/dtheta (groups GROUPS concatenated, Z zones each), the within-group covariances sigmas (K, Z, Z) and
    the statistic names. Q columns: E, P, excess (per bus), P(shed); T is formed from them in `with_T`."""
    from experiments import grid_cases as gc
    from experiments import tail_band as tb
    spec = gc.CASES[case]
    src = run_dir(case, tag)
    smp = pd.read_parquet(src / "samples.parquet")
    # the run's price buses (--price-buses may differ from the case default) and its capped prices min(lmp, VOLL)
    n, buses = len(smp), run_buses(smp)
    cnet, net, zone_all = gc.load_network(case, scarcity, fast_start)
    lmp = smp[[f"lmp_{b}" for b in buses]].to_numpy()
    thr = np.quantile(np.minimum(lmp, net.voll), 0.9, axis=0)
    F = lnest.capped_statistics(lmp, smp["shed_mw"].to_numpy(), smp[f"lmp_up_{buses[0]}"].to_numpy(),
                                smp[f"lmp_dn_{buses[0]}"].to_numpy(), thr, net.voll, excess=True)
    L = len(buses)
    sel = list(range(L)) + list(range(L, 2 * L)) + [2 * L] + list(range(F.shape[1] - L, F.shape[1]))
    F = F[:, sel]  # E (L), P (L), P(shed), excess (L)
    names = [f"E[λ{b}]" for b in buses] + [f"P(λ{b}>c)" for b in buses] + ["P(shed)"] + [f"excess{b}" for b in buses]
    m, rc, ks, dirs = nest.band_setup(case, "skewt", cnet, zone_all)
    cseed = spec["seed"]
    S = tb.regen_scores(m, dirs, n, cseed, block or opool.BLOCK)
    chk = nest.bands(S, m, rc, (F[:, :L] - F[:, :L].mean(0)) * n / (n - 1), 4000)
    d = pd.read_parquet(src / "delta.parquet")
    # with paired nug arms the delta.parquet row nug is the paired slope; the score estimate is row nug_score
    row = {g: "nug_score" if g == "nug" and (d.group == "nug_score").any() else g for g in chk}
    dev = max(abs(chk[g]["B"][j] - d[(d.q == f"E[λ{b}]") & (d.group == row[g])].B.iloc[0]) / max(abs(chk[g]["B"][j]), 1e-12)
              for g in chk for j, b in enumerate(buses))
    assert dev < 1e-6, f"regenerated scores do not reproduce {src}/delta.parquet (rel dev {dev:.2e})"
    Z = m["Z"]
    Sa = np.concatenate([S[g] for g in GROUPS], 1)
    sig = [rc["delta"]["bias"] ** 2 * rc["C"]] + [rc["delta"][g] ** 2 * ((1 - rc["r"][g]) * np.eye(Z) + rc["r"][g])
                                                  for g in GROUPS[1:]]
    Fc = (F - F.mean(0)) * n / (n - 1)
    grad = Sa.T @ Fc / n
    V = np.stack([np.cov(Sa * Fc[:, q:q + 1], rowvar=False) / n for q in range(Fc.shape[1])])
    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n, np.full(n, 1.0 / n), n_boot).astype(np.float32)
    gboot = np.stack([counts @ (Sa * Fc[:, q:q + 1]) / n for q in range(Fc.shape[1])], -1)  # (Bn, P, Q)
    Fboot = counts @ F / n  # (Bn, Q) bootstrap means of the statistics (for T)
    # influence of T (fixed at the plug-in T, P): V of grad T
    P_, E_ = F[:, L:2 * L].mean(0), F[:, -L:].mean(0)
    T0 = thr + E_ / P_
    fT = (F[:, -L:] - (T0 - thr) * F[:, L:2 * L]) / P_ * n / (n - 1)
    VT = np.stack([np.cov(Sa * fT[:, j:j + 1], rowvar=False) / n for j in range(L)])
    return dict(grad=grad, V=V, VT=VT, gboot=gboot, Fmean=F.mean(0), Fboot=Fboot, sigmas=np.stack(sig), thr=thr,
                names=np.array(names), L=L, n=n, dev=dev, buses=np.array(buses))


def with_T(grad, Fmean, L, thr):
    """Append grad T = (grad E[(l-c)+] - (T - c) grad P) / P per bus: grad (..., P, Q) -> (..., P, Q + L); Fmean (..., Q).
    Works for point arrays and bootstrap stacks (leading axis)."""
    P_, E_ = Fmean[..., L:2 * L], Fmean[..., -L:]
    T = thr + E_ / P_
    gE, gP = grad[..., -L:], grad[..., L:2 * L]
    gT = (gE - (T - thr)[..., None, :] * gP) / P_[..., None, :]
    return np.concatenate([grad, gT], -1)


def ratio(grad, Vfull, sigmas, R):
    """sqrt(B2_corr / B2_ind) (Q,), B2 debiased; nan where B2_ind <= 0. grad (P, Q), Vfull (Q, P, P)."""
    ind = cg.debiased(grad, cg.sd_scaled_corr(sigmas, np.eye(len(sigmas))), Vfull)
    cor = cg.debiased(grad, cg.sd_scaled_corr(sigmas, R), Vfull)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(ind > 0, np.sqrt(np.maximum(cor, 0) / ind), np.nan), ind, cor


def analyse(case, c, n_r=400, seed=0):
    """Table of one case from the cache dict c: per statistic B_ind, B_corr, ratio, se, dominant pair."""
    L, thr, sig = int(c["L"]), c["thr"], c["sigmas"]
    K = len(sig)
    mr = measured_r(CASES[case]["iso"])
    R = cg.corr_matrix({PAIRS[p]: v[0] for p, v in mr.items()}, K)
    psd = cg.is_psd(cg.sd_scaled_corr(sig, R))
    gA = with_T(c["grad"], c["Fmean"], L, thr)
    V = np.concatenate([c["V"], c["VT"]], 0)
    gB = with_T(c["gboot"], c["Fboot"], L, thr)
    names = list(c["names"]) + [f"T{b}" for b in c["buses"]]
    r0, ind, cor = ratio(gA, V, sig, R)
    pt = cg.pair_terms(gA, sig, R)  # (K, K, Q) plug-in cross terms
    rb = np.stack([ratio(gB[b], V, sig, R)[0] for b in range(len(gB))])  # (Bn, Q) bootstrap over gradients
    se_g = np.nanstd(rb, 0, ddof=1)
    rng = np.random.default_rng(seed)
    se_r_ = np.array([mr[p][1] for p in PAIRS])
    rr, ok = [], 0
    while len(rr) < n_r and ok < 20 * n_r:
        ok += 1
        Rd = cg.corr_matrix({PAIRS[p]: np.clip(rng.normal(mr[p][0], mr[p][1]), -0.99, 0.99) for p in PAIRS}, K)
        if cg.is_psd(cg.sd_scaled_corr(sig, Rd)):
            rr.append(ratio(gA, V, sig, Rd)[0])
    rr = np.stack(rr)
    se_r = np.nanstd(rr, 0, ddof=1)
    # joint: a bootstrap gradient with its own r draw
    joint = []
    for b in range(len(gB)):
        Rd = cg.corr_matrix({PAIRS[p]: np.clip(rng.normal(mr[p][0], mr[p][1]), -0.99, 0.99) for p in PAIRS}, K)
        if cg.is_psd(cg.sd_scaled_corr(sig, Rd)):
            joint.append(ratio(gB[b], V, sig, Rd)[0])
    se = np.nanstd(np.stack(joint), 0, ddof=1)
    rows = []
    pn = {v: k for k, v in PAIRS.items()}
    for q, nm in enumerate(names):
        tot = np.abs(pt[:, :, q])
        a, b = np.unravel_index(np.argmax(tot), tot.shape)
        shares = {pn[(i, j)]: pt[i, j, q] for (i, j) in PN if (i, j) in pn}
        rows.append(dict(case=case, stat=nm, B_ind=np.sqrt(max(ind[q], 0)), B_corr=np.sqrt(max(cor[q], 0)),
                         ratio=r0[q], se=se[q], se_g=se_g[q], se_r=se_r[q], dominant=pn[(a, b)],
                         dominant_share=pt[a, b, q] / ind[q] if ind[q] > 0 else np.nan,
                         **{f"cross_{k}": v / ind[q] if ind[q] > 0 else np.nan for k, v in shares.items()},
                         ratio_median_boot=np.nanmedian(rb[:, q]), n_boot_valid=int(np.isfinite(rb[:, q]).sum()),
                         psd=psd, r_pairs=str({p: round(mr[p][0], 3) for p in PAIRS})))
    return pd.DataFrame(rows)


PN = list(PAIRS.values())


def write_summary(tab, devs, runs):
    L = ["# Effect of correlated parameter-group errors on the linear interval (NY, Texas2k)", "",
         "Linear (delta-method) sd B of each statistic from the four per-zone groups b (zone-sd units), log s, 1/nu, g "
         "(rho, nug not included), combined independently (B_ind, as results/<case>_nested/<tag>/delta.parquet "
         "pooled over those groups) and with the measured same-zone correlation matrix of the tracking errors "
         "(B_corr, var = g^T D C D g; 1/nu - g set to 0, between-zone cross terms 0). The groups are per zone, so r is "
         "applied within each zone only. Source of r: results/{nyiso,ercot}_cross_tracking/corr.parquet (primary noise "
         f"method, target ii, zones pooled). Runs: {', '.join(runs[c_] for c_ in tab.case.unique())} (the summer 16-19 "
         "correlation fit, n = 100000 theta0 samples, no new OPF solves). B^2 debiased for gradient noise in both forms.",
         "se: bootstrap over samples (gradients) and r ~ N(r, se) jointly; se_g, se_r each alone. 'cross share' = "
         "2 r_ab sum_z sd sd g g / B_ind^2 of the pair (plug-in), the dominant pair is the one with the largest |share|.", ""]
    for case in tab.case.unique():
        t = tab[tab.case == case]
        L += [f"## {case} (scores reproduce delta.parquet to {devs[case]:.1e}; r matrix PSD: {t.psd.iloc[0]})", "",
              f"r (target ii): {t.r_pairs.iloc[0]}", "",
              "| statistic | B_ind | B_corr | ratio ± se | se_g | se_r | dominant pair | cross share of dominant |",
              "|---|---|---|---|---|---|---|---|"]
        for _, r in t.iterrows():
            L.append(f"| {r.stat} | {r.B_ind:.4g} | {r.B_corr:.4g} | {r.ratio:.3f} ± {r.se:.3f} | {r.se_g:.3f} | "
                     f"{r.se_r:.3f} | {r.dominant} | {r.dominant_share:+.3f} |")
        L.append("")
    (OUT / "summary.md").write_text("\n".join(L))


def main():
    from experiments import grid_cases as gc
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default="ny,texas2k")
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--from-cache", action="store_true")
    ap.add_argument("--tag", default=None, help="nested run results/<case>_nested/<tag> (default CASES[case]['tag'])")
    ap.add_argument("--out", default=None, help="output directory under results/ (default cross_group_effect)")
    gc.add_price_model_args(ap)
    a = ap.parse_args()
    global OUT
    scarcity, fast_start = a.scarcity or None, a.fast_start_mw or None
    if scarcity and a.tag is None:  # the reserve-curve run of the same price model; output next to it by the --out convention
        a.tag = gc.centre_tag(scarcity, fast_start)
        a.out = a.out or f"cross_group_effect_{a.tag}"
    if a.out:
        OUT = ROOT / "results" / a.out
    OUT.mkdir(parents=True, exist_ok=True)
    tabs, devs, runs = [], {}, {}
    for case in a.cases.split(","):
        f = OUT / f"{case}_grad.npz"
        if a.from_cache:
            c = dict(np.load(f))
        else:
            c = dict(compute_grads(case, a.boot, 20262100 + CASES[case]["idx"], tag=a.tag, scarcity=scarcity, fast_start=fast_start),
                     run=np.array(str(run_dir(case, a.tag).relative_to(ROOT))))
            np.savez_compressed(f, **c)
        devs[case] = float(c["dev"])
        runs[case] = str(c["run"])
        tabs.append(analyse(case, c, seed=20262200 + CASES[case]["idx"]))
        print(tabs[-1][["stat", "B_ind", "B_corr", "ratio", "se", "dominant"]].to_string(index=False, float_format="%.4g"), flush=True)
    tab = pd.concat(tabs, ignore_index=True)
    tab.to_parquet(OUT / "table.parquet", index=False)
    write_summary(tab, devs, runs)


if __name__ == "__main__":
    main()
