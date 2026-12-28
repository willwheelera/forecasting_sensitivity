"""n* for the NY and Texas grid cases from results/<case>_nested/<TAG[case]>/ (no OPF solves).

n* = Var(single-sample quantity at theta0) / sigma_dist^2: the number of Monte Carlo samples at which the sampling se
equals the sd from distribution (parameter) uncertainty.
  single-sample variance (samples.parquet, theta0, n = 100000): E[lam]: Var(lam); P(lam > c): p(1 - p), c the 0.9 sample
    quantile (as grid_cases.nested_main); P(shed): p(1 - p), shed > 1e-6 MW; E[(lam - c)+]: Var((lam - c)+); up - dn: Var(up - dn).
    T = c + E[(lam-c)+] / P: Var(((lam-c)+ - (T-c) 1{lam>c})) / P^2 (influence function); its (a) B is the four-group
    gradient-cache B (no rho, nug; cross_group_effect.linear_B), (b) uses the T_b rows (draws with no exceeder dropped).
  (a) sigma_dist = B, the local linear-response sd: sqrt(sum of B2 over bias, spread, tail, skew) from delta.parquet
      (the groups of the nested 'all' variant; B2 summed signed, as in summary.md).
  (b) sigma_dist^2 = Var_b(Qbar_b) - mean_b(s2_b) / R over the outer draws (nested.parquet, R inner samples each),
      i.e. case118_nested.nested_variance without the clip at 0; se of the variance, and a bootstrap over outer draws
      (seed [SEED, 0], N_BOOT resamples) for the se of n*(b). flag_b = 1 if variance < 2 se (not clearly positive).
Output: results/<case>_nested/<TAG[case]>/nstar.parquet and nstar.md. Units: E, excess in $/MWh; P unitless."""
import argparse
import pathlib
import re

import numpy as np
import pandas as pd

from experiments.battery_threshold import NY_VOLL
from experiments import nested as nest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SEED = 20263001
N_BOOT = 2000
N_BOOT_V = 300  # resamples of the theta0 samples for the uncertainty of var1
GROUPS = ("bias", "spread", "tail", "skew")
BUS_CASES = {"ny": ("ny", "New York"), "texas2k": ("texas2k", "Texas (2k)")}


def binary_var(ind):
    """(n,) 0/1 indicator -> p (1 - p), the single-sample variance of P."""
    p = ind.mean()
    return p * (1 - p)


def tail_mean_var(x, c):
    """(n,) prices, threshold c -> single-sample variance of T = c + E[(x-c)+] / P(x>c): Var(((x-c)+ - (T-c) 1{x>c})) / P^2
    (influence function of the ratio; the variance of one sample's contribution, as Var(lam) is for E)."""
    ex, ind = np.maximum(x - c, 0), x > c
    p = ind.mean()
    return (ex - ex.mean() / p * ind).var(ddof=1) / p**2


def single_sample_var(name, s, thr):
    """Var of the single-sample quantity `name` from samples frame s (theta0 draws); thr: {bus: c}. Returns float."""
    if name == "P(shed)":
        return binary_var(s.shed_mw.to_numpy() > 1e-6)
    m = re.fullmatch(r"P\(λ(\d+)>[\d.]+\)", name)
    if m:
        return binary_var(s[f"lmp_{m[1]}"].to_numpy() > thr[m[1]])
    m = re.fullmatch(r"T\(λ(\d+)>[\d.]+\)", name)
    if m:
        return tail_mean_var(s[f"lmp_{m[1]}"].to_numpy(), thr[m[1]])
    m = re.fullmatch(r"E\[\(λ(\d+)−[\d.]+\)\+\]", name)
    if m:
        return np.maximum(s[f"lmp_{m[1]}"].to_numpy() - thr[m[1]], 0).var(ddof=1)
    m = re.fullmatch(r"E\[λ_(up|dn) (\d+)\]", name)
    if m:
        return s[f"lmp_{m[1]}_{m[2]}"].to_numpy().var(ddof=1)
    m = re.fullmatch(r"E\[λ_up−λ_dn (\d+)\]", name)
    if m:
        return (s[f"lmp_up_{m[1]}"] - s[f"lmp_dn_{m[1]}"]).to_numpy().var(ddof=1)
    m = re.fullmatch(r"E\[λ(\d+)\]", name)
    if m:
        return s[f"lmp_{m[1]}"].to_numpy().var(ddof=1)
    raise ValueError(f"single_sample_var: unrecognised statistic name {name!r}")


def var1_resampled(name, s, thr, rng, n_boot=N_BOOT_V):
    """Single-sample variance of `name` on n_boot bootstrap resamples of the theta0 samples (rows of s) -> (n_boot,); the
    threshold thr stays at its theta0 value."""
    cols = [c for c in s.columns if c != "sample"]
    s = s[cols].reset_index(drop=True)
    return np.array([single_sample_var(name, s.iloc[rng.integers(0, len(s), len(s))], thr) for _ in range(n_boot)])


def T0(x, c):
    """(n,) prices, threshold c -> tail mean E[x | x > c] = c + mean((x-c)+) / P(x>c)."""
    return c + np.maximum(x - c, 0).mean() / (x > c).mean()


def deconvolved_var(Qbar, s2, R):
    """(B,) draw means, (B,) inner sample variances -> Var_b(Qbar) - mean(s2) / R and its se (psi terms, sd / sqrt(B))."""
    n = len(Qbar)
    psi = (Qbar - Qbar.mean()) ** 2 * n / (n - 1) - s2 / R
    return psi.mean(), psi.std(ddof=1) / np.sqrt(n)


def nstar_b(var1, Qbar, s2, R, rng, n_boot=N_BOOT, var1_boot=None):
    """n*(b) = var1 / deconvolved variance, with a bootstrap over the B outer draws (Qbar[idx], vectorised) and, if var1_boot
    (m,) is given, over the theta0 samples too (a random one of its values per resample). Resamples with v <= 0 are kept
    (n* = inf there). Returns v, se_v, n*, q05(n*), q95(n*) of the resamples, share of resamples with v <= 0."""
    n = len(Qbar)
    v, se_v = deconvolved_var(Qbar, s2, R)
    idx = rng.integers(0, n, (n_boot, n))
    Q, S = Qbar[idx], s2[idx]
    vb = ((Q - Q.mean(axis=1, keepdims=True)) ** 2).sum(axis=1) / (n - 1) - S.mean(axis=1) / R
    v1 = var1 if var1_boot is None else var1_boot[rng.integers(0, len(var1_boot), n_boot)]
    ns = np.where(vb > 0, v1 / np.where(vb > 0, vb, 1), np.inf)
    lo, hi = np.quantile(ns, [0.05, 0.95])
    return v, se_v, (var1 / v if v > 0 else np.nan), lo, hi, (vb <= 0).mean()


def nstar_b_stratified(var1, g, q, W, rng, var1_boot, n_boot=N_BOOT):
    """n*(b) for a stratified nested run: sigma_dist^2 from the stratified-weighted estimator (outer_strata.boot_stratified, weights
    W_h / n_h, bootstrap within strata; T rows use the jackknife tail_corrected, as outer_strata.nested_strata_table). g: the per-draw
    rows of statistic q (columns Qbar, s2, R, stratum, g*). Returns v = sigma_dist^2, se_v, n* = var1 / v, q05, q95 of the resamples
    (resampled theta0 variance over resampled sigma_dist^2), share of resamples with v <= 0 (sigma_dist is clipped at 0, so v = 0)."""
    from experiments import outer_strata as es
    from lmpsens import nested as lnest
    v, var = g.Qbar.to_numpy(), (g.s2 / g.R).to_numpy()
    if q.startswith("T(") and lnest.tail_corrected(g) is not None:
        v, var = lnest.tail_corrected(g)
    ok = np.isfinite(v)
    est, _, b = es.boot_stratified(v[ok], np.sqrt(var[ok]), g.stratum.to_numpy()[ok], W, rng, n_boot, level=np.inf, return_boot=True)
    sd, vb = est[1], b[:, 1] ** 2
    v1 = var1_boot[rng.integers(0, len(var1_boot), len(vb))]
    ns = np.where(vb > 0, v1 / np.where(vb > 0, vb, 1), np.inf)
    lo, hi = np.quantile(ns, [0.05, 0.95])
    return sd**2, vb.std(ddof=1), (var1 / sd**2 if sd > 0 else np.nan), lo, hi, (vb <= 0).mean()


VOLL = {"ny": NY_VOLL}  # $/MWh; statistics use min(lmp, VOLL). Missing case: raw prices (Texas rows pre-cap)
RUN_VOLL = {"ny": NY_VOLL, "texas2k": 5000.0}  # $/MWh, VOLL of the case for the reserve-curve (--run) runs
CAP_DATE = "2026-12-09"
TAG = {"ny": "mixbus_T_B2000_ml", "texas2k": "mixbus_T_B2000_ml"}  # ML theta, correlated same-zone groups on both grids (job_queue step 2)


def run_case(case, run=None):
    """n* for `case`. run: name of a directory under results/<case>_nested/ (a different run, e.g. the reserve-curve
    scarcity runs) -> outputs go to results/nstar_<case>_<run>/ and the old summary is untouched. In that case prices are used
    as saved (no VOLL cap, the scarcity curve bounds them), B is the independent four-group B from delta.parquet (no
    cross terms), and B of T(...) rows is NaN (the gradient cache belongs to the default run)."""
    d = ROOT / "results" / f"{case}_nested" / (run or TAG[case])
    out_d = d if run is None else ROOT / "results" / f"nstar_{case}_{run}"
    out_d.mkdir(parents=True, exist_ok=True)
    from experiments import cross_group_effect
    cross_b2 = cross_group_effect.cross_b2 if run is None and cross_group_effect.draw_r(case) else None  # no corr_pairs: independent B
    delta, nested, s = (pd.read_parquet(d / f"{f}.parquet") for f in ("delta", "nested", "samples"))
    if case == "texas2k" and run is None:  # raw solver LMPs are stored; statistics use min(lmp, VOLL = 5000 $/MWh)
        lc = [c for c in s.columns if c.startswith("lmp_")]
        s[lc] = np.minimum(s[lc], 5000.0)
    buses = [c[4:] for c in s.columns if c.startswith("lmp_") and c[4:].isdigit()]
    thr = {b: np.quantile(s[f"lmp_{b}"].to_numpy(), 0.9) for b in buses}
    voll = VOLL.get(case, np.inf) if run is None else RUN_VOLL[case]
    strat = run is not None and "stratum" in nested
    K = nested.stratum.nunique() if strat else None
    if run is not None:  # project rule: statistics use min(lmp, VOLL of the case); this binds on NY (line-penalty steps 2500/4000 > VOLL 2000)
        from lmpsens import dcopf
        lc = [c for c in s.columns if c.startswith("lmp_")]
        s[lc] = dcopf.capped_lmp(s[lc].to_numpy(), voll)
        thr = {b: np.quantile(s[f"lmp_{b}"].to_numpy(), 0.9) for b in buses}
        voll = np.inf  # nested draws are used as saved (no raw nested samples to recap)
    if np.isfinite(voll):  # cap from the saved raw samples, no solves; theta0 samples and the nested table (voll = inf reproduces the saved nested.parquet)
        ns = pd.read_parquet(d / "nested_samples.parquet")
        nested = nest.recap_nested(nested, ns, np.array([thr[b] for b in buses]), voll)
        nested.to_parquet(d / "nested_capped.parquet", index=False)
        s = s.assign(**{c: np.minimum(s[c], voll) for c in s.columns if c.startswith("lmp_")})
    rng = np.random.default_rng([SEED, 0 if case == "ny" else 1])
    rows = []
    for q in nested.q.unique():
        g = nested[(nested.q == q) & nested.Qbar.notna()].sort_values("draw")  # T draws with no exceeder are NaN (dropped)
        Qbar, s2, R = g.Qbar.to_numpy(), g.s2.to_numpy(), g.R.iloc[0]
        dq = delta[(delta.q == q) & delta.group.isin(GROUPS)]
        if q.startswith("T(") and run is not None:
            B2, Q0 = np.nan, T0(s[f"lmp_{q[3:].split('>')[0]}"].to_numpy(), thr[q[3:].split('>')[0]])
        elif q.startswith("T("):  # no delta rows: four-group B2 from the gradient cache (no rho, nug)
            B2 = cross_group_effect.linear_B(case, [q], None, GROUPS).B_ind.iloc[0] ** 2
            Q0 = T0(s[f"lmp_{q[3:].split('>')[0]}"].to_numpy(), thr[q[3:].split('>')[0]])
        else:
            B2, Q0 = dq.B2.sum(), dq.Q0.iloc[0]
        B_ind = np.sqrt(B2) if B2 > 0 and not np.isnan(B2) and "up−λ_dn" not in q else np.nan
        B2c = B2 + (cross_b2(case, [q], groups=GROUPS)[0] if cross_b2 else 0.0)
        B = np.sqrt(B2c) if B2c > 0 and not np.isnan(B2c) and "up−λ_dn" not in q else np.nan
        var1 = single_sample_var(q, s, thr)
        v1b = var1_resampled(q, s, thr, rng)
        if strat:
            v, se_v, nb, nb_lo, nb_hi, p_neg = nstar_b_stratified(var1, g, q, np.full(K, 1 / K), rng, v1b)
        else:
            v, se_v, nb, nb_lo, nb_hi, p_neg = nstar_b(var1, Qbar, s2, R, rng, var1_boot=v1b)
        rows.append(dict(case=case, quantity=q, Q0=Q0, sd1=np.sqrt(var1), var1=var1, B=B, B_ind=B_ind,
                         var_nested=v, se_var_nested=se_v, sd_nested=np.sqrt(max(v, 0)),
                         sd_nested_se=se_v / (2 * np.sqrt(v)) if v > 0 else np.nan,
                         nstar_a=var1 / B**2 if B > 0 else np.nan, nstar_b=nb, nstar_b_q05=nb_lo, nstar_b_q95=nb_hi, se_var1=v1b.std(ddof=1),
                         share_v_nonpos=p_neg, flag_b=int(v < 2 * se_v), R=R, B_draws=len(Qbar), seed=SEED))
    out = pd.DataFrame(rows)
    out.to_parquet(out_d / "nstar.parquet", index=False)
    f = lambda x: f"{x:.3g}"
    cap = (f"Prices capped at VOLL = {voll:g} $/MWh (statistics use min(lambda, VOLL), recomputed {CAP_DATE} from the saved raw nested and theta0 samples, "
           "0 solves; n* (a), B and Q0 of non-T rows come from delta.parquet, rerun capped 2026-12-09 (theta0 score run, seed 20261900, 100015 solves, tag theta0_capped; pre-cap copy delta_precap.parquet))." if np.isfinite(voll)
           else f"theta0 samples capped at VOLL = {RUN_VOLL[case]:g} $/MWh; nested draws used as saved (scarcity curve; no raw nested samples to recap)." if run is not None
           else "Mixed caps: the theta0 samples (var1, Q0, single-sample sd) are capped at VOLL = 5000 $/MWh, the nested table (sigma_dist (b)) is uncapped raw prices.")
    L = [f"# n* for {case} ({run or TAG[case]}, variant all)", "", cap, "",
         *(["Stratified outer draws: sigma_dist (b) is the stratified-weighted estimator of outer_strata.boot_stratified (equal-probability strata, "
            f"{K} strata, weights W_h / n_h, inner noise removed, bootstrap within strata); the n*(b) interval resamples the draws within strata. "
            f"Prices are capped with lmpsens.dcopf.capped_lmp at VOLL = {RUN_VOLL[case]:g} $/MWh.", ""] if strat else []),
         f"n* = Var(single sample at theta0) / sigma_dist^2. (a) sigma_dist = B (linear response, sqrt of summed B2 over bias, spread, tail, skew; NY: plus the cross terms of the correlated pairs drawn in the nested run, B (independent) without them); "
         f"(b) sigma_dist^2 = Var_b(Qbar_b) - mean(s2_b)/R (inner sampling noise removed; {out.B_draws.iloc[0]} outer draws, R = {int(out.R.iloc[0])}); n*(b) interval = 5% and 95% quantiles of "
         f"{N_BOOT} bootstrap resamples of the outer draws together with {N_BOOT_V} resamples of the theta0 samples (uncertainty of var1); resamples with variance <= 0 give n* = inf and are kept (share in the last column; seed [{SEED}, case index]). flag = deconvolved variance < 2 se. Units: E and excess $/MWh, P unitless; "
         "Q0, single-sample sd, B, nested sd in those units. T(...) rows: single-sample variance by the influence function of c + E/P, B from the gradient cache.", "",
         "| case | quantity | Q0 | single-sample sd | B | B (independent) | nested sd (deconv.) ± se | n* (a) | n* (b) [q05, q95] | share resamples v <= 0 | flag |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in out.itertuples():
        L.append(f"| {case} | {r.quantity} | {f(r.Q0)} | {f(r.sd1)} | {f(r.B)} | {f(r.B_ind)} | {f(r.sd_nested)} ± {f(r.sd_nested_se)} | {f(r.nstar_a)} | "
                 f"{f(r.nstar_b)} [{f(r.nstar_b_q05)}, {f(r.nstar_b_q95)}] | {r.share_v_nonpos:.3f} | {'not clearly > 0' if r.flag_b else ''} |")
    (out_d / f"nstar_{case}.md" if run else out_d / "nstar.md").write_text("\n".join(L) + "\n")
    return out


CAP_BUSES = {"ny": [1486, 1493, 651, 818], "texas2k": [7293, 7049, 7337, 6320]}  # price buses of the capped runs; the first is the run's first price bus (cap_sweep.load_run bus=None)


def cap_draws(case, tag, cap, bus):
    """Per-draw statistics of min(lmp, cap) at `bus` from the saved inner IS samples (as experiments.moderate_cap_stats, no solves), plus the second moment.
    Returns c (threshold, theta0 0.9 quantile of min(lmp, VOLL)), th0 frame (lmp_<bus>, shed_mw capped / 0-1 at theta0), dict stat -> per-draw frame (draw,
    stratum, Qbar, s2, R) for stat in E (mean), P (> c), X2 (second moment), Ps (shed > 0), and Q0 dict. Units: $/MWh, $^2/MWh^2, probability."""
    from experiments import cap_sweep as cs, grid_cases as gc, moderate_cap_stats as mcs
    from lmpsens import nested as nest_lib
    d = gc.ROOT / "results" / f"{case}_nested" / tag
    first = CAP_BUSES[case][0]
    b = None if bus == first else bus
    inner = pd.read_parquet(d / "inner.parquet", columns=["variant", "draw", "sample", "shed_mw", "logw"])
    th_s = inner[inner.variant == "theta0"].sort_values("sample").shed_mw.to_numpy(float)
    inner = inner[inner.variant == "all"].sort_values(["draw", "sample"])
    run = cs.load_run(case, tag, b)
    shed_all = inner.shed_mw.to_numpy(float)
    N = np.bincount(inner.draw.to_numpy())
    off = np.concatenate([[0], np.cumsum(N)])
    c = mcs.threshold(case, tag, b)
    st = lambda lmp, shed: np.stack([np.minimum(lmp, cap), np.minimum(lmp, cap) > c, np.minimum(lmp, cap) ** 2, shed > 0,
                                     np.maximum(np.minimum(lmp, cap) - c, 0), np.maximum(np.minimum(lmp, cap) - c, 0) ** 2], -1).astype(float)
    Q0 = st(run["th0"], th_s).mean(0)
    names = ["E", "P", "X2", "Ps", "Ep", "Ep2"]
    tj = []
    parts = {n: [] for n in names}
    for draws, lmp, W, strat in run["groups"]:
        sel = off[draws][:, None] + np.arange(lmp.shape[1])
        R = run["meta"].set_index("draw").R.loc[draws].to_numpy()
        qb, s2 = nest.is_mean_var(st(lmp, shed_all[sel]), W, Q0, R[:, None], strat)
        for k, n in enumerate(names):
            parts[n].append(pd.DataFrame(dict(draw=draws, Qbar=qb[:, k], s2=s2[:, k], R=R)))
        # k-group jackknife of T = c + E[(x-c)+] / P (as moderate_cap_stats.per_draw); draws with no exceeder in a leave-one-out set are NaN
        _, tjk, vjk = nest_lib.jackknife_tail(*nest_lib.group_tail_sums(W, np.minimum(lmp, cap)[..., None], c, strat, mcs.JK))
        tj.append(pd.DataFrame(dict(draw=draws, Qbar=tjk[:, 0], s2=vjk[:, 0] * R, R=R)))
    parts["T"] = tj
    meta = run["meta"][["draw", "stratum"]]
    g = {n: pd.concat(v).merge(meta, on="draw").sort_values("draw").reset_index(drop=True) for n, v in parts.items()}
    Q0 = dict(zip(names, Q0))
    Q0["T"] = c + Q0["Ep"] / Q0["P"]
    th = pd.DataFrame({f"lmp_{bus}": np.minimum(run["th0"], cap), "shed_mw": th_s})
    return c, th, g, Q0


def detection_hours(gE, gX, n_boot=N_BOOT, rng=None):
    """E_theta[Var(x | theta)] / sigma_dist^2 for a statistic x: gE per-draw frame of E[x] (Qbar, s2, R, stratum), gX of E[x^2] (binary x: E[x^2] = E[x]).
    Var_theta = X2_b - (Qbar_b^2 - s2_b / R) (the correction removes the inner noise bias of Qbar^2); sigma_dist^2 = weighted variance of Qbar net of s2 / R.
    Weights 1 / (K n_h) as moderate_cap_stats.summarize; bootstrap of draws within strata. Returns ratio, se, q05, q95, E_theta[Var], sigma_dist^2."""
    rng = rng or np.random.default_rng(SEED)
    q, x2, s2R, st = gE.Qbar.to_numpy(), gX.Qbar.to_numpy(), (gE.s2 / gE.R).to_numpy(), gE.stratum.to_numpy()
    K = len(np.unique(st))
    est = lambda q, x2, s2R, w: ((w * (x2 - q**2 + s2R)).sum(-1) / w.sum(-1),
                                 (w * (q - (w * q).sum(-1, keepdims=True) / w.sum(-1, keepdims=True)) ** 2).sum(-1) / w.sum(-1) - (w * s2R).sum(-1) / w.sum(-1))
    w = 1.0 / (K * pd.Series(st).map(pd.Series(st).value_counts()).to_numpy())
    ev, v = est(q, x2, s2R, w)
    idx = np.concatenate([np.flatnonzero(st == h)[rng.integers(0, (st == h).sum(), (n_boot, (st == h).sum()))] for h in np.unique(st)], axis=1)
    evb, vb = est(q[idx], x2[idx], s2R[idx], w[idx])
    rb = np.where(vb > 0, evb / np.where(vb > 0, vb, 1), np.inf)
    return ev / v, rb[np.isfinite(rb)].std(ddof=1), *np.quantile(rb, [0.05, 0.95]), ev, v


def run_cap(case, tag, cap):
    """n* at price cap `cap` ($/MWh) for the capped run `tag`, buses CAP_BUSES[case]: mean price E[min(lam, cap)], spike probability P(min(lam, cap) > c),
    P(shed), by the (b) route of run_case (stratified nested sd, var1 from the theta0 samples) from the saved inner samples, 0 solves; plus the detection hours
    E_theta[Var] / sigma_dist^2. Writes results/nstar_<case>_<tag>/nstar_<case>_cap<cap>.{md,parquet}."""
    out_d = ROOT / "results" / f"nstar_{case}_{tag}"
    out_d.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng([SEED, 0 if case == "ny" else 1, int(cap)])
    rng2 = np.random.default_rng([SEED, 0 if case == "ny" else 1, int(cap), 2])  # E+ and T rows, so the E, P, Ps rows keep their earlier draws
    rows = []
    for bus in CAP_BUSES[case]:
        c, th, g, Q0 = cap_draws(case, tag, cap, bus)
        thr = {str(bus): c}
        for q, key, name in [("E", "E", f"E[λ{bus}]"), ("P", "P", f"P(λ{bus}>{c:.2f})"), ("Ps", "Ps", "P(shed)"),
                             ("Ep", "Ep", f"E[(λ{bus}−{c:.2f})+]"), ("T", "T", f"T(λ{bus}>{c:.2f})")]:
            r_ = rng2 if key in ("Ep", "T") else rng
            gq = g[key].dropna(subset=["Qbar"]).reset_index(drop=True)
            K = gq.stratum.nunique()
            var1 = single_sample_var(name if key != "E" else name, th, thr) if key != "Ps" else binary_var(th.shed_mw.to_numpy() > 0)
            v1b = var1_resampled(name, th, thr, r_) if key != "Ps" else np.array([binary_var(th.shed_mw.to_numpy()[r_.integers(0, len(th), len(th))] > 0) for _ in range(N_BOOT_V)])
            v, se_v, nb, lo, hi, p_neg = nstar_b_stratified(var1, gq, "T" if key == "T" else name, np.full(K, 1 / K), r_, v1b)  # T: jackknife Qbar, s2 are already corrected
            if key == "T":  # no second moment of a ratio: detection hours not defined
                dh = dh_se = dh_lo = dh_hi = ev = np.nan
            else:
                gX = g["X2"] if key == "E" else g["Ep2"] if key == "Ep" else gq  # binary statistics: E[x^2] = E[x]
                dh, dh_se, dh_lo, dh_hi, ev, _ = detection_hours(gq, gX, rng=r_)
            rows.append(dict(case=case, cap=cap, bus=bus, quantity=name, Q0=Q0[key], sd1=np.sqrt(var1), var1=var1, sd_nested=np.sqrt(max(v, 0)),
                             sd_nested_se=se_v / (2 * np.sqrt(v)) if v > 0 else np.nan, nstar_b=nb, nstar_b_q05=lo, nstar_b_q95=hi, share_v_nonpos=p_neg,
                             hours_mean_var=dh, hours_se=dh_se, hours_q05=dh_lo, hours_q95=dh_hi, evar=ev, R=gq.R.iloc[0], B_draws=len(gq), seed=SEED))
    out = pd.DataFrame(rows)
    f = lambda x: f"{x:.3g}"
    stem = f"nstar_{case}_cap{cap:g}"
    out.to_parquet(out_d / f"{stem}.parquet", index=False)
    L = [f"# n* for {case} at price cap {cap:g} $/MWh ({tag})", "",
         f"Prices min(lambda, {cap:g} $/MWh), recomputed from the saved inner IS samples (inner.parquet, inner_buses.parquet, samples.parquet) of results/{case}_nested/{tag}/, "
         f"0 solves (experiments.nstar_grids.run_cap; per-draw statistics as experiments.moderate_cap_stats). Threshold c = theta0 0.9 quantile of min(lambda, VOLL) of the run. "
         f"Seed [{SEED}, case index, cap] for the bootstraps ({N_BOOT} resamples of the outer draws within strata, {N_BOOT_V} of the theta0 samples); outer draws are the saved stratified draws "
         f"(R = {int(out.R.iloc[0])} inner samples, {out.B_draws.iloc[0]} draws).", "",
         "n*(b) = Var(single sample at theta0) / sigma_dist^2, sigma_dist the stratified deconvolved nested sd (as run_case). Detection hours = E_theta[Var(x | theta)] / sigma_dist^2 "
         "(variance of one realised price averaged over the outer draws; interval = bootstrap q05, q95, se = bootstrap sd). Units: E $/MWh, P unitless; Q0, sd in those units.", "",
         "| bus | quantity | Q0 | single-sample sd | nested sd (deconv.) ± se | n* (b) [q05, q95] | detection hours ± se [q05, q95] |", "|---|---|---|---|---|---|---|"]
    for r in out.itertuples():
        L.append(f"| {r.bus} | {r.quantity} | {f(r.Q0)} | {f(r.sd1)} | {f(r.sd_nested)} ± {f(r.sd_nested_se)} | {f(r.nstar_b)} [{f(r.nstar_b_q05)}, {f(r.nstar_b_q95)}] | "
                 f"{f(r.hours_mean_var)} ± {f(r.hours_se)} [{f(r.hours_q05)}, {f(r.hours_q95)}] |")
    (out_d / f"{stem}.md").write_text("\n".join(L) + "\n")
    return out


def run_pjm5():
    """n* of the 5-bus example from results/pjm5_nested/table.parquet -> nstar.md there (no solves). Region masses are exact
    quadrature, so Var(single sample) and the linear B have no Monte Carlo error: (a) n* = var1 / B^2 has none;
    (b) n* = var1 / sd^2 with sd the nested sd of the exact-integral draws (no inner noise to remove), se by the delta method
    from the bootstrap se of sd (pjm5_nested): se(n*) = 2 n* sd_se / sd. n* is NaN (not defined) where B or sd is 0."""
    d = ROOT / "results" / "pjm5_nested"
    t = pd.read_parquet(d / "table.parquet")
    t = t.assign(nstar_a=np.where(t.B > 0, t.var1 / np.where(t.B > 0, t.B, 1) ** 2, np.nan),
                 nstar_b=np.where(t.sd > 0, t.var1 / np.where(t.sd > 0, t.sd, 1) ** 2, np.nan))
    t["nstar_b_se"] = 2 * t.nstar_b * t.sd_se / t.sd
    L = ["# n* on the 5-bus example (pjm5_nested, exact integrals)", "",
         "n* = Var(single sample at theta0) / sigma_dist^2. (a) sigma_dist = B, the linear sd (exact scores, no MC error, so no se); "
         f"(b) sigma_dist = nested sd over the {int(t.draws.iloc[0])} draws (no inner noise to remove: exact region masses), se of n*(b) = 2 n* sd_se / sd "
         "with sd_se the bootstrap se of pjm5_nested. Units: E and excess $/MWh, P unitless. n* is not defined (blank) where B or the nested sd is 0.", "",
         "| set | variant | statistic | Q0 | B | nested sd ± se | n* (a) | n* (b) ± se |", "|---|---|---|---|---|---|---|---|"]
    f = lambda x: "" if pd.isna(x) else f"{x:.3g}"
    for r in t.itertuples():
        L.append(f"| {r.set} | {r.variant} | {r.stat} | {f(r.Q0)} | {f(r.B)} | {f(r.sd)} ± {f(r.sd_se)} | {f(r.nstar_a)} | {f(r.nstar_b)} ± {f(r.nstar_b_se)} |")
    (d / "nstar.md").write_text("\n".join(L) + "\n")
    return t


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default="ny,texas2k,pjm5", help="comma list of ny, texas2k, pjm5")
    ap.add_argument("--run", default=None, help="case=dir pairs, e.g. ny=<dir>,texas2k=<dir>: read results/<case>_nested/<dir>; "
                    "output to results/nstar_<case>_<dir>/ (cases taken from --run, pjm5 skipped)")
    ap.add_argument("--cap", type=float, default=None, help="price cap $/MWh: n* and detection hours of the capped run (--run tag or the case's moderate_cap_stats tag) "
                    "from saved inner samples; writes nstar_<case>_cap<cap>.md next to the VOLL tables (default None = the usual tables at VOLL)")
    a = ap.parse_args()
    if a.cap is not None:
        from experiments import moderate_cap_stats as mcs
        runs = dict(x.split("=") for x in a.run.split(",")) if a.run else {}
        for c in a.cases.split(",") if a.cases != "ny,texas2k,pjm5" else ["ny", "texas2k"]:
            print(run_cap(c, runs.get(c, mcs.TAGS[c]), a.cap).drop(columns=["var1", "seed", "case"]).to_string(float_format=lambda x: f"{x:.3g}"))
        raise SystemExit
    runs = dict(x.split("=") for x in a.run.split(",")) if a.run else {}
    for c in (list(runs) if runs else a.cases.split(",")):
        o = run_pjm5() if c == "pjm5" else run_case(c, runs.get(c))
        if c != "pjm5":
            print(o[["quantity", "Q0", "sd1", "B", "sd_nested", "nstar_a", "nstar_b", "nstar_b_q05", "nstar_b_q95", "share_v_nonpos"]].to_string(float_format=lambda x: f"{x:.3g}"))
