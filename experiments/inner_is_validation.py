"""Validation of the shared-design inner importance sampling for T = E[lambda | lambda > c] (grid_cases.mix_bus_proposal, mix_bus_is_draw,
strat_tail_mean; alpha 0.5, symmetric t4 components, scan placement).
Part 'synthetic': two-bus Gaussian model, d = 100, B = 100 draws of (mu_b, s_b), R = 1000 inner samples per draw (n0 = 500 from p_b, 500 per bus
from its mixture; N = 1500 per draw), REPS = 10 replicates of the whole nested run. lambda_j = max(U_j x - 2.65) over three event directions,
x = mu_b + s_b z, z ~ N(0, I_d). Exact nested variance of T over the draws from 2000 draws with 4e5 common-normal importance samples (rng [BASE, 0]).
Reported: (nested sd^2 - mean inner noise) / exact, noise from the stratified estimate and from the iid formula, with se over replicates.
  Placement error E: loc_kb = loc_k + E s_b N(0, 1) (E = 1 is a bad scan); the weights stay exact.
Part 'texas': Texas draws 64 and 76 of variant 'all' (zone_theta rng [20261950, 11, id]), buses 7293 and 7049, c = 0.9 quantile of theta0 at
results/texas2k_nested/<ref-tag>/samples.parquet. IS: REPS = 3 replicates of N = 1500 solves; plain: R = 1e4 per draw from
results/texas2k_nested/plain_r1e4_check/samples.parquet (no new solves). Reported: T_IS, T_plain, difference in se units.
Seeds: synthetic BASE 20261214 (theta [BASE, 1, rep], pilot [BASE, 22, j], inner [BASE, 23, E, rep]); texas inner [20261217, rep, draw], pilot [20261950, 17, j].
Writes results/inner_is_validation/{synthetic.parquet, texas.parquet, summary.md}; summary.md is built from whatever parquet files exist.
    uv run python experiments/inner_is_validation.py --part synthetic|texas|both"""
import argparse
import pathlib
import time

import numpy as np
import pandas as pd
import scipy.stats
from experiments import nested as nest
from lmpsens import copula as cop
from lmpsens import inner_is as iis
from lmpsens import nested as lnest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "inner_is_validation"
BASE, D, B, R, REPS, ALPHA, SC, NU, C0 = 20261214, 100, 100, 1000, 10, 0.5, 1.0, 4.0, 2.65
DRAWS, TX_REPS, SEED_INNER, BUSES = [64, 76], 3, 20261217, (7293, 7049)


def lam(x, U):
    """Excess max_e (U_e . x - C0) at x (n, d) for event rows U (3, d); (n,)."""
    return (x @ U.T - C0).max(1)


def scan_dirs(U, d, Z=5):
    """Directions (K, d), thresholds (K,) and names of the scan: the 10 lowest-threshold coordinates, total, 5 zones and
    every event row of U not already among them with a finite threshold (the analogue of grid_cases.scan_directions' monitored-line PTDF rows; without the row
    (e1 - e2)/sqrt2 of bus B the heavy weights fall there and the stratified noise is underestimated, ratio 1.4-3.6 at R = 1000).
    The threshold of u is the smallest t (bisection, cap 8) with lam(t u) > 0; infinite where none."""
    def thr(u, cap=8.0):
        if lam(cap * u[None], U)[0] <= 0:
            return np.inf
        lo, hi = 0.0, cap
        for _ in range(30):
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if lam(mid * u[None], U)[0] > 0 else (mid, hi)
        return hi
    E_ = np.eye(d)
    tb = np.array([thr(E_[j]) for j in range(d)])
    dirs, names = [], []
    for j in np.argsort(tb)[:10]:
        if np.isfinite(tb[j]):
            dirs.append((E_[j], tb[j])), names.append(f"bus{j}")
    dirs.append((np.ones(d) / np.sqrt(d), thr(np.ones(d) / np.sqrt(d)))), names.append("total")
    for z, idx in enumerate(np.array_split(np.arange(d), Z)):
        u = np.zeros(d)
        u[idx] = 1 / np.sqrt(len(idx))
        t = thr(u)
        if np.isfinite(t):
            dirs.append((u, t)), names.append(f"zone{z}")
    for q, u in enumerate(U):
        if not any(np.allclose(u, v) for v, _ in dirs) and np.isfinite(t := thr(u)):
            dirs.append((u, t)), names.append(f"row{q}")
    return np.array([u for u, _ in dirs]), np.array([t for _, t in dirs]), names


def pilot_omega(rng, d, V, loc, U, n=2000):
    """Component weights omega (K,) from a pilot of n draws at theta0 (mu 0, s 1) from 0.5 p + 0.5 sum_k g_k, hits lam > 0, floor 0.16 / K."""
    K = len(loc)
    om, mu = np.full(K, 1 / K), np.zeros(d)
    x = rng.standard_normal((n, d))
    comp = np.where(rng.random(n) < ALPHA, -1, rng.choice(K, size=n, p=om))
    for k in np.unique(comp[comp >= 0]):
        i = comp == k
        y = loc[k] + SC * scipy.stats.t.rvs(NU, size=i.sum(), random_state=rng)
        x[i] += (y - x[i] @ V[k])[:, None] * V[k]
    y = x @ V.T
    r = np.exp(scipy.stats.t.logpdf((y - loc) / SC, NU) - np.log(SC) - scipy.stats.norm.logpdf(y, V @ mu, 1.0)) * om * (1 - ALPHA)
    w = 1 / (ALPHA + r.sum(1))
    resp = r / (ALPHA + r.sum(1))[:, None]
    mm = ((w * (lam(x, U) > 0))[:, None] * resp).sum(0)
    om = np.maximum(mm / mm.sum(), 0.16 / K) if mm.sum() > 0 else om
    return om / om.sum()


def draw_theta(rng, d, n):
    """(mu (n, d), s (n,)): a common mean shift N(0, 0.3^2) / sqrt d plus N(0, 0.05^2) per coordinate; log s ~ N(0, 0.2^2)."""
    m, ls = rng.normal(0, 0.3, n), rng.normal(0, 0.2, n)
    return m[:, None] / np.sqrt(d) + rng.normal(0, 0.05, (n, d)), np.exp(ls)


def T_exact(mu, s, U, e, return_se=False):
    """T = E[lam | lam > 0] at (mu, s), by importance sampling from the three event projections (y = U x ~ N(U mu, s^2 U U')), proposal sd max(s, 1.3),
    common normals e (n, 3). return_se: also its Monte Carlo se (delta method for the ratio, sd(w lam 1 - T w 1) / (sqrt n mean(w 1)))."""
    L = np.linalg.cholesky(U @ U.T + 1e-12 * np.eye(len(U)))
    sq = max(s, 1.3)
    y = U @ mu + sq * e @ L.T
    w = (sq / s) ** len(U) * np.exp(-0.5 * (e**2).sum(1) * (sq**2 / s**2 - 1))
    ex = (y - C0).max(1)
    hit = ex > 0
    T = (w * ex * hit).mean() / (w * hit).mean()
    if not return_se:
        return T
    return T, (w * hit * (ex - T)).std() / (np.sqrt(len(e)) * (w * hit).mean())


def inner_draw(r_in, mu_b, s_b, E, scans, oms, n0, ns, UB, k_jk=None):
    """One inner sample of N = n0 + sum ns points at (mu_b (d,), s_b) from the shared design. Returns T (2,), stratified noise var (2,),
    iid noise var (2,), k_eff (2,), mean weight, max weight; k_jk: also T_jk (2,), v_jk (2,) of the k_jk-group jackknife (lmpsens.nested)."""
    from lmpsens import importance as li
    places = []
    for V, loc, _ in scans:
        lb = loc + E * s_b * r_in.standard_normal(len(loc))
        places.append((V, V, np.ones(len(V)), (lb - V @ mu_b) / s_b, np.full(len(V), SC)))
    z, strat, lw = iis.shared_sample_z(r_in, n0, ns, np.eye(D), places, oms, NU)
    x, w = mu_b + s_b * z, np.exp(lw)
    lm = np.stack([lam(x, U) for U in UB], 1)
    t, v, k = lnest.strat_tail_mean(w[None], lm[None], np.zeros(2), strat)
    _, s2i, _ = li.weighted_tail_mean(w[:, None], lm, np.zeros(2))
    h = w[:, None] * (lm > 0)
    kk = np.where(k[0] > 0, h.sum(0) ** 2 / np.maximum((h**2).sum(0), 1e-300), 0)
    out = (t[0], v[0], s2i / len(w), kk, w.mean(), w.max())
    if k_jk:
        SP, SL, NX = lnest.group_tail_sums(w[None], lm[None], np.zeros(2), strat, k_jk)
        _, Tjk, vjk = lnest.jackknife_tail(SP, SL, NX)
        out += (Tjk[0], vjk[0])
    return out


def setup():
    """Event rows UB (2 buses, (3, d)), scans [(V, loc, names)] and pilot weights oms for the two buses."""
    E_ = np.eye(D)
    UB = [np.stack([np.ones(D) / np.sqrt(D), E_[0], (E_[4] - E_[5]) / np.sqrt(2)]), np.stack([(E_[1] - E_[2]) / np.sqrt(2), E_[3], E_[6]])]
    scans = []
    for U in UB:
        V, loc, nm = scan_dirs(U, D)
        ok = np.isfinite(loc)
        scans.append((V[ok], loc[ok], [n for n, f in zip(nm, ok) if f]))
    oms = [pilot_omega(np.random.default_rng([BASE, 22, j]), D, V, loc, UB[j]) for j, (V, loc, _) in enumerate(scans)]
    return UB, scans, oms


def noise_check(UB, scans, oms, E=1.0, R_=R, n_theta=8, n_seed=200, return_theta=False):
    """Direct test of the stratified inner noise estimate: at n_theta fixed theta (rng [BASE, 3]) repeat the inner sampling with n_seed seeds
    [BASE, 24, R_, i, m]; ratio = var over seeds of T / mean over seeds of the stratified noise var (1 if unbiased), also for the iid formula.
    Rows per (theta, bus); return_theta: also the thetas (mu (n_theta, D), s (n_theta,)), row theta = index into them."""
    n0, ns = iis.mix_bus_counts(R_, ALPHA, 2)
    mu, s = draw_theta(np.random.default_rng([BASE, 3]), D, n_theta)
    rows = []
    for i in range(n_theta):
        out = [inner_draw(np.random.default_rng([BASE, 24, R_, i, m]), mu[i], s[i], E, scans, oms, n0, ns, UB) for m in range(n_seed)]
        T, vS, vI = (np.array([o[q] for o in out]) for q in (0, 1, 2))
        for j in range(2):
            rows.append(dict(R=R_, E=E, theta=i, bus="AB"[j], n_seed=n_seed, var_T=T[:, j].var(ddof=1), noise_strat=vS[:, j].mean(),
                             noise_iid=vI[:, j].mean(), mean_T=T[:, j].mean(), se_T=T[:, j].std(ddof=1) / np.sqrt(n_seed)))
    return (pd.DataFrame(rows), mu, s) if return_theta else pd.DataFrame(rows)


def jackknife_check(UB, scans, oms, E=1.0, R_=R, n_theta=8, n_seed=200, k_jk=10, n_boot=2000):
    """Jackknife arm of noise_check, same thetas (rng [BASE, 3]) and seeds [BASE, 24, R_, i, m]. Per (theta, bus): var over seeds of T,
    mean k_jk-group jackknife noise variance v_jk, noise ratio var_T / mean v_jk, its bootstrap se over the seeds (n_boot resamples),
    mean T and mean T_jk minus T_exact (e = rng [BASE, 0], 400k draws). Seeds with NaN T_jk are dropped (n_ok)."""
    n0, ns = iis.mix_bus_counts(R_, ALPHA, 2)
    mu, s = draw_theta(np.random.default_rng([BASE, 3]), D, n_theta)
    e = np.random.default_rng([BASE, 0]).standard_normal((400_000, 3))
    rb = np.random.default_rng([BASE, 25, R_])
    rows = []
    for i in range(n_theta):
        out = [inner_draw(np.random.default_rng([BASE, 24, R_, i, m]), mu[i], s[i], E, scans, oms, n0, ns, UB, k_jk) for m in range(n_seed)]
        T, Tj, vj = (np.array([o[q] for o in out]) for q in (0, 6, 7))
        for j in range(2):
            ok = np.isfinite(Tj[:, j]) & np.isfinite(vj[:, j])
            t, tj, v = T[ok, j], Tj[ok, j], vj[ok, j]
            ix = rb.integers(0, len(t), (n_boot, len(t)))  # bootstrap of whole replications
            rb_ = t[ix].var(1, ddof=1) / v[ix].mean(1)
            te = T_exact(mu[i], s[i], UB[j], e)
            rows.append(dict(R=R_, theta=i, bus="AB"[j], n_seed=n_seed, n_ok=int(ok.sum()), var_T=t.var(ddof=1), noise_jk=v.mean(), ratio_jk=t.var(ddof=1) / v.mean(),
                             ratio_se=rb_.std(ddof=1), var_Tjk=tj.var(ddof=1), bias_T=t.mean() - te, bias_Tjk=tj.mean() - te, se_T=t.std(ddof=1) / np.sqrt(len(t)),
                             se_Tjk=tj.std(ddof=1) / np.sqrt(len(t))))
    return pd.DataFrame(rows)


def run_synthetic():
    UB, scans, oms = setup()
    rng0 = np.random.default_rng([BASE, 0])
    e = rng0.standard_normal((400_000, 3))
    mu_pop, s_pop = draw_theta(rng0, D, 2000)
    Tp = np.array([[T_exact(mu_pop[i], s_pop[i], U, e) for i in range(2000)] for U in UB])
    vex = Tp.var(1, ddof=1)
    relse = np.sqrt((scipy.stats.kurtosis(Tp, axis=1, fisher=False) - 1) / Tp.shape[1])  # relative se of the exact variance
    thetas = [draw_theta(np.random.default_rng([BASE, 1, rep]), D, B) for rep in range(REPS)]
    n0, ns = iis.mix_bus_counts(R, ALPHA, 2)
    rows = []
    for E in (0.0, 1.0):
        for rep in range(REPS):
            r_in = np.random.default_rng([BASE, 23, int(E), rep])
            mu, s = thetas[rep]
            T, vS, vI, K, wm, wx = [], [], [], [], [], []
            for b in range(B):
                t, v, vi, k, w_m, w_x = inner_draw(r_in, mu[b], s[b], E, scans, oms, n0, ns, UB)
                T.append(t), vS.append(v), vI.append(vi), K.append(k), wm.append(w_m), wx.append(w_x)
            T, vS, vI, K = map(np.array, (T, vS, vI, K))
            for j in range(2):
                ok = np.isfinite(T[:, j])
                vt = np.var(T[ok, j], ddof=1)
                rows.append(dict(E=E, bus="AB"[j], rep=rep, nested_var=vt, noise_strat=vS[ok, j].mean(), noise_iid=vI[ok, j].mean(), exact_var=vex[j], exact_relse=relse[j],
                                 dropped=int((~ok).sum()), keff_min=K[:, j].min(), keff_med=np.median(K[:, j]), mean_w=np.mean(wm), max_w=np.max(wx)))
    df = pd.DataFrame(rows)
    return df, [s_[2] for s_ in scans]


def run_texas(ref_tag="nested_all_T2", workers=4):
    from experiments import grid_cases as gc
    from lmpsens import importance as li
    import lmpsens.monitored as lmon
    case = "texas2k"
    if ref_tag != "nested_all_T2":  # experiments/plain_r1e4_check.py draws theta and c from nested_all_T2
        raise ValueError("the plain R=1e4 reference exists only for ref_tag nested_all_T2")
    spec = dict(gc.CASES[case], buses=BUSES)
    seed = spec["seed"]
    c, net, zone_all = gc.load_network(case)
    m, rc, ks, dirs = nest.band_setup(case, "skewt", c, zone_all)
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in BUSES])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", seed)
    pool = opool.make_pool(gc.pool_source(case), workers, pilot["lines"])
    res = ROOT / "results" / "texas2k_nested"
    thr = np.quantile(pd.read_parquet(res / ref_tag / "samples.parquet")[[f"lmp_{b}" for b in BUSES]].to_numpy(), 0.9, axis=0)
    plain = pd.read_parquet(res / "plain_r1e4_check" / "samples.parquet")
    P = mon.P if mon is not None else lmon.ptdf(net)
    groups = nest.nested_groups("all", pd.read_parquet(res / ref_tag / "delta.parquet").group.unique())
    th = zth.zone_theta(np.random.default_rng([seed, 11, nest.VARIANT_IDS.index("all")]), m, rc, groups, 100)
    rows, info = [], {}
    try:
        t0 = time.perf_counter()
        prop = iis.mix_bus_proposal(pool, m, P, pilot["lines"] or [], cols, thr, seed, ALPHA)
        info = dict(thr=thr.tolist(), n_scan=int(prop["n_scan"]), n_pilot=int(prop["n_pilot"]), t_prop=time.perf_counter() - t0,
                    K=[len(p_["names"]) for p_ in prop["props"]])
        for i in DRAWS:
            mi = zth.theta_corr(m, th, i)
            mod = zth.theta_model(mi, th, i)
            tab = cop.shape_table(mod[2], mod[3])
            pl = plain[plain.draw == i]
            Tp, s2p, _ = li.weighted_tail_mean(np.ones((len(pl), 1)), pl[["lmp0", "lmp1"]].to_numpy(), thr)
            for rep in range(TX_REPS):
                x, w, strat = iis.mix_bus_is_draw(np.random.default_rng([SEED_INNER, rep, i]), mod, mi, tab, R, prop, ALPHA)
                lmp, shed, _, _ = opool.solve_chunks(pool, iter(np.array_split(x, 8)), m["loaded"], cols, cols[0])
                T, vT, k = lnest.strat_tail_mean(w[None], lmp[None], thr, strat)
                h = w[:, None] * (lmp > thr)
                for j, b in enumerate(BUSES):
                    rows.append(dict(draw=i, rep=rep, bus=b, c=thr[j], T_is=T[0, j], se_is=np.sqrt(vT[0, j]), k=int(k[0, j]), keff=h[:, j].sum() ** 2 / max((h[:, j] ** 2).sum(), 1e-300),
                                     P_is=h[:, j].mean(), T_plain=Tp[j], se_plain=np.sqrt(s2p[j] / len(pl)), n_plain=len(pl), N_solves=len(w), max_w=w.max(), mean_w=w.mean()))
    finally:
        if pool is not None:
            pool.terminate()
    return pd.DataFrame(rows), info


def summary(out=OUT):
    L = ["# Inner importance sampling validation for T = E[lambda | lambda > c]", ""]
    sp, tp = out / "synthetic.parquet", out / "texas.parquet"
    if sp.exists():
        d = pd.read_parquet(sp)
        g = d.assign(r_s=(d.nested_var - d.noise_strat) / d.exact_var, r_i=(d.nested_var - d.noise_iid) / d.exact_var).groupby(["E", "bus"])
        t = g.agg(r_strat=("r_s", "mean"), r_rep_se=("r_s", lambda x: x.std(ddof=1) / np.sqrt(len(x))), r_iid=("r_i", "mean"),
                  exact_relse=("exact_relse", "first"), keff_min=("keff_min", "min"), keff_med=("keff_med", "median"),
                  max_w=("max_w", "max"), mean_w=("mean_w", "mean"), dropped=("dropped", "sum"), exact_var=("exact_var", "first")).reset_index()
        t["r_strat_se"] = t.r_strat * np.hypot(t.r_rep_se / t.r_strat, t.exact_relse)  # replicates and the exact variance are independent errors
        t["noise_share"] = (d.noise_strat / d.nested_var).groupby([d.E, d.bus]).mean().to_numpy()
        t = t.drop(columns=["r_rep_se"])
        L += ["## Synthetic nested run against the exact nested variance", "",
              f"Two-bus Gaussian, d = {D}, B = {B} draws, R = {R} (500 from p_b + 500 per bus, 1500 solves per draw), {REPS} replicates (seed {BASE}), alpha {ALPHA}, "
              f"t{NU:g} components at scale {SC:g}. Ratio = (nested var of T over draws - mean inner noise) / exact nested var; 1 means the inner noise is "
              "removed correctly. E = placement error in sd units. se = replicate scatter combined with the se of the exact variance "
              "(exact_relse = sqrt((kurtosis - 1) / 2000), 2000 draws). The four rows are not independent (E = 0 and 1 share the thetas, buses A and B share "
              "the draws, the exact variance is fixed per bus), so no pooled se is given. noise_share = mean inner noise / nested var: at R = 1000 the "
              "inner noise is only a small part of the nested variance, so this table is a weak test of the noise estimate; see the next table.", "",
              t.to_markdown(index=False, floatfmt=".3f"), ""]
    np_ = out / "noise_check.parquet"
    if np_.exists():
        n = pd.read_parquet(np_)
        n["r_strat"], n["r_iid"] = n.var_T / n.noise_strat, n.var_T / n.noise_iid
        g = n.groupby(["R", "bus"])
        t = g.agg(n_theta=("theta", "nunique"), n_seed=("n_seed", "first"), ratio_strat=("r_strat", "mean"),
                  se_theta=("r_strat", lambda x: x.std(ddof=1) / np.sqrt(len(x))), ratio_iid=("r_iid", "mean")).reset_index()
        t["se_seed"] = t.ratio_strat * np.sqrt(2 / (t.n_seed - 1) / t.n_theta)  # normal-theory se of a variance ratio, averaged over thetas
        L += ["## Direct check of the stratified noise estimate", "",
              "At fixed theta (E = 1) the inner sampling is repeated with many seeds. ratio = (variance over seeds of T) / (mean over seeds of the stratified noise "
              "variance); 1 if the estimate is unbiased. Mean over the thetas; se_theta = scatter of the per-theta ratios / sqrt(n_theta), se_seed = normal-theory "
              "se from the number of seeds (T is not normal, so it is indicative). R = 100 makes the noise large.", "",
              t.to_markdown(index=False, floatfmt=".3f"), ""]
    jp = out / "jackknife_check.parquet"
    if jp.exists():
        n = pd.read_parquet(jp)
        g = n.groupby(["R", "bus"])
        t = g.agg(n_theta=("theta", "nunique"), n_seed=("n_seed", "first"), n_ok_min=("n_ok", "min"), ratio_jk=("ratio_jk", "mean"),
                  se_boot=("ratio_se", lambda x: np.sqrt((x**2).sum()) / len(x)), se_theta=("ratio_jk", lambda x: x.std(ddof=1) / np.sqrt(len(x))),
                  bias_T=("bias_T", "mean"), bias_Tjk=("bias_Tjk", "mean"), se_bias_T=("se_T", lambda x: np.sqrt((x**2).sum()) / len(x)),
                  se_bias_Tjk=("se_Tjk", lambda x: np.sqrt((x**2).sum()) / len(x))).reset_index()
        L += ["## Jackknife noise estimate (10 groups) at fixed theta", "",
              "Same thetas (E = 1) and seeds as the direct check above. ratio_jk = (variance over seeds of the plain T) / (mean over seeds of the 10-group "
              "jackknife variance v_jk of lmpsens.nested.jackknife_tail); 1 if v_jk is unbiased for the noise variance of T. Mean over thetas; se_boot = "
              "bootstrap se over the seeds (whole replications) of each theta's ratio, combined over thetas (independent); se_theta = scatter of the per-theta "
              "ratios / sqrt(n_theta). bias = mean over seeds and thetas of (estimate - exact T) in the units of T (dimensionless Gaussian problem) "
              "(T_exact from 400k draws, its own error not included); T = plain ratio estimate, T_jk = jackknife-corrected; se_bias = sampling se over seeds.", "",
              t.to_markdown(index=False, floatfmt=".4f"), ""]
    if tp.exists():
        d = pd.read_parquet(tp)
        g = d.groupby(["draw", "bus"]).agg(c=("c", "first"), T_is=("T_is", "mean"), se_is=("se_is", lambda x: np.sqrt((x**2).sum()) / len(x)),
                                           rep_sd=("T_is", lambda x: x.std(ddof=1)), T_plain=("T_plain", "first"), se_plain=("se_plain", "first"),
                                           keff_min=("keff", "min"), keff_max=("keff", "max")).reset_index()
        g["z"] = (g.T_is - g.T_plain) / np.hypot(g.se_is, g.se_plain)
        L += ["## Texas draws 64 and 76 (variant all), IS against plain sampling", "",
              f"IS: {TX_REPS} replicates x N = {int(d.N_solves.iloc[0])} solves per draw (alpha {ALPHA}), seeds [{SEED_INNER}, rep, draw]; mean over replicates, se from the "
              f"stratified noise estimate / sqrt({TX_REPS}); rep_sd is the scatter of the replicate T (se of a single replicate). Plain: R = {int(d.n_plain.iloc[0])} per draw, "
              "delta-method se. z = (IS - plain) / sqrt(se_IS^2 + se_plain^2). T in $/MWh, c = 0.9 quantile of theta0.", "",
              g.to_markdown(index=False, floatfmt=".3g"), ""]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    return L


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--part", default="both", choices=["synthetic", "texas", "both", "jackknife"])
    ap.add_argument("--n-theta", type=int, default=8)
    ap.add_argument("--n-seed", type=int, default=200)
    ap.add_argument("--ref-tag", default="nested_all_T2", help="texas2k_nested run holding theta0 samples and delta groups; must be nested_all_T2 (plain_r1e4_check.py hard-codes it)")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if args.part in ("synthetic", "both"):
        t0 = time.perf_counter()
        df, comps = run_synthetic()
        df.to_parquet(OUT / "synthetic.parquet", index=False)
        UB, scans, oms = setup()
        pd.concat([noise_check(UB, scans, oms, R_=r_) for r_ in (R, 100)]).to_parquet(OUT / "noise_check.parquet", index=False)
        print(f"synthetic done {time.perf_counter() - t0:.0f} s; components {comps}", flush=True)
    if args.part == "jackknife":
        t0 = time.perf_counter()
        UB, scans, oms = setup()
        pd.concat([jackknife_check(UB, scans, oms, R_=r_, n_theta=args.n_theta, n_seed=args.n_seed) for r_ in (R, 100)]).to_parquet(OUT / "jackknife_check.parquet", index=False)
        print(f"jackknife done {time.perf_counter() - t0:.0f} s", flush=True)
        summary()
    if args.part in ("texas", "both"):
        t0 = time.perf_counter()
        df, info = run_texas(args.ref_tag, args.workers)
        df.to_parquet(OUT / "texas.parquet", index=False)
        print(f"texas done {time.perf_counter() - t0:.0f} s; {info}", flush=True)
    print("\n".join(summary()))


if __name__ == "__main__":
    main()
