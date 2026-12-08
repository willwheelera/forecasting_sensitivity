"""Corrections of the inner-noise bias of tail statistics of V_d (battery payoff, $/day per MWh, floor 32) over outer draws d.
Each V_d is a mean over R inner samples with se_d; the noise widens the histogram of V_d, which biases P(V > 60) and q95(V)
(E[V] is unbiased). Weighted estimators as in outer_strata.boot_stratified (weights W_h / n_h, lmpsens.outer_is.targets).
Methods:
  Richardson in 1/R: T(R/2) = mean of the statistic over the two half-sample V_d; corrected 2 T(R) - T(R/2).
  SIMEX with the known se_d: T(k) for added N(0, k se_d^2), k in KS; quadratic fit in k through k = 0 and KS, evaluated at k = -1.
    P(V > c) at k uses the exact noise average sum_d w_d Phi((V_d - c) / (sqrt(k) se_d)) (the limit of infinitely many replicates);
    q95 at k averages the weighted quantile over M noise replicates (common random numbers across k).
Validation: (1) synthetic, known truth: V = 32 + A (exp(sig g) - exp(sig g_f))_+, g = rho s + sqrt(1 - rho^2) e ~ N(0, 1), s stratified in
K = 4 equal-probability strata, n_h = NH; inner samples x_dr with mean V_d and three noise shapes (gauss, cpois, spiky; see inner_samples);
(2) the 200 stored draws with 1000 inner samples (outer_sizing.load_inner), disjoint subsets of R = 100, 250 against R = 1000;
(3) SIMEX on the production table strata_K4_R100.parquet with bootstrap se within strata.
    uv run python experiments/noise_correction.py [--small]
Seeds: default_rng([SEED, 70, R, kind]) synthetic, [SEED, 71] SIMEX noise, [SEED, 72] stored-sample subsets, [SEED, 73] production
bootstrap; SEED = 20263000. Writes results/ny_nested/outer_is/noise_correction.md and noise_correction.parquet (synthetic replicates)."""
import argparse
import pathlib
import time

import numpy as np
import pandas as pd
from scipy import stats

from lmpsens import outer_is as oi

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results/ny_nested/outer_is"
SEED = 20263000
LEVEL, Q = 60.0, 0.95
KS = np.array([0.5, 1.0, 1.5, 2.0])
NH = np.array([318, 551, 810, 1421])
W4 = np.full(4, 0.25)
# synthetic truth: E[V] 45.9, P(V > 60) 0.18, q95 105 (sigma_dist 28.4; sd 18 cannot be matched together with these in this family)
TRUTH = dict(gf=0.30883, sig=0.43202, A=81.792, rho=0.8)
KINDS = ("gauss", "cpois", "spiky")


def wquantile_rows(v, w, q):
    """Weighted quantile (M,) of each row of v (M, n), weights w (n,) normalized; Hazen rule as lmpsens.outer_is.wquantile."""
    o = np.argsort(v, axis=-1)
    wo = w[o]
    cw = np.cumsum(wo, axis=-1) - 0.5 * wo
    vo = np.take_along_axis(v, o, -1)
    i = np.clip(np.sum(cw < q, axis=-1), 1, v.shape[-1] - 1)  # cw[i-1] < q <= cw[i]
    r = np.arange(len(v))
    a, b = cw[r, i - 1], cw[r, i]
    t = np.clip((q - a) / (b - a), 0, 1)
    return vo[r, i - 1] + t * (vo[r, i] - vo[r, i - 1])


def tail_stats(v, w):
    """(M, 2) of P(V > LEVEL) and q95 for rows of v (M, n) or v (n,) -> (1, 2)."""
    v = np.atleast_2d(v)
    return np.stack([(v > LEVEL).astype(float) @ w, wquantile_rows(v, w, Q)], -1)


def richardson(v, va, vb, w):
    """Corrected (2,) = 2 T(R) - T(R/2), T(R/2) = mean of T over the half-sample V_d va, vb (n,); returns (corrected, T(R/2))."""
    th = tail_stats(np.stack([va, vb]), w).mean(0)
    return 2 * tail_stats(v, w)[0] - th, th


def simex_curve(v, se, w, eps):
    """T(k) (len(KS) + 1, 2) at k = 0, KS: P exact over the noise, q95 averaged over the M replicates eps (M, n) ~ N(0, 1)."""
    out = [tail_stats(v, w)[0]]
    for k in KS:
        s = np.sqrt(k) * se
        with np.errstate(divide="ignore", invalid="ignore"):
            p = np.where(s > 0, stats.norm.sf((LEVEL - v) / s), (v > LEVEL).astype(float))
        out.append([p @ w, wquantile_rows(v + s * eps, w, Q).mean()])
    return np.array(out)


def simex(v, se, w, eps):
    """SIMEX corrected (2,): quadratic least-squares fit of T(k) on k in [0, KS], evaluated at k = -1."""
    k = np.concatenate([[0.0], KS])
    c = np.polyfit(k, simex_curve(v, se, w, eps), 2)  # (3, 2)
    return c[0] - c[1] + c[2]


# ---------- synthetic ----------
def truth(gf, sig, A, **_):
    """Exact E[V], sigma_dist, P(V > LEVEL), q95 of V = 32 + A (exp(sig g) - exp(sig gf))_+, g ~ N(0, 1)."""
    c, N = np.exp(sig * gf), stats.norm
    m1 = np.exp(sig**2 / 2) * N.cdf(sig - gf) - c * N.sf(gf)
    m2 = np.exp(2 * sig**2) * N.cdf(2 * sig - gf) - 2 * c * np.exp(sig**2 / 2) * N.cdf(sig - gf) + c**2 * N.sf(gf)
    return np.array([32 + A * m1, A * np.sqrt(m2 - m1**2), N.sf(np.log((LEVEL - 32) / A + c) / sig), 32 + A * (np.exp(sig * N.ppf(Q)) - c)])


def synth_draws(rng, nh, gf, sig, A, rho):
    """True V (n,) and stratum h (n,): s by inverse CDF within K equal-probability strata, g = rho s + sqrt(1 - rho^2) e."""
    K = len(nh)
    h = np.repeat(np.arange(K), nh)
    s = stats.norm.ppf((h + rng.random(len(h))) / K)
    g = rho * s + np.sqrt(1 - rho**2) * rng.standard_normal(len(h))
    return 32 + A * np.maximum(np.exp(sig * g) - np.exp(sig * gf), 0), h


def noise_sd100(V):
    """sd of V_hat at R = 100 (n,): 0.24 (V - 32) + 1.8 above the floor (2.5 at V = 35, 17 at V = 95), 0 at the floor."""
    return np.where(V > 32, 0.24 * (V - 32) + 1.8, 0.0)


def inner_samples(rng, V, R, kind, pi=0.02, J=8000.0, phi=0.8):
    """Inner samples x (n, R) with mean V (n,). gauss: V + 10 sd100 N(0,1). cpois: V + 10 sd100 (B E - pi) / sqrt(2 pi - pi^2),
    B ~ Bern(pi), E ~ Exp(1) (same variance, skewed, ~2 events at R = 100). spiky (production-like): 32 + (1 - phi)(V - 32)
    + 5 sd100 N(0,1) + J B', B' ~ Bern(phi (V - 32) / J): one spike at R = 100 adds J / 100 = 80, as in the production table."""
    n = len(V)
    s1 = 10 * noise_sd100(V)[:, None]
    if kind == "gauss":
        return V[:, None] + s1 * rng.standard_normal((n, R))
    if kind == "cpois":
        y = (rng.random((n, R)) < pi) * rng.exponential(1.0, (n, R))
        return V[:, None] + s1 * (y - pi) / np.sqrt(2 * pi - pi**2)
    m = V[:, None] - 32
    return 32 + (1 - phi) * m + 0.5 * s1 * rng.standard_normal((n, R)) + J * (rng.random((n, R)) < phi * m / J)


def estimates(x, w, eps):
    """dict method -> (2,) [P(V > LEVEL), q95] from inner samples x (n, R) (R even) and weights w (n,); plus E[V], sigma_dist."""
    R = x.shape[1]
    v, se = x.mean(1), x.std(1) / np.sqrt(R)  # se as the bootstrap se (ddof 0)
    va, vb = x[:, : R // 2].mean(1), x[:, R // 2:].mean(1)
    rich, half = richardson(v, va, vb, w)
    t = oi.targets(v, se, w, LEVEL, Q)
    return dict(none=tail_stats(v, w)[0], half=half, richardson=rich, simex=simex(v, se, w, eps)), (t[0], np.sqrt(max(t[1], 0)))


def run_synth(nrep, M, Rs=(100, 300), kinds=KINDS):
    """Tidy DataFrame of replicate estimates (kind, R, rep, method, P, q95, EV, sigma)."""
    rows = []
    w = (W4 / NH)[np.repeat(np.arange(4), NH)]
    for kind in kinds:
        for R in Rs:
            rng = np.random.default_rng([SEED, 70, R, KINDS.index(kind)])
            for r in range(nrep):
                V, _ = synth_draws(rng, NH, **TRUTH)
                est, (ev, sd) = estimates(inner_samples(rng, V, R, kind), w, rng.standard_normal((M, len(V))))
                rows += [dict(kind=kind, R=R, rep=r, method=m, P=e[0], q95=e[1], EV=ev, sigma=sd) for m, e in est.items()]
    return pd.DataFrame(rows)


def summarize_synth(df):
    """Bias +- se (over replicates) and sd per (kind, R, method) against the exact truth."""
    tr = truth(**TRUTH)
    g = df.groupby(["kind", "R", "method"], sort=False)
    out = g[["P", "q95", "EV", "sigma"]].agg(["mean", "std", "count"])
    res = pd.DataFrame(index=out.index)
    for c, t in zip(["EV", "sigma", "P", "q95"], tr):
        res[f"{c}_bias"] = out[(c, "mean")] - t
        res[f"{c}_se"] = out[(c, "std")] / np.sqrt(out[(c, "count")])
        res[f"{c}_sd"] = out[(c, "std")]
    return res.reset_index()


# ---------- stored inner samples ----------
def subset_halves(lmp, R, c0, rng, nb=200):
    """V, se, Va, Vb (nsub, B) on nsub = 1000 // R disjoint random subsets of each draw's samples lmp (B, 1000) ($/MWh);
    Va, Vb on the two halves of each subset; se = sd of nb multinomial resamples (as outer_is.run_method)."""
    from experiments import battery_threshold as bt
    B, nsub = len(lmp), 1000 // R
    V, S, Va, Vb = (np.empty((nsub, B)) for _ in range(4))
    c, h = np.array([c0]), R // 2
    for d in range(B):
        sub = lmp[d, rng.permutation(1000)[: nsub * R]].reshape(nsub, R)
        for j in range(nsub):
            cnt = rng.multinomial(R, np.full(R, 1 / R), size=nb).astype(float)
            V[j, d] = bt.revenue_curve(sub[j], np.ones(R), c)[0]
            S[j, d] = bt.revenue_curve(sub[j], np.ones(R), c, counts=cnt)[:, 0].std(ddof=1)
            Va[j, d] = bt.revenue_curve(sub[j, :h], np.ones(h), c)[0]
            Vb[j, d] = bt.revenue_curve(sub[j, h:], np.ones(h), c)[0]
    return V, S, Va, Vb


def run_stored(M, rng):
    """Rows (R, subset, method, P, q95) for R = 100, 250, 1000 on the 200 stored draws (equal weights)."""
    from experiments import outer_sizing as osz
    lmp, c0, _ = osz.load_inner()
    w = np.full(len(lmp), 1 / len(lmp))
    rows = []
    for R in (1000, 250, 100):
        V, S, Va, Vb = subset_halves(lmp, R, c0, rng)
        for j in range(len(V)):
            eps = rng.standard_normal((M, len(w)))
            est = dict(none=tail_stats(V[j], w)[0], richardson=richardson(V[j], Va[j], Vb[j], w)[0], simex=simex(V[j], S[j], w, eps))
            rows += [dict(R=R, subset=j, method=m, P=e[0], q95=e[1]) for m, e in est.items()]
    return pd.DataFrame(rows)


# ---------- production ----------
def boot_simex(v, se, h, W, rng, nboot, M):
    """(est (2, 2), se (2, 2)) rows [uncorrected, SIMEX] x [P, q95], bootstrap within strata as outer_strata.boot_stratified;
    the SIMEX noise eps (M, n) is redrawn per resample."""
    nh = np.bincount(h)
    w = (W / nh)[h]
    f = lambda i, e: np.stack([tail_stats(v[i], w[i])[0], simex(v[i], se[i], w[i], e)])  # noqa: E731
    est = f(np.arange(len(v)), rng.standard_normal((M, len(v))))
    pools = [np.flatnonzero(h == j) for j in range(len(nh))]
    b = np.array([f(np.concatenate([p[rng.integers(0, len(p), len(p))] for p in pools]), rng.standard_normal((M, len(v)))) for _ in range(nboot)])
    return est, b.std(0, ddof=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    a = ap.parse_args()
    nrep, M, nboot = (20, 20, 50) if a.small else (300, 50, 500)
    t0 = time.perf_counter()
    df = run_synth(nrep, M)
    sm = summarize_synth(df)
    t1 = time.perf_counter()
    st = run_stored(M, np.random.default_rng([SEED, 72]))
    t2 = time.perf_counter()
    tab = pd.read_parquet(OUT / "strata_K4_R100.parquet", columns=["stratum", "V", "V_se"])
    pe, ps = boot_simex(tab.V.to_numpy(), tab.V_se.to_numpy(), tab.stratum.to_numpy(), W4, np.random.default_rng([SEED, 73]), nboot, M)
    t3 = time.perf_counter()
    tr = truth(**TRUTH)
    pr = lambda r, c: f"{r[c + '_bias']:+.4g} +- {r[c + '_se']:.2g} (sd {r[c + '_sd']:.3g})"  # noqa: E731
    L = ["# Inner-noise corrections of P(V > 60) and q95(V) (V in $/day per MWh)", "",
         "Offline, no OPF solves. Weighted estimators of outer_strata.boot_stratified (weights W_h / n_h). Richardson: 2 T(R) - T(R/2), "
         f"T(R/2) = mean over the two half-sample V_d. SIMEX: added N(0, k se_d^2), k in {KS.tolist()}, quadratic in k through k = 0, evaluated at k = -1; "
         f"P exact over the added noise, q95 averaged over M = {M} replicates. Seeds [{SEED}, 70, R, kind] synthetic, [{SEED}, 72] stored subsets, [{SEED}, 73] production.", "",
         "## 1. Synthetic, known truth", "",
         f"V = 32 + A (exp(sig g) - exp(sig g_f))_+, {TRUTH}; truth E[V] {tr[0]:.2f}, sigma_dist {tr[1]:.2f}, P(V>60) {tr[2]:.4f}, q95 {tr[3]:.2f}, "
         f"floor mass {stats.norm.cdf(TRUTH['gf']):.3f}. K = 4, n_h = {NH.tolist()}, {nrep} replicates per setting. Noise sd at R = 100: "
         "0.24 (V - 32) + 1.8 (gauss, cpois); spiky: Bernoulli spikes of 80 at R = 100 carrying 80% of V - 32 (see inner_samples). "
         "Entries: bias +- se over replicates (sd over replicates).", "",
         "| noise | R | method | P(V>60) bias | q95 bias | E[V] bias |", "|---|---|---|---|---|---|"]
    L += [f"| {r.kind} | {r.R} | {r.method} | {pr(r, 'P')} | {pr(r, 'q95')} | {r.EV_bias:+.3f} +- {r.EV_se:.2g} |" for _, r in sm.iterrows()]
    sg = st.groupby(["R", "method"], sort=False)[["P", "q95"]].agg(["mean", "std", "count"])
    L += ["", "## 2. Stored inner samples (200 draws of nested_all_T_corr3 and _s2, equal weights)", "",
          "1000 // R disjoint random subsets per draw; entries mean +- se over subsets (inner noise only; the draws are shared, "
          "so the sampling se of the 200 draws, about 0.03 in P, is common to all rows).", "",
          "| R | subsets | method | P(V>60) | q95 |", "|---|---|---|---|---|"]
    for (R, m), r in sg.iterrows():
        n = r[("P", "count")]
        se = lambda c: r[(c, "std")] / np.sqrt(n) if n > 1 else np.nan  # noqa: E731
        L.append(f"| {R} | {int(n)} | {m} | {r[('P', 'mean')]:.4f} +- {se('P'):.2g} | {r[('q95', 'mean')]:.2f} +- {se('q95'):.2g} |")
    row = [x.strip() for x in next(l for l in (OUT / "strata_K4_R100.md").read_text().splitlines() if l.startswith("| plain reference")).split("|")[1:-1]]
    ref = f"{row[5]} | {row[6]}"  # P(V>60) and q95 cells of the plain reference row (column order of outer_strata.prod)
    L += ["", f"## 3. Production run strata_K4_R100 ({len(tab)} draws, R = 100, {100 * len(tab)} OPF solves)", "",
          f"Bootstrap within strata ({nboot}); SIMEX noise redrawn per resample.", "",
          "| method | P(V>60) | q95 |", "|---|---|---|",
          f"| uncorrected | {pe[0, 0]:.4f} +- {ps[0, 0]:.2g} | {pe[0, 1]:.2f} +- {ps[0, 1]:.2g} |",
          f"| SIMEX | {pe[1, 0]:.4f} +- {ps[1, 0]:.2g} | {pe[1, 1]:.2f} +- {ps[1, 1]:.2g} |",
          f"| plain reference R = 250 (strata_K4_R100.md) | {ref} |", "",
          f"Wall time: synthetic {t1 - t0:.0f} s, stored {t2 - t1:.0f} s, production {t3 - t2:.0f} s."]
    if not a.small:
        df.to_parquet(OUT / "noise_correction.parquet")
        st.to_parquet(OUT / "noise_correction_stored.parquet")
        (OUT / "noise_correction.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
