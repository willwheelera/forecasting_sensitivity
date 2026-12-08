"""Discrete distributional sensitivity of 5-bus prices to the error family (Narayan and Xiu 2011).

Question: do two load-error distributions with the same mean, sd, skewness and excess kurtosis give
different tail price quantities? nu = Jones-Faddy skew-t; eta = Johnson SU and two-component Gaussian
mixtures matched to nu's four moments (lmpsens.matched). 1-D error at bus B (raw ISO forecast error,
actual - forecast, MW) on the 5-bus example; LMPs at all five buses are piecewise constant in it
(lmpsens.exact1d), so every quantity below is exact:
  E[lmp], P(lmp > c), E[(lmp - c)+], tail mean T_c = c + E[(lmp - c)+] / P(lmp > c) ($/MWh), P(shed).
Discrete DS_xi = |xi_nu - xi_eta| / d(nu, eta) per distance d in L1, Hellinger (sqrt(1 - BC)), sqrt(2 KL(eta||nu)),
sqrt(2 KL(nu||eta)) (Pinsker scale, comparable to L1; $/MWh per unit of d; P and shed in probability per unit of d).
The matched distributions share mean and sd, so the family difference is compared only with the shape error: the
parametric linear response of each quantity to a (1/nu, g) error of the size of the year-to-year tracking sd
sigma_Delta (NYISO and ERCOT shape tracking), and the reweighting estimator xi_eta ~ mean(w q(x)), x ~ nu, w = d eta / d nu (n = N_SAMPLES), plus the
reverse direction (x ~ eta, w = d nu / d eta), which needs the lighter-tailed distribution to
dominate and fails.

Writes results/pjm5_family/: dists.parquet, quantities.parquet, distances.parquet, ds.parquet,
parametric.parquet, sampling.parquet, summary.md.

Run:  uv run python experiments/pjm5_family.py
"""

import numpy as np
import pandas as pd
from scipy import optimize

from experiments import pjm5_models as pm
from lmpsens import matched
from lmpsens.distributions import SkewT
from lmpsens.exact1d import find_breakpoints

OUT = pm.results_dir("pjm5_family")
SEED = 20261203  # sampling check; moment-matching starts use seed 0 (deterministic optimum)
SIGMA = 80.0  # MW: sd of the load error at B, 25% of the 320 MW forecast; hypothetical, inflated so that the 6.7 sd shedding start (533.8 MW) is reachable
NU, G = 8.0, 0.05  # skew-t: mean tail index 8, tail indices 1/(1/8 -+ 0.025) = 10 (left), 6.7 (right): positive skew, moments to order 4 exist
MIX_WEIGHTS = (0.1, 0.2, 0.3)  # weight of mixture component 0; those with no matching solution are dropped
THRESH = pm.CASES[pm.CASE]["thresholds"]  # $/MWh
# one-year change sd sigma_Delta of the tracked skew-t shape (year row, pooled over zones; dimensionless), Delta for 1/nu and g:
# results/nyiso_shape_tracking/summary.md (0.0422, 0.0156) and results/ercot_shape_tracking/summary.md (0.0410, 0.0193)
SIGMA_DELTA = {"NYISO": (0.0422, 0.0156), "ERCOT": (0.0410, 0.0193)}
N_SAMPLES = 100_000
BUSES = "ABCDE"

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def price_map():
    """(PiecewiseConstant, OPF solves): LMPs at the five buses against the error at bus B."""
    net, count = pm.network(), [0]
    P = np.zeros(5)
    P[pm.PRICE_BUS] = 1.0

    def fn(x):
        count[0] += 1
        return net.solve(pm.FORECAST + P * x).lmp

    pc = find_breakpoints(fn, *pm.BP_RANGE, n_grid=2000)
    return pc, count[0]


def build_dists():
    """{name: distribution} nu, Johnson SU and the mixtures, all with mean 0, sd SIGMA."""
    nu = SkewT(0.0, SIGMA, NU, G)
    sk, ek = matched.skewt_std_moments(NU, G)
    out = {"skew-t": nu}
    a, b = matched.match_johnson_su(sk, ek)
    out["Johnson SU"] = matched.JohnsonSU(0.0, SIGMA, a, b)
    for w in MIX_WEIGHTS:
        r = matched.match_mixture(w, sk, ek)
        if r is not None:
            out[f"mixture w={w:g}"] = matched.GaussMixture(0.0, SIGMA, w, tuple(r[0]), tuple(r[1]))
    return out


def grid():
    """(x (n,) MW, dx (n,) MW): trapezoid nodes x = SIGMA sinh(s), dense near 0 and reaching 81000 sd."""
    s = np.linspace(-12, 12, 200001)
    x = SIGMA * np.sinh(s)
    return x, SIGMA * np.cosh(s) * (s[1] - s[0]) * np.where((np.arange(len(s)) == 0) | (np.arange(len(s)) == len(s) - 1), 0.5, 1.0)


def quad_moments(d, x, dx):
    """(mean, sd, skewness, excess kurtosis) of d by quadrature on the grid."""
    f = np.exp(d.logpdf(x)) * dx
    m = f @ x
    c = [f @ (x - m) ** k for k in (2, 3, 4)]
    return m, np.sqrt(c[0]), c[1] / c[0] ** 1.5, c[2] / c[0] ** 2 - 3


def distances(nu, eta, x, dx):
    """{L1, Hellinger, sqrt(2 KL(eta||nu)), sqrt(2 KL(nu||eta))} by quadrature (dimensionless; sqrt(2 KL) is the Pinsker scale)."""
    ln, le = nu.logpdf(x), eta.logpdf(x)
    fn, fe = np.exp(ln), np.exp(le)
    kl = lambda lp, lq, fp: np.sum(np.where(fp > 0, fp * (lp - lq), 0.0) * dx)
    return {"L1": np.sum(np.abs(fn - fe) * dx), "Hellinger": np.sqrt(max(1 - np.sum(np.exp(0.5 * (ln + le)) * dx), 0.0)),
            "sqrt(2KL(eta||nu))": np.sqrt(2 * kl(le, ln, fe)), "sqrt(2KL(nu||eta))": np.sqrt(2 * kl(ln, le, fn))}


def quantity_weights(levels):
    """[(name, (R, K) per-region value)]: the linear quantities q(level); T_c is built from excess and P."""
    out = [("E", levels)]
    for c in THRESH:
        out += [(f"P(>{c:g})", (levels > c).astype(float)), (f"excess>{c:g}", np.maximum(levels - c, 0.0))]
    shed = np.zeros_like(levels)
    shed[-1] = 1.0
    out.append(("P(shed)", shed))
    return out


def functionals(p, levels):
    """{(quantity): (K,) value} from region probs p (R,) (or (R, ...) gradients not supported): the linear ones and T_c."""
    res = {name: p @ q for name, q in quantity_weights(levels)}
    for c in THRESH:
        with np.errstate(invalid="ignore", divide="ignore"):
            res[f"T>{c:g}"] = c + res[f"excess>{c:g}"] / res[f"P(>{c:g})"]
    return res


def parametric(nu, pc):
    """Per quantity and bus: value, gradient w.r.t. the shape (1/nu, g) at fixed mean and sd, and the linear-response sd
    sqrt((d_inv_nu s_1)^2 + (d_g s_g)^2) for each (s_1, s_g) in SIGMA_DELTA (independent errors; $/MWh or probability).
    d/d(1/nu) = -nu^2 d/dnu, so a 1-sd move in 1/nu keeps nu valid."""
    G = nu.cdf_grad(pc.breakpoints)[:, 2:] * np.array([-nu.nu**2, 1.0])  # (J, 2) w.r.t. (1/nu, g)
    dp = np.diff(np.vstack([np.zeros(2), G, np.zeros(2)]), axis=0)  # (R, 2)
    val = functionals(pc.region_probs(nu), pc.levels)
    rows = []
    for name, q in quantity_weights(pc.levels):
        for k, b in enumerate(BUSES):
            rows.append((name, b, val[name][k], (dp.T @ q)[:, k]))
    for c in THRESH:
        ex, pp = val[f"excess>{c:g}"], val[f"P(>{c:g})"]
        dex, dpp = dp.T @ np.maximum(pc.levels - c, 0.0), dp.T @ (pc.levels > c).astype(float)
        with np.errstate(invalid="ignore", divide="ignore"):
            gT = (dex * pp - ex * dpp) / pp**2
        for k, b in enumerate(BUSES):
            rows.append((f"T>{c:g}", b, val[f"T>{c:g}"][k], gT[:, k]))
    return pd.DataFrame([dict(quantity=n, bus=b, value=v, d_inv_nu=g[0], d_g=g[1],
                              **{f"sd_{iso}": np.hypot(g[0] * s1, g[1] * sg) for iso, (s1, sg) in SIGMA_DELTA.items()})
                         for n, b, v, g in rows])


def samples_check(src, dst, pc, rng, label):
    """Estimate E_dst[q] from x ~ src with weights w = dst/src; rows per (bus, quantity): estimate, se, ESS."""
    x = src.sample(N_SAMPLES, rng)
    w = np.exp(dst.logpdf(x) - src.logpdf(x))
    ess = w.sum() ** 2 / np.sum(w**2)
    rows = []
    est = {}
    for name, q in quantity_weights(pc.levels):
        Y = q[np.searchsorted(pc.breakpoints, x)] * w[:, None]  # (n, K)
        est[name] = Y
    for k, b in enumerate(BUSES):
        for name, Y in est.items():
            rows.append(dict(direction=label, bus=b, quantity=name, est=Y[:, k].mean(),
                             se=Y[:, k].std(ddof=1) / np.sqrt(N_SAMPLES), ess=ess, mean_w=w.mean()))
        for c in THRESH:  # T = c + A / B: delta method
            A, Bp = est[f"excess>{c:g}"][:, k], est[f"P(>{c:g})"][:, k]
            if Bp.mean() > 0:
                T = c + A.mean() / Bp.mean()
                infl = (A - A.mean() / Bp.mean() * Bp) / Bp.mean()
                rows.append(dict(direction=label, bus=b, quantity=f"T>{c:g}", est=T,
                                 se=infl.std(ddof=1) / np.sqrt(N_SAMPLES), ess=ess, mean_w=w.mean()))
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pc, solves = price_map()
    dists = build_dists()
    nu = dists["skew-t"]
    x, dx = grid()
    qs = {"99%": 0.99, "99.9%": 0.999}
    qx = {k: optimize.brentq(lambda t: float(nu.cdf(t)[0]) - v, 0, 1e5, xtol=1e-10) for k, v in qs.items()}

    mom = []
    for n, d in dists.items():
        m = quad_moments(d, x, dx)
        mom.append(dict(dist=n, mean=m[0], sd=m[1], skew=m[2], exkurt=m[3]))
    mom = pd.DataFrame(mom)
    err = (mom[["mean", "sd", "skew", "exkurt"]].to_numpy() - mom.iloc[0][["mean", "sd", "skew", "exkurt"]].to_numpy().astype(float)
           ) / np.array([SIGMA, SIGMA, 1, 1])
    assert np.abs(err).max() < 1e-6, err
    mom["max_dev_from_nu"] = np.abs(err).max(1)
    mom.to_parquet(OUT / "dists.parquet")

    qrows, drows, dsrows = [], [], []
    for n, d in dists.items():
        val = functionals(pc.region_probs(d), pc.levels)
        for name, v in val.items():
            qrows += [dict(dist=n, bus=b, quantity=name, value=v[k]) for k, b in enumerate(BUSES)]
        for qn, qv in qx.items():
            qrows.append(dict(dist=n, bus="err", quantity=f"P(err>{qv:.1f} MW, nu {qn} quantile)", value=float(1 - d.cdf(np.asarray([qv]))[0])))
    Q = pd.DataFrame(qrows)
    Q.to_parquet(OUT / "quantities.parquet")

    par = parametric(nu, pc)
    par.to_parquet(OUT / "parametric.parquet")
    for n, d in dists.items():
        if n == "skew-t":
            continue
        for dn, dv in distances(nu, d, x, dx).items():
            drows.append(dict(eta=n, distance=dn, d=dv))
    D = pd.DataFrame(drows)
    D.to_parquet(OUT / "distances.parquet")
    piv = Q.pivot_table(index=["bus", "quantity"], columns="dist", values="value", sort=False)
    for n in dists:
        if n == "skew-t":
            continue
        for _, r in D[D.eta == n].iterrows():
            for (b, qn), row in piv.iterrows():
                dl = abs(row["skew-t"] - row[n])
                dsrows.append(dict(eta=n, distance=r.distance, bus=b, quantity=qn, xi_nu=row["skew-t"], xi_eta=row[n],
                                   delta=dl, DS=dl / r.d))
    DS = pd.DataFrame(dsrows)
    DS.to_parquet(OUT / "ds.parquet")

    srows = []
    for i, (n, d) in enumerate(dists.items()):
        if n == "skew-t":
            continue
        for lab, a, b in (("nu->eta", nu, d), ("eta->nu", d, nu)):
            for r in samples_check(a, b, pc, np.random.default_rng([SEED, i, lab == "nu->eta"]), lab):
                srows.append(dict(eta=n, **r))
    S = pd.DataFrame(srows)
    S.to_parquet(OUT / "sampling.parquet")

    write_summary(pc, solves, mom, qx, Q, D, DS, par, S, nu)


def fmt(v, nd=4):
    return f"{v:.{nd}g}"


def write_summary(pc, solves, mom, qx, Q, D, DS, par, S, nu):
    B = BUSES[pm.PRICE_BUS]
    report("# 5-bus example: discrete distributional sensitivity to the error family\n")
    report(f"1-D load error at bus {B} (raw ISO forecast error, actual - forecast, MW), mean 0, sd {SIGMA:g} MW "
           f"(25% of the 320 MW forecast; the 5-bus example's 10% would never reach the shedding region at +{pc.breakpoints[-1]:.1f} MW). "
           f"nu = skew-t with nu = {NU:g}, g = {G:g} (tail indices 10 left, 6.7 right). Exact expectations from "
           f"{len(pc.breakpoints)} breakpoints of the five-bus LMP map ({solves} OPF solves, all spent finding them). "
           f"Seeds: sampling default_rng([{SEED}, i, direction]); moment matching deterministic (seed 0).\n")
    report(f"Breakpoint search range ({pm.BP_RANGE[0]:g}, {pm.BP_RANGE[1]:g}) MW: skew-t cdf at {pm.BP_RANGE[0]:g} MW = {float(nu.cdf(np.array([pm.BP_RANGE[0]]))[0]):.3g} "
           f"(mass below the range), survival at {pm.BP_RANGE[1]:g} MW = {float(1 - nu.cdf(np.array([pm.BP_RANGE[1]]))[0]):.3g}.\n")
    report("Breakpoints (MW): " + ", ".join(f"{b:.1f}" for b in pc.breakpoints))
    report(f"Levels at bus {B} ($/MWh): " + ", ".join(f"{v:.2f}" for v in pc.levels[:, pm.PRICE_BUS]) + "\n")
    report("## Matched distributions (moments by quadrature of the densities)\n")
    report("| distribution | mean (MW) | sd (MW) | skewness | excess kurtosis | max standardised deviation from skew-t |")
    report("|---|---|---|---|---|---|")
    for _, r in mom.iterrows():
        report(f"| {r['dist']} | {r['mean']:.3g} | {r['sd']:.6f} | {r['skew']:.6f} | {r['exkurt']:.6f} | {r.max_dev_from_nu:.1e} |")
    report("\nTail of the error, P(err > q), q = skew-t quantile:\n")
    tail = Q[Q.bus == "err"].pivot_table(index="quantity", columns="dist", values="value", sort=False)
    report(tail.to_markdown(floatfmt=".4g"))
    names = list(Q.dist.unique())
    for b in (B, "C", "D"):
        report(f"\n## Exact quantities at bus {b} ($/MWh; P in probability)\n")
        t = Q[Q.bus == b].pivot_table(index="quantity", columns="dist", values="value", sort=False)[names]
        report(t.to_markdown(floatfmt=".5g"))
    report("\n## Distances d(skew-t, eta)\n")
    report(D.pivot_table(index="eta", columns="distance", values="d", sort=False).to_markdown(floatfmt=".4g"))
    for dn in ("L1", "Hellinger", "sqrt(2KL(eta||nu))", "sqrt(2KL(nu||eta))"):
        report(f"\n## DS = |xi_nu - xi_eta| / d, d = {dn}, bus {B} (units of quantity per unit of d; quantities with xi_nu = xi_eta for every eta omitted)\n")
        t = DS[(DS.bus == B) & (DS.distance == dn)].pivot_table(index="quantity", columns="eta", values="DS", sort=False)
        report(t[(t.fillna(0) != 0).any(axis=1)].to_markdown(floatfmt=".4g"))
    report(f"\n## Shape error against family difference, bus {B}\n")
    report("The matched distributions share mean and sd, so the comparison is with the shape error only. Scale: the year-to-year tracking sd "
           "sigma_Delta of the skew-t shape (one-year change sd, year row, pooled over zones; dimensionless), "
           + "; ".join(f"{iso} sigma_Delta(1/nu) = {a}, sigma_Delta(g) = {b} (results/{iso.lower()}_shape_tracking/summary.md)" for iso, (a, b) in SIGMA_DELTA.items())
           + f". Parameters moved by their own sigma_Delta at fixed mean and sd, in 1/nu (not nu), at nu = {NU:g}, g = {G:g}. "
           "'sd NYISO' and 'sd ERCOT' = sqrt((dQ/d(1/nu) sigma_Delta(1/nu))^2 + (dQ/dg sigma_Delta(g))^2), the linear-response sd of the quantity "
           "(raw ISO forecast error model, $/MWh for E, excess, T; probability for P and P(shed)). Compared with the family difference 'family diff' = |xi_nu - xi_eta| (same units) for each matched eta.\n")
    pb = par[par.bus == B].set_index("quantity")
    dl = DS[(DS.bus == B) & (DS.distance == "L1")].pivot_table(index="quantity", columns="eta", values="delta", sort=False)
    t = pb[["value", "d_inv_nu", "d_g", "sd_NYISO", "sd_ERCOT"]].join(dl).rename(columns=lambda c: f"family diff {c}" if c in dl.columns else c)
    report(t.to_markdown(floatfmt=".4g"))
    report(f"\n## Reweighting check, n = {N_SAMPLES} samples, bus {B}\n")
    report("est = weighted mean, se = sample se of w q (delta method for T); dev = (est - exact)/se. 'nu->eta' draws from the skew-t "
           "(heavier tail) and reweights to eta; 'eta->nu' draws from eta and fails because d nu / d eta is unbounded.\n")
    ex = Q[Q.bus == B].set_index(["dist", "quantity"]).value
    S2 = S[S.bus == B].copy()
    S2["exact"] = [ex[(e if d == "nu->eta" else "skew-t", q)] for e, d, q in zip(S2.eta, S2.direction, S2.quantity)]
    S2["dev"] = (S2.est - S2.exact) / S2.se
    report("| eta | direction | quantity | exact | est | se | dev | ESS | mean w |")
    report("|---|---|---|---|---|---|---|---|---|")
    for _, r in S2.iterrows():
        if r.quantity in ("E", "P(>100)", "excess>100", "T>100", "P(shed)", "T>50"):
            report(f"| {r.eta} | {r.direction} | {r.quantity} | {r.exact:.5g} | {r.est:.5g} | {r.se:.2g} | {r.dev:.2f} | {r.ess:.0f} | {r.mean_w:.4f} |")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
