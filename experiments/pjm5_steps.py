"""Change of each price statistic for a typical one-year change of each error-model parameter, PJM 5-bus.

Change = sensitivity x step. Step = sigma_D, the sd of a parameter's change from one year to the
next in the NYISO day-ahead load errors (results/nyiso_params/step_sizes.parquet; whole day,
month level, pooled over zones), translated to the model:
  bias_X    b-step (bias / sd) x the model's error sd at bus X (MW); alternative basis: the
            b-step as % of load (pct_load) x the bus load
  bias_all  the same b-step at every uncertain bus at once
  log_s     all error sds scaled by exp(step); fixed rho and nu
  rho       absolute change of the equicorrelation
  inv_nu    absolute change of 1/nu, kurtosis-based sigma_D (the maximum-likelihood one is only an
            upper bound at season level)
The skew has no step yet and is left out.

Statistics at every bus X (all five, LMP_X): E[LMP_X], P(LMP_X > c), E[(LMP_X - c)+], c in the
pjm5_risk thresholds. Every statistic is sum_j w(lam_j) P(R_j), a weighted sum over the price
regions R_j, so its value and derivatives come from the region moments int_{R_j} p [1, score]:
  2-D  exact: polar quadrature over each region polygon (lmpsens.regions.region_moments), se 0
  3-D  spherical-radial: RAY_REPS scrambles of 2^RAY_LOG2N randomised-QMC directions, one region at
       a time (lmpsens.regions.ray_integrals), the forecast region as the complement; se from the
       scrambles. Same settings as experiments/pjm5_flux.py and pjm5_risk.py's references.
Regions are found once per dimension (lmpsens.regions.explore, as pjm5_flux); those are all the OPF
solves. Models: Gaussian and t4 (Gaussian copula) at each rho. The t4's 1/nu tangent is the nu
tangent times -nu^2. For the Gaussian, d/d(1/nu) at 1/nu = 0 is taken from the t copula at
nu = NU_GAUSS (1/nu = 1e-4), checked in 2-D against a Richardson-extrapolated finite difference of
exact values between the Gaussian and t copulas at 1/nu = 0.01 and 0.005.

Bus B is also estimated by pjm5_risk's latent Burr sampler (saved blocks, run pjm5_risk first). In
3-D each (statistic, parameter) at bus B uses whichever of the two has the smaller se; both are
checked against each other.

Writes results/pjm5_steps/:
  steps.parquet  one row per (dim, family, rho, bus, stat, c, param, basis): value (base), value_se,
                 step, step_MW, sensitivity, se, change, change_se, method, solves, n
  summary.md

Run:  uv run python experiments/pjm5_steps.py [--reps 16]
"""

import argparse
import time

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import qmc

from experiments import pjm5_flux as fx
from experiments import pjm5_models as pm
from experiments import pjm5_risk as pr
from experiments.pjm5_models import FORECAST, NU, PRICE_BUS, RHOS
from lmpsens import regions
from lmpsens.dcopf import PJM5_BUSES
from lmpsens.distributions import GaussianCopulaT

OUT = pm.results_dir("pjm5_steps")
STEP_FILE = pm.results_dir("nyiso_params") / "step_sizes.parquet"
SEED = 20261111
DIMS = (2, 3)
NU_GAUSS = 1e4  # t copula standing in for the Gaussian limit in the 1/nu tangent (1/nu = 1e-4)
FD_INV_NU = (0.01, 0.005)  # 2-D finite-difference check of the Gaussian's d/d(1/nu)
THRESHOLDS = pr.THRESHOLDS
FAMILIES = ("Gaussian", f"t{NU:g}")

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def step_sizes():
    """{name: (sigma_D, se)} and the bias step as % of load, from the NYISO month-level pooled rows."""
    st = pd.read_parquet(STEP_FILE)
    st = st[(st.grouping == "month") & (st.block == "all") & (st.unit == "pooled")].set_index("parameter")
    out = {k: (st.loc[p, "sigma"], st.loc[p, "se"]) for k, p in
           [("b", "b"), ("log_s", "log_s"), ("rho", "rho"), ("inv_nu", "inv_nu_k")]}
    out["b_pct"] = (st.loc["b", "pct_load"], st.loc["b", "pct_se"])
    out["nu0"] = (st.loc["inv_nu_k", "nu0"], st.loc["inv_nu_k", "nu_lo"])
    return out


def model_set(dim):
    """[(family, rho, dist, tangents, names, nu_dist, nu_tangents)]: tangents in (bias..., log_s, rho[, inv_nu]);
    for the Gaussian, a separate t copula at NU_GAUSS carries the 1/nu tangent (nu_dist None for the t)."""
    P, std, _ = fx.setup(dim)
    out = []
    for fam, rho, build, th0, names, _ in fx.models(dim, std):
        if fam not in FAMILIES:
            continue
        tan = fx.tangents(dim, std, th0)
        d = build(th0)
        zero, none = np.zeros(dim), np.zeros((dim, dim))
        if fam == "Gaussian":
            nd = FiniteScores(GaussianCopulaT(d.mu, d.cov, NU_GAUSS))
            out.append((fam, rho, d, tan, names, nd, [(zero, none, -NU_GAUSS**2)]))
        else:  # d/d(1/nu) = -nu^2 d/dnu
            tan = tan[:-1] + [(zero, none, -NU**2)]
            out.append((fam, rho, d, tan, names[:-1], None, None))
    return out


def weights(lmp):
    """(F, J) functional weights over regions with LMP vectors lmp (J, 5), and their keys [(bus, stat, c)]."""
    keys, W = [], []
    for i, bus in enumerate(PJM5_BUSES):
        lam = lmp[:, i]
        keys.append((bus, "E", np.nan)), W.append(lam)
        for c in THRESHOLDS:
            keys.append((bus, "P", c)), W.append((lam > c).astype(float))
        for c in THRESHOLDS:
            keys.append((bus, "excess", c)), W.append(np.maximum(lam - c, 0.0))
    return keys, np.array(W)


def moments_2d(ext, sign, d, tan):
    """(J, 1 + P) exact region moments, signed for the intersections."""
    return sign[:, None] * np.array([regions.region_moments(d, tan, r.vertices, np.zeros(2), d.cov)
                                     for r in ext.regions])


class FiniteScores:
    """Wraps a distribution so points where its log density or scores are not finite (the t copula at
    large nu far out, where the t tail underflows: density below 1e-300) count as density 0."""

    def __init__(self, dist):
        self.dist, self.mu, self.cov = dist, dist.mu, dist.cov

    def scores(self, x, tangents):
        with np.errstate(all="ignore"):
            logp, sc = self.dist.scores(x, tangents)
        bad = ~np.isfinite(logp) | ~np.isfinite(sc).all(1)
        return np.where(bad, -np.inf, logp), np.where(bad[:, None], 0.0, sc)


def moments_3d(ext, sign, d, tan, u, std):
    """(J, 1 + P) spherical-radial region moments for one set of directions u (n, 3); region 0 (the
    forecast) as the complement, since along one ray the copula's mass is not 1 (only its mean is)."""
    w = np.r_[std, np.ones(len(tan) - 3)] if len(tan) > 3 else np.ones(len(tan))  # bias per sd, others per unit
    r_stop = regions.ray_stop(d, tan, u, fx.REF_TOL, fx.PRICE_SPAN, w)
    J = len(ext.regions)
    G = np.zeros((J, 1 + len(tan)))
    for j in range(1, J):
        v = np.zeros(J)
        v[j] = sign[j]
        G[j] = regions.ray_integrals(ext, v, d, tan, u, fx.REF_NODES, r_stop).mean(0)
    G[0] = np.r_[1.0, np.zeros(len(tan))] - G[1:].sum(0)
    return G


def run_quadrature(dim, n_reps):
    """{(family, rho): (keys, X (units, F, 1 + P), names)} and the OPF solves of the exploration."""
    t0 = time.perf_counter()
    net = pm.network()
    ext, sign, _, std = pr.explored(net, dim)
    solves = ext.solves
    lmp = np.array([r.lmp for r in ext.regions])
    keys, W = weights(lmp)
    rng = np.random.default_rng([SEED, dim])
    out = {}
    for fam, rho, d, tan, names, nd, ntan in model_set(dim):
        reps = []
        for rep in range(1 if dim == 2 else n_reps):
            if dim == 2:
                G = moments_2d(ext, sign, d, tan)
                if nd is not None:
                    G = np.c_[G, moments_2d(ext, sign, nd, ntan)[:, 1:]]
            else:
                z = stats.norm.ppf(qmc.Sobol(3, scramble=True, seed=rng).random_base2(fx.RAY_LOG2N))
                u = z / np.linalg.norm(z, axis=1, keepdims=True)
                G = moments_3d(ext, sign, d, tan, u, std)
                if nd is not None:
                    G = np.c_[G, moments_3d(ext, sign, nd, ntan, u, std)[:, 1:]]
            reps.append(W @ G)
        out[fam, rho] = keys, np.array(reps), names + ["inv_nu"]
        print(f"{dim}-D {fam} rho {rho:g}: {time.perf_counter() - t0:.0f} s")
    return out, solves, time.perf_counter() - t0


def burr_bus_b(dim, fam, rho):
    """pjm5_risk's latent Burr estimate at bus B: (keys, X (batches, F, 1 + P) in (bias..., log_s, rho, inv_nu), solves),
    or None if no saved blocks. t4: inv_nu = -nu^2 d/dnu; Gaussian: no inv_nu (NaN)."""
    lv, bl = pr.saved()
    lv, bl = pr.current(lv), pr.current(bl)
    ml = lv[(lv.dim == dim) & (lv.family == fam) & (lv.rho == rho)]
    if ml.empty:
        return None
    names = [n for n in pr.PARAMS if "d_" + n in ml.columns and ml["d_" + n].notna().all()]
    levels = pr.cluster(ml.level.to_numpy())
    X = pr.to_array(ml, levels, names, ["block", "batch"])
    if "nu" in names:
        X[..., -1] *= -NU**2
    else:
        X = np.concatenate([X, np.full(X.shape[:2] + (1,), np.nan)], axis=-1)
    lmp = np.zeros((len(levels), 5))
    lmp[:, PRICE_BUS] = levels
    keys, W = weights(lmp)
    sel = [i for i, k in enumerate(keys) if k[0] == PJM5_BUSES[PRICE_BUS]]
    b = bl[(bl.dim == dim) & (bl.family == fam) & (bl.rho == rho)]
    return [keys[i] for i in sel], np.einsum("fv,nvq->nfq", W[sel], X), int(b.solves.sum())


def mean_se(X):
    """X (units, ...) -> mean, se over units (se 0 for one unit)."""
    if len(X) == 1:
        return X[0], np.zeros_like(X[0])
    return X.mean(0), X.std(0, ddof=1) / np.sqrt(len(X))


def check_gauss_inv_nu(rows):
    """2-D, bus B: the Gaussian's d/d(1/nu) tangent (t copula at NU_GAUSS) against exact region masses,
    (a) a central difference about 1/nu = 1/NU_GAUSS (checks the score), (b) a Richardson-extrapolated
    difference from the Gaussian at 1/nu = 0 (FD_INV_NU; what using NU_GAUSS for the limit costs).
    Returns [(rho, key, tangent, central, at 0)]."""
    net = pm.network()
    ext, sign, _, _ = pr.explored(net, 2)
    keys, W = weights(np.array([r.lmp for r in ext.regions]))
    dummy = [(np.zeros(2), np.zeros((2, 2)), 0.0)]
    out = []
    for fam, rho, d, *_ in model_set(2):
        if fam != "Gaussian":
            continue

        def S(inv_nu):
            dist = d if inv_nu == 0 else FiniteScores(GaussianCopulaT(d.mu, d.cov, 1 / inv_nu))
            return W @ moments_2d(ext, sign, dist, dummy)[:, 0]
        x0, h = 1 / NU_GAUSS, 0.5 / NU_GAUSS
        central = (S(x0 + h) - S(x0 - h)) / (2 * h)
        S0 = S(0.0)
        D = [(S(h_) - S0) / h_ for h_ in FD_INV_NU]
        at0 = 2 * D[1] - D[0]  # Richardson, h and h/2
        tan = rows[(2, fam, rho)][1][0, :, -1]
        out += [(rho, k, tan[i], central[i], at0[i]) for i, k in enumerate(keys) if k[0] == PJM5_BUSES[PRICE_BUS]]
    return out


def stat_label(stat, c):
    return {"E": "E", "P": f"P(>{c:g})", "excess": f"excess>{c:g}"}[stat]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reps", type=int, default=fx.RAY_REPS, help="3-D scrambles")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    steps = step_sizes()
    b, log_s, rho_s, inv_nu = (steps[k][0] for k in ("b", "log_s", "rho", "inv_nu"))
    b_pct = steps["b_pct"][0]

    quad, solves, secs = {}, {}, {}
    for dim in DIMS:
        q, solves[dim], secs[dim] = run_quadrature(dim, args.reps)
        quad.update({(dim, *k): v for k, v in q.items()})

    rows, comp = [], []
    for (dim, fam, rho), (keys, X, names) in quad.items():
        _, std, buses = fx.setup(dim)
        load = FORECAST[list(pm.UNCERTAIN[dim])]
        nb = len(buses)
        # parameter directions: (name, basis, coefficient vector over (bias..., log_s, rho, inv_nu), step, step_MW)
        P = X.shape[-1] - 1
        dirs = []
        for i, bus in enumerate(buses):
            e = np.zeros(P)
            e[i] = 1.0
            dirs.append((f"bias_{bus}", "sd", e, b * std[i], b * std[i]))
            dirs.append((f"bias_{bus}", "pct_load", e, b_pct / 100 * load[i], b_pct / 100 * load[i]))
        e = np.zeros(P)
        e[:nb] = std
        dirs.append(("bias_all", "sd", e, b, np.nan))  # per unit b = bias / sd at every bus
        e = np.zeros(P)
        e[:nb] = load / 100
        dirs.append(("bias_all", "pct_load", e, b_pct, np.nan))  # per % of load at every bus
        for j, (n, s) in enumerate([("log_s", log_s), ("rho", rho_s), ("inv_nu", inv_nu)]):
            e = np.zeros(P)
            e[nb + j] = 1.0
            dirs.append((n, "sd" if n != "inv_nu" else "kurtosis", e, s, np.nan))
        burr = burr_bus_b(dim, fam, rho) if dim == 3 else None
        bkeys = {(k[0], stat_label(k[1], k[2])): i for i, k in enumerate(burr[0])} if burr else {}
        val, val_se = mean_se(X[:, :, 0])
        for f, (bus, stat, c) in enumerate(keys):
            for name, basis, e, step, step_mw in dirs:
                s_q = X[:, f, 1:] @ e
                m, se = mean_se(s_q)
                method, sv, n_units = ("exact" if dim == 2 else "rays"), solves[dim], len(X)
                v, vse = val[f], val_se[f]
                if (bus, stat_label(stat, c)) in bkeys:
                    s_b = burr[1][:, bkeys[bus, stat_label(stat, c)], 1:] @ e
                    mb, seb = mean_se(s_b)
                    if np.isfinite(mb):
                        dev = (mb - m) / np.hypot(se, seb) if np.hypot(se, seb) > 0 else 0.0
                        comp.append((dim, fam, rho, stat_label(stat, c), name, basis, dev, se, seb))
                        if seb < se:
                            m, se, method, sv, n_units = mb, seb, "latent Burr", burr[2], len(s_b)
                rows.append(dict(dim=dim, family=fam, rho=rho, bus=bus, stat=stat, c=c, param=name, basis=basis,
                                 value=float(v), value_se=float(vse), step=step, step_MW=step_mw,
                                 sensitivity=float(m), se=float(se), change=float(m * step), change_se=float(se * step), method=method, solves=sv, n=n_units))
    df = pd.DataFrame(rows)
    # the step's own se, relative (the same for every bus's MW translation); change_se_total adds it in quadrature
    rel = {("b", "sd"): "b", ("b", "pct_load"): "b_pct", ("log_s", "sd"): "log_s", ("rho", "sd"): "rho",
           ("inv_nu", "kurtosis"): "inv_nu"}
    kind = np.where(df.param.str.startswith("bias"), "b", df.param)
    df["step_se"] = df.step * [steps[rel[k, b]][1] / steps[rel[k, b]][0] for k, b in zip(kind, df.basis)]
    df["change_se_total"] = np.hypot(df.change_se, df.sensitivity * df.step_se)
    df.to_parquet(OUT / "steps.parquet", index=False)
    summarize(df, steps, comp, check_gauss_inv_nu(quad), solves, secs, args.reps)


def fmt(x, se):
    return pr.fmt(x, se)


def summarize(df, steps, comp, gcheck, solves, secs, reps):
    _, std3, buses3 = fx.setup(3)
    load3 = FORECAST[list(pm.UNCERTAIN[3])]
    report("# Price change for a typical one-year change of each error-model parameter (PJM 5-bus)\n")
    report("Change = sensitivity × step, first order. Step = σ_Δ, the sd of a parameter's change from one year to "
           "the next in NYISO day-ahead load errors (results/nyiso_params/step_sizes.parquet: whole day, month level, "
           "pooled over zones). Statistics at every bus; tables below for bus B.\n")
    report("## Steps\n")
    report("| parameter | σ_Δ ± se (NYISO) | in the model |")
    report("|---|---|---|")
    b, bse = steps["b"]
    bp, bpse = steps["b_pct"]
    report(f"| bias / sd | {b:.3f} ± {bse:.3f} | " + ", ".join(f"{n} +{b * s:.1f} MW" for n, s in zip(buses3, std3))
           + f" (b-step × model sd {', '.join(f'{s:.0f}' for s in std3)} MW) |")
    report(f"| bias, % of load (alternative) | {bp:.2f} ± {bpse:.2f}% | "
           + ", ".join(f"{n} +{bp / 100 * l:.2f} MW" for n, l in zip(buses3, load3)) + " |")
    s, sse = steps["log_s"]
    report(f"| log s | {s:.3f} ± {sse:.3f} | every sd × {np.exp(s):.3f} (+{100 * (np.exp(s) - 1):.1f}%); "
           + ", ".join(f"{n} +{(np.exp(s) - 1) * sd:.1f} MW" for n, sd in zip(buses3, std3)) + " |")
    s, sse = steps["rho"]
    report(f"| ρ | {s:.3f} ± {sse:.3f} | +{s:.3f} absolute |")
    s, sse = steps["inv_nu"]
    nu0, nulo = steps["nu0"]
    report(f"| 1/ν (kurtosis-based) | {s:.3f} ± {sse:.3f} | +{s:.3f} absolute: t{NU:g} → ν {1 / (1 / NU + s):.2f}; "
           f"Gaussian → ν {1 / s:.0f} (NYISO: ν {nu0:.1f} → {nulo:.1f}) |")
    report("")
    report("- The maximum-likelihood 1/ν gives only an upper bound at season level (≤ 0.062), so the kurtosis-based "
           "0.035 is used. The skew has no step yet and is left out.")
    report(f"- NYISO error sd is 3–7% of load; the model's is 10%, so a step in sd units is larger in MW in the model "
           f"than in NYISO. The % of load basis ({bp:.2f}% × bus load) gives the smaller MW steps above; both are in "
           "steps.parquet (column basis).")
    report("- Steps carry their own se (column 2, about 10–20%). change_se (tables below) is the sensitivity's se only; "
           "change_se_total in steps.parquet adds the step's se, sensitivity × step_se, in quadrature (the figures' "
           "error bars).\n")
    report("## Methods and solves\n")
    report(f"- 2-D (loads at B, D): exact region integrals (polar quadrature), se 0; {solves[2]} OPF solves "
           f"(region exploration), {secs[2]:.0f} s.")
    report(f"- 3-D (loads at B, C, D): spherical-radial integrals, {reps} scrambles × 2^{fx.RAY_LOG2N} directions, "
           f"se from the scrambles; {solves[3]} OPF solves (region exploration), {secs[3]:.0f} s. At bus B the latent "
           "Burr sampler of pjm5_risk (saved blocks) is used instead where its se is smaller (column method; its solves "
           "are those of its blocks).")
    report(f"- Gaussian 1/ν: tangent of the t copula at ν = {NU_GAUSS:g}. t{NU:g}: −ν² d/dν.\n")
    if comp:
        dv = np.array([c[6] for c in comp])
        worst = comp[int(np.argmax(np.abs(dv)))]
        nb = sum(1 for c in comp if c[8] < c[7])
        report(f"Check, 3-D bus B, rays against latent Burr: largest |dev| {np.abs(dv).max():.2f} over {len(dv)} "
               f"(model, statistic, parameter) pairs (at {worst[1]} rho {worst[2]:g}, {worst[3]}, {worst[4]}); "
               f"Burr has the smaller se in {nb} of them.\n")
    if gcheck:
        rc = max(abs(t - c) / abs(c) for *_, t, c, _ in gcheck if abs(c) > 1e-9)
        r0 = max(abs(t - z) / abs(z) for *_, t, _, z in gcheck if abs(z) > 1e-9)
        report(f"Check, 2-D Gaussian d/d(1/ν) at bus B, tangent at ν = {NU_GAUSS:g} against exact region masses over "
               f"{len(gcheck)} (ρ, statistic) pairs: largest relative difference {rc:.1e} from a central difference "
               f"about the same 1/ν (± {0.5 / NU_GAUSS:g}), and {r0:.1e} from the derivative at 1/ν = 0 (Richardson, "
               f"1/ν = {FD_INV_NU[0]:g} and {FD_INV_NU[1]:g}), i.e. the cost of using ν = {NU_GAUSS:g} for the "
               "Gaussian limit.\n")

    for dim in DIMS:
        sub = df[(df.dim == dim) & (df.bus == PJM5_BUSES[PRICE_BUS])]
        report(f"## {dim}-D, bus B: change for one step\n")
        report("Change in $/MWh (E, excess) or probability (P); bias at sd basis. Value = base-case value of the statistic.\n")
        params = [p for p in ["bias_" + n for n in fx.setup(dim)[2]] + ["bias_all", "log_s", "rho", "inv_nu"]]
        report("| model | statistic | value | " + " | ".join(params) + " |")
        report("|---" * (3 + len(params)) + "|")
        for (fam, rho), g in sub.groupby(["family", "rho"], sort=False):
            for (stat, c), h in g.groupby(["stat", "c"], sort=False, dropna=False):
                h = h[h.basis != "pct_load"].set_index("param")
                r0 = h.iloc[0]
                cells = [fmt(h.loc[p, "change"], h.loc[p, "change_se"]) for p in params]
                report(f"| {fam} ρ {rho:g} | {stat_label(stat, c)} | {fmt(r0.value, r0.value_se)} | " + " | ".join(cells) + " |")
        report("")
        report(f"Bias at every bus, sd basis against % of load basis ({dim}-D, bus B):\n")
        report("| model | statistic | sd basis | % of load basis |")
        report("|---|---|---|---|")
        alt = sub[sub.param == "bias_all"]
        for (fam, rho, stat, c), h in alt.groupby(["family", "rho", "stat", "c"], sort=False, dropna=False):
            h = h.set_index("basis")
            report(f"| {fam} ρ {rho:g} | {stat_label(stat, c)} | {fmt(h.loc['sd', 'change'], h.loc['sd', 'change_se'])} | "
                   f"{fmt(h.loc['pct_load', 'change'], h.loc['pct_load', 'change_se'])} |")
        report("")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
