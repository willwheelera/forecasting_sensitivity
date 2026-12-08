"""Linear interval, nested simulation and n* on the PJM 5-bus base case (2-D, loads at B and D), exact integrals.

Model: Gaussian error model at rho = RHO0 (the Gaussian rho 0.5 row of experiments/pjm5_steps.py, the model
figures/pjm5_steps.py shows by default), sd 10% of load (32, 26 MW), error correlation C. theta = (b_B, b_D in MW,
log s, rho). Statistics at bus B, c in pjm5_risk.THRESHOLDS: E[lam_B], P(lam_B > c), E[(lam_B - c)+]. Each is
sum_j w_j P(R_j), with the region masses by polar quadrature (lmpsens.regions.region_mass, se 0); the only OPF
solves are the region exploration of pjm5_risk.explored (same as pjm5_steps).

Parameter uncertainty Delta (results/<iso>_param_table/tracking.parquet, never retyped), sets NY, ERCOT, and
"2x ERCOT bias error (hypothetical)" (ERCOT with the bias Delta doubled, a stress case, not an ERCOT result; only
its bias and all variants are run, its spread and rho variants are ERCOT's):
  bias    b = Delta_b std (L e), L L^T = C, e ~ N(0, I_2): Cov Delta_b^2 D C D, D = diag(std)  (Delta in sd units)
  spread  log s = Delta_s e   (one common scale; fixed b and rho)
  rho     rho = clip(rho0 + Delta_rho e, -0.95, 0.95)   (Delta of the Fisher-z row, applied additively)
  all     the three together, independent
Same e for every variant of a set (common random numbers). B_draws = 2000 per (set, variant).
Linear interval B = sqrt(sum_groups (sensitivity Delta)^2) with the exact score sensitivities (pjm5_flux.tangents);
checked against central finite differences of the exact statistic (B_fd).
Nested sd: bootstrap se over the outer draws (BOOT resamples, seed [SEED, 2, crc32(set label)], per set); the sd / B se is that se / B (B exact).
A sensitivity below TOL * max|S| is set to 0 (quadrature noise, e.g. P(lam_B > 50) vs rho: the event depends on xi_B only
and the sds are fixed); an interval of 0 has ratio and n* NaN.
n* = Var(single-sample quantity) / B^2 (P: p(1 - p); E: Var(lam); excess: Var((lam - c)+)), at theta0.

Two hypothetical demonstrations of when the linear interval fails (options, written to results/pjm5_nested/<tag>/):
  --forecast B,C,D   move the forecast (MW; error sd stays at the base 32, 26 MW); regions are explored again from it
  --sets             comma list of NY, ERCOT, X2, or <iso>*k (all three Delta times k, e.g. ERCOT*2; runs all four variants)
  --tag              subfolder (default: none, the base outputs)
The 'near corner' demo shifts the forecast so a vertex where four price regions meet is about 1 error-sd away
(Mahalanobis, covariance of the rho 0.5 model); the 'inflated' demo scales the real Delta at the base forecast.
Also saved per set and variant: the share of the (b_B, b_D) draws lying in a region with the forecast region's price.

Writes results/pjm5_nested/[tag/]: draws.parquet (one row per set, variant, draw), table.parquet, summary.md,
regions.parquet and facets.parquet (the explored regions, same schema as results/pjm5_flux, for the figure).
Run:  uv run python experiments/pjm5_nested.py [--draws 2000] [--tag corner --forecast 383,220,196 --sets NY,ERCOT]
"""

import argparse
import time
import zlib

import numpy as np
import pandas as pd

from experiments import pjm5_flux as fx
from experiments import pjm5_models as pm
from experiments import pjm5_risk as pr
from experiments import pjm5_steps as ps
from experiments.pjm5_models import PRICE_BUS
from lmpsens import regions
from lmpsens.distributions import MvGaussian

OUT = pm.results_dir("pjm5_nested")
SEED = 20261202
RHO0 = 0.5
RHO_CLIP = 0.95
VARIANTS = ("bias", "spread", "rho", "all")
PARAMS = ("bias_B", "bias_D", "log_s", "rho")
ROWS = {"b": "b, zones pooled (hour's sd units)", "log_s": "log_s, zones pooled",
        "rho": "rho, Fisher z (level as z)"}
X2 = "2x ERCOT bias error (hypothetical)"
SETS = ("NY", "ERCOT", X2)
BOOT = 1000
TOL = 1e-6
FD_H = np.array([0.5, 0.5, 0.01, 0.01])  # MW, MW, log s, rho


def scaled_label(iso, k):
    return f"{iso} x{k:g} all Delta (hypothetical)"


def deltas(sets=SETS):
    """{set label: {'b', 'log_s', 'rho': Delta}} from results/<iso>_param_table/tracking.parquet.

    sets: NY, ERCOT, X2 (ERCOT bias doubled) or '<iso>*k' (all Delta of <iso> times k, labelled by scaled_label)."""
    base = {}
    for name, iso in (("NY", "nyiso"), ("ERCOT", "ercot")):
        t = pd.read_parquet(pm.results_dir(f"{iso}_param_table") / "tracking.parquet").set_index("parameter")
        base[name] = {k: float(t.loc[v, "delta"]) for k, v in ROWS.items()}
    base[X2] = {**base["ERCOT"], "b": 2 * base["ERCOT"]["b"]}
    out = {}
    for s in sets:
        if "*" in s:
            iso, k = s.split("*")
            out[scaled_label(iso, float(k))] = {n: float(k) * v for n, v in base[iso].items()}
        else:
            out[X2 if s == "X2" else s] = base[X2 if s == "X2" else s]
    return out


def explore_at(forecast=None):
    """(rm, ext, sign, std): regions of the 2-D error plane explored from `forecast` (5,) MW (default the base forecast)."""
    rm, std = pr.explore_map(pm.network(), 2, pm.FORECAST if forecast is None else np.asarray(forecast, float))
    return (rm, *pr.extend_map(rm), std)


def setup(forecast=None, with_map=False):
    """(ext, sign, W (7, J), keys, std[, rm]): explored 2-D regions, weights of the bus-B statistics (7, J)."""
    rm, ext, sign, std = explore_at(forecast)
    keys, W = ps.weights(np.array([r.lmp for r in ext.regions]))
    sel = [i for i, k in enumerate(keys) if k[0] == "B"]
    out = ext, sign, W[sel], [keys[i] for i in sel], std
    return out + (rm,) if with_map else out


def nearest_corner(rm, std, rho=RHO0):
    """(vertex (2,) MW from the forecast, Mahalanobis distance, prices): the vertex shared by >= 3 distinct bus-B prices
    closest to the origin in the metric of the rho model's covariance (vertex within 0.05 MW of each region it touches)."""
    Ci = np.linalg.inv(cov_of(std, 0.0, rho))
    V = np.unique(np.round(np.vstack([r.vertices for r in rm.regions]), 3), axis=0)
    V = V[np.abs(V).max(1) < 0.9 * fx.BOX_SD * std.min()]
    ok = np.array([[r.contains(v[None], tol=0.05)[0] for r in rm.regions] for v in V])  # (V, J)
    price = np.array([round(float(r.lmp[PRICE_BUS]), 1) for r in rm.regions])
    n = np.array([len(set(price[o])) for o in ok])
    V, ok = V[n >= 3], ok[n >= 3]
    m = np.sqrt(np.einsum("vi,ij,vj->v", V, Ci, V))
    i = np.argmin(m)
    return V[i], m[i], sorted(set(price[ok[i]]))


def same_region_share(rm, pts):
    """Fraction of pts (n, 2) MW in a region with the same bus-B price as the forecast region (region 0)."""
    idx = rm.locate(pts)
    price = np.array([r.lmp[PRICE_BUS] for r in rm.regions])
    return float(np.mean((idx >= 0) & np.isclose(price[np.maximum(idx, 0)], price[0])))


def zero_small(S):
    """(7, 4) S with entries below TOL * max|S| set to 0 (quadrature noise on a sensitivity that is exactly 0)."""
    return np.where(np.abs(S) < TOL * np.abs(S).max(), 0.0, S)


def boot_sd_se(Q, rng):
    """(7,) bootstrap se of the sample sd of each column of Q (n, 7), BOOT resamples of the n draws."""
    idx = rng.integers(0, len(Q), (BOOT, len(Q)))
    return np.stack([Q[idx, i].std(1, ddof=1) for i in range(Q.shape[1])], 1).std(0, ddof=1)


def cov_of(std, log_s, rho):
    """(2, 2) error covariance s^2 std std^T ((1 - rho) I + rho), as pjm5_flux.models."""
    return np.exp(2 * log_s) * np.outer(std, std) * ((1 - rho) * np.eye(2) + rho)


def masses(ext, sign, std, theta):
    """(J,) signed region masses P(xi in R_j) under the Gaussian with theta = (b_B, b_D, log_s, rho)."""
    mu = np.asarray(theta[:2], float)
    d = MvGaussian(mu, cov_of(std, theta[2], theta[3]))
    return sign * np.array([regions.region_mass(d.logpdf, r.vertices, mu, d.cov) for r in ext.regions])


def sensitivities(ext, sign, W, std):
    """(7, 4) exact score sensitivities d stat / d (b_B, b_D, log s, rho) at theta0, (7,) values, (7,) variances."""
    th0 = np.r_[0.0, 0.0, 0.0, RHO0]
    d = MvGaussian(np.zeros(2), cov_of(std, 0.0, RHO0))
    tan = fx.tangents(2, std, th0)
    G = ps.moments_2d(ext, sign, d, tan)
    return W @ G[:, 1:], W @ G[:, 0], (W**2) @ G[:, 0] - (W @ G[:, 0]) ** 2


def fd_sensitivities(ext, sign, W, std):
    """(7, 4) central finite differences of the exact statistics (independent check of `sensitivities`)."""
    th0 = np.r_[0.0, 0.0, 0.0, RHO0]
    out = np.zeros((len(W), 4))
    for k in range(4):
        e = np.eye(4)[k] * FD_H[k]
        out[:, k] = W @ (masses(ext, sign, std, th0 + e) - masses(ext, sign, std, th0 - e)) / (2 * FD_H[k])
    return out


def covariance_theta(delta, variant, std, C):
    """(4, 4) Cov of theta implied by the variant's draw scheme (bias in MW)."""
    V = np.zeros((4, 4))
    if variant in ("bias", "all"):
        V[:2, :2] = delta["b"] ** 2 * np.outer(std, std) * C
    if variant in ("spread", "all"):
        V[2, 2] = delta["log_s"] ** 2
    if variant in ("rho", "all"):
        V[3, 3] = delta["rho"] ** 2
    return V


def band(S, delta, variant, std, C):
    """(7,) linear interval B = sqrt(s^T Cov(theta) s) for sensitivities S (7, 4)."""
    return np.sqrt(np.einsum("fi,ij,fj->f", S, covariance_theta(delta, variant, std, C), S))


def draw_theta(e, delta, variant, std, C):
    """(n, 4) parameter draws from standard normals e (n, 4): bias, log s, rho as in the module docstring."""
    th = np.tile([0.0, 0.0, 0.0, RHO0], (len(e), 1))
    if variant in ("bias", "all"):
        th[:, :2] += delta["b"] * std * (e[:, :2] @ np.linalg.cholesky(C).T)
    if variant in ("spread", "all"):
        th[:, 2] += delta["log_s"] * e[:, 2]
    if variant in ("rho", "all"):
        th[:, 3] = np.clip(th[:, 3] + delta["rho"] * e[:, 3], -RHO_CLIP, RHO_CLIP)
    return th


def stat_label(k):
    return {"E": "E[lam_B]", "P": f"P(lam_B>{k[2]:g})", "excess": f"E(lam_B-{k[2]:g})+"}[k[1]]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--draws", type=int, default=2000)
    ap.add_argument("--tag", default="", help="subfolder of results/pjm5_nested (default: base outputs)")
    ap.add_argument("--forecast", default=None, help="B,C,D loads in MW (default the base forecast)")
    ap.add_argument("--sets", default=",".join(SETS), help="comma list: NY, ERCOT, X2, <iso>*k")
    args = ap.parse_args()
    out = OUT / args.tag
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    fc = None if args.forecast is None else np.array([0.0, *map(float, args.forecast.split(",")), 0.0])
    ext, sign, W, keys, std, rm = setup(fc, with_map=True)
    save_regions(rm, out)
    corner = nearest_corner(rm, std)
    solves = ext.solves
    C = np.array([[1.0, RHO0], [RHO0, 1.0]])
    S, Q0, var1 = sensitivities(ext, sign, W, std)
    S, S_fd = zero_small(S), zero_small(fd_sensitivities(ext, sign, W, std))
    names = [stat_label(k) for k in keys]
    D = deltas(args.sets.split(","))

    draws, rows = [], []
    for sname, delta in D.items():
        boot_key = [SEED, 2, zlib.crc32(sname.encode())]  # stable per set, whatever other sets are run
        rng_boot = np.random.default_rng(boot_key)
        # same e for ERCOT and ERCOT x2 (x2 only rescales the bias), one stream per iso
        e = np.random.default_rng([SEED, 0 if sname.startswith("NY") else 1]).standard_normal((args.draws, 4))
        for variant in (("bias", "all") if sname == X2 else VARIANTS):
            th = draw_theta(e, delta, variant, std, C)
            Q = np.array([W @ masses(ext, sign, std, t) for t in th])  # (n, 7)
            draws.append(pd.DataFrame({"set": sname, "variant": variant, "draw": np.arange(args.draws),
                                       "b_B": th[:, 0], "b_D": th[:, 1], "log_s": th[:, 2], "rho": th[:, 3],
                                       **{n: Q[:, i] for i, n in enumerate(names)}}))
            share = same_region_share(rm, th[:, :2])
            B, Bfd = band(S, delta, variant, std, C), band(S_fd, delta, variant, std, C)
            n = args.draws
            sd = Q.std(0, ddof=1)
            sd_se = boot_sd_se(Q, rng_boot)
            for i, k in enumerate(keys):
                rows.append(dict(set=sname, variant=variant, stat=names[i], kind=k[1], c=k[2], Q0=Q0[i], B=B[i],
                                 B_fd=Bfd[i], mean_minus_Q0=Q[:, i].mean() - Q0[i],
                                 mean_se=sd[i] / np.sqrt(n), sd=sd[i], sd_se=sd_se[i],
                                 q05=np.quantile(Q[:, i], 0.05), q95=np.quantile(Q[:, i], 0.95),
                                 ratio=sd[i] / B[i] if B[i] > 0 else np.nan,
                                 ratio_se=sd_se[i] / B[i] if B[i] > 0 else np.nan, var1=var1[i],
                                 n_star=var1[i] / B[i] ** 2 if B[i] > 0 else np.nan, draws=n,
                                 same_share=share, seed=f"[{SEED}, {0 if sname.startswith('NY') else 1}]", boot_seed=str(boot_key)))
        print(f"{sname}: {time.perf_counter() - t0:.0f} s")
    draws, tab = pd.concat(draws, ignore_index=True), pd.DataFrame(rows)
    draws.to_parquet(out / "draws.parquet")
    tab.to_parquet(out / "table.parquet")
    secs = time.perf_counter() - t0
    write_summary(tab, S, S_fd, names, D, solves, secs, args.draws, out, pm.FORECAST if fc is None else fc, corner)


def save_regions(rm, out):
    """regions.parquet / facets.parquet of the explored (non-intersection) regions, schema of results/pjm5_flux."""
    pd.DataFrame([dict(region=i, lmp_B=r.lmp[PRICE_BUS], vertices=r.vertices.ravel().tolist())
                  for i, r in enumerate(rm.regions)]).to_parquet(out / "regions.parquet", index=False)
    pd.DataFrame([dict(region=i, facet=j, neighbors=list(fa.neighbors), vertices=fa.vertices.ravel().tolist())
                  for i, r in enumerate(rm.regions) for j, fa in enumerate(r.facets) if fa.crossed]
                 ).to_parquet(out / "facets.parquet", index=False)


def write_summary(tab, S, S_fd, names, D, solves, secs, n, out, forecast, corner):
    L = []
    r = L.append
    custom = not np.array_equal(forecast, pm.FORECAST)
    r("# Linear interval, nested simulation and n* on the PJM 5-bus example (2-D)"
      + (f" (hypothetical demonstration: {out.name})" if out != OUT else "") + "\n")
    r(f"Model: Gaussian errors, rho {RHO0:g} (the Gaussian rho 0.5 model of pjm5_steps), sd 10% of load (B 32, D 26 MW), "
      f"forecast B/C/D {'/'.join(f'{x:g}' for x in forecast[1:4])} MW{' (shifted from the base 320/220/260; the error sd stays 32, 26 MW)' if custom else ''}, Solitude $100. Statistics at bus B in $/MWh (E, excess) or probability (P). "
      f"Region integrals exact (polar quadrature, se 0); {solves} OPF solves (region exploration), {secs:.0f} s in total, "
      f"{n} draws per (set, variant). Seeds: draws [{SEED}, 0] (NY) and [{SEED}, 1] (ERCOT; scaled and 2x sets reuse its e), "
      f"bootstrap [{SEED}, 2, crc32(set label)] per set, in the table ({BOOT} resamples), region exploration fx.SEED = {fx.SEED}.\n")
    if corner is not None:
        r(f"Nearest corner (vertex with >= 3 distinct bus-B prices {corner[2]}): at ({corner[0][0]:.1f}, {corner[0][1]:.1f}) MW "
          f"(xi_B, xi_D) from the forecast, Mahalanobis distance {corner[1]:.2f} error sd (rho {RHO0:g} covariance).\n")
    r("## Delta (results/<iso>_param_table/tracking.parquet)\n")
    r("| set | bias (sd units) | log s | rho (Fisher-z row, added to rho) |")
    r("|---|---|---|---|")
    for s, d in D.items():
        r(f"| {s} | {d['b']:.4f} | {d['log_s']:.3f} | {d['rho']:.3f} |")
    r("\nBias draws: b = Delta_b sd (L e), Cov Delta_b^2 D C D; spread: log s = Delta_s e; rho clipped to (-0.95, 0.95). "
      f"'{X2}' doubles only the ERCOT bias Delta (Delta_b = 2 x ERCOT): a stress case, not an ERCOT result; its "
      "spread and rho variants equal ERCOT's and are not repeated. 'x k all Delta' sets scale every Delta by k (rho still "
      "clipped to (-0.95, 0.95), which the linear interval ignores): hypothetical, not a result for that ISO.\n")
    r("## Sensitivities at theta0 (exact score) and central finite difference\n")
    r("| statistic | d/db_B (per MW) | d/db_D | d/dlog s | d/drho | max rel. diff to FD |")
    r("|---|---|---|---|---|---|")
    for i, nm in enumerate(names):
        rel = np.max(np.abs(S[i] - S_fd[i]) / np.maximum(np.abs(S[i]), 1e-6 * np.abs(S).max()))
        r(f"| {nm} | " + " | ".join(f"{x:.4g}" for x in S[i]) + f" | {rel:.1e} |")
    r("")
    r("## Nested vs linear\n")
    r("Q0 = value at theta0; B = linear interval; B_fd the same from finite differences; mean - Q0 and sd are nested "
      "(sd with its bootstrap se over the draws); ratio = nested sd / B, with se = sd se / B; n* = Var(single sample) / B^2.")
    if (tab.B == 0).any():
        only_b = [nm for i, nm in enumerate(names) if S[i, 1] == 0 and S[i, 3] == 0]
        r(f"B = 0* marks a sensitivity below {TOL:g} max|S|, i.e. exactly 0"
          + (f" ({', '.join(only_b)}: d/db_D and d/drho are 0, the event depends on xi_B only and the sds are fixed)" if only_b else "")
          + "; the nested sd there is quadrature noise and sd/B, n* are NaN.")
    r("")
    r("| set | variant | statistic | Q0 | B | B_fd | mean - Q0 (se) | sd (se) | q05 | q95 | sd / B (se) | n* | same-price region |")
    r("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for x in tab.itertuples():
        r(f"| {x.set} | {x.variant} | {x.stat} | {x.Q0:.4g} | {"0*" if x.B == 0 else format(x.B, ".4g")} | {x.B_fd:.4g} | {x.mean_minus_Q0:.3g} "
          f"({x.mean_se:.2g}) | {x.sd:.4g} ({x.sd_se:.2g}) | {x.q05:.4g} | {x.q95:.4g} | {x.ratio:.2f} ({x.ratio_se:.2f}) | {x.n_star:.3g} | {x.same_share:.3f} |")
    (out / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
