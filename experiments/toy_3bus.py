"""Step 1: analytic 3-bus toy for distributional sensitivity of LMPs.

Net load at bus 3 is D = 200 MW + xi, with forecast error xi drawn from an
error model p_theta. The LMP at bus 3 is piecewise constant in D (0 / 20 / 80 /
VOLL), so E_theta[LMP] and its theta-gradients are known exactly from the
breakpoints (lmpsens.exact1d). Against that ground truth this script checks:

  A. exact expectations and boundary-flux gradients (Gaussian, Student-t)
  B. estimators on real LP solves: likelihood ratio vs pathwise vs finite differences
  C. estimator error vs sample size
  D. "solve once, reweight many": one set of OPF solves, many error models
  E. KL robustness interval on E[LMP]
  F. how much LMP uncertainty comes from estimating the error model (delta method)

Writes results/toy_3bus/summary.md and data.npz; figures/toy_3bus.py plots them.

Run:  uv run python experiments/toy_3bus.py
"""

from pathlib import Path

import numpy as np
from scipy import integrate, stats

from lmpsens.dcopf import three_bus
from lmpsens.distributions import Gaussian, StudentT
from lmpsens.estimators import (importance_weights, kl_worst_case, reweighted_mean,
                                score_function)
from lmpsens.exact1d import find_breakpoints

OUT = Path(__file__).resolve().parents[1] / "results" / "toy_3bus"
D_FORECAST = 200.0  # MW at bus 3
STD = 30.0  # MW, forecast error standard deviation
NU = 4.0  # tail index of the heavy-tailed alternative
BUS = 2  # report LMP at bus 3 (0-indexed)

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def t_var_matched(nu, std=STD, mu=0.0):
    """Student-t with the same variance as N(mu, std^2), so nu changes only the tail shape."""
    return StudentT(mu, std * np.sqrt((nu - 2.0) / nu), nu)


def at_fixed_variance(g, dist):
    """Re-parameterize a (mu, sigma, nu) gradient or score of a t to (nu at fixed std, std).

    g has the parameter axis last. With std fixed, sigma = std*sqrt((nu-2)/nu), so
    d sigma/d nu = sigma / (nu (nu-2)) and d sigma/d std = sigma / std.
    """
    g = np.asarray(g)
    nu, s = dist.nu, dist.sigma
    std = s / np.sqrt((nu - 2.0) / nu)
    return g[..., 2] + g[..., 1] * s / (nu * (nu - 2.0)), g[..., 1] * s / std


def baseline_sd(lam, breakpoints, dist, score):
    """Per-sample sd of the LR term (lam - b) s for b = 0, b = E[lam] and the variance-minimising
    b* = E[lam s^2] / E[s^2], by quadrature over the constant-price intervals; returns (b*, sds)."""
    edges = [-np.inf, *breakpoints, np.inf]
    E = lambda g: sum(integrate.quad(lambda x: g(x) * np.exp(dist.logpdf(x)), a, b, limit=200)[0]
                      for a, b in zip(edges[:-1], edges[1:]))
    s = lambda x: score(np.atleast_1d(x))[0]
    m_l, m_ls, m_s2, m_ls2, m_l2s2 = (E(lambda x: lam(x)), E(lambda x: lam(x) * s(x)), E(lambda x: s(x) ** 2),
                                      E(lambda x: lam(x) * s(x) ** 2), E(lambda x: lam(x) ** 2 * s(x) ** 2))
    b_star = m_ls2 / m_s2
    sd = lambda b: np.sqrt(m_l2s2 - 2 * b * m_ls2 + b * b * m_s2 - m_ls**2)
    return b_star, (sd(0.0), sd(m_l), sd(b_star))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = three_bus()
    lmp_at = lambda xi: net.solve([0.0, 0.0, D_FORECAST + xi]).lmp
    pc = find_breakpoints(lmp_at, -500.0, 500.0, n_grid=201)
    lam = lambda xi: pc(xi)[..., BUS]  # tabulated bus-3 LMP, exact for this network

    G = Gaussian(0.0, STD)
    T = t_var_matched(NU)

    # ---------------------------------------------------------------- A
    report("# 3-bus toy: distributional sensitivity of the bus-3 LMP\n")
    report(f"Net load at bus 3 = {D_FORECAST:.0f} MW + xi; error std {STD:.0f} MW.")
    report("Breakpoints in net load (MW): " + ", ".join(f"{D_FORECAST + b:.4f}" for b in pc.breakpoints))
    report("Bus-3 LMP on each region ($/MWh): " + ", ".join(f"{v + 0.0:.0f}" for v in pc.levels[:, BUS]))  # + 0.0 turns -0 into 0
    report("\n## A. Exact expectations and gradients\n")
    report("| error model | E[LMP3] | P(LMP3 = VOLL) | dE/dmu | dE/dstd | dE/dnu (fixed std) |")
    report("|---|---|---|---|---|---|")
    gG = pc.expectation_grad(G)[:, BUS]
    report(f"| Gaussian(0, {STD:.0f}) | {pc.expectation(G)[BUS]:.3f} | {pc.region_probs(G)[-1]:.5f} "
           f"| {gG[0]:.4f} | {gG[1]:.4f} | n/a |")
    gT = pc.expectation_grad(T)[:, BUS]
    gT_nu, gT_std = at_fixed_variance(gT, T)
    report(f"| Student-t nu={NU:.0f}, std {STD:.0f} | {pc.expectation(T)[BUS]:.3f} | {pc.region_probs(T)[-1]:.5f} "
           f"| {gT[0]:.4f} | {gT_std:.4f} | {gT_nu:.4f} |")
    report("\nAll sensitivity is probability flux across the three breakpoints weighted by the price jump;"
           " the VOLL jump (920 $/MWh at 280 MW) dominates.")

    # ---------------------------------------------------------------- B
    report("\n## B. Estimators on real LP solves (N = 2000, Gaussian error model)\n")
    rng = np.random.default_rng(1)
    N = 2000
    z = rng.standard_normal(N)
    xi = G.sigma * z
    lam_lp = np.array([lmp_at(x)[BUS] for x in xi])
    assert np.allclose(lam_lp, lam(xi)), "tabulated price map disagrees with the LP"

    lr, lr_se = score_function(lam_lp, G.score(xi))
    h_path = 1e-3  # MW, derivative of the LP output in xi
    dlam = np.array([(lmp_at(x + h_path)[BUS] - lmp_at(x - h_path)[BUS]) / (2 * h_path) for x in xi])
    path = np.array([dlam.mean(), (dlam * z).mean()])  # d xi/d mu = 1, d xi/d sigma = z
    n_nonzero = int((dlam != 0).sum())
    fd, fd_se = [], []
    for k, h in ((0, 3.0), (1, 3.0)):  # finite differences with common random numbers
        if k == 0:
            f_up = np.array([lmp_at(x + h)[BUS] for x in xi])
            f_dn = np.array([lmp_at(x - h)[BUS] for x in xi])
        else:
            f_up = np.array([lmp_at((G.sigma + h) * zz)[BUS] for zz in z])
            f_dn = np.array([lmp_at((G.sigma - h) * zz)[BUS] for zz in z])
        d = (f_up - f_dn) / (2 * h)
        fd.append(d.mean())
        fd_se.append(d.std(ddof=1) / np.sqrt(N))
    report("| parameter | exact | likelihood ratio | pathwise (IPA) | FD + CRN (h = 3 MW) |")
    report("|---|---|---|---|---|")
    for k, name in enumerate(("mu", "std")):
        report(f"| {name} | {gG[k]:.4f} | {lr[k, 0]:.4f} ± {lr_se[k, 0]:.4f} | {path[k]:.4f} "
               f"| {fd[k]:.4f} ± {fd_se[k]:.4f} |")
    report(f"\nPathwise: dLMP/dxi was nonzero on {n_nonzero} of {N} samples, so the pathwise"
           " gradient is identically zero although the true sensitivity is not.")
    report(f"LP solves used: {N} for the likelihood ratio (all parameters at once), "
           f"{4 * N} for pathwise, {4 * N} for finite differences.")

    # ---------------------------------------------------------------- C
    report("\n## C. Relative RMSE vs sample size (300 replications, tabulated price map)\n")
    Ns = np.array([100, 300, 1000, 3000, 10000, 30000])
    reps = 300
    targets = {
        "Gaussian: dE/dstd": dict(exact=gG[1]),
        f"Student-t nu={NU:.0f}: dE/dnu at fixed std": dict(exact=gT_nu),
    }
    methods = ("LR + baseline", "LR, no baseline", "FD + CRN", "pathwise")
    rmse = {t: {m: [] for m in methods} for t in targets}
    h_std, h_nu = 3.0, 0.2
    for n in Ns:
        err = {t: {m: [] for m in methods} for t in targets}
        for _ in range(reps):
            # Gaussian, std parameter
            zz = rng.standard_normal(n)
            f = lam(STD * zz)
            s = G.score(STD * zz)[:, 1:2]
            t0 = "Gaussian: dE/dstd"
            err[t0]["LR + baseline"].append(score_function(f, s)[0][0, 0])
            err[t0]["LR, no baseline"].append(score_function(f, s, baseline=False)[0][0, 0])
            err[t0]["FD + CRN"].append(((lam((STD + h_std) * zz) - lam((STD - h_std) * zz)) / (2 * h_std)).mean())
            err[t0]["pathwise"].append(0.0)
            # Student-t, tail index at fixed variance; inverse-CDF sampling for common random numbers
            u = rng.uniform(size=n)
            x = T.sigma * stats.t.ppf(u, NU)
            f = lam(x)
            s_nu, _ = at_fixed_variance(T.score(x), T)
            t1 = f"Student-t nu={NU:.0f}: dE/dnu at fixed std"
            err[t1]["LR + baseline"].append(score_function(f, s_nu[:, None])[0][0, 0])
            err[t1]["LR, no baseline"].append(score_function(f, s_nu[:, None], baseline=False)[0][0, 0])
            xp = t_var_matched(NU + h_nu).sigma * stats.t.ppf(u, NU + h_nu)
            xm = t_var_matched(NU - h_nu).sigma * stats.t.ppf(u, NU - h_nu)
            err[t1]["FD + CRN"].append(((lam(xp) - lam(xm)) / (2 * h_nu)).mean())
            err[t1]["pathwise"].append(0.0)
        for t, spec in targets.items():
            for m in methods:
                e = np.array(err[t][m]) - spec["exact"]
                rmse[t][m].append(np.sqrt((e**2).mean()) / abs(spec["exact"]))
    report("| target | method | " + " | ".join(f"N={n}" for n in Ns) + " |")
    report("|---|---|" + "---|" * len(Ns))
    for t in targets:
        for m in methods:
            report(f"| {t} | {m} | " + " | ".join(f"{v:.3f}" for v in rmse[t][m]) + " |")
    report(f"\nFD step: {h_std} MW for std, {h_nu} for nu. Columns are samples N: the likelihood ratio uses N"
           " OPF solves for all parameters together, central FD uses 2N per parameter. Per solve, FD with"
           " common random numbers is competitive for a single smooth location/scale parameter here, but"
           " it is biased (O(h^2)), its variance grows like 1/h, it needs a reparameterization of the"
           " sampler (inverse CDF for nu), and its cost scales with the number of parameters.")

    report("\nBaseline choice. Var[(lam - b) s] is quadratic in b, minimised at b* = E[lam s^2] / E[s^2]."
           " Per-sample sd of the LR term:\n")
    report("| target | b* ($/MWh) | E[lam] | sd, b = 0 | sd, b = E[lam] | sd, b = b* |")
    report("|---|---|---|---|---|---|")
    for t, dist, sc in (("Gaussian: dE/dstd", G, lambda x: G.score(x)[:, 1]),
                        (f"Student-t nu={NU:.0f}: dE/dnu at fixed std", T, lambda x: at_fixed_variance(T.score(x), T)[0])):
        b_star, sds = baseline_sd(lam, pc.breakpoints, dist, sc)
        report(f"| {t} | {b_star:.1f} | {pc.expectation(dist)[BUS]:.1f} | " + " | ".join(f"{v:.2f}" for v in sds) + " |")

    # ---------------------------------------------------------------- D
    report("\n## D. Solve once, reweight many\n")
    q = StudentT(0.0, 35.0, 3.0)  # broad, heavy-tailed proposal
    nq = 20000
    xq = q.sample(nq, rng)
    lam_q = np.array([lmp_at(x)[BUS] for x in xq])  # the only OPF solves in this section
    std_grid = np.linspace(10.0, 60.0, 26)
    nu_grid = np.array([2.5, 3, 3.5, 4, 5, 6, 8, 10, 15, 20, 30, 50])
    rw_std = []
    for sd in std_grid:
        w, ess = importance_weights(xq, Gaussian(0.0, sd), q)
        m, se = reweighted_mean(lam_q, w)
        rw_std.append((pc.expectation(Gaussian(0.0, sd))[BUS], m[0], se[0], ess))
    rw_nu = []
    for nu in nu_grid:
        d = t_var_matched(nu)
        w, ess = importance_weights(xq, d, q)
        m, se = reweighted_mean(lam_q, w)
        rw_nu.append((pc.expectation(d)[BUS], m[0], se[0], ess))
    rw_std, rw_nu = np.array(rw_std), np.array(rw_nu)
    z_std = (rw_std[:, 1] - rw_std[:, 0]) / rw_std[:, 2]
    z_nu = (rw_nu[:, 1] - rw_nu[:, 0]) / rw_nu[:, 2]
    report(f"{nq} OPF solves from a Student-t(nu=3, scale 35) proposal evaluate "
           f"{len(std_grid) + len(nu_grid)} error models with no further solves.")
    report(f"Gaussian std sweep 10-60 MW: max |error|/se = {np.abs(z_std).max():.2f}, "
           f"ESS {rw_std[:, 3].min():.0f}-{rw_std[:, 3].max():.0f}.")
    report(f"Student-t nu sweep 2.5-50 (std {STD:.0f}): max |error|/se = {np.abs(z_nu).max():.2f}, "
           f"ESS {rw_nu[:, 3].min():.0f}-{rw_nu[:, 3].max():.0f}.")
    # failure mode: proposal lighter-tailed than the target. A single run can look fine, so
    # check calibration over replications (tabulated price map, same N).
    report("\nDirection matters. 300 replications of N = 20000, target t(nu=4, std 30):\n")
    report("| proposal | RMSE of estimate | median reported se | coverage of ±2 se | median ESS |")
    report("|---|---|---|---|---|")
    target = t_var_matched(NU)
    exact_t = pc.expectation(target)[BUS]
    for name, prop in (("t(nu=3, scale 35), heavier", q), ("Gaussian(0, 30), lighter", G)):
        errs, ses, esss = [], [], []
        for _ in range(300):
            x = prop.sample(nq, rng)
            w, ess = importance_weights(x, target, prop)
            m, se = reweighted_mean(lam(x), w)
            errs.append(m[0] - exact_t)
            ses.append(se[0])
            esss.append(ess)
        errs, ses = np.array(errs), np.array(ses)
        report(f"| {name} | {np.sqrt((errs**2).mean()):.3f} | {np.median(ses):.3f} "
               f"| {(np.abs(errs) <= 2 * ses).mean():.2f} | {np.median(esss):.0f} |")
    report("\nFrom a lighter-tailed proposal the weights p/q are unbounded, the variance is infinite,"
           " and both the se and the ESS look healthy while the intervals under-cover."
           " Always sample from the heavier-tailed model and reweight toward lighter tails.")

    # ---------------------------------------------------------------- E
    report("\n## E. KL robustness interval around the Gaussian error model\n")
    probs, vals = pc.region_probs(G), pc.levels[:, BUS]
    mean_g = probs @ vals
    var_g = probs @ (vals - mean_g) ** 2
    etas = np.linspace(0.0, np.sqrt(0.2), 60) ** 2  # dense near 0, where the band opens like sqrt(eta)
    band = np.array([[kl_worst_case(vals, probs, e, upper=False),
                      kl_worst_case(vals, probs, e, upper=True)] for e in etas])
    kl_t = integrate.quad(lambda x: np.exp(T.logpdf(x)) * (T.logpdf(x) - G.logpdf(x)), -np.inf, np.inf,
                          limit=200)[0]
    hi_t = kl_worst_case(vals, probs, kl_t)
    report(f"KL(t nu={NU:.0f} || Gaussian), same variance: {kl_t:.4f}.")
    report(f"At eta = {kl_t:.4f}: interval = [{kl_worst_case(vals, probs, kl_t, upper=False):.2f}, {hi_t:.2f}];"
           f" small-eta approximation mean ± sqrt(2 eta Var) = "
           f"[{mean_g - np.sqrt(2 * kl_t * var_g):.2f}, {mean_g + np.sqrt(2 * kl_t * var_g):.2f}];"
           f" E under t = {pc.expectation(T)[BUS]:.2f} (inside the interval, as it must be).")
    for e in (0.01, 0.05, 0.1):
        lo, hi = kl_worst_case(vals, probs, e, upper=False), kl_worst_case(vals, probs, e)
        report(f"eta = {e}: E[LMP3] in [{lo:.2f}, {hi:.2f}] (Gaussian value {mean_g:.2f})")

    # ---------------------------------------------------------------- F
    report("\n## F. LMP uncertainty from estimating the error model\n")
    report("Fit (mu, std) of a Gaussian error model from n historical errors; Cov = diag(std^2/n, std^2/(2n)).\n")
    report("| n errors | sd of E[LMP3], delta method | sd, parametric bootstrap |")
    report("|---|---|---|")
    for n in (30, 90, 365):
        cov = np.diag([STD**2 / n, STD**2 / (2 * n)])
        sd_delta = np.sqrt(gG @ cov @ gG)
        boots = []
        for _ in range(2000):
            e = G.sample(n, rng)
            boots.append(pc.expectation(Gaussian(e.mean(), e.std(ddof=1)))[BUS])
        report(f"| {n} | {sd_delta:.3f} | {np.std(boots):.3f} |")
    report(f"\nFor comparison: sd of the LMP itself = {np.sqrt(var_g):.1f} $/MWh, and switching the error model"
           f" from Gaussian to a same-variance t(nu={NU:.0f}) moves E[LMP3] by"
           f" {pc.expectation(T)[BUS] - mean_g:+.2f} $/MWh.")

    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    np.savez(
        OUT / "data.npz",
        d_forecast=D_FORECAST, std=STD, nu=NU, bus=BUS,
        breakpoints=pc.breakpoints, levels=pc.levels,
        gaussian=G.params, student_t=T.params,
        Ns=Ns, target_names=list(targets), method_names=list(methods),
        rmse=np.array([[rmse[t][m] for m in methods] for t in targets]),  # (target, method, N)
        std_grid=std_grid, rw_std=rw_std, nu_grid=nu_grid, rw_nu=rw_nu,  # rw: exact, estimate, se, ESS
        etas=etas, band=band, mean_g=mean_g, var_g=var_g, kl_t=kl_t,
    )
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
