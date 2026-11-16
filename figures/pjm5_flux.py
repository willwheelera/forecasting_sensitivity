"""Figures for the boundary-flux sensitivities, from results/pjm5_flux/ (experiments/pjm5_flux.py).

Run:  uv run python figures/pjm5_flux.py [--png]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import matplotlib.patches
import matplotlib.path
import pandas as pd

from experiments.pjm5_flux import LR_LOG2N
from experiments.pjm5_models import FORECAST, NU, STD_FRAC
from experiments import pjm5_models as pm
from figures import plots
from lmpsens.distributions import GaussianCopulaT, MvGaussian
from figures.pjm5_models import price_levels
from figures.plots import price_colors
from figures.style import C1, C2, C3, INK, INK2, MASSES, SURFACE, new_fig, paper_fonts

OUT = pm.results_dir("pjm5_flux")


FAMILY_2D = {"Gaussian": "Gaussian", "t4": "$t_4$ copula"}
FAMILY_COLOR = {"Gaussian": C1, "t4": C2, "t4 elliptical": C3}
EVENT = {"line A-B at +limit": "A–B congests", "shedding starts at B": "shedding at B"}  # shorter row names
FIG0_PARAMS = ("bias_B", "log_s", "rho", "nu")
FIG0_SEED = 20261104


def copula_t(std, rho=0.0, nu=NU, s=1.0, mu_B=0.0):
    """The 2-D t_nu copula model (errors at B, D): t marginals of sd s std (2,) MW, Gaussian copula with correlation rho."""
    return GaussianCopulaT(np.array([mu_B, 0.0]), s**2 * np.outer(std, std) * np.array([[1, rho], [rho, 1]]), nu)


def copula_velocity(x, param, std, rho=0.0, nu=NU):
    """(n, 2) velocity v(x) = d/dtheta T_theta(w) at the fixed latent w = T_theta^-1(x), x (n, 2) MW, for the
    copula_t model x_i = scale_i T_nu^-1(Phi(z_i)), z = R^(1/2) w, w ~ N(0, I), scale_i = std_i sqrt((nu-2)/nu).

    T_theta is invertible, so this is also E[d_theta T | T = x]. Per unit of each parameter (MW per MW, unit s,
    unit rho, unit nu): bias_B (1, 0); log_s (d/ds at s = 1) x; rho, with the symmetric root of R so that neither
    bus is privileged (lmpsens uses Cholesky: same divergence, other v), dz = X R^(-1/2) z with
    R^(1/2) X + X R^(1/2) = dR = 1 1^T - I, and v_i = scale_i dz_i phi(z_i) / t_nu(y_i), y = x / scale;
    nu at fixed sd, v_i = scale_i (y_i / (nu (nu - 2)) - d_nu T_nu(y_i) / t_nu(y_i)).
    """
    import scipy.linalg
    from scipy import stats

    x = np.atleast_2d(np.asarray(x, float))
    if param == "bias_B":
        return np.tile([1.0, 0.0], (len(x), 1))
    if param == "log_s":
        return x.copy()
    scale = std * np.sqrt((nu - 2) / nu)
    y = x / scale
    tail = stats.t.sf(np.abs(y), nu)  # through the tail, for precision far out
    logt = stats.t.logpdf(y, nu)
    if param == "nu":
        h = 1e-5 * nu  # central difference: d_nu T_nu has no closed form
        dT = -np.sign(y) * (stats.t.sf(np.abs(y), nu + h) - stats.t.sf(np.abs(y), nu - h)) / (2 * h)
        return scale * (y / (nu * (nu - 2)) - dT * np.exp(-logt))
    z = np.sign(y) * stats.norm.isf(tail)
    S = scipy.linalg.sqrtm(np.array([[1.0, rho], [rho, 1.0]])).real
    X = scipy.linalg.solve_sylvester(S, S, np.array([[0.0, 1.0], [1.0, 0.0]]))
    dz = z @ np.linalg.solve(S, X.T)  # row n: X S^-1 z_n (S symmetric)
    return scale * dz * np.exp(stats.norm.logpdf(z) - logt)


def segment_flux(dist, a, b, n, vel, n_nodes=2001, h=2.0):
    """Phi = int p v.n dS over the segment a -> b (2,) (MW) with unit normal n (2,), and (2,) the point where
    the crossing rate |p v.n| per unit length peaks. Trapezoid rule in u, s = s0 + h sinh(u) (MW along the
    segment, s0 its point nearest the forecast), which resolves the peak and the power-law tails alike."""
    L = np.linalg.norm(b - a)
    t = (b - a) / L
    s0 = np.clip(-(a @ t), 0.0, L)
    u = np.linspace(np.arcsinh(-s0 / h), np.arcsinh((L - s0) / h), n_nodes)
    q = a + (s0 + h * np.sinh(u))[:, None] * t
    rate = np.exp(dist.logpdf(q)) * (vel(q) @ n)
    return np.trapezoid(rate * h * np.cosh(u), u), q[np.argmax(np.abs(rate))]


def facet_terms(dist, fac, lmp, vel):
    """One row per facet of fac (region < nb, one neighbour): flux Phi from region to nb, term = jump x Phi
    ($/MWh per unit theta), the peak crossing point and the normal (outward of region)."""
    rows = []
    for f in fac.itertuples():
        n = np.array([f.n_B, f.n_D])
        phi, point = segment_flux(dist, *np.array(f.vertices).reshape(2, 2), n, vel)
        rows.append(dict(region=f.region, nb=f.nb, label=f.label, flux=phi, term=(lmp[f.nb] - lmp[f.region]) * phi,
                         point=point, normal=n))
    return pd.DataFrame(rows)


def region_flux_sum(dist, polys, prices, vel):
    """dE/dtheta = sum_r lam_r dP(R_r)/dtheta = -sum_r lam_r oint p v.n_out dS over convex polygons (V, 2), prices (R,).
    Overlapping regions with equal LMPs (mass ~1e-7) are not corrected for."""
    total = 0.0
    for poly, lam in zip(polys, prices):
        poly = poly[np.argsort(np.arctan2(*(poly - poly.mean(0)).T[::-1]))]  # counterclockwise
        for a, b in zip(poly, np.roll(poly, -1, axis=0)):
            t = (b - a) / np.linalg.norm(b - a)
            total -= lam * segment_flux(dist, a, b, np.array([t[1], -t[0]]), vel)[0]
    return total


def continuity_residual(std, param, x, h_x=1e-3):
    """max |d_theta p + div(p v)| / max |d_theta p| over points x (n, 2) MW, both by central differences:
    d_theta p of the closed-form copula_t density, div(p v) of copula_velocity with steps h_x sd."""
    th0, h = {"bias_B": (0.0, 1e-3), "log_s": (0.0, 1e-4), "rho": (0.0, 1e-4), "nu": (NU, 1e-3)}[param]
    key = {"bias_B": "mu_B", "log_s": "s", "rho": "rho", "nu": "nu"}[param]
    f = (lambda t: np.exp(t)) if param == "log_s" else (lambda t: t)
    dp = (np.exp(copula_t(std, **{key: f(th0 + h)}).logpdf(x))
          - np.exp(copula_t(std, **{key: f(th0 - h)}).logpdf(x))) / (2 * h)
    d, div = copula_t(std), np.zeros(len(x))
    for i in range(2):
        e = np.zeros(2)
        e[i] = h_x * std[i]
        div += (np.exp(d.logpdf(x + e)) * copula_velocity(x + e, param, std)[:, i]
                - np.exp(d.logpdf(x - e)) * copula_velocity(x - e, param, std)[:, i]) / (2 * e[i])
    return np.abs(dp + div).max() / np.abs(dp).max()


def velocity_panel(ax, dist, vel, polys, prices, fac0, lmp, field, density, window, tag):
    """One panel of the velocity schematic: price regions, the velocity field of vel, the 39.35 / 86.47 / 98.89% contours of
    dist, and coloured arrows through the (up to two) boundaries with the largest price jump x flux terms, in
    the direction probability crosses: orange toward a higher price, blue toward a lower one.
    field = (points (K, 2), arrow scale); density = (xb, xd, dens, levels) as for plots.mass_contours."""
    grid, scale = field
    plots.region_polygons(ax, polys, prices, window)
    plots.velocity_field(ax, grid, vel(grid), scale)
    plots.mass_contours(ax, *density)
    terms = facet_terms(dist, fac0, lmp, vel)
    terms = terms.reindex(terms.term.abs().sort_values(ascending=False).index)
    print(f"{tag}: largest terms", ", ".join(f"{r.label} {r.region}->{r.nb} {r.term:+.4f}"
                                             for r in terms.head(4).itertuples()), f"(sum {terms.term.sum():+.5f})")
    # terms at least a quarter of the largest, skipping one whose mark would sit on a larger one's (Sundance at 0
    # next to Brighton at max, which always share its sign)
    keep, big = [], terms.term.abs().iloc[0]
    for i, r in terms.iterrows():
        if (len(keep) < 2 and abs(r.term) >= 0.25 * big
                and all(np.linalg.norm(r.point - terms.point[j]) > 15 for j in keep)):
            keep.append(i)
    top = terms.loc[keep]
    plots.crossing_marks(ax, np.stack(top.point), np.sign(top.flux.to_numpy())[:, None] * np.stack(top.normal),
                         ["#c2410c" if t > 0 else C1 for t in top.term])


def gaussian_velocity(x, param):
    """(n, 2) velocity of Gaussian errors x (n, 2) MW per unit of the parameter: bias_B (1, 0); log_s (s = 1) x."""
    x = np.atleast_2d(np.asarray(x, float))
    return np.tile([1.0, 0.0], (len(x), 1)) if param == "bias_B" else x.copy()


def mass_levels(dens, cell, masses):
    """Density levels whose upper sets hold each probability in masses, from dens on a grid with cell area
    `cell` (MW^2) wide enough to hold nearly all of it; returned increasing, as contour expects."""
    d = np.sort(dens.ravel())[::-1]
    cum = np.cumsum(d) * cell
    assert cum[-1] > max(masses) + 1e-3, f"grid holds only {cum[-1]:.4f} of the probability"
    return np.sort([d[np.searchsorted(cum, m)] for m in masses])


def main(formats, check=False):
    paper_fonts()
    con = pd.read_parquet(OUT / "contributions.parquet")
    sens = pd.read_parquet(OUT / "sensitivities.parquet")
    reg = pd.read_parquet(OUT / "regions.parquet").query("dim == 2").set_index("region")
    fac = pd.read_parquet(OUT / "facets.parquet").query("dim == 2")
    fac = fac[fac.neighbors.map(len) == 1].assign(nb=lambda d: d.neighbors.map(lambda v: v[0]))
    window = (-150, 150, -150, 150)
    plevels = price_levels()
    polys = [np.array(v).reshape(-1, 2) for v in reg.vertices]

    # 0. how samples move as each parameter rises, in one model (t4 copula, rho = 0): the velocity of its latent
    # map (copula_velocity). Parallel for a bias, radial for the spread, a stretch along the diagonal for rho, and
    # for nu (fixed sd) out of the centre and in from the far tails, into the shoulders. Marked: the three boundaries
    # with the largest terms jump x flux, by an arrow through the point where the most probability crosses, the
    # way it crosses: orange toward a higher price, blue toward a lower one.
    std = STD_FRAC * FORECAST[[1, 3]]
    dist0 = copula_t(std)
    win0 = (-200, 200, -200, 200)
    g = np.arange(-180, 181, 20.0)
    grid = np.array([(x, y) for x in g for y in g if (x, y) != (0, 0)])
    xb, xd = np.arange(-10 * std[0], 10 * std[0] + 0.5, 1.0), np.arange(-10 * std[1], 10 * std[1] + 0.5, 1.0)
    dens = np.exp(dist0.logpdf(np.stack(np.meshgrid(xb, xd, indexing="ij"), -1).reshape(-1, 2))).reshape(len(xb), -1)
    levels = mass_levels(dens, 1.0, MASSES)
    fac0 = fac[fac.region < fac.nb]
    panels = (("bias_B", "bias $\\mu_B$: parallel", 14.0), ("log_s", "spread $s$: radial", 0.3),
              ("rho", "correlation $\\rho$: stretch along the diagonal", 0.2),
              ("nu", "tail index $\\nu$: into the shoulders", 2.5))
    fig, axes = new_fig(2, 2, figsize=(6.5, 6.3), sharex=True, sharey=True, layout="constrained")
    for ax, (p, title, scale) in zip(axes.ravel(), panels):
        vel = lambda q, p=p: copula_velocity(q, p, std)  # noqa: E731
        velocity_panel(ax, dist0, vel, polys, reg.lmp_B.to_numpy(), fac0, reg.lmp_B, (grid, scale), (xb, xd, dens, levels),
                       win0, f"fig 0, {p}")
        ax.set_title(title)
    for ax in axes[-1]:
        ax.set_xlabel("load error at B (MW)")
    for ax in axes[:, 0]:
        ax.set_ylabel("load error at D (MW)")
    fig.suptitle(f"$t_{{{NU:g}}}$ copula, $\\rho = 0$: how samples move as each parameter increases")
    plots.price_colorbar(fig, axes, shrink=0.6)
    for ext in formats:
        fig.savefig(OUT / f"fig0_velocity_schematic.{ext}", dpi=160)
    if check:
        rng = np.random.default_rng(FIG0_SEED)
        x = rng.uniform(-4, 4, size=(400, 2)) * std
        exact = sens[(sens.dim == 2) & (sens.family == f"t{NU:g}") & (sens.rho == 0) & (sens.method == "exact")]
        exact = exact.set_index("param").value
        for p in FIG0_PARAMS:
            vel = lambda q, p=p: copula_velocity(q, p, std)  # noqa: E731
            tot = region_flux_sum(dist0, polys, reg.lmp_B.to_numpy(), vel)
            print(f"check {p:6s} continuity residual {continuity_residual(std, p, x):.1e} (400 points, seed "
                  f"{FIG0_SEED}); region flux sum {tot:+.6f} vs exact {exact[p]:+.6f}, rel {(tot - exact[p]) / abs(exact[p]):+.1e}")

    # 0b. the same for Gaussian errors, with only the mean and the scale: for the notes' first section
    gauss = MvGaussian(np.zeros(2), np.diag(std**2))
    dens_g = np.exp(gauss.logpdf(np.stack(np.meshgrid(xb, xd, indexing="ij"), -1).reshape(-1, 2))).reshape(len(xb), -1)
    levels_g = mass_levels(dens_g, 1.0, MASSES)
    fig, axes = new_fig(1, 2, figsize=(6.5, 3.5), sharex=True, sharey=True, layout="constrained")
    for ax, (p, title, scale) in zip(axes, (("bias_B", "Mean $\\mu$", 14.0), ("log_s", "Scale $s$", 0.3))):
        vel = lambda q, p=p: gaussian_velocity(q, p)  # noqa: E731
        velocity_panel(ax, gauss, vel, polys, reg.lmp_B.to_numpy(), fac0, reg.lmp_B, (grid, scale),
                       (xb, xd, dens_g, levels_g), win0, f"fig 0 Gaussian, {p}")
        ax.set_title(title)
        ax.set_xlabel("error at B (MW)")
    axes[0].set_ylabel("error at D (MW)")
    plots.price_colorbar(fig, axes, shrink=0.8)
    for ext in formats:
        fig.savefig(OUT / f"fig0_velocity_gaussian.{ext}", dpi=160)

    # 1. which boundaries carry dE[LMP_B]/dtheta, 2-D at rho = 0: each boundary's contribution, price jump x flux
    c2 = con[(con.dim == 2) & (con.rho == 0) & con.family.isin(list(FAMILY_2D))]
    params = [("bias_B", "bias at B", "$\\partial E/\\partial \\mu_B$ (\\$/MWh/MW)"),
              ("bias_D", "bias at D", "$\\partial E/\\partial \\mu_D$ (\\$/MWh/MW)"),
              ("log_s", "spread $s$", "$\\partial E/\\partial s$ (\\$/MWh)")]
    w = c2.pivot_table(index=["boundary", "layer", "label", "lmp_from", "lmp_to"], columns=["param", "family"],
                       values="value", aggfunc="sum").fillna(0.0)
    big = (w.abs() >= 0.02 * w.abs().max()).any(axis=1) & (w.index.get_level_values("boundary") != "overlaps")
    shown, rest = w[big].sort_index(level=["layer", "lmp_from"]), w[~big].sum()
    names = [f"{EVENT.get(lab, lab)} ({a:.2f} → {b:.2f})" for _, _, lab, a, b in shown.index]
    layer = shown.index.get_level_values("layer").to_numpy()
    rules = [i for i in range(1, len(layer)) if layer[i] != layer[i - 1]] + [len(layer), len(layer) + 1]
    fig, axes = new_fig(1, 3, figsize=(6.5, 3.0), sharey=True, layout="constrained")
    for ax, (p, title, xlabel) in zip(axes, params):
        series = {lab: np.r_[shown[(p, fam)].to_numpy(), rest[p, fam], w[(p, fam)].sum()]
                  for fam, lab in FAMILY_2D.items()}
        plots.grouped_hbars(ax, names + ["all other boundaries", "total"], series,
                            colors={lab: FAMILY_COLOR[fam] for fam, lab in FAMILY_2D.items()}, rules=rules)
        ax.set_title(title)
        ax.set_xlabel(xlabel)
    y = len(names) + 1 - np.arange(len(names))
    for L in np.unique(layer):
        axes[-1].annotate(f"layer {L}", (1, y[layer == L].mean()), xycoords=("axes fraction", "data"), xytext=(4, 0),
                          textcoords="offset points", va="center", color=INK2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=2)
    for ext in formats:
        fig.savefig(OUT / f"fig1_boundary_terms.{ext}", dpi=160)

    # 2. equal budgets, 2-D t4 at rho = 0: relative error against OPF solves
    s = sens[(sens.dim == 2) & (sens.family == "t4") & (sens.rho == 0)].set_index(["param", "method"])
    n = 2.0 ** np.arange(5, 21)
    series, colors = {}, {}
    for p, label, c in (("bias_B", "bias at B", C1), ("log_s", "spread $s$", C2)):
        exact = abs(s.value[p, "exact"])
        lr_se = s.se[p, "lr"] * np.sqrt(2**LR_LOG2N / n) / exact
        series[f"likelihood ratio, {label}"], colors[f"likelihood ratio, {label}"] = (n, lr_se), c
        nf = s.solves[p, "flux"]
        err = abs(s.value[p, "flux"] - s.value[p, "exact"]) / exact
        series[f"boundary flux, {label}"], colors[f"boundary flux, {label}"] = (np.array([nf]), np.array([err])), c
    fig, ax = new_fig(figsize=(4.2, 3.0), layout="constrained")
    plots.convergence(ax, series, colors=colors, dashed=[k for k in series if k.startswith("likelihood")])
    ax.set_ylabel("relative error")
    ax.legend(loc="lower right")
    for ext in formats:
        fig.savefig(OUT / f"fig2_budget.{ext}", dpi=160)

    # 3. sensitivities of E[LMP_B] against the error correlation: flux for bias and spread, exact (2-D) or
    # spherical-radial (3-D) for rho and nu
    fam_label = {"Gaussian": "Gaussian", "t4": "$t_4$ copula", "t4 elliptical": "elliptical $t_4$"}
    panels = [("bias_B", "bias at B", "$\\partial E/\\partial \\mu_B$ (\\$/MWh/MW)"),
              ("log_s", "spread $s$", "$\\partial E/\\partial s$ (\\$/MWh)"),
              ("rho", "correlation $\\rho$", "$\\partial E/\\partial \\rho$ (\\$/MWh)"),
              ("nu", "tail index $\\nu$", "$\\partial E/\\partial \\nu$ (\\$/MWh)")]
    best = sens[sens.method.isin(["flux", "exact", "rays"])].copy()
    best["rank"] = best.method.map({"flux": 0, "exact": 1, "rays": 2})
    best = best.sort_values("rank").drop_duplicates(["dim", "family", "rho", "param"])
    fig, axes = new_fig(2, 2, figsize=(6.5, 4.6), sharex=True, layout="constrained")
    axes = axes.ravel()
    for ax, (p, title, ylabel) in zip(axes, panels):
        series, colors, dashed = {}, {}, []
        for fam in fam_label:
            for d in (3, 2):
                g = best[(best.dim == d) & (best.family == fam) & (best.param == p)].sort_values("rho")
                if g.empty:
                    continue
                key = f"{fam_label[fam]}, {d}-D"
                series[key], colors[key] = (g.rho.to_numpy(), g.value.to_numpy()), FAMILY_COLOR[fam]
                if d == 2:
                    dashed.append(key)
        plots.curves(ax, series, colors=colors, logx=False, dashed=dashed, markers=True)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xticks([0, 0.5, 0.9])
        if ax in axes[2:]:
            ax.set_xlabel("error correlation $\\rho$")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
    entries = {lab: h for ax in axes for h, lab in zip(*ax.get_legend_handles_labels())}
    fig.legend(entries.values(), entries.keys(), loc="outside lower center", ncol=3)
    for ext in formats:
        fig.savefig(OUT / f"fig3_sensitivities.{ext}", dpi=160)

    # 4. the boundary terms of figure 1 on the 2-D region map: arrowheads along each boundary point the way
    # probability crosses it as the parameter increases, in number proportional to the boundary's term
    # one head's nominal area (MW^2) stands for `per_arrow` of contribution: $/MWh per MW (bias), $/MWh (spread).
    # A boundary gets round(term / per_arrow) heads (at least one) whose combined area is exactly
    # term x head_area / per_arrow, so each head is a little larger or smaller than nominal
    head_area = 100.0
    std4 = STD_FRAC * FORECAST[[1, 3]]
    xb4, xd4 = np.arange(-12 * std4[0], 12 * std4[0] + 0.5, 1.0), np.arange(-12 * std4[1], 12 * std4[1] + 0.5, 1.0)
    pts4 = np.stack(np.meshgrid(xb4, xd4, indexing="ij"), -1).reshape(-1, 2)
    dists4 = {"Gaussian": MvGaussian(np.zeros(2), np.diag(std4**2)), "t4": copula_t(std4)}
    dens4 = {k: np.exp(v.logpdf(pts4)).reshape(len(xb4), -1) for k, v in dists4.items()}
    levels4 = {k: mass_levels(v, 1.0, MASSES) for k, v in dens4.items()}
    per_arrow = {"bias_B": 0.005, "bias_D": 0.005, "log_s": 0.1}
    models = ("Gaussian", "t4")
    fig, axes = new_fig(len(models), 3, figsize=(6.5, 4.5), sharex=True, sharey=True, layout="constrained")
    checks = []
    for ax in axes.ravel():
        ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    for i, fam in enumerate(models):
        for j, (p, title, _) in enumerate(params):
            ax = axes[i, j]
            plots.region_polygons(ax, polys, reg.lmp_B.to_numpy(), window)
            c = con[(con.dim == 2) & (con.rho == 0) & (con.family == fam) & (con.param == p)]
            c = c[c.boundary != "overlaps"]
            segs, dirs, cnt, cols, area = [], [], [], [], []
            for _, r in c.iterrows():
                a, b = (int(t) for t in r.boundary.strip("()").split(","))
                f = fac[(fac.region == a) & (fac.nb == b)]
                if b < 0 or f.empty or abs(r.value) < 1e-12:
                    continue
                jump = reg.lmp_B[b] - reg.lmp_B[a]
                if abs(jump) < 1e-9:
                    continue
                f = f.iloc[0]
                n = np.array([f.n_B, f.n_D])  # unit normal out of region a, towards b
                move = r.value / jump  # sign: probability moves a -> b if positive
                expect = n[{"bias_B": 0, "bias_D": 1}[p]] if p != "log_s" else f.offset
                assert move * expect >= -1e-9 * abs(move), (fam, p, r.boundary)  # geometry agrees with the sign
                segs.append(np.array(f.vertices).reshape(2, 2))
                dirs.append(n if move > 0 else -n)
                cnt.append(max(1, int(round(abs(r.value) / per_arrow[p]))))
                area.append(abs(r.value) / per_arrow[p] * head_area)
                cols.append("#c2410c" if r.value > 0 else C1)
            n_before = len(ax.patches)
            plots.boundary_arrows(ax, segs, dirs, cnt, cols, window, area)
            # check in display space: each drawn head (base midpoint -> tip) must have a positive dot product
            # with the unit normal of its boundary, oriented the way probability crosses it
            checks.append((ax, fam, p, ax.patches[n_before:], segs, dirs, cnt))
            plots.mass_contours(ax, xb4, xd4, dens4[fam], levels4[fam])
            if i == 0:
                unit = f"{per_arrow[p]:g} \\$/MWh" + ("" if p == "log_s" else "/MW")
                ax.set_title(title, pad=14)
                ax.annotate(f"heads: {head_area:g} MW$^2$ = {unit}", (0.5, 1.01), xycoords="axes fraction",
                            ha="center", va="bottom", fontsize="x-small", color=INK2)
            ax.set_xlabel("load error at B (MW)") if i == len(models) - 1 else None
            ax.set_ylabel(f"{FAMILY_2D[fam]}\nload error at D (MW)") if j == 0 else None
    plots.price_colorbar(fig, axes, shrink=0.8)
    fig.canvas.draw()
    for ax, fam, p, patches, segs, dirs, cnt in checks:
        heads, dots = iter(patches), []
        for sg, d, n_ in zip(segs, dirs, cnt):
            for _ in range(n_ if plots.clip_segment(*sg, window) is not None else 0):
                v = next(heads).get_xy()[:3]
                tip, base = ax.transData.transform(v[0]), ax.transData.transform(v[1:].mean(0))
                dn = ax.transData.transform(d) - ax.transData.transform([0, 0])
                dots.append(np.dot(tip - base, dn) / np.linalg.norm(tip - base) / np.linalg.norm(dn))
        print(f"{fam:8s} {p:7s} heads {len(dots):3d}  min cos(drawn, crossing normal) = {min(dots, default=1):.3f}")
    for ext in formats:
        fig.savefig(OUT / f"fig4_boundary_arrows.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    parser.add_argument("--check", action="store_true", help="check the fig 0 velocities (continuity, flux sums)")
    args = parser.parse_args()
    main(("pdf", "png") if args.png else ("pdf",), check=args.check)
