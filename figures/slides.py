"""Slide-sized variants of the figures used in notes/slides.tex, each saved as <name>_slide.pdf next to its original.

Run:  uv run python figures/slides.py [--png] [name ...]

Drawn at their final printed size (half column 2.8 x 2.6 in, full width 5.6 x 2.7 in), so \\includegraphics needs no
width or height. Fewer panels and larger text than the paper versions. With MPLBACKEND=Agg nothing is shown.
"""

import argparse
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.colors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from experiments import pjm5_models as pm
from experiments.pjm5_models import NU, SEED, STD_FRAC
from figures import pjm5_models as fm
from experiments import pjm5_estimation as pe
from experiments import pjm5_risk as pr
from figures import pjm5_risk as fr
from figures import pjm5_flux as ff
from figures import nyiso_errors_overview as fn
from figures import plots
from figures.style import C1, C2, C3, INK, INK2, new_fig, slide_fonts, style, SURFACE
from lmpsens.distributions import Gaussian, GaussianCopulaT, MvGaussian, MvStudentT, SkewT, StudentT

ROOT = Path(__file__).resolve().parents[1] / "results"
FIGURES = {}


def figure(f):
    """Register a figure function under its name."""
    FIGURES[f.__name__] = f
    return f


def save(fig, folder, name, formats):
    fig.savefig(ROOT / folder / f"{name}_slide.pdf", dpi=160) if "pdf" in formats else None
    if "png" in formats:
        fig.savefig(ROOT / folder / f"{name}_slide.png", dpi=160)


@figure
def network_base_case(formats):
    """5-bus base case: buses, lines, offers and loads (half width)."""
    fig, ax = new_fig(figsize=(2.8, 2.6))
    pos = {"A": (0.0, 1.0), "B": (0.9, 1.7), "C": (1.8, 1.0), "D": (1.45, 0.0), "E": (0.35, 0.0)}
    lines = [("A", "B"), ("B", "C"), ("C", "D"), ("D", "E"), ("E", "A"), ("A", "D")]
    f = pm.CASES[pm.CASE]["forecast"]
    plots.network_diagram(
        ax, pos, lines,
        gens={"A": ("Alta $14\nPark City $15", (-0.15, 0.75)), "E": ("Brighton $10", (-0.15, -0.6)),
              "C": ("Solitude $100", (0.55, -0.5)), "D": ("Sundance $35", (1.0, -0.05))},
        loads={"B": (f"{f[0]:.0f} MW", (0.0, 0.65)), "C": (f"{f[1]:.0f} MW", (0.8, 0.3)),
               "D": (f"{f[2]:.0f} MW", (0.0, -0.65))},
        limits={("A", "B"): "400 MW", ("D", "E"): ("240 MW", (0.0, -0.22))})
    ax.set_xlim(-0.9, 3.1), ax.set_ylim(-1.0, 2.4)
    fig.subplots_adjust(0, 0, 1, 1)
    save(fig, "pjm5_models", "network_base_case", formats)


@figure
def fig1_region_maps(formats):
    """Price regions at the first and the chosen operating point (full width)."""
    cm = pd.read_parquet(ROOT / "pjm5_models" / "candidate_maps.parquet")
    groups = list(cm.groupby("point", sort=False))
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.3), sharey=True, layout="constrained")
    for ax, (name, d) in zip(axes, [groups[0], groups[2]]):
        x, y = np.unique(d.xi_B), np.unique(d.xi_D)
        price = d.set_index(["xi_B", "xi_D"]).lmp_B.unstack().loc[x, y].to_numpy()
        plots.region_map(ax, x, y, price)
        f = d.iloc[0]
        ax.set_title(f"load B/C/D = {f.f_B:.0f}/{f.f_C:.0f}/{f.f_D:.0f} MW", fontsize=9)
        ax.set_xlabel("$\\xi_B$ (MW)")
    axes[0].set_ylabel("$\\xi_D$ (MW)")
    cb = plots.price_colorbar(fig, axes, label="$\\lambda_B$ (\\$/MWh)", shrink=0.9)
    cb.ax.tick_params(labelsize=9)
    save(fig, "pjm5_models", "fig1_region_maps", formats)


@figure
def price_regions(formats):
    """Base-case price regions in the (B, D) load-error plane, no density and no forecast mark (a little over half width)."""
    reg, fac, polys = flux_inputs()
    fig, ax = new_fig(figsize=(3.2, 2.75), layout="constrained")
    region_fill(ax, polys, reg, fac)
    ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    ax.set_xlabel("$\\xi_B$ (MW)"), ax.set_ylabel("$\\xi_D$ (MW)")
    plots.price_colorbar(fig, ax, label="$\\lambda_B$ (\\$/MWh)", shrink=0.75)
    save(fig, "pjm5_models", "price_regions", formats)


@figure
def fig2_copula(formats):
    """Density contours of the three rho = 0 error models (full width)."""
    g = np.linspace(-6, 6, 481)
    G = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    levels = 10.0 ** np.arange(-6, 0)
    rng = np.random.default_rng(SEED)
    models = [("Gaussian", MvGaussian(np.zeros(2), np.eye(2))),
              ("$t_4$ copula", GaussianCopulaT(np.zeros(2), np.eye(2), NU)),
              ("elliptical $t_4$", MvStudentT(np.zeros(2), np.eye(2), NU))]
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.3), sharey=True, layout="constrained")
    for ax, (title, d) in zip(axes, models):
        x = d.sample(1_000_000, rng)
        both = np.mean((np.abs(x) > 3).all(1))
        plots.density_contours(ax, g, g, np.exp(d.logpdf(G)).reshape(len(g), len(g)), levels,
                               fmt=lambda v: f"$10^{{{np.log10(v):.0f}}}$", clabel_size=8)
        ax.set_title(title)
        ax.set_xticks([-6, 0, 6]), ax.set_yticks([-6, 0, 6])
        ax.set_xlabel(f"$\\xi_1$ (σ)\nP(both > 3σ) = {both:.0e}")
    axes[0].set_ylabel("$\\xi_2$ (σ)")
    save(fig, "pjm5_models", "fig2_copula", formats)


@figure
def fig1_exceedance(formats):
    """Expected excess E(LMP_B - c)+ above the middle threshold: tail index at rho = 0, and rho for t4 (full width)."""
    lm = fr.level_means(fr.DIM)
    c_grid = fr.C_GRID
    edge = sorted(pr.THRESHOLDS)[len(pr.THRESHOLDS) // 2]
    sel = c_grid >= edge
    panels = [({fr.TAIL_MODELS[f]: (f, 0.0) for f in fr.TAIL_MODELS}, {fr.TAIL_MODELS[f]: fr.TAIL_COLOR[f] for f in fr.TAIL_MODELS},
               "$t$ copula, $\\rho$ = 0")]
    keys = {f"$\\rho$ = {r:g}": ("t4", r) for r in (0.0, 0.5, 0.9)}
    panels.append((keys, dict(zip(keys, fr.SHADES["t4"])), "$t_4$ copula, over $\\rho$"))
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.3), sharey=True, layout="constrained")
    for ax, (keys, colors, title) in zip(axes, panels):
        series = {n: (c_grid[sel], fr.tail(lm[k][0], lm[k][2], c_grid, "excess")[sel, 0]) for n, k in keys.items()}
        plots.curves(ax, series, colors=colors, logx=False)
        ax.set_xlim(edge, c_grid[-1])
        ax.set_title(title)
        ax.set_xlabel("threshold c (\\$/MWh)")
        ax.legend(loc="upper right")
    axes[0].set_ylim(0, None)
    axes[0].set_ylabel("$E(\\lambda_B - c)^+$ (\\$/MWh)")
    save(fig, "pjm5_risk", "fig1_exceedance", formats)


def groups_table():
    g = pd.read_parquet(ROOT / "pjm5_estimation" / "groups.parquet")
    return g[(g.dim == pe.TAIL_DIM) & (g.n == pe.N_MAIN)]


@figure
def fig2_sensitivity_matrix(formats):
    """Estimation sd of three statistics by parameter group, Gaussian against t4 (full width)."""
    groups = groups_table()
    glabels = {"bias": "bias", "log_s": "spread", "rho": "corr.", "nu": "tail", "all": "joint"}
    fams = {"Gaussian": ("Gaussian", C1), "t4": ("$t_4$ copula", C2)}
    rows = [("E", "mean price"), (f"excess>{max(pr.THRESHOLDS):g}", f"excess over {max(pr.THRESHOLDS):g}"),
            (f"CVaR{max(pr.ALPHAS):g}", f"CVaR$_{{{max(pr.ALPHAS):g}}}$")]
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.3), sharey=True, layout="constrained")
    for ax, (q, qname) in zip(axes, rows):
        series = {}
        for fam, (name, _) in fams.items():
            sd = groups[(groups.model == f"{fam}, rho 0") & (groups.quantity == q)].set_index("group").sd
            series[name] = sd.reindex(list(glabels)).fillna(0.0).to_numpy()
        plots.grouped_hbars(ax, list(glabels.values()), series, colors={n: c for n, c in fams.values()}, rules=(4,))
        ax.set_title(qname, fontsize=9)
        ax.set_xlim(left=0)
        ax.set_xlabel("σ (\\$/MWh)")
        ax.xaxis.set_major_locator(plt.MaxNLocator(3))
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=2, frameon=False)
    save(fig, "pjm5_estimation", "fig2_sensitivity_matrix", formats)


@figure
def fig4_tail_body(formats):
    """Probability and expected excess at the middle threshold against tail weight, with estimation intervals (full width)."""
    groups = groups_table()
    tm = pe.tail_models()
    x = np.array([1 / nu for _, nu in tm])
    nu_ticks = ["$\\infty$" if nu == np.inf else f"{nu:g}" for _, nu in tm]
    c = sorted(pr.THRESHOLDS)[len(pr.THRESHOLDS) // 2]
    color = C2
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.1), sharex=True, layout="constrained")
    for ax, (q, ylabel) in zip(axes, ((f"P(>{c:g})", f"$P(\\lambda_B > {c:g})$"),
                                      (f"excess>{c:g}", f"$E(\\lambda_B - {c:g})^+$ (\\$/MWh)"))):
        g = groups[(groups.quantity == q) & (groups.group == "all")].set_index("model").loc[[m for m, _ in tm]]
        y, sd = g.value.to_numpy(), g.sd.to_numpy()
        ax.axhspan(y[0] - sd[0], y[0] + sd[0], color=color, alpha=0.1, lw=0)
        plots.band_curves(ax, x, {q: (y, y - sd, y + sd)}, colors={q: color})
        ax.set_xticks(x, nu_ticks)
        ax.set_xlim(-0.01, 0.26)
        ax.set_xlabel("tail index $\\nu$")
        ax.set_ylabel(ylabel)
    save(fig, "pjm5_estimation", "fig4_tail_body", formats)


def flux_inputs():
    """Region polygons, prices and facets of the 2-D base case, read from results/pjm5_flux."""
    reg = pd.read_parquet(ROOT / "pjm5_flux" / "regions.parquet").query("dim == 2").set_index("region")
    fac = pd.read_parquet(ROOT / "pjm5_flux" / "facets.parquet").query("dim == 2")
    fac = fac[fac.neighbors.map(len) == 1].assign(nb=lambda d: d.neighbors.map(lambda v: v[0]))
    polys = [np.array(v).reshape(-1, 2) for v in reg.vertices]
    return reg, fac, polys


def sort_ccw(poly):
    """Vertices (V, 2) ordered counterclockwise about their centroid."""
    c = poly.mean(0)
    return poly[np.argsort(np.arctan2(*(poly - c).T[::-1]))]


def region_fill(ax, polys, reg, fac, window=(-150, 150, -150, 150)):
    """The deck's one region style: plain price colours (as pjm5_models fig1_region_maps), thin ink lines only where the price jumps."""
    prices = reg.lmp_B.to_numpy()
    plots.region_polygons(ax, polys, prices, window, edges=False)
    jump = np.abs(prices[fac.nb.to_numpy()] - prices[fac.region.to_numpy()]) > 1e-9
    for v in fac[jump & (fac.region < fac.nb).to_numpy()].vertices:
        ax.plot(*np.array(v).reshape(2, 2).T, color=INK, lw=0.5, zorder=1.5)


def regions_hit(polys, pts):
    """Number of distinct regions visited by pts (n, 2) (MW): each is one OPF solve, cached; the first polygon containing a point wins."""
    import matplotlib.path

    todo, hit = np.ones(len(pts), bool), 0
    for poly in polys:
        inside = todo & matplotlib.path.Path(sort_ccw(poly)).contains_points(pts, radius=1e-9)
        hit += inside.any()
        todo &= ~inside
    return hit


@figure
def fig0_velocity_schematic(formats):
    """How samples move as the bias and the spread rise, t4 copula at rho = 0 (full width, 2 of the 4 panels)."""
    reg, fac, polys = flux_inputs()
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    dist0 = ff.copula_t(std)
    g = np.arange(-180, 181, 30.0)
    grid = np.array([(x, y) for x in g for y in g if (x, y) != (0, 0)])
    xb, xd = np.arange(-10 * std[0], 10 * std[0] + 0.5, 1.0), np.arange(-10 * std[1], 10 * std[1] + 0.5, 1.0)
    dens = np.exp(dist0.logpdf(np.stack(np.meshgrid(xb, xd, indexing="ij"), -1).reshape(-1, 2))).reshape(len(xb), -1)
    levels = ff.mass_levels(dens, 1.0, ff.MASSES)
    fac0 = fac[fac.region < fac.nb]
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.1), sharex=True, sharey=True, layout="constrained")
    for ax, (p, title, scale) in zip(axes, (("bias_B", "bias: samples shift", 14.0), ("log_s", "spread: samples spread out", 0.3))):
        vel = lambda q, p=p: ff.copula_velocity(q, p, std)  # noqa: E731
        ff.velocity_panel(ax, dist0, vel, polys, reg.lmp_B.to_numpy(), fac0, reg.lmp_B, (grid, scale), (xb, xd, dens, levels),
                          (-200, 200, -200, 200), f"slide fig 0, {p}")
        ax.set_title(title)
        ax.set_xlabel("$\\xi_B$ (MW)")
        ax.set_xticks([-150, 0, 150]), ax.set_yticks([-150, 0, 150])
    axes[0].set_ylabel("$\\xi_D$ (MW)")
    plots.price_colorbar(fig, axes, label="$\\lambda_B$ (\\$/MWh)", shrink=0.8)
    save(fig, "pjm5_flux", "fig0_velocity_schematic", formats)


@figure
def fig4_boundary_arrows(formats):
    """Boundary arrows for the spread, Gaussian against t4 copula (full width, 2 of the 6 panels)."""
    reg, fac, polys = flux_inputs()
    con = pd.read_parquet(ROOT / "pjm5_flux" / "contributions.parquet")
    window = (-150, 150, -150, 150)
    head_area, per_arrow, p = 100.0, 0.1, "log_s"
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    xb, xd = np.arange(-12 * std[0], 12 * std[0] + 0.5, 1.0), np.arange(-12 * std[1], 12 * std[1] + 0.5, 1.0)
    pts = np.stack(np.meshgrid(xb, xd, indexing="ij"), -1).reshape(-1, 2)
    dists = {"Gaussian": MvGaussian(np.zeros(2), np.diag(std**2)), "t4": ff.copula_t(std)}
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.1), sharex=True, sharey=True, layout="constrained")
    for ax, (fam, name) in zip(axes, (("Gaussian", "Gaussian"), ("t4", "$t_4$ copula"))):
        region_fill(ax, polys, reg, fac, window)
        dens = np.exp(dists[fam].logpdf(pts)).reshape(len(xb), -1)
        c = con[(con.dim == 2) & (con.rho == 0) & (con.family == fam) & (con.param == p) & (con.boundary != "overlaps")]
        segs, dirs, cnt, cols, area = [], [], [], [], []
        for _, r in c.iterrows():
            a, b = (int(t) for t in r.boundary.strip("()").split(","))
            f = fac[(fac.region == a) & (fac.nb == b)]
            jump = reg.lmp_B[b] - reg.lmp_B[a] if b >= 0 else 0.0
            if b < 0 or f.empty or abs(r.value) < 1e-12 or abs(jump) < 1e-9:
                continue
            f = f.iloc[0]
            n = np.array([f.n_B, f.n_D])
            segs.append(np.array(f.vertices).reshape(2, 2))
            dirs.append(n if r.value / jump > 0 else -n)
            cnt.append(max(1, int(round(abs(r.value) / per_arrow))))
            area.append(abs(r.value) / per_arrow * head_area)
            cols.append("#c2410c" if r.value > 0 else C1)
        plots.boundary_arrows(ax, segs, dirs, cnt, cols, window, area)
        plots.mass_contours(ax, xb, xd, dens, ff.mass_levels(dens, 1.0, ff.MASSES))
        ax.set_title(name)
        ax.set_xlabel("$\\xi_B$ (MW)")
        ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    axes[0].set_ylabel("$\\xi_D$ (MW)")
    plots.price_colorbar(fig, axes, label="$\\lambda_B$ (\\$/MWh)", shrink=0.8)
    save(fig, "pjm5_flux", "fig4_boundary_arrows", formats)


@figure
def fig3_sensitivities(formats):
    """Sensitivity of the mean price to the bias, spread and correlation across rho (full width, 3 of the 4 panels)."""
    sens = pd.read_parquet(ROOT / "pjm5_flux" / "sensitivities.parquet")
    best = sens[sens.method.isin(["flux", "exact", "rays"])].copy()
    best["rank"] = best.method.map({"flux": 0, "exact": 1, "rays": 2})
    best = best.sort_values("rank").drop_duplicates(["dim", "family", "rho", "param"])
    fams = {"Gaussian": ("Gaussian", C1), "t4": ("$t_4$ copula", C2)}
    panels = (("bias_B", "bias at B", "$\\partial E/\\partial \\mu_B$"), ("log_s", "spread", "$\\partial E/\\partial s$"),
              ("nu", "tail index", "$\\partial E/\\partial \\nu$"))
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.3), layout="constrained")
    for ax, (p, title, ylabel) in zip(axes, panels):
        series, colors = {}, {}
        for fam, (name, col) in fams.items():
            g = best[(best.dim == 3) & (best.family == fam) & (best.param == p)].sort_values("rho")
            if not g.empty:
                series[name], colors[name] = (g.rho.to_numpy(), g.value.to_numpy()), col
        plots.curves(ax, series, colors=colors, logx=False, markers=True)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xticks([0, 0.5, 0.9])
        ax.set_xlabel("correlation $\\rho$")
        ax.set_ylabel(ylabel + " (\\$/MWh)" if p != "bias_B" else ylabel + " (\\$/MWh/MW)")
        ax.set_title(title)
    entries = {lab: h for ax in axes for h, lab in zip(*ax.get_legend_handles_labels())}
    for ax in axes:
        if ax.get_legend():
            ax.get_legend().remove()
    fig.legend(entries.values(), entries.keys(), loc="outside lower center", ncol=2, frameon=False)
    save(fig, "pjm5_flux", "fig3_sensitivities", formats)


@figure
def fig0_data(formats):
    """One week of NYC load and the pooled standardised errors against Gaussian and Student-t (full width)."""
    out, out_p = ROOT / "nyiso_errors", ROOT / "nyiso_params"
    errors = pd.read_parquet(out / "errors.parquet")
    fig, (ax, bx) = new_fig(1, 2, figsize=(5.6, 2.3), layout="constrained")
    week = errors[(errors.zone == "NYC") & (errors.t >= "2025-06-23") & (errors.t < "2025-06-30")]
    plots.time_lines(ax, week.t, [("actual", week.actual.to_numpy()), ("forecast", week.forecast.to_numpy())],
                     colors=[C1, C2], fontsize=9, loc="upper right")
    ax.set_ylabel("NYC load (MW)")
    ax.set_title("one week in June 2025")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.set_xticks(pd.date_range("2025-06-23", periods=4, freq="2D"))
    pooled = pd.read_parquet(out_p / "tail_pooled.parquet")
    nu = 1 / pooled[(pooled.grouping == "season") & (pooled.period != "year") & (pooled.zone == "all")
                    & (pooled.block != "all")].value.median()
    e = errors.assign(m=errors.t.dt.month)
    e["season"] = e.m.map(fn.SEASON)
    e["year"] = e.t.dt.year
    e["block"] = e.t.dt.hour // 4
    g = e.groupby(["zone", "season", "year", "block"]).error
    z = ((e.error - g.transform("mean")) / g.transform("std", ddof=0)).dropna().to_numpy()
    sc = np.sqrt((nu - 2) / nu)
    plots.log_histogram(bx, z, [("Gaussian", stats.norm.pdf), (f"Student-t, $\\nu$ = {nu:.1f}", lambda x: stats.t.pdf(x / sc, nu) / sc)],
                        colors=[INK2, C2], fontsize=9, loc="upper right")
    bx.set_ylim(top=1e3)
    bx.set_xlabel("standardised error")
    bx.set_ylabel("density")
    bx.set_title("all zones and hours")
    save(fig, "nyiso_errors", "fig0_data", formats)


@figure
def fig9_variation(formats):
    """Year-to-year sd against the estimation se of one season-year, for bias, spread and tail weight (full width)."""
    var = pd.read_parquet(ROOT / "nyiso_params" / "variation.parquet")
    sv = var[(var.grouping == "season") & (var.block == "all")]
    seasons = ["winter", "spring", "summer", "autumn"]
    plist = [("b", "bias / σ"), ("log_s", "σ / load (relative)"), ("inv_nu", "tail weight 1/$\\nu$")]
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.1), sharex=True, layout="constrained")
    for ax, (par, label) in zip(axes, plist):
        x = sv[(sv.parameter == par) & sv.zone.isin(fn.ZONES)]
        tau = [np.sqrt(max(x[x.period == s].tau2.mean(), 0)) for s in seasons]
        se = [x[x.period == s].se.median() for s in seasons]
        plots.grouped_dots(ax, [s[:3] for s in seasons], [("year-to-year σ", tau, None), ("se of one season-year", se, None)],
                           colors=[C1, C2])
        ax.set_title(label)
        ax.set_ylim(bottom=0)
        ax.get_legend() and ax.get_legend().remove()
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=2, frameon=False)
    save(fig, "nyiso_params", "fig9_variation", formats)


@figure
def fig15_qq_families_deviation(formats):
    """Empirical minus fitted quantile for NORTH and NYC, three families (half width)."""
    qf = pd.read_parquet(ROOT / "nyiso_params" / "qq_families.parquet")
    fams = [("student", "Student-t"), ("skewt", "skew-t"), ("shash", "sinh-arcsinh")]
    fig, axes = new_fig(2, 1, figsize=(2.8, 2.6), sharex=True, sharey=True, layout="constrained")
    for ax, zone in zip(axes, ("NORTH", "NYC")):
        d = {f: qf[(qf.zone == zone) & (qf.family == f)].sort_values("prob") for f, _ in fams}
        plots.quantile_deviation(ax, d["student"].prob.to_numpy(),
                                 [(lab, (d[f].empirical - d[f].fitted).to_numpy()) for f, lab in fams],
                                 se=d["student"].se.to_numpy(), colors=[C1, C2, C3])
        ax.set_ylim(-3, 3)
        ax.set_title(zone, fontsize=9, pad=2)
        if ax.get_legend():
            ax.get_legend().remove()
    axes[-1].set_xlabel("probability")
    fig.supylabel("empirical $-$ fitted (σ)", fontsize=8)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=1, frameon=False, fontsize=8)
    save(fig, "nyiso_params", "fig15_qq_families_deviation", formats)


@figure
def fig12_seasonal_curve(formats):
    """Monthly bias / sd by year with the smooth seasonal curve and quarter means, NYC and NORTH (full width)."""
    dep = pd.read_parquet(ROOT / "nyiso_params" / "departures.parquet")
    dep = dep[(dep.parameter == "b") & (dep.block == "all")]
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.3), sharey=True, layout="constrained")
    for ax, zone in zip(axes, ("NYC", "NORTH")):
        d = dep[dep.zone == zone]
        c = d.drop_duplicates("month").sort_values("month")
        steps = [(lo - 0.5, hi + 0.5, d[d.month.between(lo, hi)].value.mean()) for lo, hi in [(1, 3), (4, 6), (7, 9), (10, 12)]]
        plots.seasonal_curve_panel(ax, d.month.to_numpy(), d.year.to_numpy(), d.value.to_numpy(), c.curve.to_numpy(),
                                   c.curve_se.to_numpy(), steps=steps)
        ax.set_title(zone)
        ax.set_xticks(range(1, 13, 2))
        ax.set_xlabel("calendar month")
    axes[0].set_ylabel("bias / σ")
    save(fig, "nyiso_params", "fig12_seasonal_curve", formats)


@figure
def fig3_sensitivities_half(formats):
    """Sensitivity of the mean price to the bias and the spread across rho (half width, 2 panels stacked)."""
    sens = pd.read_parquet(ROOT / "pjm5_flux" / "sensitivities.parquet")
    best = sens[sens.method.isin(["flux", "exact", "rays"])].copy()
    best["rank"] = best.method.map({"flux": 0, "exact": 1, "rays": 2})
    best = best.sort_values("rank").drop_duplicates(["dim", "family", "rho", "param"])
    fams = {"Gaussian": ("Gaussian", C1), "t4": ("$t_4$ copula", C2)}
    panels = (("bias_B", "bias at B", "$\\partial E/\\partial \\mu_B$"), ("log_s", "spread", "$\\partial E/\\partial s$"))
    fig, axes = new_fig(2, 1, figsize=(2.8, 2.6), sharex=True, layout="constrained")
    for ax, (p, title, ylabel) in zip(axes, panels):
        series, colors = {}, {}
        for fam, (name, col) in fams.items():
            g = best[(best.dim == 3) & (best.family == fam) & (best.param == p)].sort_values("rho")
            series[name], colors[name] = (g.rho.to_numpy(), g.value.to_numpy()), col
        plots.curves(ax, series, colors=colors, logx=False, markers=True)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xticks([0, 0.5, 0.9])
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=9, pad=2)
        ax.legend(fontsize=8, loc="lower right" if p == "bias_B" else "best") if p == "bias_B" else ax.get_legend() and ax.get_legend().remove()
    axes[-1].set_xlabel("correlation $\\rho$")
    save(fig, "pjm5_flux", "fig3_sensitivities_half", formats)


@figure
def fig2_sensitivity_matrix_half(formats):
    """Estimation sd of the mean price by parameter group, Gaussian against t4 (half width)."""
    groups = groups_table()
    glabels = {"bias": "bias", "log_s": "spread", "rho": "corr.", "nu": "tail", "all": "joint"}
    fams = {"Gaussian": ("Gaussian", C1), "t4": ("$t_4$ copula", C2)}
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    series = {}
    for fam, (name, _) in fams.items():
        sd = groups[(groups.model == f"{fam}, rho 0") & (groups.quantity == "E")].set_index("group").sd
        series[name] = sd.reindex(list(glabels)).fillna(0.0).to_numpy()
    plots.grouped_hbars(ax, list(glabels.values()), series, colors={n: c for n, c in fams.values()}, rules=(4,))
    ax.set_title("mean price")
    ax.set_xlim(left=0)
    ax.set_xlabel("σ (\\$/MWh)")
    h, l = ax.get_legend_handles_labels()
    if ax.get_legend():
        ax.get_legend().remove()
    fig.legend(h, l, loc="outside lower center", ncol=2, frameon=False, fontsize=8)
    save(fig, "pjm5_estimation", "fig2_sensitivity_matrix_half", formats)


@figure
def fig4_tail_body_half(formats):
    """Expected excess over the middle threshold against tail index, with estimation intervals (half width)."""
    groups = groups_table()
    tm = pe.tail_models()
    x = np.array([1 / nu for _, nu in tm])
    c = sorted(pr.THRESHOLDS)[len(pr.THRESHOLDS) // 2]
    q = f"excess>{c:g}"
    g = groups[(groups.quantity == q) & (groups.group == "all")].set_index("model").loc[[m for m, _ in tm]]
    y, sd = g.value.to_numpy(), g.sd.to_numpy()
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    ax.axhspan(y[0] - sd[0], y[0] + sd[0], color=C2, alpha=0.1, lw=0)
    plots.band_curves(ax, x, {q: (y, y - sd, y + sd)}, colors={q: C2})
    ax.set_xticks(x[[0, 2, 3, 5]], ["$\\infty$", "16", "8", "4"])
    ax.set_xlim(-0.01, 0.26)
    ax.set_xlabel("tail index $\\nu$")
    ax.set_ylabel(f"$E(\\lambda_B - {c:g})^+$ (\\$/MWh)")
    save(fig, "pjm5_estimation", "fig4_tail_body_half", formats)

@figure
def fig16_departures(formats):
    """Standardised year-to-year departures against the Gaussian, bias, spread and correlation on one Q-Q (half width)."""
    qq = pd.read_parquet(ROOT / "nyiso_params" / "departure_qq.parquet")
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    for p, col, lab in [("b", C1, "bias / σ"), ("log_s", C2, "σ / load"), ("rho", C3, "correlation")]:
        q = qq[qq.parameter == p].sort_values("prob")
        plots.qq_band(ax, q.normal.to_numpy(), q.empirical.to_numpy(), q.se.to_numpy(), color=col, lim=4)
        ax.lines[-1].set_label(lab)
    ax.set_xlabel("Gaussian quantile")
    ax.set_ylabel("standardised departure")
    ax.legend(loc="upper left", frameon=False, fontsize=8, handlelength=1.2)
    save(fig, "nyiso_params", "fig16_departures", formats)


@figure
def fig17_departure_corr(formats):
    """Correlations of the year-to-year changes: over years, between zones, between parameters (half width)."""
    cr = pd.read_parquet(ROOT / "nyiso_params" / "departure_corr.parquet")
    labels, value, lo, hi, colors, rules = fn.corr_rows(cr)
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    plots.corr_dots(ax, labels, value, lo, hi, colors=colors, rules=rules)
    ax.set_xlim(-1, 1.08)
    ax.tick_params(axis="y", labelsize=8)
    ax.set_xlabel("correlation")
    save(fig, "nyiso_params", "fig17_departure_corr", formats)


def arrows_between(fig, axes, y=0.5):
    """Draw an arrow in the gap between neighbouring axes (needs the layout settled, so it draws once)."""
    from matplotlib.patches import FancyArrowPatch

    fig.canvas.draw()
    for a, b in zip(axes[:-1], axes[1:]):
        x0, x1 = a.get_position().x1, b.get_position().x0
        ya = a.get_position().y0 + y * a.get_position().height
        fig.add_artist(FancyArrowPatch((x0 + 0.004, ya), (x1 - 0.004, ya), transform=fig.transFigure, color=INK2,
                                       arrowstyle="-|>", mutation_scale=12, lw=1.4))


def slides1d():
    """Tables of experiments/pjm5_slides1d.py: steps (lo, hi, lmp_B), level probabilities, exceedance curves."""
    d = ROOT / "pjm5_slides1d"
    return pd.read_parquet(d / "steps.parquet"), pd.read_parquet(d / "levels.parquet"), pd.read_parquet(d / "exceedance.parquet")


SD_B = STD_FRAC * pm.FORECAST[pm.PRICE_BUS]  # 32 MW


@figure
def load_to_price(formats):
    """1-D at B: load density, price as a step function of load, and the resulting price distribution (full width)."""
    steps, levels, _ = slides1d()
    lev = levels[levels.family == "Gaussian"]
    lev = lev[(lev.prob > 1e-5) & (lev.lmp_B < 500)]
    f0 = pm.FORECAST[pm.PRICE_BUS]  # 320 MW
    x = np.linspace(-130, 130, 521)
    ticks = [f0 - 100, f0, f0 + 100]
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.3), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1, 1.05]))
    ax = axes[0]
    pdf = stats.norm.pdf(x, 0, SD_B)
    ax.fill_between(f0 + x, pdf, color=C1, alpha=0.25, lw=0)
    ax.plot(f0 + x, pdf, color=C1, lw=2)
    ax.set_ylim(0, None), ax.set_yticks([])
    ax.set_xlabel("load (MW)")
    ax.set_ylabel("Probability density")
    ax.set_title("uncertainty")
    ax.set_xticks(ticks)
    ax = axes[1]
    s = steps[(steps.hi > x[0]) & (steps.lo < x[-1])]
    for lo, hi, v in zip(s.lo, s.hi, s.lmp_B):
        seg = ([f0 + max(lo, x[0]), f0 + min(hi, x[-1])],)
        ax.hlines(v, *seg[0], color=INK, lw=3.6, zorder=2)  # ink under-stroke keeps pale levels visible
        ax.hlines(v, *seg[0], color=plots.price_colors(v), lw=2.4, zorder=3)
    ax.axvline(f0, color=INK2, lw=0.8, ls=":")
    ax.set_xlim(f0 + x[0], f0 + x[-1]), ax.set_ylim(8, 128)
    ax.set_xlabel("load (MW)")
    ax.set_ylabel("LMP (\\$/MWh)")
    ax.set_title("price function")
    ax.set_xticks(ticks)
    ax = axes[2]
    y = np.arange(len(lev))
    ax.barh(y, lev.prob, height=0.75, left=1e-5, color=plots.price_colors(lev.lmp_B.to_numpy()), ec=INK, lw=0.4)
    for yi, p in zip(y, lev.prob):
        ax.text(p * 1.6, yi, f"{p:.2g}" if p < 0.1 else f"{p:.2f}", va="center", fontsize=9, color=INK)
    ax.set_xscale("log"), ax.set_xlim(1e-5, 30)
    ax.set_xticks([1e-4, 1e-2, 1]), ax.set_yticks(y, [f"{v:.4g}" for v in lev.lmp_B])
    ax.set_xlabel("probability")
    ax.set_ylabel("LMP (\\$/MWh)")
    ax.set_title("price distribution")
    ax.grid(False)
    save(fig, "pjm5_slides1d", "load_to_price", formats)

@figure
def error_models_1d(formats):
    """Gaussian error at B against a bias, a wider spread, and heavier tails at the same sd (full width, 3 panels)."""
    x = np.linspace(-170, 170, 681)
    base = Gaussian(0.0, SD_B)
    t4 = StudentT(0.0, SD_B * np.sqrt((NU - 2) / NU), NU)
    pdf = lambda dist: np.exp(dist.logpdf(x))  # noqa: E731
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.3), layout="constrained")
    cases = (("bias", Gaussian(24.0, SD_B), "mean +24 MW", False), ("spread", Gaussian(0.0, 1.5 * SD_B), "σ 48 MW", False),
             ("tail weight", t4, "$t_4$, σ 32 MW", True))
    for ax, (title, alt, lab, log) in zip(axes, cases):
        ax.plot(x, pdf(base), color=INK2, lw=2, label="Gaussian, σ 32 MW" if title == "bias" else "Gaussian")
        ax.plot(x, pdf(alt), color=C2, lw=2, label=lab)
        ax.axvline(0, color=INK2, lw=0.7, ls=":")
        ax.set_title(title)
        ax.set_xlabel("$\\xi_B$ (MW)")
        ax.set_xticks([-100, 0, 100])
        ax.legend(loc="upper center", frameon=False, fontsize=9, handlelength=1.2)
        if log:
            ax.set_yscale("log"), ax.set_ylim(1e-6, 60.0)
            ax.set_yticks([1e-5, 1e-3])
        else:
            ax.set_ylim(0, 0.032), ax.set_yticks([])
    axes[0].set_ylabel("density")
    axes[2].set_ylabel("density (log)")
    save(fig, "pjm5_slides1d", "error_models_1d", formats)


@figure
def skew_1d(formats):
    """Jones-Faddy skew-t at B for g = 0, +0.05, nu = 8, sd 32 MW, on a log axis (half width)."""
    x = np.linspace(-200, 200, 801)
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    for g, col, lab in ((0.0, INK2, "$g = 0$"), (0.05, C2, "$g = +0.05$")):
        ax.plot(x, np.exp(SkewT(0.0, SD_B, 8.0, g).logpdf(x)), color=col, lw=2, label=lab)
    ax.set_yscale("log"), ax.set_ylim(1e-6, 2e-2)
    ax.set_xlabel("$\\xi_B$ (MW)")
    ax.set_ylabel("density (log)")
    ax.set_xticks([-150, 0, 150])
    ax.set_title("skew, $\\nu = 8$")
    ax.legend(loc="lower center", frameon=False)
    save(fig, "pjm5_slides1d", "skew_1d", formats)


@figure
def exceedance(formats):
    """Effect of tail weight at equal sd: P(price at B > c) as steps (log) and E[(price - c)+] (linear), against c (full width)."""
    _, _, ex = slides1d()
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.3), layout="constrained")
    fams = (("Gaussian", INK2, "Gaussian"), ("t16", C1, "$\\nu = 16$"), ("t8", C3, "$\\nu = 8$"), ("t4", C2, "$\\nu = 4$"))
    for fam, col, lab in fams:
        e = ex[ex.family == fam]
        p = e.p_exceed.to_numpy()
        axes[0].step(e.c, np.where(p > 1e-6, p, np.nan), where="post", color=col, lw=2, label=lab)
        if fam != "Gaussian":
            axes[1].plot(e.c, e.excess.to_numpy() - ex[ex.family == "Gaussian"].excess.to_numpy(), color=col, lw=2)
    axes[1].axhline(0, color=INK2, lw=2)
    for ax in axes:
        ax.set_xlabel("threshold $c$ (\\$/MWh)")
        ax.set_xlim(0, 130)
    axes[0].set_yscale("log"), axes[0].set_ylim(1e-5, 2)
    axes[0].set_ylabel("$P(\\lambda_B > c)$")
    axes[1].set_ylabel("difference (\\$/MWh)")
    axes[0].set_title("probability: steps")
    axes[1].set_title("$E[(\\lambda_B - c)^+]$ minus Gaussian")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside right center", frameon=False)
    save(fig, "pjm5_slides1d", "exceedance", formats)

WIN2D = (-150, 150, -150, 150)


def mass_grid(dist, std, k=10, cell=1.0):
    """Density on a (B, D) grid of +-k std in MW, and the levels enclosing 50% and 90% of the probability."""
    xb, xd = np.arange(-k * std[0], k * std[0] + 0.5, cell), np.arange(-k * std[1], k * std[1] + 0.5, cell)
    dens = np.exp(dist.logpdf(np.stack(np.meshgrid(xb, xd, indexing="ij"), -1).reshape(-1, 2))).reshape(len(xb), -1)
    return xb, xd, dens, ff.mass_levels(dens, cell**2, (0.5, 0.9))


@figure
def correlation_2d(formats):
    """Gaussian error at B and D, rho = 0 and 0.7: 50% and 90% contours over the price regions (half width)."""
    reg, fac, polys = flux_inputs()
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    region_fill(ax, polys, reg, fac)
    for rho, col in ((0.0, C1), (0.7, C2)):
        xb, xd, dens, lv = mass_grid(MvGaussian(np.zeros(2), np.diag(std) @ np.array([[1, rho], [rho, 1]]) @ np.diag(std)), std)
        ax.contour(xb, xd, dens.T, levels=lv, colors=col, linewidths=2, zorder=3)
        ax.plot([], [], color=col, lw=2, label=f"$\\rho = {rho:g}$")
    ax.plot(0, 0, "+", color=INK, ms=7, mew=1.2, zorder=4)
    ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    ax.set_xlabel("$\\xi_B$ (MW)"), ax.set_ylabel("$\\xi_D$ (MW)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.9, fontsize=9)
    save(fig, "pjm5_models", "correlation_2d", formats)

@figure
def region_integral(formats):
    """Price regions in the (B, D) error plane with density contours; one region outlined, no text (half width)."""
    reg, fac, polys = flux_inputs()
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    r = (reg.lmp_B - 84).abs().idxmin()
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    region_fill(ax, polys, reg, fac)
    p = sort_ccw(polys[reg.index.get_loc(r)])
    ax.plot(*np.vstack([p, p[:1]]).T, color=INK, lw=1.8, zorder=2.5)
    xb, xd, dens, lv = mass_grid(MvGaussian(np.zeros(2), np.diag(std**2)), std)
    plots.mass_contours(ax, xb, xd, dens, lv)
    ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    ax.set_xlabel("$\\xi_B$ (MW)"), ax.set_ylabel("$\\xi_D$ (MW)")
    save(fig, "pjm5_models", "region_integral", formats)

@figure
def samples_vs_facets(formats):
    """2,000 seeded Gaussian samples against what the flux method evaluates: one solve per region, flux across facets (full width)."""
    reg, fac, polys = flux_inputs()
    con = pd.read_parquet(ROOT / "pjm5_flux" / "contributions.parquet")
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    prices = reg.lmp_B.to_numpy()
    n_big = 671_186
    pts_big = np.random.default_rng(SEED).normal(size=(n_big, 2)) * std
    pts = pts_big[:2000]
    assert np.allclose(pts, np.random.default_rng(SEED).normal(size=(2000, 2)) * std)
    n_shown, n_all = regions_hit(polys, pts), regions_hit(polys, pts_big)
    print(f"seed {SEED}: 2,000 samples hit {n_shown} regions, {n_big:,} samples hit {n_all} regions; flux solves {len(reg)}")
    xb, xd, dens, lv = mass_grid(MvGaussian(np.zeros(2), np.diag(std**2)), std)
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.1), sharex=True, sharey=True, layout="constrained")
    for ax in axes:
        region_fill(ax, polys, reg, fac)
        ax.contour(xb, xd, dens.T, levels=lv, colors=INK, linewidths=0.8, linestyles=[(0, (4, 2.5))], zorder=3)
        ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
        ax.set_xlabel("$\\xi_B$ (MW)")
    axes[0].scatter(*pts.T, s=2, color=INK, lw=0, alpha=0.35, zorder=4)
    axes[0].set_title(f"sampling: 2,000 of {n_big:,} samples,\n{n_all} regions solved", fontsize=9)
    c = con[(con.dim == 2) & (con.rho == 0) & (con.family == "Gaussian") & (con.param == "bias_B") & (con.boundary != "overlaps")]
    segs, dirs, cnt, cols, area = [], [], [], [], []
    for _, r in c.iterrows():
        a, b = (int(t) for t in r.boundary.strip("()").split(","))
        f = fac[(fac.region == a) & (fac.nb == b)]
        jump = prices[b] - prices[a] if b >= 0 else 0.0
        if b < 0 or f.empty or abs(r.value) < 1e-12 or abs(jump) < 1e-9:
            continue
        f = f.iloc[0]
        n = np.array([f.n_B, f.n_D])
        segs.append(np.array(f.vertices).reshape(2, 2))
        dirs.append(n if r.value / jump > 0 else -n)
        cnt.append(max(1, int(round(abs(r.value) / 0.002))))
        area.append(abs(r.value) / 0.002 * 100.0)
        cols.append("#c2410c" if r.value > 0 else C1)
    plots.boundary_arrows(axes[1], segs, dirs, cnt, cols, WIN2D, area)
    cen = np.array([p.mean(0) for p in polys])
    inside = (np.abs(cen) < 150).all(1)
    axes[1].plot(*cen[inside].T, "o", color=INK, ms=3.5, mfc=SURFACE, mew=1.0, zorder=5)
    axes[1].set_title(f"flux: {len(reg)} regions solved,\nboundary integrals", fontsize=9)
    axes[0].set_ylabel("$\\xi_D$ (MW)")
    plots.price_colorbar(fig, axes, label="$\\lambda_B$ (\\$/MWh)", shrink=0.8)
    save(fig, "pjm5_flux", "samples_vs_facets", formats)

@figure
def velocity_field_slide(formats):
    """How probability moves when the bias at B rises: velocity field (1, 0), density contours and flux marks on the base-case map (half width)."""
    reg, fac, polys = flux_inputs()
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    gauss = MvGaussian(np.zeros(2), np.diag(std**2))
    xb, xd, dens, _ = mass_grid(gauss, std)
    levels = ff.mass_levels(dens, 1.0, ff.MASSES)
    g = np.arange(-140, 141, 35.0)
    grid = np.array([(x, y) for x in g for y in g if (x, y) != (0, 0)])
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    vel = lambda q: ff.gaussian_velocity(q, "bias_B")  # noqa: E731
    ff.velocity_panel(ax, gauss, vel, polys, reg.lmp_B.to_numpy(), fac[fac.region < fac.nb], reg.lmp_B, (grid, 14.0),
                      (xb, xd, dens, levels), WIN2D, "slide velocity")
    ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    ax.set_xlabel("$\\xi_B$ (MW)"), ax.set_ylabel("$\\xi_D$ (MW)")
    save(fig, "pjm5_flux", "velocity_field", formats)


@figure
def volume_facet_1d_slide(formats):
    """1-D at B, Gaussian sd 32 MW about a mean of +30 MW, shifted by +15 MW (bias). Top (volume view): density before
    and after, with the change inside the main (green) price interval hatched. Bottom (facet view): the density at the
    interval's two boundaries, the flux p(e) v with v = 1 for a bias (half width)."""
    steps, _, _ = slides1d()
    lo_x, hi_x, mu0, shift, exaggerate = -80.0, 140.0, 30.0, 15.0, 1.0
    x = np.linspace(lo_x, hi_x, 600)
    p = lambda z: stats.norm.pdf(z, mu0, SD_B)  # noqa: E731
    s = steps[(steps.hi > lo_x) & (steps.lo < hi_x)].sort_values("lo")
    main = s.loc[s.lo.le(0) & s.hi.gt(0)].iloc[0]  # the band holding the forecast
    a, b = main.lo, main.hi
    edges = s.lo.to_numpy()[1:][np.abs(np.diff(s.lmp_B.to_numpy())) > 1e-9]
    fig, axes = new_fig(2, 1, figsize=(2.8, 2.6), sharex=True, layout="constrained")
    top, bot = axes
    for ax in axes:
        for lo, hi, v in zip(s.lo, s.hi, s.lmp_B):
            ax.axvspan(max(lo, lo_x), min(hi, hi_x), color=plots.price_colors(v), lw=0, zorder=0)
        for e in edges:
            ax.axvline(e, color=INK, lw=0.5, zorder=1)
        ax.plot(x, p(x), color=INK, lw=1.8, zorder=3)
        ax.set_xlim(lo_x, hi_x), ax.set_yticks([]), ax.set_ylim(0, p(mu0) * 1.3)
    xh = np.arange(a + 1.5, b, 3.0)
    p0, p1 = p(xh), p(xh - shift)
    top.vlines(xh, p0, p1, colors=np.where(p1 > p0, "#c2410c", C1), lw=0.9, zorder=2)
    top.plot(x, p(x - shift), color=INK, lw=1.8, ls="--", zorder=3)
    top.text(0.02, 0.95, "volume: change inside", transform=top.transAxes, ha="left", va="top", fontsize=8, color=INK)
    # flux into the band at a (gain, orange) and out at b (loss, blue); the left one is too small to see at true height
    for e, k, col in ((a, exaggerate, "#c2410c"), (b, 1.0, C1)):
        bot.plot([e, e], [0, k * p(e)], color=col, lw=4, solid_capstyle="butt", zorder=4)
        bot.annotate("", xy=(e + 14, k * p(e) * 0.5), xytext=(e, k * p(e) * 0.5), zorder=5,
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=1.4, shrinkA=0, shrinkB=0, mutation_scale=8))
    # bot.text(a + 2, exaggerate * p(a) + 0.04 * p(mu0), f"$\\times{exaggerate:g}$", ha="left", va="bottom", fontsize=8, color=INK)
    bot.text(0.02, 0.95, "facet: density at the boundaries", transform=bot.transAxes, ha="left", va="top", fontsize=8, color=INK)
    bot.set_xlabel("$\\xi_B$ (MW)")
    bot.set_xticks([-50, 0, 50, 100])
    save(fig, "pjm5_flux", "volume_facet_1d", formats)


def jump_facets(reg, fac):
    """Facets where the price jumps (each once): segment ends (m, 2, 2) in MW, outward normal (m, 2) of `region`,
    and the prices (m,) of region and neighbour."""
    pr = reg.lmp_B.to_numpy()
    f = fac[(np.abs(pr[fac.nb.to_numpy()] - pr[fac.region.to_numpy()]) > 1e-9) & (fac.region < fac.nb).to_numpy()]
    return (np.array([np.array(v).reshape(2, 2) for v in f.vertices]), f[["n_B", "n_D"]].to_numpy(),
            pr[f.region.to_numpy()], pr[f.nb.to_numpy()])


def ray_cuts(angles, std, segs, nrm, p_in, p_out, t_max=None):
    """Crossings of rays from the forecast with the jump facets. Rays have whitened angle `angles` (n,), so t is the
    whitened radius; returns per ray (t sorted, point (c, 2) MW, outward normal (c, 2), price after (c,), price before (c,))."""
    out = []
    for th in angles:
        d = std * np.array([np.cos(th), np.sin(th)])
        tm = np.min(150.0 / np.abs(d)) if t_max is None else t_max
        rows = []
        for (a, b), n, lin, lout in zip(segs, nrm, p_in, p_out):
            M = np.array([d, a - b]).T
            if abs(np.linalg.det(M)) < 1e-12:
                continue
            t, s = np.linalg.solve(M, a)
            if 0 < t < tm and 0 <= s <= 1:
                fwd = n @ d > 0  # the ray leaves the facet's region
                rows.append((t, t * d, n if fwd else -n, lout if fwd else lin, lin if fwd else lout))
        rows.sort(key=lambda r: r[0])
        out.append((tm, rows))
    return out


def ray_nodes(cuts, n, skip_first):
    """Gauss-Legendre nodes (lmpsens.regions rule: in asinh(t)) between a ray's crossings, as (t, price) lists.
    cuts: (t_max, rows) from ray_cuts; skip_first drops the segment in the forecast region."""
    from lmpsens import regions as rg

    xg, _ = rg._gauss_legendre(n)
    ts = [0.0] + [r[0] for r in cuts[1]] + [cuts[0]]
    price = [None] + [r[3] for r in cuts[1]]  # price on each segment; the first (forecast) region's is not needed
    t_out, v_out = [], []
    for k in range(1 if skip_first else 0, len(ts) - 1):
        a, b = np.arcsinh(ts[k]), np.arcsinh(ts[k + 1])
        t = np.sinh(0.5 * (b - a) * xg + 0.5 * (a + b))
        t_out += list(t)
        v_out += [price[k]] * n
    return np.array(t_out), np.array(v_out, dtype=object)


@figure
def rays_basecase_slide(formats):
    """Rays across the base-case price regions in the style of ray_tangent fig2: quadrature dots (volume form), crossing arrows (facet form) (full width)."""
    reg, fac, polys = flux_inputs()
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    segs, nrm, p_in, p_out = jump_facets(reg, fac)
    n_ray = 8
    ang = (np.arange(n_ray) + np.random.default_rng(SEED).uniform()) * 2 * np.pi / n_ray
    cuts = ray_cuts(ang, std, segs, nrm, p_in, p_out)
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.1), sharex=True, sharey=True, layout="constrained")
    for ax in axes:
        region_fill(ax, polys, reg, fac)
        for th, (tm, _) in zip(ang, cuts):
            ax.plot(*np.array([[0, 0], tm * std * [np.cos(th), np.sin(th)]]).T, color=INK2, lw=0.8, alpha=0.8, zorder=2)
        ax.plot(0, 0, "+", color=INK, ms=7, mew=1.3, zorder=6)
        ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
        ax.set_xlabel("$\\xi_B$ (MW)")
    axes[0].set_ylabel("$\\xi_D$ (MW)")
    pts, vals = [], []
    for th, c in zip(ang, cuts):
        t, v = ray_nodes(c, 4, skip_first=True)
        pts.append(t[:, None] * std * [np.cos(th), np.sin(th)]), vals.append(v.astype(float))
    pts, vals = np.concatenate(pts), np.concatenate(vals)
    axes[0].scatter(*pts.T, s=9, c=plots.price_colors(vals, 0.0, deepen=True), ec=INK, lw=0.3, zorder=4)
    axes[0].set_title("volume form")
    w = np.array([(r[3] - r[4]) * r[0] ** 2 * np.exp(-0.5 * r[0] ** 2) for _, rows in cuts for r in rows])
    scale = 30.0 / np.abs(w).max()
    for _, rows in cuts:
        for t, pt, n, after, before in rows:
            wt = (after - before) * t**2 * np.exp(-0.5 * t**2)
            if np.abs(pt).max() <= 150:
                plots.crossing_marks(axes[1], pt[None], n[None], ["#c2410c" if wt > 0 else C1], length=scale * abs(wt),
                                     halo=False, lw=1.0, head=8)
    axes[1].set_title("facet form")
    plots.price_colorbar(fig, axes, label="$\\lambda_B$ (\\$/MWh)", shrink=0.8)
    save(fig, "pjm5_flux", "rays_basecase", formats)


def whiten_segment_nodes(a, b, std, n):
    """Nodes (2n or n, 2) in MW of the lmpsens.regions.interval_integral rule on the segment a -> b (MW), parametrised by
    arc length in the whitened plane from the foot of the perpendicular from the forecast, with w = sinh(t) on each side."""
    from lmpsens import regions as rg

    a, b = a / std, b / std
    tau = (b - a) / np.linalg.norm(b - a)
    foot = a - (a @ tau) * tau
    lo, hi = (a - foot) @ tau, (b - foot) @ tau
    xg, _ = rg._gauss_legendre(n)
    ws = []
    for l, h in ((lo, min(hi, 0.0)), (max(lo, 0.0), hi)):
        if h > l:
            t0, t1 = np.arcsinh(l), np.arcsinh(h)
            ws.append(np.sinh(0.5 * (t1 - t0) * xg + 0.5 * (t1 + t0)))
    w = np.concatenate(ws)
    return (foot + w[:, None] * tau) * std


def polygon_nodes(vertices, std, n_ang, n_rad, n_split):
    """Nodes (m, 2) in MW of lmpsens.regions.polygon_integral on the polygon `vertices` (MW): polar Gauss-Legendre about the
    forecast in the whitened plane, angles split at every vertex angle, radius in asinh(r) between entry and exit."""
    import scipy.spatial
    from lmpsens import regions as rg

    v = vertices / std
    hull = scipy.spatial.ConvexHull(v)
    a, o = hull.equations[:, :2], hull.equations[:, 2]
    cuts = np.unique(np.r_[np.mod(np.arctan2(v[:, 1], v[:, 0]), 2 * np.pi), np.linspace(0, 2 * np.pi, n_split, endpoint=False)])
    cuts = np.r_[cuts, cuts[0] + 2 * np.pi]
    xg, _ = rg._gauss_legendre(n_ang)
    lo, hi = cuts[:-1], cuts[1:]
    th = (0.5 * (hi - lo)[:, None] * xg + 0.5 * (hi + lo)[:, None]).ravel()
    u = np.column_stack([np.cos(th), np.sin(th)])
    au = u @ a.T
    with np.errstate(divide="ignore", invalid="ignore"):
        lim = -o / au
    r1 = np.max(np.where(au < 0, lim, 0.0), axis=1).clip(min=0.0)
    r2 = np.min(np.where(au > 0, lim, np.inf), axis=1)
    ok = r2 > r1
    xr, _ = rg._gauss_legendre(n_rad)
    t1, t2 = np.arcsinh(r1[ok]), np.arcsinh(r2[ok])
    r = np.sinh(0.5 * (t2 - t1)[:, None] * xr + 0.5 * (t2 + t1)[:, None])
    return (r[:, :, None] * u[ok][:, None, :]).reshape(-1, 2) * std


@figure
def integration_methods_slide(formats):
    """The four ways to integrate over the base-case price regions, with small node counts (full width)."""
    reg, fac, polys = flux_inputs()
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    segs, nrm, p_in, p_out = jump_facets(reg, fac)
    fig, axes = new_fig(1, 4, figsize=(5.6, 2.0), sharex=True, sharey=True, layout="constrained")
    for ax in axes:
        region_fill(ax, polys, reg, fac)
        ax.plot(0, 0, "+", color=INK, ms=6, mew=1.2, zorder=6)
        ax.set_xticks([]), ax.set_yticks([])
    dot = dict(s=5, color=INK, ec=SURFACE, lw=0.3, zorder=4)
    nodes = []
    for a, b in segs:
        a, b = plots.clip_segment(a, b, WIN2D) or (None, None)
        if a is not None:
            nodes.append(whiten_segment_nodes(a, b, std, 3))
    axes[0].scatter(*np.concatenate(nodes).T, **dot)
    axes[0].set_title("boundary flux")
    nodes = np.concatenate([polygon_nodes(q, std, 2, 3, 4) for q in polys])  # every region, few nodes per region
    nodes = nodes[(np.abs(nodes) < 150).all(1)]
    axes[1].scatter(*nodes.T, **dot)
    axes[1].set_title("region\nquadrature")
    from scipy.stats import qmc

    ang = qmc.Sobol(1, scramble=True, seed=SEED).random(8)[:, 0] * 2 * np.pi
    cuts = ray_cuts(ang, std, segs, nrm, p_in, p_out)
    pts = []
    for th, c in zip(ang, cuts):
        axes[2].plot(*np.array([[0, 0], c[0] * std * [np.cos(th), np.sin(th)]]).T, color=INK2, lw=0.6, alpha=0.8, zorder=2)
        t, _ = ray_nodes(c, 3, skip_first=False)
        pts.append(t[:, None] * std * [np.cos(th), np.sin(th)])
    axes[2].scatter(*np.concatenate(pts).T, **dot)
    axes[2].set_title("rays")
    axes[3].scatter(*(np.random.default_rng(SEED).normal(size=(300, 2)) * std).T, **{**dot, "s": 3})
    axes[3].set_title("sampling")
    save(fig, "pjm5_flux", "integration_methods", formats)


@figure
def levels_area_slide(formats):
    """Price at B as blocks of width = probability, height = price, in price order: block area is its contribution to E[price] (full width)."""
    plevels = fm.price_levels()
    reg = pd.read_parquet(ROOT / "pjm5_models" / "regions.parquet")
    r3 = reg[(reg.dim == 3) & (reg.rho == 0)].assign(level=lambda d: plots.level_index(d.lmp_B.to_numpy(), plevels))
    fams = ["Gaussian", "t4", "t4 elliptical"]
    fig, axes = new_fig(3, 1, figsize=(5.6, 2.1), sharex=True, sharey=True, layout="constrained")
    for ax, fam in zip(axes, fams):
        g = r3[r3.family == fam]
        p = np.zeros(len(plevels))
        np.add.at(p, g.level.to_numpy(), g.prob.to_numpy())
        keep = p > 0
        w, v = p[keep], plevels[keep]
        left = np.cumsum(w) - w
        ax.bar(left, v, width=w, align="edge", color=plots.price_colors(v), ec=INK, lw=0.4, zorder=3)
        e = (w * v).sum()
        ax.axhline(e, color=INK2, lw=0.8, ls="--", zorder=2)
        ax.text(0.01, 0.92, fm.FAMILY[fam], transform=ax.transAxes, ha="left", va="top", fontsize=9)
        ax.text(0.45, e + 6, f"$E[\\lambda_B] = {e:.2f}$", ha="left", va="bottom", fontsize=9, color=INK)
        ax.set_yticks([0, 50, 100])
    ax.set_xlim(0, 1), ax.set_ylim(0, 135)
    axes[-1].set_xlabel("cumulative probability (blocks in price order; width = probability)")
    fig.supylabel("$\\lambda_B$ (\\$/MWh)", fontsize=10)
    save(fig, "pjm5_models", "levels_area", formats)


@figure
def budget(formats):
    """Relative error of the bias sensitivity at B against OPF solves, likelihood ratio vs boundary flux (full width)."""
    sens = pd.read_parquet(ROOT / "pjm5_flux" / "sensitivities.parquet")
    s = sens[(sens.dim == 2) & (sens.family == "t4") & (sens.rho == 0)].set_index(["param", "method"])
    n = 2.0 ** np.arange(5, 21)
    exact = abs(s.value["bias_B", "exact"])
    lr = s.se["bias_B", "lr"] * np.sqrt(2**ff.LR_LOG2N / n) / exact
    nf = s.solves["bias_B", "flux"]
    err = abs(s.value["bias_B", "flux"] - s.value["bias_B", "exact"]) / exact
    fig, ax = new_fig(figsize=(5.6, 2.3), layout="constrained")
    ax.plot(n, lr, color=C1, lw=2, ls="--", label="likelihood ratio (sampling)")
    ax.axhline(err, color=C2, lw=2, label=f"boundary flux: {nf:.0f} OPF solves (one per region)")
    ax.set_xscale("log"), ax.set_yscale("log")
    ax.set_xlabel("samples"), ax.set_ylabel("relative error")
    ax.legend(loc="center left", frameon=False, fontsize=9)
    save(fig, "pjm5_flux", "budget", formats)


@figure
def boundary_terms(formats):
    """Largest boundary contributions to the bias sensitivity at B (half width)."""
    con = pd.read_parquet(ROOT / "pjm5_flux" / "contributions.parquet")
    c = con[(con.dim == 2) & (con.family == "Gaussian") & (con.rho == 0) & (con.param == "bias_B")].copy()
    c["name"] = c.label
    c = c.reindex(c.value.abs().sort_values(ascending=False).index).head(5).iloc[::-1]
    fig, ax = new_fig(figsize=(2.8, 2.6), layout="constrained")
    ax.barh(c.name, c.value, color=C1, height=0.7)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_xlabel("contribution\n(\\$/MWh per MW)")
    save(fig, "pjm5_flux", "boundary_terms", formats)


def md_section(path, heading):
    """Text of the '## heading' section of a summary.md, up to the next '## '."""
    text = path.read_text()
    return text.split(f"## {heading}", 1)[1].split("\n## ", 1)[0]


def md_row(section, label):
    """Numbers (floats, '±' stripped) in the table row whose first cell starts with label."""
    import re
    line = next(l for l in section.splitlines() if l.startswith("|") and l.split("|")[1].strip(" *").startswith(label))
    return [float(x) for x in re.findall(r"(?<![\w.])[-+]?\d+\.?\d*(?:e[-+]?\d+)?", " ".join(line.split("|")[2:]))]


@figure
def band_groups(formats):
    """Each group's interval as a share of the total interval at 118-bus prices (full width); the left panel of fig_band_groups."""
    from figures import case118_buses as cb
    d = pd.read_parquet(ROOT / "case118_buses" / "compare.parquet")
    stats = [s for _, s in cb.ROWS]
    col = lambda model, group: np.array([cb.get(d, model, s, group) for s in stats])
    gt, st = col("gauss", "all"), col("skewt", "all")
    labels = [l.split("  ")[0] if l.startswith("E") else l.replace("P: system peak (49, 10, 75, 106, 112)", "P(λ49>35)") for l, _ in cb.ROWS]
    labels = [f"{l}  ({kind})" if kind else l for l, kind in zip(labels, ["system"] * 3 + [""] + ["mixed"] + ["congestion"] * 3 + ["", ""])]
    series = {"bias": (col("gauss", "bias") / gt, C1, "o"), "spread": (col("gauss", "spread") / gt, C2, "s"),
              "correlation": (col("gauss", "rho") / gt, C3, "^"), "tail (skew-t)": (col("skewt", "tail") / st, INK2, "v"),
              "skew (skew-t)": (col("skewt", "skew") / st, INK, "D")}
    fig, ax = new_fig(figsize=(5.6, 2.5), layout="constrained")
    plots.row_dots(ax, labels, series, rules=cb.RULES, ms=5)
    ax.set_xscale("log"), ax.set_xlim(2e-3, 1.4)
    ax.set_xlabel("group interval / total interval")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right center", frameon=False, fontsize=8)
    save(fig, "case118_buses", "fig_band_groups", formats)


@figure
def gap(formats):
    """Nested sigma_I / delta-method B at every 118-bus price (full width); slide version of case118_allbus fig_gap."""
    from figures import case118_allbus as ca
    a = pd.read_parquet(ROOT / "case118_allbus" / "allbus.parquet").query("group == 'all'")
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.3), sharey=True, gridspec_kw={"width_ratios": [1.3, 1]}, layout="constrained")
    rng = np.random.default_rng(0)
    for ax in axes:
        ax.axhline(1.0, color=INK2, lw=1, ls="--")
    for k, (m, name, c, mk) in enumerate(ca.MODELS):
        p = a[(a.model == m) & (a.kind == "P")]
        axes[0].errorbar(np.minimum(p.Q0, 1 - p.Q0) * (1 + 0.04 * (k - 1)), p.ratio, p.se_ratio, fmt=mk, color=c, ms=3.5, lw=0.8,
                         capsize=1.5, label=name)
        e = a[(a.model == m) & (a.kind == "E")]
        axes[1].plot(k + rng.uniform(-0.25, 0.25, len(e)), e.ratio, mk, color=c, ms=3, alpha=0.6, mew=0)
        axes[1].hlines(e.ratio.median(), k - 0.35, k + 0.35, color="k", lw=1.2)
    axes[0].set_xscale("log")
    axes[0].set_xlabel("event probability $P(\\lambda_i > c)$ (smaller of $p$, $1-p$)")
    axes[0].set_ylabel("$\\sigma_I$ / B")
    axes[0].set_title("$P(\\lambda_i > c)$ events")
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=3, fontsize=8, frameon=False, columnspacing=0.8,
                   handletextpad=0.2)
    axes[1].set_xticks(range(3), ["Gauss", "$t$", "skew-$t$"])
    axes[1].set_xlim(-0.6, 2.6)
    axes[1].set_title("bus means, 117 buses")
    save(fig, "case118_allbus", "fig_gap", formats)


@figure
def nstar(formats):
    """Parameter interval (flat) and sampling se sigma_Q / sqrt(n) against n at bus 49, base case (full width).
    Values: results/case118_span_sweep/table.parquet at the base span (502 km), the delta run of the base case."""
    t = pd.read_parquet(ROOT / "case118_span_sweep" / "table.parquet")
    t = t[np.isclose(t.span_km, t.base_span_km, atol=5)]
    n = np.linspace(1, 100, 200)
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.3), layout="constrained")
    for ax, q, ttl, unit in zip(axes, ["E[λ49]", "P(λ49>35)"], ["$E[\\lambda_{49}]$", "$P(\\lambda_{49} > 35)$"], ["\\$/MWh", ""]):
        r = t[t.q == q].iloc[0]
        ax.plot(n, r.sigma_Q / np.sqrt(n), color=C2, lw=2, label="sampling se")
        ax.axhline(r.B, color=C1, lw=2, label="parameter interval")
        ax.plot(r.nstar, r.B, "o", color=INK, ms=5, zorder=5)
        ax.annotate(f"$n^* = {r.nstar:.0f}$", (r.nstar, r.B), xytext=(6, 6), textcoords="offset points", fontsize=9)
        ax.set_xlabel("samples $n$")
        ax.set_xlim(0, 100), ax.set_ylim(0, None)
        ax.set_title(ttl)
        ax.set_ylabel(f"half-width ({unit})" if unit else "half-width")
    axes[0].legend(frameon=False, fontsize=8, loc="upper right")
    save(fig, "case118_span_sweep", "fig_nstar", formats)


@figure
def methods(formats):
    """Total parameter interval by four methods with ±se, from results/case118_lr_directions/summary.md (full width)."""
    path = ROOT / "case118_lr_directions" / "summary.md"
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.2), layout="constrained")
    rows = ["linear response", "one-direction reweighting", "nested simulation", "delta"]
    for ax, sec, ttl in zip(axes, ["E[lambda_49] ($/MWh)", "P(lambda_49 > 35)"], ["$E[\\lambda_{49}]$ (\\$/MWh)", "$P(\\lambda_{49} > 35)$"]):
        s = md_section(path, sec)
        tot, nest, delta = md_row(s, "total"), md_row(s, "nested sigma_I"), md_row(s, "delta B")
        v = np.array([tot[2], tot[0], nest[0], delta[0]])
        se = np.array([0, tot[1], nest[1], delta[1]])
        cols = [C3, C1, C2, INK2]
        y = np.arange(4)[::-1]
        ax.errorbar(v, y, xerr=se, fmt="none", ecolor=INK2, elinewidth=1.2, capsize=2)
        ax.scatter(v, y, c=cols, s=30, zorder=4)
        ax.set_yticks(y, rows if ax is axes[0] else [""] * 4)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="y", visible=False)
        ax.set_ylim(-0.6, 3.6)
        ax.set_title(ttl)
        ax.set_xlabel("interval half-width")
    save(fig, "case118_lr_directions", "fig_methods", formats)


@figure
def span_sweep(formats):
    """Interval against the correlation distance scale, with n* at each span (full width); base span marked."""
    t = pd.read_parquet(ROOT / "case118_span_sweep" / "table.parquet")
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.4), layout="constrained")
    for ax, q, ttl in zip(axes, ["E[λ49]", "P(λ49>35)"], ["$E[\\lambda_{49}]$ (\\$/MWh)", "$P(\\lambda_{49} > 35)$"]):
        r = t[t.q == q].sort_values("span_km")
        ax.errorbar(r.span_km, r.B, r.se_B, fmt="o-", color=C1, lw=2, capsize=2)
        ax.axvline(r.base_span_km.iloc[0], color=INK2, ls="--", lw=1)
        for _, x in r.iterrows():
            ax.annotate(f"{x.nstar:.0f}", (x.span_km, x.B), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=8, color=INK2)
        ax.set_ylim(0, r.B.max() * 1.25)
        ax.set_xlabel("span (km)")
        ax.set_ylabel("interval half-width")
        ax.set_title(ttl)
    axes[0].text(0.03, 0.06, "labels: $n^*$; dashed: base, 502 km", transform=axes[0].transAxes, fontsize=8, color=INK2)
    save(fig, "case118_span_sweep", "fig_span", formats)


@figure
def tracking_error_series(formats):
    """NYC load-forecast error over the whole period: daily mean error (top) and daily sigma (bottom), light, with the
    bias and sigma of each (season, season-year) as a dot at the season's midpoint, same season joined across years;
    one example one-year jump (same season, consecutive years) marked with an arrow (full width, 2 rows)."""
    from experiments.period import season_of, season_year, SEASONS
    e = pd.read_parquet(ROOT.parent / "data" / "nyiso_errors.parquet")
    e = e[e.zone == "NYC"].set_index("t").error
    day = e.resample("D")
    daily = {"mean": day.mean(), "sd": day.std()}
    g = e.groupby([season_of(e.index), season_year(e.index)])
    levels = {"mean": g.mean(), "sd": g.std()}
    mid = {"winter": ("01-15", 1), "spring": ("04-15", 0), "summer": ("07-16", 0), "autumn": ("10-15", 0)}  # season-year y: winter is Dec y to Feb y+1
    scol = {"winter": C1, "spring": C3, "summer": C2, "autumn": "#8a6fb0"}
    fig, axes = new_fig(2, 1, figsize=(5.6, 2.1), sharex=True, layout="constrained")
    for ax, k, ylab in [(axes[0], "mean", "bias (MW)"), (axes[1], "sd", "σ (MW)")]:
        d = daily[k].dropna()
        ax.plot(d.index, d.to_numpy(), color=INK2, lw=0.4, alpha=0.25, zorder=2)
        jumps = []
        for sea in SEASONS:
            lv = levels[k][sea]
            x = pd.to_datetime([f"{y + mid[sea][1]}-{mid[sea][0]}" for y in lv.index])
            ax.plot(x, lv.to_numpy(), "-", color=scol[sea], lw=0.6, alpha=0.6, zorder=3)
            ax.plot(x, lv.to_numpy(), "o", color=scol[sea], ms=3, label=sea, zorder=4)
            dl = np.diff(lv.to_numpy())
            i = int(np.argmax(np.abs(dl)))
            jumps.append((abs(dl[i]), sea, x[i], x[i + 1], lv.iloc[i], lv.iloc[i + 1], lv.index[i], lv.index[i + 1]))
        _, sea, x0, x1, v0, v1, y0, y1 = max(jumps)
        ax.plot([x0, x1], [v0, v0], color=INK, lw=0.8, ls=":", zorder=5)
        plots.jump_arrow(ax, x1, v0, v1, f"{v1 - v0:+.0f} MW", dx=0)
        print(f"tracking_error_series NYC {k}: {sea} jump {y0} -> {y1} = {v1 - v0:+.1f} MW")
        ax.set_ylabel(ylab)
    axes[0].axhline(0, color=INK2, lw=0.8, zorder=1)
    axes[0].set_ylim(*np.percentile(daily["mean"].dropna(), [3, 97]))
    axes[1].set_ylim(0, 1.1 * levels["sd"].max())
    axes[0].set_ylim(min(axes[0].get_ylim()[0], 1.1 * levels["mean"].min()), max(axes[0].get_ylim()[1], 1.1 * levels["mean"].max()))
    axes[0].set_title(f"NYC: daily error, season bias", loc="left")
    axes[1].set_title("daily σ of hourly errors and season σ", loc="left")
    axes[0].legend(ncol=4, fontsize=7, loc="lower right", bbox_to_anchor=(1.0, 1.0), frameon=False, handletextpad=0.2,
                   columnspacing=0.8)
    save(fig, "nyiso_errors", "tracking_error_series", formats)


@figure
def error_parameters(formats):
    """All five error-model parameters on one slide, small panels (5.9 x 3.0 in): bias, spread, tail weight (1-D densities
    at B, as error_models_1d), skew (as skew_1d), correlation (as correlation_2d); one grey reference, one orange change."""
    x = np.linspace(-170, 170, 681)
    base = Gaussian(0.0, SD_B)
    t4 = StudentT(0.0, SD_B * np.sqrt((NU - 2) / NU), NU)
    pdf = lambda dist, xs=x: np.exp(dist.logpdf(xs))  # noqa: E731
    fig = plt.figure(figsize=(5.9, 3.0), layout="constrained")
    gs = fig.add_gridspec(2, 6)
    axs = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[0, 4:6]),
           fig.add_subplot(gs[1, 2:4]), fig.add_subplot(gs[1, 4:6])]
    for ax in axs:
        style(ax)
    cases = (("bias", Gaussian(24.0, SD_B), "mean +24 MW", False), ("spread", Gaussian(0.0, 1.5 * SD_B), "σ 48 MW", False),
             ("tail weight", t4, "$t_4$, same σ", True))
    for ax, (title, alt, lab, log) in zip(axs, cases):
        ax.plot(x, pdf(base), color=INK2, lw=1.6)
        ax.plot(x, pdf(alt), color=C2, lw=1.6)
        ax.axvline(0, color=INK2, lw=0.6, ls=":")
        ax.set_title(f"{title}: {lab}" if lab else title, fontsize=8.5)
        ax.set_yscale("log"), ax.set_ylim(1e-5, 0.03), ax.set_yticks([1e-4, 1e-2])
        ax.minorticks_off()
        ax.set_xticks([-100, 0, 100])
    xs = np.linspace(-200, 200, 801)
    ax = axs[3]
    for g, col in ((0.0, INK2), (0.2, C2)):
        ax.plot(xs, pdf(SkewT(0.0, SD_B, 5.0, g), xs), color=col, lw=1.6)
    ax.set_yscale("log"), ax.set_ylim(1e-5, 0.03), ax.set_yticks([1e-4, 1e-2]), ax.minorticks_off()
    ax.set_xticks([-150, 0, 150])
    ax.set_title("skew: $g = +0.2$, $\\nu = 5$", fontsize=8.5)
    ax = axs[4]
    reg, fac, polys = flux_inputs()
    std = STD_FRAC * pm.FORECAST[[1, 3]]
    region_fill(ax, polys, reg, fac)
    for rho, col in ((0.0, INK2), (0.7, C2)):
        xb, xd, dens, lv = mass_grid(MvGaussian(np.zeros(2), np.diag(std) @ np.array([[1, rho], [rho, 1]]) @ np.diag(std)), std)
        ax.contour(xb, xd, dens.T, levels=lv, colors=col, linewidths=1.4, zorder=3)
    ax.set_title("correlation", fontsize=9)
    ax.text(0.04, 0.95, "$\\rho = 0.7$", transform=ax.transAxes, ha="left", va="top", fontsize=8, color=C2,
            bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
    ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    ax.set_xlim(-150, 150), ax.set_ylim(-150, 150)
    for ax in axs[:4]:
        ax.set_xlabel("$\\xi_B$ (MW)", fontsize=8)
    axs[4].set_xlabel("$\\xi_B$ (MW)", fontsize=8), axs[4].set_ylabel("$\\xi_D$ (MW)", fontsize=8)
    for ax in (axs[0], axs[3]):
        ax.set_ylabel("log density", fontsize=8)
    for ax in axs:
        ax.tick_params(labelsize=8.5)
    key = fig.add_subplot(gs[1, 0:2])
    key.axis("off")
    key.plot([], [], color=INK2, lw=2, label="Gaussian reference\n(σ 32 MW, no bias)")
    key.plot([], [], color=C2, lw=2, label="one parameter changed")
    key.legend(loc="center", frameon=False, fontsize=9, handlelength=1.5, labelspacing=0.9)
    save(fig, "pjm5_slides1d", "error_parameters", formats)


@figure
def price_quantities(formats):
    """The three price quantities on one 1-D price distribution (full width, 5.6 x 2.3 in): mean E[lambda] as a solid line,
    P(lambda > c) as the hatched tail area, and the tail mean E[lambda | lambda > c] as a dashed line.
    Distribution-agnostic: a skewed density, not a model result."""
    lam = np.linspace(8, 110, 1000)
    pdfv = stats.gamma.pdf(lam - 10, 2.6, scale=9.0)
    pdfv = pdfv / np.trapezoid(pdfv, lam)
    mean = np.trapezoid(lam * pdfv, lam)
    c = 50.0
    tail = lam > c
    ptail = np.trapezoid(pdfv[tail], lam[tail])
    tmean = np.trapezoid(lam[tail] * pdfv[tail], lam[tail]) / ptail
    fig, ax = new_fig(figsize=(5.6, 2.3), layout="constrained")
    ax.fill_between(lam, pdfv, color=C1, alpha=0.18, lw=0)
    ax.plot(lam, pdfv, color=C1, lw=2)
    ax.fill_between(lam[tail], pdfv[tail], facecolor="none", edgecolor=C2, hatch="///", lw=0)
    top = pdfv.max()
    ax.plot([mean, mean], [0, 1.08 * top], color=INK, lw=1.6)
    ax.text(mean - 1.5, 1.08 * top, "$E[\\lambda]$", ha="right", va="top", fontsize=10)
    ax.plot([c, c], [0, 0.5 * top], color=INK2, lw=1, ls=":")
    ax.plot([tmean, tmean], [0, 0.5 * top], color=C2, lw=1.6, ls="--")
    ax.text(tmean + 2, 0.5 * top, "tail mean $E[\\lambda \\mid \\lambda > c]$", ha="left", va="top",
            fontsize=8.5, color=C2)
    ax.text(c + 24, 0.2 * top, "$P(\\lambda > c)$ = hatched area", ha="left", va="center", fontsize=9, color=C2)
    ax.set_xlim(8, 110), ax.set_ylim(0, 1.15 * top)
    ax.set_yticks([]), ax.set_xticks([c], ["$c$"])
    ax.set_xlabel("price $\\lambda$ (\\$/MWh)"), ax.set_ylabel("probability density")
    save(fig, "pjm5_slides1d", "price_quantities", formats)


def run(formats, names):
    slide_fonts()
    for name in names or FIGURES:
        FIGURES[name](formats)
        print("wrote", name)
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true")
    parser.add_argument("names", nargs="*")
    a = parser.parse_args()
    run(("pdf", "png") if a.png else ("pdf",), a.names)
