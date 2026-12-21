"""Draft figures for notes/paper_outline.tex (output in notes/fig_drafts/).

Run all: MPLBACKEND=Agg uv run python figures/paper_outline_drafts.py --png
Run one or more: ... --only regions years   (names: regions, years, floor, nstar, budget2, battery2, reversal)
"""
import argparse
import re
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors
import scipy.stats
from figures import plots
from figures.style import new_fig, paper_fonts
from experiments.pjm5_models import STD_FRAC
from lmpsens.distributions import SkewT
from experiments import grid_cases

paper_fonts()
plt.rcParams.update({"pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
C1, C2, C3, INK, INK2, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#0b0b0b", "#52514e", "#e4e3df"
OUT = "/home/wwheele1/forecasting_sensitivity/notes/fig_drafts/"
R = "/home/wwheele1/forecasting_sensitivity/results/"
PNG = False


def save(fig, name):
    fig.savefig(OUT + name + ".pdf")
    if PNG:
        fig.savefig(OUT + name + ".png", dpi=150)


def wquantile(v, w, qs):
    """Weighted quantiles of v (n,) with weights w (n,): inverse of the weighted empirical CDF."""
    i = np.argsort(v); c = np.cumsum(w[i]) / w.sum()
    return np.interp(qs, c - w[i] / (2 * w.sum()), v[i])


def strata_draws():
    """NY stratified IS run: V (n,) and weights (n,) = 1/(K n_h) for 4 equal-probability strata."""
    d = pd.read_parquet(R + "ny_nested/outer_is/strata_IS_R300top.parquet")
    nh = d.groupby("stratum").size()
    w = 1.0 / (4 * d.stratum.map(nh).to_numpy())
    return d.V.to_numpy(), w


# values of the NY battery run (strata_IS_R300top.md)
V0, V0SE = 40.17, 0.68           # pre-cap theta0 value, nested_all_T_corr3/battery/summary.md (no capped V0 stored)
VAR1, NSTAR = 4.345e4, 145       # single-sample variance of the theta0 estimator input; n* = VAR1 / 299


# 1. region map with two error models -------------------------------------------------------------------
CENTER = (35.0, -25.0)           # forecast point (MW from the 320/260 MW point at B, D), inside the 23.7 $/MWh region near its corner at about (75, -50)
BIAS = (0.6, 1.0)                # shifted model: mean shift in units of the fitted sd (B, D)
SPREAD = 1.4


def draft_regions():
    cm = pd.read_parquet(R + "pjm5_models/candidate_maps.parquet")
    d = cm[cm.point.str.contains("chosen")]
    x, y = np.unique(d.xi_B), np.unique(d.xi_D)
    price = d.set_index(["xi_B", "xi_D"]).lmp_B.unstack().loc[x, y].to_numpy()
    sb, sd = STD_FRAC * d.f_B.iloc[0], STD_FRAC * d.f_D.iloc[0]
    xr, yr = x - CENTER[0], y - CENTER[1]   # the whole map, in error from the forecast
    fig, ax = new_fig(figsize=(3.3, 3.0), layout="constrained")
    plots.region_map(ax, xr, yr, price)
    X, Y = np.meshgrid(xr, yr, indexing="ij")
    def gauss(mb, md, k):
        return np.exp(-(((X - mb) / (k * sb)) ** 2 + ((Y - md) / (k * sd)) ** 2) / 2)
    m1, m2 = gauss(0, 0, 1), gauss(BIAS[0] * sb, BIAS[1] * sd, SPREAD)
    lab2 = f"shifted: bias ({BIAS[0]}, {BIAS[1]}) sd, spread x{SPREAD}"
    for m, c, ls, lab in [(m1, C1, "--", "fitted"), (m2, C2, ":", lab2)]:
        ax.contour(xr, yr, m.T, levels=[np.exp(-2), np.exp(-0.5)], colors=c, linestyles=ls, linewidths=1.6)
        ax.plot([], [], c=c, ls=ls, lw=1.6, label=lab)
    ax.plot(0, 0, "+", color=INK, ms=8, mew=1.5)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, fontsize=6.5, frameon=False)
    ax.set(xlabel="load error at B (MW)", ylabel="load error at D (MW)")
    plots.price_colorbar(fig, ax, shrink=0.8)
    save(fig, "draft_regions")
    print("forecast point: error (%.0f, %.0f) MW from the 320/260 MW point, i.e. B = %.0f, D = %.0f MW; bias %.1f, %.1f sd = (%.1f, %.1f) MW; spread x%.1f; sd B %.1f D %.1f MW"
          % (*CENTER, 320 + CENTER[0], 260 + CENTER[1], *BIAS, BIAS[0] * sb, BIAS[1] * sd, SPREAD, sb, sd))


# 2. yearly error densities ------------------------------------------------------------------------------


def draft_years():
    years = [2021, 2022, 2023, 2024, 2025]
    ramp = matplotlib.colors.LinearSegmentedColormap.from_list("ramp", ["#c3d9f5", C1, "#0e2f5c"])
    cols = [ramp(t) for t in np.linspace(0, 1, len(years))]
    fig, axes = new_fig(1, 2, figsize=(6.8, 2.6), sharex=True, sharey=True, layout="constrained")
    xs = np.linspace(-0.4, 0.4, 4000)
    for j, (iso, zone, title) in enumerate(zip(["nyiso", "ercot"], ["NYC", "COAST"], ["New York (NYC)", "Texas (COAST)"])):
        p = pd.read_parquet(R + f"{iso}_params/params.parquet")
        q = p[(p.grouping == "season") & (p.period == "summer") & (p.block == "16-19") & (p.zone == zone)]
        P = q.pivot(index="year", columns="parameter", values="value")
        sy = pd.read_parquet(R + f"{iso}_params/skew_years.parquet").query("grouping == 'season' and period == 'summer' and zone == @zone").set_index("year")
        for yr, c in zip(years, cols):
            r, f = P.loc[yr], sy.loc[yr]; s_ = np.exp(r.log_s)
            m = SkewT(r.b * s_, s_, min(f.nu, 60.0), f.g)   # bias, sd: summer 16-19 moments; shape (nu, g): whole-day ML fit of the summer
            axes[j].plot(xs * 100, np.exp(m.logpdf(xs)) / 100, color=c, lw=1.6, label=str(yr))
            print(iso, yr, "bias %.2f sd, zone sd %.2f%% of load, nu %.1f, g %.3f" % (r.b, 100 * s_, f.nu, f.g))
        # all years: the theta0 fit of the nested runs (grid_cases.zone_cell mean of b, log_s over years; zone_fits.parquet
        # ML shape in standardised units), error = s (b + z)
        cell = grid_cases.zone_cell(iso).loc[zone]
        zf = grid_cases.zone_fit_marginals(iso, [zone]).loc[zone]; s_ = np.exp(cell.log_s)
        m = SkewT(s_ * (cell.b + zf["mean"]), s_ * zf["sd"], zf.nu, zf.g)
        axes[j].plot(xs * 100, np.exp(m.logpdf(xs)) / 100, color=INK, lw=2.6, label="all years")
        axes[j].set_title(title)
        axes[j].axvline(0, color=INK2, lw=0.6)
        axes[j].set(xlim=(-24, 24), yticks=[])
        axes[j].set_xlabel("load forecast error (% of load)")
    axes[0].set_ylabel("density")
    axes[1].legend(frameon=False, loc="upper right", title="summer 16-19 h")
    save(fig, "draft_years")


# 3. sampling interval vs spread over parameter draws ---------------------------------------------------
def draft_floor():
    md = open(R + "ny_nested/outer_is/strata_IS_R300top.md").read()
    EV, SIG = [float(x) for x in re.search(r"\| 3100 \| \d+ \| ([\d.]+) \+- [\d.]+ .*?\| ([\d.]+) \+- [\d.]+ ", md).groups()]
    nstar = VAR1 / SIG**2
    n = np.linspace(1, 600, 600)
    half = np.sqrt(VAR1 / n)
    fig, ax = new_fig(figsize=(3.3, 2.3), layout="constrained")
    ax.fill_between(n, V0 - half, V0 + half, color=C1, alpha=0.35, lw=0, label="fitted parameters, ±1 se")
    ax.fill_between([0, 600], EV - SIG, EV + SIG, color=C2, alpha=0.25, lw=0, label="over parameter draws, ±1 sd")
    ax.axhline(V0, color=C1, lw=1.0); ax.axhline(EV, color=C2, lw=1.0)
    ax.axvline(nstar, color=INK, ls=":", lw=0.8, label=f"n* = {nstar:.0f}")
    ax.set(xlim=(0, 600), ylim=(0, 90), xlabel="samples n", ylabel="battery value V ($/MWh)")
    ax.grid(color=GRID, lw=0.5); ax.legend(frameon=False, fontsize=6.5, loc="upper right")
    save(fig, "draft_floor")
    print("floor: V0 %.2f (pre-cap), E[V] %.2f, sigma_dist %.2f, sd1 %.1f, n* = %.2f (script constant NSTAR %d)" % (V0, EV, SIG, np.sqrt(VAR1), nstar, NSTAR))


# 4. n* table, all statistics ---------------------------------------------------------------------------
def table(path):
    """Rows of the first statistics table of a nested summary.md: {stat: [cells]}."""
    rows = {}
    for line in open(path):
        if line.startswith("| ") and "±" in line and "B²" in line or (line.startswith("| P(shed)") and "±" in line):
            cells = [c.strip() for c in line.strip().strip("|").split(" | ")]
            rows.setdefault(cells[0], cells)
    return rows


SPEC = {"Texas": R + "texas2k_nested/mixbus_T_B2000", "New York (pre-cap)": R + "ny_nested/nested_all_T_corr3"}
_rows = {}


def rows_of(name):
    if name not in _rows:
        _rows[name] = table(SPEC[name] + "/summary.md")
    return _rows[name]


def stats_for(name):
    """[(label, q name)] for the first two buses and P(shed)."""
    t = list(rows_of(name))
    buses = [m.group(1) for s in t if (m := re.fullmatch(r"E\[λ(\d+)\]", s))][:2]
    out = []
    for kind, pat in [("E[λ]", r"E\[λ{b}\]"), ("P(λ>c)", r"P\(λ{b}>.*\)"), ("E[(λ-c)+]", r"E\[\(λ{b}−.*\)\+\]")]:
        for b in buses:
            out.append((f"{kind}\n{b}", next(s for s in t if re.fullmatch(pat.format(b=b), s))))
    out.append(("P(shed)", "P(shed)"))
    return out


def nested_table(path):
    """{statistic: (Q0, Q0 se, nested sd, se)} from the first 'variant all' table of summary.md (columns Q0 ± se, nested sd ± se)."""
    out, on = {}, False
    for line in open(path):
        if line.startswith("### variant all"):
            on = not on and not out
            continue
        if on and line.startswith("| ") and "±" in line and not line.startswith("| statistic"):
            c = [x.strip() for x in line.strip().strip("|").split(" | ")]
            if "nan" in c[2] or c[0].startswith("E[λ_"):
                continue
            q0, q0se = [float(v) for v in c[1].split(" ± ")]
            sd, sdse = [float(v) for v in c[2].split(" ± ")]
            out[c[0]] = (q0, q0se, sd, sdse)
        elif on and line.startswith("##") and out:
            break
    return out


def _sig(x, n):
    """x rounded to n significant figures, plain decimal notation (no exponent)."""
    d = n - 1 - int(np.floor(np.log10(abs(x))))
    return f"{round(x, d):.{max(d, 0)}f}"


def exact_threshold(lam, c_round, q0):
    """The sample value within 0.01 of the rounded threshold c_round at which P(lam > c) equals q0 (the summary rounds c to 2 decimals,
    and the price has point masses, so 31.50 and the exact c = 31.50128 give P = 0.986 and 0.0922)."""
    srt = np.sort(lam); u = np.unique(srt[abs(srt - c_round) <= 0.0101])
    pr = 1 - np.searchsorted(srt, u, side="right") / len(srt)
    i = np.argmin(abs(pr - q0)); assert abs(pr[i] - q0) < 1e-4, (c_round, pr[i], q0)
    return u[i]


def nstar_table():
    """Print the LaTeX rows of tab:prop_nstar: n* = sd1^2 / sigma_nested^2 +- se, se(n*) = 2 n* se(sigma)/sigma.
    sd1 = single-sample sd at theta0 from samples.parquet (n = 1e5); sigma_nested, se from the 'variant all' table."""
    grids = [("New York", R + "ny_nested/nested_all_T_corr3", np.inf, ["1486", "1493"]),
             ("Texas", R + "texas2k_nested/mixbus_T_B2000", 5000.0, ["7293", "7049", "7337", "6320"])]
    lines = []
    for grid, path, cap, buses in grids:
        nt = nested_table(path + "/summary.md")
        d = pd.read_parquet(path + "/samples.parquet")
        res = {}
        def n_star(key, x):
            q0, q0se, sd, sdse = nt[key]
            sd1 = x.std(ddof=1)
            check = abs(sd1 - q0se * np.sqrt(len(x))) / sd1
            ns = sd1**2 / sd**2
            res[key] = (ns, 2 * ns * sdse / sd)
            print(f"{grid} {key}: Q0 {q0:.4g} (sample mean {x.mean():.4g}), sd1 {sd1:.4g} vs se*sqrt(n) {q0se * np.sqrt(len(x)):.4g} (rel diff {check:.1%}), nested sd {sd:.4g} +- {sdse:.2g}, n* {ns:.4g} +- {res[key][1]:.2g}")
            assert check < 0.05   # the summary rounds se to 2 significant figures
        n_star("P(shed)", (d.shed_mw > 0).to_numpy(float))
        cells = {}
        for b in buses:
            lam = np.minimum(d[f"lmp_{b}"].to_numpy(), cap)
            kE = f"E[λ{b}]"
            kP = next(k for k in nt if re.fullmatch(rf"P\(λ{b}>.*\)", k))
            c_round = re.search(r">([\d.]+)\)", kP).group(1)
            c = exact_threshold(lam, float(c_round), nt[kP][0])
            kX = next(k for k in nt if re.fullmatch(rf"E\[\(λ{b}−.*\)\+\]", k))
            n_star(kE, lam); n_star(kP, (lam > c).astype(float)); n_star(kX, np.maximum(lam - c, 0))
            cells[b] = (c_round, kE, kP, kX)
        def f(key):
            ns, se = res[key]
            d_ = 2 - 1 - int(np.floor(np.log10(se)))
            return f"{round(ns, d_):.{max(d_, 0)}f} $\\pm$ {round(se, d_):.{max(d_, 0)}f}"
        for i, b in enumerate(buses):
            c_round, kE, kP, kX = cells[b]
            last = f("P(shed)") if i == 0 else ""
            lines.append(f"{grid if i == 0 else ''} & {b} & {c_round} & {f(kE)} & {f(kP)} & {f(kX)} & {last} \\\\")
        lines.append("\\midrule" if grid == "New York" else "")
    print("\n".join(l for l in lines if l))


# 5. budget ------------------------------------------------------------------------------------------
def draft_budget2():
    GR = ["bias", "spread", "skew", "corr.", "nugget", "tail"]
    COLS = [C1, C2, C3, "#52514e", "#9b9a96", "#d6d5d1"]
    COL = {"bias": 2, "spread": 3, "tail": 4, "skew": 5, "corr.": 6, "nugget": 9}
    def b2(cell):
        m = re.search(r"B² (-?[\d.e+-]+)", cell)
        return max(float(m.group(1)), 0.0)
    fig, axes = new_fig(1, 2, figsize=(6.8, 2.4), sharey=False, layout="constrained")
    for ax, name in zip(axes, SPEC):
        sp = stats_for(name); sel = sp[0:2] + sp[2:4] + sp[-1:]
        for i, (lab, qn) in enumerate(sel):
            v = np.array([b2(rows_of(name)[qn][COL[g]]) for g in GR]); s = v / v.sum(); left = 0
            for j, xv in enumerate(s):
                ax.barh(i, xv, left=left, color=COLS[j], edgecolor="white", lw=0.4, label=GR[j] if i == 0 else None); left += xv
        ax.set(yticks=range(len(sel)), yticklabels=[l.replace("\n", " ") for l, _ in sel], xlim=(0, 1), title=name,
               xlabel="share of $B^2$"); ax.invert_yaxis()
    axes[1].legend(ncol=3, fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(-0.3, -0.25))
    save(fig, "draft_budget2")


# 6. battery decision: gains -------------------------------------------------------------------------
def draft_battery2():
    V, w = strata_draws()
    EV = np.sum(w * V) / w.sum()
    lo, hi = wquantile(V, w, [0.01, 0.99])
    EVse = 0.21   # strata_IS_R300top.md
    fig, ax = new_fig(figsize=(3.6, 3.0), layout="constrained")
    K = np.array([25, 60])
    # fan: slices between consecutive quantiles 1%, 1.5%, ..., 99%; opacity at quantile level p follows the
    # standard normal density at the same level, phi(Phi^-1(p)) / phi(0) = exp(-z^2/2), e.g. e^-1/2 at 15.9% and 84.1%
    qs = np.arange(0.01, 0.9901, 0.005); qv = wquantile(V, w, qs)
    def fan_alpha(p):
        return 0.55 * np.exp(-0.5 * scipy.stats.norm.ppf(p) ** 2)
    for a, b, pa, pb in zip(qv[:-1], qv[1:], qs[:-1], qs[1:]):
        ax.axhspan(a, b, color=C2, alpha=fan_alpha((pa + pb) / 2), lw=0)
    # colorbar for the fan: the shading colour (C2 at fan_alpha over white) as a function of the quantile level
    rgb = np.array(matplotlib.colors.to_rgb(C2)); lev = np.linspace(0.01, 0.99, 197)
    cols = [tuple(1 - a * (1 - rgb)) for a in fan_alpha(lev)]
    sm = plt.cm.ScalarMappable(cmap=matplotlib.colors.ListedColormap(cols), norm=matplotlib.colors.Normalize(1, 99))
    cb = fig.colorbar(sm, ax=ax, shrink=0.8, ticks=[1, 25, 50, 75, 99])
    cb.set_label("quantile of V over draws (%)"); cb.outline.set_visible(False)
    b1 = ax.fill_between(K, V0 - V0SE, V0 + V0SE, color=C1, alpha=0.35, lw=0)
    l1 = ax.axhline(V0, color=C1, lw=1.6)
    b2 = ax.fill_between(K, EV - EVse, EV + EVse, color=C2, alpha=0.4, lw=0)
    l2 = ax.axhline(EV, color=C2, lw=1.6)
    l3, = ax.plot(K, K, color=INK, lw=1.2)
    ax.set(xlim=(25, 60), ylim=(25, 60), xlabel="fixed payment K ($/MWh)", ylabel="gain ($/MWh)")
    ax.legend([(b1, l1), (b2, l2), l3],
              ["keeping, fitted parameters (shade: ±1 se Monte Carlo error)", "keeping, mean over parameter draws (same)", "selling at K"],
              frameon=False, fontsize=6.2, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    save(fig, "draft_battery2")
    print("battery2: V0 %.2f +- %.2f (±1 se band), E[V] %.2f (weighted; run md 44.66 +- 0.21), weighted 1%% and 99%% quantiles of V %.2f to %.2f" % (V0, V0SE, EV, lo, hi))


# 7. battery decision: reversal over K -----------------------------------------------------------------
def draft_reversal():
    d = pd.read_parquet(R + "ny_nested/outer_is/reversal.parquet")
    v0 = 39.78   # capped V at the fitted parameters, strata_IS_R300top.md
    fig, ax = new_fig(figsize=(3.6, 2.6), layout="constrained")
    ax.fill_between(d.K, d.corr_keep - d.corr_keep_se, d.corr_keep + d.corr_keep_se, color=C1, alpha=0.35, lw=0)
    l1, = ax.plot(d.K, d.corr_keep, color=C1, lw=1.6)
    l2, = ax.step([d.K.min(), v0, d.K.max()], [1, 0, 0], where="post", color=INK, lw=1.2)
    ax.set(xlim=(d.K.min(), d.K.max()), ylim=(0, 1.02), xlabel="fixed payment K ($/MWh)", ylabel="share of parameter draws")
    ax.legend([l1, l2], ["draws for which keeping pays more (shade: ±1 se)", "fitted parameters: keep (1) or accept K (0)"],
              frameon=False, fontsize=6.2, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    save(fig, "draft_reversal")

# 8. nested intervals and B against nested sd (strata_A_ml, NY and TX) -----------------------------------
TYPES = [("E[λ]", "E"), ("E[(λ−c)+]", "E+"), ("P(λ>c)", "P"), ("T", "T"), ("P(shed)", "Ps")]
TYPE_COLOR = {"E": C1, "E+": C2, "P": C3, "T": INK, "Ps": INK2}
TYPE_MARK = {"E": "o", "E+": "s", "P": "^", "T": "D", "Ps": "v"}
CASES = {"NY": ("ny_nested", "VOLL 2000"), "TX": ("texas2k_nested", "VOLL 5000")}


def stat_type(q):
    if q.startswith("E[(") : return "E+"
    if q.startswith("E[λ_"): return None
    if q.startswith("E[λ"): return "E"
    if q.startswith("P(shed"): return "Ps"
    if q.startswith("P("): return "P"
    if q.startswith("T("): return "T"


def bus_of(q):
    m = re.search(r"λ(\d+)", q)
    return m.group(1) if m else "all"


def nested_cases(case):
    """Per case (bus x statistic) rows of the error table with the weighted nested 5% and 95% of the per-draw means.
    Weights 1/(4 n_h): the 4 strata have equal probability and n_h draws each."""
    d = R + CASES[case][0] + "/strata_A_ml/"
    et = pd.read_parquet(d + "error_table.parquet")
    nd = pd.read_parquet(d + "nested.parquet")
    et["type"] = et.q.map(stat_type); et = et[et.type.notna()].copy()
    lo, hi, wm = [], [], []
    for q in et.q:
        g = nd[nd.q == q]
        w = 1.0 / (4 * g.stratum.map(g.groupby("stratum").size()).to_numpy())
        v = g.Qbar.to_numpy()
        a, b = wquantile(v, w, [0.05, 0.95]); lo.append(a); hi.append(b); wm.append((v * w).sum() / w.sum())
    et["q05"], et["q95"], et["wmean"] = lo, hi, wm
    et["bus"] = et.q.map(bus_of); et["grid"] = case
    return et


GRIDS = {"NY": dict(case="ny", bus=1486, voll=2000.0, moderate=1000.0, fam="ny_family_paired_scarcity_iso", boot="ny_bootstrap_scarcity_iso",
                    price_buses=[1486, 1493, 651, 818], zones="UW_PERFORM_NY"),
         "TX": dict(case="texas2k", bus=7293, voll=5000.0, moderate=1000.0, fam="texas2k_family_paired_scarcity_iso_fs6000",
                    boot="texas2k_bootstrap_scarcity_iso_fs6000", price_buses=[7293, 7049, 7337, 6320], zones="Texas2k_series2025")}
STATS = [("E", "$\\mathrm{E}[\\lambda]$ (\\$/MWh)"), ("P", "$P(\\lambda>c)$"), ("E+", "$\\mathrm{E}[(\\lambda-c)_+]$ (\\$/MWh)"),
         ("T", "$T$ (\\$/MWh)"), ("Ps", "$P(\\mathrm{shed})$")]


def moderate_tables(g):
    """(interval table, exceedance curve table) of the reserve-curve run of grid dict g, from experiments/moderate_cap_stats.py output."""
    from experiments import moderate_cap_stats as mc
    d = R + f"cap_sweep/{g['case']}_{mc.TAGS[g['case']]}/"
    return mc.interval_table(pd.read_parquet(d + "moderate_cap_draws.parquet")), mc.curve_table(pd.read_parquet(d + "exceed_draws.parquet"))


def draft_intervals():
    """Nested 5-95% of the per-draw means (shrunk to the nested sd net of inner noise) relative to the value at theta0, first price bus: moderate cap
    and VOLL cap for E, E+, T; one bar for P and P(shed), which do not depend on a cap above c. Lower ends at or below 0.03 are clipped to 0.03 (log
    axis; a shifted log would put the ratio on a different scale per statistic). One shared y range for both grids."""
    fig, axs = new_fig(1, 2, figsize=(7.0, 3.0), sharey=True, layout="constrained")
    cols = [C1, C2]
    neutral = "#52514e"
    capdep = {"E": 0, "E+": 2, "T": 3}
    top = 0
    for ax, (name, g) in zip(axs, GRIDS.items()):
        t, _ = moderate_tables(g)
        lo, hi, mid = (np.full((5, 2), np.nan) for _ in range(3))
        one = {}
        for j, (k, _) in enumerate(STATS):
            for m, cap in enumerate([g["moderate"], g["voll"]]):
                r = t[(t.cap == cap) & (t.stat == k)].iloc[0]
                v = (max(r.q05 / r.Q0, 0.03), r.q95 / r.Q0, r["mean"] / r.Q0)
                if k in ("P", "Ps"):
                    one[j] = v if m == 1 else one.get(j, v)
                    assert np.allclose(v, one[j]), (k, v, one[j])
                else:
                    lo[j, m], hi[j, m], mid[j, m] = v
        ax.axhline(1.0, color=INK2, lw=0.7, ls="--", zorder=1)
        plots.grouped_intervals(ax, ["E[$\\lambda$]", "$P(\\lambda>c)$", "E[$(\\lambda-c)_+$]", "$T$", "$P$(shed)"], lo, hi, mid, cols, width=0.3, lw=7)
        for j, (l_, h_, m_) in one.items():
            ax.plot([j, j], [l_, h_], color=neutral, lw=7, solid_capstyle="butt", zorder=3)
            ax.plot([j], [m_], marker="_", color=INK, ms=9.8, mew=2, zorder=4)
        top = max(top, np.nanmax(hi), max(v[1] for v in one.values()))
        ax.set_yscale("log"); ax.set_title(f"{name}, bus {g['bus']}", fontsize=8)
        ax.tick_params(axis="x", labelsize=7)
    for ax in axs:
        ax.set_ylim(0.03, top * 1.3)
    axs[0].set_ylabel("statistic / value at fitted parameters")
    h = [plt.Line2D([], [], color=c, lw=5) for c in cols + [neutral]] + [plt.Line2D([], [], marker="_", color=INK, ls="", ms=7, mew=1.6)]
    fig.legend(h, ["moderate cap", "VOLL cap", "no cap dependence", "nested mean"], loc="outside lower center", ncol=4, frameon=False, fontsize=7)
    save(fig, "draft_intervals")
    for name, g in GRIDS.items():
        t, _ = moderate_tables(g)
        print(name, "clipped lower ends:", t[(t.q05 / t.Q0) <= 0.03][["cap", "stat"]].values.tolist())


def draft_exceed():
    """P(min(lambda, VOLL) > x) at the first price bus against x: value at theta0, nested mean and nested 5-95% band; 27 thresholds from the
    theta0 0.9 quantile to VOLL (recomputed from inner.parquet), log y with values below 1e-4 clipped."""
    fig, axs = new_fig(1, 2, figsize=(7.0, 2.8), sharey=True, layout="constrained")
    for ax, (name, g) in zip(axs, GRIDS.items()):
        _, e = moderate_tables(g)
        e = e[e.x < g["voll"]]
        plots.exceedance_curves(ax, e.x.to_numpy(), e.Q0.to_numpy(), e["mean"].to_numpy(), e.q05.to_numpy(), e.q95.to_numpy(), floor=1e-4)
        ax.set_yscale("log"); ax.set_ylim(1e-4, 0.3); ax.set_xlabel("price x ($/MWh)"); ax.set_title(f"{name}, bus {g['bus']}", fontsize=8)
    axs[0].set_ylabel("$P(\\lambda>x)$")
    h = [plt.Line2D([], [], color=C1, lw=1.2), plt.Line2D([], [], color=C2, lw=1.2), plt.Rectangle((0, 0), 1, 1, color=C2, alpha=0.25, lw=0)]
    fig.legend(h, ["fitted parameters", "nested mean", "nested 5-95%"], loc="outside lower center", ncol=3, frameon=False, fontsize=7)
    save(fig, "draft_exceed")


def family_stats(g):
    """DataFrame (arm, stat) -> value for the three families at the first price bus (capped prices, thresholds of thresholds.parquet)."""
    d = R + g["fam"] + "/"
    s = pd.read_parquet(d + "samples.parquet")
    th = pd.read_parquet(d + "thresholds.parquet")
    c = th[(th.bus == g["bus"]) & (th.side == "up")].c.iloc[0]
    out = {}
    for arm, x in s.groupby("arm"):
        lam = np.minimum(x[f"lmp_{g['bus']}"].to_numpy(), g["voll"])
        p, ep = (lam > c).mean(), np.maximum(lam - c, 0).mean()
        out[arm] = {"E": lam.mean(), "P": p, "E+": ep, "T": c + ep / p, "Ps": (x.shed_mw.to_numpy() > 0).mean()}
    return out


def boot_interval(g):
    """Data sampling (replicates.parquet, replicates_tail.parquet) 5%, 95% and mean per statistic at the first price bus."""
    d = R + g["boot"] + "/"
    r, t, b = pd.read_parquet(d + "replicates.parquet"), pd.read_parquet(d + "replicates_tail.parquet"), g["bus"]
    cols = {"E": [c for c in r.columns if c == f"E[λ{b}]"][0], "P": [c for c in r.columns if c.startswith(f"P(λ{b}>")][0],
            "E+": [c for c in r.columns if c.startswith(f"E[(λ{b}−")][0], "Ps": "P(shed)"}
    out = {k: r[c] for k, c in cols.items()}
    out["T"] = t[f"T_{b}"]
    return {k: (v.quantile(0.05), v.quantile(0.95), v.mean()) for k, v in out.items()}


def nested_interval_nonfirst(g):
    """Dict stat -> (Q0, q05, q95, mean) of the nested parameter draws at a price bus other than the first (VOLL cap), from the saved per-draw means of the
    stratified nested run (nested.parquet; same shrink and weights as moderate_cap_stats.summarize)."""
    from experiments import moderate_cap_stats as mc
    d = R + "texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/"
    nd, et = pd.read_parquet(d + "nested.parquet"), pd.read_parquet(d + "error_table.parquet").set_index("q")
    strat = nd[["draw", "stratum"]].drop_duplicates().set_index("draw").stratum
    b = g["bus"]
    names = {"E": f"E[λ{b}]", "P": next(q for q in et.index if q.startswith(f"P(λ{b}>")), "E+": next(q for q in et.index if q.startswith(f"E[(λ{b}−")),
             "T": next(q for q in et.index if q.startswith(f"T(λ{b}>")), "Ps": "P(shed)"}
    out = {}
    for k, q in names.items():
        x = nd[nd.q == q].assign(Q0=et.loc[q, "Q0"], stratum=lambda t: t.draw.map(strat))
        r = mc.summarize(x)
        out[k] = (r.Q0, r.q05, r.q95, r["mean"])
    return out


def draft_family():
    """Per statistic (columns) and price bus (rows: NY bus 1486, Texas buses 7293 and 7049): nested 5-95% of the parameter draws (blue bar), the three
    families at the fitted parameters (points) and the data sampling 5-95% (orange bar). Each panel has its own y axis (different statistic and bus)."""
    fig, axs = new_fig(3, 5, figsize=(7.2, 5.4), layout="constrained")
    mk = {"skewt": "o", "jsu": "s", "nig": "^"}
    rows = [(n, g) for n, g in GRIDS.items()] + [("TX", dict(GRIDS["TX"], bus=7049))]
    for row, (name, g) in zip(axs, rows):
        t, _ = moderate_tables(g) if g["bus"] == GRIDS[name]["bus"] else (None, None)
        ni = nested_interval_nonfirst(g) if t is None else None
        fam, bt = family_stats(g), boot_interval(g)
        for ax, (k, lab) in zip(row, STATS):
            if t is not None:
                r = t[(t.cap == g["voll"]) & (t.stat == k)].iloc[0]
                q05, q95, mean = r.q05, r.q95, r["mean"]
            else:
                _, q05, q95, mean = ni[k]
            lo, hi, mid = bt[k]
            plots.bars_and_points(ax, [(0, q05, q95, mean, C1), (2, lo, hi, mid, C2)],
                                  [(1 + 0.22 * (i - 1), fam[a][k], mk[a], C3) for i, a in enumerate(mk)])
            ax.set_xlim(-0.7, 2.7); ax.set_xticks([]); ax.set_title(lab if row is axs[0] else "", fontsize=7)
            ax.set_ylim(min(0, ax.get_ylim()[0]) if k in ("P", "Ps", "E+") else None, None)
        row[0].set_ylabel(f"{name}, bus {g['bus']}", fontsize=8)
    h = [plt.Line2D([], [], color=C1, lw=5), plt.Line2D([], [], color=C2, lw=5)] + [plt.Line2D([], [], marker=m, color=C3, ls="", ms=4.5, mec=INK, mew=0.6) for m in mk.values()]
    fig.legend(h, ["nested parameter interval", "data sampling interval", "skew-t", "Johnson SU", "NIG"], loc="outside lower center", ncol=5, frameon=False, fontsize=7)
    save(fig, "draft_family")


def draft_map():
    """Bus locations of the two grids (grey) with the price buses marked."""
    fig, axs = new_fig(1, 2, figsize=(7.0, 3.3), layout="constrained")
    mk, cols = ["o", "s", "^", "D"], [C1, C2, C3, "#f2c230"]
    for ax, (name, g) in zip(axs, GRIDS.items()):
        b = pd.read_csv(f"/home/wwheele1/forecasting_sensitivity/data/{g['zones']}/bus_zones.csv").set_index("bus")
        marks = [(b.lon[x], b.lat[x], m, c, 7) for x, m, c in zip(g["price_buses"], mk, cols)]
        plots.site_map(ax, b[["lon", "lat"]].to_numpy(), marks)
        ax.set_title(name, fontsize=8); ax.set_xlabel("longitude (deg)")
        h = [plt.Line2D([], [], marker=m, color=c, mec=INK, ls="", ms=6) for m, c in zip(mk, cols)]
        ax.legend(h, [f"bus {x}" for x in g["price_buses"]], loc="upper center", bbox_to_anchor=(0.5, -0.2), frameon=False, fontsize=7, ncol=2)
    axs[0].set_ylabel("latitude (deg)")
    save(fig, "draft_map")


def draft_B_vs_sd():
    et = pd.concat([nested_cases(c) for c in CASES])
    et = et[et.B.notna() & (et.B > 0)]
    fig, ax = new_fig(figsize=(3.6, 3.4), layout="constrained")
    plots.identity_scatter(ax, et.nested_sd.to_numpy(), et.B.to_numpy(), xerr=et.nested_sd_se.to_numpy(), yerr=et.B_se.to_numpy(),
                           colors=et.type.map(TYPE_COLOR).tolist(), markers=et.type.map(TYPE_MARK).tolist(),
                           filled=(et.grid == "NY").tolist())
    h = [plt.Line2D([], [], marker=TYPE_MARK[t], color=TYPE_COLOR[t], ls="", ms=4) for _, t in TYPES]
    h += [plt.Line2D([], [], marker="o", color=INK, ls="", ms=4), plt.Line2D([], [], marker="o", color=INK, mfc="white", ls="", ms=4),
          plt.Line2D([], [], color=INK2, ls="--", lw=0.7)]
    ax.legend(h, [n for n, _ in TYPES] + ["NY", "TX", "B = nested sd"], frameon=False, fontsize=6.2, ncol=2,
              loc="upper center", bbox_to_anchor=(0.5, -0.2))
    ax.set(xlabel="nested sd (±1 se; $/MWh or probability)", ylabel="local B (±1 se; same units)")
    save(fig, "draft_B_vs_sd")
    # validation against the 12-14 screening check
    r = et.copy()
    print("B vs nested sd: %d cases, B < sd in %d" % (len(r), (r.B < r.nested_sd).sum()))
    for t in ["E", "E+", "P", "T", "Ps"]:
        g = r[r.type == t]
        print("  %s: n=%d, Spearman(B, sd) = %.2f, B<sd in %d" % (t, len(g), scipy.stats.spearmanr(g.B, g.nested_sd)[0], (g.B < g.nested_sd).sum()))
    print("  B>=sd cases:", r[r.B >= r.nested_sd][["grid", "q"]].values.tolist())
    for c in CASES:
        e = nested_cases(c); print(c, "q05/q95 vs summary check (first rows):", e[["q", "q05", "q95", "wmean", "nested_mean"]].head(3).round(3).values.tolist(),
                                   "min q05/Q0 = %.3g" % (e.q05 / e.Q0).min())


def draft_B_over_sd():
    fig, axs = new_fig(1, 2, figsize=(7.0, 3.0), sharey=True, layout="constrained")
    for ax, case in zip(axs, CASES):
        et = nested_cases(case)
        et = et[et.B.notna()]
        x, gl, tl, rows, k = [], [], [], [], 0
        for name, t in TYPES:
            for _, row in et[et.type == t].iterrows():
                x.append(k); gl.append(name); tl.append(row.bus); rows.append(row); k += 1
            k += 1
        r = pd.DataFrame(rows); x = np.array(x)
        ratio = (r.B / r.nested_sd).to_numpy()
        se = ratio * np.sqrt((r.B_se / r.B) ** 2 + (r.nested_sd_se / r.nested_sd) ** 2).to_numpy()  # delta method, B and sd independent
        ax.axhline(1, color=INK2, lw=0.7, ls="--", zorder=1)
        for t in TYPE_COLOR:
            m = (r.type == t).to_numpy()
            ax.errorbar(x[m], ratio[m], yerr=se[m], fmt=TYPE_MARK[t], color=TYPE_COLOR[t], ms=4, lw=0.8, capsize=1.5, zorder=3)
        plots.grouped_ticks(ax, x, gl, tl)
        ax.set_title(case, fontsize=8); ax.set_xlim(-0.8, k - 0.2)
        print(case, "B/sd range %.2f to %.2f" % (ratio.min(), ratio.max()))
    axs[0].set_ylabel("local B / nested sd"); axs[0].set_ylim(0, None)
    h = [plt.Line2D([], [], marker=TYPE_MARK[t], color=TYPE_COLOR[t], ls="", ms=4) for _, t in TYPES]
    h.append(plt.Line2D([], [], color=INK2, ls="--", lw=0.7))
    fig.legend(h, [n for n, _ in TYPES] + ["B = nested sd"], loc="outside lower center", ncol=6, frameon=False, fontsize=7)
    save(fig, "draft_B_over_sd")


FIGS = {"regions": draft_regions, "years": draft_years, "floor": draft_floor, "nstar": nstar_table,
        "budget2": draft_budget2, "battery2": draft_battery2, "reversal": draft_reversal,
        "intervals": draft_intervals, "exceed": draft_exceed, "family": draft_family, "map": draft_map, "bvssd": draft_B_vs_sd, "bratio": draft_B_over_sd}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--png", action="store_true")
    ap.add_argument("--only", nargs="*", choices=list(FIGS))
    a = ap.parse_args(); PNG = a.png
    for k in a.only or [f for f in FIGS if f != "bvssd"]:
        FIGS[k]()
    plt.show()
