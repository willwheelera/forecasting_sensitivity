"""Slide figures for the New York (ny) and Texas (texas2k) grid results, from results/ny_*, results/texas2k_*.

Run:  uv run python figures/grids.py [--png]

Saved to results/grids_figures/ (slide size, 5.6 in wide; PDF, --png also writes PNG copies):
  fig1_bands_slide      linear interval B by parameter group, NY and TX (skew-t runs)
  fig2_nested_slide     NY and TX: nested 5-95% range of the per-draw mean against the linear range Q0 ± 1.645 B (the nested run's groups), per statistic
  fig3_tx_draws_slide   TX: per-draw means of the statistic with the normal (sd = linear interval) overlaid
  fig4_is_slide         plain vs importance sampling for P(shed), NY and TX
  fig5_nug_slide        nugget endpoints by common random numbers: paired vs unpaired se
  fig6_methods_<stat>_slide  E[λ], P(λ > c), P(shed): 5-95% ranges from linear response, nested and data sampling, NY and TX
  fig7_degenerate_gap  notes figure: TX bus 7293, up/down price gap against the linear and nested parameter intervals
  fig8_shed_scan       notes figure: conditional common-mode scan, P(shed | s) and the density of s among shedding draws, NY | TX
Nested runs (results/ny_nested/nested_all_T_corr3: s1619 fit, same-zone log s|1/nu and bias|1/nu correlated; results/texas2k_nested/nested_all_T2: s1619 fit, independent groups) draw bias, spread, tail and skew together; reruns with rho and nug (a nested.parquet with a nug column) add them to the linear groups.
With MPLBACKEND=Agg nothing is shown.
"""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib
import numpy as np
import pandas as pd

from experiments.is_ratio import shed_indicator
from figures import plots
from matplotlib.lines import Line2D
from figures.style import C1, C2, C3, INK2, SURFACE, new_fig, paper_fonts, slide_fonts

R = Path(__file__).resolve().parents[1] / "results"
OUT = R / "grids_figures"
GROUPS = [("bias", "bias b"), ("spread", "spread s"), ("tail", "tail 1/ν"), ("skew", "skew g"), ("rho", "correlation ρ"), ("nug", "nugget η")]
# (statistic in delta.parquet, short label) per case; prices in $/MWh, probabilities unitless
CASES = {"NY": dict(
    delta=R / "ny_nested/nested_all_T_corr3/delta.parquet", title="New York",
    prices=[("E[λ1486]", "E[λ] bus 1486"), ("E[λ1493]", "E[λ] bus 1493")],
    probs=[("P(λ1486>32.49)", "P(λ1486 > 32.5)"), ("P(λ1493>31.50)", "P(λ1493 > 31.5)"), ("P(shed)", "P(shed)")]),
    "TX": dict(
    delta=R / "texas2k_nested/nested_all_T2/delta.parquet", title="Texas (texas2k)",
    prices=[("E[λ7293]", "E[λ] bus 7293"), ("E[λ7049]", "E[λ] bus 7049")],
    probs=[("P(λ7293>234.97)", "P(λ7293 > 235)"), ("P(λ7049>38.29)", "P(λ7049 > 38.6)"), ("P(shed)", "P(shed)")])}
NESTED = {"NY": R / "ny_nested/nested_all_T_corr3", "TX": R / "texas2k_nested/nested_all_T2"}
MARKS = ["o", "s", "^"]


def save(fig, name, formats, tight=True):
    """tight=False keeps the figure at its drawn size (slide slots included without scaling)."""
    for ext in formats:
        fig.savefig(OUT / f"{name}.{ext}", dpi=200, bbox_inches="tight" if tight else None)


def legend_below(fig, ax, ncol=3):
    """One legend under the figure from the series of ax, so that it never covers data."""
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=ncol, fontsize=8)


def band_panel(ax, delta, stats, groups=GROUPS, log=False, nested=None):
    """Rows = parameter groups, one dot per statistic: B ± se_B. B clipped to 0 (variance not resolved) is left out and
    the row is marked 'not resolved' when all of its statistics are."""
    labels = [g[1] for g in groups]
    series, errors = {}, {}
    for (q, name), col, mk in zip(stats, [C1, C2, C3], MARKS):
        d = delta[(delta.q == q)].set_index("group").loc[[g[0] for g in groups]]
        b = d.B.to_numpy().copy()
        b[b <= 0] = np.nan
        se = d.se_B.fillna(0).to_numpy()
        se = np.minimum(se, 0.9 * b) if log else se
        if not log:  # B >= 0, so the lower bar stops at 0
            se = np.vstack([np.minimum(se, np.nan_to_num(b)), se])
        series[name], errors[name] = (b, col, mk), se
    plots.row_dots(ax, labels, series, errors=errors, offsets=dict(zip(series, [0.2, 0, -0.2][:len(series)])))
    if nested:  # open diamonds: nested sd of all four nested groups (the only nested run); drawn at the bias row
        row = len(groups) - 1 - [g[0] for g in groups].index("bias")
        for (q, _), col, off in zip(stats, [C1, C2, C3], [0.2, 0, -0.2]):
            if q in nested:
                sd, se = nested[q][:2]
                ax.errorbar([sd], [row + off], xerr=[[min(se, 0.9 * sd) if log else min(se, sd)], [se]], fmt="D", color=col,
                            mfc=SURFACE, ms=4.5, elinewidth=0.9, capsize=1.5, zorder=5, mew=1.1)
    if log:
        ax.set_xscale("log")
    else:
        ax.set_xlim(left=0)
    allnan = np.all([np.isnan(v[0]) for v in series.values()], axis=0)
    x0 = ax.get_xlim()[0]
    for i, a in enumerate(allnan):
        if a:
            ax.text(x0 if not log else x0 * 1.3, len(groups) - 1 - i, "not resolved", va="center", fontsize=8, color=INK2)


def fig_bands(formats):
    """Linear interval B of the mean prices at the two reported buses, by parameter group, NY and TX (full width)."""
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.7), sharey=True, layout="constrained")
    for j, (key, c) in enumerate(CASES.items()):
        delta = pd.read_parquet(c["delta"])
        band_panel(axes[j], delta, c["prices"])
        axes[j].set_title(c["title"])
        axes[j].set_xlabel("interval B ($/MWh)")
        if key == "NY":  # quadrature total of all groups without / with the correlated cross terms (as summary.md)
            from experiments import cross_group_effect as cge
            q = c["prices"][0][0]
            lb = cge.linear_B("ny", [q], delta, groups=LINEAR_GROUPS).iloc[0]
            axes[j].text(0.97, 0.57, f"bus {q[-5:-1]} total\n{lb.B_ind:.2f} independent\n{lb.B_corr:.2f} correlated",
                         transform=axes[j].transAxes, ha="right", va="center", fontsize=7, color=INK2)
    h, l = axes[0].get_legend_handles_labels()
    axes[0].legend(h, [f"bus {x.split()[-1]}" for x in l], frameon=False, loc="lower right", fontsize=8.5)
    h, l = axes[1].get_legend_handles_labels()
    axes[1].legend(h, [f"bus {x.split()[-1]}" for x in l], frameon=False, loc="lower right", fontsize=8.5)
    save(fig, "fig1_bands_slide", formats)
    return fig


def b_all(d, groups=("bias", "spread", "tail", "skew")):
    """Linear interval of the groups drawn together, per statistic: B = sqrt(sum_g B_g^2) (missing B_g, i.e. B_g^2 < 0,
    counted as 0), se from the se of each B_g. Returns a frame indexed by q with columns Q0, B, se_B."""
    g = d[d.group.isin(groups)].assign(B=lambda x: x.B.fillna(0), se_B=lambda x: x.se_B.fillna(0))
    B = np.sqrt((g.B**2).groupby(g.q).sum())
    se = np.sqrt(((g.B * g.se_B) ** 2).groupby(g.q).sum()) / B
    return pd.DataFrame({"Q0": g.groupby("q").Q0.first(), "B": B, "se_B": se})


def case_nested(key):
    """Linear-interval table (the nested run's groups, summary.md convention: cge.linear_B, signed B^2 summed over the groups,
    plus the cross terms of the correlated pairs for NY) and the per-draw nested means of a case's nested run (NESTED). The
    groups are bias, spread, tail, skew, plus rho and nug if the run drew them (nug column in nested.parquet). Columns Q0,
    B (= B_corr), se_B (relative se of the per-group B_g kept)."""
    from experiments import cross_group_effect as cge
    delta = pd.read_parquet(NESTED[key] / "delta.parquet")
    n = pd.read_parquet(NESTED[key] / "nested.parquet")
    groups = GROUPS_4 + (("rho", "nug") if "nug" in n.columns else ())
    d = b_all(delta, groups)
    case = NESTED[key].parent.name.replace("_nested", "")
    B = cge.linear_B(case, list(d.index), delta, groups=groups).B_corr
    d = d.assign(se_B=d.se_B * B / d.B, B=B)
    return d, n


def tx_nested():
    return case_nested("TX")


NESTED_STATS = {
    "NY": [("$/MWh", [("E[λ1486]", "E[λ] bus 1486"), ("E[λ1493]", "E[λ] bus 1493")]),
           ("probability", [("P(λ1486>32.49)", "P(λ1486 > 32.5)"), ("P(λ1493>31.50)", "P(λ1493 > 31.5)")])],
    "TX": [("$/MWh", [("E[λ7293]", "E[λ] bus 7293"), ("E[λ7049]", "E[λ] bus 7049"),
                      ("E[λ_up−λ_dn 7293]", "E[λ↑ − λ↓] bus 7293")]),
           ("probability", [("P(λ7293>234.97)", "P(λ7293 > 235)"), ("P(λ7049>38.29)", "P(λ7049 > 38.6)"),
                            ("P(shed)", "P(shed)")])]}


NESTED_SLIDE = {"NY": [("E[λ1486]", "bus 1486 mean"), ("E[λ1493]", "bus 1493 mean"), ("P(shed)", "P(shed)")],
                "TX": [("E[λ7293]", "bus 7293 mean"), ("E[λ7049]", "bus 7049 mean"), ("P(shed)", "P(shed)")]}


def fig_nested(formats):
    """Nested against linear parameter ranges for E[lambda] at two buses and P(shed), NY (top row) and TX (bottom row),
    one panel per statistic (own x axis); slide width (5.6 x 2.3 in, saved at drawn size). Bars: nested 5-95% quantiles
    of the per-draw mean over the draws (nested.parquet) and linear Q0 ± 1.645 B (case_nested; no bar, row 'linear n/a', where
    the signed B^2 sum is not positive); tick at Q0. $/MWh or
    probability; raw ISO forecast error model."""
    fig, axes = new_fig(2, 3, figsize=(5.6, 2.3), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, hspace=0.06, wspace=0.04)
    for row, key in zip(axes, ["NY", "TX"]):
        d, n = case_nested(key)
        for j, (ax, (q, lab)) in enumerate(zip(row, NESTED_SLIDE[key])):
            v = n[n.q == q].Qbar.dropna().to_numpy()
            q0, B = d.loc[q, "Q0"], d.loc[q, "B"]
            ok = np.isfinite(B)  # sum of signed B^2 <= 0: no linear bar
            plots.interval_rows(ax, ["nested", "linear" if ok else "linear n/a"], [np.quantile(v, 0.05), q0 - 1.645 * B if ok else None],
                                [np.quantile(v, 0.95), q0 + 1.645 * B if ok else None], [q0, q0], [C3, C2], lw=6, ms=4)
            ax.set_title(f"{'New York' if key == 'NY' else 'Texas'}: {lab}", fontsize=7, pad=2)
            ax.set_xlabel("$/MWh" if q.startswith("E") else "probability", fontsize=7, labelpad=1)
            ax.tick_params(labelsize=7, pad=1)
            if j:
                ax.set_yticklabels([])
    save(fig, "fig2_nested_slide", formats, tight=False)
    return fig


def fig_draws(formats, key="TX"):
    """Per-draw means of three statistics (rows), right half column (2.9 x 3.4 in): histogram of the nested draws with the
    linear normal (sd = linear interval B) and the fitted value."""
    d, n = case_nested(key)
    if key == "TX":
        return fig_draws_tx(d, n, formats)
    fig, axes = new_fig(3, 1, figsize=(2.9, 3.4))
    stats = {"TX": [("E[λ7293]", "E[λ] bus 7293 ($/MWh)"), ("E[λ7049]", "E[λ] bus 7049 ($/MWh)"),
                    ("P(shed)", "P(shed) (probability)")],
             "NY": [("E[λ1486]", "E[λ] bus 1486 ($/MWh)"), ("E[λ1493]", "E[λ] bus 1493 ($/MWh)"),
                    ("P(λ1486>32.49)", "P(λ1486 > 32.5) (probability)")]}[key]
    for ax, (q, lab) in zip(axes, stats):
        v = n[n.q == q].sort_values("draw").Qbar.to_numpy()
        row = d.loc[q]
        plots.draws_histogram(ax, v, row.Q0, row.B, hi=np.quantile(v, 0.99), bins=14, ticks=False)
        ax.set_xlabel(lab, fontsize=8, labelpad=1)
        ax.set_ylabel("density", fontsize=8)
        ax.tick_params(labelsize=8, pad=1)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=C1, alpha=0.55), Line2D([], [], color="k", ls="--", lw=0.9), Line2D([], [], color=C2, lw=1.6)],
               ["nested draws", "fitted value", "normal, sd = linear interval"],
               loc="lower center", ncol=2, fontsize=8, handlelength=1.2, columnspacing=0.8)
    fig.tight_layout(rect=(0, 0.1, 1, 1), pad=0.3, h_pad=0.5)
    save(fig, f"fig3_{key.lower()}_draws_slide", formats)
    return fig


def fig_draws_tx(d, n, formats):
    """TX per-draw means of E[lambda] at bus 7293 and P(shed), 2.7 x 2.05 in, saved at drawn size; one-row legend on top."""
    from matplotlib.patches import Patch
    fig, axes = new_fig(1, 2, figsize=(2.7, 2.05))
    for ax, (q, lab) in zip(axes, [("E[λ7293]", "E[λ] bus 7293 ($/MWh)"), ("P(shed)", "P(shed) (probability)")]):
        v = n[n.q == q].sort_values("draw").Qbar.to_numpy()
        row = d.loc[q]
        plots.draws_histogram(ax, v, row.Q0, row.B, hi=np.quantile(v, 0.99), bins=14, ticks=False)
        ax.set_xlabel(lab, fontsize=7, labelpad=1)
        ax.tick_params(labelsize=7, pad=1)
    fig.legend([Patch(color=C1, alpha=0.55), Line2D([], [], color=C2, lw=1.6), Line2D([], [], color="k", ls="--", lw=0.9)],
               ["nested draws", "normal, sd $B$", "fitted"], loc="upper center", bbox_to_anchor=(0.5, 0.91),
               ncol=3, fontsize=7, frameon=False, handlelength=1.0, columnspacing=0.6, handletextpad=0.4)
    fig.text(0.5, 0.99, "Texas: one value per parameter draw", ha="center", va="top", fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.8), pad=0.3, w_pad=0.6)
    save(fig, "fig3_tx_draws_slide", formats, tight=False)
    return fig


DEMO_N = 10_000  # equal-budget demonstration: first DEMO_N samples of each run (independent draws, no new solves)


def is_demo(path, n=DEMO_N):
    """P(shed) ± se of plain and skew-t IS from the first n saved samples of each run, and the 1M plain reference.
    Returns [(plain, p, se, hits), (IS, p, se, hits)], (ref p, ref se)."""
    s = pd.read_parquet(path, columns=["run", "log_w", "shed_mw"])
    out = []
    for run, m in [("plain skewt", n), ("IS skewt", n), ("plain skewt", None)]:
        x = s[s.run == run]
        x = x.iloc[:m] if m else x
        z = shed_indicator(s, run, m)
        out.append((z.mean(), z.std(ddof=1) / np.sqrt(len(z)), int((x.shed_mw.to_numpy() > 1e-6).sum()), len(z)))
    return out[:2], out[2]


def fig_is(formats):
    """Slide 24 (half-slide column, 2.9 x 2.9 in): P(shed) ± 1 se of plain and importance sampling at an equal budget of
    DEMO_N solves (first DEMO_N saved samples), two panels (NY, TX) side by side; dashed line = plain 10^6-solve reference."""
    fig, axes = new_fig(1, 2, figsize=(2.9, 2.7), layout="constrained")
    for ax, (key, f, scale) in zip(axes, [("NY", "ny_is_prod", 1e-4), ("TX", "texas2k_is_prod", 1e-2)]):
        (pl, im), ref = is_demo(R / f / "samples.parquet")
        v = np.array([pl[0], im[0]]) / scale
        se = np.array([pl[1], im[1]]) / scale
        ax.axhline(ref[0] / scale, color=INK2, ls="--", lw=0.9, zorder=1, label="reference\n(10$^6$ plain\nsolves)")
        for i, (c, vi, si) in enumerate(zip([INK2, C1], v, se)):
            ax.errorbar([i], [vi], yerr=[si], fmt="o", ms=4, color=c, ecolor=c, elinewidth=1.5, capsize=3, zorder=3)
        ax.set_xlim(-0.5, 1.5)
        ax.set_xticks([0, 1], ["plain", "importance"], fontsize=6)
        ax.set_title("New York" if key == "NY" else "Texas", fontsize=10)
        ax.set_ylim(0, None)
        # scale written at the top of the axis, offset-text style
        ax.annotate("×10$^{%d}$" % round(np.log10(scale)), xy=(0, 1), xycoords="axes fraction", xytext=(-2, 3),
                    textcoords="offset points", ha="right", va="bottom", fontsize=7, color=INK2)
        print(key, "n =", DEMO_N, "plain", pl, "IS", im, "plain 1M", ref)
    axes[0].set_ylabel("P(shed)", fontsize=7.5)
    axes[0].legend(loc="upper right", fontsize=6, frameon=False, borderaxespad=0.1, handlelength=1.0, handletextpad=0.4)
    save(fig, "fig4_is_slide", formats, tight=False)
    return fig


def fig_nug(formats):
    s = pd.read_parquet(R / "ny_nug_paired/samples.parquet", columns=["sample", "nug", "lmp_1486", "lmp_1493",
                                                                       "exc_1486", "exc_1493", "shed"])
    arm = {a: s[np.isclose(s.nug, a)].sort_values("sample") for a in (0.3, 0.7)}
    groups = [("$/MWh", [("lmp_1486", "E[λ] bus 1486"), ("lmp_1493", "E[λ] bus 1493")]),
              ("probability", [("exc_1486", "P(λ1486 > 32.5)"), ("exc_1493", "P(λ1493 > 31.5)")]),
              ("probability", [("shed", "P(shed)")])]
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.5), gridspec_kw={"width_ratios": [1.2, 1.2, 0.8]}, layout="constrained")
    for ax, (unit, stats) in zip(axes, groups):
        diff, pse, use = [], [], []
        for col, _ in stats:
            a, b = arm[0.3][col].to_numpy(float), arm[0.7][col].to_numpy(float)
            if col == "shed":
                a, b = a > 1e-6, b > 1e-6
            dd = b.astype(float) - a.astype(float)
            n = len(dd)
            diff.append(dd.mean())
            pse.append(dd.std(ddof=1) / np.sqrt(n))
            use.append(np.sqrt(a.astype(float).var(ddof=1) / n + b.astype(float).var(ddof=1) / n))
        lab = [x[1] for x in stats]
        plots.row_dots(ax, lab, {"unpaired se": (diff, C2, "o"), "paired se": (diff, C1, "o")},
                       errors={"unpaired se": use, "paired se": pse}, ref=0.0,
                       offsets={"unpaired se": 0.12, "paired se": -0.12})
        ax.set_xlabel(f"difference ({'$/MWh' if unit[0] == '$' else 'prob.'})")
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, p: f"{v:.3g}"))
    legend_below(fig, axes[0], 2)
    fig.suptitle("change from nugget 0.3 to 0.7: f(0.7) − f(0.3)", fontsize=9)
    save(fig, "fig5_nug_slide", formats)
    return fig


METHOD_CASES = {"NY": dict(nested=R / "ny_nested/nested_all_T_corr3", data=R / "ny_bootstrap/samples.parquet",
                            buses=[(1486, 32.49), (1493, 31.50)]),
                "TX": dict(nested=R / "texas2k_nested/nested_all_T2", data=R / "texas2k_bootstrap/samples.parquet",
                           buses=[(7293, 234.97), (7049, 38.29)])}
GROUPS_4 = ("bias", "spread", "tail", "skew")  # the nested run's groups (summary.md convention)
LINEAR_GROUPS = ("bias", "spread", "tail", "skew", "rho", "nug")
METHODS = [("linear response", C2), ("nested", C3), ("data sampling", C1)]


def corr_cross(case, names, groups=LINEAR_GROUPS):
    """Cross terms B2_corr - B2_ind of the correlated same-zone pairs drawn in the case's nested run, per statistic name
    (zeros if the case draws its groups independently, TX). 0 solves (experiments.cross_group_effect.cross_b2)."""
    from experiments import cross_group_effect as cge
    key = METHOD_CASES[case]["nested"].parent.name.replace("_nested", "")
    return cge.cross_b2(key, names, groups=groups) if cge.draw_r(key) else np.zeros(len(names))


def nested_over_B(case, q):
    """Nested sd / linear B of statistic q (the nested run's groups, summary.md convention, cge.linear_B; T rows from the
    gradient cache) as (ratio_corr, ratio_ind) for case 'NY' / 'TX'. Nested sd from nested.parquet (cn.nested_variance)."""
    from experiments import case118_nested as cn
    from experiments import cross_group_effect as cge
    c = METHOD_CASES[case]
    key = c["nested"].parent.name.replace("_nested", "")
    n = pd.read_parquet(c["nested"] / "nested.parquet")
    x = n[n.q == q].dropna(subset=["Qbar"])
    sig = cn.nested_variance(x.Qbar.to_numpy()[:, None], x.s2.to_numpy()[:, None], int(x.R.iloc[0]))[2][0]
    groups = GROUPS_4 + (("rho", "nug") if "nug" in n.columns else ())
    B = cge.linear_B(key, [q], pd.read_parquet(c["nested"] / "delta.parquet"), groups=groups)
    return sig / B.B_corr.iloc[0], sig / B.B_ind.iloc[0]


def method_ranges(case, stat):
    """5-95% range and mean of one statistic from three methods, per bus (or one row for P(shed)) of a case.
    stat: 'mean' (E[λ_b]), 'exceed' (P(λ_b > c_b)) or 'shed' (P(shed)). Returns labels and (G, 3) lo, hi, point:
    linear response Q0 ± 1.645 sqrt(sum_g B_g^2 + cross terms of the correlated pairs, NY) over LINEAR_GROUPS (the 5-95% range bars only; the
    nested / B ratios use `nested_over_B`) (point Q0); nested q05 / q95 / mean of Qbar
    over the bias draws; data sampling q05 / q95 over past summers of each summer's value, point = value over all
    hours (NaN if the case has no data-sampling run)."""
    c = METHOD_CASES[case]
    if stat == "tail":
        return _tail_ranges(case)
    d = pd.read_parquet(c["nested"] / "delta.parquet")
    n = pd.read_parquet(c["nested"] / "nested.parquet")
    h = pd.read_parquet(c["data"]) if c["data"].exists() else None
    if stat == "shed":
        rows = [("P(shed)", "", lambda x: (x.shed_mw > 1e-6).astype(float))]
    elif stat == "mean":
        rows = [(f"E[λ{b}]", f"λ$_{{{b}}}$", lambda x, b=b: x[f"lmp_{b}"]) for b, _ in c["buses"]]
    else:
        # exact threshold = the run's 0.9 quantile (the q name is rounded; LMPs sit on atoms, so rounding moves P)
        th = pd.read_parquet(c["nested"] / "samples.parquet")
        rows = [(f"P(λ{b}>{t:.2f})", f"λ$_{{{b}}}$\nc = {t:.1f}",
                 lambda x, b=b, e=np.quantile(th[f"lmp_{b}"], 0.9): (x[f"lmp_{b}"] > e).astype(float))
                for b, t in c["buses"]]
    labels, lo, hi, pt = [], [], [], []
    for q, lab, f in rows:
        r = d[(d.q == q) & d.group.isin(LINEAR_GROUPS)]
        Q0, B = r.Q0.iloc[0], np.sqrt((r.B ** 2).sum() + corr_cross(case, [q])[0])  # B2 + cross terms of the correlated pairs
        v = n[n.q == q].Qbar
        if h is not None:
            y = f(h)
            ys = y.groupby(h.year).mean()
            dat = (ys.quantile(0.05), ys.quantile(0.95), y.mean())
        else:
            dat = (np.nan,) * 3
        labels.append(lab)
        lo.append([Q0 - 1.645 * B, v.quantile(0.05), dat[0]])
        hi.append([Q0 + 1.645 * B, v.quantile(0.95), dat[1]])
        pt.append([Q0, v.mean(), dat[2]])
    lo, hi, pt = (np.array(a) for a in (lo, hi, pt))
    if stat != "mean":
        lo = np.maximum(lo, 0)  # a probability; the linear range can cross 0
    return labels, lo, hi, pt


def _tail_ranges(case):
    """Tail mean T = E[λ | λ > c] ($/MWh) per bus: nested q05 / q95 / mean of T_b over the draws of the nested run (draws
    with no exceeder dropped), data sampling q05 / q95 of the two-level bootstrap replicates (results/<case>_bootstrap/
    replicates_tail.parquet), point = plain T over all hours with c = the nested theta0 0.9 quantile. No linear
    response: T0 +- 1.645 sqrt(sum_g max(B2_g, 0)) over LINEAR_GROUPS from results/<case>_tail_band (debiased B^2;
    unresolved groups with B^2 <= 0 contribute 0), computed on the same nested theta0 samples and c.
    Returns labels and (G, 3) lo, hi, point."""
    c = METHOD_CASES[case]
    n = pd.read_parquet(c["nested"] / "nested.parquet")
    h = pd.read_parquet(c["data"])
    rep = pd.read_parquet(c["data"].with_name("replicates_tail.parquet"))
    th = pd.read_parquet(c["nested"] / "samples.parquet")
    tb = pd.read_parquet(R / f"{c['nested'].parent.name.replace('_nested', '')}_tail_band/tail_band.parquet")
    labels, lo, hi, pt = [], [], [], []
    for b, _ in c["buses"]:
        q = [x for x in n.q.unique() if x.startswith(f"T(λ{b}>")][0]
        v = n[n.q == q].Qbar.dropna()
        thr = float(q.split(">")[1].rstrip(")"))
        ce = np.quantile(th[f"lmp_{b}"], 0.9)
        plain = ce + np.maximum(h[f"lmp_{b}"] - ce, 0).mean() / (h[f"lmp_{b}"] > ce).mean()
        r = rep[f"T_{b}"].dropna()
        g = tb[(tb.bus == b) & tb.group.isin(LINEAR_GROUPS)]
        T0, B = g["T"].iloc[0], np.sqrt(np.maximum(g.B2, 0).sum() + corr_cross(case, [q])[0])
        labels.append(f"λ$_{{{b}}}$\nc = {thr:.1f}")
        lo.append([T0 - 1.645 * B, v.quantile(0.05), r.quantile(0.05)])
        hi.append([T0 + 1.645 * B, v.quantile(0.95), r.quantile(0.95)])
        pt.append([T0, v.mean(), plain])
        rc, ri = nested_over_B(case, q)  # ratio over the nested variant's groups, not the LINEAR_GROUPS B of the range bar
        print("tail", case, b, "c_tail_band", g.c.iloc[0], "c_nested", ce, "T0", T0, "B_range(LINEAR_GROUPS)", B,
              "nested/B_corr", rc, "nested/B_ind", ri)
    return labels, np.array(lo), np.array(hi), np.array(pt)


STAT_AXIS = {"mean": "E[λ] ($/MWh)", "exceed": "P(λ > c), c in $/MWh", "shed": "P(shed)",
             "tail": "E[λ | λ > c] ($/MWh)"}


def fig_methods(formats):
    """Slides 25-27 (3.9 x 2.6 in each): 5-95% ranges of E[λ], P(λ > c) and P(shed) from linear response, nested
    sampling and data sampling; NY and TX panels side by side, buses on x, methods by colour, tick = mean."""
    for stat in ("mean", "exceed", "tail", "shed"):
        fig, axes = new_fig(1, 2, figsize=(3.9, 2.6), layout="constrained")
        for ax, case in zip(axes, ("NY", "TX")):
            labels, lo, hi, pt = method_ranges(case, stat)
            plots.grouped_intervals(ax, labels, lo, hi, pt, [c for _, c in METHODS], width=0.24, lw=5)
            ax.set_title(case, fontsize=9, pad=2)
            ax.tick_params(labelsize=7.5, pad=1)
            ax.grid(False)
            if stat != "mean":
                ax.set_ylim(bottom=0)
            if stat == "shed":
                ax.tick_params(axis="x", length=0)
            print(stat, case, labels, "lo", np.round(lo, 5).tolist(), "hi", np.round(hi, 5).tolist(),
                  "pt", np.round(pt, 5).tolist())
        axes[0].set_ylabel(STAT_AXIS[stat], fontsize=8)
        ms = METHODS
        leg = fig.legend([Line2D([], [], color=c, lw=5) for _, c in ms], [m for m, _ in ms],
                         loc="outside lower left", ncol=1, fontsize=7, frameon=False, handlelength=1.2)
        # bar/tick key to the right of the legend, the pair roughly centred below the axes;
        # freeze the layout first, since it would move the legend back and ignores fig.text
        fig.canvas.draw()
        fig.set_layout_engine("none")
        inv = fig.transFigure.inverted()
        bb = leg.get_window_extent().transformed(inv)
        key = fig.text(0, (bb.y0 + bb.y1) / 2, "Bar: 5–95% range\nTick: mean (best guess)", fontsize=7,
                       va="center", ha="left", linespacing=1.6)
        gap = 0.08
        kw = key.get_window_extent().transformed(inv).width
        x0 = 0.5 - (bb.width + gap + kw) / 2
        leg.set_bbox_to_anchor((x0, bb.y0), transform=fig.transFigure)
        leg._loc = 3  # lower left at the anchor
        key.set_x(x0 + bb.width + gap)
        save(fig, f"fig6_methods_{stat}_slide", formats)
    return fig


def fig_degenerate(formats):
    """Notes figure (3.4 x 2.0 in): TX bus 7293, the degenerate-price gap [E lambda_dn, E lambda_up] at theta0 (grey bar,
    ticks at the means, theta0 run of texas2k_nested/nested_all_T2, n = 100000, skew-t) against the parameter intervals of E[lambda]
    (Gurobi LMP, tick = Q0): linear Q0 +- 1.645 B and the nested 5-95% quantiles of the per-draw mean, both over bias +
    spread + tail + skew. $/MWh; raw ISO forecast error model."""
    paper_fonts()
    q = "E[λ7293]"
    d = pd.read_parquet(R / "texas2k_nested/nested_all_T2/delta.parquet")
    q0 = lambda name: d[d.q == name].iloc[0]
    dn, up, lam = q0("E[λ_dn 7293]"), q0("E[λ_up 7293]"), q0(q)
    labels = ["gap at θ$_0$\n(dn to up)", "linear", "nested"]
    Bt = b_all(d).loc[q, "B"]
    v = pd.read_parquet(R / "texas2k_nested/nested_all_T2/nested.parquet")
    v = v[v.q == q].Qbar
    lo = [dn.Q0, lam.Q0 - 1.645 * Bt, v.quantile(0.05)]
    hi = [up.Q0, lam.Q0 + 1.645 * Bt, v.quantile(0.95)]
    col = [INK2, C2, C3]
    pt = [np.nan, lam.Q0, lam.Q0]
    fig, ax = new_fig(figsize=(3.4, 2.0), layout="constrained")
    plots.row_intervals(ax, labels, lo, hi, pt, col, lw=5)
    for x, e in ((dn.Q0, dn.se_Q), (up.Q0, up.se_Q)):
        ax.errorbar([x], [len(labels) - 1], xerr=[e], fmt="o", color="#0b0b0b", ms=2.5, elinewidth=0.8, capsize=1.5, zorder=5)
    ax.set_xlabel("E[λ] at bus 7293 ($/MWh)")
    print("degenerate gap", dict(dn=(dn.Q0, dn.se_Q), up=(up.Q0, up.se_Q), lam=(lam.Q0, lam.se_Q)))
    print("intervals lo", np.round(lo, 1).tolist(), "hi", np.round(hi, 1).tolist())
    save(fig, "fig7_degenerate_gap", formats)
    return fig


def fig_shed_scan(formats):
    """Notes figure (6.5 x 3.6 in), NY | TX, from results/<case>_is_prod/common_scan.parquet (raw ISO forecast error model,
    skew-t at theta0). Top: shed fraction at each grid s (s = standardised linearised total-load error, sd units) with
    binomial +-1 se, and the probit ML curve. Bottom: phi(s) P(shed | s) from the probit fit, normalised to a density
    (distribution of s among shedding draws)."""
    import scipy.stats

    from experiments import grid_cases as gc

    paper_fonts()
    fig, ax = new_fig(2, 2, figsize=(6.5, 3.6), sharex="col", layout="constrained")
    sg = np.linspace(0, 5, 501)
    for j, (case, title) in enumerate((("ny", "New York"), ("texas2k", "Texas (texas2k)"))):
        d = pd.read_parquet(R / f"{case}_is_prod/common_scan.parquet")
        g = d.groupby("s").shed.agg(["mean", "size"])
        a, b, _ = gc.probit_fit(d.s.to_numpy(), d.shed.to_numpy())
        pr = scipy.stats.norm.cdf(a + b * sg)
        se = np.sqrt(g["mean"] * (1 - g["mean"]) / g["size"])
        t, u = ax[0, j], ax[1, j]
        t.errorbar(g.index, g["mean"], yerr=se, fmt="o", ms=2.5, color=C1, elinewidth=0.8, capsize=1.5, label="shed fraction ± 1 se")
        t.plot(sg, pr, color=C2, lw=1.2, label=f"probit Φ({a:.1f} + {b:.2f} s)")
        t.set_title(title)
        t.legend(loc="upper left")
        dens = scipy.stats.norm.pdf(sg) * pr
        u.plot(sg, dens / (dens.sum() * (sg[1] - sg[0])), color=C3, lw=1.2)
        u.set_xlabel("s (sd of total-load error)")
    ax[0, 0].set_ylabel("P(shed | s)")
    ax[1, 0].set_ylabel("density of s given shed")
    save(fig, "fig8_shed_scan", formats)
    return fig


def main(formats):
    slide_fonts()
    OUT.mkdir(parents=True, exist_ok=True)
    fig_bands(formats)
    fig_nested(formats)
    fig_draws(formats, "TX")
    fig_draws(formats, "NY")
    fig_is(formats)
    fig_nug(formats)
    fig_methods(formats)
    fig_degenerate(formats)
    fig_shed_scan(formats)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    a = ap.parse_args()
    main(["pdf", "png"] if a.png else ["pdf"])
