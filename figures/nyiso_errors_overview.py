"""Figures for the day-ahead load-forecast errors, from results/<DATASET>_errors/ (data_prep/nyiso_download_errors.py, experiments/error_summary.py).

Run:  uv run python figures/nyiso_errors_overview.py [--png]

Figures are saved as PDF, then shown; --png also writes PNG copies. With MPLBACKEND=Agg nothing is shown.
"""

import argparse
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats

from experiments.period import BLOCKS, SEASON, SEASONS
from experiments.dataset import HIGHLIGHT, NAME, PARAMS_DIR, STATS_DIR, TOTAL, ZONES, load_errors
from figures import plots
from figures.style import C1, C2, C3, GRID, INK, INK2, SEQ_BLUE, SURFACE, new_fig, paper_fonts, slide_fonts, style

OUT = STATS_DIR
OUT_P = PARAMS_DIR
SEASON_COLORS = [C1, C3, C2, INK2]  # winter, spring, summer, autumn
STATS = [("bias_pct", "bias (% of load)", 0.0), ("sd_pct", "sd (% of load)", None), ("skew", "skewness", 0.0),
         ("exkurt", "excess kurtosis", 0.0)]  # Gaussian: bias 0, skew 0, excess kurtosis 0


PAR_LABEL = {"b": "bias / sd", "log_s": "sd / load", "rho": "correlation between zones",
             "inv_nu_k": "1/\u03bd (kurtosis)"}


def corr_rows(cr):
    """Rows for plots.corr_dots from departure_corr.parquet: year-to-next correlation (bias-corrected phi_hat and its
    range), between-zone and between-parameter correlations (± 1 se). Returns labels, value, lo, hi, colors, rules."""
    g = cr.set_index(["kind", "parameter", "parameter2", "lag"])
    short = {"b": "bias/sd", "log_s": "sd / load", "rho": "corr.", "rho_z": "corr."}
    rows = []
    for p in ["b", "log_s", "rho"]:
        r = g.loc[("ar1_phi", p, "", 1)]
        rows.append((f"{short[p]}: year to next", r.estimate, r.lo, r.hi, C1))
    for p in ["b", "log_s"]:
        r = g.loc[("zones", p, "", 0)]
        rows.append((f"{short[p]}: zone to zone", r.estimate, r.estimate - r.se, r.estimate + r.se, C2))
    for p1, p2 in [("b", "log_s"), ("b", "rho_z"), ("log_s", "rho_z")]:
        r = g.loc[("params", p1, p2, 0)]
        rows.append((f"{short[p1]} vs {short[p2]}", r.estimate, r.estimate - r.se, r.estimate + r.se, C3))
    labels, value, lo, hi, colors = map(list, zip(*rows))
    return labels, value, lo, hi, colors, (3, 5)


def lag_pairs(ann, p):
    """(previous, current, zone) annual-mean departures of consecutive years, from departure_annual.parquet."""
    a = ann[ann.parameter == p].sort_values(["unit", "year"])
    prev = a.groupby("unit").value.shift(1)
    ok = prev.notna()
    return prev[ok].to_numpy(), a.value[ok].to_numpy(), a.unit[ok].to_numpy()


def lag_label(cr, p):
    """'lag-1 r = x ± se' for parameter p from departure_corr.parquet."""
    r = cr.set_index(["kind", "parameter", "parameter2", "lag"]).loc[("lag", p, "", 1)]
    return f"lag-1 r = {r.estimate:+.2f} \u00b1 {r.se:.2f}"


SERIES_ZONE = TOTAL


def zone_sample(errors):
    """Three zones (3,) spanning the range of sizes: the largest, median and smallest mean load."""
    load = errors[errors.zone.isin(ZONES)].groupby("zone").actual.mean().sort_values()
    return [load.index[-1], load.index[len(load) // 2], load.index[0]]


def zone_scale(errors):
    """Per zone: mean actual load (MW), sd of the hourly error (MW, all hours) and that sd as % of the mean load."""
    g = errors.groupby("zone")
    load, sd = g.actual.mean().reindex(ZONES), g.error.std().reindex(ZONES)
    return load.to_numpy(), sd.to_numpy(), 100 * (sd / load).to_numpy()


def partition_stats(errors, key, levels):
    """Bias and sd of the hourly error per zone and partition cell (all years pooled), as % of the cell's mean load.
    key: column of errors; levels (n,). Returns bias (Z, n), sd (Z, n) in % of load."""
    g = errors.groupby(["zone", key])
    load = g.actual.mean()
    bias = (100 * g.error.mean() / load).unstack().reindex(index=ZONES, columns=levels)
    sd = (100 * g.error.std() / load).unstack().reindex(index=ZONES, columns=levels)
    return bias.to_numpy(), sd.to_numpy()


def dataset_figures(errors, formats):
    """fig18_dataset (scale of the data) and fig19_partitions (the same errors by hour block, month, season), paper
    size, then slide versions (fig18_dataset_slide, fig18_series_slide, fig19_partitions_{sd,bias}_slide)."""
    e = errors.dropna(subset=["error", "actual"]).copy()
    e["block"] = (e.t.dt.hour // 4).map(dict(enumerate(BLOCKS)))
    e["month"] = e.t.dt.month
    e["season"] = e.month.map(SEASON)
    hours, rows = e.t.nunique(), len(e)
    y0, y1 = e.t.min().year, e.t.max().year
    load, sd, sd_pct = zone_scale(e)
    z = e[e.zone == SERIES_ZONE].set_index("t").error.resample("D").mean()
    smooth = z.rolling(91, center=True, min_periods=30).mean()
    parts = [("block", BLOCKS, "hour of day (local, beginning)", BLOCKS),
             ("month", list(range(1, 13)), "calendar month", [str(m) for m in range(1, 13)]),
             ("season", SEASONS, "season", ["win", "spr", "sum", "aut"])]
    stats = {k: partition_stats(e, k, lv) for k, lv, _, _ in parts}
    head = (f"{len(ZONES)} {NAME} zones, hourly, {y0}–{y1}: {hours:,} hours, {rows:,} zone-hours; "
            "error = actual − day-ahead forecast")

    # 18. scale: mean load, error sd (MW and % of load) per zone; one zone's error over all years
    fig = plt.figure(figsize=(6.5, 4.6), facecolor=SURFACE)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1])
    axes = [fig.add_subplot(gs[0, i]) for i in range(3)] + [fig.add_subplot(gs[1, :])]
    for ax in axes:
        style(ax)
    for i, (ax, v, title, fmt) in enumerate(zip(axes, [load, sd, sd_pct],
                                                ["(a) mean load (MW)", "(b) error sd (MW)", "(c) error sd (% of load)"],
                                                ["{:,.0f}", "{:.0f}", "{:.1f}"])):
        plots.value_hbars(ax, ZONES, v, fmt=fmt, labelled=i == 0, fontsize=6.5)
        ax.set_title(title)
    ax = axes[3]
    plots.smoothed_series(ax, z.index, z.to_numpy(), smooth.to_numpy(), raw_label="daily mean",
                          smooth_label="91-day running mean")
    ax.set_ylabel(f"{SERIES_ZONE} error (MW)")
    ax.set_title(f"(d) {SERIES_ZONE}: forecast error, daily mean, {y0}–{y1}")
    ax.legend(frameon=False, fontsize=7, loc="upper left", ncol=2)
    fig.text(0.01, 0.995, head, fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    for ext in formats:
        fig.savefig(OUT_P / f"fig18_dataset.{ext}", dpi=160)

    # 19. partitions: sd and bias (% of load) by 4-h block, month and season; median over zones, IQR band, grey zones
    fig, axes = new_fig(2, 3, figsize=(6.5, 4.2), sharey="row", gridspec_kw={"width_ratios": [6, 12, 4]})
    for j, (k, lv, xlabel, ticks) in enumerate(parts):
        bias, sdp = stats[k]
        x = np.arange(len(lv))
        plots.median_band(axes[0, j], x, sdp, color=C1, units=True)
        plots.median_band(axes[1, j], x, bias, color=C2, units=True, ref=0.0)
        for ax in axes[:, j]:
            ax.set_xticks(x, ticks, rotation=90 if k == "block" else 0)
        axes[1, j].set_xlabel(xlabel)
        if k == "month" and HIGHLIGHT:
            mz = ZONES.index(HIGHLIGHT)
            axes[1, j].text(x[-1], bias[mz, -1] + 0.4, HIGHLIGHT, ha="right", va="bottom", fontsize=7, color=INK2)
    axes[0, 0].set_ylabel("error sd (% of load)")
    axes[1, 0].set_ylabel("bias (% of load)")
    axes[0, 0].set_ylim(bottom=0)
    fig.text(0.01, 0.995, f"line: median over the {len(ZONES)} zones; interval: interquartile range over zones; grey: each zone\n"
             f"all years {y0}\u2013{y1} pooled; bias = mean(actual \u2212 forecast); seasons are meteorological (Dec\u2013Feb, ...)", fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    for ext in formats:
        fig.savefig(OUT_P / f"fig19_partitions.{ext}", dpi=160)
    mw = e.groupby("zone").error.agg(["mean", "std"]).reindex(ZONES)
    print(head)
    print(pd.DataFrame({"load_MW": load, "sd_MW": sd, "sd_pct": sd_pct, "bias_MW": mw["mean"].to_numpy()}, index=ZONES).round(1))

    # slide versions, drawn at their final size with slide fonts
    slide_fonts()
    # half-slide column (3.1 x 2.9 in): the table is narrow, the bar axis is scaled to the largest zone
    fig, ax = new_fig(figsize=(3.1, 2.9))
    plots.hbars_with_table(ax, ZONES, load, sd, [("σ\nMW", [f"{v:.0f}" for v in sd]),
                                                 ("σ\n% load", [f"{v:.1f}" for v in sd_pct])],
                           x0=1.33, dx=0.44, fontsize=8.5)
    ax.set_xlabel("mean load (MW); bar ± error σ")
    top = float(np.max(load + sd)) * 1.04
    ax.set_xlim(0, top)
    ax.xaxis.set_major_locator(plt.MaxNLocator(3, prune="upper"))
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.tick_params(labelsize=8.5)
    fig.subplots_adjust(left=0.24, right=0.62, bottom=0.17, top=0.90)
    for ext in formats:
        fig.savefig(OUT_P / f"fig18_dataset_slide.{ext}", dpi=160)

    # series slide (left half column, 2.5 in): daily mean error light, seasonal (Dec-Feb, ...) and yearly means as step lines
    fig, ax = new_fig(figsize=(2.45, 2.1))
    h = e[e.zone == SERIES_ZONE].set_index("t").error
    ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    ax.plot(z.index, z.to_numpy(), color=INK2, lw=0.4, alpha=0.3, zorder=2, label="daily mean")
    for rule, col, lw, lab in [("QS-DEC", C1, 1.3, "seasonal mean"), ("YS", C2, 2.4, "yearly mean")]:
        m = h.resample(rule).mean().dropna()
        edges = m.index.append(pd.DatetimeIndex([m.index[-1] + pd.tseries.frequencies.to_offset(rule)]))
        edges = pd.DatetimeIndex(np.clip(edges.values, h.index.min().to_datetime64(), h.index.max().to_datetime64()))
        ax.stairs(m.to_numpy(), edges, baseline=None, color=col, lw=lw, zorder=3, label=lab)
    ax.set_ylim(-1500, 2000)
    ax.set_ylabel(f"{SERIES_ZONE} error (MW)", fontsize=9)
    ax.xaxis.set_major_locator(mdates.YearLocator(5))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.tick_params(labelsize=8)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=2, fontsize=8, handlelength=1.0,
               columnspacing=0.6, handletextpad=0.3)
    fig.tight_layout(rect=(0, 0.17, 1, 1), pad=0.3)
    for ext in formats:
        fig.savefig(OUT_P / f"fig18_series_slide.{ext}", dpi=160)

    # bias and spread by hour block, month, season (right half column, 2.74 in): one row per partition, median over zones
    fig, axes = new_fig(3, 2, figsize=(2.7, 2.2), sharey="col", gridspec_kw={"height_ratios": [1, 1, 1]})
    cols = [(0, C2, "bias (% of load)", 0.0), (1, C1, "spread (% of load)", None)]
    for r, (k, lv, xlabel, ticks) in enumerate(parts):
        x = np.arange(len(lv))
        for c, color, title, ref in cols:
            ax = axes[r, c]
            plots.median_band(ax, x, stats[k][c], color=color, units=False, ref=ref)
            if k == "block":
                idx = x[::2]
                ax.set_xticks(idx, [str(4 * i) for i in idx])
            elif k == "month":
                ax.set_xticks(x[::2], [str(i + 1) for i in x[::2]])
            else:
                ax.set_xticks(x, ["Wi", "Sp", "Su", "Au"])
            ax.tick_params(labelsize=8, pad=1)
            ax.set_xlabel({"block": "hour of day", "month": "month", "season": "season"}[k], fontsize=8, labelpad=0)
            if r == 0:
                ax.set_title(title, fontsize=8.5)
    axes[0, 1].set_ylim(bottom=0)
    fig.tight_layout(pad=0.2, h_pad=0.2, w_pad=0.4)
    for ext in formats:
        fig.savefig(OUT_P / "fig19_partitions_slide.{}".format(ext), dpi=160)

    paper_fonts()


def skew_year_figures(formats):
    """fig20_skew_years: Jones-Faddy g per zone and calendar year, ± 1 se (experiments/skew_years.py), paper
    size (one panel per zone) and a slide version (all zones on one axes, years light to dark)."""
    import matplotlib.colors as mcolors
    f = pd.read_parquet(OUT_P / "skew_years.parquet")
    f = f[f.grouping == "year"].sort_values("year")
    years = np.sort(f.year.unique())
    note = ("g = 1/ν_R − 1/ν_L (> 0: heavier tail where actual exceeds forecast); Jones–Faddy skew-t "
            "fitted per zone and year\n± 1 se: 1-day bootstrap × day-to-day autocorrelation factor")
    fig, axes = new_fig(3, 4, figsize=(6.5, 4.6), sharex=True, sharey=True)
    for ax, zone in zip(axes.ravel(), ZONES):
        d = f[f.zone == zone]
        plots.point_errorbars(ax, [str(y)[2:] for y in years], d.g.to_numpy(), d.se_g.to_numpy(), ref=0.0)
        ax.axhline(d.g.mean(), color=C2, lw=1.0, zorder=2)
        ax.set_title(zone, fontsize=8)
    for ax in axes[-1]:
        ax.set_xticks(np.arange(len(years))[::2], [str(y) for y in years[::2]], rotation=90)
    for ax in axes[:, 0]:
        ax.set_ylabel("g")
    last = axes.ravel()[-1]
    last.axis("off")
    last.text(0.5, 0.5, "blue: one year ± 1 se\norange: mean over years\ndashed: g = 0 (symmetric)",
              transform=last.transAxes, ha="center", va="center", fontsize=7, color=INK2)
    fig.text(0.01, 0.995, note, fontsize=6.5, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in formats:
        fig.savefig(OUT_P / f"fig20_skew_years.{ext}", dpi=160)

    slide_fonts()
    ramp = mcolors.LinearSegmentedColormap.from_list("years", [SEQ_BLUE[1], SEQ_BLUE[-1]])
    plt.rcParams.update({"axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7})
    fig, ax = new_fig(figsize=(3.2, 1.45))
    ax.axhline(0, color=INK2, lw=0.8, ls="--", zorder=1)
    series = [(str(y), f[f.year == y].set_index("zone").g.reindex(ZONES).to_numpy(),
               f[f.year == y].set_index("zone").se_g.reindex(ZONES).to_numpy()) for y in years]
    plots.grouped_dots(ax, ZONES, series, colors=[ramp(i / (len(years) - 1)) for i in range(len(years))], width=0.8,
                       ms=1.6, capsize=0.6, elinewidth=0.5)
    ax.set_xticks(np.arange(len(ZONES)), [z[:4] for z in ZONES], rotation=45, ha="right", rotation_mode="anchor", fontsize=7)
    # y label as a unit label above the tick labels (frees the width the rotated label took)
    ax.annotate("skew g", xy=(0, 1), xycoords="axes fraction", xytext=(-3, 3), textcoords="offset points", ha="right",
                va="bottom", fontsize=7.5)
    ax.set_title({"nyiso": "New York (NYISO)", "ercot": "Texas (ERCOT)"}.get(NAME, NAME), pad=14)
    # short horizontal year colorbar between the title and the axes
    cax = ax.inset_axes([0.40, 1.09, 0.4, 0.06])
    sm = plt.cm.ScalarMappable(cmap=ramp, norm=mcolors.Normalize(years[0], years[-1]))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_ticks([])
    cb.outline.set_visible(False)
    # end years written beside the bar (tick labels below it would run into the axes)
    for x, s, ha in [(-0.03, str(years[0]), "right"), (1.03, str(years[-1]), "left")]:
        cax.text(x, 0.5, s, transform=cax.transAxes, ha=ha, va="center", fontsize=6.5)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT_P / f"fig20_skew_years_slide.{ext}", dpi=160)
    paper_fonts()


HOM_PANELS = [("zone", "zone"), ("block", "hour of day (4-h block)"), ("month", "calendar month")]
HOM_LABEL = {"b": "σΔ of bias / sd (day sd)", "log_s": "σΔ of sd / load (relative)"}


def homogeneity_panels(axes, h, p, slide=False):
    """One row of fig21: sigma_D ± se per level of each partition, pooled line, grey interval = se of one season-year."""
    sig = h[(h.kind == "sigma") & (h.mhkvl == "with") & (h.parameter == p)]
    tst = h[(h.kind == "test") & (h.mhkvl == "with") & (h.parameter == p)].set_index("partition")
    for ax, (part, xlabel) in zip(axes, HOM_PANELS):
        d = sig[sig.partition == part]
        labels = list(d.level)
        if part == "month" and slide:
            labels = [x if int(x) % 2 else "" for x in labels]
        plots.level_dots(ax, labels, d.estimate.to_numpy(), d.se.to_numpy(), pooled=tst.loc[part, "estimate"],
                         band=d.se_season.to_numpy(), band_label="se of one season-year",
                         rotation=0 if part == "month" else 90, ms=3 if slide else 3.5)
        t = tst.loc[part]
        ax.text(0.03, 0.97, f"p = {t.p:.2f} / {t.p_odd:.2f}", transform=ax.transAxes, va="top", ha="left",
                fontsize=9 if slide else 7, color=INK2)
        ax.set_ylim(0, None)
        if not slide:
            ax.set_xlabel(xlabel)


def homogeneity_figures(formats):
    """fig21_step_homogeneity (sigma_D per zone, block, month; b and log s), fig22_step_shape (standardised one-year
    changes per level, empirical - Gaussian quantile) and the slide version of fig21 (b only)."""
    h = pd.read_parquet(OUT_P / "step_homogeneity.parquet")
    wr = {"width_ratios": [11, 6, 12]}
    fig, axes = new_fig(2, 3, figsize=(6.5, 4.6), gridspec_kw=wr)
    for row, p in zip(axes, ["b", "log_s"]):
        homogeneity_panels(row, h, p)
        row[0].set_ylabel(HOM_LABEL[p])
        top = 1.12 * max(ax.get_ylim()[1] for ax in row)
        for ax in row:
            ax.set_ylim(0, top)
    fig.text(0.01, 0.995, "σΔ: sd of the one-year change (same zone and month), net of sampling noise; dot ± se "
             "(bootstrap over year pairs);\ndashed: pooled over the panel's levels; grey bar: se of one season-year "
             "estimate; p: permutation test of equal σΔ\nacross the panel's levels, on the two halves of "
             "non-overlapping year pairs", fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    for ext in formats:
        fig.savefig(OUT_P / f"fig21_step_homogeneity.{ext}", dpi=160)

    qq = h[(h.kind == "qq") & (h.mhkvl == "with")]
    kurt = h[(h.kind == "kurt") & (h.mhkvl == "with")]
    fig, axes = new_fig(2, 3, figsize=(6.5, 4.2), sharex=True, sharey=True)
    for row, p, color in zip(axes, ["b", "log_s"], [C1, C2]):
        for ax, (part, xlabel) in zip(row, HOM_PANELS):
            d = qq[(qq.parameter == p) & (qq.partition == part)]
            normal = scipy.stats.norm.ppf(np.sort(d.prob.unique()))
            plots.qq_deviation_lines(ax, normal, [(lv, g.sort_values("prob").estimate.to_numpy())
                                                  for lv, g in d.groupby("level", sort=False)], color=color)
            k = kurt[(kurt.parameter == p) & (kurt.partition == part)].estimate
            ax.set_title(f"{PAR_LABEL[p]}, by {part}", fontsize=8)
            ax.text(0.03, 0.04, f"excess kurtosis {k.min():+.1f} to {k.max():+.1f}", transform=ax.transAxes,
                    fontsize=7, color=INK2)
        row[0].set_ylabel("empirical − Gaussian quantile")
    for ax in axes[-1]:
        ax.set_xlabel("Gaussian quantile")
    fig.text(0.01, 0.995, "one-year changes / √(σΔ² of the level + se² of both years), "
             "one line per level (zone, block or month); 0 = Gaussian", fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    for ext in formats:
        fig.savefig(OUT_P / f"fig22_step_shape.{ext}", dpi=160)

    slide_fonts()
    fig, axes = new_fig(1, 3, figsize=(5.6, 2.3), gridspec_kw=wr, sharey=True)
    homogeneity_panels(axes, h, "b", slide=True)
    axes[0].set_ylabel("σΔ of bias / sd")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT_P / f"fig21_step_homogeneity_slide.{ext}", dpi=160)
    paper_fonts()


def main(formats, dataset_only=False, skew_only=False, homogeneity_only=False):
    paper_fonts()
    if homogeneity_only:
        homogeneity_figures(formats)
        plt.show()
        return
    if dataset_only:
        dataset_figures(load_errors(), formats)
        plt.show()
        return
    if skew_only:
        skew_year_figures(formats)
        plt.show()
        return
    stats = pd.read_parquet(OUT / "stats.parquet")
    errors = load_errors()

    # 0. the data: one summer week of the total load, and the pooled standardised errors against Gaussian and Student-t
    fig, (ax, bx) = new_fig(1, 2, figsize=(6.5, 2.6))
    last = errors.t.max()
    yr = last.year if last.month > 6 else last.year - 1   # last year with a full June
    w0 = pd.Timestamp(yr, 6, 23)
    week = errors[(errors.zone == SERIES_ZONE) & (errors.t >= w0) & (errors.t < w0 + pd.Timedelta(days=7))]
    plots.time_lines(ax, week.t, [("actual", week.actual.to_numpy()), ("day-ahead forecast", week.forecast.to_numpy())],
                     colors=[C1, C2])
    ax.set_ylabel(f"{SERIES_ZONE} load (MW)")
    ax.set_title(f"(a) one week, 23\u201329 June {yr}")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.set_xticks(pd.date_range(w0, periods=4, freq="2D"))
    pooled = pd.read_parquet(OUT_P / "tail_pooled.parquet")
    inv_nu = pooled[(pooled.grouping == "season") & (pooled.period != "year") & (pooled.zone == "all")
                    & (pooled.block != "all")].value.median()
    nu = 1 / inv_nu
    e = errors.assign(m=errors.t.dt.month)
    e["season"] = e.m.map(SEASON)
    e["year"] = e.t.dt.year
    e["block"] = e.t.dt.hour // 4
    g = e.groupby(["zone", "season", "year", "block"]).error
    z = ((e.error - g.transform("mean")) / g.transform("std", ddof=0)).dropna().to_numpy()
    plots.log_histogram(bx, z, [("standard Gaussian", scipy.stats.norm.pdf),
                                (f"Student-t, unit variance, \u03bd = {nu:.1f}",
                                 lambda x: scipy.stats.t.pdf(x / np.sqrt((nu - 2) / nu), nu) / np.sqrt((nu - 2) / nu))],
                        colors=[INK2, C2])
    bx.set_xlabel("standardised error")
    bx.set_ylabel("density")
    bx.set_title("(b) all zones and hours")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig0_data.{ext}", dpi=160)
    print(f"nu = {nu:.2f}; n = {len(z)}; max |z| = {np.abs(z).max():.1f}")

    # 1. each zone's statistic, all days
    fig, axes = new_fig(1, 4, figsize=(6.5, 2.6))
    sub = stats[(stats.group == "all") & (stats.zone != "all")].set_index(["statistic", "zone"])
    for ax, (stat, label, ref) in zip(axes, STATS):
        d = sub.loc[stat].loc[ZONES]
        plots.point_errorbars(ax, ZONES, d.value.to_numpy(), d.se.to_numpy(), ref=ref)
        ax.set_title(label)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig1_zones.{ext}", dpi=160)

    # 2. month-of-year climatology: one line per year, mean over years bold
    sub = stats[(stats.group == "month") & (stats.zone == "all")].copy()
    sub["year"], sub["month"] = sub.key.str[:4].astype(int), sub.key.str[5:].astype(int)
    fig, axes = new_fig(4, 1, figsize=(6.5, 5.6), sharex=True)
    for ax, (stat, label, ref) in zip(axes, STATS):
        piv = sub[sub.statistic == stat].pivot(index="year", columns="month", values="value").reindex(columns=range(1, 13))
        plots.climatology(ax, np.arange(1, 13), piv.to_numpy(), ref=ref)
        ax.set_ylabel(label)
    axes[-1].set_xticks(range(1, 13))
    axes[-1].set_xlabel("calendar month")
    axes[0].text(0.01, 1.04, "thin: one line per year; bold: mean over years; mean over zones",
                 transform=axes[0].transAxes, fontsize=7, color=INK2)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig2_months.{ext}", dpi=160)

    # 3. correlation of hourly errors between zones
    W = errors.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    fig, ax = new_fig(figsize=(6.5, 5.2))
    plots.corr_heatmap(fig, ax, np.corrcoef(W.to_numpy().T), ZONES)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig3_correlation.{ext}", dpi=160)
    # 4. hour-of-day dependence, one line per season; 1/nu panel: pooled-over-years MLE with ±1 se
    var = pd.read_parquet(OUT_P / "variation.parquet")
    var_all = var
    sv_all_seasons = var[(var.grouping == "season") & (var.block == "all") & var.zone.isin(ZONES)]
    var = var[(var.grouping == "season") & (var.block != "all")]
    pooled = pd.read_parquet(OUT_P / "tail_pooled.parquet")
    pooled4 = pooled[(pooled.grouping == "season") & (pooled.zone == "all") & (pooled.block != "all")].set_index(["period", "block"])
    blocks = ["0-3", "4-7", "8-11", "12-15", "16-19", "20-23"]
    seasons = ["winter", "spring", "summer", "autumn"]
    panels = [("log_s", "sd / load"), ("b", "bias / sd"), ("inv_nu", "1/\u03bd, pooled MLE \u00b1 1 se"), ("rho", "correlation between zones")]
    fig, axes = new_fig(2, 2, figsize=(6.5, 4.8), sharex=True)
    for ax, (par, label) in zip(axes.ravel(), panels):
        series = []
        for season in seasons:
            x = var[(var.parameter == par) & (var.period == season)]
            center = [x[x.block == blk]["mean"].median() for blk in blocks]
            tau = [np.sqrt(max(x[x.block == blk].tau2.mean(), 0)) for blk in blocks]
            if par == "log_s":  # show sd / load itself; a band of width tau in log s is tau * sd / load
                center, tau = list(np.exp(center)), list(np.exp(center) * np.array(tau))
            if par == "inv_nu":
                center = [pooled4.loc[(season, blk), "value"] for blk in blocks]
                tau = [pooled4.loc[(season, blk), "se"] for blk in blocks]
            series.append((season, center, tau))
        plots.lines_with_bands(ax, np.arange(len(blocks)), series, colors=SEASON_COLORS)
        ax.set_ylabel(label)
    axes[0, 0].legend(frameon=False, fontsize=7, ncol=2)
    for ax in axes[-1]:
        ax.set_xticks(range(len(blocks)), blocks)
        ax.set_xlabel("hour of day (local, beginning)")
    fig.text(0.01, 0.995, f"line: median over zones (pairs for correlation) of the mean; interval: \u00b1 year-to-year sd \u03c3_yr.\n1/\u03bd: MLE pooled over {int(var_all.years.max())} years, interval \u00b1 1 se",
             fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    OUT_P.mkdir(exist_ok=True)
    for ext in formats:
        fig.savefig(OUT_P / f"fig4_hours.{ext}", dpi=160)

    # 5. Q-Q plots of the standardised errors per zone, whole day
    qq = pd.read_parquet(OUT_P / "qq.parquet")
    pooled_y = pooled[(pooled.grouping == "season") & (pooled.period == "year") & (pooled.block == "all")].set_index("zone")
    names = ZONES + ["all"]
    fig, axes = new_fig(3, 4, figsize=(6.5, 5.6), sharex=True, sharey=True)
    for ax, zone in zip(axes.ravel(), names):
        d = qq[(qq.zone == zone) & (qq.block == "all")].sort_values("prob")
        u = pooled_y.loc[zone, "value"]
        plots.qq_panel(ax, d.prob.to_numpy(), d.q.to_numpy(), nu=1 / u)
        ax.set_title(f"{zone}  \u03bd = {1 / u:.1f}", fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("Gaussian quantile")
    for ax in axes[:, 0]:
        ax.set_ylabel("empirical quantile")
    fig.text(0.01, 0.995, "blue: data; dashed: y = x (Gaussian); orange: unit-variance Student-t with the zone's pooled \u03bd",
             fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    for ext in formats:
        fig.savefig(OUT_P / f"fig5_qq.{ext}", dpi=160)

    # 6. tail shape by 4-h block, all zones pooled: empirical minus Gaussian quantile
    fig, ax = new_fig(figsize=(6.5, 3.2))
    series = []
    d0 = None
    for blk in blocks:
        d = qq[(qq.zone == "all") & (qq.block == blk)].sort_values("prob")
        xg = scipy.stats.norm.ppf(d.prob.to_numpy())
        series.append((f"{blk} h", d.q.to_numpy() - xg))
    plots.time_lines(ax, xg, series, colors=SEQ_BLUE[1:], loc="upper left")
    nu = 1 / pooled_y.loc["all", "value"]
    ax.plot(xg, scipy.stats.t.ppf(d.prob, nu) * np.sqrt((nu - 2) / nu) - xg, color=INK, lw=1.0, ls="--")
    ax.axhline(0, color=INK2, lw=0.8)
    ax.text(0.99, 0.04, f"dashed: Student-t, \u03bd = {nu:.1f}", transform=ax.transAxes, ha="right", fontsize=7, color=INK2)
    ax.set_xlabel("Gaussian quantile")
    ax.set_ylabel("empirical \u2212 Gaussian quantile")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT_P / f"fig6_qq_blocks.{ext}", dpi=160)

    # 7. reblocking: se against the bootstrap block length
    rb = pd.read_parquet(OUT_P / "reblocking.parquet")
    pars = ["b", "log_s", "skew", "exkurt", "inv_nu", "inv_nu_k", "rho"]
    cols = dict(zip(pars, [C1, C2, C3, INK2, C1, C2, C3]))
    fig, (ax, bx) = new_fig(1, 2, figsize=(6.5, 2.8), sharey=True)
    def rel(sel):
        x = rb[sel].sort_values("block_days")
        return x.block_days.to_numpy(), x.se.to_numpy() / x.se.iloc[0]
    sy = rb.estimate == "season-year"
    plots.curves(ax, {p: rel(sy & (rb.parameter == p)) for p in pars}, colors=cols, dashed=pars[4:], markers=True)
    ax.set_title("(a) season-year estimates", fontsize=8)
    ser = {"season-year": rel(sy & (rb.parameter == "inv_nu"))}
    for est in ["pooled over years and zones", "pooled over years, per zone"]:
        ser[est] = rel((rb.estimate == est) & (rb.parameter == "inv_nu"))
    plots.curves(bx, ser, colors=dict(zip(ser, [INK2, C1, C2])), markers=True)
    bx.set_title("(b) 1/\u03bd: season-year and pooled", fontsize=8)
    for a in (ax, bx):
        a.set_xlabel("block length L (days)")
        a.legend(frameon=False, fontsize=6)
    ax.set_ylabel("se(L) / se(L = 1)")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT_P / f"fig7_reblocking.{ext}", dpi=160)

    # 8. calendar months: median over zones of the mean over years, ±1 se
    mv = var_all[(var_all.grouping == "month") & (var_all.block == "all")]
    mp = pooled[(pooled.grouping == "month") & (pooled.zone == "all") & (pooled.block == "all")].set_index("period")
    fig, axes = new_fig(2, 2, figsize=(6.5, 4.4), sharex=True)
    months = np.arange(1, 13)
    for ax, (par, label) in zip(axes.ravel(), [("b", "bias / sd"), ("log_s", "sd / load"), ("inv_nu", "1/\u03bd"),
                                               ("rho", "correlation between zones")]):
        x = mv[(mv.parameter == par) & (mv.zone.isin(ZONES) != (par == "rho"))]
        tr = np.exp if par == "log_s" else (lambda v: v)
        for _, z in x.groupby("zone"):
            z = z.set_index("period")
            ax.plot(months, tr(np.array([z["mean"].get(str(m), np.nan) for m in months])), color=GRID, lw=0.7, zorder=1)
        g = x.assign(sem=x.raw / np.sqrt(x.years)).groupby("period")
        med = g["mean"].median().reindex([str(m) for m in months])
        sem = g["sem"].median().reindex([str(m) for m in months])
        # for the spread, show sd / load itself; a se of w in log s is w * sd / load
        sem = sem * (np.exp(med) if par == "log_s" else 1)
        plots.band_series(ax, months, tr(med.to_numpy()), sem.to_numpy(), color=C1)
        if par == "inv_nu":
            plots.band_series(ax, months, [mp.loc[str(m), "value"] for m in months], [mp.loc[str(m), "se"] for m in months], color=C2)
            ax.text(0.02, 0.95, "blue: median over zones of the mean\norange: pooled over years", transform=ax.transAxes,
                    fontsize=6.5, color=INK2, va="top")
        ax.set_ylabel(label)
    for ax in axes[-1]:
        ax.set_xticks(months)
        ax.set_xlabel("calendar month")
    fig.text(0.01, 0.995, f"line: median over zones (pairs for correlation); interval: \u00b1 1 se (raw sd / sqrt(years)); grey: per zone",
             fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    for ext in formats:
        fig.savefig(OUT_P / f"fig8_months.{ext}", dpi=160)

    # 9. year-to-year sd (tau) vs one season-year se, by season
    sv = var_all[(var_all.grouping == "season") & (var_all.block == "all")]
    plist = [("b", "bias / sd"), ("log_s", "sd / load"), ("skew", "skewness"), ("inv_nu", "1/\u03bd (MLE)"),
             ("rho", "correlation"), ("exkurt", "excess kurtosis"), ("inv_nu_k", "1/\u03bd (kurtosis)")]
    fig, axes = new_fig(2, 4, figsize=(6.5, 4.2), sharex=True)
    for ax, (par, label) in zip(axes.ravel(), plist):
        x = sv[(sv.parameter == par) & (sv.zone.isin(ZONES) != (par == "rho"))]
        tau = [np.sqrt(max(x[x.period == s].tau2.mean(), 0)) for s in seasons]
        se = [x[x.period == s].se.median() for s in seasons]
        plots.grouped_dots(ax, seasons, [("year-to-year sd", tau, None), ("se of one season-year", se, None)], colors=[C1, C2])
        ax.set_title(label, fontsize=8)
        ax.set_ylim(bottom=0)
    axes[-1, -1].axis("off")
    axes[-1, -1].legend(*axes[0, 0].get_legend_handles_labels(), frameon=False, fontsize=7, loc="center")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT_P / f"fig9_variation.{ext}", dpi=160)

    # 10. per-zone tail weight (pooled MLE, ±1 se) and year-to-year sd of b and log_s
    pz = pooled[(pooled.grouping == "season") & (pooled.block == "all") & (pooled.zone != "all")]
    fig, axes = new_fig(1, 3, figsize=(6.5, 3.0), gridspec_kw={"width_ratios": [2.2, 1, 1]})
    ser = []
    for per in seasons + ["year"]:
        d = pz[pz.period == per].set_index("zone").loc[ZONES]
        ser.append((per, d.value.to_numpy(), d.se.to_numpy()))
    plots.grouped_dots(axes[0], ZONES, ser, colors=SEASON_COLORS + [INK], width=0.8)
    axes[0].set_title("1/\u03bd pooled over years, \u00b1 1 se", fontsize=8)
    axes[0].legend(frameon=False, fontsize=6, ncol=3)
    for ax, (par, label) in zip(axes[1:], [("b", "bias / sd"), ("log_s", "sd / load")]):
        x = sv_all_seasons[(sv_all_seasons.parameter == par)]
        tau = [np.sqrt(max(x[x.zone == z].tau2.mean(), 0)) for z in ZONES]
        plots.grouped_dots(ax, ZONES, [("tau", tau, None)], colors=[C1])
        ax.set_title(f"year-to-year sd of\n{label}", fontsize=8)
        ax.set_ylim(bottom=0)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT_P / f"fig10_zones_tail.{ext}", dpi=160)

    # 11. day-to-day autocorrelation of the daily influence values, pooled over zones, whole day
    acf = pd.read_parquet(OUT_P / "acf.parquet")
    tau = pd.read_parquet(OUT_P / "tau_int.parquet")
    fig, axes = new_fig(2, 2, figsize=(6.5, 4.4), sharex=True)
    for ax, (par, label) in zip(axes.ravel(), [("b", "bias / sd"), ("log_s", "sd / load"), ("rho", "correlation between zones"),
                                               ("inv_nu", "1/\u03bd")]):
        a = acf[(acf.parameter == par) & (acf.block == "all")].sort_values("lag")
        t = tau[(tau.parameter == par) & (tau.block == "all")].iloc[0]
        plots.acf_panel(ax, a.lag.to_numpy(), a.acf.to_numpy(), t.M,
                        f"window M = {int(t.M)} days\n\u03c4 = {t.tau_int:.2f} \u00b1 {t.se:.2f}")
        ax.set_title(label, fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("lag (days)")
    for ax in axes[:, 0]:
        ax.set_ylabel("autocorrelation")
    fig.text(0.01, 0.995, "dashed line: last lag summed; \u03c4 = 1 + 2 \u00d7 (sum of autocorrelations up to the dashed line)",
             fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    for ext in formats:
        fig.savefig(OUT_P / f"fig11_acf.{ext}", dpi=160)

    # 12. seasonal curve against the month-year estimates of b, whole day, three zones; dashed: four-season means
    dep = pd.read_parquet(OUT_P / "departures.parquet")
    dep = dep[(dep.parameter == "b") & (dep.block == "all")]
    fig, axes = new_fig(1, 3, figsize=(6.5, 2.8))
    for ax, zone in zip(axes, zone_sample(errors)):
        d = dep[dep.zone == zone]
        c = d.drop_duplicates("month").sort_values("month")
        steps = [(lo - 0.5, hi + 0.5, d[d.month.between(lo, hi)].value.mean()) for lo, hi in [(1, 3), (4, 6), (7, 9), (10, 12)]]
        plots.seasonal_curve_panel(ax, d.month.to_numpy(), d.year.to_numpy(), d.value.to_numpy(), c.curve.to_numpy(),
                                   c.curve_se.to_numpy(), steps=steps)
        ax.set_title(zone, fontsize=8)
        ax.set_xticks(range(1, 13, 2))
        ax.set_xlabel("calendar month")
        ax.set_ylabel("bias / sd")
    fig.text(0.01, 0.995, "dots: one month in one year; blue: smooth seasonal curve \u00b1 1 se; orange dashed: mean of each season",
             fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in formats:
        fig.savefig(OUT_P / f"fig12_seasonal_curve.{ext}", dpi=160)

    # 13. correlation of a year's departures from the curve, k months apart (cov / sigma_yr^2, summed over zones)
    lc = pd.read_parquet(OUT_P / "departure_lagcov.parquet")
    yv = pd.read_parquet(OUT_P / "curve_yearvar.parquet")
    names = {"b": "bias / sd", "log_s": "sd / load", "rho": "correlation between zones", "inv_nu_k": "1/\u03bd (kurtosis)",
             "skew": "skewness"}
    lags = np.arange(1, 7)
    ser = {}
    for par, name in names.items():
        s2 = yv[(yv.parameter == par) & (yv.block == "all")].s2.sum()
        cv = lc[(lc.parameter == par) & (lc.block == "all")].groupby("lag")["cov"].sum().reindex(lags)
        ser[name] = (lags, cv.to_numpy() / s2)
    fig, ax = new_fig(figsize=(6.5, 3.0))
    plots.curves(ax, ser, colors=dict(zip(ser, [C1, C2, C3, INK2, INK])), logx=False, markers=True,
                 dashed=["1/\u03bd (kurtosis)", "skewness"], refs=[(0, "")])
    ax.set_xlabel("months apart (same year)")
    ax.set_ylabel("correlation of departures")
    ax.set_xticks(lags)
    ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT_P / f"fig13_departure_persistence.{ext}", dpi=160)

    # 14-15. three fitted families per zone (experiments/families.py): Q-Q against each fit, and empirical minus
    # fitted quantile on a logit probability axis with the empirical quantile's ± 2 se band
    qf = pd.read_parquet(OUT_P / "qq_families.parquet")
    fams = [("student", "Student-t"), ("skewt", "Jones–Faddy skew-t"), ("shash", "sinh-arcsinh")]
    lim = 1.05 * np.abs(qf[["fitted", "empirical"]].to_numpy()).max()
    for num, kind in [(14, "qq"), (15, "dev")]:
        fig, axes = new_fig(3, 4, figsize=(6.5, 5.6), sharex=True, sharey=True)
        for ax, zone in zip(axes.ravel(), ZONES):
            d = {f: qf[(qf.zone == zone) & (qf.family == f)].sort_values("prob") for f, _ in fams}
            if kind == "qq":
                plots.qq_fitted(ax, [(lab, d[f].fitted.to_numpy(), d[f].empirical.to_numpy()) for f, lab in fams],
                                colors=[C1, C2, C3], lim=lim)
            else:
                p = d["student"].prob.to_numpy()
                plots.quantile_deviation(ax, p, [(lab, (d[f].empirical - d[f].fitted).to_numpy()) for f, lab in fams],
                                         se=d["student"].se.to_numpy(),
                                         colors=[C1, C2, C3])
                ax.set_ylim(-3, 3)
            ax.set_title(zone, fontsize=8)
        last = axes.ravel()[-1]
        last.axis("off")
        last.legend(*axes[0, 0].get_legend_handles_labels(), frameon=False, fontsize=7, loc="center")
        if kind == "qq":
            for ax in axes[-1]:
                ax.set_xlabel("fitted quantile")
            for ax in axes[:, 0]:
                ax.set_ylabel("empirical quantile")
            note = "standardised errors, whole day; dashed: y = x"
        else:
            for ax in axes[-1]:
                ax.set_xlabel("probability")
            for ax in axes[:, 0]:
                ax.set_ylabel("empirical − fitted (sd)")
            note = ("grey: ± 2 se of the empirical quantile (7-day block bootstrap); "
                    "dotted: 1 hour in 1000 in each tail; unlabelled ticks 0.01, 0.99")
        fig.text(0.01, 0.995, note, fontsize=7, color=INK2, va="top")
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        name = "fig14_qq_families" if kind == "qq" else "fig15_qq_families_deviation"
        for ext in formats:
            fig.savefig(OUT_P / f"{name}.{ext}", dpi=160)

    # 16. year-to-year departures, standardised by sqrt(se^2 + sigma_yr^2), against the Gaussian (pooled over zones,
    # months and years; experiments/departures.py), with the year-bootstrap ± 2 se band
    qq = pd.read_parquet(OUT_P / "departure_qq.parquet")
    cr = pd.read_parquet(OUT_P / "departure_corr.parquet")
    g = cr.set_index(["kind", "parameter", "parameter2", "lag"])
    fig, axes = new_fig(1, 4, figsize=(6.5, 2.3), sharex=True, sharey=True)
    for ax, p in zip(axes, ["b", "log_s", "rho", "inv_nu_k"]):
        q = qq[qq.parameter == p].sort_values("prob")
        plots.qq_band(ax, q.normal.to_numpy(), q.empirical.to_numpy(), q.se.to_numpy(), lim=4.2)
        k = g.loc[("kurtosis_t", p, "", 0)]
        txt = f"excess kurtosis\n{k.estimate:+.2f} \u00b1 {k.se:.2f}" if k.se < 1 else "mostly sampling\nnoise"
        ax.text(0.04, 0.96, txt, transform=ax.transAxes, fontsize=7, va="top", color=INK)
        ax.set_title(PAR_LABEL[p], fontsize=8)
        ax.set_xlabel("Gaussian quantile")
    axes[0].set_ylabel("standardised departure")
    fig.text(0.01, 0.995, "departure / \u221a(se\u00b2 + \u03c3_yr\u00b2), all zones, months and years; "
             "interval: \u00b1 2 se (bootstrap over years); dashed: Gaussian", fontsize=7, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in formats:
        fig.savefig(OUT_P / f"fig16_departures.{ext}", dpi=160)

    # 17. annual-mean departure against the previous year's (each dot one zone and year), and the correlations over
    # years, zones and parameters
    ann = pd.read_parquet(OUT_P / "departure_annual.parquet")
    fig, axes = new_fig(1, 3, figsize=(6.5, 2.9), gridspec_kw={"width_ratios": [1, 1, 1.2]})
    for ax, p in zip(axes[:2], ["b", "log_s"]):
        prev, curr, zone = lag_pairs(ann, p)
        plots.lag_scatter(ax, prev, curr, highlight=(zone == HIGHLIGHT) if p == "b" and HIGHLIGHT else None)
        ax.set_title(f"{PAR_LABEL[p]}\n{lag_label(cr, p)}", fontsize=8)
        ax.set_xlabel("previous year")
    axes[0].set_ylabel("annual mean departure, this year")
    axes[0].text(0.96, 0.04, HIGHLIGHT or "", transform=axes[0].transAxes, fontsize=7, color=C2, ha="right")
    labels, value, lo, hi, colors, rules = corr_rows(cr)
    plots.corr_dots(axes[2], labels, value, lo, hi, colors=colors, rules=rules)
    axes[2].set_xlim(-1, 1.08)
    axes[2].set_xlabel("correlation")
    axes[2].set_title("correlations of the changes", fontsize=8)
    ind, walk = (g.loc[(k, "b", "", 1)].estimate for k in ("lag_indep", "lag_walk"))
    fig.text(0.01, 0.995, f"left: one dot per zone and year; raw lag-1 r expected with {ann.year.nunique()} years: {ind:+.2f} if years are "
             f"independent, {walk:+.2f} for a random walk (bias / sd)\nright: year to next = AR(1) coefficient corrected "
             "for that bias (bar: raw r \u00b1 se); zone, parameter: same month-year, net of sampling noise, \u00b1 1 se",
             fontsize=6.5, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    for ext in formats:
        fig.savefig(OUT_P / f"fig17_departure_corr.{ext}", dpi=160)

    # 18-19. the dataset's scale and its partitions (with slide versions)
    dataset_figures(errors, formats)
    # 21-22. is the one-year change the same across zones, blocks and months
    homogeneity_figures(formats)
    # 20. Jones-Faddy g per zone and year (with slide version)
    skew_year_figures(formats)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    parser.add_argument("--dataset-only", action="store_true", help="only fig18-19 (and their slide versions)")
    parser.add_argument("--skew-only", action="store_true", help="only fig20 (and its slide version)")
    parser.add_argument("--homogeneity-only", action="store_true", help="only fig21-22 (and the fig21 slide version)")
    a = parser.parse_args()
    main(("pdf", "png") if a.png else ("pdf",), a.dataset_only, a.skew_only, a.homogeneity_only)
