"""Reusable plot types, shared by the per-case scripts in figures/.

Each function draws onto axes it is given and knows nothing about a particular
case: the calling script loads results/<case>/data, lays out the figure, sets
case-specific titles and saves it. Series colors come from SERIES in fixed
order unless the caller passes them, so an entity keeps its color across plots.
"""

import matplotlib.ticker as mticker
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse

from figures.style import C1, C2, C3, INK, INK2, LEVEL_RAMP, SEQ_BLUE, SURFACE

SERIES = (C1, C2, C3, INK2)


def price_map(ax, x, price, breakpoints=(), notes=(), color=C1, symlog=True):
    """Piecewise-constant LMP against net load.

    x: (n,) net load (MW); price: (n,) LMP ($/MWh); breakpoints: net loads where
    the price jumps, drawn as dotted lines; notes: (x, y, text) labels placed
    above the step at (x, y). symlog keeps a VOLL step on the same axis as
    ordinary prices, with ticks at each price level.
    """
    ax.step(x, price, where="post", color=color, lw=2)
    for b in breakpoints:
        if x.min() < b < x.max():
            ax.axvline(b, color=INK2, lw=0.8, ls=":")
    for nx, ny, text in notes:
        ax.annotate(text, (nx, ny), xytext=(0, 8), textcoords="offset points", ha="center", va="bottom",
                    fontsize=8.5, color=INK2)
    if symlog:
        levels = np.unique(price)
        ax.set_yscale("symlog", linthresh=100)
        ax.set_ylim(levels.min() - 5, 3 * levels.max())
        ax.set_yticks(levels, [f"{v + 0.0:g}" for v in levels])  # + 0.0 turns a solver's -0.0 into 0
        ax.minorticks_off()
    ax.set_ylabel("LMP ($/MWh)")
    return ax


def level_colors(levels, ramp=LEVEL_RAMP):
    """(L, 4) fill colors for sorted price levels (L,), evenly spaced along `ramp` by rank.

    An ordinal scale: neighbouring prices such as 21.74 and 23.68 stay as distinct as 15 and 21.74.
    """
    return LinearSegmentedColormap.from_list("levels", ramp)(np.linspace(0, 1, len(levels)))


def level_index(price, levels):
    """Index into sorted `levels` (L,) of each price (any shape), to 0.01 $/MWh; prices outside clip to the ends."""
    return np.clip(np.searchsorted(np.round(levels, 2), np.round(price, 2)), 0, len(levels) - 1)


def level_colorbar(fig, ax, levels, colors, label="LMP at B ($/MWh)", **kw):
    """Colorbar of discrete price levels: one equal block per level, labelled with its price."""
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import BoundaryNorm, ListedColormap

    sm = ScalarMappable(BoundaryNorm(np.arange(len(levels) + 1) - 0.5, len(levels)), ListedColormap(colors))
    cb = fig.colorbar(sm, ax=ax, ticks=np.arange(len(levels)), label=label, **kw)
    cb.set_ticklabels([f"{v:.2f}" for v in levels])
    cb.ax.tick_params(length=0, labelsize="small", colors=INK2)
    cb.outline.set_visible(False)
    return cb


def sd_ellipses(ax, ellipses):
    """Dashed contours of the error density centred on the forecast (0, 0), marked +.

    ellipses: (rx, ry) half-axes, e.g. 1 and 2 standard deviations (named in the caption, not on the plot).
    """
    for rx, ry in ellipses:
        ax.add_patch(Ellipse((0, 0), 2 * rx, 2 * ry, fill=False, ec=INK, lw=1.0, ls=(0, (4, 2.5))))
    ax.plot(0, 0, "+", color=INK, ms=7, mew=1.2)


def region_map(ax, x, y, price, levels, colors, ellipses=()):
    """Piecewise-constant LMP over a plane of two load errors.

    x: (nx,), y: (ny,) grids (MW); price: (nx, ny) LMP ($/MWh), price[i, j] at (x[i], y[j]).
    Each region is filled with the color of its price level (levels (L,), colors (L, 4) from
    level_colors; read through level_colorbar), boundaries are thin lines. ellipses: (rx, ry)
    half-axes of error-density contours centred on the forecast (0, 0), e.g. 1 and 2 sd.
    """
    from matplotlib.colors import BoundaryNorm, ListedColormap

    Z = np.round(price, 2).T  # (ny, nx), as pcolormesh expects
    ax.pcolormesh(x, y, level_index(Z, levels), cmap=ListedColormap(colors),
                  norm=BoundaryNorm(np.arange(len(levels) + 1) - 0.5, len(levels)), shading="nearest", rasterized=True)
    present = np.unique(Z)
    if len(present) > 1:
        ax.contour(x, y, Z, levels=0.5 * (present[:-1] + present[1:]), colors=INK2, linewidths=0.6)
    sd_ellipses(ax, ellipses)
    ax.set_aspect("equal")
    ax.grid(False)
    return ax


def densities(ax, x, dists, center=0.0, colors=SERIES):
    """Error-model densities on the net-load axis.

    dists: {label: distribution with logpdf}; the error is net load minus `center`.
    """
    for (label, dist), color in zip(dists.items(), colors):
        ax.plot(x, np.exp(dist.logpdf(x - center)), color=color, lw=2, label=label)
    ax.set_ylabel("error density")
    ax.legend(loc="upper right", fontsize=9)
    return ax


def convergence(ax, series, colors=None, dashed=()):
    """Estimator error against computational budget, log-log.

    series: {label: (n_solves (m,), error (m,))}; labels in `dashed` are drawn
    dashed (e.g. a reference method that does not converge).
    """
    colors = colors or dict(zip(series, SERIES))
    for label, (cost, err) in series.items():
        ax.plot(cost, err, color=colors[label], lw=2, marker="o", ms=5, label=label,
                ls="--" if label in dashed else "-")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("OPF solves")
    ax.set_ylabel("relative RMSE")
    return ax


def curves(ax, series, colors=None, refs=(), logx=True, logy=False, step=False, dashed=(), markers=False):
    """Several curves on one axis, e.g. coverage or a diagnostic against n, or a quantity against a threshold.

    series: {label: (x (m,), y (m,))}; refs: (y, text) horizontal reference lines,
    labelled at the right edge (e.g. nominal coverage, k-hat thresholds). step: piecewise-constant
    curves, y[i] holding from x[i] to x[i + 1]; labels in `dashed` are drawn dashed (with hollow markers);
    markers: mark the points.
    """
    colors = colors or dict(zip(series, SERIES))
    for label, (x, y) in series.items():
        kw = dict(color=colors[label], lw=2, label=label, ls="--" if label in dashed else "-")
        if step:
            ax.step(x, y, where="post", **kw)
        else:
            ax.plot(x, y, marker="o" if markers else None, ms=5.5, mew=1.5,
                    mfc=SURFACE if label in dashed else colors[label], **kw)
    for y, text in refs:
        ax.axhline(y, color=INK2, lw=0.8, ls=":")
        ax.annotate(text, (1, y), xycoords=("axes fraction", "data"), xytext=(-2, 2), textcoords="offset points",
                    ha="right", va="bottom", fontsize=8, color=INK2)
    if logx:
        ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")
        plain = mticker.FuncFormatter(lambda v, _: f"{v:g}")
        ax.yaxis.set_major_formatter(plain)
        ax.yaxis.set_minor_formatter(mticker.NullFormatter())
    return ax


def reweighting_sweep(top, bottom, grid, exact, estimate, se, ess, log_x=False, xticks=None):
    """Importance-reweighted estimates (±2 se) against the exact value over a parameter grid,
    with the effective sample size of each reweighting below.
    """
    top.plot(grid, exact, color=INK2, lw=2, label="exact")
    top.errorbar(grid, estimate, yerr=2 * se, color=C1, fmt="o", ms=5, lw=1.2, capsize=0,
                 label="reweighted, ±2 se")
    bottom.plot(grid, ess, color=C1, lw=2, marker="o", ms=5)
    bottom.set_ylabel("effective sample size")
    bottom.set_ylim(0, None)
    if log_x:
        for ax in (top, bottom):
            ax.set_xscale("log")
            ax.minorticks_off()
    if xticks is not None:
        bottom.set_xticks(xticks, [f"{t:g}" for t in xticks])
    return top, bottom


def robustness_band(ax, eta, lower, upper, center, var=None, points=()):
    """Worst-case range of an expectation over a KL ball of radius eta.

    lower, upper: (m,) band edges at each eta; center: value under the nominal model.
    var: variance under the nominal model, to overlay the small-eta approximation
    center ± sqrt(2 eta var). points: (eta, value, label) for specific alternative models.
    """
    ax.fill_between(eta, lower, upper, color=C1, alpha=0.18, lw=0, label="exact KL worst case")
    ax.plot(eta, lower, color=C1, lw=2)
    ax.plot(eta, upper, color=C1, lw=2)
    if var is not None:
        approx = np.sqrt(2 * eta * var)
        ax.plot(eta, center + approx, color=C2, lw=2, ls="--", label="mean ± √(2η·Var)")
        ax.plot(eta, center - approx, color=C2, lw=2, ls="--")
    for px, py, label in points:
        ax.plot([px], [py], "o", color=C3, ms=8, mec=SURFACE, mew=2, label=label)
    ax.axhline(center, color=INK2, lw=0.8, ls=":")
    ax.set_xlabel("KL budget η around the nominal error model")
    ax.legend(fontsize=9, loc="upper left")
    return ax



def density_contours(ax, x, y, dens, levels, note=None, fmt="{:g}".format):
    """Contours of a 2-D density dens (len(x), len(y)) on the grid x, y, one line per level
    (increasing), darker for higher density, each labelled with fmt(level); `note` goes top left."""
    colors = [SEQ_BLUE[k] for k in np.linspace(1, len(SEQ_BLUE) - 1, len(levels)).round().astype(int)]
    cs = ax.contour(x, y, dens.T, levels=levels, colors=colors, linewidths=1.3)
    ax.clabel(cs, fmt=fmt, fontsize=7, inline_spacing=2)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(y[0], y[-1])
    ax.set_aspect("equal")
    if note:
        ax.text(0.03, 0.97, note, transform=ax.transAxes, va="top", color=INK2, fontsize="small",
                bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1))
    return ax



def ray_fan(ax, segments, angles, radius, colors=None, labels=None, circles=(1, 2)):
    """Rays from the origin of a whitened error plane, and the facet segments they cross.

    segments: list of (2, 2) end points; angles (m,) ray directions in radians, drawn to `radius`;
    crossings are marked. Dashed circles at `circles` standard deviations.
    """
    colors = colors or SERIES
    for r in circles:
        t = np.linspace(0, 2 * np.pi, 200)
        ax.plot(r * np.cos(t), r * np.sin(t), color=INK2, lw=0.6, ls="--")
    for a in angles:
        ax.plot([0, radius * np.cos(a)], [0, radius * np.sin(a)], color=INK2, lw=0.7, alpha=0.6)
    for i, seg in enumerate(segments):
        seg = np.asarray(seg)
        ax.plot(seg[:, 0], seg[:, 1], color=colors[i], lw=3, solid_capstyle="round",
                label=None if labels is None else labels[i])
        n = np.array([seg[0, 1] - seg[1, 1], seg[1, 0] - seg[0, 0]])  # normal of the segment's line
        c = n @ seg[0]
        for a in angles:
            u = np.array([np.cos(a), np.sin(a)])
            if abs(n @ u) < 1e-12 or c / (n @ u) <= 0:
                continue
            x = u * c / (n @ u)
            s = (x - seg[0]) @ (seg[1] - seg[0]) / ((seg[1] - seg[0]) @ (seg[1] - seg[0]))
            if 0 <= s <= 1:
                ax.plot(*x, "o", color=colors[i], ms=6, mec=SURFACE, mew=1.5)
    ax.plot(0, 0, "+", color=INK, ms=10, mew=1.5)
    ax.set_aspect("equal")
    return ax


def ray_terms_by_angle(ax, angle, series, samples=(), colors=None):
    """Per-ray terms of a direction integral against the ray's angle (degrees).

    series: {label: (m,) values on `angle`}; samples: angles (degrees) of one direction grid,
    marked on each curve to show what that grid sees.
    """
    colors = colors or dict(zip(series, SERIES))
    samples = np.asarray(samples, dtype=float)
    for label, y in series.items():
        ax.plot(angle, y, color=colors[label], lw=2, label=label)
        if len(samples):
            ax.plot(samples, np.interp(samples, angle, y), "o", color=colors[label], ms=6, mec=SURFACE, mew=1.5)
    ax.set_xlabel("ray direction (degrees)")
    return ax


def level_bars(ax, labels, probs, levels, colors, notes=(), label_min=0.07):
    """Distribution of a discrete price as one stacked horizontal bar per model, top to bottom.

    labels: (M,) model names; probs: (M, L) level probabilities, columns in the order of levels
    (L,), filled with colors (L, 4) (level_colors); a segment of probability >= label_min is labelled
    with its price. notes: (M,) texts written to the right of each bar (e.g. its expected price).
    """
    y = np.arange(len(labels))[::-1]
    left = np.zeros(len(labels))
    for j in range(probs.shape[1]):
        ax.barh(y, probs[:, j], left=left, height=0.7, color=colors[j], edgecolor=SURFACE, linewidth=1.0)
        for yi, l0, w in zip(y, left, probs[:, j]):
            if w >= label_min:
                ax.text(l0 + w / 2, yi, f"{levels[j]:.2f}", ha="center", va="center", fontsize="small", color=INK)
        left += probs[:, j]
    for yi, text in zip(y, notes):
        ax.text(1.01, yi, text, va="center", ha="left", fontsize="small", color=INK2)
    ax.set_yticks(y, labels)
    ax.set_xlim(0, 1)
    ax.set_xlabel("probability")
    ax.grid(False)
    ax.tick_params(axis="y", length=0)
    return ax


def grouped_hbars(ax, labels, series, colors=None, rules=()):
    """Signed values per row for several series, as side-by-side horizontal bars, rows top to bottom.

    labels: (M,) row names; series: {name: (M,) values}; rules: row indices above which a thin
    separator is drawn (e.g. between groups of rows, or before a total).
    """
    colors = colors or dict(zip(series, SERIES))
    y, k = np.arange(len(labels))[::-1], len(series)
    h = 0.8 / k
    for i, (name, v) in enumerate(series.items()):
        ax.barh(y + (k - 1) / 2 * h - i * h, v, height=0.9 * h, color=colors[name], label=name)
    ax.axvline(0, color=INK2, lw=0.8)
    for r in rules:
        ax.axhline(y[r] + 0.5, color=INK2, lw=0.5)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    return ax


def heat_table(ax, Z, rows, cols, norm, cmap, fmt, rules=(), blank="–", text=None):
    """A small matrix of values as shaded cells, each also written as text; NaN cells left blank.

    Z: (R, C) values; rows, cols: labels (rows top to bottom); norm, cmap: the shading (e.g. a
    BoundaryNorm with a few steps of a one-hue ramp); fmt: value -> text. Text is white on dark
    cells. rules: row indices above which a separator is drawn between groups of rows. text: (R, C)
    strings written in place of fmt where not None, also on NaN (unshaded) cells, e.g. a column of
    the quantities' own values beside their shaded errors.
    """
    masked = np.ma.masked_invalid(Z)
    im = ax.imshow(masked, cmap=cmap, norm=norm, aspect="auto")
    for (i, j), v in np.ndenumerate(Z):
        r, g, b, _ = im.to_rgba(v) if np.isfinite(v) else (1, 1, 1, 1)
        dark = 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.5  # relative luminance
        s_ = text[i][j] if text is not None and text[i][j] is not None else fmt(v) if np.isfinite(v) else blank
        ax.text(j, i, s_, ha="center", va="center", fontsize="small", color=SURFACE if dark else INK)
    for r in rules:
        ax.axhline(r - 0.5, color=SURFACE, lw=2.5)
    ax.set_xticks(np.arange(len(cols)), cols)
    ax.set_yticks(np.arange(len(rows)), rows)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.grid(False)
    for side in ax.spines.values():
        side.set_visible(False)
    return im


def band_curves(ax, x, series, colors=None, logy=False):
    """Values at a few model settings, joined by a line, each with an error bar (e.g. +-1 sd of estimation error).

    x: (m,) positions of the settings; series: {label: (y (m,), lo (m,), hi (m,))}. On a log axis,
    points with y <= 0 are left out (the caller can mark them).
    """
    colors = colors or dict(zip(series, SERIES))
    for label, (y, lo, hi) in series.items():
        ok = y > 0 if logy else np.isfinite(y)
        ax.vlines(x[ok], lo[ok], hi[ok], color=colors[label], lw=5, alpha=0.3)
        ax.plot(x[ok], y[ok], color=colors[label], lw=2, marker="o", ms=5.5, mew=1.5, label=label)
    if logy:
        ax.set_yscale("log")
    return ax


def quantile_boxes(ax, x, samples, color=C1, width=0.25, logx=False):
    """Spread of samples at each position: box 25-75%, whiskers 5-95%, line at the median.

    x: (m,) positions; samples: list of m arrays. With logx the box width is a factor (10**width) on a log axis.
    """
    for xi, s_ in zip(x, samples):
        q05, q25, q50, q75, q95 = np.quantile(s_, [0.05, 0.25, 0.5, 0.75, 0.95])
        lo, hi = (xi / 10 ** (width / 2), xi * 10 ** (width / 2)) if logx else (xi - width / 2, xi + width / 2)
        ax.fill_between([lo, hi], q25, q75, color=color, alpha=0.25, lw=0)
        ax.plot([lo, hi], [q50, q50], color=color, lw=2)
        ax.plot([xi, xi], [q05, q25], color=color, lw=1.2)
        ax.plot([xi, xi], [q75, q95], color=color, lw=1.2)
    return ax
