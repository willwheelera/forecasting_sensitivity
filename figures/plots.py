"""Reusable plot types, shared by the per-case scripts in figures/.

Each function draws onto axes it is given and knows nothing about a particular
case: the calling script loads results/<case>/data, lays out the figure, sets
case-specific titles and saves it. Series colors come from SERIES in fixed
order unless the caller passes them, so an entity keeps its color across plots.
"""

import matplotlib.ticker as mticker
import numpy as np
from matplotlib.patches import Ellipse

from figures.style import C1, C2, C3, GRID, INK, INK2, PRICE_CMAP, PRICE_NORM, SEQ_BLUE, SURFACE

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


def price_colors(price, lighten=0.0, deepen=False):
    """(..., 4) fill colors for LMPs `price` ($/MWh, any shape), from the fixed PRICE_CMAP / PRICE_NORM of style.py.

    lighten in [0, 1] blends the color toward the surface color (0 = plain price color).
    deepen=True then returns a darker, more saturated version of that (for dots sitting on a lightened region).
    """
    from matplotlib.colors import hex2color, rgb_to_hsv, hsv_to_rgb

    c = np.array(PRICE_CMAP(PRICE_NORM(np.asarray(price, float))))
    c[..., :3] = (1 - lighten) * c[..., :3] + lighten * np.array(hex2color(SURFACE))
    if deepen:
        h = rgb_to_hsv(c[..., :3])
        h[..., 1] = np.clip(h[..., 1] * 1.3 + 0.03, 0, 1)
        h[..., 2] = h[..., 2] * 0.96
        c[..., :3] = hsv_to_rgb(h)
    return c


def price_colorbar(fig, axes, label="LMP at B ($/MWh)", lighten=0.0, **kw):
    """One colorbar of the fixed price colormap, shared by `axes` (an axes or an array of them) in `fig`.

    Pass kw such as shrink=0.85 or location="right" on to fig.colorbar.
    """
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import ListedColormap, Normalize

    cmap = ListedColormap(price_colors(PRICE_NORM.inverse(np.linspace(0, 1, 256)), lighten))
    if hasattr(PRICE_NORM, "prices"):  # piecewise scale: draw the bar in color position, label ticks with prices
        cb = fig.colorbar(ScalarMappable(Normalize(0, 1), cmap), ax=axes, label=label, **kw)
        ticks = np.array([10, 15, 20, 30, 50, 84, 120.0])
        cb.set_ticks(PRICE_NORM(ticks), labels=[f"{v:g}" for v in ticks])
        cb.ax.minorticks_off()
    else:
        cb = fig.colorbar(ScalarMappable(PRICE_NORM, cmap), ax=axes, label=label, **kw)
    cb.ax.tick_params(labelsize="small", colors=INK2)
    cb.outline.set_visible(False)
    return cb


def level_index(price, levels):
    """Index into sorted `levels` (L,) of each price (any shape), to 0.01 $/MWh; prices outside clip to the ends."""
    return np.clip(np.searchsorted(np.round(levels, 2), np.round(price, 2)), 0, len(levels) - 1)


def sd_ellipses(ax, ellipses):
    """Dashed contours of the error density centred on the forecast (0, 0), marked +.

    ellipses: (rx, ry) half-axes, e.g. 1 and 2 standard deviations (named in the caption, not on the plot).
    """
    for rx, ry in ellipses:
        ax.add_patch(Ellipse((0, 0), 2 * rx, 2 * ry, fill=False, ec=INK, lw=0.6, ls=(0, (4, 2.5))))
    ax.plot(0, 0, "+", color=INK, ms=7, mew=1.2)


def region_map(ax, x, y, price, ellipses=()):
    """Piecewise-constant LMP over a plane of two load errors.

    x: (nx,), y: (ny,) grids (MW); price: (nx, ny) LMP ($/MWh), price[i, j] at (x[i], y[j]).
    Each region is filled with the color of its price (price_colors; read through price_colorbar),
    boundaries are thin lines. ellipses: (rx, ry)
    half-axes of error-density contours centred on the forecast (0, 0), e.g. 1 and 2 sd.
    """
    Z = np.round(price, 2).T  # (ny, nx), as pcolormesh expects
    ax.pcolormesh(x, y, Z, cmap=PRICE_CMAP, norm=PRICE_NORM, shading="nearest", rasterized=True)
    present = np.unique(Z)
    if len(present) > 1:
        ax.contour(x, y, Z, levels=0.5 * (present[:-1] + present[1:]), colors=INK, linewidths=0.5)
    sd_ellipses(ax, ellipses)
    ax.set_aspect("equal")
    ax.grid(False)
    return ax


def region_polygons(ax, polygons, prices, window, lighten=0.0, edges=True):
    """Fill convex polygons of a 2-D error plane by price level, clipped to window = (xlo, xhi, ylo, yhi) (MW).

    polygons: list of (V, 2) vertex arrays (MW); prices: (len(polygons),) $/MWh, colored by price_colors(lighten).
    Polygons have thin ink outlines (unless edges=False) and are clipped by the axes limits, set to the window.
    """
    from matplotlib.patches import Polygon

    for poly, price in zip(polygons, prices):
        c = poly.mean(0)
        poly = poly[np.argsort(np.arctan2(*(poly - c).T[::-1]))]  # counterclockwise about the centroid
        ax.add_patch(Polygon(poly, closed=True, fc=price_colors(price, lighten), ec=INK if edges else "none", lw=0.5, clip_on=True))
    ax.set_xlim(*window[:2]), ax.set_ylim(*window[2:])
    ax.set_aspect("equal")
    ax.grid(False)
    return ax


def clip_segment(p, q, window):
    """Part of the segment p -> q (2,) inside window = (xlo, xhi, ylo, yhi), or None if it misses it (Liang-Barsky)."""
    p, q = np.asarray(p, float), np.asarray(q, float)
    d, t0, t1 = q - p, 0.0, 1.0
    for k, (lo, hi) in enumerate((window[:2], window[2:])):
        if abs(d[k]) < 1e-12:
            if not lo <= p[k] <= hi:
                return None
            continue
        ta, tb = sorted(((lo - p[k]) / d[k], (hi - p[k]) / d[k]))
        t0, t1 = max(t0, ta), min(t1, tb)
    return None if t0 >= t1 else (p + t0 * d, p + t1 * d)


def boundary_arrows(ax, segments, directions, counts, colors, window, areas):
    """Arrowheads along region boundaries, pointing in the direction probability moves across each.

    segments: (K, 2, 2) endpoints (MW); directions: (K, 2) unit vectors across each segment; counts: (K,)
    integer number of arrowheads on each (evenly spaced along the part of the segment inside window);
    colors: (K,) colors; areas: (K,) combined area of each boundary's heads (MW^2), shared equally, so a head
    on boundary k has area areas[k] / counts[k]. A head is an isosceles triangle with width 0.8 x length
    (area 0.4 x length^2); the axes are equal-aspect, so data units are drawn units.
    The caller picks the area one unit of contribution buys.
    Returns the heads as (centre (2,), unit direction (2,)) pairs, in data (= display) space, for checking.
    """
    from matplotlib.patches import Polygon

    heads = []
    for (p, q), d, n, c, area in zip(segments, directions, counts, colors, areas):
        clipped = clip_segment(p, q, window)
        if clipped is None or n < 1:
            continue
        a, b = clipped
        d = np.asarray(d, float)
        size = np.sqrt(area / n / 0.4)  # head length
        perp = np.array([-d[1], d[0]])
        for t in (np.arange(n) + 0.5) / n:
            m = a + t * (b - a)
            tri = np.array([m + 0.5 * size * d, m - 0.5 * size * d + 0.4 * size * perp,
                            m - 0.5 * size * d - 0.4 * size * perp])
            ax.add_patch(Polygon(tri, closed=True, fc=c, ec=SURFACE, lw=0.15, clip_on=True, zorder=3))
            heads.append((m, d))
    return heads


def velocity_field(ax, points, velocities, scale=1.0, color=INK2):
    """Light field of thin arrows: the velocity of a sample at each point.

    points, velocities: (K, 2) in the plane's units (MW per unit of the parameter); each arrow is drawn
    from its point with length `scale` x velocity (the axes are equal-aspect, so also its drawn length).
    """
    points, v = np.asarray(points, float), scale * np.asarray(velocities, float)
    ax.quiver(points[:, 0], points[:, 1], v[:, 0], v[:, 1], angles="xy", scale_units="xy", scale=1, color=color,
              alpha=0.7, width=0.0035, headwidth=4, headlength=4.5, headaxislength=4, pivot="tail", zorder=2)


def crossing_marks(ax, points, directions, colors, length=14.0, halo=True, lw=1.6, head=9):
    """Mark the way probability crosses a boundary: a short bold arrow through each boundary point
    `points` (K, 2) (MW) along the unit direction `directions` (K, 2), starting a quarter of its length
    behind the boundary; colors (K,). With halo, a thin surface-coloured outline keeps it apart from fills and
    field arrows; length is in data units, lw and head (mutation scale) in points.
    """
    import matplotlib.patheffects as pe

    for m, d, c in zip(np.asarray(points, float), np.asarray(directions, float), colors):
        ax.annotate("", xy=m + length * d, xytext=m - 0.25 * length * d, zorder=5,
                    arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, shrinkA=0, shrinkB=0, mutation_scale=head,
                                    path_effects=[pe.Stroke(linewidth=2 * lw, foreground=SURFACE), pe.Normal()] if halo else []))


def mass_contours(ax, x, y, dens, levels, color=INK):
    """Dashed contours of a 2-D error density dens (len(x), len(y)) on the grid x, y (MW) at density
    `levels` (increasing), e.g. those enclosing 90% and 50% of the probability; the forecast (0, 0) marked +."""
    ax.contour(x, y, dens.T, levels=levels, colors=color, linewidths=0.9, linestyles=[(0, (4, 2.5))])
    ax.plot(0, 0, "+", color=color, ms=7, mew=1.2)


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
    if logy:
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

    lower, upper: (m,) interval edges at each eta; center: value under the nominal model.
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



def density_contours(ax, x, y, dens, levels, note=None, fmt="{:g}".format, clabel_size=7, labels=True):
    """Contours of a 2-D density dens (len(x), len(y)) on the grid x, y, one line per level
    (increasing), darker for higher density, each labelled with fmt(level) unless labels=False; `note` goes top left."""
    colors = [SEQ_BLUE[k] for k in np.linspace(1, len(SEQ_BLUE) - 1, len(levels)).round().astype(int)]
    cs = ax.contour(x, y, dens.T, levels=levels, colors=colors, linewidths=1.3)
    if labels:
        ax.clabel(cs, fmt=fmt, fontsize=clabel_size, inline_spacing=2)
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


def level_bars(ax, labels, probs, levels, notes=(), label_min=0.07):
    """Distribution of a discrete price as one stacked horizontal bar per model, top to bottom.

    labels: (M,) model names; probs: (M, L) level probabilities, columns in the order of levels
    (L,), filled by price_colors(levels); a segment of probability >= label_min is labelled
    with its price. notes: (M,) texts written to the right of each bar (e.g. its expected price).
    """
    colors = price_colors(levels)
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


def grouped_hbars(ax, labels, series, colors=None, rules=(), errors=None, notes=None, fontsize=7):
    """Signed values per row for several series, as side-by-side horizontal bars, rows top to bottom.

    labels: (M,) row names; series: {name: (M,) values}; rules: row indices above which a thin
    separator is drawn (e.g. between groups of rows, or before a total); errors: {name: (M,) half-widths}
    drawn as error bars (e.g. ±1 se); notes: {name: (M,) strings} written just right of each bar and its error bar (of 0 for a negative bar).
    """
    colors = colors or dict(zip(series, SERIES))
    y, k = np.arange(len(labels))[::-1], len(series)
    h = 0.8 / k
    span = max(np.abs(np.asarray(v, float)).max() for v in series.values()) or 1.0
    for i, (name, v) in enumerate(series.items()):
        yi = y + (k - 1) / 2 * h - i * h
        ax.barh(yi, v, height=0.9 * h, color=colors[name], label=name)
        if errors is not None and name in errors:
            ax.errorbar(v, yi, xerr=errors[name], fmt="none", ecolor=INK, elinewidth=0.8, capsize=1.5, zorder=3)
        if notes is not None and name in notes:
            err = errors[name] if errors is not None and name in errors else np.zeros(len(v))
            for yy, vv, ee, t in zip(yi, v, err, notes[name]):
                ax.text(max(vv + ee, 0.0) + 0.03 * span, yy, t, va="center", ha="left", fontsize=fontsize, color=INK2)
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


def price_rays(ax, starts, ends, prices, lw=2.6):
    """Ray segments coloured by the price along them, each with a thin ink outline.

    starts, ends: (K, 2) end points (MW); prices: (K,) $/MWh, coloured by price_colors.
    """
    import matplotlib.patheffects as pe

    for a, b, price in zip(np.asarray(starts, float), np.asarray(ends, float), prices):
        ax.plot([a[0], b[0]], [a[1], b[1]], color=price_colors(price), lw=lw, solid_capstyle="butt", zorder=3,
                path_effects=[pe.Stroke(linewidth=lw + 1.2, foreground=INK), pe.Normal()])


def crossing_dots(ax, points, values, colors, area_per_unit):
    """Dots at the points (K, 2) where rays cross region boundaries, with area proportional to |values| (K,)
    (area_per_unit points^2 per unit) and colors (K,); a surface-coloured ring separates them from the map."""
    ax.scatter(*np.asarray(points, float).T, s=area_per_unit * np.abs(values), c=colors, ec=SURFACE, lw=0.8,
               zorder=4)


def point_errorbars(ax, labels, value, se, k=1.0, ref=None, color=C1):
    """value (n,) at x = 0..n-1 with ±k*se (n,) error bars; optional horizontal reference line at `ref`."""
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, ls="--", zorder=1)
    ax.errorbar(np.arange(len(labels)), value, yerr=k * np.asarray(se), fmt="o", ms=3, color=color, ecolor=color,
                elinewidth=1.1, capsize=2, zorder=3)
    ax.set_xticks(np.arange(len(labels)), labels, rotation=90)


def band_series(ax, x, value, se, k=1.0, ref=None, color=C1):
    """Line of value (n,) over x (n,) with a ±k*se (n,) interval; optional horizontal reference line at `ref`."""
    value, se = np.asarray(value), k * np.asarray(se)
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, ls="--", zorder=1)
    ax.fill_between(x, value - se, value + se, color=color, alpha=0.25, lw=0, zorder=2)
    ax.plot(x, value, color=color, lw=1.2, marker="o", ms=2.5, zorder=3)


def corr_heatmap(fig, ax, R, labels, fmt="{:.2f}"):
    """Annotated heatmap of a correlation matrix R (n, n) on a diverging map centred at 0 (C2 negative, C1 positive)."""
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("div", [C2, SURFACE, C1])
    im = ax.imshow(R, cmap=cmap, vmin=-1, vmax=1)
    n = len(labels)
    ax.set_xticks(range(n), labels, rotation=90)
    ax.set_yticks(range(n), labels)
    ax.grid(False)
    for i in range(n):
        for j in range(n):
            ax.text(j, i, fmt.format(R[i, j]), ha="center", va="center", fontsize=6,
                    color=INK if abs(R[i, j]) < 0.75 else "white")
    fig.colorbar(im, ax=ax, shrink=0.8, label="correlation")


def climatology(ax, x, by_year, ref=None, color=C1):
    """by_year (Y, n) values over x (n,), NaN where missing: one thin light line per year, and their mean over years bold."""
    by_year = np.asarray(by_year, float)
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, ls="--", zorder=1)
    for row in by_year:
        ax.plot(x, row, color=color, lw=0.7, alpha=0.3, zorder=2)
    ax.plot(x, np.nanmean(by_year, axis=0), color=color, lw=2.0, marker="o", ms=3, zorder=3)


def lines_with_bands(ax, x, series, colors=None, ref=None):
    """series: list of (label, center (n,), halfwidth (n,)); a line at center with a ± halfwidth interval, one color each.
    Direct labels are the caller's job (legend)."""
    colors = colors or SERIES
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, ls="--", zorder=1)
    for (label, c, w), col in zip(series, colors):
        c, w = np.asarray(c, float), np.asarray(w, float)
        ax.fill_between(x, c - w, c + w, color=col, alpha=0.15, lw=0, zorder=2)
        ax.plot(x, c, color=col, lw=1.4, marker="o", ms=3, label=label, zorder=3)


def time_lines(ax, t, series, colors=None, loc="upper right", fontsize=7):
    """series: list of (label, y (n,)) drawn against t (n,), one color each, direct-labelled by a legend."""
    colors = colors or SERIES
    for (label, y), col in zip(series, colors):
        ax.plot(t, y, color=col, lw=1.2, label=label)
    ax.legend(frameon=False, fontsize=fontsize, loc=loc)


def log_histogram(ax, x, curves, bins=np.linspace(-8, 8, 81), colors=None, loc="upper left", fontsize=7):
    """Density histogram of x (n,) on a log y-axis (grey bars, empty bins skipped) with reference curves:
    list of (label, f) where f maps an array of x to a density."""
    colors = colors or SERIES
    dens, edges = np.histogram(x, bins=bins, density=True)
    mid = 0.5 * (edges[1:] + edges[:-1])
    ok = dens > 0
    ax.bar(mid[ok], dens[ok], width=np.diff(edges)[ok], color=GRID, ec=INK2, lw=0.3, label="data", zorder=2)
    g = np.linspace(bins[0], bins[-1], 400)
    for (label, f), col in zip(curves, colors):
        ax.plot(g, f(g), color=col, lw=1.4, label=label, zorder=3)
    ax.set_yscale("log")
    ax.set_ylim(dens[ok].min() / 3, dens.max() * 30)
    ax.legend(frameon=False, fontsize=fontsize, loc=loc)


def qq_panel(ax, prob, empirical, nu=None, lim=8.5):
    """Q-Q plot against the standard Gaussian: empirical quantiles (m,) at probabilities prob (m,), the y = x
    reference, and, if nu is given, the unit-variance Student-t quantile curve (scale sqrt((nu - 2) / nu))."""
    import scipy.stats
    x = scipy.stats.norm.ppf(prob)
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=0.8, ls="--", zorder=1)
    if nu is not None:
        ax.plot(x, scipy.stats.t.ppf(prob, nu) * np.sqrt((nu - 2) / nu), color=C2, lw=1.2, zorder=2)
    ax.plot(x, empirical, color=C1, lw=1.4, zorder=3)
    ax.set_xlim(-4.7, 4.7)
    ax.set_ylim(-lim, lim)


def qq_fitted(ax, series, colors=None, lim=None):
    """Q-Q plot against fitted models: series is a list of (label, fitted quantiles (m,), empirical quantiles (m,)) at
    the same probabilities, x = fitted, y = empirical, one color each, with the y = x line. lim: symmetric axis limit
    (default: the largest |quantile|)."""
    colors = colors or SERIES
    lim = lim or 1.05 * max(np.nanmax(np.abs(np.r_[f, e])) for _, f, e in series)
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=0.8, ls="--", zorder=1)
    for (label, f, e), col in zip(series, colors):
        ax.plot(f, e, color=col, lw=1.2, label=label, zorder=3)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)


def quantile_deviation(ax, prob, series, se=None, k=2.0, colors=None, marks=(1e-3, 1 - 1e-3)):
    """Empirical minus fitted quantile against probability on a logit axis, which spreads out both tails.
    series: list of (label, deviation (m,)) at prob (m,), one color each; se (m,): sampling se of the empirical
    quantile, drawn as a grey ± k se interval around 0 (deviations inside it are within the noise); marks: probabilities
    marked by dotted verticals."""
    colors = colors or SERIES
    ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    if se is not None:
        ax.fill_between(prob, -k * np.asarray(se), k * np.asarray(se), color=GRID, lw=0, zorder=1)
    for p in marks:
        ax.axvline(p, color=INK2, lw=0.6, ls=":", zorder=1)
    for (label, d), col in zip(series, colors):
        ax.plot(prob, d, color=col, lw=1.2, label=label, zorder=3)
    ax.set_xscale("logit")
    ax.set_xlim(prob.min(), prob.max())
    ax.set_xticks([1e-4, 0.01, 0.5, 0.99, 1 - 1e-4], ["$10^{-4}$", "", "0.5", "", "$1-10^{-4}$"])
    ax.xaxis.set_minor_locator(mticker.NullLocator())


def grouped_dots(ax, labels, series, colors=None, width=0.6, ms=3, capsize=1.5, elinewidth=1.0):
    """Dot plot over categories: series is a list of (label, value (n,), se (n,) or None); the series are offset
    side by side within each category, with ±se bars where given (pass se already multiplied by k)."""
    colors = colors or SERIES
    n = len(series)
    for i, ((label, v, se), col) in enumerate(zip(series, colors)):
        off = (i - (n - 1) / 2) * width / max(n, 1)
        ax.errorbar(np.arange(len(labels)) + off, v, yerr=se, fmt="o", ms=ms, color=col, ecolor=col, elinewidth=elinewidth,
                    capsize=capsize, label=label, zorder=3)
    ax.set_xticks(np.arange(len(labels)), labels, rotation=90)


def acf_panel(ax, lag, r, window, label, color=C1):
    """Autocorrelation r (m,) at lags lag (m,) as stems, with the summation window marked by a dashed vertical line at
    `window` and `label` written beside it."""
    ax.axhline(0, color=INK2, lw=0.8)
    ax.vlines(lag, 0, r, color=color, lw=1.2)
    ax.plot(lag, r, "o", color=color, ms=2.5)
    ax.axvline(window, color=INK2, lw=0.9, ls="--")
    ax.text(window + 0.6, 0.97, label, transform=ax.get_xaxis_transform(), ha="left", va="top", fontsize=7, color=INK)


def seasonal_curve_panel(ax, month, year, value, curve, curve_se, steps=None, color=C1, color_steps=C2):
    """Month-year estimates (n,) as dots at x = month (12 values per year, jittered by year), a smooth curve (12,) over
    months 1..12 with a ± curve_se (12,) interval, and optionally step means `steps` ((x0, x1, level) tuples) for
    comparison."""
    ax.plot(month + 0.18 * (np.asarray(year) - np.mean(year)) / np.ptp(year), value, "o", color=INK2, ms=2, alpha=0.5,
            lw=0, zorder=2)
    m = np.arange(1, 13)
    ax.fill_between(m, curve - curve_se, curve + curve_se, color=color, alpha=0.25, lw=0, zorder=3)
    ax.plot(m, curve, color=color, lw=1.8, zorder=4)
    for x0, x1, level in steps or ():
        ax.plot([x0, x1], [level, level], color=color_steps, lw=1.8, ls="--", zorder=4)


def network_diagram(ax, pos, lines, gens, loads, limits=None, fontsize=9):
    """Schematic of a power network: buses as circles, lines as segments, generators and loads as labels.

    pos: {bus: (x, y)}; lines: list of (bus, bus); gens: {bus: (text, (dx, dy))} generator label placed at the
    offset from the bus (axes units); loads: {bus: (text, (dx, dy))} load label with an arrow into the bus;
    limits: {(bus, bus): text or (text, (dx, dy))} flow limits written at the line's midpoint, or offset from it so
    the label does not cover the line. No data units: the axes are hidden.
    """
    for i, j in lines:
        (x0, y0), (x1, y1) = pos[i], pos[j]
        ax.plot([x0, x1], [y0, y1], color=INK2, lw=1.8, zorder=1)
        if limits and (i, j) in limits:
            text, (dx, dy) = limits[(i, j)] if isinstance(limits[(i, j)], tuple) else (limits[(i, j)], (0.0, 0.0))
            ax.text((x0 + x1) / 2 + dx, (y0 + y1) / 2 + dy, text, fontsize=fontsize - 1, color=C2, ha="center",
                    va="center", bbox=dict(facecolor=SURFACE, edgecolor="none", pad=0.8), zorder=2)
    for b, (text, off) in gens.items():
        x, y = pos[b]
        ax.annotate(text, xy=(x, y), xytext=(x + off[0], y + off[1]), fontsize=fontsize, color=C3, ha="center",
                    va="center", arrowprops=dict(arrowstyle="-", color=C3, lw=1.0, shrinkB=9), zorder=2)
    for b, (text, off) in loads.items():
        x, y = pos[b]
        ax.annotate(text, xy=(x, y), xytext=(x + off[0], y + off[1]), fontsize=fontsize, color=C1, ha="center",
                    va="center", arrowprops=dict(arrowstyle="-|>", color=C1, lw=1.2, shrinkB=9), zorder=2)
    for b, (x, y) in pos.items():
        ax.scatter([x], [y], s=330, color=INK, zorder=4)
        ax.text(x, y, b, color=SURFACE, ha="center", va="center", fontsize=fontsize + 1, fontweight="bold", zorder=5)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax


def qq_band(ax, normal, empirical, se, k=2.0, color=C1, lim=None):
    """Q-Q plot against the standard Gaussian with a sampling interval: empirical quantiles (m,) at Gaussian quantiles
    normal (m,), a ± k se (m,) interval around them, and the y = x reference (dashed). lim: symmetric axis limit."""
    lim = lim or 1.05 * np.nanmax(np.abs(np.r_[normal, empirical + k * se, empirical - k * se]))
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=0.8, ls="--", zorder=1)
    ax.fill_between(normal, empirical - k * se, empirical + k * se, color=color, alpha=0.2, lw=0, zorder=2)
    ax.plot(normal, empirical, color=color, lw=1.4, zorder=3)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")


def lag_scatter(ax, prev, curr, color=C1, highlight=None, color_highlight=C2):
    """Value in one period against the previous one: prev, curr (n,) as dots, y = x dashed, axes equal.
    highlight: boolean mask (n,) of points drawn in color_highlight (e.g. one unit that stands apart)."""
    prev, curr = np.asarray(prev), np.asarray(curr)
    h = np.zeros(len(prev), bool) if highlight is None else np.asarray(highlight)
    lim = 1.08 * np.nanmax(np.abs(np.r_[prev, curr]))
    ax.axhline(0, color=GRID, lw=0.8, zorder=1)
    ax.axvline(0, color=GRID, lw=0.8, zorder=1)
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=0.8, ls="--", zorder=1)
    ax.plot(prev[~h], curr[~h], "o", color=color, ms=3, alpha=0.7, lw=0, zorder=3)
    if h.any():
        ax.plot(prev[h], curr[h], "o", color=color_highlight, ms=3.5, lw=0, zorder=4)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")


def corr_dots(ax, labels, value, lo, hi, colors=None, rules=()):
    """Correlations as horizontal dots with intervals, rows top to bottom: value, lo, hi (n,), each row its color
    (colors (n,), default C1); a line at 0; rules: row indices above which a thin separator is drawn."""
    n = len(labels)
    y = np.arange(n)[::-1]
    colors = colors or [C1] * n
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    for yi, v, a, b, c in zip(y, value, lo, hi, colors):
        ax.plot([a, b], [yi, yi], color=c, lw=1.4, zorder=2)
        ax.plot([v], [yi], "o", color=c, ms=4, zorder=3)
    for r in rules:
        ax.axhline(y[r] + 0.5, color=INK2, lw=0.5)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(-1, 1)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)


def value_hbars(ax, labels, values, color=C1, fmt="{:.0f}", fontsize=7, labelled=True):
    """One series of non-negative values (n,) as horizontal bars, rows top to bottom, each bar labelled with its value
    at the end (fmt); with labelled=False the row names are left off (for panels sharing the first panel's rows)."""
    n = len(labels)
    y = np.arange(n)[::-1]
    values = np.asarray(values, float)
    ax.barh(y, values, height=0.7, color=color, zorder=2)
    pad = 0.02 * values.max()
    for yi, v in zip(y, values):
        ax.text(v + pad, yi, fmt.format(v), va="center", ha="left", fontsize=fontsize, color=INK2)
    ax.set_yticks(y, labels if labelled else [""] * n)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(0, 1.25 * values.max())
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)


def hbars_with_table(ax, labels, values, err, columns, color=C1, x0=1.04, dx=0.2, fontsize=9):
    """Horizontal bars of values (n,), rows top to bottom, with ±err (n,) error bars, and a text table to the right of
    the axes aligned with the bars: columns is a list of (header, strings (n,)), column i at axes x = x0 + i dx.
    The caller leaves room on the right (e.g. tight_layout(rect=...))."""
    import matplotlib.transforms as mtransforms
    n = len(labels)
    y = np.arange(n)[::-1]
    ax.barh(y, values, height=0.7, color=color, zorder=2)
    ax.errorbar(values, y, xerr=err, fmt="none", ecolor=INK, elinewidth=1.0, capsize=2, zorder=3)
    tr = mtransforms.blended_transform_factory(ax.transAxes, ax.transData)
    for i, (head, cells) in enumerate(columns):
        x = x0 + i * dx
        ax.text(x, n - 0.4, head, transform=tr, ha="right", va="bottom", fontsize=fontsize, color=INK)
        for yi, c in zip(y, cells):
            ax.text(x, yi, c, transform=tr, ha="right", va="center", fontsize=fontsize, color=INK2)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.6, n - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)


def smoothed_series(ax, t, y, smooth, color=C1, raw_label="daily", smooth_label="smoothed", ref=0.0):
    """A long noisy series y (n,) over t (n,) as a thin light line, with a smoothed version smooth (n,) bold on top;
    optional horizontal reference line at ref."""
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, zorder=1)
    ax.plot(t, y, color=color, lw=0.4, alpha=0.35, zorder=2, label=raw_label)
    ax.plot(t, smooth, color=color, lw=1.6, zorder=3, label=smooth_label)


def median_band(ax, x, by_unit, color=C1, label=None, ref=None, units=False, marker="o"):
    """Median over units of by_unit (U, n) against x (n,), with the interquartile range across units as an interval;
    units=True also draws each unit as a thin grey line behind. Optional horizontal reference line at ref."""
    by_unit = np.asarray(by_unit, float)
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, zorder=1)
    if units:
        for row in by_unit:
            ax.plot(x, row, color=GRID, lw=0.7, zorder=1.5)
    q1, med, q3 = np.nanpercentile(by_unit, [25, 50, 75], axis=0)
    ax.fill_between(x, q1, q3, color=color, alpha=0.2, lw=0, zorder=2)
    ax.plot(x, med, color=color, lw=1.6, marker=marker, ms=3, zorder=3, label=label)


def level_dots(ax, labels, value, se, pooled=None, band=None, color=C1, band_label=None, rotation=90, ms=3.5):
    """One dot ± se per level (value, se (n,)) at x = 0..n-1; pooled: a horizontal line across the levels; interval (n,):
    a grey interval from 0 up to interval per level (e.g. the sampling se of one period), drawn behind."""
    x = np.arange(len(labels))
    if band is not None:
        ax.bar(x, band, width=0.8, color=GRID, zorder=1, label=band_label)
    if pooled is not None:
        ax.axhline(pooled, color=INK2, lw=1.0, ls="--", zorder=2)
    ax.errorbar(x, value, yerr=se, fmt="o", ms=ms, color=color, ecolor=color, elinewidth=1.1, capsize=1.5, zorder=3)
    ax.set_xticks(x, labels, rotation=rotation)
    ax.set_xlim(-0.6, len(labels) - 0.4)


def qq_deviation_lines(ax, normal, series, color=C1, lw=0.8):
    """Empirical minus Gaussian quantile against the Gaussian quantile, one thin line per level (series: list of
    (label, empirical (n,))), all one color (levels are compared as a group); zero line for the Gaussian."""
    ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    for _, q in series:
        ax.plot(normal, np.asarray(q) - normal, color=color, lw=lw, alpha=0.6, zorder=2)


def scatter_fit(ax, x, y, se=None, curves=(), color=C1, label=None, marker="o", filled=True, notes=(), ms=3.5):
    """Points y (n,) against x (n,) with optional ±se (n,) bars, and fitted curves in the same color.
    curves: (xgrid, ygrid, linestyle) tuples; notes: (x, y, text, (dx, dy)) direct labels offset dx, dy points."""
    ok = np.isfinite(y)
    face = color if filled else SURFACE
    if se is not None:
        ax.errorbar(x[ok], y[ok], yerr=np.asarray(se)[ok], fmt="none", ecolor=color, elinewidth=0.8, alpha=0.6,
                    zorder=2)
    ax.plot(x[ok], y[ok], marker, ms=ms, mfc=face, mec=color, mew=0.9, ls="none", label=label, zorder=3)
    for xg, yg, ls in curves:
        ax.plot(xg, yg, color=color, lw=1.4, ls=ls, zorder=4)
    for nx, ny, text, off in notes:
        ax.annotate(text, (nx, ny), xytext=off, textcoords="offset points", fontsize=6.5, color=INK2, zorder=5)


def curve_with_marks(ax, x, y, lo=None, hi=None, marks=(), rug=(), color=C1, logx=True):
    """Curve y (m,) over x (m,) with an optional interval [lo, hi] (m,); marks: (x, y, text) labelled points on the curve;
    rug: values (k,) drawn as ticks along the bottom edge (e.g. where a second population sits on the x axis)."""
    if lo is not None:
        ax.fill_between(x, lo, hi, color=color, alpha=0.2, lw=0, zorder=2)
    ax.plot(x, y, color=color, lw=1.6, zorder=3)
    for mx, my, text in marks:
        ax.plot([mx], [my], "o", ms=3.5, color=color, zorder=4)
        ax.annotate(text, (mx, my), xytext=(3, -8), textcoords="offset points", fontsize=6, color=INK2, zorder=5)
    if len(rug):
        ax.plot(rug, np.zeros(len(rug)), "|", ms=8, color=INK2, transform=ax.get_xaxis_transform(), zorder=4)
    if logx:
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))


def lines_styled(ax, x, series, ref=None, ms=2.5):
    """series: list of (label, y (n,), se (n,) or None, color, linestyle); a line per series, with a ±1 se interval where
    se is given. Direct labels are the caller's job (legend)."""
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, ls="--", zorder=1)
    for label, y, se, col, ls in series:
        y = np.asarray(y, float)
        if se is not None:
            se = np.asarray(se, float)
            ax.fill_between(x, y - se, y + se, color=col, alpha=0.15, lw=0, zorder=2)
        ax.plot(x, y, color=col, lw=1.3, ls=ls, marker="o", ms=ms, label=label, zorder=3)


def row_dots(ax, labels, series, errors=None, rules=(), ref=None, ms=4.5, offsets=None):
    """One row per label, top to bottom, with a dot per series on each row. series: {name: (values (M,), color,
    marker)}, NaN values skipped; errors: {name: (M,) half-widths}; rules: row indices above which a thin separator is
    drawn; ref: x of a dashed vertical line; offsets: {name: dy} vertical shift of a series within its row, in row
    units, to separate overlapping dots. Direct labels are the caller's job (legend)."""
    y = np.arange(len(labels))[::-1]
    if ref is not None:
        ax.axvline(ref, color=INK2, lw=0.8, ls="--", zorder=1)
    for r in rules:
        ax.axhline(y[r] + 0.5, color=INK2, lw=0.5)
    for name, (v, col, marker) in series.items():
        v = np.asarray(v, float)
        yy = y + (offsets or {}).get(name, 0.0)
        if errors is not None and name in errors:
            ax.errorbar(v, yy, xerr=errors[name], fmt="none", ecolor=col, elinewidth=0.9, capsize=1.5, zorder=3)
        ax.plot(v, yy, ls="none", marker=marker, color=col, ms=ms, label=name, zorder=4,
                markeredgecolor=SURFACE, markeredgewidth=0.4)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)


def row_intervals(ax, labels, lo, hi, point, colors, lw=4, ms=4, errors=None, ref=None):
    """Horizontal intervals, one row per label, top to bottom: a bar from lo to hi (M,) in colors (M,), a black tick
    at point (NaN = none), optional errors (M,) half-widths drawn as a thin black bar about point (no cap if tiny),
    ref: x of a dashed vertical line. Same x unit for every row."""
    lo, hi, point = (np.asarray(a, float) for a in (lo, hi, point))
    y = np.arange(len(labels))[::-1]
    if ref is not None:
        ax.axvline(ref, color="#52514e", lw=0.8, ls="--", zorder=1)
    for i in range(len(labels)):
        ax.plot([lo[i], hi[i]], [y[i], y[i]], color=colors[i], lw=lw, solid_capstyle="butt", zorder=3)
        if not np.isnan(point[i]):
            ax.plot([point[i]], [y[i]], marker="|", color="#0b0b0b", ms=lw * 1.6, mew=1.6, zorder=4)
            if errors is not None:
                ax.errorbar([point[i]], [y[i]], xerr=[errors[i]], fmt="none", ecolor="#0b0b0b", elinewidth=0.8,
                            capsize=1.5, zorder=5)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)


def rank_curves(ax, series, floor=None, logy=True):
    """Probability against rank on log-log axes. series: list of (label, probs, color, ls); each is sorted decreasing
    on its own. floor draws a dotted line at that probability (one sample in N for a plain estimate)."""
    for label, p, color, ls in series:
        p = np.sort(p[p > 0])[::-1]
        ax.plot(np.arange(1, len(p) + 1), p, ls, color=color, lw=1.2, label=label)
    if floor is not None:
        ax.axhline(floor, color="#52514e", lw=0.7, ls=":")
    ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")


def cumulative_share(ax, series, levels=(0.9, 0.99, 0.999), logy=True):
    """Probability outside the top k regions, 1 - cumulative share, against k (log-log). series: list of
    (label, probs, color, ls). Computed from reverse cumulative sums so small values keep precision. Dots mark the k at
    which each level in `levels` is first reached; light lines mark 1 - level."""
    for label, p, color, ls in series:
        p = np.sort(p[p > 0])[::-1]
        out = np.cumsum(p[::-1])[::-1] / p.sum()  # out[k] = share of regions k+1..n, i.e. outside the top k+1
        out = np.append(out[1:], 0.0)  # out[j] is outside the top j+1
        k = np.arange(1, len(p))
        ax.plot(k, out[:-1], ls, color=color, lw=1.2, label=label)
        ks = np.array([np.argmax(out <= 1 - lv) + 1 for lv in levels])
        ax.plot(ks, out[ks - 1].clip(min=1e-12), "o", color=color, ms=3)
    for lv in levels:
        ax.axhline(1 - lv, color="#e4e3df", lw=0.7, zorder=0)
    ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")


def curve_family(ax, x, ys, labels, base=None, ref=None, ref_label=None, linthresh=None, markers=False, legend=False):
    """Ordered family of curves y_k(x), one per parameter value, light to dark in the order given.

    x: (m,); ys: (K, m); labels: K strings, written at the right end of each curve; base: index of the curve drawn
    in ink (the base case); ref: (m,) dashed orange reference curve (e.g. the Gaussian limit) labelled `ref_label`;
    linthresh: if given, an asinh y axis (smooth, linear within about +-linthresh). markers: mark the points of x.
    legend: a legend (upper left) instead of labels at the right ends, for curves that leave the axes.
    """
    K = len(ys)
    ramp = SEQ_BLUE[1:] if K <= 6 else SEQ_BLUE
    cols = [ramp[int(round(i * (len(ramp) - 1) / max(K - 1, 1)))] for i in range(K)]
    if ref is not None:
        ax.plot(x, ref, color=C2, lw=1.4, ls="--", zorder=1, label=ref_label)
        if not legend:
            ax.annotate(ref_label, (x[-1], ref[-1]), xytext=(4, -9), textcoords="offset points", fontsize=7, color=C2)
    for k in range(K):
        c = INK if k == base else cols[k]
        ax.plot(x, ys[k], color=c, lw=2.0 if k == base else 1.5, marker="o" if markers else None, ms=3, zorder=3, label=labels[k])
        if not legend:
            ax.annotate(labels[k], (x[-1], ys[k][-1]), xytext=(4, 0), textcoords="offset points", va="center",
                    fontsize=7, color=c)
    if legend:
        ax.legend(loc="upper left", fontsize=7, handlelength=1.5)
    if linthresh:
        ax.set_yscale("asinh", linear_width=linthresh)
    return ax


def pooled_with_dots(ax, groups, pooled, se, dots, colors, jitter=0.12, seed=0):
    """Pooled value +- 1 se per group with light dots for the individual units.
    groups: list of k labels; pooled, se: (k,); dots: list of k arrays (n_j,); colors: k colours."""
    rng = np.random.default_rng(seed)
    for j, (d, c) in enumerate(zip(dots, colors)):
        ax.scatter(j + 0.3 + rng.uniform(-jitter, jitter, len(d)), d, s=9, color=c, alpha=0.35, linewidths=0, zorder=2)
        ax.errorbar(j - 0.1, pooled[j], yerr=se[j], fmt="o", color=c, ms=5, capsize=3, lw=1.5, zorder=3)
    ax.set_xticks(range(len(groups)), groups)
    ax.set_xlim(-0.6, len(groups) - 0.2)
    ax.set_ylim(bottom=0)


def units_with_errorbars(ax, y, se, pooled, labels=None, color=C1, sort=False):
    """Per-unit estimate +- 1 se (y, se: (n,)) with a dashed line at the pooled value. labels: x tick labels (n,), or
    None for unlabelled units (small markers). sort orders the units by y."""
    y, se = np.asarray(y, float), np.asarray(se, float)
    order = np.argsort(y) if sort else np.arange(len(y))
    x = np.arange(len(y))
    small = labels is None
    ax.errorbar(x, y[order], yerr=se[order], fmt="o", color=color, ms=1.5 if small else 3, capsize=0 if small else 1.5,
                lw=0.5 if small else 1, zorder=3)
    ax.axhline(pooled, color=INK, lw=1, ls="--", zorder=1)
    if small:
        ax.set_xticks([])
    else:
        ax.set_xticks(x, np.asarray(labels)[order], rotation=90)
    ax.set_xlim(-0.8, len(y) - 0.2)


def step_levels(ax, edges, levels, color=C1, label=None, lw=1.8):
    """Piecewise-constant line: levels (m,) held over [edges[i], edges[i+1]] with edges (m+1,), joined by vertical
    risers at the edges."""
    levels = np.asarray(levels, float)
    ax.stairs(levels, edges, color=color, lw=lw, baseline=None, zorder=3, label=label)


def jump_arrow(ax, x, y0, y1, label, color=INK, dx=0.0, fontsize=9):
    """Double-headed vertical arrow at x from y0 to y1 (a jump in a step line) with its size label to the right."""
    ax.annotate("", xy=(x, y1), xytext=(x, y0), arrowprops=dict(arrowstyle="<|-|>", color=color, lw=1.2,
                                                                  shrinkA=0, shrinkB=0), zorder=5)
    ax.annotate(label, (x, 0.5 * (y0 + y1)), xytext=(6, 0), textcoords="offset points", ha="left", va="center",
                fontsize=fontsize, color=color, zorder=5)


def line_with_band(ax, x, y, lo, hi, color=C1, band_color=None, label=None, band_label=None, lw=0.8):
    """Line y (n,) over x (n,) with a shaded interval lo..hi (n,) behind it."""
    ax.fill_between(x, lo, hi, color=band_color or color, alpha=0.2, lw=0, zorder=1, label=band_label)
    ax.plot(x, y, color=color, lw=lw, zorder=3, label=label)


def resolution_series(ax, daily=None, monthly=None, seasonal=None, ref=None, color=C1):
    """One quantity at three window lengths on the same axes: daily (start (n,), value (n,)) as faint thin line,
    monthly (start, value) as a line at mid-window points, seasonal (start, end, value) as flat steps. Any may be None."""
    if ref is not None:
        ax.axhline(ref, color=INK2, lw=0.8, ls="--", zorder=1)
    if daily is not None:
        ax.plot(daily[0], daily[1], color=color, lw=0.4, alpha=0.3, zorder=2)
    if monthly is not None:
        ax.plot(monthly[0] + np.timedelta64(15, "D"), monthly[1], color=color, lw=1.0, zorder=3)
    if seasonal is not None:
        ax.hlines(seasonal[2], seasonal[0], seasonal[1], color=INK, lw=1.8, zorder=4)


def event_span(ax, start, end, label=None, color=C2, y=0.97, fontsize=7):
    """Shaded vertical span start..end over the whole axes height (with edge lines, so that a short span stays visible)
    and an optional direct label at the top, to the right of the span."""
    ax.axvspan(start, end, facecolor=color, alpha=0.3, edgecolor=color, lw=0.8, zorder=1)
    if label:
        ax.annotate(label, (end, y), xycoords=("data", "axes fraction"), xytext=(3, 0), textcoords="offset points",
                    color=color, fontsize=fontsize, va="top", ha="left", zorder=6)


def rolling_with_floor(ax, t, series, floors=()):
    """series: list of (label, y (n,), color, linewidth, alpha) over t (n,); floors: list of (label, level, color), dashed
    horizontal lines (e.g. the noise level an rms error cannot go below)."""
    for label, y, col, lw, alpha in series:
        ax.plot(t, y, color=col, lw=lw, alpha=alpha, label=label, zorder=3)
    for label, level, col in floors:
        ax.axhline(level, color=col, lw=0.9, ls="--", zorder=2, label=label)


def hband(ax, centre, half_width, color=C1, alpha=0.15):
    """Horizontal interval centre ± half_width across the axes, with the centre as a dashed line."""
    ax.axhspan(centre - half_width, centre + half_width, color=color, alpha=alpha, lw=0, zorder=1)
    ax.axhline(centre, color=color, lw=0.8, ls="--", zorder=2)


def spectrum_band(ax, period, series, marks=(), colors=None, band=None):
    """Log-log power spectrum: series = list of (label, power (n,)) over period (n,) hours; one line each. interval =
    (lo (n,), hi (n,), color, label) shades a range behind them. marks = periods (h) drawn as thin vertical lines
    (harmonics). The x axis runs from long to short periods."""
    colors = colors or SERIES
    for p in marks:
        ax.axvline(p, color=GRID, lw=0.8, zorder=0)
    if band is not None:
        ax.fill_between(period, band[0], band[1], color=band[2], alpha=0.18, lw=0, label=band[3], zorder=1)
    for (label, y), col in zip(series, colors):
        ax.plot(period, y, color=col, lw=0.9, label=label, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.invert_xaxis()


def circular_dots(ax, x, y, se, cycle, centre, color=C1, alpha=None):
    """Dots with ±1 se bars for a circular quantity y (n,) of period `cycle` (clock hour 24, day of year 365.25),
    drawn on the window centre ± cycle/2 so there are no wrap jumps and no connecting line. alpha (n,) optional
    per-point opacity (low for poorly determined phases)."""
    y = (np.asarray(y) - centre + cycle / 2) % cycle - cycle / 2 + centre
    alpha = np.ones(len(y)) if alpha is None else np.asarray(alpha)
    for xi, yi, si, ai in zip(x, y, se, alpha):
        ax.errorbar(xi, yi, yerr=si, color=color, alpha=ai, marker="o", ms=2.5, lw=0.6, elinewidth=0.6, zorder=3)
    ax.set_ylim(centre - cycle / 2, centre + cycle / 2)
    ax.yaxis.set_major_locator(mticker.MultipleLocator(6 if cycle == 24 else 90))
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v % cycle:.0f}"))


def scatter_groups(ax, x, groups):
    """Scatter of several groups on shared axes: groups = list of (label, y (n,), color, filled)."""
    for label, y, color, filled in groups:
        ax.scatter(x, y, s=14, facecolors=color if filled else "none", edgecolors=color, lw=0.9, label=label, zorder=3)


def draws_histogram(ax, values, centre, sd, color=C1, color_ref=C2, bins=14, lo=None, hi=None, ticks=True):
    """Histogram of per-draw values (n,) with the normal density N(centre, sd^2) overlaid and a vertical line at
    centre. The density is drawn on the histogram's own (density) scale; the 5 and 95% quantiles of the values are
    marked on the x axis with ticks (ticks=False: none). Returns (q05, q95)."""
    values = np.asarray(values, float)
    edges = np.linspace(values.min() if lo is None else lo, values.max() if hi is None else hi, bins + 1)
    ax.hist(values, bins=edges, density=True, color=color, alpha=0.55, edgecolor=SURFACE, lw=0.5)
    x = np.linspace(min(edges[0], centre - 3 * sd), max(edges[-1], centre + 3 * sd), 400)
    ax.plot(x, np.exp(-0.5 * ((x - centre) / sd) ** 2) / (sd * np.sqrt(2 * np.pi)), color=color_ref, lw=1.6)
    ax.axvline(centre, color=INK, lw=0.9, ls="--")
    q05, q95 = np.quantile(values, [0.05, 0.95])
    if ticks:
        ax.plot([q05, q95], [0, 0], ls="none", marker="|", ms=9, mew=2, color=color, clip_on=False, zorder=5)
    ax.set_yticks([])
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", visible=False)
    return q05, q95


def interval_rows(ax, labels, lo, hi, point, colors, ref=None, lw=7, ms=5, dots=None):
    """One horizontal row per label, top to bottom: bar from lo[i] to hi[i] (M,), black tick at point[i] (M,),
    colour colors[i]; a row with lo[i] None has no bar. dots: optional list of (K_i,) arrays or None, drawn as open
    circles on row i. ref: x of a dashed vertical line. Row labels are the y tick labels."""
    y = np.arange(len(labels))[::-1]
    dots = dots if dots is not None else [None] * len(labels)
    if ref is not None:
        ax.axvline(ref, color="#52514e", ls="--", lw=0.9, zorder=1)
    for yi, a, b, p, c, d in zip(y, lo, hi, point, colors, dots):
        if a is not None:
            ax.plot([a, b], [yi, yi], color=c, lw=lw, solid_capstyle="butt", zorder=3)
        if d is not None:
            ax.plot(d, np.full(len(d), yi), "o", mfc="none", mec=c, ms=ms, mew=1.0, zorder=3)
        ax.plot([p], [yi], marker="|", color="#0b0b0b", ms=ms * 2.2, mew=2, zorder=4)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.grid(False, axis="y")


def grouped_intervals(ax, groups, lo, hi, point, colors, width=0.22, lw=6, ms=5):
    """Vertical bars grouped by category: group g (x tick label groups[g]) holds one bar per method m, side by side.
    lo, hi, point: (G, M) arrays (NaN = no bar for that method); colors: (M,). Bar from lo to hi, black horizontal
    tick at point. Methods are identified by colour, so the caller adds the legend."""
    lo, hi, point = (np.asarray(a, float) for a in (lo, hi, point))
    G, M = lo.shape
    off = (np.arange(M) - (M - 1) / 2) * width
    for g in range(G):
        for m in range(M):
            if np.isnan(point[g, m]):
                continue
            x = g + off[m]
            ax.plot([x, x], [lo[g, m], hi[g, m]], color=colors[m], lw=lw, solid_capstyle="butt", zorder=3)
            ax.plot([x], [point[g, m]], marker="_", color="#0b0b0b", ms=lw * 1.4, mew=2, zorder=4)
    ax.set_xticks(np.arange(G), groups)
    ax.set_xlim(-0.6, G - 0.4)
    ax.grid(False, axis="x")


def samples_floor(ax, n, q0, se0, nested, se_nested, total_sd, labels, colors=(C1, C2), lower=None, upper=None):
    """Uncertainty of a statistic against the number of samples n (n,), log x. Blue: estimate at the fitted parameters q0
    with shaded ± se0 (n,), and dashed lines at q0 ± total_sd (n,) (sd with parameter uncertainty, sqrt(s_theta^2 + sigma0^2/n)),
    clipped at the lower bound `lower`. Orange: the parameter-averaged (nested) mean with shaded ± se_nested (n,), clipped at `lower` and `upper`.
    labels: legend labels for the blue shading, blue dashed lines and orange shading, in that order."""
    ax.fill_between(n, q0 - se0, q0 + se0, color=colors[0], alpha=0.3, lw=0, label=labels[0])
    ax.axhline(q0, color=colors[0], lw=1.0)
    lo = q0 - total_sd if lower is None else np.maximum(q0 - total_sd, lower)
    ax.plot(n, q0 + total_sd, color=colors[0], lw=0.8, ls="--", label=labels[1])
    ax.plot(n, lo, color=colors[0], lw=0.8, ls="--")
    lo_o = nested - se_nested if lower is None else np.maximum(nested - se_nested, lower)
    hi_o = nested + se_nested if upper is None else np.minimum(nested + se_nested, upper)
    ax.fill_between(n, lo_o, hi_o, color=colors[1], alpha=0.25, lw=0, label=labels[2])
    ax.axhline(nested, color=colors[1], lw=1.0)
    ax.set_xscale("log")
    ax.grid(color=GRID, lw=0.5)


def relative_intervals(ax, x, lo, hi, mean, color=C1, color_mean=C2, ref=1.0):
    """Per-case range (lo, hi) as a vertical bar and the mean as a marker, all (n,) arrays relative to the reference value
    (ref, drawn as a dashed line and as the point at 1); log y expected."""
    ax.axhline(ref, color=INK2, lw=0.6, ls="--", zorder=1)
    ax.vlines(x, lo, hi, color=color, lw=2.4, zorder=2)
    ax.plot(x, mean, "D", color=color_mean, ms=3.2, zorder=3)
    ax.plot(x, np.full(len(x), ref), "o", color=INK, ms=3.2, zorder=4)


def grouped_ticks(ax, x, group_of, tick_labels, group_gap_labels=True):
    """x tick labels per case and one centred group label below each run of equal group_of (same length as x)."""
    ax.set_xticks(x); ax.set_xticklabels(tick_labels, rotation=90, fontsize=6)
    g = np.asarray(group_of)
    for name in dict.fromkeys(g):
        xs = np.asarray(x)[g == name]
        ax.annotate(name, (xs.mean(), 0), xycoords=("data", "axes fraction"), xytext=(0, -26),
                    textcoords="offset points", ha="center", va="top", fontsize=7, annotation_clip=False)


def identity_scatter(ax, x, y, xerr=None, yerr=None, colors=None, filled=None, markers=None, ms=4):
    """Log-log scatter of y against x with the line y = x. colors/markers/filled are per point (filled bool: open if False)."""
    n = len(x)
    colors = colors if colors is not None else [C1] * n
    markers = markers if markers is not None else ["o"] * n
    filled = filled if filled is not None else [True] * n
    lo = min(np.min(x), np.min(y)) / 1.5; hi = max(np.max(x), np.max(y)) * 1.5
    ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.7, ls="--", zorder=1)
    for i in range(n):
        ax.errorbar(x[i], y[i], xerr=None if xerr is None else xerr[i], yerr=None if yerr is None else yerr[i],
                    fmt=markers[i], color=colors[i], mfc=colors[i] if filled[i] else "white", ms=ms, lw=0.8, capsize=1.2, zorder=3)
    ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi))


def tracking_year_panel(ax, r, color, anchor=False):
    """One grid's noise-corrected per-year Delta_y = sign(d2) sqrt(|d2|) (points and line), its pooled Delta (dashed) and
    a +-1 se band on ax. r: rows sorted by year with columns year, delta2_year, delta, delta_se."""
    d = np.sign(r.delta2_year) * np.sqrt(np.abs(r.delta2_year))
    ax.axhline(0, color="#9a9a96", lw=0.6, zorder=1)
    ax.axhspan(r.delta.iloc[0] - r.delta_se.iloc[0], r.delta.iloc[0] + r.delta_se.iloc[0], color=color, alpha=0.3 if anchor else 0.15, lw=0)
    ax.axhline(r.delta.iloc[0], color=color, lw=2.0 if anchor else 1.2, ls="-" if anchor else "--")
    if anchor:   # pooled line and band are the anchor; the yearly values are secondary open points
        ax.plot(r.year, d, "o", mfc="white", mec=color, mew=0.9, ms=3, zorder=3)
    else:
        ax.plot(r.year, d, "o-", color=color, lw=1.2, ms=3)
    return d


def bars_and_points(ax, bars, points, lw=6, ms=4.5):
    """One panel comparing intervals with point estimates. bars: list of (x, lo, hi, mid, color): vertical bar from lo to hi with a black tick at mid.
    points: list of (x, y, marker, color): a marker at y. Axis labels, limits and legend are set by the caller."""
    for x, lo, hi, mid, c in bars:
        ax.plot([x, x], [lo, hi], color=c, lw=lw, solid_capstyle="butt", zorder=2)
        ax.plot([x], [mid], marker="_", color=INK, ms=lw * 1.4, mew=1.6, zorder=4)
    for x, y, m, c in points:
        ax.plot([x], [y], marker=m, color=c, ms=ms, ls="", zorder=3, mec=INK, mew=0.6)
    ax.grid(False, axis="x")


def exceedance_curves(ax, x, q0, mean, lo, hi, color=C1, color_mean=C2, floor=None):
    """Exceedance probabilities P(lambda > x) against price x (n,), log x: the value at the fitted parameters q0 (line), the nested mean (line)
    and the nested 5-95% band between lo and hi (all (n,)). With floor, values below it are clipped to it (for a log y axis)."""
    f = (lambda v: np.maximum(v, floor)) if floor is not None else (lambda v: v)
    ax.fill_between(x, f(lo), f(hi), color=color_mean, alpha=0.25, lw=0, step="post")
    ax.step(x, f(mean), where="post", color=color_mean, lw=1.0)
    ax.step(x, f(q0), where="post", color=color, lw=1.0)
    ax.set_xscale("log")
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.grid(color=GRID, lw=0.5)


def site_map(ax, xy, marks, group=None):
    """Map of sites: xy (n, 2) x (longitude) and y (latitude) of every bus as small grey dots (n,); group optional (n,) integer
    labels shade the dots by group. marks: list of (x, y, marker, color, size) drawn large with a black edge. Equal aspect at the mid latitude."""
    ax.plot(xy[:, 0], xy[:, 1], ".", color="#b9b8b3", ms=1.6, mew=0, zorder=1, rasterized=True)
    for x, y, m, c, s in marks:
        ax.plot([x], [y], marker=m, color=c, ms=s, mec=INK, mew=0.9, ls="", zorder=3)
    ax.set_aspect(1 / np.cos(np.radians(np.median(xy[:, 1]))))
    ax.grid(color=GRID, lw=0.5)


def quantile_fan(fig, ax, values, weights=None, color=C2, lo=0.01, hi=0.99, step=0.005, label="quantile of V over draws (%)"):
    """Horizontal fan of the distribution of values (n,) (optional weights (n,)): slices between consecutive quantiles lo..hi
    step `step`, opacity at level p proportional to the standard normal density at Phi^-1(p), exp(-z^2/2) (max 0.55), plus a
    colorbar showing the shade against the quantile level. Returns the (lo, hi) quantile values."""
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    import scipy.stats
    v = np.asarray(values, float); w = np.ones_like(v) if weights is None else np.asarray(weights, float)
    i = np.argsort(v); c = (np.cumsum(w[i]) - w[i] / 2) / w.sum()
    qs = np.arange(lo, hi + 1e-9, step); qv = np.interp(qs, c, v[i])
    alpha = lambda p: 0.55 * np.exp(-0.5 * scipy.stats.norm.ppf(p) ** 2)
    for a, b, pa, pb in zip(qv[:-1], qv[1:], qs[:-1], qs[1:]):
        ax.axhspan(a, b, color=color, alpha=alpha((pa + pb) / 2), lw=0)
    rgb = np.array(mcolors.to_rgb(color)); lev = np.linspace(lo, hi, 197)
    sm = plt.cm.ScalarMappable(cmap=mcolors.ListedColormap([tuple(1 - alpha(p) * (1 - rgb)) for p in lev]),
                               norm=mcolors.Normalize(100 * lo, 100 * hi))
    cb = fig.colorbar(sm, ax=ax, shrink=0.8, ticks=[100 * lo, 25, 50, 75, 100 * hi])
    cb.set_label(label); cb.outline.set_visible(False)
    return qv[0], qv[-1]
