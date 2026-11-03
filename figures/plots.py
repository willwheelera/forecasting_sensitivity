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
from scipy.ndimage import distance_transform_edt

from figures.style import C1, C2, C3, INK, INK2, SEQ_BLUE, SURFACE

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


def region_map(ax, x, y, price, vmin, vmax, ellipses=(), min_label_frac=0.01):
    """Piecewise-constant LMP over a plane of two load errors, with each region labelled.

    x: (nx,), y: (ny,) grids (MW); price: (nx, ny) LMP ($/MWh), price[i, j] at (x[i], y[j]).
    Fill is a one-hue sequential ramp clipped to [vmin, vmax]; region boundaries are thin
    lines; a region covering at least min_label_frac of the plane gets its price written at
    its most interior point. ellipses: (rx, ry) half-axes of contours of the error density
    centred on the forecast (0, 0), e.g. 1 and 2 standard deviations.
    Returns the image, for a colorbar.
    """
    cmap = LinearSegmentedColormap.from_list("seq", SEQ_BLUE)
    Z = np.round(price, 2).T  # (ny, nx), as pcolormesh expects
    im = ax.pcolormesh(x, y, np.clip(Z, vmin, vmax), cmap=cmap, vmin=vmin, vmax=vmax, shading="nearest",
                       rasterized=True)
    levels = np.unique(Z)
    if len(levels) > 1:
        ax.contour(x, y, Z, levels=0.5 * (levels[:-1] + levels[1:]), colors=INK2, linewidths=0.6)
    for v in levels:
        mask = Z == v
        if mask.mean() < min_label_frac:
            continue
        depth = distance_transform_edt(np.pad(mask, 1))[1:-1, 1:-1]
        j, i = np.unravel_index(depth.argmax(), depth.shape)
        dark = (min(v, vmax) - vmin) / (vmax - vmin) > 0.55
        ax.text(x[i], y[j], f"{v:g}", ha="center", va="center", fontsize=9, color=SURFACE if dark else INK)
    for rx, ry in ellipses:
        ax.add_patch(Ellipse((0, 0), 2 * rx, 2 * ry, fill=False, ec=INK, lw=1, ls="--"))
    ax.plot(0, 0, "+", color=INK, ms=8)
    ax.set_aspect("equal")
    ax.grid(False)
    return im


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


def curves(ax, series, colors=None, refs=(), logx=True, logy=False):
    """Several metrics-vs-budget curves on one axis, e.g. coverage or a diagnostic against n.

    series: {label: (x (m,), y (m,))}; refs: (y, text) horizontal reference lines,
    labelled at the right edge (e.g. nominal coverage, k-hat thresholds).
    """
    colors = colors or dict(zip(series, SERIES))
    for label, (x, y) in series.items():
        ax.plot(x, y, color=colors[label], lw=2, label=label)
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
        ax.text(0.03, 0.97, note, transform=ax.transAxes, va="top", color=INK2, fontsize=8,
                bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1))
    return ax


def boundary_map(ax, polygons, prices, segments, terms, vmin, vmax, ellipses=(), n_label=3, fmt="{:+.3f}".format,
                 min_label_area=0.03):
    """Price regions as polygons, with each region boundary drawn by its term in a sensitivity.

    polygons: list of (V, 2) vertex arrays (convex, any order); prices: (R,) $/MWh, filled with
    the one-hue sequential ramp clipped to [vmin, vmax] and written in regions covering at least
    min_label_area of the view. segments: list of (2, 2) end points; terms: (S,) signed
    contributions, drawn C2 if positive and INK if negative, line width proportional to |term|.
    The n_label largest |terms| are written at their segment midpoints. ellipses: (rx, ry)
    half-axes of error-density contours centred on the forecast (0, 0). Set the view (xlim,
    ylim) before calling; labels are placed inside it.
    Returns the polygon collection, for a colorbar.
    """
    from matplotlib.collections import LineCollection, PolyCollection

    cmap = LinearSegmentedColormap.from_list("seq", SEQ_BLUE)
    ordered = [p[np.argsort(np.arctan2(*(p - p.mean(0)).T[::-1]))] for p in polygons]
    pc = PolyCollection(ordered, array=np.clip(prices, vmin, vmax), cmap=cmap, edgecolors="none")
    pc.set_clim(vmin, vmax)
    ax.add_collection(pc)
    xl, yl = ax.get_xlim(), ax.get_ylim()
    lo, hi = np.array([xl[0], yl[0]]), np.array([xl[1], yl[1]])
    view = np.prod(hi - lo)
    for poly, v in zip(ordered, prices):
        c = _clip_polygon(poly, lo, hi)
        if len(c) < 3:
            continue
        area = 0.5 * abs(np.dot(c[:, 0], np.roll(c[:, 1], 1)) - np.dot(c[:, 1], np.roll(c[:, 0], 1)))
        if area / view >= min_label_area:
            dark = (min(v, vmax) - vmin) / (vmax - vmin) > 0.55
            ax.text(*c.mean(0), f"{v:.2f}", ha="center", va="center", fontsize=8, color=SURFACE if dark else INK2)
    terms = np.asarray(terms)
    scale = np.abs(terms).max()
    width = 0.6 + 4.5 * np.abs(terms) / scale
    ax.add_collection(LineCollection([np.asarray(s_) for s_ in segments], colors=[C2 if t > 0 else INK for t in terms],
                                     linewidths=width, capstyle="round"))
    shown = [(i, _clip_segment(np.asarray(segments[i]), lo, hi)) for i in np.argsort(-np.abs(terms))]
    for i, seg in [(i, s_) for i, s_ in shown if s_ is not None][:n_label]:
        ax.text(*seg.mean(0), fmt(terms[i]), fontsize=8, ha="center", va="center", color=INK,
                bbox=dict(boxstyle="round,pad=0.15", fc=SURFACE, ec="none", alpha=0.85))
    for rx, ry in ellipses:
        ax.add_patch(Ellipse((0, 0), 2 * rx, 2 * ry, fill=False, ec=INK2, lw=0.8, ls="--"))
    ax.plot(0, 0, "+", color=INK, ms=8)
    ax.set_xlim(xl)
    ax.set_ylim(yl)
    ax.set_aspect("equal")
    ax.grid(False)
    return pc


def _clip_polygon(poly, lo, hi):
    """Convex polygon (V, 2), vertices in order, clipped to the box [lo, hi] (Sutherland-Hodgman)."""
    out = np.asarray(poly, dtype=float)
    for axis in (0, 1):
        for bound, sign in ((lo[axis], 1.0), (hi[axis], -1.0)):
            if len(out) == 0:
                return out
            inside = sign * (out[:, axis] - bound) >= 0
            new = []
            for k in range(len(out)):
                a, b = out[k], out[(k + 1) % len(out)]
                ia, ib = inside[k], inside[(k + 1) % len(out)]
                if ia:
                    new.append(a)
                if ia != ib:
                    t = (bound - a[axis]) / (b[axis] - a[axis])
                    new.append(a + t * (b - a))
            out = np.array(new)
    return out


def _clip_segment(seg, lo, hi):
    """(2, 2) segment clipped to the box [lo, hi] (Liang-Barsky), or None if outside."""
    p, d = seg[0], seg[1] - seg[0]
    t0, t1 = 0.0, 1.0
    for axis in (0, 1):
        for q, sign in ((p[axis] - lo[axis], -1.0), (hi[axis] - p[axis], 1.0)):
            r = sign * d[axis]
            if r == 0:
                if q < 0:
                    return None
                continue
            t = q / r
            if r < 0:
                t0 = max(t0, t)
            else:
                t1 = min(t1, t)
    return None if t0 >= t1 else np.array([p + t0 * d, p + t1 * d])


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
