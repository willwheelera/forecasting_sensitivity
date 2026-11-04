"""Shared matplotlib styling: reference palette (dataviz skill) and axis defaults."""

import matplotlib.pyplot as plt
import numpy as np

# first three categorical slots + text and surface tokens
C1, C2, C3 = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
# one-hue sequential ramp (blue, light to dark) for magnitudes such as a price map
SEQ_BLUE = ("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
# price levels as a fill behind other marks: light pastels, cool (cheap) to warm (expensive), so that
# neighbouring levels differ in hue as well as lightness
LEVEL_RAMP = ("#b9d3ee", "#bfe3d0", "#f3ecb4", "#f8cfa6", "#eeb3bd")

# pdf.fonttype 42 embeds TrueType fonts; journals and PDF checkers often reject the default Type 3
plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "legend.frameon": False, "pdf.fonttype": 42})


def paper_fonts():
    """Font sizes for a figure drawn at its printed size, 6.5 in wide (the notes' text width), so that it is
    included without scaling: 8 pt text, 7 pt ticks and legends."""
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7})


def style(ax):
    ax.set_facecolor(SURFACE)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=plt.rcParams["xtick.labelsize"])
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    ax.title.set_color(INK)


def new_fig(*args, **kw):
    fig, axes = plt.subplots(*args, **kw)
    fig.patch.set_facecolor(SURFACE)
    for ax in np.atleast_1d(axes).ravel():
        style(ax)
    return fig, axes

