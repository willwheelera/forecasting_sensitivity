"""Shared matplotlib styling: reference palette (dataviz skill) and axis defaults."""

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

# first three categorical slots + text and surface tokens
C1, C2, C3 = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"  # white: matches slide and page background
# one-hue sequential ramp (blue, light to dark) for magnitudes such as a price map
SEQ_BLUE = ("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
# LMP as a fill behind other marks: a continuous rainbow (gist_rainbow, blue for cheap to red for expensive)
# lightened 60% toward white, so that ink text stays readable. One fixed price range ($/MWh) for every figure, so
# that a price always gets the same color; it spans the LMPs at B of the 5-bus case (10 to 33.51).
# The base case (experiments/pjm5_models.py) reaches $120, so it uses a log scale up to $125.
from experiments.pjm5_models import CASE as _CASE
PRICE_RANGE = (10.0, 34.0) if _CASE == "solitude30" else (10.0, 125.0)
PRICE_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "price", [mcolors.to_hex(0.4 * np.array(plt.get_cmap("gist_rainbow")(t)[:3]) + 0.6) for t in np.linspace(0.72, 0.0, 64)])


class PiecewiseNorm(mcolors.Normalize):
    """Piecewise-linear map of price ($/MWh) to [0, 1] through knots (price, position): the cheap prices that cluster
    below $30 get more of the color range than a log scale gives them, and $84 and $120 still stand out."""

    def __init__(self, knots):
        self.prices, self.positions = np.array(knots, float).T
        super().__init__(self.prices[0], self.prices[-1], clip=True)

    def __call__(self, value, clip=None):
        return np.ma.masked_invalid(np.interp(np.ma.filled(value, np.nan).astype(float), self.prices, self.positions))

    def inverse(self, value):
        return np.interp(value, self.positions, self.prices)


PRICE_NORM = (mcolors.Normalize(*PRICE_RANGE, clip=True) if _CASE == "solitude30" else
              PiecewiseNorm([(10, 0.0), (14, 0.13), (15, 0.19), (21.74, 0.36), (23.68, 0.46), (30, 0.60), (84, 0.83),
                             (125, 1.0)]))

# probability inside the 1, 2, 3 sd ellipses of a 2-D Gaussian, 1 - exp(-k^2/2): the regions every 5-bus figure outlines
MASSES = tuple(float(1 - np.exp(-k**2 / 2)) for k in (1, 2, 3))

# pdf.fonttype 42 embeds TrueType fonts; journals and PDF checkers often reject the default Type 3
plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "legend.frameon": False, "pdf.fonttype": 42})


def paper_fonts():
    """Font sizes for a figure drawn at its printed size, 6.5 in wide (the notes' text width), so that it is
    included without scaling: 8 pt text, 7 pt ticks and legends."""
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7})


def slide_fonts():
    """Font sizes for a beamer-slide figure drawn at its final size (half width 2.8 in, full width 5.6 in), included
    without scaling: 10 pt text, 9 pt ticks and legends."""
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 10, "axes.labelsize": 10, "xtick.labelsize": 9,
                         "ytick.labelsize": 9, "legend.fontsize": 9})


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

