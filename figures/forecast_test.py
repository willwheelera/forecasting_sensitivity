"""Out-of-sample test of the error model, from results/<dataset>_forecast_test/ (experiments/forecast_test.py).

Run:  uv run python figures/forecast_test.py [--png]

Slide size (5.6 in wide, no scaling). Series figure: focus zone (NYC; else largest load) default variant, hourly, one summer and one winter week of 2025/26
(top: forecast, modified forecast, actual; bottom: errors, predicted bias, interval with the step). Variants figure: change in RMSE (% of the zone's default RMSE) per choice, one dot per zone.
Figures are saved as PDF, then shown; --png also writes PNG copies. With MPLBACKEND=Agg nothing is shown.
"""
import argparse
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments.dataset import NAME
from figures import plots
from figures.style import C1, C2, C3, INK, INK2, new_fig, slide_fonts

OUT = Path(__file__).resolve().parents[1] / "results" / f"{NAME}_forecast_test"

parser = argparse.ArgumentParser()
parser.add_argument("--png", action="store_true")
args = parser.parse_args()
slide_fonts()

files = sorted(OUT.glob("hourly_*_default.parquet"))
if not files:
    print(f"no hourly_*_default.parquet in {OUT}: skipping series figure")
else:
    FZ = files[0].name.split("_")[1]
    h = pd.read_parquet(files[0]).set_index("t")
    # first July 14 and January 12 (a week each) that lie inside the test period
    days = pd.date_range(h.index[0].normalize(), h.index[-1].normalize() - pd.Timedelta(days=7))
    weeks = [(str(days[(days.month == m) & (days.day == d)][0].date()), nm) for m, d, nm in [(7, 14, "summer week"), (1, 12, "winter week")]]
    fig, axes = new_fig(2, 2, figsize=(5.6, 3.8), sharey="row", sharex="col", layout="constrained")
    for j, (start, name) in enumerate(weeks):
        w = h.loc[start:pd.Timestamp(start) + pd.Timedelta(days=7) - pd.Timedelta(hours=1)]
        mod = w.forecast + w.mu
        axes[0, j].plot(w.index, w.forecast, color=INK2, lw=0.8, label=f"{NAME.split("_")[0].upper()} forecast (raw)")
        axes[0, j].plot(w.index, mod, color=C2, lw=1.0, label="modified forecast")
        axes[0, j].plot(w.index, w.actual, color=C1, lw=0.8, label="actual")
        axes[0, j].set_title(f"{FZ} {name}, from {start}", loc="left", fontsize=8)
        plots.line_with_band(axes[1, j], w.index, w.error, w.mu - w.sd, w.mu + w.sd, color=INK2, band_color=C3,
                             label="original error", band_label="modified forecast ± σ_pred")
        axes[1, j].plot(w.index, w.error - w.mu, color=C1, lw=0.8, label="modified error")
        axes[1, j].plot(w.index, w.mu, color=C2, lw=1.2, zorder=4, label="difference = predicted bias")
        axes[1, j].axhline(0, color=INK2, lw=0.4)
        axes[1, j].xaxis.set_major_formatter(mdates.DateFormatter("%a"))
        axes[1, j].xaxis.set_major_locator(mdates.DayLocator())
        axes[0, j].tick_params(labelbottom=False)
        axes[1, j].tick_params(axis="x", labelsize=6)
    axes[0, 0].set_ylabel("load (MW)")
    axes[1, 0].set_ylabel("error (MW)")
    axes[0, 1].legend(ncol=1, fontsize=6, frameon=False, loc="upper right")
    if FZ == "NYC":
        axes[1, 1].set_ylim(-1000, 800)
    axes[1, 1].legend(ncol=1, fontsize=6, frameon=False, loc="lower left")
    fig.suptitle("error = actual − forecast", x=0.0, ha="left", fontsize=7, color=INK2)
    fig.savefig(OUT / f"{NAME}_forecast_test_series.pdf", dpi=160)
    if args.png:
        fig.savefig(OUT / f"{NAME}_forecast_test_series.png", dpi=160)
    r = h.error.pow(2).mean() ** 0.5, (h.error - h.mu).pow(2).mean() ** 0.5
    print(f"{FZ} RMSE original {r[0]:.1f} MW ({100 * r[0] / h.actual.mean():.2f}% of mean load), "
          f"modified {r[1]:.1f} MW ({100 * r[1] / h.actual.mean():.2f}%)")

# which choices help: one dot per zone, change in RMSE relative to the zone's default RMSE
CHOICES = [("month", "season vs month"), ("allhours", "4-h blocks vs all hours"), ("zones_nyca", "zone vs NYCA-wide"),
           ("mem3", "last year vs last 3 yrs"), ("memall", "last year vs all past yrs"),
           ("sameday", "last year vs same day last yr"), ("nobias", "bias vs no bias"),
           ("intraday", "none vs hour-to-hour (t-1)"), ("dayahead", "none vs day-ahead lag"), ("oracle", "default vs oracle")]
sc = pd.read_parquet(OUT / "scores.parquet")
rm = sc[(sc.metric == "rmse_MW") & (sc.zone != "ALL")].pivot(index="zone", columns="variant", values="value")
pct = (100 * (rm.loc[:, [v for v, _ in CHOICES]].div(rm["default"], axis=0) - 1))          # (zones, choices)
pse = sc[(sc.metric == "rmse_pct") & (sc.zone != "ALL")].pivot(index="zone", columns="variant", values="se")
zones = list(rm.index)
colors = [plt.get_cmap("tab10")(i) for i in range(10)] + [INK2]
ZC = dict(zip(zones, colors))
fig2, ax = new_fig(figsize=(5.6, 3.4), layout="constrained")
y = np.arange(len(CHOICES))
for i, z in enumerate(zones):
    ax.errorbar(pct[[v for v, _ in CHOICES]].loc[z], y + (i - 5) * 0.045, xerr=pse[[v for v, _ in CHOICES]].loc[z], fmt="o", ms=3,
                color=colors[i], label=z, zorder=3, lw=0.7, capsize=0)
ax.axvline(0, color=INK, lw=0.8)
ax.set_yticks(y, [l for _, l in CHOICES])
ax.invert_yaxis()
ax.set_xticks(range(-60, 61, 20), [f"{v:+d}".replace("-", "−") if v else "0" for v in range(-60, 61, 20)])
ax.set_xlabel("RMSE change vs default (%); left = better")
ax.legend(ncol=1, fontsize=6.5, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), handletextpad=0.2)
ax.set_title("±1 se; each RMSE over 8,712 h per zone", loc="left", fontsize=8)
fig2.savefig(OUT / f"{NAME}_forecast_test_variants.pdf", dpi=160)
if args.png:
    fig2.savefig(OUT / f"{NAME}_forecast_test_variants.png", dpi=160)

# lag sweep: correlation and RMSE change for the error known k hours before
lg = pd.read_parquet(OUT / "lags.parquet")
fig3, (a1, a2) = new_fig(2, 1, figsize=(5.6, 3.8), sharex=True, layout="constrained")
for z in zones + ["ALL"]:
    q = lg[lg.zone == z].sort_values("lag")
    c, lw = (INK, 1.8) if z == "ALL" else (ZC[z], 0.9)
    a1.plot(q.lag, q.r_2024, color=c, lw=lw, label="pooled" if z == "ALL" else z, zorder=4 if z == "ALL" else 3)
    a2.plot(q.lag, q.rmse_pct, color=c, lw=lw, zorder=4 if z == "ALL" else 3)
a1.set_ylabel("correlation, 2024")
a2.set_ylabel("RMSE change (%)")
a2.set_xlabel("lag k (hours): error known k hours before; day-ahead needs k >= 25 + h (hour h)")
a2.axhline(0, color=INK2, lw=0.5)
for a in (a1, a2):
    a.axvspan(0.5, 24.5, color=INK2, alpha=0.12, lw=0)         # oracle: needs D-1 / D errors for every hour
    a.axvspan(24.5, 47.5, color=INK2, alpha=0.05, lw=0)        # available for hours h <= k - 25 only
a1.text(12.5, 1.0, "oracle", transform=a1.get_xaxis_transform(), ha="center", va="top", fontsize=6.5, color=INK2)
a1.text(36, 1.0, "some hours", transform=a1.get_xaxis_transform(), ha="center", va="top", fontsize=6.5, color=INK2)
a1.text(48, 1.0, "all", transform=a1.get_xaxis_transform(), ha="left", va="top", fontsize=6.5, color=INK2)
a2.set_xticks([1, 12, 24, 36, 48])
a1.legend(ncol=1, fontsize=6.5, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.0), handletextpad=0.3)
fig3.savefig(OUT / f"{NAME}_forecast_test_lags.pdf", dpi=160)
if args.png:
    fig3.savefig(OUT / f"{NAME}_forecast_test_lags.png", dpi=160)
plt.show()
