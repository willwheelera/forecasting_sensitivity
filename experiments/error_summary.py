"""Summary statistics of the day-ahead load forecast errors of the selected dataset (dataset.py; DATASET=nyiso|ercot|nyiso_2002).

Error = actual - forecast, MW, hourly. Per zone and for the zone mean ('all'): bias and sd (% of the zone's mean load),
skew, excess kurtosis, bias/sd, each with a day-bootstrap standard error. Also: time-stamp alignment check, sd against
zone size, bias by hour, autocorrelation, zone correlation, and the same statistics by month, season and season-year.
Writes results/<DATASET>_errors/{stats.parquet,summary.md}; stats.parquet has columns zone, statistic, value, se, group, key.
Run:  uv run python experiments/error_summary.py [--boot 400]
"""
import argparse

import numpy as np
import pandas as pd

from experiments.dataset import STATS_DIR as OUT, ZONES, NAME, load_errors
from experiments.period import SEASON, SEASONS, YEAR_SPAN, YEARS, season_year, year_label

SEED = 20261110
lines = []


def report(s=""):
    lines.append(s)
    print(s)


def moments(e, load):
    """Statistics of errors e (n, Z) with zone mean loads load (Z,): bias and sd in % of load, skew, ex. kurtosis."""
    m = e.mean(0)
    c = e - m
    v = (c**2).mean(0)
    return {"bias_pct": 100 * m / load, "sd_pct": 100 * np.sqrt(v) / load,
            "skew": (c**3).mean(0) / v**1.5, "exkurt": (c**4).mean(0) / v**2 - 3,
            "bias_sd": m / np.sqrt(v)}


def boot_stats(sub, n_boot, rng):
    """Statistics and day-bootstrap se for each zone and 'all', the mean of the zone statistics."""
    w = sub.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    load = sub.groupby("zone").actual.mean()[ZONES].to_numpy()
    e = w.to_numpy()
    day = w.index.normalize()
    days, inv = np.unique(day, return_inverse=True)
    idx = [np.flatnonzero(inv == i) for i in range(len(days))]

    def stats(rows):
        x = e[rows]
        s = moments(x, load)
        return {k: np.append(v, v.mean()) for k, v in s.items()}  # zone mean: pooling would mix zone biases into sd

    est = stats(np.arange(len(e)))
    reps = {k: [] for k in est}
    for _ in range(n_boot):
        rows = np.concatenate([idx[i] for i in rng.integers(len(days), size=len(days))])
        for k, v in stats(rows).items():
            reps[k].append(v)
    out = []
    for k in est:
        se = np.std(reps[k], axis=0, ddof=1)
        for z, v, s in zip(ZONES + ["all"], est[k], se):
            out.append(dict(zone=z, statistic=k, value=v, se=s))
    return pd.DataFrame(out), len(days)


def heterogeneity(st, statistic):
    """Chi-square of zone values around their se-weighted mean (zones treated as independent): Q, df."""
    x = st[(st.statistic == statistic) & (st.zone != "all")]
    w = 1 / x.se**2
    mbar = (w * x.value).sum() / w.sum()
    return float((w * (x.value - mbar) ** 2).sum()), len(x) - 1


def table(st, stats_, fmt="{:.2f}"):
    pv = st.pivot(index="zone", columns="statistic", values=["value", "se"])
    report("| zone | " + " | ".join(stats_) + " |")
    report("|---|" + "---|" * len(stats_))
    for z in ZONES + ["all"]:
        cells = [f"{fmt.format(pv.loc[z, ('value', s)])} ± {fmt.format(pv.loc[z, ('se', s)])}" for s in stats_]
        report(f"| {z} | " + " | ".join(cells) + " |")
    report()



def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=400)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    nz = len(ZONES)

    df = load_errors()
    df = df[df.zone != "total"].reset_index(drop=True)
    df["month"] = df.t.dt.to_period("M").astype(str)
    df["season"] = df.t.dt.month.map(SEASON)
    df["year"] = season_year(df.t)
    days = df.t.dt.normalize().nunique()
    report(f"# {NAME} day-ahead zonal load forecast errors\n")
    report(f"Error = actual - day-ahead forecast, MW, hourly, {nz} zones, "
           f"{df.t.min():%Y-%m-%d} to {df.t.max():%Y-%m-%d}: {days} days with data. Standard errors (±) from {args.boot} "
           f"bootstrap resamples of whole days, seed {SEED}. bias, sd: % of the zone's mean load; skew, exkurt: of the error; "
           f"bias_sd: bias / sd. 'all': mean of the {nz} zone values. Years are season-years ({YEAR_SPAN}, labelled by the starting year).\n")

    # Time-stamp alignment: the forecast should match the actual best at shift 0.
    w_f = df.pivot(index="t", columns="zone", values="forecast")
    w_a = df.pivot(index="t", columns="zone", values="actual")
    report("## Time-stamp alignment\n")
    report("Mean over zones of sd(actual(t) - forecast(t + shift)), % of mean load. Smallest at shift 0 if aligned.\n")
    report("| shift (h) | -1 | 0 | +1 |\n|---|---|---|---|")
    vals = [100 * ((w_a - w_f.shift(-s)).std() / w_a.mean()).mean() for s in (-1, 0, 1)]
    report("| sd % | " + " | ".join(f"{v:.2f}" for v in vals) + " |\n")

    allst = []
    st, nd = boot_stats(df, args.boot, rng)
    allst.append(st.assign(group="all", key="all"))
    report(f"## By zone, all {nd} days\n")
    table(st, ["bias_pct", "sd_pct", "bias_sd", "skew", "exkurt"])
    report(f"Heterogeneity across zones: Q = sum over zones of ((value - weighted mean) / se)^2, against df = {nz - 1} "
           f"(about {nz - 1} ± {np.sqrt(2 * (nz - 1)):.1f} if the zones share one value; zones treated as independent).\n")
    report("| statistic | Q | df |\n|---|---|---|")
    for s in ["bias_pct", "sd_pct", "bias_sd", "skew", "exkurt"]:
        q, dfree = heterogeneity(st, s)
        report(f"| {s} | {q:.0f} | {dfree} |")
    report()

    load = df.groupby("zone").actual.mean()
    sd = df.groupby("zone").error.std()
    slope, icpt = np.polyfit(np.log(load[ZONES]), np.log(sd[ZONES]), 1)
    report(f"Error sd against zone size: log sd = {icpt:.2f} + {slope:.2f} log(mean load) "
           f"(sd proportional to load^{slope:.2f}; 1 = constant relative sd, 0.5 = independent small loads).\n")
    report("| zone | mean load (MW) | sd (MW) |\n|---|---|---|")
    for z in ZONES:
        report(f"| {z} | {load[z]:.0f} | {sd[z]:.1f} |")
    report()

    # A steady offset at every hour, night included, rules out behind-the-meter solar as its cause.
    report("## Bias by hour of day\n")
    report("Total error over total actual load, all zones, % (hour-beginning, local time).\n")
    hours = df.t.dt.hour
    report("| hours | all year | winter | summer |\n|---|---|---|---|")
    for h0 in range(0, 24, 3):
        cells = []
        for mask in (True, df.season == "winter", df.season == "summer"):
            x = df[(hours >= h0) & (hours < h0 + 3) & mask]
            cells.append(f"{100 * x.error.sum() / x.actual.sum():.2f}")
        report(f"| {h0:02d}-{h0 + 2:02d} | " + " | ".join(cells) + " |")
    report()

    w = df.pivot(index="t", columns="zone", values="error")[ZONES]
    ac = {lag: np.mean([w[z].autocorr(lag) for z in ZONES]) for lag in (1, 6, 24)}
    report("## Autocorrelation\n")
    report("Mean over zones of the error's autocorrelation at lag (h).\n")
    report("| lag (h) | 1 | 6 | 24 |\n|---|---|---|---|")
    report("| autocorrelation | " + " | ".join(f"{ac[l]:.2f}" for l in (1, 6, 24)) + " |\n")

    c = w.corr()
    off = c.to_numpy()[np.triu_indices(nz, 1)]
    report("## Correlation between zones\n")
    report(f"Pearson correlation of hourly errors, all days: off-diagonal median {np.median(off):.2f}, "
           f"range {off.min():.2f} to {off.max():.2f}.\n")
    report("| zone | " + " | ".join(ZONES) + " |\n|---|" + "---|" * nz)
    for z in ZONES:
        report(f"| {z} | " + " | ".join(f"{c.loc[z, y]:.2f}" for y in ZONES) + " |")
    report()
    report("Median off-diagonal correlation by season and season-year:\n")
    report("| period | median | min | max |\n|---|---|---|---|")
    periods = [(s, df.season == s) for s in SEASONS] + [(year_label(y), df.year == y) for y in YEARS]
    for name, mask in periods:
        if mask.sum() == 0:
            continue
        cc = df[mask].pivot(index="t", columns="zone", values="error")[ZONES].corr().to_numpy()
        o = cc[np.triu_indices(nz, 1)]
        report(f"| {name} | {np.median(o):.2f} | {o.min():.2f} | {o.max():.2f} |")
    report()

    for gname, keys in [("month", sorted(df.month.unique())), ("season", SEASONS), ("year", [y for y in YEARS if (df.year == y).any()])]:
        rows = []
        for k in keys:
            s, nd = boot_stats(df[df[gname] == k], args.boot, rng)
            allst.append(s.assign(group=gname, key=str(k)))
            rows.append((k, nd, s))
        title = {"month": "By month", "season": "By season (meteorological: winter = Dec-Feb, ...)", "year": "By season-year"}[gname]
        report(f"## {title}, mean over zones\n")
        report("| " + gname + " | days | bias % | sd % | bias/sd | skew | exkurt |\n|---|---|---|---|---|---|---|")
        for k, nd, s in rows:
            a = s[s.zone == "all"].set_index("statistic")
            cell = lambda x: f"{a.value[x]:.2f} ± {a.se[x]:.2f}"
            report(f"| {k} | {nd} | " + " | ".join(cell(x) for x in ["bias_pct", "sd_pct", "bias_sd", "skew", "exkurt"]) + " |")
        report()
        if gname == "month":
            continue
        for stat, lab in [("sd_pct", "sd %"), ("bias_pct", "bias %")]:
            report(f"Per zone {lab} ({gname}):\n")
            report("| zone | " + " | ".join(str(k) for k, _, _ in rows) + " |\n|---|" + "---|" * len(rows))
            for z in ZONES:
                cells = []
                for _, _, s in rows:
                    a = s[(s.zone == z) & (s.statistic == stat)].iloc[0]
                    cells.append(f"{a.value:.2f} ± {a.se:.2f}")
                report(f"| {z} | " + " | ".join(cells) + " |")
            report()

    pd.concat(allst).to_parquet(OUT / "stats.parquet")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
