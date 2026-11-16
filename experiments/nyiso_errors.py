"""NYISO day-ahead zonal load forecast errors, January 2015 - December 2025 (11 complete years).

Data (public, no login), one zip of daily CSVs per month:
  forecast  http://mis.nyiso.com/public/csv/isolf/<YYYYMM01>isolf_csv.zip
            file <date>isolf.csv: the ISO load forecast for <date> and the following five days, issued
            at about 07:30 on the day before <date> (the zip's file times), hourly, 11 zones + NYISO, MW
            (hour-beginning time stamps)
  actual    http://mis.nyiso.com/public/csv/palIntegrated/<YYYYMM01>palIntegrated_csv.zip
            hourly integrated actual load by zone, MW (hour-beginning time stamps)

Day-ahead error for hour t on day d: e = actual(t) - forecast(t) from file <d>, issued about 07:30
on day d - 1 (lead about 16.5-40.5 h), in MW. Days with a daylight-saving change are dropped (23 or 25 hours, duplicated
time stamps). Relative error e / (zone's mean load) makes zones of different size comparable;
skewness and excess kurtosis are scale-free.

Standard errors come from a bootstrap over whole days (B resamples, seeded), because hourly errors
within a day are strongly autocorrelated: an hour is not an independent sample.

Writes results/nyiso_errors/:
  raw/            downloaded zips (cached; not committed)
  errors.parquet  one row per (time, zone): forecast, actual, error (MW)
  stats.parquet   one row per (group, key, zone, statistic): value, se
  summary.md

Run:  uv run python experiments/nyiso_errors.py [--boot 400]
"""

import argparse
import io
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results" / "nyiso_errors"
RAW = OUT / "raw"
URL = "http://mis.nyiso.com/public/csv/{kind}/{ym}01{kind}_csv.zip"
MONTHS = pd.period_range("2015-01", "2025-12", freq="M")
YEARS = list(range(2015, 2026))
SEED = 20261110
ZONES = ["WEST", "GENESE", "CENTRL", "NORTH", "MHKVL", "CAPITL", "HUDVL", "MILLWD", "DUNWOD", "NYC", "LONGIL"]
# Seasons are calendar quarters, so each lies within one calendar year (11 complete years of each).
SEASON = {1: "winter", 2: "winter", 3: "winter", 4: "spring", 5: "spring", 6: "spring",
          7: "summer", 8: "summer", 9: "summer", 10: "autumn", 11: "autumn", 12: "autumn"}
lines = []


def report(s=""):
    print(s)
    lines.append(s)


def fetch(kind, month):
    """Daily CSVs of one month as {file name: DataFrame}; the zip is cached in RAW."""
    path = RAW / f"{month:%Y%m}01{kind}_csv.zip"
    if not path.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(URL.format(kind=kind, ym=f"{month:%Y%m}"), timeout=60) as r:
            path.write_bytes(r.read())
    with zipfile.ZipFile(path) as z:
        return {n: pd.read_csv(io.BytesIO(z.read(n))) for n in z.namelist()}


def zone_name(s):
    return s.upper().replace(" ", "").replace(".", "")


def load_errors():
    """Tidy (time, zone) table of day-ahead forecast, actual and error, MW."""
    fc = []
    for m in MONTHS:
        for name, x in fetch("isolf", m).items():
            day = pd.Timestamp(name[:8])
            x["t"] = pd.to_datetime(x["Time Stamp"], format="%m/%d/%Y %H:%M")
            fc.append(x[x.t.dt.normalize() == day])
    fc = pd.concat(fc).drop(columns=["Time Stamp", "NYISO"]).rename(columns=lambda c: c if c == "t" else zone_name(c))
    fc = fc.melt(id_vars="t", var_name="zone", value_name="forecast")
    act = pd.concat(x for m in MONTHS for x in fetch("palIntegrated", m).values())
    act = pd.DataFrame({"t": pd.to_datetime(act["Time Stamp"], format="%m/%d/%Y %H:%M:%S"),
                        "zone": act["Name"].map(zone_name), "actual": act["Integrated Load"]})
    df = fc.merge(act, on=["t", "zone"], how="inner")
    per_day = df.groupby(df.t.dt.normalize()).t.nunique()
    df = df[df.t.dt.normalize().isin(per_day.index[per_day == 24])]  # drop DST-change and incomplete days
    df = df.drop_duplicates(["t", "zone"], keep=False)
    df["error"] = df.actual - df.forecast
    return df.sort_values(["zone", "t"]).reset_index(drop=True)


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

    df = load_errors()
    df.to_parquet(OUT / "errors.parquet")
    df["month"] = df.t.dt.to_period("M").astype(str)
    df["season"] = df.t.dt.month.map(SEASON)
    df["year"] = df.t.dt.year
    days = df.t.dt.normalize().nunique()
    report("# NYISO day-ahead zonal load forecast errors\n")
    report(f"Error = actual - forecast issued about 07:30 the day before (lead 16.5-40.5 h), MW, hourly, 11 zones, "
           f"{df.t.min():%Y-%m-%d} to {df.t.max():%Y-%m-%d}: {days} complete days "
           f"(daylight-saving days dropped). Standard errors (±) from {args.boot} bootstrap resamples of whole days, "
           f"seed {SEED}. bias, sd: % of the zone's mean load; skew, exkurt: of the error; bias_sd: bias / sd. "
           f"'all': mean of the 11 zone values.\n")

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
    report("Heterogeneity across zones: Q = sum over zones of ((value - weighted mean) / se)^2, against df = 10 "
           "(about 10 ± 4.5 if the zones share one value; zones treated as independent).\n")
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

    # Autocorrelation of the error, per zone, averaged.
    w = df.pivot(index="t", columns="zone", values="error")[ZONES]
    ac = {lag: np.mean([w[z].autocorr(lag) for z in ZONES]) for lag in (1, 6, 24)}
    report("## Autocorrelation\n")
    report("Mean over zones of the error's autocorrelation at lag (h). Errors within a day are far from "
           "independent; at 24 h they persist from day to day.\n")
    report("| lag (h) | 1 | 6 | 24 |\n|---|---|---|---|")
    report("| autocorrelation | " + " | ".join(f"{ac[l]:.2f}" for l in (1, 6, 24)) + " |\n")

    # Correlation between zones.
    c = w.corr()
    off = c.to_numpy()[np.triu_indices(len(ZONES), 1)]
    report("## Correlation between zones\n")
    report(f"Pearson correlation of hourly errors, all days: off-diagonal median {np.median(off):.2f}, "
           f"range {off.min():.2f} to {off.max():.2f}.\n")
    report("| zone | " + " | ".join(ZONES) + " |\n|---|" + "---|" * len(ZONES))
    for z in ZONES:
        report(f"| {z} | " + " | ".join(f"{c.loc[z, y]:.2f}" for y in ZONES) + " |")
    report()
    report("Median off-diagonal correlation by season and by October:\n")
    report("| period | median | min | max |\n|---|---|---|---|")
    periods = [(s, df.season == s) for s in ["winter", "spring", "summer", "autumn"]]
    periods += [(f"October {y}", (df.t.dt.month == 10) & (df.year == y)) for y in YEARS]
    for name, mask in periods:
        cc = df[mask].pivot(index="t", columns="zone", values="error")[ZONES].corr().to_numpy()
        o = cc[np.triu_indices(len(ZONES), 1)]
        report(f"| {name} | {np.median(o):.2f} | {o.min():.2f} | {o.max():.2f} |")
    report()

    # By month, season and October of each year.
    for gname, col, keys in [("month", "month", sorted(df.month.unique())),
                             ("season", "season", ["winter", "spring", "summer", "autumn"]),
                             ("october", "year", YEARS)]:
        rows = []
        for k in keys:
            mask = (df[col] == k) & ((df.t.dt.month == 10) if gname == "october" else True)
            s, nd = boot_stats(df[mask], args.boot, rng)
            allst.append(s.assign(group=gname, key=str(k)))
            rows.append((k, nd, s))
        title = {"month": "By month", "season": "By season (calendar quarters: winter = Jan-Mar, ..., autumn = Oct-Dec)",
                 "october": "October of each year"}[gname]
        report(f"## {title}, mean over zones\n")
        report("| " + gname + " | days | bias % | sd % | bias/sd | skew | exkurt |\n|---|---|---|---|---|---|---|")
        for k, nd, s in rows:
            a = s[s.zone == "all"].set_index("statistic")
            cell = lambda x: f"{a.value[x]:.2f} ± {a.se[x]:.2f}"
            report(f"| {k} | {nd} | " + " | ".join(cell(x) for x in ["bias_pct", "sd_pct", "bias_sd", "skew", "exkurt"]) + " |")
        report()
        if gname != "month":
            report(f"Per zone sd % ({gname}):\n")
            report("| zone | " + " | ".join(str(k) for k, _, _ in rows) + " |\n|---|" + "---|" * len(rows))
            for z in ZONES:
                cells = []
                for _, _, s in rows:
                    a = s[(s.zone == z) & (s.statistic == "sd_pct")].iloc[0]
                    cells.append(f"{a.value:.2f} ± {a.se:.2f}")
                report(f"| {z} | " + " | ".join(cells) + " |")
            report()
            report(f"Per zone bias % ({gname}):\n")
            report("| zone | " + " | ".join(str(k) for k, _, _ in rows) + " |\n|---|" + "---|" * len(rows))
            for z in ZONES:
                cells = []
                for _, _, s in rows:
                    a = s[(s.zone == z) & (s.statistic == "bias_pct")].iloc[0]
                    cells.append(f"{a.value:.2f} ± {a.se:.2f}")
                report(f"| {z} | " + " | ".join(cells) + " |")
            report()

    pd.concat(allst).to_parquet(OUT / "stats.parquet")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
