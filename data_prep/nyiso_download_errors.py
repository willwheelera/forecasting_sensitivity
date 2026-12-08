"""Download NYISO day-ahead zonal load forecasts and actual loads; write the tidy errors table and a data-quality report.

Data (public, no login), one zip of daily CSVs per month:
  forecast  http://mis.nyiso.com/public/csv/isolf/<YYYYMM01>isolf_csv.zip
            file <date>isolf.csv: the ISO load forecast for <date> and the following five days, issued
            at about 07:30 on the day before <date> (the zip's file times), hourly, 11 zones + NYISO, MW
            (hour-beginning time stamps)
  actual    http://mis.nyiso.com/public/csv/palIntegrated/<YYYYMM01>palIntegrated_csv.zip
            hourly integrated actual load by zone, MW (hour-beginning time stamps)

Day-ahead error for hour t on day d: e = actual(t) - forecast(t) from file <d>, issued about 07:30 on day d - 1
(lead about 16.5-40.5 h), MW. Days with a daylight-saving change are dropped (23 or 25 hours, duplicated time stamps).

Writes data/nyiso_errors.parquet (one row per (t, zone): forecast, actual, error, gap, outage, exempt), the raw zips
to data/nyiso_raw/ (cached), and results/nyiso_errors/data_quality.md.
Statistics of the errors: experiments/error_summary.py.

Run:  uv run python data_prep/nyiso_download_errors.py [--start 2005-03] [--end 2026-02]
      (the 2002 nine-zone study: --start 2002-01 --nine-zones --name nyiso_errors_2002)
"""

import argparse
import io
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "nyiso_raw"
URL = "http://mis.nyiso.com/public/csv/{kind}/{ym}01{kind}_csv.zip"
ZONES = ["WEST", "GENESE", "CENTRL", "NORTH", "MHKVL", "CAPITL", "HUDVL", "MILLWD", "DUNWOD", "NYC", "LONGIL"]
GAP_RULES = ["missing in source", "actual or forecast <= 0", "actual < 20% of month median",
             "filled (all zones repeat, 3+ h)"]
MONTHS = None  # set by main
lines = []


def report(s=""):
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
    # Fall-back days repeat 01:00; dropping the duplicates first leaves them 23 hours, so the filter below drops
    # them along with spring-forward (23 h) and incomplete days.
    df = df.drop_duplicates(["t", "zone"], keep=False)
    per_day = df.groupby(df.t.dt.normalize()).t.nunique()
    df = df[df.t.dt.normalize().isin(per_day.index[per_day == 24])]
    df = df.sort_values(["zone", "t"]).reset_index(drop=True)
    # Data gaps, set to missing; each zone-hour is labelled with the first rule that hits it.
    # No NYISO zone really reaches 0 MW, so a load <= 0 is a gap.
    gap = pd.Series("", index=df.index)
    gap[df.actual.isna() | df.forecast.isna()] = GAP_RULES[0]
    gap[(gap == "") & ((df.actual <= 0) | (df.forecast <= 0))] = GAP_RULES[1]
    actual = df.actual.where(gap == "")
    # Every zone repeating its previous hour exactly, for 3+ hours, is filled data (e.g. after Sandy, 2012-10-31).
    wide = df.pivot(index="t", columns="zone", values="actual").reindex(columns=ZONES)  # study zones only
    hit = pd.Series(filled_hours(wide.index.to_numpy(), wide.to_numpy()), index=wide.index).reindex(df.t).to_numpy()
    # A real zone load does not fall below a fifth of its month's median (nearly all MILLWD), unless the hour lies in
    # an outage: data errors are brief, outages (e.g. LONGIL after Sandy) keep the load low for a day or more.
    # Outages are found after the rules above and the filled rule, whose hours break a run.
    med = actual.groupby([df.zone, df.t.dt.to_period("M")]).transform("median")
    outage = sustained_low(df.assign(actual=actual.where(~hit)))
    low = (actual < 0.2 * med).to_numpy()
    gap[low & ~outage] = GAP_RULES[2]
    gap[(gap == "") & hit] = GAP_RULES[3]
    df.loc[gap != "", ["actual", "forecast"]] = np.nan
    df["error"] = df.actual - df.forecast
    df["gap"] = gap
    df["outage"] = outage
    df["exempt"] = low & outage                                # below 20% of median but inside an outage, kept
    return df


def long_runs(c, min_run, new=None):
    """Flag (N,) bool: c[i] is True and i lies in a run of at least min_run consecutive True entries of c (N,).
    new (N,) bool, optional: True where a run must restart (e.g. a new zone or a missing hour)."""
    run = run_ids(c, new)
    return c & (np.bincount(run, weights=c)[run] >= min_run)


def run_ids(c, new=None):
    """Run id (N,) int, constant over each run of consecutive True entries of c (N,) bool; new as in long_runs."""
    return np.cumsum(~c if new is None else ~c | new)


def filled_hours(t, a, min_run=3):
    """Filled-data flag (T,) bool for hourly times t (T,) and loads a (T, Z): hour i is flagged when every zone's
    load equals its value at hour i-1 (one hour earlier) and i lies in a run of at least min_run such hours."""
    rep = np.r_[False, (a[1:] == a[:-1]).all(1) & (np.diff(t) == np.timedelta64(1, "h"))]
    return long_runs(rep, min_run)


def run_breaks(df):
    """Break flag (N,) bool for a tidy table df (N rows, sorted by zone then t): a new zone or a missing hour."""
    return (df.zone.ne(df.zone.shift()) | df.t.diff().ne(pd.Timedelta("1h"))).to_numpy()


def sustained_low(df, frac=0.5, min_run=24):
    """Outage flag (N,) bool for a tidy table df (sorted by zone then t): the zone's actual is below frac of its
    forecast for min_run or more consecutive hours."""
    return long_runs((df.actual < frac * df.forecast).to_numpy(), min_run, run_breaks(df))


def low_periods(df, flag):
    """Table of sustained low periods: zone, start, end, hours and minimum actual (MW) of each run of flag (N,)."""
    run = run_ids(flag, run_breaks(df))
    d = df[flag].assign(run=run[flag])
    return d.groupby("run").agg(zone=("zone", "first"), start=("t", "min"), end=("t", "max"),
                                hours=("t", "size"), min_actual=("actual", "min")).reset_index(drop=True)



def early_bias_section(df):
    """Report lines on the 2002-2007 bias: the 2005-02-01 format change, monthly mean bias, per-zone annual bias.
    df has columns t, zone, error, actual; only ZONES are used. Bias = mean error / mean actual, % per zone-period."""
    d = df[df.zone.isin(ZONES)].assign(year=lambda x: x.t.dt.year, month=lambda x: x.t.dt.to_period("M").astype(str))
    report("## Early years: format change and bias\n")
    report("palIntegrated changes format on 2005-02-01: load in whole MW becomes 0.1 MW, the PTID goes from float to int, "
           "and NYC and LONGIL are split (one combined zone before). The 9-zone mean bias is mixed in sign through 2004 and positive in every month from 2005-01, while some zones stay negative (tables below).\n")

    def bias(g):
        return 100 * g.groupby("zone").error.mean() / g.groupby("zone").actual.mean()

    m = d[(d.t >= "2004-01-01") & (d.t < "2007-01-01")].groupby("month").apply(bias, include_groups=False)
    report("Monthly mean bias, 9 zones, % of zone load (actual - forecast; mean, min and max over zones).\n")
    report("| month | mean | min zone | max zone |\n|---|---|---|---|")
    for k, r in m.iterrows():
        report(f"| {k} | {r.mean():.2f} | {r.min():.2f} | {r.max():.2f} |")
    report()
    a = d[d.year <= 2007].groupby("year").apply(bias, include_groups=False)
    report("Annual bias per zone, % of zone load. Before 2005 zone biases are large and mixed in sign, so a mean b near 0 "
           "is cancellation across zones.\n")
    report("| year | " + " | ".join(ZONES) + " |\n|---|" + "---|" * len(ZONES))
    for k, r in a.iterrows():
        report(f"| {k} | " + " | ".join(f"{r[z]:.2f}" for z in ZONES) + " |")
    report()


def data_quality(df):
    """Report the zone-hours set to missing in load_errors, per rule, by zone x season-year, and list hours with
    |error| > 50% of actual without filtering them (real outages).
    df: tidy table with columns t, zone, actual, forecast, error, gap, month, year."""
    df = df.assign(month=df.t.dt.to_period("M").astype(str), year=df.t.dt.year - (df.t.dt.month < 3))  # season-year: Mar-Feb, labelled by the March year
    report("## Data quality\n")
    gap = df.gap != ""
    report(f"Zone-hours set to missing: {gap.sum()} in {df.t[gap].nunique()} distinct hours. Rules, each zone-hour "
           f"counted under the first that hits it: {GAP_RULES[0]}; {GAP_RULES[1]}; {GAP_RULES[2]} (that zone and "
           f"month-year, after the first two rules); {GAP_RULES[3]}. Statistics that need all zones drop those hours for "
           f"every zone.\n")
    for rule in GAP_RULES:
        hit = df.gap == rule
        report(f"{rule}: {hit.sum()} zone-hours in {df.t[hit].nunique()} distinct hours.\n")
        if not hit.any():
            continue
        tab = pd.crosstab(df.zone[hit], df.year[hit]).reindex(index=ZONES, fill_value=0)
        report("Zone-hours by zone and season-year (years with none omitted):\n")
        report("| zone | " + " | ".join(str(y) for y in tab.columns) + " |\n|---|" + "---|" * len(tab.columns))
        for z in ZONES:
            report(f"| {z} | " + " | ".join(str(v) for v in tab.loc[z]) + " |")
        report()
    per = low_periods(df, df.outage.to_numpy())
    report(f"Sustained low periods (actual < 50% of forecast for 24+ consecutive hours, found after the "
           f"first two rules and the filled rule, whose hours break a run; outages, kept): {len(per)}. "
           f"Hours below 20% of the month median inside them are exempt from that rule: {df.exempt.sum()} zone-hours. "
           f"Minimum over the hours not set to missing.\n")
    report("| zone | start | end | hours | min actual (MW) |\n|---|---|---|---|---|")
    for r in per.itertuples():
        report(f"| {r.zone} | {r.start:%Y-%m-%d %H:%M} | {r.end:%Y-%m-%d %H:%M} | {r.hours} | {r.min_actual:.0f} |")
    report()
    flag = df.error.abs() > 0.5 * df.actual
    med = df.groupby(["zone", "month"]).actual.transform("median")
    worst = df.assign(r=df.error.abs() / df.actual, med=med)[flag].nlargest(10, "r")
    report(f"|error| > 50% of actual, kept (real outages): {flag.sum()} zone-hours. Worst 10:\n")
    report("| zone | time | actual (MW) | forecast (MW) | month median (MW) |\n|---|---|---|---|---|")
    for w in worst.itertuples():
        report(f"| {w.zone} | {w.t:%Y-%m-%d %H:%M} | {w.actual:.0f} | {w.forecast:.0f} | {w.med:.0f} |")
    report()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="2005-03", help="first month (YYYY-MM)")
    ap.add_argument("--end", default="2026-02", help="last month (YYYY-MM)")
    ap.add_argument("--nine-zones", action="store_true", help="drop NYC and LONGIL (one zone in the actuals before 2005-02)")
    ap.add_argument("--name", default="nyiso_errors", help="output name: data/<name>.parquet, results/<name>/data_quality.md")
    args = ap.parse_args()
    global MONTHS, ZONES
    if args.nine_zones:
        ZONES = [z for z in ZONES if z not in ("NYC", "LONGIL")]
    elif args.start < "2005-02":
        raise SystemExit("--start before 2005-02 needs --nine-zones")
    MONTHS = pd.period_range(args.start, args.end, freq="M")
    df = load_errors()
    out = ROOT / "results" / args.name
    out.mkdir(parents=True, exist_ok=True)
    df.drop(columns=["gap", "outage", "exempt"]).to_parquet(ROOT / "data" / f"{args.name}.parquet")
    report(f"# NYISO data quality, {df.t.min():%Y-%m-%d} to {df.t.max():%Y-%m-%d}, {len(ZONES)} zones\n")
    data_quality(df)
    if args.start < "2005-03":
        early_bias_section(df)
    (out / "data_quality.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
