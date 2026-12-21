"""Coupling of the bias-tracker errors of the 12-15 and 16-19 blocks (summer Jun-Aug, rolling-origin test years of tracker_range.tracked_rows).
Per zone and day, block mean of tracked = error - causal tracker prediction mu (MW). Correlation across days of the two block means, and of
their trailing 7-day means (averages out the daily noise of the block mean, keeps the slow drift); se = bootstrap over days (whole days resampled).
Run: DATASET=nyiso uv run python -m experiments.midday_coupling ; DATASET=ercot ... Writes results/joint_hours/midday_coupling_<NAME>.parquet"""
import numpy as np
import pandas as pd

from experiments import tracker_range as tr
from experiments.dataset import NAME, ROOT, ZONES

SEED = 20261991
NBOOT = 1000


def block_means(df, hours):
    """(days, Z) block mean over `hours` (inclusive pair) of df.tracked per summer day, nan if the day lacks any of the hours."""
    t = pd.DatetimeIndex(df.t)
    k = (t.month >= 6) & (t.month <= 8) & (t.hour >= hours[0]) & (t.hour <= hours[1])
    w = df[k].assign(d=t[k].normalize()).pivot_table(index=["d", "zone"], columns=None, values="tracked", aggfunc=["mean", "count"])
    m = w["mean"].tracked.unstack("zone")[list(ZONES)]
    c = w["count"].tracked.unstack("zone")[list(ZONES)]
    return m.where(c == hours[1] - hours[0] + 1)


def corr_cols(a, b):
    """Column-wise correlation of a, b (n, Z) (rows with nan in either dropped per column)."""
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = np.where(ok, a, 0.0), np.where(ok, b, 0.0)
    n = ok.sum(0)
    a, b = a - a.sum(0) / n, b - b.sum(0) / n
    a, b = np.where(ok, a, 0.0), np.where(ok, b, 0.0)
    return (a * b).sum(0) / np.sqrt((a * a).sum(0) * (b * b).sum(0))


def boot_corr(a, b, rng, nboot=NBOOT):
    """(corr (Z,), se (Z,), median-over-zones corr, its se): bootstrap over days (rows), same resampled rows for all zones."""
    r0 = corr_cols(a, b)
    idx = rng.integers(0, len(a), (nboot, len(a)))
    rb = np.array([corr_cols(a[i], b[i]) for i in idx])          # (nboot, Z)
    return r0, rb.std(0, ddof=1), np.median(r0), np.median(rb, axis=1).std(ddof=1)


def main():
    df = tr.tracked_rows()
    a, b = block_means(df, (12, 15)), block_means(df, (16, 19))
    a, b = a.align(b, join="inner")
    rng = np.random.default_rng(SEED)
    rows = []
    for name, (x, y) in dict(daily=(a, b), trailing7=(a.rolling(7, min_periods=7).mean(), b.rolling(7, min_periods=7).mean())).items():
        r, se, rm, rmse = boot_corr(x.to_numpy(), y.to_numpy(), rng)
        rows += [dict(dataset=NAME, kind=name, zone=z, corr=r[i], se=se[i], n_days=int(np.isfinite(x[z] + y[z]).sum())) for i, z in enumerate(ZONES)]
        print(f"{NAME} {name}: median over zones {rm:.2f} ± {rmse:.2f}, range {r.min():.2f}..{r.max():.2f}; sd of tracked block means "
              f"12-15 {a.std().median():.0f} MW, 16-19 {b.std().median():.0f} MW (zone median)")
    out = pd.DataFrame(rows)
    out.to_parquet(ROOT / "results" / "joint_hours" / f"midday_coupling_{NAME}.parquet")
    print(out.pivot(index="zone", columns="kind", values="corr").round(2).to_string())


if __name__ == "__main__":
    main()
