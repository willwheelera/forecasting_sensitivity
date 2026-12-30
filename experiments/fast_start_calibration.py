"""TX quick-start capacity Q calibration (summer rule of notes/discussion_log.md 12-17): Q is chosen so that the theta0 share of samples with
a positive reserve price matches ERCOT's share of evening hours with hourly-mean RTORPA > 1 $/MWh (data_prep/ercot_adder_shares.py [winter]).
For each Q and each evening hour (16-19 hour-starting): n theta0 errors (spread/shape/bias at the centre fit of the season, errors scaled to
the hour's load as joint_hours does) added to the hour's operating point (gc.load_network(hour=h), scarcity iso, fast start Q), one OPF each
(direct Gurobi, no randomness beyond seed [seed, Q, hour]); the share of samples with reserve price > TOL $/MW-h.
Run: uv run python -m experiments.fast_start_calibration --season winter --q 0 3000 6000 12000 --n 150
Writes results/fast_start_calibration/<season>.parquet (columns Q, hour, share, se, n, solves) and prints the table."""
import argparse

import numpy as np
import pandas as pd
import scipy.stats

from experiments import grid_cases as gc
from lmpsens import copula as cop, joint_hours as jh
from experiments import nested

TOL = 1e-3  # $/MW-h: reserve price counted as positive above this


def hour_share(case, m, Q, hour, n, rng):
    """(share, se, n) of n theta0 samples at the evening `hour` (hour-starting) with reserve price > TOL; Q MW quick-start capacity (None: no quick start)."""
    c, net, _ = gc.load_network(case, "iso", Q, hour=hour)
    scale = gc.error_scale(case, hour, c.bus_ids)[m["loaded"]]
    x = jh.block_errors(rng, m, m["b"], 1.0, cop.shape_table(m["nu"], m["g"]), n, 1, 0.0)[:, 0] * scale
    D = np.repeat(c.pd[None].astype(float), n, 0)
    D[:, m["loaded"]] += x
    rp = np.array([net.solve(d).reserve_price for d in D])
    p = float((rp > TOL).mean())
    return p, float(np.sqrt(p * (1 - p) / n)), n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--season", default="winter", choices=tuple(gc.SEASONS))
    ap.add_argument("--q", type=float, nargs="+", default=[0, 6000, 12000])
    ap.add_argument("--n", type=int, default=150, help="theta0 samples per (Q, hour)")
    ap.add_argument("--seed", type=int, default=20261232)
    ap.add_argument("--summary-only", action="store_true", help="rewrite summary.md from the saved parquet (no solves)")
    a = ap.parse_args()
    if a.summary_only:
        write_summary(a.season)
        return
    gc.set_season(a.season)
    c, net, zone_all = gc.load_network("texas2k")
    m, _, _, _ = nested.band_setup("texas2k", "skewt", c, zone_all)
    rows = []
    for Q in a.q:
        for h in gc.EVENING:
            p, se, n = hour_share("texas2k", m, Q or None, h, a.n, np.random.default_rng([a.seed, int(Q), h]))
            rows.append((Q, h, p, se, n, n))
        print(f"Q {Q:g}: share by hour {[round(r[2], 4) for r in rows[-4:]]}", flush=True)
    t = pd.DataFrame(rows, columns=["Q", "hour", "share", "se", "n", "solves"])
    out = gc.ROOT / "results" / "fast_start_calibration"
    out.mkdir(parents=True, exist_ok=True)
    t.to_parquet(out / f"{a.season}.parquet")
    print(t.pivot(index="Q", columns="hour", values="share").assign(mean=t.groupby("Q").share.mean()).round(4).to_string())
    write_summary(a.season)


def write_summary(season):
    """results/fast_start_calibration/summary.md: model share table (Q x hour, theta0 samples with reserve price > TOL) next to ERCOT's real share of
    hours with hourly-mean RTORPA > 1 $/MWh (data_prep/ercot_adder_shares.py, run here for the season)."""
    import subprocess
    import sys

    t = pd.read_parquet(gc.ROOT / "results" / "fast_start_calibration" / f"{season}.parquet")
    real = subprocess.run([sys.executable, str(gc.ROOT / "data_prep" / "ercot_adder_shares.py"), *(["winter"] if season == "winter" else [])], capture_output=True, text=True, check=True).stdout
    tab = t.pivot(index="Q", columns="hour", values="share").assign(mean=t.groupby("Q").share.mean())
    k = (t.share * t.n).round().groupby(t.Q).sum()
    N = t.n.groupby(t.Q).sum()
    lo, hi = clopper_pearson(k.to_numpy(), N.to_numpy())
    pooled = pd.DataFrame({"positives": k.astype(int), "samples": N, "share": k / N, "ci95_low": lo, "ci95_high": hi}, index=k.index)
    (gc.ROOT / "results" / "fast_start_calibration" / "summary.md").write_text(
        f"# TX quick-start capacity calibration, {season}\n\nShare of theta0 samples ({int(t.n.iloc[0])} per Q and hour, {int(t.solves.sum())} OPF solves) with reserve price > {TOL} $/MW-h, "
        f"by quick-start capacity Q (MW) and hour-starting hour; operating points at the {season} load level (grid_cases.evening_factor).\n\n"
        f"{tab.round(4).to_markdown()}\n\nPooled over the four hours, with exact (Clopper-Pearson) 95% intervals (valid also at 0 positives, where a binomial se is 0):\n\n"
        f"{pooled.round(4).to_markdown()}\n\n"
        f"Resolution: Q was scanned on a grid of {int(np.diff(np.sort(t.Q.unique())).min())} MW and the pooled share at each Q rests on {int(N.iloc[0])} samples, so shares near 0 are resolved only to the upper "
        f"bounds above (3/{int(N.iloc[0])} = {3 / int(N.iloc[0]):.2%}); the chosen Q is therefore uncertain by about one grid step, roughly +-2000 MW.\n\n"
        f"ERCOT real share of hours with hourly-mean RTORPA > 1 $/MWh ({season} months; each year has 4 evening hours x about 90 days = about 360 hours, "
        f"so a count well below that means incomplete data in the file, e.g. 2025 in winter):\n\n```\n{real}```\n")


def clopper_pearson(k, n, level=0.95):
    """(low (K,), high (K,)) exact two-sided Clopper-Pearson interval of a binomial share from k (K,) positives out of n (K,) samples."""
    a = (1 - level) / 2
    k, n = np.asarray(k, float), np.asarray(n, float)
    lo = np.where(k > 0, scipy.stats.beta.ppf(a, k, n - k + 1), 0.0)
    hi = np.where(k < n, scipy.stats.beta.ppf(1 - a, k + 1, n - k), 1.0)
    return lo, hi


if __name__ == "__main__":
    main()
