"""Plain maximum-likelihood fits (a = 0 of the tailfront study) of skew-t, Student-t, Johnson SU and NIG to each zone's standardised
raw ISO forecast errors (actual - ISO forecast), summer (Jun-Aug) hours 16-19, all season-years pooled.
Errors are standardised per (zone, season-year, 4-h block) by families.standardised (mean 0, sd 1 per cell).
Dataset from the environment (DATASET=nyiso|ercot); rows of that dataset in results/tailfront_fits/zone_fits.parquet are
replaced, the other dataset's rows are kept. Columns: dataset, zone, fam, th0..th3 (unconstrained, see family_paired.fam_dist),
loglik (sum over n), n, status. Family t is the skew-t at g = 0 (th0 mean, exp th1 sd, exp th2 + 2 nu; th3 = 0, not fitted).
Run: DATASET=ercot uv run python -m experiments.zone_fits [--fams t]   (deterministic: Nelder-Mead from fixed starts, no
randomness; --fams replaces only those families' rows of the dataset)
--raw: one skew-t per zone to the RAW errors (MW, no per-cell standardisation) of the same summer 16-19 hours, all
season-years pooled; writes results/tailfront_fits/zone_fits_raw.parquet (th0 = mean MW, exp th1 = sd MW, nu, g as above;
mean_actual = the zone's mean actual load MW over the same hours) and leaves zone_fits.parquet untouched."""
import multiprocessing

import numpy as np
import pandas as pd
import scipy.optimize

from experiments.dataset import NAME, ZONES, ROOT, load_errors
from experiments.families import standardised
from experiments.family_paired import fam_dist

OUT = ROOT / "results" / "tailfront_fits" / "zone_fits.parquet"
OUT_RAW = ROOT / "results" / "tailfront_fits" / "zone_fits_raw.parquet"
FAMS = ("skewt", "t", "jsu", "nig")
STARTS = {"skewt": [[0, 0, np.log(6), 0.0], [0, 0, np.log(3), 0.0]], "t": [[0, 0, np.log(6)], [0, 0, np.log(3)]],
          "jsu": [[0, 0.4, 0, 0], [0.2, 0.0, 0, 0.3]],
          "nig": [[np.log(1.5), 0.0, 0, 0], [np.log(3), 0.1, 0, 0.2]]}


SEASON_MONTHS = dict(summer=(6, 7, 8), winter=(12, 1, 2))
DROP = ()  # (start, end) day ranges dropped from the fitted hours (sensitivity check, --drop-elliott)
SEASON = "summer"  # --season winter: Dec-Feb hours 16-19, writes zone_fits_winter.parquet (summer file untouched)


def summer_errors():
    """(T, Z) standardised 16-19 errors of the season SEASON (default summer, Jun-Aug) in ZONES order."""
    df = load_errors()
    x, _ = standardised(df)
    t = df.pivot(index="t", columns="zone", values="error")[list(ZONES)].dropna().index
    k = t.month.isin(SEASON_MONTHS[SEASON]) & (t.hour >= 16) & (t.hour <= 19)
    for a, b in DROP:
        k &= ~((t >= a) & (t < pd.Timestamp(b) + pd.Timedelta(days=1)))
    return x[k]


def raw_summer():
    """(e (T, Z) raw errors MW, a (Z,) mean actual load MW) of the summer 16-19 hours in ZONES order (rows where every zone
    is observed, as summer_errors)."""
    df = load_errors()
    w = {v: df.pivot(index="t", columns="zone", values=v)[list(ZONES)].dropna() for v in ("error", "actual")}
    t = w["error"].index
    k = (t.month >= 6) & (t.month <= 8) & (t.hour >= 16) & (t.hour <= 19)
    return w["error"].to_numpy()[k], w["actual"].reindex(t).to_numpy()[k].mean(0)


def fit_raw(x):
    """(th (4,), loglik, status) of the skew-t fit to raw x (n,) MW: fit the standardised x, then th0 = m + s th0',
    th1 = th1' + log s (location-scale family, so exact); loglik of the raw x (minus n log s)."""
    m, s = x.mean(), x.std()
    th, ll, status = fit("skewt", (x - m) / s)
    return np.array([m + s * th[0], th[1] + np.log(s), th[2], th[3]]), ll - len(x) * np.log(s), status


def _task_raw(a):
    z, x, abar = a
    th, ll, status = fit_raw(x)
    return dict(dataset=NAME, zone=z, fam="skewt", th0=th[0], th1=th[1], th2=th[2], th3=th[3], loglik=ll, n=len(x),
                status=status, mean_actual=abar)


def valid_skewt(th):
    """Both tail indices nu_L, nu_R finite and > 2: |g|/2 < 1/nu and 1/nu + |g|/2 < 1/2."""
    nu = np.exp(th[2]) + 2
    return not (abs(th[3]) / 2 >= 1 / nu - 1e-6 or 1 / nu + abs(th[3]) / 2 >= 0.5 - 1e-6)


def nll(th, fam, x):
    """Negative mean log-likelihood of x (n,) under family fam at th (4,); 1e10 outside the valid region."""
    if fam == "skewt" and not valid_skewt(th):
        return 1e10
    lp = fam_dist(fam, th).logpdf(x)
    v = -lp.mean()
    return v if np.all(np.isfinite(lp)) and np.isfinite(v) else 1e10


def fit(fam, x):
    """(th (4,), loglik sum, status): Nelder-Mead from the fixed starts, restarted once at its own optimum; best start kept."""
    best = None
    for s in STARTS[fam]:
        th = np.array(s, float)
        for _ in range(2):
            r = scipy.optimize.minimize(nll, th, args=(fam, x), method="Nelder-Mead",
                                        options=dict(xatol=1e-5, fatol=1e-9, maxiter=600, maxfev=600))
            done = np.linalg.norm(r.x - th) < 1e-4
            th = r.x
            if done:
                break
        if best is None or r.fun < best[1]:
            best = (th, r.fun, r.status)
    return best[0], -best[1] * len(x), best[2]


def _task(a):
    z, fam, x = a
    th, ll, status = fit(fam, x)
    th = np.append(th, np.zeros(4 - len(th)))  # family t: th3 = 0
    return dict(dataset=NAME, zone=z, fam=fam, th0=th[0], th1=th[1], th2=th[2], th3=th[3], loglik=ll, n=len(x), status=status)


def main(argv=None):
    import argparse
    import warnings
    ap = argparse.ArgumentParser()
    ap.add_argument("--fams", default=",".join(FAMS), help="comma list of families to (re)fit")
    ap.add_argument("--season", default="summer", choices=tuple(SEASON_MONTHS))
    ap.add_argument("--drop-elliott", action="store_true", help="winter only: drop 2022-12-22..26 (Winter Storm Elliott); writes zone_fits_winter_noelliott.parquet")
    ap.add_argument("--raw", action="store_true", help="fit raw (unstandardised) errors, write zone_fits_raw.parquet")
    args = ap.parse_args(argv)
    fams = args.fams.split(",")
    global SEASON, OUT
    SEASON = args.season
    if SEASON != "summer":
        assert not args.raw, "--raw is summer only"
        OUT = OUT.with_name(f"zone_fits_{SEASON}.parquet")
    if args.drop_elliott:
        assert SEASON == "winter"
        global DROP
        DROP = (("2022-12-22", "2022-12-26"),)
        OUT = OUT.with_name("zone_fits_winter_noelliott.parquet")
    assert set(fams) <= set(FAMS), fams
    warnings.filterwarnings("ignore", category=Warning, module="scipy")
    if args.raw:
        E, A = raw_summer()
        with multiprocessing.Pool(4) as pool:
            rows = pool.map(_task_raw, [(z, E[:, i], A[i]) for i, z in enumerate(ZONES)])
        new = pd.DataFrame(rows)
        new.to_parquet(OUT_RAW, index=False)
        print(new.assign(nu=np.exp(new.th2) + 2, mean=new.th0, sd=np.exp(new.th1)).round(3).to_string())
        return
    X = summer_errors()
    with multiprocessing.Pool(4) as pool:
        rows = pool.map(_task, [(z, f, X[:, i]) for i, z in enumerate(ZONES) for f in fams])
    new = pd.DataFrame(rows)
    old = pd.read_parquet(OUT) if OUT.exists() else new.iloc[:0]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    keep = old[~((old.dataset == NAME) & old.fam.isin(fams))]
    pd.concat([keep, new], ignore_index=True).to_parquet(OUT, index=False)
    print(new.assign(nu=np.where(new.fam.isin(["skewt", "t"]), np.exp(new.th2) + 2, np.nan)).round(3).to_string())


if __name__ == "__main__":
    main()
