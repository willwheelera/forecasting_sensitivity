"""Plain maximum-likelihood fits (a = 0 of the tailfront study) of skew-t, Johnson SU and NIG to each zone's standardised
raw ISO forecast errors (actual - ISO forecast), summer (Jun-Aug) hours 16-19, all season-years pooled.
Errors are standardised per (zone, season-year, 4-h block) by families.standardised (mean 0, sd 1 per cell).
Dataset from the environment (DATASET=nyiso|ercot); rows of that dataset in results/tailfront_fits/zone_fits.parquet are
replaced, the other dataset's rows are kept. Columns: dataset, zone, fam, th0..th3 (unconstrained, see family_paired.fam_dist),
loglik (sum over n), n, status.
Run: DATASET=ercot uv run python -m experiments.zone_fits   (deterministic: Nelder-Mead from fixed starts, no randomness)"""
import multiprocessing

import numpy as np
import pandas as pd
import scipy.optimize

from experiments.dataset import NAME, ZONES, ROOT, load_errors
from experiments.families import standardised
from experiments.family_paired import fam_dist

OUT = ROOT / "results" / "tailfront_fits" / "zone_fits.parquet"
FAMS = ("skewt", "jsu", "nig")
STARTS = {"skewt": [[0, 0, np.log(6), 0.0], [0, 0, np.log(3), 0.0]],
          "jsu": [[0, 0.4, 0, 0], [0.2, 0.0, 0, 0.3]],
          "nig": [[np.log(1.5), 0.0, 0, 0], [np.log(3), 0.1, 0, 0.2]]}


def summer_errors():
    """(T, Z) standardised summer 16-19 errors in ZONES order."""
    df = load_errors()
    x, _ = standardised(df)
    t = df.pivot(index="t", columns="zone", values="error")[list(ZONES)].dropna().index
    return x[(t.month >= 6) & (t.month <= 8) & (t.hour >= 16) & (t.hour <= 19)]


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
    return dict(dataset=NAME, zone=z, fam=fam, th0=th[0], th1=th[1], th2=th[2], th3=th[3], loglik=ll, n=len(x), status=status)


def main():
    import warnings
    warnings.filterwarnings("ignore", category=Warning, module="scipy")
    X = summer_errors()
    with multiprocessing.Pool(4) as pool:
        rows = pool.map(_task, [(z, f, X[:, i]) for i, z in enumerate(ZONES) for f in FAMS])
    new = pd.DataFrame(rows)
    old = pd.read_parquet(OUT) if OUT.exists() else new.iloc[:0]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pd.concat([old[old.dataset != NAME], new], ignore_index=True).to_parquet(OUT, index=False)
    print(new.assign(nu=np.where(new.fam == "skewt", np.exp(new.th2) + 2, np.nan)).round(3).to_string())


if __name__ == "__main__":
    main()
