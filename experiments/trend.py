"""Trend or break in the error-model parameters over the season-years of the selected dataset (dataset.py;
DATASET=nyiso|nyiso_2002|ercot; season-years from the dataset's year_start as in period.py; only complete season-years are used).

Per season-year coverage and error sd; per season-year cell estimates with se (params.acf_se: b, log_s, rho, 1/nu,
1/nu_k) and per zone-year skew-t g and 1/nu (skew_years fits, 1-day bootstrap refits). Then for each parameter
trend models (constant, polynomials, best step) with year-cluster bootstrap and AIC, and year-to-year variation
(params.variation) over all years and the recent window.

Writes results/<DATASET>_params/{params,trend_skew_years,year_table,trend,trend_boot}.parquet and summary.md.
Run:  uv run python experiments/trend.py [--boot 200] [--day-boot 100] [--trend-boot 500] [--step-year Y] [--recent Y]
"""

import argparse
import concurrent.futures
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import experiments.families as fam
import experiments.params as npar
import experiments.skew_years as sky
from experiments.dataset import NAME, PARAMS_DIR as OUT, ZONES, load_errors
from experiments.period import YEAR_SPAN, season_year, year_label

SEED = 20261117          # params.acf_se uses SEED + 20; day bootstrap of the skew-t fits uses sky.SEED; trend bootstrap SEED + 30
PARAMS = ["b", "log_s", "rho", "inv_nu", "inv_nu_k"]
STEP_YEAR = RECENT = None   # set in main: fixed break year reported beside the best step; first year of the recent window
lines = []


def report(s=""):
    lines.append(s)
    print(s, flush=True)


def year_table(df):
    """Per (zone, season-year): days with forecast and actual, error sd in % of the zone's mean load. Returns DataFrame."""
    g = df.assign(year=season_year(df.t)).groupby(["zone", "year"])
    return g.agg(days=("t", lambda t: t.dt.normalize().nunique()), sd=("error", "std"), load=("actual", "mean")).reset_index()


def design(year, kind, c=None):
    """Year regressors (N, k) without constant: poly1..poly6 in u = year rescaled to [-1, 1], or 'step' = linear + 1[year >= c].
    The fitted span is affine-invariant in year, so the rescaling only conditions the design."""
    year = np.asarray(year, float)
    u = (year - (year.min() + year.max()) / 2) / max((year.max() - year.min()) / 2, 1)
    if kind.startswith("poly"):
        return np.stack([u ** k for k in range(1, int(kind[4:]) + 1)], 1)
    if kind == "step":
        return np.stack([u, (np.asarray(year) >= c).astype(float)], 1)
    return np.zeros((len(u), 0))


def fit_fe(codes, value, X):
    """OLS of value (N,) on fixed effects for integer group codes (N,) and X (N, k), by within-group demeaning.
    Returns residuals (N,), number of parameters (groups + k)."""
    cnt = np.bincount(codes)
    dm = lambda a: a - (np.bincount(codes, weights=a) / cnt)[codes]
    y = dm(value)
    if X.shape[1] == 0:
        return y, len(np.unique(codes))
    Xd = np.stack([dm(X[:, j]) for j in range(X.shape[1])], 1)
    beta = np.linalg.lstsq(Xd, y, rcond=None)[0]
    return y - Xd @ beta, len(np.unique(codes)) + X.shape[1]


def excess(res, p, se):
    """Residual sd net of sampling noise, sqrt(max(RSS/(N-p) - mean se^2, 0)). Returns float."""
    return np.sqrt(max(res @ res / (len(res) - p) - np.mean(se**2), 0))


def neg2ll(res, se):
    """-2 x Gaussian log-likelihood of residuals (N,) with variance se^2 + tau^2 (known cell se, common tau), profiled over
    tau on a grid. Residuals come from OLS, so this is approximate. Returns float."""
    tau2 = np.linspace(0, 4 * np.var(res), 200)[:, None]
    v = np.maximum(se[None] ** 2 + tau2, 1e-8)  # floor: a few cells have a zero bootstrap se
    return np.min(np.sum(np.log(v) + res[None] ** 2 / v, 1))


def trend_models(codes, year, value, se, breaks):
    """Excess residual sd for constant, polynomials and a step at each candidate break year.
    Returns dict model -> excess sd (steps as 'step{c}'), and dict model -> -2 log-lik."""
    ex, ll = {}, {}
    specs = [(k, design(year, k)) for k in ["const", "poly1", "poly2", "poly3", "poly4", "poly6"]]
    specs += [(f"step{c}", design(year, "step", c)) for c in breaks]
    for k, X in specs:
        r, p = fit_fe(codes, value, X)
        ex[k], ll[k] = excess(r, p, se), neg2ll(r, se)
    return ex, ll


def summarise(ex, ll, breaks):
    """Pick the best step (smallest excess sd) from the dicts of trend_models. Returns dict of summary numbers."""
    bc = min(breaks, key=lambda c: ex[f"step{c}"])
    out = {k: ex[k] for k in ["const", "poly1", "poly2", "poly3", "poly4", "poly6"]}
    out.update(step_best=ex[f"step{bc}"], step_year=bc, step_fixed=ex[f"step{STEP_YEAR}"], step_minus_poly2=ex[f"step{bc}"] - ex["poly2"])
    nk = dict(const=0, poly1=1, poly2=2, poly3=3, poly4=4, poly6=6)
    out.update({f"aic_{k}": ll[k] + 2 * nk[k] for k in nk}, aic_step_best=ll[f"step{bc}"] + 4)
    return out


def boot_trend(d, breaks, n_boot, rng):
    """Cluster bootstrap over season-years: resample years with replacement, refit all models (best step re-chosen).
    Returns DataFrame (n_boot, keys of summarise)."""
    codes = pd.factorize(d.unit + "|" + d.period)[0]
    year, value, se = d.year.to_numpy(), d.value.to_numpy(), d.se.to_numpy()
    rows_of = {y: np.flatnonzero(year == y) for y in np.unique(year)}
    ys = np.array(list(rows_of))
    out = []
    for _ in range(n_boot):
        idx = np.concatenate([rows_of[y] for y in rng.choice(ys, len(ys))])
        out.append(summarise(*trend_models(codes[idx], year[idx], value[idx], se[idx], breaks), breaks))
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--day-boot", type=int, default=100, help="1-day bootstrap refits per zone-year for the skew-t")
    ap.add_argument("--reuse", action="store_true", help="reuse params.parquet and trend_skew_years.parquet from OUT (skip estimation)")
    ap.add_argument("--trend-boot", type=int, default=500, help="year-cluster bootstrap resamples for the trend table")
    ap.add_argument("--step-year", type=int, help="fixed break year reported beside the best step (default: a third of the way through)")
    ap.add_argument("--recent", type=int, help="first year of the 'recent' window (default: the last 11 season-years)")
    args = ap.parse_args()
    global STEP_YEAR, RECENT
    OUT.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore", "invalid value", RuntimeWarning)
    df = load_errors()
    df = df[df.zone != "total"]
    sy = season_year(df.t)
    n_months = df.t.dt.month.groupby(sy).nunique()
    df = df[np.isin(sy, n_months.index[n_months == 12])].reset_index(drop=True)  # complete season-years only
    yt = year_table(df)
    yt.to_parquet(OUT / "year_table.parquet")
    years = sorted(yt.year.unique())

    span = f"{year_label(years[0])} to {year_label(years[-1])}"
    STEP_YEAR = args.step_year or years[len(years) // 3]
    RECENT = args.recent or years[max(0, len(years) - 11)]
    report(f"# {NAME} load-forecast error parameters, season-years {span} ({len(ZONES)} zones)\n")
    report(f"Data: {NAME} errors (day-ahead forecast vs actual, MW, hourly; {df.t.dt.normalize().nunique()} days, {df.t.nunique():,} hours, {len(df):,} zone-hours, {df.t.min():%Y-%m-%d} to {df.t.max():%Y-%m-%d}; season-year = {YEAR_SPAN}). "
           f"Seeds: acf_se {SEED + 20}, skew-t day bootstrap {sky.SEED}, trend bootstrap {SEED + 30}. Settings: acf_se {args.boot} bootstrap resamples, skew-t {args.day_boot} 1-day refits per zone-year (with --reuse, the values the saved estimates were made with).\n")
    cov = yt.pivot(index="year", columns="zone", values="days")[ZONES]
    sd = yt.assign(pct=100 * yt.sd / yt.load).pivot(index="year", columns="zone", values="pct")[ZONES]
    report("## Coverage (days with forecast and actual, per zone) and error sd (% of zone mean load)\n")
    report("| season-year | days min-max | sd mean over zones | sd min | sd max |\n|---|---|---|---|---|")
    for y in years:
        report(f"| {y} | {int(cov.loc[y].min())}-{int(cov.loc[y].max())} | {sd.loc[y].mean():.2f} | {sd.loc[y].min():.2f} | {sd.loc[y].max():.2f} |")
    report()

    if args.reuse:
        par = pd.read_parquet(OUT / "params.parquet")
        fits = pd.read_parquet(OUT / "trend_skew_years.parquet")
    else:
        days, n, pw, A, C = npar.daily_sums(df)
        L = npar.tail_loglik(df, days)
        par, acf, tau = npar.acf_se(days, n, pw, A, C, L, args.boot, np.random.default_rng(SEED + 20))
        par.to_parquet(OUT / "params.parquet")
        tau.to_parquet(OUT / "tau_int.parquet")
        # skew-t per zone-year (season-year cells): g and 1/nu_jf with day-bootstrap se
        x, _ = fam.standardised(df)
        t = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna().index
        yr = season_year(t)
        cells = [("year", "year", y, yr == y) for y in years]
        fits, _ = sky.fit_cells(x, t, cells)
        dayno = (t.normalize() - t[0].normalize()).days.to_numpy()
        masks = [c[3] for c in cells]
        jobs = []
        for zi, z in enumerate(ZONES):
            f = fits[fits.zone == z]
            jobs.append((zi, x[:, zi], dayno, masks, [dict(mu=r.mu, sigma=r.sigma, nu=r.nu, g=r.g) for r in f.itertuples()], args.day_boot))
        with concurrent.futures.ProcessPoolExecutor(len(ZONES)) as ex:
            res = list(ex.map(sky._boot_zone, jobs))
        fits["se_g_iid"], fits["se_inv_nu_iid"] = np.nan, np.nan
        for zi, z in enumerate(ZONES):
            fits.loc[fits.zone == z, ["se_g_iid", "se_inv_nu_iid"]] = np.array(res[zi])
        # whole-year cells hold ~365 days, so the autocorrelation factor f(n) ~ tau_int of the matching 1/nu influence
        tf = tau[(tau.block == "all") & (tau.parameter == "inv_nu")].tau_int.iloc[0]
        fits["se_g"], fits["se_inv_nu_jf"] = fits.se_g_iid * np.sqrt(tf), fits.se_inv_nu_iid * np.sqrt(tf)
        fits.to_parquet(OUT / "trend_skew_years.parquet")   # not skew_years.parquet: that holds the full-schema fits of skew_years.py
    d0 = par[(par.grouping == "season") & (par.block == "all") & par.parameter.isin(PARAMS)].copy()
    d0 = d0.rename(columns={"zone": "unit"})

    sk = pd.concat([fits.assign(parameter="g", value=fits.g, se=fits.se_g),
                    fits.assign(parameter="inv_nu_jf", value=fits.inv_nu, se=fits.se_inv_nu_jf)])
    sk = sk.assign(unit=sk.zone, period="year")[["unit", "period", "year", "parameter", "value", "se"]]
    d0 = pd.concat([d0[["unit", "period", "year", "parameter", "value", "se"]], sk], ignore_index=True)

    report("## Per-year parameters (mean over zones, or pairs for rho, of the cell estimates; se = rms cell se / sqrt(cells), "
           "a lower bound because zones are correlated)\n")
    yp = d0.groupby(["parameter", "year"]).agg(value=("value", "mean"), se_cell=("se", lambda s: np.sqrt(np.mean(s**2))),
                                                cells=("value", "size")).reset_index()
    yp["se"] = yp.se_cell / np.sqrt(yp.cells)
    yp.to_parquet(OUT / "year_params.parquet")
    pars = PARAMS + ["g", "inv_nu_jf"]
    report("| season-year | " + " | ".join(pars) + " |\n|---|" + "---|" * len(pars))
    for y in years:
        report(f"| {y} | " + " | ".join(f"{yp[(yp.parameter == p) & (yp.year == y)].value.iloc[0]:.3f} ± "
                                        f"{yp[(yp.parameter == p) & (yp.year == y)].se.iloc[0]:.3f}" for p in pars) + " |")
    report()

    report("## Trend models\n")
    report("Per parameter: cells (zone or pair x season; zone for g and 1/nu_jf) with unit x period fixed effects plus a year "
           "term. excess sd = sqrt(RSS/(N-p) - mean se^2): the scatter of cells around the model that sampling noise does not "
           "explain (parameter units). const = fixed effects only. polyk = polynomial of degree k in year. step = linear year "
           f"plus a step at the best break year (chosen by smallest RSS from {years[2]}-{years[-3]}, so it has an extra free parameter that "
           f"the polynomials do not). cell se = rms se of one cell. ± = cluster bootstrap over the {len(years)} season-years "
           f"({args.trend_boot} resamples, seed {SEED + 30}, best step re-chosen in each resample).\n")
    breaks = years[2:-2]  # at least two years each side of a break
    rng = np.random.default_rng(SEED + 30)
    rows, boots = [], []
    for p in pars:
        d = d0[d0.parameter == p].dropna(subset=["value", "se"]).reset_index(drop=True)
        codes = pd.factorize(d.unit + "|" + d.period)[0]
        pt = summarise(*trend_models(codes, d.year.to_numpy(), d.value.to_numpy(), d.se.to_numpy(), breaks), breaks)
        bt = boot_trend(d, breaks, args.trend_boot, rng)
        rows.append(dict(parameter=p, cell_se=np.sqrt(np.mean(d.se**2)), **pt))
        boots.append(bt.assign(parameter=p))
    res = pd.DataFrame(rows)
    bt = pd.concat(boots)
    res.to_parquet(OUT / "trend.parquet")
    bt.to_parquet(OUT / "trend_boot.parquet")
    se_of = lambda p, k: bt[bt.parameter == p][k].std()
    ms = ["const", "poly2", "poly4", "step_best"]
    report("Excess sd, parameter units (± bootstrap se):\n")
    report(f"| parameter | cell se | const | poly2 | poly4 | best step (year) | step - poly2 | step {STEP_YEAR} |\n|---|---|---|---|---|---|---|---|")
    for r in res.itertuples():
        report(f"| {r.parameter} | {r.cell_se:.3f} | " + " | ".join(f"{getattr(r, m):.3f} ± {se_of(r.parameter, m):.3f}" for m in ["const", "poly2", "poly4"])
               + f" | {r.step_best:.3f} ± {se_of(r.parameter, 'step_best'):.3f} ({r.step_year}) | {r.step_minus_poly2:+.3f} ± {se_of(r.parameter, 'step_minus_poly2'):.3f} | "
               f"{r.step_fixed:.3f} ± {se_of(r.parameter, 'step_fixed'):.3f} |")
    report()
    report("Likelihood comparison: AIC = -2 log L + 2 x (year parameters), difference from poly2 (negative = better than poly2). "
           "Gaussian cells with variance se^2 + tau^2, known cell se, tau common within a parameter; step counts 2 year parameters "
           "plus the break year.\n")
    report("| parameter | const | poly1 | poly3 | poly4 | poly6 | best step |\n|---|---|---|---|---|---|---|")
    for r in res.itertuples():
        report(f"| {r.parameter} | " + " | ".join(f"{getattr(r, 'aic_' + m) - r.aic_poly2:+.1f}" for m in ["const", "poly1", "poly3", "poly4", "poly6"])
               + f" | {r.aic_step_best + 2 - r.aic_poly2:+.1f} |")
    report()

    report("## Year-to-year variation (params.variation: tau between years, dsd one-year change, net of noise)\n")
    report("Season cells, block all, rms over zones (pairs). dsd < sqrt(2) tau means slow drift, dsd ~ sqrt(2) tau means independent years.\n")
    report(f"| parameter | years | tau | dsd | se | tau {RECENT}-{years[-1]} | dsd {RECENT}-{years[-1]} |\n|---|---|---|---|---|---|---|")
    sa = par[(par.grouping == "season") & (par.block == "all")]
    for lab, sub in [("all", sa), ("recent", sa[sa.year >= RECENT])]:
        v = npar.variation(sub)
        v.to_parquet(OUT / f"variation_{lab}.parquet")
    va, vr = [pd.read_parquet(OUT / f"variation_{l}.parquet") for l in ("all", "recent")]
    for p in PARAMS:
        a, r = va[va.parameter == p], vr[vr.parameter == p]
        rms = lambda s: np.sqrt(np.mean(s**2))
        report(f"| {p} | {span} | {rms(a.tau2.clip(lower=0)**.5):.3f} | {rms(a.d2.clip(lower=0)**.5):.3f} | {rms(a.se):.3f} | "
               f"{rms(r.tau2.clip(lower=0)**.5):.3f} | {rms(r.d2.clip(lower=0)**.5):.3f} |")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
