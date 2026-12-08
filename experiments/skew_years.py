"""Year-to-year change of the Jones-Faddy skew-t shape (g and 1/nu) of the NYISO load-forecast errors.

Errors are standardised per (zone, season-year, 4-h block) as in families. In each cell (zone x season-year,
and zone x season x season-year), whole day, lmpsens.distributions.SkewT(mu, sigma, nu, g) is fitted by maximum likelihood
(families.fit; free location, scale, nu, g; 1/nu_L = 1/nu - g/2, 1/nu_R = 1/nu + g/2).

se of each cell's g and 1/nu, as params: 1-day bootstrap x day-to-day autocorrelation factor.
  1-day bootstrap: the cell's days drawn with replacement (hours of a day kept together, so the correlation within a
  day is kept), DAY_BOOT refits warm-started at the MLE, seed [SEED, cell, zone]. Its se is valid at the boundary
  1/nu_L or 1/nu_R -> 0 (common in season cells and in MHKVL), where the sandwich se collapses to ~0.
  Autocorrelation factor: se = se_1day sqrt(f(n) / (1 - f(n)/n)), f(n) = 1 + 2 sum_(k<=M) (1 - k/n) r_k, n = days in
  the cell, r_k the ACF of the daily influence sums D_d pooled over zones and season cells (params.acf_sums:
  centred in season-year cells, common seasonal shape removed; params.tau_int: first-order centring correction,
  Sokal window). D_d = sum over the hours of day d of psi_i = H^-1 s_i, s_i = SkewT.score at the MLE, H = -sum_i
  ds_i/dtheta (central differences of the closed-form score); 1/nu: -psi_nu / nu^2. The sandwich se
  sqrt(sum_d (D_d - mean D)^2) is kept for comparison (se_*_sandwich).

One-year change (departures.step_terms / step_var / step_boot): sigma_D^2 = mean over (period, year pair) of
(v_y - v_(y-1))^2 - se_y^2 - se_(y-1)^2 per zone (period = the year, or each season); pooled over zones with equal
weight; se by resampling year pairs (all zones the same pairs) and zones, B replicates, seed SEED. Not separable
when sigma_D^2 < 2 se(sigma_D^2); then the one-sided 95% bound sqrt(sigma_D^2 + 1.645 se(sigma_D^2)).
Skewness translation: half the change of SkewT skewness over g = g_bar -/+ sigma_D at the zone's all-years nu
(fits_families.parquet).

Reads the dataset errors (experiments/dataset.py) and results/<dataset>_params/fits_families.parquet (run families.py).
Writes results/<DATASET>_params/:
  skew_years.parquet   per (grouping year/season, period, year, zone): mu, sigma, nu, g, inv_nu, loglik, n_hours,
                       days, se_g, se_inv_nu (ACF-aware, used), se_g_iid, se_inv_nu_iid (1-day bootstrap),
                       se_*_sandwich (days independent), se_*_sandwich_acf (x the same factor), skewness
  skew_steps.parquet   per (grouping, parameter g / inv_nu_jf, unit): s2, s2_se, sigma, se, upper, separable,
                       sigma_yr, se_cell, skew_step, n_pairs, seed, n_boot
and adds rows (parameter 'g', 'inv_nu_jf') to step_sizes.parquet for the separable ones; replaces its section in
summary.md. departures.py --steps-only rewrites step_sizes.parquet and params.py rewrites summary.md:
run this after both.

Run:  uv run python experiments/skew_years.py [--boot 1000] [--day-boot 200] [--no-season]
"""

import argparse

import numpy as np
import pandas as pd

from experiments.departures import replace_section, step_boot, step_terms, step_var
from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.families import OUT, ROOT, fit, standardised
from experiments.params import acf_from_sums, acf_sums, tau_int, var_mean_factor
from experiments.period import SEASON, SEASONS, YEAR_SPAN, season_year
from lmpsens.distributions import SkewT

SEED = 20261113
HEADING = "## Year-to-year change of the skew-t shape (experiments/skew_years.py)"
NU_START_MAX = 30.0  # bootstrap refits start at nu <= this


BOUNDARY_GAP = 1e-4  # 2/nu - |g| below which the finite-difference Hessian is unstable (see influence)
VARIANCE_GAP = 1e-4  # 1/2 - 1/nu - |g|/2 below which the sd is ~infinite and the MLE pinned (see influence)


def edge_distances(nu, g):
    """Distances of shapes nu, g (any matching shapes) to the two edges of the valid SkewT shapes:
    gap = 2/nu - |g| (a or b -> infinity, 1/nu_L or 1/nu_R -> 0) and vdist = 1/2 - 1/nu - |g|/2 (a or b -> 1,
    infinite variance), with a = 1/(2/nu - g), b = 1/(2/nu + g)."""
    return 2 / nu - np.abs(g), 0.5 - 1 / nu - np.abs(g) / 2


def influence(x, par, step=1.0):
    """Per-hour influence on (mu, sigma, nu, g, 1/nu) of the SkewT MLE par (dict) from x (n,): psi = H^-1 s,
    H = -d(sum s)/dtheta by central differences of the closed-form score. Returns (n, 5).

    The shapes are valid between two edges (edge_distances): gap = 2/nu - |g| -> 0, where one tail parameter
    a or b -> infinity, and vdist = 1/2 - 1/nu - |g|/2 -> 0, where a or b -> 1 and the sd is infinite.
    A g step h moves |g| by h and |g|/2 by h/2; a nu step h moves 1/nu by about h/nu^2. The g step is capped at
    5% of gap and 10% of vdist, the nu step at 2.5% of gap nu^2 and 5% of vdist nu^2, so both sides stay valid.

    Below BOUNDARY_GAP the score loses precision and H at steps h and h/2 disagree (relative difference 1e-2
    at gap 2e-5, 5 at 2e-6, 1e-4 at gap 1e-4). Below VARIANCE_GAP the fit is pinned at the variance edge (the
    NYISO cells there have vdist ~1e-6), so the MLE is not an interior optimum and the sandwich does not apply;
    with the caps H agrees at h and h/2 to 2e-3 down to vdist 1e-6, so this threshold is not a precision limit.
    At either edge psi is all nan: the cell's sandwich se is nan, the nan-aware acf_sums leaves it out of the
    pooled ACF, and the bootstrap still gives its se. step (0, 1] scales every h (for the h vs h/2 check)."""
    if not 0 < step <= 1:
        raise ValueError(f"step must be in (0, 1], got {step}")
    th = np.array([par["mu"], par["sigma"], par["nu"], par["g"]])
    gap, vdist = edge_distances(th[2], th[3])
    if gap < BOUNDARY_GAP or vdist < VARIANCE_GAP:
        return np.full((len(x), 5), np.nan)
    S = SkewT(*th).score(x)
    H = np.empty((4, 4))
    for j in range(4):
        h = 1e-5 * max(abs(th[j]), 1e-2)
        if j == 2:
            h = min(h, 0.025 * gap * th[2] ** 2, 0.05 * vdist * th[2] ** 2)
        if j == 3:
            h = min(h, 0.05 * gap, 0.1 * vdist)
        h *= step
        e = np.zeros(4)
        e[j] = h
        H[:, j] = -(SkewT(*(th + e)).score(x).sum(0) - SkewT(*(th - e)).score(x).sum(0)) / (2 * h)
    psi = np.linalg.solve(0.5 * (H + H.T), S.T).T
    return np.column_stack([psi, -psi[:, 2] / th[2] ** 2])


def daily(psi, day):
    """Daily sums D (n_days, 5) of the hourly influences psi (n, 5); day (n,) integer day labels."""
    u, inv = np.unique(day, return_inverse=True)
    D = np.zeros((len(u), psi.shape[1]))
    np.add.at(D, inv, psi)
    return D, u


def fit_cells(x, t, cells):
    """Fit SkewT in each cell. x (T, Z) standardised errors, t (T,) timestamps, cells: list of (grouping, period,
    year, mask (T,)). Returns the fits DataFrame and daily influence sums {(grouping, period, year, zone): (D, days)}."""
    dayno = (t.normalize() - t[0].normalize()).days.to_numpy()
    rows, infl = [], {}
    for grouping, period, year, m in cells:
        for zi, z in enumerate(ZONES):
            xs = x[m, zi]
            par, ll = fit("skewt", xs)
            D, u = daily(influence(xs, par), dayno[m])
            infl[(grouping, period, year, z)] = (D, u)
            rows.append(dict(grouping=grouping, period=period, year=year, zone=z, **par, inv_nu=1 / par["nu"],
                             loglik=ll, n_hours=int(m.sum()), days=len(u),
                             se_g_sandwich=np.sqrt(((D[:, 3] - D[:, 3].mean()) ** 2).sum()),
                             se_inv_nu_sandwich=np.sqrt(((D[:, 4] - D[:, 4].mean()) ** 2).sum()),
                             skewness=SkewT(0, 1, par["nu"], par["g"]).skewness))
            print(grouping, period, year, z, f"nu {par['nu']:.2f} g {par['g']:+.4f}", flush=True)
    return pd.DataFrame(rows), infl


def boot_refit(xs, day, par, B, rng):
    """1-day bootstrap of the SkewT MLE: days of the cell (day (n,) labels) drawn with replacement, B refits by
    Nelder-Mead warm-started at the MLE par. Valid at the boundary 1/nu_L or 1/nu_R -> 0, where the sandwich se
    collapses. Returns the sd over replicates of (g, 1/nu)."""
    import scipy.optimize
    from experiments.families import nll
    u, inv = np.unique(day, return_inverse=True)
    rows = [np.flatnonzero(inv == k) for k in range(len(u))]
    # start inside the parameter space: at a boundary MLE (nu -> inf, |g| -> 2/nu) the likelihood is flat in log(nu - 2)
    # and a warm start there never moves, which would make the bootstrap sd ~0
    nu0 = min(par["nu"], NU_START_MAX)
    th0 = np.array([par["mu"], np.log(par["sigma"]), np.log(nu0 - 2), np.clip(par["g"], -1 / nu0, 1 / nu0)])
    out = np.empty((B, 2))
    for b in range(B):
        xb = xs[np.concatenate([rows[k] for k in rng.integers(0, len(u), len(u))])]
        th = scipy.optimize.minimize(lambda q: nll("skewt", q, xb), th0, method="Nelder-Mead",
                                     options={"xatol": 1e-5, "fatol": 1e-3, "maxiter": 4000}).x
        out[b] = th[3], 1 / (np.exp(th[2]) + 2)
    return out.std(0, ddof=1)


def _boot_zone(args):
    """Worker: bootstrap se (g, 1/nu) of every cell of one zone. args = (zi, x (T,), dayno (T,), cells, pars, B)."""
    zi, xz, dayno, masks, pars, B = args
    return [boot_refit(xz[m], dayno[m], par, B, np.random.default_rng([SEED, ci, zi]))
            for ci, (m, par) in enumerate(zip(masks, pars))]


def acf_tau(infl, t0, col):
    """Pooled ACF of the daily influences (column col) of the season x season-year fits, keyed by cell, and its
    tau_int with the centring correction. Returns (r corrected (kmax,), M, tau)."""
    keys = [k for k in infl if k[0] == "season"]
    all_days = np.array(sorted({int(d) for k in keys for d in infl[k][1]}))
    pos = {d: i for i, d in enumerate(all_days)}
    X = np.full((len(all_days), len(ZONES)), np.nan)
    key = np.full(len(all_days), -1)
    for ci, k in enumerate(sorted({k[:3] for k in keys})):
        for zi, z in enumerate(ZONES):
            D, u = infl[k + (z,)]
            ix = [pos[int(d)] for d in u]
            X[ix, zi] = D[:, col]
            key[ix] = ci
    days = t0.normalize() + pd.to_timedelta(all_days, unit="D")
    num, cnt = acf_sums(X, key, days)
    # mean days per (season cell, zone) over cells with a finite influence; edge cells (all-nan psi) are left out
    n = pd.DataFrame(np.isfinite(X)).groupby(key).sum().to_numpy()
    nbar = n[n > 0].mean()
    tau, M, r, _, _ = tau_int(acf_from_sums(num, cnt), nbar)
    return r, M, tau


def se_factor(r, M, n):
    """f(n) / (1 - f(n)/n), as params.acf_factor (1-day se centred on the cell's own mean)."""
    f = var_mean_factor(r[:M], n)
    return f / (1 - f / np.asarray(n, float))


def arrays(fits, grouping, col, se_col, years):
    """(U, Y, M) arrays of a fitted value and its se for one grouping (M = 1 for years, 4 for seasons)."""
    per = ["year"] if grouping == "year" else SEASONS
    f = fits[fits.grouping == grouping].set_index(["zone", "year", "period"]).sort_index()
    ix = pd.MultiIndex.from_product([ZONES, years, per])
    sh = (len(ZONES), len(years), len(per))
    return f[col].reindex(ix).to_numpy().reshape(sh), f[se_col].reindex(ix).to_numpy().reshape(sh)


def steps(fits, fam, n_boot, seed):
    """sigma_D of g and 1/nu per zone and pooled (and the median zone), per grouping. Returns a DataFrame."""
    rng = np.random.default_rng(seed)
    years = np.sort(fits.year.unique())
    F = fam[fam.family == "skewt"].set_index("zone")
    rows = []
    for grouping in fits.grouping.unique():
        for p, col, se_col in [("g", "g", "se_g"), ("inv_nu_jf", "inv_nu", "se_inv_nu")]:
            v, se = arrays(fits, grouping, col, se_col, years)
            q, c = step_terms(v, se)
            s2 = step_var(q, c)
            s2b, s2p, _ = step_boot(q, c, n_boot, rng)
            n = np.sum(np.isfinite(v), 1)
            yv = np.nanmean(np.nansum((v - np.nanmean(v, 1, keepdims=True)) ** 2, 1) / (n - 1), 1) - np.nanmean(se**2, (1, 2))
            se_cell = np.sqrt(np.nanmean(se**2))
            gbar = np.nanmean(arrays(fits, grouping, "g", "se_g", years)[0], (1, 2))

            def add(unit, s2_, s2r, yv_, nu0, g0):
                sig = np.sqrt(max(s2_, 0))
                s2_se = np.std(s2r, ddof=1)
                sep = bool(s2_ > 2 * s2_se)
                r = dict(grouping=grouping, parameter=p, unit=unit, s2=s2_, s2_se=s2_se, sigma=sig,
                         se=np.std(np.sqrt(np.maximum(s2r, 0)), ddof=1),
                         upper=np.sqrt(max(s2_ + 1.645 * s2_se, 0)), separable=sep, sigma_yr=np.sqrt(max(yv_, 0)),
                         se_cell=se_cell, skew_step=np.nan, nu0=nu0, g0=g0, n_pairs=len(years) - 1, seed=seed,
                         n_boot=n_boot)
                if p == "g" and np.isfinite(nu0):
                    step = sig if sep else r["upper"]
                    sk = [SkewT(0, 1, nu0, g0 + s).skewness for s in (-step, step)]
                    r["skew_step"] = (sk[1] - sk[0]) / 2
                rows.append(r)

            for u, z in enumerate(ZONES):
                add(z, s2[u], s2b[:, u], yv[u], F.loc[z, "nu"], gbar[u])
            nu_med, g_med = np.median(F.loc[ZONES, "nu"]), np.median(gbar)
            add("pooled", s2.mean(), s2p.mean(1), yv.mean(), nu_med, g_med)
            add("median", np.median(s2), np.median(s2p, 1), np.median(yv), nu_med, g_med)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--day-boot", type=int, default=200, help="1-day bootstrap refits per cell")
    ap.add_argument("--no-season", action="store_true", help="only season-year cells (no season x season-year fits)")
    args = ap.parse_args()
    df = load_errors()
    x, _ = standardised(df)
    t = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna().index
    yr = season_year(t)
    season = np.array([SEASON[m] for m in t.month])
    cells = [("year", "year", y, yr == y) for y in np.unique(yr)]
    if not args.no_season:
        cells += [("season", s, y, (yr == y) & (season == s)) for y in np.unique(yr) for s in SEASONS]
    fits, infl = fit_cells(x, t, cells)

    acfs = {}
    if not args.no_season:
        for name, col in [("g", 3), ("inv_nu", 4)]:
            acfs[name] = acf_tau(infl, t[0], col)
            print(name, "tau_int", round(acfs[name][2], 2), "M", acfs[name][1])
    # 1-day bootstrap with refits, one process per zone
    fits["se_g_iid"], fits["se_inv_nu_iid"] = np.nan, np.nan
    import concurrent.futures
    dayno = (t.normalize() - t[0].normalize()).days.to_numpy()
    masks = [c[3] for c in cells]
    jobs = []
    for zi, z in enumerate(ZONES):
        f = fits[fits.zone == z]
        pars = [dict(mu=r.mu, sigma=r.sigma, nu=r.nu, g=r.g) for r in f.itertuples()]
        jobs.append((zi, x[:, zi], dayno, masks, pars, args.day_boot))
    with concurrent.futures.ProcessPoolExecutor(len(ZONES)) as ex:
        res = list(ex.map(_boot_zone, jobs))
    for zi, z in enumerate(ZONES):
        idx = fits.index[fits.zone == z]
        fits.loc[idx, ["se_g_iid", "se_inv_nu_iid"]] = np.array(res[zi])
    for name in ("g", "inv_nu"):
        r, M, _ = acfs.get(name, (np.zeros(1), 0, 1.0))
        fac = np.sqrt(se_factor(r, M, fits.days.to_numpy()) if M else 1.0)
        fits[f"se_{name}"] = fits[f"se_{name}_iid"] * fac
        fits[f"se_{name}_sandwich_acf"] = fits[f"se_{name}_sandwich"] * fac
    fits.to_parquet(OUT / "skew_years.parquet")

    fam = pd.read_parquet(OUT / "fits_families.parquet")
    st = steps(fits, fam, args.boot, SEED)
    st.to_parquet(OUT / "skew_steps.parquet")

    # step_sizes.parquet: separable rows only (pooled decides for a parameter and grouping)
    ss = pd.read_parquet(OUT / "step_sizes.parquet")
    ss = ss[~ss.parameter.isin(["g", "inv_nu_jf"])]
    add = []
    for (grp, p), g in st.groupby(["grouping", "parameter"]):
        if g.set_index("unit").loc["pooled", "separable"]:
            add.append(g.assign(block="all")[[c for c in g.columns if c in ss.columns or c == "skew_step"]])
    if add:
        ss = pd.concat([ss] + add, ignore_index=True)
    ss.to_parquet(OUT / "step_sizes.parquet")

    # summary
    L = [HEADING, "",
         "Jones-Faddy skew-t (mu, sigma, nu, g) fitted by maximum likelihood to each zone's standardised errors "
         f"(as in the family section above), whole day, per season-year ({YEAR_SPAN}) and per season x season-year. g = 1/nu_R - 1/nu_L "
         "(g > 0: heavier tail on the actual-above-forecast side). se: 1-day bootstrap with refits "
         f"({args.day_boot} per cell, whole days resampled, seeds [{SEED}, cell, zone]) times sqrt(f(n)/(1 - f(n)/n)) "
         "from the day-to-day ACF of the daily influence sums (sandwich influence; pooled over zones and season cells, "
         "centring-corrected, Sokal window, as params). The sandwich se alone is not used: in cells at the "
         "boundary 1/nu_L or 1/nu_R -> 0 it collapses to ~0."]
    if acfs:
        L.append(f"tau_int of the daily influence: g {acfs['g'][2]:.2f} (M = {acfs['g'][1]} days), "
                 f"1/nu {acfs['inv_nu'][2]:.2f} (M = {acfs['inv_nu'][1]} days).")
    gap, vdist = edge_distances(fits.nu.to_numpy(), fits.g.to_numpy())
    edge = fits.assign(gap_edge=gap < BOUNDARY_GAP, var_edge=vdist < VARIANCE_GAP).groupby("grouping")
    L.append("Cells with nan sandwich influence, left out of the pooled ACF (bootstrap se only): "
             + "; ".join(f"{grp}: {e.gap_edge.sum()} at the gap edge 2/nu - |g| < {BOUNDARY_GAP:g}, "
                         f"{e.var_edge.sum()} at the variance edge 1/2 - 1/nu - |g|/2 < {VARIANCE_GAP:g} "
                         f"(of {len(e)})" for grp, e in edge) + ".")
    L += ["", "**g per zone and season-year** (± ACF-aware se; key = year of the March)", "",
          "| zone | " + " | ".join(str(y) for y in np.unique(yr)) + " | mean | rms se |", "|---|" + "---|" * (len(np.unique(yr)) + 2)]
    fy = fits[fits.grouping == "year"]
    for z in ZONES:
        f = fy[fy.zone == z].sort_values("year")
        L.append(f"| {z} | " + " | ".join(f"{a:+.3f} ± {b:.3f}" for a, b in zip(f.g, f.se_g)) +
                 f" | {f.g.mean():+.3f} | {np.sqrt((f.se_g ** 2).mean()):.3f} |")
    L += ["", "**sd of the one-year change sigma_D** (same zone and period, consecutive years, net of sampling noise). "
          f"se: {args.boot} resamples of year pairs and zones (seed {SEED}). 'not separable': sigma_D^2 < 2 se; "
          "bound = one-sided 95%. Skewness step: half the change in skewness over g_bar ± sigma_D (or the bound) at "
          "the zone's all-years nu (pooled / median rows: median nu and g_bar).", "",
          "| period | parameter | pooled sigma_D ± se | median zone | sigma_yr | se of one cell | skewness step |",
          "|---|---|---|---|---|---|---|"]
    S = st.set_index(["grouping", "parameter", "unit"])
    for grp in st.grouping.unique():
        for p in ("g", "inv_nu_jf"):
            r, m = S.loc[(grp, p, "pooled")], S.loc[(grp, p, "median")]
            est = (f"{r.sigma:.4f} ± {r.se:.4f}" if r.separable else
                   f"not separable: ≤ {r.upper:.4f} (estimate {r.sigma:.4f} ± {r.se:.4f})")
            L.append(f"| {grp} | {'g' if p == 'g' else '1/ν'} | {est} | {m.sigma:.4f} | {r.sigma_yr:.4f} | "
                     f"{r.se_cell:.4f} | {'' if p != 'g' else f'{r.skew_step:.3f}'} |")
    L += ["", "**Per zone, season-year, g**: sigma_D ± se (year pairs) or the 95% bound, and the skewness step.", "",
          "| zone | sigma_D(g) | sigma_yr | skewness step |", "|---|---|---|---|"]
    for z in ZONES:
        r = S.loc[("year", "g", z)]
        est = f"{r.sigma:.4f} ± {r.se:.4f}" if r.separable else f"≤ {r.upper:.4f}"
        L.append(f"| {z} | {est} | {r.sigma_yr:.4f} | {r.skew_step:.3f} |")
    L.append("")
    replace_section(HEADING, L)


if __name__ == "__main__":
    main()
