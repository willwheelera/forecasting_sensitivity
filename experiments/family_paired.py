"""Paired runs over the per-bus error marginal family (NY or Texas2k, --case) with the Gaussian copula and everything else held fixed.

Arms (ARMS): skewt, jsu, nig = the tailfront fits (plain maximum likelihood, a = 0 rows of FITS) of the standardised raw
ISO forecast errors, summer 16-19, per zone (NYISO or ERCOT); and prod = the production skew-t theta0 marginals (grid_cases.build_model,
quantile method of case118_nested). Each tailfront marginal is standardised to mean 0, sd 1 (analytic mean / sd) and then
scaled as the production skew-t is: x_i = b_i sd_i + sd_i (T_i(z_i) - mean) / sd_fam, z ~ N(0, R) (b, sd, R from the model
build_model(case)). One raw standard-normal array per batch (default_rng(SeedSequence(seed, spawn_key=(j,)))) feeds every
arm (common random numbers); only the quantile transform T differs. T is a cubic spline on a z grid of the exact quantile
function (tz_grid / ppf_z), checked against it in tests/test_family_paired.py.
Errors are raw ISO forecast errors (actual - ISO forecast, MW); prices $/MWh; P dimensionless.
Per-sample output samples.parquet (sample, arm, lmp_<bus>, shed_mw, spill_mw) so thresholds can be re-sliced with `aggregate`.
Seed: CASES[case]["seed"] + SEED_OFFSET (pilot: that + 1000). Zone fits: experiments/zone_fits.py (results/tailfront_fits/zone_fits.parquet, nyiso and ercot).
"""

import argparse
import resource
import time

import numpy as np
import pandas as pd
import scipy.interpolate
import scipy.special
import scipy.stats

from experiments import case118_nested as cn
from experiments import grid_cases as gc
from experiments.nug_paired import batches, paired_table
from lmpsens import distributions as ld
from lmpsens.dcopf import DualFace

FITS = gc.ROOT / "results" / "tailfront_fits" / "zone_fits.parquet"  # experiments/zone_fits.py
ARMS = ("skewt", "jsu", "nig", "prod")  # paired differences are vs ARMS[0]
SEED_OFFSET = 30
OUT_DIR = dict(ny="ny_family_paired", texas2k="texas2k_family_paired")
ZGRID = np.arange(-7.5, 7.5 + 1e-9, 0.02)  # z grid of the spline; max |z| over the run is asserted below 7.5
# threshold prices ($/MWh) in gaps of the theta0 price distribution (not on sub-cent clusters): per bus, upper and lower
THRESH = dict(ny={
    1486: dict(up=[32.40, 32.75, 33.80, 35.00, 37.50, 100.0], lo=[32.00, 31.80, 30.60, 30.00]),
    1493: dict(up=[31.70, 32.20, 33.00, 34.00, 40.00, 100.0], lo=[31.40, 30.90, 29.90, 29.00])},
    # texas2k (pilot n = 5000, seed 20262980): bus 7293 prices are near-continuous in 175-245, so there is no gap in the bulk;
    # thresholds sit in the gaps of the tails (shed events, P about 0.015, jump the price to 4500-10000); bus 7049 likewise
    texas2k={7293: dict(up=[300.0, 500.0, 1500.0, 3500.0], lo=[134.0, 45.0, 10.0]),
             7049: dict(up=[100.0, 500.0, 2000.0], lo=[])})


def fam_dist(fam, th):
    """Frozen distribution of the tailfront parametrisation (th (4,) unconstrained), see tailfront/tz.py dist()."""
    if fam == "skewt":
        return ld.SkewT(th[0], np.exp(th[1]), np.exp(th[2]) + 2, th[3])
    if fam == "jsu":
        return scipy.stats.johnsonsu(th[0], np.exp(th[1]), th[2], np.exp(th[3]))
    a = np.exp(th[0])
    return scipy.stats.norminvgauss(a, a * np.tanh(th[1]), th[2], np.exp(th[3]))


def fam_moments(fam, th):
    """(mean, sd) of the fitted marginal: SkewT is parametrised by them; jsu / nig from scipy."""
    if fam == "skewt":
        return float(th[0]), float(np.exp(th[1]))
    m, v = fam_dist(fam, th).stats("mv")
    return float(m), float(np.sqrt(v))


def _skewt_ppf(d, p, lo=-1e7, hi=1e7, iters=200):
    """(P,) quantiles of ld.SkewT d at probabilities p (P,) by bisection on d.cdf (p in (0, 0.5] for full relative accuracy)."""
    a, b = np.full(len(p), lo), np.full(len(p), hi)
    for _ in range(iters):
        mid = 0.5 * (a + b)
        up = d.cdf(mid) < p
        a, b = np.where(up, mid, a), np.where(up, b, mid)
    return 0.5 * (a + b)


def ppf_z(fam, th, z):
    """(P,) T(z) = F^-1(Phi(z)) of the fitted marginal at normal scores z (P,); upper tail from the reflected
    distribution / isf, so that the probability Phi(-z) is never formed as 1 - small."""
    z = np.asarray(z, float)
    out = np.empty(z.shape)
    lo = z <= 0
    if fam == "skewt":
        d = fam_dist(fam, th)
        dr = ld.SkewT(-d.mu, d.sigma, d.nu, -d.g)  # reflection: T -> -T swaps nu_L and nu_R, i.e. g -> -g
        out[lo] = _skewt_ppf(d, scipy.special.ndtr(z[lo]))
        out[~lo] = -_skewt_ppf(dr, scipy.special.ndtr(-z[~lo]))
    else:
        d = fam_dist(fam, th)
        out[lo] = d.ppf(scipy.special.ndtr(z[lo]))
        out[~lo] = d.isf(scipy.special.ndtr(-z[~lo]))
    return out


def tz_spline(fam, th, zgrid=ZGRID):
    """CubicSpline of the standardised quantile transform (T(z) - mean) / sd on zgrid."""
    m, s = fam_moments(fam, th)
    return scipy.interpolate.CubicSpline(zgrid, (ppf_z(fam, th, zgrid) - m) / s)


def load_fits(zones, dataset, fits=FITS):
    """dict fam -> (Z, 4) fitted th (plain ML rows of the dataset) in the order of zones (names)."""
    f = pd.read_parquet(fits)
    f = f[f.dataset == dataset]
    return {fam: f[f.fam == fam].set_index("zone").loc[list(zones), ["th0", "th1", "th2", "th3"]].to_numpy()
            for fam in ("skewt", "jsu", "nig")}


def zone_splines(fits):
    """dict fam -> list over zones of CubicSpline (standardised T)."""
    return {fam: [tz_spline(fam, th) for th in ths] for fam, ths in fits.items()}


def transform(z, zone, splines):
    """Standardised marginal values (n, k) of normal scores z (n, k) with bus zone indices zone (k,): column i uses the
    spline of its zone, evaluated once per zone on all its columns."""
    out = np.empty_like(z)
    for j, sp in enumerate(splines):
        c = np.flatnonzero(zone == j)
        out[:, c] = sp(z[:, c])
    return out


def arm_errors(z, m, arm, splines, prod_tab):
    """Errors x (n, k) MW of arm from correlated normal scores z (n, k): b sd + sd U_i, U standardised (mean 0, sd 1);
    prod: the production table, x = b sd + sd (T - m) / st."""
    if arm == "prod":
        T = prod_tab.T(z)
        m_, st, _, _ = cn.jf_moments(prod_tab.a, prod_tab.b)
        U = (T - m_) / st
    else:
        U = transform(z, m["zone"], splines[arm])
    return m["b"] * m["sd"] + m["sd"] * U


def batch_normals(seed, j, n, k):
    """Raw standard normals (n, k) of batch j (same for every arm; depends on seed, batch index and size only)."""
    return np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(j,))).standard_normal((n, k))


def _solve_chunk_spill(task):
    """gc.solve_samples on one chunk with this process's monitored solver; returns lmp (m, L), shed (m,), spill (m,), st."""
    x, loaded, cols = task
    mon = gc._W["mon"]
    mon._model.reset()
    lmp, shed, st = gc.solve_samples(gc._W["net"], gc._W["pd"], loaded, x, cols, mon=mon)
    return lmp, shed, st["spill"], st


def stat_names(buses, thr):
    """Names of the columns of stat_matrix."""
    nm = []
    for b in buses:
        nm += [f"E[λ{b}]"]
        nm += [f"P(λ{b}>{c:g})" for c in thr.get(b, {}).get("up", [])] + [f"E[(λ{b}−{c:g})+]" for c in thr.get(b, {}).get("up", [])]
        nm += [f"P(λ{b}<{c:g})" for c in thr.get(b, {}).get("lo", [])] + [f"E[({c:g}−λ{b})+]" for c in thr.get(b, {}).get("lo", [])]
    return nm + ["P(shed)", "P(spill)"]


def stat_matrix(lmp, shed, spill, buses, thr):
    """(n, S) per-sample statistics of one arm: lmp (n, L) $/MWh with columns in buses order, shed / spill (n,) MW;
    per bus: lmp, 1{lmp > c}, (lmp - c)+ over thr[bus]['up'], 1{lmp < c}, (c - lmp)+ over thr[bus]['lo']; then
    1{shed > SHED_TOL}, 1{spill > SHED_TOL}."""
    cols = []
    for i, b in enumerate(buses):
        p = lmp[:, i]
        up, lo = np.asarray(thr.get(b, {}).get("up", []), float), np.asarray(thr.get(b, {}).get("lo", []), float)
        cols += [p[:, None], p[:, None] > up, np.maximum(p[:, None] - up, 0.0), p[:, None] < lo, np.maximum(lo - p[:, None], 0.0)]
    cols += [(shed > gc.SHED_TOL)[:, None], (spill > gc.SHED_TOL)[:, None]]
    return np.column_stack(cols).astype(float)


def aggregate(df, buses, thr, arms=ARMS):
    """df: samples.parquet (sample, arm, lmp_<bus>, shed_mw, spill_mw). Returns (names, means (A, S), se (A, S), rows) with
    rows (a = 0, b, differences f_b - f_0 (S,), paired se (S,), unpaired se (S,)) for b = 1..A-1."""
    F = np.stack([stat_matrix(d[[f"lmp_{b}" for b in buses]].to_numpy(), d.shed_mw.to_numpy(), d.spill_mw.to_numpy(), buses, thr)
                  for a in arms for d in [df[df.arm == a].sort_values("sample")]])
    means, rows = paired_table(F, [(b, 0) for b in range(1, len(arms))])
    return stat_names(buses, thr), means, F.std(1, ddof=1) / np.sqrt(F.shape[1]), rows


def zone_first_bus(m):
    """(Z,) index of the first bus of each zone (one representative bus per zone)."""
    return np.array([np.flatnonzero(m["zone"] == i)[0] for i in range(m["Z"])])


def zone_closeness(m, fits):
    """DataFrame per zone: tailfront skewt nu, g against the production per-zone nu, g (the shape used by build_model)."""
    first = zone_first_bus(m)
    th = fits["skewt"]
    nu_f, g_f, nu_p, g_p = np.exp(th[:, 2]) + 2, th[:, 3], m["nu"][first], m["g"][first]
    nl_f, nl_p = left_tail_index(nu_f, g_f), left_tail_index(nu_p, g_p)
    if min(nl_f.min(), nl_p.min()) <= 2:
        raise ValueError(f"left tail index <= 2 (infinite variance): fit {nl_f}, prod {nl_p}")
    return pd.DataFrame(dict(zone=m["zones"], nu_fit=nu_f, nu_prod=nu_p, g_fit=g_f, g_prod=g_p, mean_fit=th[:, 0],
                             sd_fit=np.exp(th[:, 1]), nuL_fit=nl_f, nuL_prod=nl_p,
                             **{"nuL_fit<=4 (4th moment infinite)": nl_f <= 4, "nuL_prod<=4": nl_p <= 4}))


def left_tail_index(nu, g):
    """Left tail index nu_L from the mean tail index nu and g = 1/nu_R - 1/nu_L, with 1/nu = (1/nu_L + 1/nu_R) / 2:
    1/nu_L = 1/nu - g/2 (arrays alike)."""
    return 1.0 / (1.0 / np.asarray(nu, float) - 0.5 * np.asarray(g, float))


def _tail_u(arm, m, splines, fits, zt):
    """(P, Z) U(z) of the exact standardised marginal at |z| > ZGRID[-1] (zt (P,)): (ppf_z - mean) / sd of the fitted
    marginal, or the production table at the zone shapes (exact beyond its grid)."""
    if arm == "prod":
        first = zone_first_bus(m)
        tab = cn.shape_table(m["nu"][first], m["g"][first])
        m_, st, _, _ = cn.jf_moments(tab.a, tab.b)
        return (tab.T(np.repeat(zt[:, None], m["Z"], 1)) - m_) / st
    return np.column_stack([(ppf_z(arm, th, zt) - fam_moments(arm, th)[0]) / fam_moments(arm, th)[1] for th in fits[arm]])


def exact_unit_moments(arm, m, splines, fits, zg=np.linspace(-7.5, 7.5, 30001), ztail=20.0, dz=0.005):
    """(Z, 4) per zone (mean, sd, iqr, truncated E[U^2] mass) of the standardised transform U(z), z ~ N(0, 1), the
    transform actually sampled (spline on |z| <= 7.5). Moments by the rectangle rule against the normal density: on zg with
    the spline, plus the exact marginal on 7.5 < |z| <= ztail (rest < 1e-20 of E[U^2] for nuL > 2.5); the last column is
    the part of E[U^2] beyond |z| = 7.5 (the cut-off of the spline grid, never sampled). Exact because each z_i is exactly
    N(0, 1) whatever the copula; no sampling noise even when the 4th moment is infinite. iqr = U(0.6745) - U(-0.6745).
    prod: the production table at the zone shapes, U = (T - m) / st."""
    q = scipy.stats.norm.ppf(0.75)
    w = scipy.stats.norm.pdf(zg) * (zg[1] - zg[0])
    zz = np.concatenate([zg, [-q, q]])
    if arm == "prod":
        u = _tail_u(arm, m, splines, fits, zz)
    else:
        u = np.column_stack([sp(zz) for sp in splines[arm]])
    ug, uq = u[:-2], u[-2:]
    zt = np.arange(zg[-1] + dz / 2, ztail, dz)
    wt = scipy.stats.norm.pdf(zt) * dz
    ut = np.concatenate([_tail_u(arm, m, splines, fits, -zt), _tail_u(arm, m, splines, fits, zt)])  # (2P, Z)
    wt2 = np.concatenate([wt, wt])
    mean = w @ ug + wt2 @ ut
    tail2 = wt2 @ ut**2
    return np.column_stack([mean, np.sqrt(w @ ug**2 + tail2 - mean**2), uq[1] - uq[0], tail2])


def arm_check(m, fits, splines, prod_tab, seed, n, batch):
    """Validation rows (arm, exact max |sd - 1| over zones, max |mean| over zones, max truncated E[U^2] mass over zones,
    max |sample IQR ratio - 1|, max over buses of |mean - b sd| / se) per arm. Regenerates the saved raw normals (no
    solves). The first three are exact (quadrature); the last two check the shared normals / copula (they are the same
    for every arm up to the transform): sample IQR of U at one bus per zone against its exact IQR (stable under infinite
    4th moments), and the sample mean of x against b sd in units of sd / sqrt(n)."""
    k, Z = len(m["sd"]), m["Z"]
    rep = zone_first_bus(m)
    chol = np.linalg.cholesky(m["R"])
    s1 = {a: np.zeros(k) for a in ARMS}
    U = {a: [] for a in ARMS}
    for j, (lo, m_b) in enumerate(batches(n, batch)):
        z = batch_normals(seed, j, m_b, k) @ chol.T
        for a in ARMS:
            x = arm_errors(z, m, a, splines, prod_tab)
            s1[a] += x.sum(0)
            U[a].append((x[:, rep] - (m["b"] * m["sd"])[rep]) / m["sd"][rep])
    rows = []
    for a in ARMS:
        ex = exact_unit_moments(a, m, splines, fits)
        u = np.concatenate(U[a])
        iqr = np.subtract(*np.quantile(u, [0.75, 0.25], axis=0))
        zs = np.abs((s1[a] / n - m["mu"]) / (m["sd"] / np.sqrt(n))).max()
        rows.append((a, np.abs(ex[:, 1] - 1).max(), np.abs(ex[:, 0]).max(), ex[:, 3].max(), np.abs(iqr / ex[:, 2] - 1).max(), zs))
    return rows


def validation_lines(mom):
    """Markdown lines of the validation section from arm_check rows."""
    return ["## Validation: error moments per arm (exact, not sample sd)", "",
            "Exact mean and sd of the standardised transform U(z) per zone, z ~ N(0, 1), by quadrature: the spline on |z| <= 7.5 "
            "plus the exact marginal out to |z| = 20, so the sd error reflects the standardisation, not the cut-off. A sample sd "
            "is noise-dominated where the left tail index nuL <= 4 (4th moment infinite). 'E[U^2] beyond |z| = 7.5' is the part "
            "of E[U^2] in the never-sampled tail beyond the spline grid.", "",
            "| arm | max abs(sd - 1) over zones | max abs(mean) over zones | max E[U^2] beyond abs(z) = 7.5 |", "|---|---|---|---|"] + \
           [f"| {a} | {d_:.1e} | {e_:.1e} | {t_:.1e} |" for a, d_, e_, t_, _, _ in mom] + \
           ["", "Sample checks of the shared normal draws and copula (the same for every arm up to the transform, so not a check "
            "of the arms): sample IQR of U at one bus per zone against its exact IQR, and the sample mean of x against b sd.", "",
            "| arm | max abs(IQR ratio - 1) over zones | max over buses of abs(mean - b sd) / se |", "|---|---|---|"] + \
           [f"| {a} | {r_:.3f} | {z_:.2f} |" for a, _, _, _, r_, z_ in mom]


def read_header(text):
    """(n, batch, seed) from a summary.md header written by main (for --check-only to assert it matches the arguments)."""
    import re
    return tuple(int(re.search(pat, text).group(1)) for pat in (r"n = (\d+) samples", r"batch (\d+);", r"SeedSequence\((\d+),"))


def splice_validation(text, new):
    """text with the section from '## Validation' to the end of the shape section ('## Tailfront...', up to the next '## '
    heading or the end) replaced by new; all other sections are kept."""
    i = text.index("## Validation")
    k = text.index("## Tailfront", i)
    j = text.find("\n## ", k + 3)
    return text[:i] + new + (text[j + 1:] if j >= 0 else "")


def main(args):
    CASE = args.case
    spec = gc.CASES[CASE]
    seed = (spec["seed"] + SEED_OFFSET) if args.seed is None else args.seed
    n = args.n
    assert args.batch % gc.PLAIN_CHUNK == 0
    out = gc.ROOT / "results" / (OUT_DIR[CASE] + args.tag)
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = gc.load_network(CASE)
    m = gc.build_model(CASE, "skewt", c, zone_all)
    k = len(m["sd"])
    fits = load_fits(m["zones"], spec["dataset"])
    splines = zone_splines(fits)
    prod_tab = cn.shape_table(m["nu"], m["g"])
    if args.check_only:  # rewrite the validation and shape sections of the saved summary; no solves
        f = out / "summary.md"
        t = f.read_text()
        assert read_header(t) == (n, args.batch, seed), (read_header(t), (n, args.batch, seed))
        mom = arm_check(m, fits, splines, prod_tab, seed, n, args.batch)
        new = "\n".join(validation_lines(mom) + ["", "## Tailfront skew-t vs production shape per zone", "",
                        zone_closeness(m, fits).to_markdown(index=False, floatfmt=".4g"), ""]) + "\n"
        f.write_text(splice_validation(t, new))
        print(new)
        return
    chol = np.linalg.cholesky(m["R"])
    buses = list(spec["buses"])
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in buses])
    mon, pilot = gc.start_solver(net, c.pd, m, "monitored", seed)
    pool = gc.make_pool(CASE, args.workers, pilot["lines"])
    if pool is None:
        gc._W.update(net=net, face=DualFace(net), pd=c.pd, mon=mon, init=None)
    t0 = time.perf_counter()
    parts, tsum, nlp, nres, zmax = [], 0.0, 0, 0, 0.0
    try:
        for j, (lo, m_b) in enumerate(batches(n, args.batch)):
            w = batch_normals(seed, j, m_b, k)
            z = w @ chol.T
            del w
            zmax = max(zmax, np.abs(z).max())
            assert zmax < ZGRID[-1], zmax
            X = []
            for a in ARMS:
                x = arm_errors(z, m, a, splines, prod_tab)
                X.append(x)
            del z
            X = np.concatenate(X)
            tasks = [(X[i:i + gc.PLAIN_CHUNK], m["loaded"], cols) for i in range(0, len(X), gc.PLAIN_CHUNK)]
            outs = list(pool.imap(_solve_chunk_spill, tasks) if pool is not None else map(_solve_chunk_spill, tasks))
            del X
            lmp, shed, spill = (np.concatenate([o[i] for o in outs]) for i in range(3))
            parts.append((lmp.reshape(len(ARMS), m_b, -1), shed.reshape(len(ARMS), m_b), spill.reshape(len(ARMS), m_b)))
            tsum += sum(o[3]["t"] for o in outs)
            nlp += sum(o[3]["lp"] for o in outs)
            nres += sum(o[3]["resolves"] for o in outs)
    finally:
        if pool is not None:
            pool.terminate()
    wall = time.perf_counter() - t0
    peak_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    lmp, shed, spill = (np.concatenate([p_[i] for p_ in parts], axis=1) for i in range(3))
    A = len(ARMS)
    df = pd.DataFrame({"arm": np.repeat(ARMS, n), "sample": np.tile(np.arange(n), A),
                       **{f"lmp_{b}": lmp[:, :, i].reshape(-1) for i, b in enumerate(buses)},
                       "shed_mw": shed.reshape(-1), "spill_mw": spill.reshape(-1)})
    df.to_parquet(out / "samples.parquet", index=False)

    thr = THRESH[CASE]
    names, means, se, rows = aggregate(df, buses, thr)
    mom = arm_check(m, fits, splines, prod_tab, seed, n, args.batch)
    close = zone_closeness(m, fits)
    L = [f"# {CASE.upper()} paired runs over the error marginal family (common random numbers)", "",
         f"n = {n} samples per arm, arms {ARMS}: skewt / jsu / nig = tailfront fits (summer 16-19 standardised zone errors, plain ML), "
         f"prod = production skew-t theta0 (grid quantile). Gaussian copula R, bias b, sd of the production model "
         f"(build_model('{CASE}'), fixed). Same raw normals per batch (batch {args.batch}; batch j: default_rng(SeedSequence({seed}, "
         f"spawn_key=(j,))), seed = CASES['{CASE}'] seed + {SEED_OFFSET}). Errors: raw ISO forecast error (MW); λ in $/MWh; "
         f"P dimensionless; ± is one se.", "",
         f"OPF solves: {A * n} ({nlp} LP solves incl. {nres} re-solves), OPF time {tsum:.0f} s (sum over chunks), solve wall time "
         f"{wall:.0f} s, workers {args.workers}, pilot seed {pilot['seed']}, peak memory {peak_kb / 1e6:.2f} GB (main process).", "",
         f"max |z| over the run {zmax:.2f} (spline grid to {ZGRID[-1]}).", "",
         *validation_lines(mom), ""]
    L += ["## Tailfront skew-t vs production shape per zone", "", close.to_markdown(index=False, floatfmt=".4g"), "",
          "## Arm means ± se", "", "| statistic | " + " | ".join(ARMS) + " |", "|---|" + "---|" * A]
    for s, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(gc.fmt(means[a, s], se[a, s]) for a in range(A)) + " |")
    L += ["", f"## Paired differences vs {ARMS[0]} ± paired se (unpaired se)", "",
          "| statistic | " + " | ".join(f"{ARMS[b]} − {ARMS[0]}" for _, b, *_ in rows) + " |", "|---|" + "---|" * len(rows)]
    for s, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(f"{d[s]:.3g} ± {p[s]:.2g} ({u[s]:.2g})" for _, _, d, p, u in rows) + " |")
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[4:8]), flush=True)
    print(mom)
    print(f"{A * n} solves, solve wall {wall:.0f} s, peak {peak_kb / 1e6:.2f} GB")
    for b_, p in zip(buses, (lmp[0, :, 0], lmp[0, :, 1])):
        print(b_, "skewt-arm price quantiles 0,.001,.01,.1,.5,.9,.99,.999,1:", np.round(np.quantile(p, [0, .001, .01, .1, .5, .9, .99, .999, 1]), 3))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=tuple(OUT_DIR), default="ny")
    ap.add_argument("--n", type=int, default=100_000)
    ap.add_argument("--batch", type=int, default=5_000)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--check-only", action="store_true", help="recompute only the validation section of summary.md (no solves)")
    ap.add_argument("--tag", default="", help="suffix for the output dir")
    main(ap.parse_args())
