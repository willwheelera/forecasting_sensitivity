"""Paired runs over the per-bus error marginal family (NY or Texas2k, --case) with the Gaussian copula and everything else held fixed.

Arms (ARMS): skewt, jsu, nig = the tailfront fits (plain maximum likelihood, a = 0 rows of FITS) of the standardised raw
ISO forecast errors, summer 16-19, per zone (NYISO or ERCOT). Each arm keeps its fit's own mean and sd (standardised units,
near 0 and 1; no rescale to 0 / 1) and is scaled as the production model is: x_i = b_i sd_i + sd_i T_i(z_i), z ~ N(0, R)
(b, sd, R from build_model(case)). One raw standard-normal array per batch (default_rng(SeedSequence(seed, spawn_key=(j,))))
feeds every arm (common random numbers); only the quantile transform T differs. T is a cubic spline on a z grid of the
exact quantile function (tz_grid / ppf_z), checked against it in tests/test_family_paired.py.
Thresholds: per bus c = the 0.9 quantile of the capped theta0 prices of the ML centre run (--centre, default
results/<case>_nested/CENTRE_TAG/samples.parquet), the rule of experiments/nested.py, plus the fixed values of THRESH;
saved to thresholds.parquet (bus, side, c).
Errors are raw ISO forecast errors (actual - ISO forecast, MW); prices $/MWh; P dimensionless.
Per-sample output samples.parquet (sample, arm, lmp_<bus>, shed_mw, spill_mw) so thresholds can be re-sliced with `aggregate`.
Seed: CASES[case]["seed"] + SEED_OFFSET (pilot: that + 1000). Zone fits: experiments/zone_fits.py (results/tailfront_fits/zone_fits.parquet, nyiso and ercot).
"""

import argparse
import pathlib
import shutil
import resource
import time

import numpy as np
import pandas as pd
import scipy.interpolate
import scipy.special
import scipy.stats

from experiments import grid_cases as gc
from experiments.nug_paired import batches, paired_table
from lmpsens import dcopf, distributions as ld
from lmpsens.dcopf import DualFace
from experiments import nested as nest
from lmpsens import opfpool as opool

FITS = gc.ROOT / "results" / "tailfront_fits" / "zone_fits.parquet"  # experiments/zone_fits.py
ARMS = ("skewt", "jsu", "nig")  # paired differences are vs ARMS[0]
SEED_OFFSET = 30
OUT_DIR = dict(ny="ny_family_paired", texas2k="texas2k_family_paired")
# the four price buses per grid (user decision 12-07, notes/discussion_log.md): grid_cases CASES holds only the first two
BUSES = dict(ny=(1486, 1493, 651, 818), texas2k=(7293, 7049, 7337, 6320))
ZGRID = np.arange(-7.5, 7.5 + 1e-9, 0.02)  # z grid of the spline; max |z| over the run is asserted below 7.5
CENTRE_TAG = gc.CENTRE_TAG  # the ML centre run of experiments/nested.py (job queue chains A, B); shared with ny_bootstrap
# fixed threshold prices ($/MWh) besides c, in gaps of the theta0 price distribution (not on sub-cent clusters): per bus,
# upper and lower. c (the 0.9 quantile of the centre run) is prepended to "up" at run time (centre_c, thresholds). Until
# 12-09 the first "up" entry of 651, 818, 7293, 7049, 7337, 6320 was that quantile of the old theta0 samples (33.40, 22.80,
# 234.97, 38.29, 63.20, 39.70); it is now re-derived from the ML centre run instead of fixed.
THRESH = dict(ny={
    1486: dict(up=[32.40, 32.75, 33.80, 35.00, 37.50, 100.0], lo=[32.00, 31.80, 30.60, 30.00]),
    1493: dict(up=[31.70, 32.20, 33.00, 34.00, 40.00, 100.0], lo=[31.40, 30.90, 29.90, 29.00]),
    # buses 651, 818, 7337, 6320 (added 12-09): thresholds near the 0.1 / 0.99 quantiles of the capped skewt arm of a pilot run (n = 5000)
    651: dict(up=[36.50, 100.0], lo=[32.70]), 818: dict(up=[24.60], lo=[19.10, 17.20])},
    # texas2k (pilot n = 5000, seed 20262980): bus 7293 prices are near-continuous in 175-245, so there is no gap in the bulk;
    # thresholds sit in the gaps of the tails (shed events, P about 0.015, jump the price to 4500-10000); bus 7049 likewise
    texas2k={7293: dict(up=[300.0, 500.0, 1500.0, 3500.0], lo=[134.0, 45.0, 10.0]),
             7049: dict(up=[100.0, 500.0, 2000.0], lo=[]),
             7337: dict(up=[170.0, 1500.0, 3500.0], lo=[54.80, 22.0]), 6320: dict(up=[450.0, 1500.0, 3500.0], lo=[32.0, 29.2])})


centre_c = gc.centre_c


def thresholds(case, buses, c):
    """dict bus -> dict(up, lo) lists ($/MWh): c[i] (centre_c) first in up, then the fixed THRESH[case] values."""
    return {b: dict(up=[float(c_)] + list(THRESH[case].get(b, {}).get("up", [])), lo=list(THRESH[case].get(b, {}).get("lo", [])))
            for b, c_ in zip(buses, c)}


def thresholds_frame(thr):
    """Tidy DataFrame (bus, side, c) of a thresholds dict, and its inverse read_thresholds."""
    return pd.DataFrame([dict(bus=b, side=s, c=v) for b, d in thr.items() for s in ("up", "lo") for v in d[s]])


def read_thresholds(df):
    """dict bus -> dict(up, lo) from thresholds_frame output (row order kept)."""
    return {int(b): dict(up=g[g.side == "up"].c.tolist(), lo=g[g.side == "lo"].c.tolist()) for b, g in df.groupby("bus", sort=False)}


def fam_dist(fam, th):
    """Frozen distribution of the tailfront parametrisation (th (4,) unconstrained), see tailfront/tz.py dist()."""
    if fam == "skewt":
        return ld.SkewT(th[0], np.exp(th[1]), np.exp(th[2]) + 2, th[3])
    if fam == "t":  # Student-t (mean, sd, nu): the skew-t at g = 0; th (3,) or (4,), th[3] unused
        return ld.SkewT(th[0], np.exp(th[1]), np.exp(th[2]) + 2, 0.0)
    if fam == "jsu":
        return scipy.stats.johnsonsu(th[0], np.exp(th[1]), th[2], np.exp(th[3]))
    a = np.exp(th[0])
    return scipy.stats.norminvgauss(a, a * np.tanh(th[1]), th[2], np.exp(th[3]))


def fam_moments(fam, th):
    """(mean, sd) of the fitted marginal: SkewT is parametrised by them; jsu / nig from scipy."""
    if fam in ("skewt", "t"):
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
    if fam in ("skewt", "t"):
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
    """CubicSpline of the quantile transform T(z) = F^-1(Phi(z)) on zgrid, the fitted marginal with its own mean and sd."""
    return scipy.interpolate.CubicSpline(zgrid, ppf_z(fam, th, zgrid))


def load_fits(zones, dataset, fits=FITS):
    """dict fam -> (Z, 4) fitted th (plain ML rows of the dataset) in the order of zones (names)."""
    f = pd.read_parquet(fits)
    f = f[f.dataset == dataset]
    return {fam: f[f.fam == fam].set_index("zone").loc[list(zones), ["th0", "th1", "th2", "th3"]].to_numpy()
            for fam in ("skewt", "jsu", "nig")}


def zone_splines(fits):
    """dict fam -> list over zones of CubicSpline (T of the fitted marginal)."""
    return {fam: [tz_spline(fam, th) for th in ths] for fam, ths in fits.items()}


def transform(z, zone, splines):
    """Marginal values T (n, k) of normal scores z (n, k) with bus zone indices zone (k,): column i uses the
    spline of its zone, evaluated once per zone on all its columns."""
    out = np.empty_like(z)
    for j, sp in enumerate(splines):
        c = np.flatnonzero(zone == j)
        out[:, c] = sp(z[:, c])
    return out


def arm_errors(z, m, arm, splines):
    """Errors x (n, k) MW of arm from correlated normal scores z (n, k): x = b sd + sd T_i(z_i), T the fitted marginal of
    the bus's zone with the fit's own mean and sd (standardised units), so E x_i = b_i sd_i + sd_i mean_fit."""
    return m["b"] * m["sd"] + m["sd"] * transform(z, m["zone"], splines[arm])


def batch_normals(seed, j, n, k):
    """Raw standard normals (n, k) of batch j (same for every arm; depends on seed, batch index and size only)."""
    return np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(j,))).standard_normal((n, k))


def _solve_chunk_spill(task):
    """gc.solve_samples on one chunk with this process's monitored solver; returns lmp (m, L), shed (m,), spill (m,), st."""
    x, loaded, cols = task
    mon = opool._W["mon"]
    mon._model.reset()
    lmp, shed, st = opool.solve_samples(opool._W["net"], opool._W["pd"], loaded, x, cols, mon=mon)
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
    cols += [(shed > opool.SHED_TOL)[:, None], (spill > opool.SHED_TOL)[:, None]]
    return np.column_stack(cols).astype(float)


def aggregate(df, buses, thr, arms=ARMS, voll=np.inf):
    """df: samples.parquet (sample, arm, lmp_<bus>, raw solver LMP $/MWh, shed_mw, spill_mw); every price statistic uses
    min(lmp, voll) (lmpsens.dcopf.capped_lmp; voll = inf: raw). Returns (names, means (A, S), se (A, S), rows) with
    rows (a = 0, b, differences f_b - f_0 (S,), paired se (S,), unpaired se (S,)) for b = 1..A-1."""
    F = np.stack([stat_matrix(dcopf.capped_lmp(d[[f"lmp_{b}" for b in buses]].to_numpy(), voll), d.shed_mw.to_numpy(), d.spill_mw.to_numpy(), buses, thr)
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
    """(P, Z) T(z) of the exact fitted marginal at |z| > ZGRID[-1] (zt (P,)), ppf_z per zone."""
    return np.column_stack([ppf_z(arm, th, zt) for th in fits[arm]])


def exact_moments(arm, m, splines, fits, zg=np.linspace(-7.5, 7.5, 30001), ztail=20.0, dz=0.005):
    """(Z, 4) per zone (mean, sd, iqr, truncated E[U^2] mass) of the transform U(z) = T(z), z ~ N(0, 1), the
    transform actually sampled (spline on |z| <= 7.5). Moments by the rectangle rule against the normal density: on zg with
    the spline, plus the exact marginal on 7.5 < |z| <= ztail (rest < 1e-20 of E[U^2] for nuL > 2.5); the last column is
    the part of E[U^2] beyond |z| = 7.5 (the cut-off of the spline grid, never sampled). Exact because each z_i is exactly
    N(0, 1) whatever the copula; no sampling noise even when the 4th moment is infinite. iqr = U(0.6745) - U(-0.6745).
    Compare mean and sd with fam_moments of each fit."""
    q = scipy.stats.norm.ppf(0.75)
    w = scipy.stats.norm.pdf(zg) * (zg[1] - zg[0])
    zz = np.concatenate([zg, [-q, q]])
    u = np.column_stack([sp(zz) for sp in splines[arm]])
    ug, uq = u[:-2], u[-2:]
    zt = np.arange(zg[-1] + dz / 2, ztail, dz)
    wt = scipy.stats.norm.pdf(zt) * dz
    ut = np.concatenate([_tail_u(arm, m, splines, fits, -zt), _tail_u(arm, m, splines, fits, zt)])  # (2P, Z)
    wt2 = np.concatenate([wt, wt])
    mean = w @ ug + wt2 @ ut
    tail2 = wt2 @ ut**2
    return np.column_stack([mean, np.sqrt(w @ ug**2 + tail2 - mean**2), uq[1] - uq[0], tail2])


def arm_check(m, fits, splines, seed, n, batch):
    """Validation rows (arm, exact max |sd - sd_fit| over zones, max |mean - mean_fit| over zones, max truncated E[U^2]
    mass over zones, max |sample IQR ratio - 1|, max over buses of |mean - mu_fit| / se) per arm, mean_fit, sd_fit =
    fam_moments of each zone's fit and mu_fit = b sd + sd mean_fit. Regenerates the saved raw normals (no solves). The
    first three are exact (quadrature); the last two check the shared normals / copula (they are the same for every arm
    up to the transform): sample IQR of U at one bus per zone against its exact IQR (stable under infinite 4th moments),
    and the sample mean of x against mu_fit in units of sd * sd_fit / sqrt(n) (the sd of x)."""
    k = len(m["sd"])
    rep = zone_first_bus(m)
    chol = np.linalg.cholesky(m["R"])
    s1 = {a: np.zeros(k) for a in ARMS}
    U = {a: [] for a in ARMS}
    for j, (lo, m_b) in enumerate(batches(n, batch)):
        z = batch_normals(seed, j, m_b, k) @ chol.T
        for a in ARMS:
            x = arm_errors(z, m, a, splines)
            s1[a] += x.sum(0)
            U[a].append((x[:, rep] - (m["b"] * m["sd"])[rep]) / m["sd"][rep])
    rows = []
    for a in ARMS:
        fm = np.array([fam_moments(a, th) for th in fits[a]])  # (Z, 2) fitted mean, sd
        ex = exact_moments(a, m, splines, fits)
        u = np.concatenate(U[a])
        iqr = np.subtract(*np.quantile(u, [0.75, 0.25], axis=0))
        mu = m["b"] * m["sd"] + m["sd"] * fm[m["zone"], 0]
        zs = np.abs((s1[a] / n - mu) / (m["sd"] * fm[m["zone"], 1] / np.sqrt(n))).max()  # sd of x = sd * sd_fit
        rows.append((a, np.abs(ex[:, 1] - fm[:, 1]).max(), np.abs(ex[:, 0] - fm[:, 0]).max(), ex[:, 3].max(),
                     np.abs(iqr / ex[:, 2] - 1).max(), zs))
    return rows


def validation_lines(mom):
    """Markdown lines of the validation section from arm_check rows."""
    return ["## Validation: error moments per arm (exact, not sample sd)", "",
            "Exact mean and sd of the transform U(z) = T(z) per zone, z ~ N(0, 1), by quadrature (the spline on |z| <= 7.5 "
            "plus the exact marginal out to |z| = 20), against the fit's own mean and sd (standardised units), so the error "
            "reflects the spline and the cut-off. A sample sd is noise-dominated where the left tail index nuL <= 4 (4th moment "
            "infinite). 'E[U^2] beyond |z| = 7.5' is the part of E[U^2] in the never-sampled tail beyond the spline grid.", "",
            "| arm | max abs(sd - sd_fit) over zones | max abs(mean - mean_fit) over zones | max E[U^2] beyond abs(z) = 7.5 |", "|---|---|---|---|"] + \
           [f"| {a} | {d_:.1e} | {e_:.1e} | {t_:.1e} |" for a, d_, e_, t_, _, _ in mom] + \
           ["", "Sample checks of the shared normal draws and copula (the same for every arm up to the transform, so not a check "
            "of the arms): sample IQR of U at one bus per zone against its exact IQR, and the sample mean of x against "
            "b sd + sd mean_fit (se = sd * sd_fit / sqrt(n); a max over about k correlated buses, so it is expected near "
            "the max of k standard normals, about 3.5 for k = 1000).", "",
            "| arm | max abs(IQR ratio - 1) over zones | max over buses of abs(mean - b sd - sd mean_fit) / se |", "|---|---|---|"] + \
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


def carry_superseded(old, new):
    """(new with the superseded 'prod' arm rows and shape table of the old summary text kept verbatim, plus a note).
    The saved run's prod arm used the earlier pooled skew-t production shape, which build_model no longer returns and
    which the run did not record, so it cannot be recomputed; if old has no prod rows, new is returned unchanged."""
    i = old.find("## Validation")
    if i < 0 or "\n| prod |" not in old[i:]:
        return new
    k = old.index("## Tailfront", i)
    j = old.find("\n## ", k + 3)
    sec = old[i:j if j >= 0 else len(old)]
    rows = [r for r in sec.splitlines() if r.startswith("| prod |")]
    shape = sec[sec.index("| zone"):].strip()
    out, vi = [], 0
    for line in new.splitlines():
        if line.startswith("## Tailfront"):
            out += [line, "", "Kept from the earlier summary: the saved prod arm used the pooled skew-t shape (superseded; build_model now "
                    "returns the per-zone joint-ML shape, so nu_prod, g_prod here are not recomputed).", "", shape]
            break
        out.append(line)
        if line.startswith("| nig |"):  # last arm row of each of the two validation tables
            out.append(rows[vi]); vi += 1
    note = ("The prod rows are kept from the earlier summary (pooled skew-t shape, superseded; not recomputed, and the first table's "
            "prod row used the older definition: mean 0, sd 1).")
    return "\n".join(out).replace("\n\nSample checks", "\n\n" + note + "\n\nSample checks", 1) + "\n"


def cap_line(voll, recap_date):
    """Sentence for summary.md: the statistics use min(lmp, voll); samples.parquet holds the raw solver LMP."""
    return (f"Prices: every statistic below uses the capped price min(lmp, VOLL = {voll:g} $/MWh) (lmpsens.dcopf.capped_lmp); samples.parquet holds the "
            f"raw solver LMP." + (f" Statistics recomputed from the saved samples on {recap_date} (--recap, 0 new solves)." if recap_date else ""))


def recap(out, case, voll, suffix=""):
    """No solves: rewrite the 'Arm means' and 'Paired differences' sections of out/summary.md (and the cap line) from out/samples.parquet under the cap;
    adds the arm-pooled mean at each bus. Returns the table of arm-pooled means (name, mean, se)."""
    import datetime
    t = (out / "summary.md").read_text()
    f = out / f"summary{suffix}.md"  # suffix "" overwrites summary.md; "_cap1000" writes beside it
    df = pd.read_parquet(out / "samples.parquet")
    buses = list(BUSES[case])
    thr = read_thresholds(pd.read_parquet(out / "thresholds.parquet"))
    names, means, se, rows = aggregate(df, buses, thr, voll=voll)
    A = len(ARMS)
    # pooled over arms: the arms share the normals, so take the per-sample average over arms and its se, not 4n draws as if independent
    F = np.stack([stat_matrix(dcopf.capped_lmp(d[[f"lmp_{b}" for b in buses]].to_numpy(), voll), d.shed_mw.to_numpy(), d.spill_mw.to_numpy(), buses, thr)
                  for a in ARMS for d in [df[df.arm == a].sort_values("sample")]]).mean(0)  # (n, S): per-sample average over arms
    pooled = (F.mean(0), F.std(0, ddof=1) / np.sqrt(len(F)))
    i = t.index("\n## Arm means")
    head = t[:i]
    cl = cap_line(voll, datetime.date.today())
    k = head.find("Prices: every statistic")
    if k >= 0:
        j = head.index("\n", k)
        head = head[:k] + cl + head[j:]
    else:
        j = head.index("\nmax |z| over the run")
        head = head[:j] + "\n" + cl + "\n" + head[j:]
    L = ["", "## Arm means ± se", "", "| statistic | " + " | ".join(ARMS) + " | pooled over arms |", "|---|" + "---|" * (A + 1)]
    for s_, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(nest.fmt(means[a, s_], se[a, s_]) for a in range(A)) + f" | {nest.fmt(pooled[0][s_], pooled[1][s_])} |")
    L += ["", f"## Paired differences vs {ARMS[0]} ± paired se (unpaired se)", "",
          "| statistic | " + " | ".join(f"{ARMS[b]} − {ARMS[0]}" for _, b, *_ in rows) + " |", "|---|" + "---|" * len(rows)]
    for s_, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(f"{d[s_]:.3g} ± {p[s_]:.2g} ({u[s_]:.2g})" for _, _, d, p, u in rows) + " |")
    f.write_text(head + "\n".join(L) + "\n")
    return names, means, se, pooled


def save_part(d, j, lo, part, buses):
    """Write batch j (samples lo..lo+m_b) of (lmp (A, m_b, L) $/MWh raw, shed (A, m_b) MW, spill (A, m_b) MW) as d/part_<j>.parquet
    in the tidy layout of samples.parquet, so a killed run keeps its finished batches."""
    lmp, shed, spill = part
    A, m_b = shed.shape
    d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"arm": np.repeat(ARMS, m_b), "sample": np.tile(lo + np.arange(m_b), A),
                  **{f"lmp_{b}": lmp[:, :, i].reshape(-1) for i, b in enumerate(buses)},
                  "shed_mw": shed.reshape(-1), "spill_mw": spill.reshape(-1)}).to_parquet(d / f"part_{j:04d}.parquet", index=False)


def load_part(d, j, buses):
    """Inverse of save_part: batch j of d as (lmp (A, m_b, L), shed (A, m_b), spill (A, m_b)), arms in ARMS order."""
    df = pd.read_parquet(d / f"part_{j:04d}.parquet")
    A = len(ARMS)
    m_b = len(df) // A
    return (np.stack([df[f"lmp_{b}"].to_numpy().reshape(A, m_b) for b in buses], -1), df.shed_mw.to_numpy().reshape(A, m_b), df.spill_mw.to_numpy().reshape(A, m_b))


def main(args):
    CASE = args.case
    spec = gc.CASES[CASE]
    seed = (spec["seed"] + SEED_OFFSET) if args.seed is None else args.seed
    n = args.n
    scarcity, fast_start = getattr(args, "scarcity", "") or None, getattr(args, "fast_start_mw", None) or None
    sfx = gc.tagged("", scarcity, fast_start)
    args.tag = args.tag + (f"_{sfx}" if sfx else "")  # price-model suffix of the output dir
    if args.recap:
        _, net_, _ = gc.load_network(CASE, scarcity, fast_start)
        cap = args.cap if args.cap else net_.voll
        names, means, se, pooled = recap(gc.ROOT / "results" / (OUT_DIR[CASE] + args.tag), CASE, cap, f"_cap{cap:g}" if args.cap else "")
        for i, nm in enumerate(names):
            print(nm, nest.fmt(pooled[0][i], pooled[1][i]), [nest.fmt(means[a, i], se[a, i]) for a in range(len(ARMS))])
        return
    assert args.batch % opool.PLAIN_CHUNK == 0
    out = gc.ROOT / "results" / (OUT_DIR[CASE] + args.tag)
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = gc.load_network(CASE, scarcity, fast_start)
    m = gc.build_model(CASE, "skewt", c, zone_all)
    k = len(m["sd"])
    fits = load_fits(m["zones"], spec["dataset"])
    splines = zone_splines(fits)
    if args.check_only:  # rewrite the validation and shape sections of the saved summary; no solves
        f = out / "summary.md"
        t = f.read_text()
        assert read_header(t) == (n, args.batch, seed), (read_header(t), (n, args.batch, seed))
        mom = arm_check(m, fits, splines, seed, n, args.batch)
        new = "\n".join(validation_lines(mom) + ["", "## Tailfront skew-t vs production shape per zone", "",
                        zone_closeness(m, fits).to_markdown(index=False, floatfmt=".4g"), ""]) + "\n"
        f.write_text(splice_validation(t, carry_superseded(t, new)))
        print(new)
        return
    chol = np.linalg.cholesky(m["R"])
    buses = list(BUSES[CASE])
    centre = gc.ROOT / "results" / f"{CASE}_nested" / gc.centre_tag(scarcity, fast_start) if args.centre is None else pathlib.Path(args.centre)
    c_thr = centre_c(pd.read_parquet(centre / "samples.parquet"), buses, net.voll)
    thr = thresholds(CASE, buses, c_thr)
    thresholds_frame(thr).to_parquet(out / "thresholds.parquet", index=False)
    print("thresholds c (0.9 quantiles of the centre run):", dict(zip(buses, np.round(c_thr, 4))), flush=True)
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in buses])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", seed)
    pool = opool.make_pool(gc.pool_source(CASE, scarcity, fast_start), args.workers, pilot["lines"], not scarcity)  # DualFace needs the plain model
    if pool is None:
        opool._W.update(net=net, face=None if scarcity else DualFace(net), pd=c.pd, mon=mon, init=None)
    t0 = time.perf_counter()
    parts, tsum, nlp, nres, zmax, n_resumed = [], 0.0, 0, 0, 0.0, 0
    gc.check_resume_meta(out / "parts", dict(case=CASE, seed=seed, n=n, batch=args.batch, arms=list(ARMS)), args.resume)
    try:
        for j, (lo, m_b) in enumerate(batches(n, args.batch)):
            w = batch_normals(seed, j, m_b, k)
            z = w @ chol.T
            del w
            zmax = max(zmax, np.abs(z).max())
            assert zmax < ZGRID[-1], zmax
            if args.resume and (out / "parts" / f"part_{j:04d}.parquet").exists():  # saved by the killed run (batch j depends on seed and j only)
                parts.append(load_part(out / "parts", j, buses))
                n_resumed += 1
                continue
            X = []
            for a in ARMS:
                x = arm_errors(z, m, a, splines)
                X.append(x)
            del z
            X = np.concatenate(X)
            tasks = [(X[i:i + opool.PLAIN_CHUNK], m["loaded"], cols) for i in range(0, len(X), opool.PLAIN_CHUNK)]
            outs = list(pool.imap(_solve_chunk_spill, tasks) if pool is not None else map(_solve_chunk_spill, tasks))
            del X
            lmp, shed, spill = (np.concatenate([o[i] for o in outs]) for i in range(3))
            parts.append((lmp.reshape(len(ARMS), m_b, -1), shed.reshape(len(ARMS), m_b), spill.reshape(len(ARMS), m_b)))
            tsum += sum(o[3]["t"] for o in outs)
            nlp += sum(o[3]["lp"] for o in outs)
            nres += sum(o[3]["resolves"] for o in outs)
            save_part(out / "parts", j, lo, parts[-1], buses)
            el, nd = time.perf_counter() - t0, len(parts) - n_resumed  # batches solved in this process
            print(f"batch {j + 1}/{-(-n // args.batch)}: {len(ARMS) * (lo + m_b)} solves, {el:.0f} s, ETA {el * (len(batches(n, args.batch)) - len(parts)) / max(nd, 1):.0f} s", flush=True)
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
    shutil.rmtree(out / "parts", ignore_errors=True)

    names, means, se, rows = aggregate(df, buses, thr, voll=net.voll)
    mom = arm_check(m, fits, splines, seed, n, args.batch)
    close = zone_closeness(m, fits)
    L = [f"# {CASE.upper()} paired runs over the error marginal family (common random numbers)", "",
         f"n = {n} samples per arm, arms {ARMS}: tailfront fits (summer 16-19 standardised zone errors, plain ML), each with "
         f"its fit's own mean and sd: x = b sd + sd T(z). Gaussian copula R, bias b, sd of the production model "
         f"(build_model('{CASE}'), fixed). Thresholds c (first 'up' value per bus): 0.9 quantiles of the capped theta0 prices of "
         f"{centre.relative_to(gc.ROOT) if centre.is_relative_to(gc.ROOT) else centre}/samples.parquet, "
         + ", ".join(f"{b}: {v:.4f}" for b, v in zip(buses, c_thr)) + f" $/MWh (thresholds.parquet). Same raw normals per batch (batch {args.batch}; batch j: default_rng(SeedSequence({seed}, "
         f"spawn_key=(j,))), seed = CASES['{CASE}'] seed + {SEED_OFFSET}). Errors: raw ISO forecast error (MW); λ in $/MWh; "
         f"P dimensionless; ± is one se.", "",
         f"OPF solves: {A * n} ({nlp} LP solves incl. {nres} re-solves), OPF time {tsum:.0f} s (sum over chunks), solve wall time "
         f"{wall:.0f} s, workers {args.workers}, pilot seed {pilot['seed']}, peak memory {peak_kb / 1e6:.2f} GB (main process).", "",
         cap_line(net.voll, recap_date=None), "",
         f"max |z| over the run {zmax:.2f} (spline grid to {ZGRID[-1]}).", "",
         *validation_lines(mom), ""]
    L += ["## Tailfront skew-t vs production shape per zone", "", close.to_markdown(index=False, floatfmt=".4g"), "",
          "## Arm means ± se", "", "| statistic | " + " | ".join(ARMS) + " |", "|---|" + "---|" * A]
    for s, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(nest.fmt(means[a, s], se[a, s]) for a in range(A)) + " |")
    L += ["", f"## Paired differences vs {ARMS[0]} ± paired se (unpaired se)", "",
          "| statistic | " + " | ".join(f"{ARMS[b]} − {ARMS[0]}" for _, b, *_ in rows) + " |", "|---|" + "---|" * len(rows)]
    for s, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(f"{d[s]:.3g} ± {p[s]:.2g} ({u[s]:.2g})" for _, _, d, p, u in rows) + " |")
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[4:8]), flush=True)
    print(mom)
    print(f"{A * n} solves, solve wall {wall:.0f} s, peak {peak_kb / 1e6:.2f} GB")
    for i, b_ in enumerate(buses):
        p = lmp[0, :, i]
        print(b_, "skewt-arm price quantiles 0,.001,.01,.1,.5,.9,.99,.999,1:", np.round(np.quantile(p, [0, .001, .01, .1, .5, .9, .99, .999, 1]), 3))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=tuple(OUT_DIR), default="ny")
    ap.add_argument("--n", type=int, default=100_000)
    ap.add_argument("--batch", type=int, default=5_000)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--resume", action="store_true", help="reuse the batches of results/.../parts/ left by a killed run (the solve counts and times of summary.md then cover the batches solved now)")
    ap.add_argument("--recap", action="store_true", help="no solves: recompute the arm means and differences of summary.md from samples.parquet under the VOLL cap")
    ap.add_argument("--cap", type=float, default=None, help="with --recap: cap in $/MWh (default VOLL); writes summary_cap<c>.md beside summary.md")
    ap.add_argument("--check-only", action="store_true", help="recompute only the validation section of summary.md (no solves)")
    gc.add_price_model_args(ap)
    ap.add_argument("--tag", default="", help="suffix for the output dir")
    ap.add_argument("--centre", default=None, help="centre run dir with samples.parquet for the thresholds c (default "
                    "results/<case>_nested/" + CENTRE_TAG + ")")
    main(ap.parse_args())
