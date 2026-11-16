"""Does the choice of skewed family matter for the NYISO load-forecast errors? Maximum-likelihood fits of three
families to each zone's standardised hourly errors (whole day, all years pooled) and their Q-Q comparison.

Errors e = actual - forecast (MW) are standardised per (zone, season-year, 4-h block) by their mean and sd, as in
nyiso_params.std_quantiles (qq.parquet), then pooled over blocks and years: ~96 000 hours per zone. Each family
has a free location and scale:
  student  Student-t: x = loc + scale T, T ~ t(nu)                                   (loc, scale, nu)
  skewt    Jones-Faddy skew-t, lmpsens.distributions.SkewT, mean mu and sd sigma; 1/nu_L = 1/nu - g/2,
           1/nu_R = 1/nu + g/2 (g > 0: heavier right tail, i.e. actual load above forecast)  (mu, sigma, nu, g)
  shash    sinh-arcsinh (Jones & Pewsey 2009): x = xi + eta sinh((asinh(Z) + eps) / delta), Z ~ N(0, 1);
           delta < 1 heavier tails than Gaussian, eps > 0 right skew                 (xi, eta, eps, delta)
Hours within a day are correlated, so the log-likelihood and AIC are of the hourly values as if independent:
fine for ranking families, not for a significance level.

Empirical quantiles: Hazen order statistics ((i - 1/2)/n) at PROBS, logit-spaced out to the most extreme order
statistic. Their sampling se: a 7-day block bootstrap over days (B replicates, seed SEED), which keeps the
correlation within a week; the standardisation is not redone in each replicate.

Writes results/nyiso_params/:
  qq_families.parquet    per (zone, family, prob): empirical, fitted (quantile), se (bootstrap se of empirical)
  fits_families.parquet  per (zone, family): parameters, loglik, k (number of parameters), aic, skewness,
                         inv_nu_L, inv_nu_R (skewt only), n
and replaces its section at the end of summary.md (rerunning experiments/nyiso_params.py drops it; run this after).

Run:  uv run python experiments/nyiso_families.py [--boot 200]
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.optimize
import scipy.special
import scipy.stats

from experiments.nyiso_errors import SEASON, ZONES
from lmpsens.distributions import SkewT

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "nyiso_params"
SEED = 20261112
BLOCK_DAYS = 7
FAMILIES = ["student", "skewt", "shash"]
HEADING = "## Choice of skewed family (experiments/nyiso_families.py)"
TAIL_PROBS = [1e-4, 1e-3, 1e-2, 0.99, 0.999, 0.9999]


# --- sinh-arcsinh -------------------------------------------------------------------------------------------------

def shash_z(x, xi, eta, eps, delta):
    """Normal score z = sinh(delta asinh(y) - eps), y = (x - xi) / eta; x (n,) -> (z, y), each (n,)."""
    y = (x - xi) / eta
    return np.sinh(delta * np.arcsinh(y) - eps), y


def shash_logpdf(x, xi, eta, eps, delta):
    """log f(x) = log phi(z) + log(delta cosh(delta asinh(y) - eps)) - log(eta sqrt(1 + y^2)); (n,)."""
    z, y = shash_z(x, xi, eta, eps, delta)
    w = delta * np.arcsinh(y) - eps
    # log cosh w = |w| + log1p(exp(-2|w|)) - log 2, stable for large |w|
    logcosh = np.abs(w) + np.log1p(np.exp(-2 * np.abs(w))) - np.log(2)
    return -0.5 * z**2 - 0.5 * np.log(2 * np.pi) + np.log(delta) + logcosh - np.log(eta) - 0.5 * np.log1p(y**2)


def shash_cdf(x, xi, eta, eps, delta):
    """F(x) = Phi(z); (n,)."""
    return scipy.special.ndtr(shash_z(x, xi, eta, eps, delta)[0])


def shash_ppf(p, xi, eta, eps, delta):
    """x = xi + eta sinh((asinh(Phi^-1(p)) + eps) / delta); (m,)."""
    return xi + eta * np.sinh((np.arcsinh(scipy.special.ndtri(p)) + eps) / delta)


def shash_skewness(eps, delta, m=4001):
    """Skewness of the sinh-arcsinh, by quadrature over Z on a fine grid (moments exist for every delta > 0)."""
    z = np.linspace(-12, 12, m)
    w = scipy.stats.norm.pdf(z)
    w /= w.sum()
    x = np.sinh((np.arcsinh(z) + eps) / delta)
    mu = w @ x
    return (w @ (x - mu) ** 3) / (w @ (x - mu) ** 2) ** 1.5


# --- Jones-Faddy quantile -----------------------------------------------------------------------------------------

def skewt_ppf(p, mu, sigma, nu, g):
    """Quantiles of SkewT(mu, sigma, nu, g) at p (m,): B = I^-1_(a,b)(p), T = sqrt(a + b) (2B - 1) / (2 sqrt(B(1 - B))),
    x = mu + sigma (T - m) / s. The upper half goes through the complementary beta (1 - B ~ Beta(b, a)) for precision."""
    from lmpsens.distributions import _jf_ab, jf_moments
    a, b, _, _ = _jf_ab(nu, g)
    m, s, _, _ = jf_moments(a, b)
    p = np.asarray(p, float)
    lo = p < 0.5
    B = np.where(lo, scipy.special.betaincinv(a, b, np.where(lo, p, 0.5)), np.nan)
    C = np.where(lo, 1 - B, scipy.special.betaincinv(b, a, np.where(lo, 0.5, 1 - p)))   # C = 1 - B
    B = np.where(lo, B, 1 - C)
    t = np.sqrt(a + b) * (B - C) / (2 * np.sqrt(B * C))
    return mu + sigma * (t - m) / s


# --- data and fits ------------------------------------------------------------------------------------------------

def standardised(df):
    """Errors standardised per (zone, season-year, 4-h block), as in nyiso_params.std_quantiles.
    Returns x (T, Z) and the day index (T,) of each hour."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    h = w.index.hour.to_numpy() // 4
    cid = pd.factorize(pd.MultiIndex.from_arrays([[SEASON[m] for m in w.index.month], w.index.year]))[0]
    x = np.empty(w.shape)
    for zi in range(len(ZONES)):
        s = pd.Series(w.to_numpy()[:, zi])
        g = s.groupby([cid, h])
        x[:, zi] = ((s - g.transform("mean")) / g.transform("std", ddof=0)).to_numpy()
    day = pd.factorize(w.index.normalize())[0]
    return x, day


def nll(family, theta, x):
    """Negative log-likelihood of x (n,) under a family at unconstrained theta (4,) (3 for student):
    student (loc, log scale, log(nu - 2)); skewt (mu, log sigma, log(nu - 2), g); shash (xi, log eta, eps, log delta)."""
    if family == "student":
        return -scipy.stats.t.logpdf(x, np.exp(theta[2]) + 2, theta[0], np.exp(theta[1])).sum()
    if family == "skewt":
        nu, g = np.exp(theta[2]) + 2, theta[3]
        if np.abs(g) / 2 >= 1 / nu - 1e-6 or 1 / nu + np.abs(g) / 2 >= 0.5 - 1e-6:   # need nu_L, nu_R in (2, inf)
            return np.inf
        return -SkewT(theta[0], np.exp(theta[1]), nu, g).logpdf(x).sum()
    return -shash_logpdf(x, theta[0], np.exp(theta[1]), theta[2], np.exp(theta[3])).sum()


def fit(family, x):
    """Maximum likelihood: Nelder-Mead from moment-like starting points, polished by a second run.
    Returns (named parameters dict, loglik)."""
    start = {"student": [0, np.log(0.85), np.log(6)], "skewt": [0, 0, np.log(6), 0.0], "shash": [0, 0, 0, np.log(0.9)]}[family]
    th = np.array(start, float)
    for _ in range(3):
        r = scipy.optimize.minimize(lambda t: nll(family, t, x), th, method="Nelder-Mead",
                                    options={"xatol": 1e-7, "fatol": 1e-4, "maxiter": 20000, "maxfev": 20000})
        th = r.x
    if family == "student":
        par = {"loc": th[0], "scale": np.exp(th[1]), "nu": np.exp(th[2]) + 2}
    elif family == "skewt":
        par = {"mu": th[0], "sigma": np.exp(th[1]), "nu": np.exp(th[2]) + 2, "g": th[3]}
    else:
        par = {"xi": th[0], "eta": np.exp(th[1]), "eps": th[2], "delta": np.exp(th[3])}
    return par, -r.fun


def ppf(family, par, p):
    if family == "student":
        return par["loc"] + par["scale"] * scipy.stats.t.ppf(p, par["nu"])
    if family == "skewt":
        return skewt_ppf(p, par["mu"], par["sigma"], par["nu"], par["g"])
    return shash_ppf(p, par["xi"], par["eta"], par["eps"], par["delta"])


def skewness(family, par):
    if family == "student":
        return 0.0 if par["nu"] > 3 else np.nan
    if family == "skewt":
        return SkewT(par["mu"], par["sigma"], par["nu"], par["g"]).skewness
    return shash_skewness(par["eps"], par["delta"])


def block_bootstrap_quantiles(x, day, probs, B, rng):
    """se (Z, m) of the Hazen quantiles at probs (m,) of each column of x (T, Z), from B resamples of 7-day blocks."""
    blk = day // BLOCK_DAYS
    nb = blk.max() + 1
    idx = [np.flatnonzero(blk == k) for k in range(nb)]
    Q = np.empty((B, x.shape[1], len(probs)))
    for b in range(B):
        rows = np.concatenate([idx[k] for k in rng.integers(0, nb, nb)])
        Q[b] = np.quantile(x[rows], probs, axis=0, method="hazen").T
    return Q.std(0, ddof=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=200)
    args = ap.parse_args()
    df = pd.read_parquet(ROOT / "nyiso_errors" / "errors.parquet")
    x, day = standardised(df)
    T = len(x)
    # logit-spaced, from the most extreme order statistic (Hazen position 1/(2T)) to the median and back
    lmax = scipy.special.logit(1 - 0.5 / T)
    probs = scipy.special.expit(np.linspace(-lmax, lmax, 241))
    probs = np.unique(np.concatenate([probs, TAIL_PROBS]))
    emp = np.quantile(x, probs, axis=0, method="hazen").T                                   # (Z, m)
    se = block_bootstrap_quantiles(x, day, probs, args.boot, np.random.default_rng(SEED))  # (Z, m)

    fits, qq = [], []
    for zi, z in enumerate(ZONES):
        for fam in FAMILIES:
            par, ll = fit(fam, x[:, zi])
            k = len(par)
            row = {"zone": z, "family": fam, **par, "loglik": ll, "k": k, "aic": 2 * k - 2 * ll,
                   "skewness": skewness(fam, par), "n": T}
            if fam == "skewt":
                row["inv_nu_L"], row["inv_nu_R"] = 1 / par["nu"] - par["g"] / 2, 1 / par["nu"] + par["g"] / 2
            fits.append(row)
            qq.append(pd.DataFrame({"zone": z, "family": fam, "prob": probs, "empirical": emp[zi],
                                    "fitted": ppf(fam, par, probs), "se": se[zi]}))
            print(z, fam, {k_: round(v, 4) for k_, v in par.items()}, round(ll, 1))
    fits = pd.DataFrame(fits)
    qq = pd.concat(qq, ignore_index=True)
    fits.to_parquet(OUT / "fits_families.parquet")
    qq.to_parquet(OUT / "qq_families.parquet")

    # --- summary section --------------------------------------------------------------------------------------
    L = [HEADING, "",
         f"Each zone's hourly errors (actual - forecast), standardised per (season-year, 4-h block) as in qq.parquet, "
         f"pooled over blocks and years (n = {T} hours per zone, {day.max() + 1} days), fitted by maximum likelihood with "
         "free location and scale: Student-t (loc, scale, nu); Jones-Faddy skew-t (mean mu, sd sigma, nu, g; "
         "1/nu_L = 1/nu - g/2 is the lower tail, 1/nu_R = 1/nu + g/2 the upper tail, i.e. actual above forecast); "
         "sinh-arcsinh (xi, eta, eps, delta; x = xi + eta sinh((asinh Z + eps)/delta), delta < 1 heavier tails than "
         "Gaussian, eps > 0 right skew). Log-likelihoods treat the hours as independent; they are correlated within "
         "days, so the AIC differences rank the families but overstate the evidence.", "",
         "**Fitted parameters and implied skewness**", "",
         "| zone | t: nu | t: scale | skew-t: nu | skew-t: g | skew-t: 1/nu_L | skew-t: 1/nu_R | skew-t: skewness | "
         "shash: eps | shash: delta | shash: skewness |", "|---|" + "---|" * 10]
    F = fits.set_index(["zone", "family"])
    for z in ZONES:
        t_, s_, h_ = F.loc[(z, "student")], F.loc[(z, "skewt")], F.loc[(z, "shash")]
        L.append(f"| {z} | {t_.nu:.2f} | {t_.scale:.3f} | {s_.nu:.2f} | {s_.g:+.3f} | {s_.inv_nu_L:.3f} | {s_.inv_nu_R:.3f} | "
                 f"{s_.skewness:+.3f} | {h_.eps:+.3f} | {h_.delta:.3f} | {h_.skewness:+.3f} |")
    L += ["", "**Log-likelihood relative to the Student-t, and AIC difference to the best family** (lower AIC better; "
          "k = 3, 4, 4 parameters)", "",
          "| zone | Δloglik skew-t | Δloglik shash | ΔAIC t | ΔAIC skew-t | ΔAIC shash | best |", "|---|---|---|---|---|---|---|"]
    for z in ZONES:
        f = F.loc[z]
        a = f.aic - f.aic.min()
        L.append(f"| {z} | {f.loglik['skewt'] - f.loglik['student']:+.1f} | {f.loglik['shash'] - f.loglik['student']:+.1f} | "
                 f"{a['student']:.1f} | {a['skewt']:.1f} | {a['shash']:.1f} | {a.idxmin()} |")
    L += ["", f"**Tail quantiles**: empirical (± {BLOCK_DAYS}-day block-bootstrap se, {args.boot} replicates, seed {SEED}) "
          "and fitted minus empirical, in sd units. p = 0.001 and 0.999 are one hour in a thousand (about 3 sd).", "",
          "| zone | p | empirical | t − emp | skew-t − emp | shash − emp |", "|---|---|---|---|---|---|"]
    Q = qq.set_index(["zone", "family", "prob"])
    for z in ZONES:
        for p in TAIL_PROBS:
            pk = probs[np.argmin(np.abs(probs - p))]
            e = Q.loc[(z, "student", pk)]
            L.append(f"| {z} | {p:g} | {e.empirical:+.2f} ± {e.se:.2f} | " +
                     " | ".join(f"{Q.loc[(z, fam, pk)].fitted - e.empirical:+.2f}" for fam in FAMILIES) + " |")
    L.append("")

    path = OUT / "summary.md"
    text = path.read_text()
    if HEADING in text:
        text = text[:text.index(HEADING)].rstrip("\n") + "\n"
    path.write_text(text + "\n" + "\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
