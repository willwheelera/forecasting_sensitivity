"""Parametric forecast-error families with scores and CDF parameter gradients.

Each family exposes:
    sample(n, rng), logpdf(x), cdf(x)
    score(x)     -> (n, P) d/dtheta log p_theta(x)
    cdf_grad(x)  -> (n, P) d/dtheta F_theta(x)
with parameters ordered as in `param_names`.

The multivariate families also expose a latent map x = from_latent(w) from w ~ N(0, I_k),
smooth and invertible (to_latent), which `velocity` differentiates in theta at fixed w.
"""

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
from scipy import special, stats

# ---------------------------------------------------------------- stable log-gamma / digamma differences
# gammaln(x + h) - gammaln(x) and digamma(x + h) - digamma(x) cancel at large x (gammaln ~ x log x), which broke the
# t and Jones-Faddy densities' Gaussian limit (log-density error 0.02 at nu = 1e14). These keep only the small
# remainders, from the Stirling series at x >= _BIG (first omitted term < 1e-17) and directly below.

_LOG_SQRT_2PI = 0.5 * np.log(2 * np.pi)
_BIG = 20.0


def _log1pmx(y):
    """log(1 + y) - y elementwise (y > -1): Taylor series sum_{n=2}^{18} (-1)^(n+1) y^n / n for |y| < 0.1, direct
    otherwise."""
    y = np.asarray(y, float)
    small = np.abs(y) < 0.1
    ys = np.where(small, y, 0.0)
    p = np.zeros_like(ys)
    for n in range(18, 1, -1):  # Horner: y^2 (c_2 + y (c_3 + ...)), c_n = (-1)^(n+1) / n
        p = (-1) ** (n + 1) / n + ys * p
    yd = np.where(small, 0.0, y)
    return np.where(small, ys * ys * p, np.log1p(yd) - yd)


def _stirling_rem(x):
    """mu(x) = log G(x) - (x - 1/2) log x + x - log sqrt(2 pi) elementwise (x > 0): the series
    sum_n B_2n / (2n (2n - 1) x^(2n - 1)) for x >= _BIG, direct otherwise."""
    x = np.asarray(x, float)
    big = x >= _BIG
    r = 1 / np.where(big, x, _BIG)
    r2 = r * r
    ser = r * (1 / 12 + r2 * (-1 / 360 + r2 * (1 / 1260 + r2 * (-1 / 1680 + r2 / 1188))))
    xs = np.where(big, 1.0, x)
    return np.where(big, ser, special.gammaln(xs) - (xs - 0.5) * np.log(xs) + xs - _LOG_SQRT_2PI)


def _lgamma_shift(x, h):
    """R(x, h) = log G(x + h) - log G(x) - h log x elementwise (x, x + h > 0), to relative precision. With y = h / x:
    R = (x + h - 1/2) log1p(y) - h + mu(x + h) - mu(x), and (x + h - 1/2) log1p(y) - h = x (log1p(y) - y + y log1p(y))
    - log1p(y) / 2, whose terms are O(h^2 / x)."""
    x = np.asarray(x, float)
    y = h / x
    l = np.log1p(y)
    return x * (_log1pmx(y) + y * l) - 0.5 * l + _stirling_rem(x + h) - _stirling_rem(x)


def _digamma_shift(x, h):
    """psi(x + h) - psi(x) - h / x elementwise (x, x + h > 0), to relative precision. For x, x + h >= _BIG, from
    psi(x) ~ log x - 1/(2x) - sum_n B_2n / (2n x^2n): log1p(y) - y + h / (2 x (x + h))
    - sum_n B_2n / (2n) x^-2n expm1(-2n log1p(y)), y = h / x; direct otherwise."""
    x = np.asarray(x, float)
    big = np.minimum(x, x + h) >= _BIG
    safe = _BIG + abs(h)
    xb, xs = np.where(big, x, safe), np.where(big, safe, x)
    y = h / xb
    l = np.log1p(y)
    ser = _log1pmx(y) + h / (2 * xb * (xb + h))
    for n, B in enumerate((1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66), 1):
        ser = ser - B / (2 * n) * xb ** (-2.0 * n) * np.expm1(-2 * n * l)
    return np.where(big, ser, special.digamma(xs + h) - special.digamma(xs) - h / xs)


def t_logconst(nu):
    """log G((nu + 1)/2) - log G(nu/2) - log(nu pi)/2, the log normalising constant of the standard t_nu
    (elementwise), as -log sqrt(2 pi) + R(nu/2, 1/2): no cancellation, Gaussian constant to rounding as nu -> inf."""
    return _lgamma_shift(np.asarray(nu, float) / 2, 0.5) - _LOG_SQRT_2PI


@dataclass(frozen=True)
class Gaussian:
    mu: float
    sigma: float

    param_names = ("mu", "sigma")

    @property
    def params(self):
        return np.array([self.mu, self.sigma])

    def with_params(self, **kw):
        return replace(self, **kw)

    def sample(self, n, rng):
        return self.mu + self.sigma * rng.standard_normal(n)

    def logpdf(self, x):
        return stats.norm.logpdf(x, self.mu, self.sigma)

    def cdf(self, x):
        return stats.norm.cdf(x, self.mu, self.sigma)

    def score(self, x):
        z = (np.asarray(x) - self.mu) / self.sigma
        return np.column_stack([z / self.sigma, (z**2 - 1.0) / self.sigma])

    def cdf_grad(self, x):
        z = (np.asarray(x) - self.mu) / self.sigma
        phi = stats.norm.pdf(z)
        return np.column_stack([-phi / self.sigma, -phi * z / self.sigma])


@dataclass(frozen=True)
class StudentT:
    """Location-scale Student-t; `nu` controls tail heaviness."""

    mu: float
    sigma: float
    nu: float

    param_names = ("mu", "sigma", "nu")

    @property
    def params(self):
        return np.array([self.mu, self.sigma, self.nu])

    def with_params(self, **kw):
        return replace(self, **kw)

    def sample(self, n, rng):
        return self.mu + self.sigma * rng.standard_t(self.nu, n)

    def logpdf(self, x):
        return stats.t.logpdf(x, self.nu, self.mu, self.sigma)

    def cdf(self, x):
        return stats.t.cdf(x, self.nu, self.mu, self.sigma)

    def score(self, x):
        nu, s = self.nu, self.sigma
        z = (np.asarray(x) - self.mu) / s
        q = nu + z**2
        d_mu = (nu + 1) * z / (s * q)
        d_sigma = -1.0 / s + (nu + 1) * z**2 / (s * q)
        return np.column_stack([d_mu, d_sigma, _t_dnu_logpdf(z, nu)])

    def cdf_grad(self, x):
        nu, s = self.nu, self.sigma
        z = (np.asarray(x) - self.mu) / s
        pdf = stats.t.pdf(z, nu)
        # no closed form in nu; the CDF is smooth in nu so a central difference is accurate
        h = 1e-5 * nu
        d_nu = (stats.t.cdf(z, nu + h) - stats.t.cdf(z, nu - h)) / (2 * h)
        return np.column_stack([-pdf / s, -pdf * z / s, d_nu])


# ---------------------------------------------------------------- multivariate (k inputs)
# All families take the covariance itself, so families with the same `cov` share the
# marginal standard deviations sqrt(diag cov).
#
# Parameters enter as tangent directions: a tangent (a, C, eta) moves mu by a (k,), cov by C (k, k)
# and nu by eta. Each family's `scores(x, tangents)` returns log p (n,) and d log p along each
# tangent (n, P), and `velocities(x, tangents)` the velocity fields (n, P, k) of its latent map,
# d/d delta from_latent(w) at fixed w = to_latent(x). Both are closed form, except d/dnu of the
# Student-t and F CDFs: these are incomplete beta functions, whose derivative in a shape parameter
# has no closed form. A forward difference of the library's survival function is faster than
# quadrature of the closed-form d/dnu density and accurate to ~1.5e-7 relative (_dnu_sf).
#
# scipy evaluates these special functions per element at 150-900 ns each. With nu and k fixed they
# are 1-D, so from_latent and scores (the Monte Carlo hot path) read them from tables instead
# (_t_table, _f_table), at ~10-20 ns per element; logpdf, to_latent and velocities stay on scipy,
# since finite-difference checks in theta need them exact and smooth.

_N_TAB = 2**16  # table points
_T_SMAX = np.arcsinh(1e6)  # t tables cover |y| <= 1e6 (tail ~1e-24 for nu = 4), or where logsf underflows (large nu); log-tail formulas beyond


def _lerp(v, h, *tables):
    """Linear interpolation of each table (m,), sampled at 0, h, 2h, ..., at v >= 0 (any shape).
    Direct indexing on the uniform grid: ~5x faster than np.interp's binary search on a large table.
    Past the end it extrapolates the last interval; callers handle those points separately."""
    t = v / h
    i = np.minimum(t.astype(np.intp), len(tables[0]) - 2)
    f = t - i
    return [tb[i] + f * (tb[i + 1] - tb[i]) for tb in tables]


@lru_cache(maxsize=32)
def _t_table(nu):
    """t_nu marginal tables, each (_N_TAB,) on a uniform grid:
    in s = asinh a, a = |y| >= 0, step hs: the normal score Phi^-1(1 - P(Y > a)), log P(Y > a), and
    d/dnu log P(Y > a) (central difference, h = 1e-5 nu); and the inverse, s as a function of the
    normal score on 0 .. its value at the end of the s grid, step hz. Linear interpolation is
    accurate to ~1e-8: all are smooth, and the logs keep relative accuracy far in the tail, where
    the sf itself falls as a^-nu. Returns (hs, score, log sf, d/dnu log sf, hz, s of score)."""
    # end where logsf is still finite (it underflows to -inf for large nu); -600 is z ~ 34.5, safely above the sf
    # underflow (z ~ 37.5); callers' `far` branches use the log-tail formulas beyond
    coarse = np.linspace(0.0, _T_SMAX, 4096)
    smax = coarse[stats.t.logsf(np.sinh(coarse), nu) > -600][-1]
    s = np.linspace(0.0, smax, _N_TAB)
    a, h = np.sinh(s), 1e-5 * nu
    log_tail = stats.t.logsf(a, nu)
    zt = stats.norm.isf(np.exp(log_tail))
    zg = np.linspace(0.0, zt[-1], _N_TAB)
    dlog = (stats.t.logsf(a, nu + h) - stats.t.logsf(a, nu - h)) / (2 * h)
    return s[1], zt, log_tail, dlog, zg[1], np.interp(zg, zt, s)


def _t_logsf(y, nu):
    """Elementwise log P(T_nu > y), y > 0, finite where scipy's logsf underflows to -inf: there
    sf = f(y) R, R = int_0^inf (1 + (2yu + u^2) / (nu + y^2))^-(nu+1)/2 du (the density ratio), by 64-node
    Gauss-Laguerre in v = a u with a = (nu+1) y / (nu + y^2), the decay rate of the integrand."""
    out = np.asarray(stats.t.logsf(y, nu), float)
    bad = ~np.isfinite(out)
    if bad.any():
        yb = np.asarray(y, float)[bad]
        a = (nu + 1) * yb / (nu + yb**2)
        v, wt = np.polynomial.laguerre.laggauss(64)
        u = v[None, :] / a[:, None]
        h = np.exp(v[None, :] - 0.5 * (nu + 1) * np.log1p((2 * yb[:, None] * u + u**2) / (nu + yb[:, None] ** 2)))
        out[bad] = _t_logpdf(yb, nu) + np.log((h * wt).sum(1) / a)
    return out


def _t_marginal(y, nu, need_nu):
    """Elementwise for y (any shape): normal score z = Phi^-1(T_nu(y)), and (d/dnu T_nu(y)) / phi(z) if need_nu
    (else None), from _t_table, with log-tail formulas (_t_logsf, ndtri_exp) where |y| is beyond the table.
    The ratio is returned, not d/dnu T, because both underflow in the far tail while the ratio stays ~ 1/z."""
    hs, zt, log_tail, dlog, _, _ = _t_table(nu)
    sign, s = np.sign(y), np.arcsinh(np.abs(y))
    if need_nu:
        z, lt, dl = _lerp(s, hs, zt, log_tail, dlog)
        dT = -sign * np.exp(lt + 0.5 * z**2 + 0.5 * np.log(2 * np.pi)) * dl
    else:
        (z,), dT = _lerp(s, hs, zt), None
    z = sign * z
    far = s > hs * (_N_TAB - 1)
    if far.any():
        ya = np.abs(y[far])
        lt = _t_logsf(ya, nu)
        zf = -special.ndtri_exp(lt)
        z[far] = sign[far] * zf
        if need_nu:
            h = 1e-5 * nu  # d/dnu T = -sign exp(lt) d/dnu log sf
            dl = (_t_logsf(ya, nu + h) - _t_logsf(ya, nu - h)) / (2 * h)
            dT[far] = -sign[far] * np.exp(lt + 0.5 * zf**2 + 0.5 * np.log(2 * np.pi)) * dl
    return z, dT


def _t_from_score(z, nu):
    """Elementwise T_nu^-1(Phi(z)), from _t_table's inverse (log-tail inversion beyond it)."""
    _, _, _, _, hz, s_of_z = _t_table(nu)
    a = np.abs(z)
    y = np.sign(z) * np.sinh(_lerp(a, hz, s_of_z)[0])
    far = a > hz * (_N_TAB - 1)
    if far.any():
        y[far] = np.sign(z[far]) * _t_isf_log(special.log_ndtr(-a[far]), nu)
    return y


def _t_isf_log(lt, nu):
    """Elementwise y > 0 with log P(T_nu > y) = lt, by bisection in s = asinh y on [0, 350] (_t_logsf is
    decreasing in y; 80 halvings), so lt far below the sf underflow still inverts."""
    lo, hi = np.zeros_like(lt), np.full_like(lt, 350.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        up = _t_logsf(np.sinh(mid), nu) > lt
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    return np.sinh(0.5 * (lo + hi))


def _t_logpdf(y, nu):
    """Elementwise log density of the standard t_nu, closed form (stable constant, t_logconst)."""
    return t_logconst(nu) - 0.5 * (nu + 1) * np.log1p(y**2 / nu)


@lru_cache(maxsize=32)
def _f_table(k, nu):
    """Elliptical t radial map on a uniform grid of latent radii rho = |w| up to the chi_k
    1 - 1e-15 quantile: (step, log(R / rho) (_N_TAB,)), R^2 / k the F(k, nu) quantile matched to
    |w|^2 ~ chi^2_k (as MvStudentT.from_latent). log(R / rho) is smooth, ~rho^2 / (2 nu) far out,
    so linear interpolation is accurate to ~1e-9."""
    rho = np.linspace(0.0, stats.chi.isf(1e-15, k), _N_TAB)
    r = np.maximum(rho, 1e-3 * rho[1])  # R / rho has a finite limit at 0
    return rho[1], 0.5 * np.log(k * _f_matched(r**2, k, nu) / r**2)


def _f_matched(r2, k, nu):
    """(n,) F(k, nu) quantile at the chi^2_k CDF of r2, through whichever tail is smaller, by the
    inverse incomplete beta: k F / (k F + nu) ~ Beta(k/2, nu/2). scipy's f.isf is off by up to
    ~1e-4 relative below tail 1e-12; this inverts to machine precision."""
    lo, hi = stats.chi2.cdf(r2, k), stats.chi2.sf(r2, k)
    with np.errstate(divide="ignore", invalid="ignore"):
        b = special.betaincinv(k / 2, nu / 2, np.minimum(lo, 0.5))  # lower tail: b = k F / (k F + nu)
        c = special.betaincinv(nu / 2, k / 2, np.minimum(hi, 0.5))  # upper tail: c = 1 - b
        return np.where(lo < 0.5, nu * b / (k * (1 - b)), nu * (1 - c) / (k * c))


def _chol_tangent(L, C):
    """Derivative of the Cholesky factor L (L L^T = S) when S moves by C: L Phi(L^-1 C L^-T),
    Phi = lower triangle with the diagonal halved."""
    M = np.linalg.solve(L, np.linalg.solve(L, C).T).T
    return L @ (np.tril(M, -1) + 0.5 * np.diag(np.diag(M)))


def _t_dnu_logpdf(y, nu):
    """d/dnu log t_nu(y) for the standard Student-t density, elementwise. With w = y^2 / nu it is
    (psi((nu+1)/2) - psi(nu/2) - 1/nu) / 2 - (log1p(w) - w / (1 + w)) / 2 + w / (2 nu (1 + w)), each part kept to
    relative precision (log1p(w) - w/(1+w) = log1pmx(w) + w^2/(1+w)), so it is accurate where it is O(1/nu^2)."""
    w = y**2 / nu
    return (0.5 * _digamma_shift(nu / 2, 0.5) - 0.5 * (_log1pmx(w) + w * w / (1 + w))
            + 0.5 * w / (nu * (1 + w)))


def _dnu_sf(sf, y, nu, sf0=None):
    """d/dnu sf(y, nu), smooth in nu. Given sf0 = sf(y, nu): forward difference, h = 1e-7 nu, one
    extra evaluation, error ~1.5e-7 relative (for scores at many points). Otherwise central,
    h = 1e-5 nu, error ~4e-10 and smooth in y (for velocities, whose divergence the continuity
    test takes by differences)."""
    if sf0 is not None:
        h = 1e-7 * nu
        return (sf(y, nu + h) - sf0) / h
    h = 1e-5 * nu
    return (sf(y, nu + h) - sf(y, nu - h)) / (2 * h)


@dataclass(frozen=True)
class MvGaussian:
    mu: np.ndarray  # (k,)
    cov: np.ndarray  # (k, k)

    @property
    def n_uniform(self):
        """Uniforms needed per sample by `transform`."""
        return len(self.mu)

    def transform(self, u):
        """(n, k) uniforms -> (n, k) samples, x = mu + L Phi^-1(u) with L L^T = cov."""
        return self.mu + stats.norm.ppf(u) @ np.linalg.cholesky(self.cov).T

    def sample(self, n, rng):
        return self.transform(rng.uniform(size=(n, self.n_uniform)))

    def logpdf(self, x):
        return stats.multivariate_normal.logpdf(x, self.mu, self.cov)

    def from_latent(self, w):
        """(n, k) -> (n, k), x = mu + L w with L L^T = cov (Cholesky)."""
        return self.mu + w @ np.linalg.cholesky(self.cov).T

    def to_latent(self, x):
        return np.linalg.solve(np.linalg.cholesky(self.cov), (np.atleast_2d(x) - self.mu).T).T

    def scores(self, x, tangents):
        """log p (n,) and d log p along each tangent (a, C, eta) (n, P):
        a.S^-1 e - tr(S^-1 C)/2 + e.S^-1 C S^-1 e / 2, e = x - mu, S = cov (eta unused)."""
        e = np.atleast_2d(x) - self.mu
        Se = np.linalg.solve(self.cov, e.T).T
        out = np.column_stack([Se @ a - 0.5 * np.trace(np.linalg.solve(self.cov, C)) + 0.5 * np.einsum("ni,ij,nj->n", Se, C, Se)
                               for a, C, _ in tangents])
        return self.logpdf(x), out

    def velocities(self, x, tangents):
        """(n, P, k): a + dL L^-1 e, dL the Cholesky tangent of C."""
        L = np.linalg.cholesky(self.cov)
        w = np.linalg.solve(L, (np.atleast_2d(x) - self.mu).T).T
        return np.stack([a + w @ _chol_tangent(L, C).T for a, C, _ in tangents], axis=1)


@dataclass(frozen=True)
class MvStudentT:
    """Elliptical Student-t with covariance `cov` (needs nu > 2); its shape matrix is cov (nu-2)/nu."""

    mu: np.ndarray  # (k,)
    cov: np.ndarray  # (k, k)
    nu: float

    @property
    def n_uniform(self):
        return len(self.mu) + 1

    def transform(self, u):
        """(n, k+1) uniforms -> (n, k) samples, x = mu + L z sqrt((nu-2)/V), V ~ chi^2_nu from the last column."""
        z = stats.norm.ppf(u[:, :-1]) @ np.linalg.cholesky(self.cov).T
        v = stats.chi2.ppf(u[:, -1], self.nu)
        return self.mu + z * np.sqrt((self.nu - 2.0) / v)[:, None]

    def sample(self, n, rng):
        return self.transform(rng.uniform(size=(n, self.n_uniform)))

    def logpdf(self, x):
        shape = np.asarray(self.cov) * (self.nu - 2.0) / self.nu
        return stats.multivariate_t.logpdf(x, self.mu, shape, df=self.nu)

    def _shape_chol(self):
        return np.linalg.cholesky(np.asarray(self.cov) * (self.nu - 2.0) / self.nu)

    def from_latent(self, w):
        """(n, k) -> (n, k), x = mu + L_s (w/|w|) R, L_s L_s^T = shape.

        Radial quantile map: R^2/k ~ F(k, nu) is the law of the shape-whitened radius, so R is
        matched to |w|^2 ~ chi^2_k quantile by quantile (through whichever tail is smaller); R / |w|
        from _f_table, scipy beyond it.
        """
        w = np.atleast_2d(w)
        k = w.shape[1]
        h, log_ratio = _f_table(k, self.nu)
        rho = np.sqrt((w**2).sum(1))
        ratio = np.exp(_lerp(rho, h, log_ratio)[0])  # R / rho, from the table
        far = rho > h * (_N_TAB - 1)
        if far.any():
            r2 = rho[far] ** 2
            ratio[far] = np.sqrt(k * _f_matched(r2, k, self.nu) / r2)
        return self.mu + (w * ratio[:, None]) @ self._shape_chol().T

    def to_latent(self, x):
        y = np.linalg.solve(self._shape_chol(), (np.atleast_2d(x) - self.mu).T).T
        k = y.shape[1]
        f = (y**2).sum(1) / k
        lo, hi = stats.f.cdf(f, k, self.nu), stats.f.sf(f, k, self.nu)
        r2 = np.where(lo < 0.5, stats.chi2.ppf(lo, k), stats.chi2.isf(hi, k))
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(f[:, None] > 0, y * np.sqrt(r2 / (k * f))[:, None], 0.0)

    def _shape_tangent(self, C, eta):
        """d shape for a tangent: shape = cov (nu - 2) / nu."""
        return C * (self.nu - 2.0) / self.nu + np.asarray(self.cov) * 2.0 * eta / self.nu**2

    def scores(self, x, tangents):
        """log p (n,) and d log p along each tangent (n, P), with S = shape, q = e.S^-1 e:
        log p = const(nu) - log|S|/2 - (nu + k)/2 log(1 + q/nu)."""
        nu, e = self.nu, np.atleast_2d(x) - self.mu
        k = e.shape[1]
        S = np.asarray(self.cov) * (nu - 2.0) / nu
        Se = np.linalg.solve(S, e.T).T
        q = (e * Se).sum(1)
        dconst = 0.5 * _digamma_shift(nu / 2, k / 2)  # (psi((nu+k)/2) - psi(nu/2) - k/nu) / 2
        out = []
        for a, C, eta in tangents:
            dS = self._shape_tangent(C, eta)
            dq = -2 * Se @ a - np.einsum("ni,ij,nj->n", Se, dS, Se)
            out.append(eta * dconst - 0.5 * np.trace(np.linalg.solve(S, dS)) - 0.5 * eta * np.log1p(q / nu)
                       - 0.5 * (nu + k) * (dq / nu - q * eta / nu**2) / (1 + q / nu))
        return self.logpdf(x), np.column_stack(out)

    def velocities(self, x, tangents):
        """(n, P, k): a + dL_S L_S^-1 e + e df / (2 f), f = q / k the F(k, nu) quantile matched to
        |w|^2, so at fixed w df = -eta d_nu F_cdf(f) / pdf_F(f)."""
        nu, e = self.nu, np.atleast_2d(x) - self.mu
        k = e.shape[1]
        L = self._shape_chol()
        y = np.linalg.solve(L, e.T).T
        f = (y**2).sum(1) / k
        with np.errstate(divide="ignore", invalid="ignore"):
            g = _dnu_sf(lambda v, n_: stats.f.sf(v, k, n_), f, nu)  # d/dnu P(F > f)
            half_rate = np.where(f > 0, g / (2 * f * stats.f.pdf(f, k, nu)), 0.0)  # (df/dnu) / (2 f)
        return np.stack([a + y @ _chol_tangent(L, self._shape_tangent(C, eta)).T + e * (eta * half_rate)[:, None]
                         for a, C, eta in tangents], axis=1)


@dataclass(frozen=True)
class GaussianCopulaT:
    """Student-t marginals joined by a Gaussian copula.

    Marginal i is a t with nu degrees of freedom scaled to standard deviation
    sqrt(cov_ii) (needs nu > 2). The copula correlation R = cov / (s s^T), s = sqrt(diag cov),
    is the correlation of the normal scores z_i = Phi^-1(F_i(x_i)); the errors' own
    correlation is slightly smaller. With R = I the errors are independent t.
    """

    mu: np.ndarray  # (k,)
    cov: np.ndarray  # (k, k)
    nu: float

    @property
    def n_uniform(self):
        return len(self.mu)

    def _scales(self):
        """(k,) marginal std, (k,) t scale, (k, k) copula correlation."""
        std = np.sqrt(np.diag(self.cov))
        return std, std * np.sqrt((self.nu - 2.0) / self.nu), np.asarray(self.cov) / np.outer(std, std)

    def transform(self, u):
        """(n, k) uniforms -> (n, k) samples, x_i = mu_i + scale_i T_nu^-1(Phi(z_i)), z = L Phi^-1(u), L L^T = R."""
        _, scale, corr = self._scales()
        z = stats.norm.ppf(u) @ np.linalg.cholesky(corr).T
        # through the lower tail on both sides, so large |z| keeps full precision
        y = -np.sign(z) * stats.t.ppf(stats.norm.cdf(-np.abs(z)), self.nu)
        return self.mu + scale * y

    def sample(self, n, rng):
        return self.transform(rng.uniform(size=(n, self.n_uniform)))

    def logpdf(self, x):
        """(n, k) -> (n,), log c_R(z) + sum_i log f_i(x_i), with copula density c_R(z) = phi_R(z) / prod phi(z_i)."""
        _, scale, corr = self._scales()
        y = (np.atleast_2d(x) - self.mu) / scale
        z = -np.sign(y) * stats.norm.ppf(stats.t.cdf(-np.abs(y), self.nu))
        log_c = stats.multivariate_normal.logpdf(z, np.zeros(len(self.mu)), corr) - stats.norm.logpdf(z).sum(-1)
        return log_c + (stats.t.logpdf(y, self.nu) - np.log(scale)).sum(-1)

    def from_latent(self, w):
        """(n, k) -> (n, k), x_i = mu_i + scale_i T_nu^-1(Phi(z_i)), z = L w, L L^T = R."""
        _, scale, corr = self._scales()
        z = np.atleast_2d(w) @ np.linalg.cholesky(corr).T
        return self.mu + scale * _t_from_score(z, self.nu)

    def to_latent(self, x):
        _, scale, corr = self._scales()
        y = (np.atleast_2d(x) - self.mu) / scale
        z = -np.sign(y) * stats.norm.ppf(stats.t.cdf(-np.abs(y), self.nu))
        return np.linalg.solve(np.linalg.cholesky(corr), z.T).T

    def _common(self, x, need_nu, exact=False):
        """Pieces shared by scores and velocities: marginal t value y, normal score z, their log
        densities, and (d/dnu T_nu(y)) / phi(z) if needed: from tables (_t_marginal), or with exact=True from
        scipy with a central difference (_dnu_sf), smooth in y for the velocities' divergence test."""
        std, scale, corr = self._scales()
        y = (np.atleast_2d(x) - self.mu) / scale
        if exact:
            tail = stats.t.sf(np.abs(y), self.nu)  # P(Y > |y|), through the tail for precision
            z = -np.sign(y) * stats.norm.ppf(tail)
            # d/dnu T_nu(y) = -sign(y) d/dnu P(Y > |y|), divided by phi(z) to match _t_marginal
            dT = -np.sign(y) * _dnu_sf(stats.t.sf, np.abs(y), self.nu) * np.exp(0.5 * z**2 + 0.5 * np.log(2 * np.pi)) if need_nu else None
        else:
            z, dT = _t_marginal(y, self.nu, need_nu)
        logt, logphi = _t_logpdf(y, self.nu), -0.5 * z**2 - 0.5 * np.log(2 * np.pi)
        return std, scale, corr, y, z, logt, logphi, dT

    def _tangent_parts(self, std, C, eta):
        """d log std, d log scale (k,), d corr (k, k) for a tangent: scale = std sqrt((nu-2)/nu), corr = cov / (std std^T)."""
        dls = np.diag(C) / (2 * std**2)
        corr = np.asarray(self.cov) / np.outer(std, std)
        return dls, dls + eta / (self.nu * (self.nu - 2)), C / np.outer(std, std) - corr * (dls[:, None] + dls[None, :])

    def scores(self, x, tangents):
        """log p (n,) and d log p along each tangent (n, P), from
        log p = log phi_R(z) - sum log phi(z_i) + sum (log t_nu(y_i) - log scale_i), z_i = Phi^-1(T_nu(y_i))."""
        need_nu = any(eta != 0 for *_, eta in tangents)
        std, scale, corr, y, z, logt, logphi, dT = self._common(x, need_nu)
        nu = self.nu
        Rz = np.linalg.solve(corr, z.T).T
        log_phi_R = -0.5 * (z * Rz).sum(1) - 0.5 * np.linalg.slogdet(2 * np.pi * corr)[1]
        logp = log_phi_R - logphi.sum(-1) + (logt - np.log(scale)).sum(-1)
        # all tangents at once: dy = -A - y Dl (P, k each), dz = (t(y) / phi(z)) dy + eta dT / phi(z), and
        # d log p = -tr(R^-1 dR) / 2 - sum Dl + Rz.dR.Rz / 2 + sum_i c_i dy_i + eta sum_i b_i with
        # c = (z - Rz) t(y) / phi(z) - (nu + 1) y / (nu + y^2), b = (z - Rz) dT / phi(z) + d_nu log t_nu(y)
        parts = [self._tangent_parts(std, C, eta) for _, C, eta in tangents]
        A = np.array([a for a, _, _ in tangents], dtype=float) / scale
        Dl, dR = np.array([q[1] for q in parts]), np.array([q[2] for q in parts])
        c = (z - Rz) * np.exp(logt - logphi) - (nu + 1) * y / (nu + y**2)
        out = (-0.5 * np.trace(np.linalg.solve(corr, dR), axis1=1, axis2=2) - Dl.sum(1)
               + 0.5 * (Rz[:, :, None] * Rz[:, None, :]).reshape(len(z), -1) @ dR.reshape(len(dR), -1).T
               - c @ A.T - (c * y) @ Dl.T)
        if need_nu:
            eta = np.array([e for *_, e in tangents], dtype=float)
            out += np.outer(((z - Rz) * dT + _t_dnu_logpdf(y, nu)).sum(1), eta)
        return logp, out

    def velocities(self, x, tangents):
        """(n, P, k) for x_i = mu_i + scale_i g(z_i), g = T_nu^-1 o Phi, z = L_R w at fixed w:
        a + scale (d log scale y + g'(z) dL_R L_R^-1 z + eta d_nu g), g' = phi(z) / t(y), d_nu g = -d_nu T(y) / t(y)."""
        need_nu = any(eta != 0 for *_, eta in tangents)
        std, scale, corr, y, z, logt, logphi, dT = self._common(x, need_nu, exact=True)
        L = np.linalg.cholesky(corr)
        w = np.linalg.solve(L, z.T).T
        out = []
        for a, C, eta in tangents:
            _, dlsc, dR = self._tangent_parts(std, C, eta)
            dz = w @ _chol_tangent(L, dR).T
            dg = np.exp(logphi - logt) * dz - (eta * dT * np.exp(logphi - logt) if eta else 0.0)
            out.append(a + scale * (dlsc * y + dg))
        return np.stack(out, axis=1)


# ---------------------------------------------------------------- Jones-Faddy skew-t
# Jones & Faddy (2003), doi:10.1111/1467-9868.00378. With c = a + b and r = sqrt(c + t^2),
#   f(t; a, b) = (1 + t/r)^(a + 1/2) (1 - t/r)^(b + 1/2) / (2^(c-1) B(a, b) sqrt(c)),
# and B = (1 + t/r) / 2 ~ Beta(a, b), so F(t) = I_B(a, b) and t = sqrt(c) (2B - 1) / (2 sqrt(B (1 - B))).
# The left tail falls as |t|^-(2a+1) and the right as t^-(2b+1): nu_L = 2a, nu_R = 2b. a = b = nu/2 is t_nu.
#
# Parameters (nu, g): tail weights 1/nu_L = 1/nu - g/2 and 1/nu_R = 1/nu + g/2, so 1/nu is their mean
# and g = 1/nu_R - 1/nu_L their difference (g > 0: heavier right tail, right skew). Tail weight 1/nu is the
# coordinate already used for the t, and a tangent in nu at fixed g moves both tails equally, so at g = 0
# it is exactly the Student-t's nu tangent. Needs 1/nu_L, 1/nu_R in (0, 1/2) for a finite variance.
# As for the t, the error is standardised: x = mu + sd (T - m) / s, m and s the mean and sd of T.
#
# Moments: with q = sqrt(B / (1 - B)), T = sqrt(c) (q - 1/q) / 2 and E q^k = G(a + k/2) G(b - k/2) / (G(a) G(b)).
# d/da and d/db of the CDF are derivatives of the incomplete beta in its shape parameters, with no
# closed form; as for the t (_dnu_sf) they are central differences of the smooth, tail-stable CDF.


def _jf_ab(nu, g):
    """a, b and their derivatives (da/dnu, da/dg), (db/dnu, db/dg), elementwise. Raises ValueError unless both
    tail weights 1/nu -+ g/2 are positive (|g| < 2/nu), i.e. a, b > 0 so the density exists. Shapes with a or b <= 1
    pass but have infinite variance, so jf_moments (and SkewT, which standardises by it) give nan there."""
    uL, uR = 1 / nu - g / 2, 1 / nu + g / 2
    if not np.all((uL > 0) & (uR > 0)):  # also catches nan
        raise ValueError(f"Jones-Faddy shape needs |g| < 2/nu (positive tail weights); got nu = {nu}, g = {g}")
    a, b = 0.5 / uL, 0.5 / uR
    # da = -2 a^2 duL, duL = -dnu / nu^2 - dg / 2
    return a, b, (2 * a**2 / nu**2, a**2), (2 * b**2 / nu**2, -(b**2))


def _jf_rpm(t, c):
    """r + t and r - t, r = sqrt(c + t^2), each without cancellation."""
    r = np.sqrt(c + t**2)
    big = np.where(t >= 0, r + t, r - t)
    small = c / big
    return np.where(t >= 0, big, small), np.where(t >= 0, small, big), r


def _jf_logpdf(t, a, b):
    """log f(t; a, b) and its partial derivatives in t, a and b (at fixed t), elementwise."""
    c = a + b
    rp, rm, r = _jf_rpm(t, c)
    lp, lm = np.log(rp / r), np.log(rm / r)  # log(1 + t/r), log(1 - t/r)
    logf = _jf_logf(t, a, b)
    d_t = c / r**2 * ((a + 0.5) / rp - (b + 0.5) / rm)
    # r moves with c: d log(1 + t/r)/dc = -t / (2 r^2 (r + t)), d log(1 - t/r)/dc = t / (2 r^2 (r - t))
    common = -(a + 0.5) * t / (2 * r**2 * rp) + (b + 0.5) * t / (2 * r**2 * rm) - np.log(2) + special.digamma(c) - 0.5 / c
    return logf, d_t, lp + common - special.digamma(a), lm + common - special.digamma(b)


def _jf_logconst(a, b):
    """-(c - 1) log 2 - log B(a, b) - log(c)/2 (c = a + b), the log normalising constant of f, elementwise. With
    Stirling's log B(a, b) = (a - 1/2) log a + (b - 1/2) log b - (c - 1/2) log c + log sqrt(2 pi) + mu(a) + mu(b) - mu(c),
    the large terms cancel by hand: -(a - 1/2) log(2a/c) - (b - 1/2) log(2b/c) - log sqrt(2 pi) - mu(a) - mu(b) + mu(c),
    with log(2a/c) = log1p((a - b)/c). Exactly the Gaussian constant at a = b -> inf; for a != b the two log terms
    are O(c d^2), d = (a - b)/c, with absolute rounding ~ c |d| 1e-16."""
    c = a + b
    d = (a - b) / c
    near = np.abs(d) < 0.5
    la = np.where(near, np.log1p(d), np.log(np.where(near, 1.0, 2 * a / c)))
    lb = np.where(near, np.log1p(-d), np.log(np.where(near, 1.0, 2 * b / c)))
    return -(a - 0.5) * la - (b - 0.5) * lb - _LOG_SQRT_2PI - _stirling_rem(a) - _stirling_rem(b) + _stirling_rem(c)


def _jf_logf(t, a, b):
    """log f(t; a, b) only (no derivatives), elementwise; a, b broadcast against t (pass them per column to keep the
    constant off the samples): with q = t / sqrt(c), c = a + b, w = sqrt(1 + q^2),
    log(1 + t/r) + log(1 - t/r) = -2 log w and log(1 + t/r) - log(1 - t/r) = 2 asinh(q), so
    log f = -(c + 1) log1p(q^2) / 2 + (a - b) asinh(q) + const, asinh|q| = log1p(|q| + q^2 / (1 + w)) (log1p, not log:
    at large c, q is small and log w loses all precision)."""
    c = a + b
    q = t / np.sqrt(c)
    q2 = q * q
    w = np.sqrt(1 + q2)
    return -0.5 * (c + 1) * np.log1p(q2) + (a - b) * np.copysign(np.log1p(np.abs(q) + q2 / (1 + w)), q) + _jf_logconst(a, b)


def _jf_tails(t, a, b):
    """(F(t), 1 - F(t)), each from its own incomplete beta so both keep relative precision."""
    rp, rm, r = _jf_rpm(t, a + b)
    return special.betainc(a, b, rp / (2 * r)), special.betainc(b, a, rm / (2 * r))


def _jf_normal_score(t, a, b):
    """Phi^-1(F(t)) through whichever tail is smaller."""
    lo, hi = _jf_tails(t, a, b)
    return np.where(lo < 0.5, special.ndtri(lo), -special.ndtri(hi))


def _jf_cdf_ab(t, a, b):
    """dF/da and dF/db at fixed t, central differences (h = 1e-5 of each), from the smaller tail."""
    out = []
    for da, db in ((1e-5 * a, 0.0), (0.0, 1e-5 * b)):
        h = da + db
        lo_p, hi_p = _jf_tails(t, a + da, b + db)
        lo_m, hi_m = _jf_tails(t, a - da, b - db)
        lo = _jf_tails(t, a, b)[0]
        out.append(np.where(lo < 0.5, lo_p - lo_m, hi_m - hi_p) / (2 * h))
    return out


def _jf_from_score(z, a, b):
    """T = F^-1(Phi(z)): the Beta(a, b) quantile B, through the smaller tail, then t(B)."""
    lo = special.betaincinv(a, b, special.ndtr(np.minimum(z, 0.0)))
    hi = special.betaincinv(b, a, special.ndtr(-np.maximum(z, 0.0)))
    B, Bc = np.where(z < 0, lo, 1 - hi), np.where(z < 0, 1 - lo, hi)
    return np.sqrt(a + b) * (B - Bc) / (2 * np.sqrt(B * Bc))


def _jf_q(k, a, b):
    """E q^k = G(a + k/2) G(b - k/2) / (G(a) G(b)) and its log-derivatives in a and b, through the stable
    differences: log E q^k = (k/2) log(a/b) + R(a, k/2) + R(b, -k/2)."""
    h = k / 2
    v = np.exp(h * np.log(a / b) + _lgamma_shift(a, h) + _lgamma_shift(b, -h))
    return v, _digamma_shift(a, h) + h / a, _digamma_shift(b, -h) - h / b


@np.errstate(divide="ignore", invalid="ignore")  # a or b <= 1: the documented nan, no warnings
def jf_moments(a, b):
    """Mean m and sd s of the standard Jones-Faddy T (a, b > 1), and (dm/da, dm/db), (ds/da, ds/db):
    m = sqrt(c) (E q - E q^-1) / 2, E T^2 = c (a / (b - 1) + b / (a - 1) - 2) / 4.
    Written without cancellation at large a, b: E q = E q^-1 (a - 1/2) / (b - 1/2) (G(x + 1/2) = (x - 1/2) G(x - 1/2)),
    so m = sqrt(c) E q^-1 (a - b) / (2 (b - 1/2)); a/(b-1) + b/(a-1) - 2 = ((a - b)^2 + c - 2) / ((a - 1)(b - 1)); and
    s^2 = E T^2 - m^2 = c (c - 2 - (a - b)^2 expm1(L)) / (4 (a - 1)(b - 1)), where
    exp(L) = (E q^-1)^2 (a - 1)(b - 1) / (b - 1/2)^2, L = 2 R(a, -1/2) + 2 R(b, 1/2) + log1p(-1/a) + log1p(-1/b)
    - 2 log1p(-1/(2b)) = O(1/c) (R = _lgamma_shift). s and ds are nan where a <= 1 or b <= 1 (infinite variance)."""
    a, b = np.asarray(a, float)[()], np.asarray(b, float)[()]  # numpy division: a or b == 1 gives inf/nan, not ZeroDivisionError
    c = a + b
    q1, q1a, q1b = _jf_q(1, a, b)
    qm, qma, qmb = _jf_q(-1, a, b)
    m = 0.5 * np.sqrt(c) * qm * (a - b) / (b - 0.5)
    dm = [m / (2 * c) + 0.5 * np.sqrt(c) * (q1 * q1a - qm * qma), m / (2 * c) + 0.5 * np.sqrt(c) * (q1 * q1b - qm * qmb)]
    K = ((a - b) ** 2 + c - 2) / ((a - 1) * (b - 1))
    dM2 = [K / 4 + c / 4 * (1 / (b - 1) - b / (a - 1) ** 2), K / 4 + c / 4 * (1 / (a - 1) - a / (b - 1) ** 2)]
    L = (2 * _lgamma_shift(a, -0.5) + 2 * _lgamma_shift(b, 0.5) + np.log1p(-1 / a) + np.log1p(-1 / b)
         - 2 * np.log1p(-0.5 / b))
    s = np.where((a > 1) & (b > 1), np.sqrt(c * (c - 2 - (a - b) ** 2 * np.expm1(L)) / (4 * (a - 1) * (b - 1))), np.nan)[()]
    return m, s, dm, [(dM2[j] - 2 * m * dm[j]) / (2 * s) for j in range(2)]


def jf_skewness(a, b):
    """Skewness of T (a, b > 3/2): E T^3 = c^(3/2) (E q^3 - 3 E q + 3 E q^-1 - E q^-3) / 8."""
    c = a + b
    m, s, _, _ = jf_moments(a, b)
    M3 = c**1.5 / 8 * (_jf_q(3, a, b)[0] - 3 * _jf_q(1, a, b)[0] + 3 * _jf_q(-1, a, b)[0] - _jf_q(-3, a, b)[0])
    return (M3 - 3 * m * s**2 - m**3) / s**3


@dataclass(frozen=True)
class SkewT:
    """Jones-Faddy skew-t error with mean mu and sd sigma: x = mu + sigma (T - m) / s.
    nu is the mean tail index (1/nu the mean of 1/nu_L and 1/nu_R) and g = 1/nu_R - 1/nu_L; both move
    the shape at fixed mean and variance. g = 0 is StudentT(mu, sigma sqrt((nu - 2) / nu), nu)."""

    mu: float
    sigma: float
    nu: float
    g: float

    param_names = ("mu", "sigma", "nu", "g")

    @property
    def params(self):
        return np.array([self.mu, self.sigma, self.nu, self.g])

    def with_params(self, **kw):
        return replace(self, **kw)

    @property
    def skewness(self):
        a, b, _, _ = _jf_ab(self.nu, self.g)
        return jf_skewness(a, b)

    def sample(self, n, rng):
        a, b, _, _ = _jf_ab(self.nu, self.g)
        m, s, _, _ = jf_moments(a, b)
        B = rng.beta(a, b, n)
        t = np.sqrt(a + b) * (2 * B - 1) / (2 * np.sqrt(B * (1 - B)))
        return self.mu + self.sigma * (t - m) / s

    def _parts(self, x):
        a, b, ja, jb = _jf_ab(self.nu, self.g)
        m, s, dm, ds = jf_moments(a, b)
        r = (np.atleast_1d(np.asarray(x, dtype=float)) - self.mu) / self.sigma
        return a, b, ja, jb, m, s, dm, ds, r, m + s * r

    def _dt(self, a, b, ja, jb, s, dm, ds, r):
        """(n, 4) dt/dtheta at fixed x, t = m + s (x - mu) / sigma, and (2, 2) d(a, b)/d(nu, g)."""
        J = np.array([ja, jb])
        dmt, dst = np.array(dm) @ J, np.array(ds) @ J  # (2,) in (nu, g)
        return np.column_stack([np.full_like(r, -s / self.sigma), -s * r / self.sigma,
                                dmt[0] + dst[0] * r, dmt[1] + dst[1] * r]), J, dst

    def logpdf(self, x):
        a, b, _, _, _, s, _, _, _, t = self._parts(x)
        return _jf_logpdf(t, a, b)[0] + np.log(s / self.sigma)

    def cdf(self, x):
        a, b, *_, t = self._parts(x)
        return _jf_tails(t, a, b)[0]

    def score(self, x):
        """(n, 4): d_t log f dt + d_(a,b) log f d(a,b) + d log(s / sigma)."""
        a, b, ja, jb, m, s, dm, ds, r, t = self._parts(x)
        dt, J, dst = self._dt(a, b, ja, jb, s, dm, ds, r)
        _, ft, fa, fb = _jf_logpdf(t, a, b)
        out = ft[:, None] * dt
        out[:, 2:] += np.column_stack([fa, fb]) @ J + dst / s
        out[:, 1] -= 1 / self.sigma
        return out

    def cdf_grad(self, x):
        """(n, 4): f(t) dt + dF/d(a, b) d(a, b)."""
        a, b, ja, jb, m, s, dm, ds, r, t = self._parts(x)
        dt, J, _ = self._dt(a, b, ja, jb, s, dm, ds, r)
        out = np.exp(_jf_logpdf(t, a, b)[0])[:, None] * dt
        out[:, 2:] += np.column_stack(_jf_cdf_ab(t, a, b)) @ J
        return out


@dataclass(frozen=True)
class GaussianCopulaSkewT:
    """Jones-Faddy skew-t marginals joined by a Gaussian copula.

    Marginal i is SkewT(mu_i, sqrt(cov_ii), nu_i, g_i): mean mu_i, variance cov_ii, mean tail index
    nu_i and tail-weight difference g_i (each (k,), or a scalar shared by all buses). The copula
    correlation R = cov / (s s^T) is the correlation of the normal scores z_i = Phi^-1(F_i(x_i)).
    With g = 0 and one nu this is GaussianCopulaT(mu, cov, nu).

    Tangents are (a, C, eta[, d_g]): mu moves by a (k,), cov by C, nu by eta and g by d_g (eta and d_g
    (k,) per bus, or scalars moving every bus alike; d_g 0 if absent), so the other families'
    tangents apply unchanged.
    """

    mu: np.ndarray  # (k,)
    cov: np.ndarray  # (k, k)
    nu: np.ndarray  # (k,) or scalar
    g: np.ndarray  # (k,) or scalar

    @property
    def n_uniform(self):
        return len(self.mu)

    def _shape(self):
        """(k,) a, b, d(a, b)/d(nu, g) (2, 2, k), sd, copula correlation, and jf_moments (each (k,))."""
        k = len(self.mu)
        nu, g = (np.broadcast_to(np.asarray(v, dtype=float), k) for v in (self.nu, self.g))
        a, b, ja, jb = _jf_ab(nu, g)
        J = np.array([[np.broadcast_to(v, k) for v in ja], [np.broadcast_to(v, k) for v in jb]])
        std = np.sqrt(np.diag(self.cov))
        return a, b, J, std, np.asarray(self.cov) / np.outer(std, std), jf_moments(a, b)

    def from_latent(self, w):
        """(n, k) -> (n, k), x_i = mu_i + sd_i (F_i^-1(Phi(z_i)) - m_i) / s_i, z = L w."""
        a, b, _, std, corr, (m, s, _, _) = self._shape()
        z = np.atleast_2d(w) @ np.linalg.cholesky(corr).T
        return self.mu + std * (_jf_from_score(z, a, b) - m) / s

    def to_latent(self, x):
        a, b, _, std, corr, (m, s, _, _) = self._shape()
        t = m + s * (np.atleast_2d(x) - self.mu) / std
        return np.linalg.solve(np.linalg.cholesky(corr), _jf_normal_score(t, a, b).T).T

    def transform(self, u):
        """(n, k) uniforms -> (n, k) samples."""
        return self.from_latent(stats.norm.ppf(u))

    def sample(self, n, rng):
        return self.transform(rng.uniform(size=(n, self.n_uniform)))

    def logpdf(self, x):
        """(n,) log phi_R(z) - sum log phi(z_i) + sum (log f(t_i) + log(s_i / sd_i))."""
        a, b, _, std, corr, (m, s, _, _) = self._shape()
        t = m + s * (np.atleast_2d(x) - self.mu) / std
        z = _jf_normal_score(t, a, b)
        log_c = np.atleast_1d(stats.multivariate_normal.logpdf(z, np.zeros(len(self.mu)), corr)) - stats.norm.logpdf(z).sum(-1)
        return log_c + (_jf_logpdf(t, a, b)[0] + np.log(s / std)).sum(-1)

    def _moves(self, tangents, J, std, corr, dm, ds):
        """Per tangent: a, d log sd, d corr, d(a, b) (2, k), dm, ds (k,)."""
        k = len(self.mu)
        out = []
        for tan in tangents:
            av, C, eta, *rest = tan
            dnu = np.broadcast_to(np.asarray(eta, dtype=float), k)
            dg = np.broadcast_to(np.asarray(rest[0] if rest else 0.0, dtype=float), k)
            dab = J[:, 0] * dnu + J[:, 1] * dg  # (2, k)
            dls = np.diag(C) / (2 * std**2)
            dR = C / np.outer(std, std) - corr * (dls[:, None] + dls[None, :])
            out.append((np.asarray(av, dtype=float), dls, dR, dab, (np.array(dm) * dab).sum(0), (np.array(ds) * dab).sum(0)))
        return out

    def _common(self, x, need_ab):
        a, b, J, std, corr, (m, s, dm, ds) = self._shape()
        r = (np.atleast_2d(x) - self.mu) / std
        t = m + s * r
        z = _jf_normal_score(t, a, b)
        logf, ft, fa, fb = _jf_logpdf(t, a, b)
        dF = _jf_cdf_ab(t, a, b) if need_ab else (0.0, 0.0)
        return a, b, J, std, corr, m, s, dm, ds, r, t, z, logf, ft, fa, fb, dF

    def scores(self, x, tangents):
        """log p (n,) and d log p along each tangent (n, P), with t = m + s r, r = (x - mu) / sd,
        dt = dm + ds r - s (a / sd + r dls), dz = (f(t) dt + dF/d(a,b) d(a,b)) / phi(z):
        d log p = -Rz.dz + Rz.dR.Rz / 2 - tr(R^-1 dR) / 2 + sum (z dz + d_t log f dt + d_(a,b) log f d(a,b) + ds / s - dls)."""
        need_ab = any(np.any(np.asarray(t[2]) != 0) or (len(t) > 3 and np.any(np.asarray(t[3]) != 0)) for t in tangents)
        a, b, J, std, corr, m, s, dm, ds, r, t, z, logf, ft, fa, fb, dF = self._common(x, need_ab)
        Rz = np.linalg.solve(corr, z.T).T
        logphi = -0.5 * z**2 - 0.5 * np.log(2 * np.pi)
        logp = (-0.5 * (z * Rz).sum(1) - 0.5 * np.linalg.slogdet(2 * np.pi * corr)[1] - logphi.sum(1)
                + (logf + np.log(s / std)).sum(1))
        f_over_phi = np.exp(logf - logphi)
        out = []
        for av, dls, dR, dab, dmt, dst in self._moves(tangents, J, std, corr, dm, ds):
            dt = dmt + dst * r - s * (av / std + r * dls)
            dz = f_over_phi * dt + (dF[0] * dab[0] + dF[1] * dab[1]) * np.exp(-logphi)
            out.append((-Rz * dz).sum(1) + 0.5 * np.einsum("ni,ij,nj->n", Rz, dR, Rz)
                       - 0.5 * np.trace(np.linalg.solve(corr, dR))
                       + (z * dz + ft * dt + fa * dab[0] + fb * dab[1] + dst / s - dls).sum(1))
        return logp, np.column_stack(out)

    def velocities(self, x, tangents):
        """(n, P, k) dx/dtheta at fixed w, x - mu = sd (T - m) / s, F(T) = Phi(z), z = L_R w:
        a + (x - mu)(dls - ds / s) + sd (dT - dm) / s, dT = (phi(z) dz - dF/d(a,b) d(a,b)) / f(T), dz = dL_R L_R^-1 z."""
        a, b, J, std, corr, m, s, dm, ds, r, t, z, logf, ft, fa, fb, dF = self._common(x, True)
        e = np.atleast_2d(x) - self.mu
        L = np.linalg.cholesky(corr)
        w = np.linalg.solve(L, z.T).T
        out = []
        for av, dls, dR, dab, dmt, dst in self._moves(tangents, J, std, corr, dm, ds):
            dz = w @ _chol_tangent(L, dR).T
            dT = (stats.norm.pdf(z) * dz - (dF[0] * dab[0] + dF[1] * dab[1])) * np.exp(-logf)
            out.append(av + e * (dls - dst / s) + std * (dT - dmt) / s)
        return np.stack(out, axis=1)


def numerical_score(build, theta, x, steps):
    """(n, P) score d/dtheta log p_theta(x) of a parametric family by central differences of logpdf.

    build(theta) -> distribution with logpdf; theta (P,); steps (P,). logpdf is exact and smooth
    in theta, so with steps ~1e-4 of each parameter's scale the error is ~1e-8, well below
    Monte Carlo noise. Used for the multivariate families, whose scores (e.g. the copula's in nu)
    have no convenient closed form.
    """
    theta = np.asarray(theta, dtype=float)
    out = np.empty((len(x), len(theta)))
    for j, h in enumerate(steps):
        e = np.zeros_like(theta)
        e[j] = h
        out[:, j] = (build(theta + e).logpdf(x) - build(theta - e).logpdf(x)) / (2 * h)
    return out


def numerical_velocity(build, theta, x, steps):
    """(n, P, k) velocity fields v_theta(x) = d/d delta T_{theta + delta}(T_theta^-1(x)) at delta = 0.

    T_theta = build(theta).from_latent, differentiated by central differences at the fixed latent
    point w = T_theta^-1(x). The current p_theta v_theta satisfies d_theta p + div(p v) = 0
    (notes, Currents from velocities); a mean shift gives v = e_j and a common scale v = x - mu.
    """
    theta = np.asarray(theta, dtype=float)
    w = build(theta).to_latent(x)
    out = np.empty((len(w), len(theta), w.shape[1]))
    for j, h in enumerate(steps):
        e = np.zeros_like(theta)
        e[j] = h
        out[:, j] = (build(theta + e).from_latent(w) - build(theta - e).from_latent(w)) / (2 * h)
    return out
