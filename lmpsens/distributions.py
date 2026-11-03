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
        d_nu = (0.5 * (special.digamma((nu + 1) / 2) - special.digamma(nu / 2))
                - 0.5 / nu - 0.5 * np.log1p(z**2 / nu)
                + 0.5 * (nu + 1) * z**2 / (nu * q))
        return np.column_stack([d_mu, d_sigma, d_nu])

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
_T_SMAX = np.arcsinh(1e6)  # t tables cover |y| <= 1e6 (tail ~1e-24 for nu = 4); scipy beyond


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
    s = np.linspace(0.0, _T_SMAX, _N_TAB)
    a, h = np.sinh(s), 1e-5 * nu
    log_tail = stats.t.logsf(a, nu)
    zt = stats.norm.isf(np.exp(log_tail))
    zg = np.linspace(0.0, zt[-1], _N_TAB)
    dlog = (stats.t.logsf(a, nu + h) - stats.t.logsf(a, nu - h)) / (2 * h)
    return s[1], zt, log_tail, dlog, zg[1], np.interp(zg, zt, s)


def _t_marginal(y, nu, need_nu):
    """Elementwise for y (any shape): normal score z = Phi^-1(T_nu(y)), and d/dnu T_nu(y) if need_nu
    (else None), from _t_table, with scipy where |y| is beyond the table."""
    hs, zt, log_tail, dlog, _, _ = _t_table(nu)
    sign, s = np.sign(y), np.arcsinh(np.abs(y))
    if need_nu:
        z, lt, dl = _lerp(s, hs, zt, log_tail, dlog)
        dT = -sign * np.exp(lt) * dl
    else:
        (z,), dT = _lerp(s, hs, zt), None
    z = sign * z
    far = s > hs * (_N_TAB - 1)
    if far.any():
        tail = stats.t.sf(np.abs(y[far]), nu)
        z[far] = sign[far] * stats.norm.isf(tail)
        if need_nu:
            dT[far] = -sign[far] * _dnu_sf(stats.t.sf, np.abs(y[far]), nu)  # central: few points
    return z, dT


def _t_from_score(z, nu):
    """Elementwise T_nu^-1(Phi(z)), from _t_table's inverse (scipy beyond it)."""
    _, _, _, _, hz, s_of_z = _t_table(nu)
    a = np.abs(z)
    y = np.sign(z) * np.sinh(_lerp(a, hz, s_of_z)[0])
    far = a > hz * (_N_TAB - 1)
    if far.any():
        y[far] = -np.sign(z[far]) * stats.t.ppf(stats.norm.cdf(-a[far]), nu)
    return y


def _t_logpdf(y, nu):
    """Elementwise log density of the standard t_nu, closed form."""
    c = special.gammaln((nu + 1) / 2) - special.gammaln(nu / 2) - 0.5 * np.log(nu * np.pi)
    return c - 0.5 * (nu + 1) * np.log1p(y**2 / nu)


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
    """d/dnu log t_nu(y) for the standard Student-t density."""
    return (0.5 * (special.digamma((nu + 1) / 2) - special.digamma(nu / 2)) - 0.5 / nu
            - 0.5 * np.log1p(y**2 / nu) + 0.5 * (nu + 1) * y**2 / (nu * (nu + y**2)))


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
        dconst = 0.5 * (special.digamma((nu + k) / 2) - special.digamma(nu / 2)) - 0.5 * k / nu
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
        densities, and d/dnu T_nu(y) if needed: from tables (_t_marginal), or with exact=True from
        scipy with a central difference (_dnu_sf), smooth in y for the velocities' divergence test."""
        std, scale, corr = self._scales()
        y = (np.atleast_2d(x) - self.mu) / scale
        if exact:
            tail = stats.t.sf(np.abs(y), self.nu)  # P(Y > |y|), through the tail for precision
            z = -np.sign(y) * stats.norm.ppf(tail)
            # d/dnu T_nu(y) = -sign(y) d/dnu P(Y > |y|)
            dT = -np.sign(y) * _dnu_sf(stats.t.sf, np.abs(y), self.nu) if need_nu else None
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
            out += np.outer(((z - Rz) * dT * np.exp(-logphi) + _t_dnu_logpdf(y, nu)).sum(1), eta)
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
            dg = np.exp(logphi - logt) * dz - (eta * dT * np.exp(-logt) if eta else 0.0)
            out.append(a + scale * (dlsc * y + dg))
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
