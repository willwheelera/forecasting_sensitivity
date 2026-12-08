"""Error distributions matched to a skew-t in mean, sd, skewness and excess kurtosis.

Used for discrete distributional sensitivity (Narayan and Xiu 2011): two distributions with the same
first four moments but different tails. All matching is done for standardised variables (mean 0, sd 1)
and the result is then scaled to location mu and scale sigma.
"""

from dataclasses import dataclass

import numpy as np
from scipy import optimize, special, stats

from lmpsens.distributions import _jf_ab


def skewt_std_moments(nu, g):
    """(skewness, excess kurtosis) of the Jones-Faddy skew-t shape (nu, g); needs both tail indices > 4.
    E T^k = (c/4)^(k/2) E[(2B - 1)^k (B (1 - B))^(-k/2)], B ~ Beta(a, b), c = a + b, evaluated exactly
    by Gauss-Jacobi quadrature with the endpoint powers in the weight."""
    a, b, _, _ = _jf_ab(nu, g)
    if min(a, b) <= 2:
        raise ValueError(f"fourth moment needs a, b > 2; got a = {a}, b = {b}")
    c = a + b
    raw = []
    for k in range(1, 5):
        x, w = special.roots_jacobi(40, b - 1 - k / 2, a - 1 - k / 2)  # weight (1-x)^p (1+x)^q, x = 2B - 1
        raw.append((c / 4) ** (k / 2) * np.sum(w * x**k) / (2 ** (a + b - k - 1) * special.beta(a, b)))
    m1, m2, m3, m4 = raw
    v = m2 - m1**2
    c3 = m3 - 3 * m1 * m2 + 2 * m1**3
    c4 = m4 - 4 * m1 * m3 + 6 * m1**2 * m2 - 3 * m1**4
    return c3 / v**1.5, c4 / v**2 - 3.0


@dataclass(frozen=True)
class JohnsonSU:
    """x = mu + sigma y, y standardised Johnson SU (scipy a, b = gamma, delta) with mean 0 and sd 1."""

    mu: float
    sigma: float
    a: float
    b: float

    def _y(self):
        m, v = stats.johnsonsu.stats(self.a, self.b, moments="mv")
        return stats.johnsonsu(self.a, self.b, loc=-m / np.sqrt(v), scale=1 / np.sqrt(v))

    def cdf(self, x):
        return self._y().cdf((np.asarray(x, float) - self.mu) / self.sigma)

    def logpdf(self, x):
        return self._y().logpdf((np.asarray(x, float) - self.mu) / self.sigma) - np.log(self.sigma)

    def sample(self, n, rng):
        return self.mu + self.sigma * self._y().rvs(n, random_state=rng)


def match_johnson_su(skew, exkurt, seed=0, n_starts=50):
    """(a, b) of the standardised Johnson SU with the given skewness and excess kurtosis."""
    rng = np.random.default_rng(seed)

    def res(p):
        s, k = stats.johnsonsu.stats(p[0], np.exp(p[1]), moments="sk")
        return [s - skew, k - exkurt]

    for _ in range(n_starts):
        sol = optimize.root(res, [rng.normal(0, 1.5), rng.normal(0.5, 0.5)], tol=1e-14)
        if sol.success and np.max(np.abs(res(sol.x))) < 1e-10:
            return sol.x[0], np.exp(sol.x[1])
    raise RuntimeError("Johnson SU moment matching failed")


@dataclass(frozen=True)
class GaussMixture:
    """Two-component Gaussian mixture, weights (w, 1 - w), means m (2,), sds s (2,); then mu + sigma x."""

    mu: float
    sigma: float
    w: float
    m: tuple
    s: tuple

    def _wm(self):
        return np.array([self.w, 1 - self.w]), np.array(self.m), np.array(self.s)

    def cdf(self, x):
        w, m, s = self._wm()
        y = (np.asarray(x, float) - self.mu) / self.sigma
        return np.sum(w * special.ndtr((y[..., None] - m) / s), -1)

    def logpdf(self, x):
        w, m, s = self._wm()
        y = (np.asarray(x, float) - self.mu) / self.sigma
        return special.logsumexp(np.log(w) + stats.norm.logpdf(y[..., None], m, s), -1) - np.log(self.sigma)

    def sample(self, n, rng):
        w, m, s = self._wm()
        k = (rng.random(n) > w[0]).astype(int)
        return self.mu + self.sigma * (m[k] + s[k] * rng.standard_normal(n))


def mixture_std_moments(w, m, s):
    """(mean, variance, skewness, excess kurtosis) of the mixture w N(m_0, s_0^2) + (1 - w) N(m_1, s_1^2)."""
    p = np.array([w, 1 - w])
    m, s = np.asarray(m, float), np.asarray(s, float)
    raw = [p @ m, p @ (m**2 + s**2), p @ (m**3 + 3 * m * s**2), p @ (m**4 + 6 * m**2 * s**2 + 3 * s**4)]
    mean = raw[0]
    v = raw[1] - mean**2
    c3 = raw[2] - 3 * mean * raw[1] + 2 * mean**3
    c4 = raw[3] - 4 * mean * raw[2] + 6 * mean**2 * raw[1] - 3 * mean**4
    return mean, v, c3 / v**1.5, c4 / v**2 - 3


def match_mixture(w, skew, exkurt, seed=0, n_starts=200):
    """(m (2,), s (2,)) of a standardised two-component Gaussian mixture with weight w on component 0
    and the given skewness and excess kurtosis (mean 0, variance 1); None if no start converges."""
    rng = np.random.default_rng(seed)

    def res(p):
        mean, v, sk, ek = mixture_std_moments(w, p[:2], np.exp(p[2:]))
        return [mean, v - 1, sk - skew, ek - exkurt]

    for _ in range(n_starts):
        p0 = np.r_[rng.normal(0, 2, 2), rng.normal(-0.3, 0.7, 2)]
        sol = optimize.root(res, p0, tol=1e-14)
        if sol.success and np.max(np.abs(res(sol.x))) < 1e-10:
            return sol.x[:2], np.exp(sol.x[2:])
    return None
