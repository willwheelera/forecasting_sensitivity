"""experiments.family_paired: marginal standardisation and quantile transform against exact values."""
import numpy as np
import pytest
import scipy.special
import scipy.stats

from experiments import family_paired as fp
from lmpsens import distributions as ld

TH = dict(skewt=np.array([0.0, 0.0, 1.5, -0.03]), jsu=np.array([0.58, 0.88, 0.56, 0.76]), nig=np.array([1.3, -0.22, 0.40, 0.61]))


def test_skewt_reflection():
    d = ld.SkewT(0.1, 1.2, 8.0, 0.1)
    dr = ld.SkewT(-0.1, 1.2, 8.0, -0.1)
    x = np.linspace(-4, 6, 21)
    assert np.allclose(d.cdf(x), 1 - dr.cdf(-x), atol=1e-12)


@pytest.mark.parametrize("fam", fp.ARMS[:3])
def test_ppf_roundtrip(fam):
    """cdf(ppf_z(z)) = Phi(z), absolute and in the tails relative (1e-6), both tails."""
    z = np.array([-7, -6, -4, -2, -0.5, 0.0, 0.5, 2, 4, 6, 7.0])
    T = fp.ppf_z(fam, TH[fam], z)
    d = fp.fam_dist(fam, TH[fam])
    lo = np.where(z <= 0, d.cdf(T), 0)
    assert np.allclose(lo[z <= 0], scipy.special.ndtr(z[z <= 0]), rtol=1e-6)
    sf = d.sf(T) if fam != "skewt" else ld.SkewT(-d.mu, d.sigma, d.nu, -d.g).cdf(-T)
    assert np.allclose(sf[z > 0], scipy.special.ndtr(-z[z > 0]), rtol=1e-6)


@pytest.mark.parametrize("fam", fp.ARMS[:3])
def test_standardised_moments(fam):
    """Quadrature of the standardised transform over phi gives mean 0, sd 1 (truncation at |z| 7.5 is negligible)."""
    sp = fp.tz_spline(fam, TH[fam])
    z = np.linspace(-7.5, 7.5, 30001)
    w = np.exp(-z**2 / 2) / np.sqrt(2 * np.pi) * (z[1] - z[0])
    U = sp(z)
    assert abs((w * U).sum()) < 1e-6
    assert abs(np.sqrt((w * U**2).sum()) - 1) < 1e-4


@pytest.mark.parametrize("fam", fp.ARMS[:3])
def test_spline_probability_error(fam):
    """Spline transform at random z: the fitted cdf of the transformed value is Phi(z) within 1e-6 (absolute), 1e-3 relative."""
    z = np.random.default_rng(3).uniform(-6.5, 6.5, 400)
    m, s = fp.fam_moments(fam, TH[fam])
    x = m + s * fp.tz_spline(fam, TH[fam])(z)
    d = fp.fam_dist(fam, TH[fam])
    F = d.cdf(x) if fam != "skewt" else d.cdf(x)
    S = d.sf(x) if fam != "skewt" else ld.SkewT(-d.mu, d.sigma, d.nu, -d.g).cdf(-x)
    p, q = scipy.special.ndtr(z), scipy.special.ndtr(-z)
    assert np.abs(np.where(z < 0, F - p, S - q)).max() < 1e-6
    assert np.max(np.abs(np.where(z < 0, F / p, S / q) - 1)) < 1e-3


def test_transform_columns_by_zone():
    zone = np.array([0, 1, 0, 1])
    sps = [lambda z: 2 * z, lambda z: -z]
    z = np.arange(8.0).reshape(2, 4)
    assert np.allclose(fp.transform(z, zone, sps), z * np.array([2, -1, 2, -1]))


def test_left_tail_index():
    """nu_L from (nu, g) equals 2a of lmpsens _jf_ab (a = nu_L / 2) and the log-log slope of the SkewT cdf at large negative x."""
    for nu, g in [(5.0, 0.0), (3.945, -0.1788), (8.0, 0.1)]:
        a, _, _, _ = ld._jf_ab(nu, g)
        assert abs(fp.left_tail_index(nu, g) - 2 * a) < 1e-12
    nu, g = 3.945, -0.1788
    d = ld.SkewT(0.0, 1.0, nu, g)
    x = np.array([-1e5, -1e6])
    slope = -np.diff(np.log(d.cdf(x))) / np.diff(np.log(-x))
    assert abs(slope[0] - fp.left_tail_index(nu, g)) < 5e-3


def _model_stub(Z):
    return dict(Z=Z, zone=np.arange(Z), nu=np.full(Z, 6.0), g=np.zeros(Z))


def test_exact_unit_moments_known(monkeypatch):
    """Gaussian-like arm (U = z): mean 0, sd 1, iqr 2 * 0.6745, E[U^2] beyond 7.5 about 2 * 7.5 phi(7.5)."""
    import scipy.interpolate
    zg = fp.ZGRID
    sp = scipy.interpolate.CubicSpline(zg, zg)
    monkeypatch.setattr(fp, "_tail_u", lambda arm, m, splines, fits, zt: np.repeat(zt[:, None], 2, 1))
    ex = fp.exact_unit_moments("skewt", _model_stub(2), {"skewt": [sp, sp]}, None)
    assert np.allclose(ex[:, 0], 0, atol=1e-12) and np.allclose(ex[:, 1], 1, atol=1e-9)
    assert np.allclose(ex[:, 2], 2 * scipy.stats.norm.ppf(0.75))
    import scipy.stats
    assert np.allclose(ex[:, 3], 2 * (7.5 * scipy.stats.norm.pdf(7.5) + scipy.stats.norm.sf(7.5)), rtol=1e-3)


def test_exact_unit_moments_skewt_library():
    """Heavy-tailed skew-t arm (nuL < 4): the spline transform plus exact tail has sd 1 and mean 0 to about 1e-5."""
    th = np.array([[0.0, 0.0, np.log(1.9), -0.15]])  # nu = 3.9, nu_L = 3.02
    fits = {"skewt": th}
    sp = fp.zone_splines(fits)
    ex = fp.exact_unit_moments("skewt", _model_stub(1), sp, fits)
    assert abs(ex[0, 1] - 1) < 1e-4 and abs(ex[0, 0]) < 1e-6
    assert ex[0, 3] > 1e-6  # the cut-off holds E[U^2] mass: the tail was included


def test_splice_keeps_other_sections():
    t = "# h\n\nn = 5 samples\n\n## Validation\nold\n\n## Tailfront shape\nold shape\n\n## Arm means\nkeep\n\n## Last\nkeep2\n"
    out = fp.splice_validation(t, "## Validation\nnew\n\n## Tailfront shape\nnew shape\n\n")
    assert "old" not in out and "new shape" in out and "## Arm means\nkeep" in out and out.endswith("## Last\nkeep2\n")
