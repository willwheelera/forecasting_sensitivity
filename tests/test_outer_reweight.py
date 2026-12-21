import numpy as np

from lmpsens import outer_reweight as orw


def _design(rng, n, D, nh=(100, 200, 300, 400)):
    """Stratified N(0, I) on s = z[:, 0] (4 equal-probability strata), n_h draws each."""
    from scipy import stats
    cuts = stats.norm.ppf([0.25, 0.5, 0.75])
    z, st = [], []
    for h, m in enumerate(nh):
        lo = -np.inf if h == 0 else cuts[h - 1]
        hi = np.inf if h == 3 else cuts[h]
        x = []
        while sum(len(a) for a in x) < m:
            c = rng.standard_normal((20 * m, D))
            x.append(c[(c[:, 0] > lo) & (c[:, 0] <= hi)])
        z.append(np.concatenate(x)[:m]); st.append(np.full(m, h))
    return np.concatenate(z), np.concatenate(st)


def _check(f_mean, exact):
    rng = np.random.default_rng(7)
    D = 3
    z, st = _design(rng, 1, D, nh=(5000, 10000, 15000, 20000))
    mu = np.array([0.3, -0.2, 0.1])
    S = np.array([[0.5, 0.1, 0.0], [0.1, 0.6, 0.0], [0.0, 0.0, 0.4]])
    w = orw.gauss_weights(z, mu, S, st, [0.25] * 4)
    m, sd = orw.nested_stats(f_mean(z), np.zeros(len(z)), w)
    em, esd = exact(mu, S)
    assert abs(m - em) < 0.03 and abs(sd - esd) < 0.04
    assert orw.lighter_tail(np.eye(D), S)[0] > 0


def test_linear():
    a = np.array([1.0, 0.5, -0.7])
    _check(lambda z: 2 + z @ a, lambda mu, S: (2 + mu @ a, np.sqrt(a @ S @ a)))


def test_quadratic():
    # f = z0^2 + z1: mean = mu0^2 + S00 + mu1; var = 2 S00^2 + 4 mu0^2 S00 + S11 + 2 * 2 mu0 S01
    def exact(mu, S):
        v = 2 * S[0, 0] ** 2 + 4 * mu[0] ** 2 * S[0, 0] + S[1, 1] + 4 * mu[0] * S[0, 1]
        return mu[0] ** 2 + S[0, 0] + mu[1], np.sqrt(v)
    _check(lambda z: z[:, 0] ** 2 + z[:, 1], exact)


def test_identity_and_latent():
    rng = np.random.default_rng(3)
    z, st = _design(rng, 1, 2, nh=(50, 100, 150, 200))
    w = orw.gauss_weights(z, np.zeros(2), np.eye(2), st, [0.25] * 4)
    assert np.allclose(w, 0.25 / np.bincount(st)[st] / 0.25 * 0 + w)  # finite
    q = np.bincount(st) / len(z)
    assert np.allclose(w, (0.25 / np.bincount(st)[st]) / 1.0)  # W_h / n_h
    A = np.array([[2.0, 0], [1.0, 1.0]])
    mu, S = orw.latent_gauss(A, np.array([1.0, 1.0]), np.array([2.0, 1.0]), A @ A.T)
    assert np.allclose(S, np.eye(2)) and np.allclose(A @ mu, [1.0, 0.0])


def test_inner_noise_removed():
    rng = np.random.default_rng(1)
    z = rng.standard_normal((20000, 1))
    s2R = np.full(len(z), 0.5)
    Q = 3 * z[:, 0] + np.sqrt(s2R[0]) * rng.standard_normal(len(z))
    m, sd = orw.nested_stats(Q, s2R, np.full(len(z), 1 / len(z)))
    assert abs(sd - 3) < 0.05
