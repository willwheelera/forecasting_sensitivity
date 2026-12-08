import numpy as np

from experiments.case118_lr_directions import A5, CEN, NODES, P5, direct_variance, node_variance


def test_node_variance_gaussian_mean_shift():
    """f(x) = x, x ~ N(0,1), shift mu = z*sqrt(lam): Var over z of E f = lam; noise bias is subtracted correctly."""
    rng = np.random.default_rng(0)
    n, lam = 200_000, 0.3
    x = rng.standard_normal(n)
    mu = NODES * np.sqrt(lam)
    W = np.exp(mu[:, None] * x - 0.5 * mu[:, None] ** 2)[None]
    W[:, CEN] = 1.0
    V, bias, Fd, ess = node_variance(W, x)
    assert abs(V[0] - bias[0] - lam) < 0.01
    assert bias[0] >= 0 and ess.min() > 1000


def test_direct_variance_exact():
    F = NODES * 0.5
    V, b = direct_variance(F, np.full(5, 0.01))
    assert np.isclose(V, 0.25 * (NODES**2 @ P5) - 0.25 * (NODES @ P5) ** 2)
    assert np.isclose(b, 0.01 * np.diag(A5).sum())


def test_counts_equal_repeated_samples():
    rng = np.random.default_rng(1)
    n = 300
    x = rng.standard_normal(n)
    W = np.exp(rng.standard_normal((3, 5, n)) * 0.3)
    W[:, CEN] = 1.0
    c = rng.integers(0, 4, n)
    f = x**2 + x
    a = node_variance(W, f, c.astype(float))
    b = node_variance(np.repeat(W, c, axis=-1), np.repeat(f, c))
    for u, v in zip(a, b):
        assert np.allclose(u, v)


def test_logw_matches_scores():
    """Finite-difference slope of the log-weight at theta0 equals cn.scores (spread: per log s; rho: per Fisher z)."""
    from experiments import case118_nested as cn
    from experiments.case118_lr_directions import Groups
    from experiments.case118_lr_reweight import logpdf_rows

    rng = np.random.default_rng(2)
    k = 4
    A = rng.standard_normal((k, k))
    R = A @ A.T + k * np.eye(k)
    d = np.sqrt(np.diag(R))
    R = R / np.outer(d, d)
    sd = rng.uniform(1, 3, k)
    G = Groups(dict(sd=sd, R=R))
    Sinv = np.linalg.inv(np.outer(sd, sd) * R)
    x = rng.standard_normal((50, k)) @ G.L0.T
    lq = logpdf_rows(x, np.zeros(k), G.L0)
    eps = 1e-6
    for g, jac in (("spread", np.ones(k)), ("rho", 1 - R[G.iu] ** 2), ("bias", np.ones(k))):
        S = cn.scores(g, x, 0.0, sd, Sinv) * jac
        for j in (0, S.shape[1] - 1):
            e = np.zeros(S.shape[1])
            e[j] = eps
            fd = (G.logw(x, g, e, lq) - G.logw(x, g, -e, lq)) / (2 * eps)
            assert np.allclose(fd, S[:, j], rtol=1e-4, atol=1e-5), (g, j)
