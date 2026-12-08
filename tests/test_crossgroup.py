import numpy as np

from lmpsens import crossgroup as cg


def _setup(K=4, Z=3, seed=0):
    rng = np.random.default_rng(seed)
    sig = []
    for _ in range(K):
        A = rng.normal(size=(Z, Z))
        sig.append(A @ A.T + np.eye(Z))
    R = np.eye(K)
    R[np.triu_indices(K, 1)] = rng.uniform(-0.3, 0.3, K * (K - 1) // 2)
    R = np.triu(R) + np.triu(R, 1).T
    return sig, R, rng.normal(size=(K * Z, 5))


def test_identity_is_independent():
    sig, _, g = _setup()
    K, Z = 4, 3
    full = cg.sd_scaled_corr(sig, np.eye(K))
    indep = sum(((g[k * Z:(k + 1) * Z]) * (sig[k] @ g[k * Z:(k + 1) * Z])).sum(0) for k in range(K))
    assert np.allclose(cg.quad(g, full), indep)
    assert np.allclose(full, __import__("scipy").linalg.block_diag(*sig))


def test_matches_direct_quadratic_form():
    sig, R, g = _setup()
    K, Z = 4, 3
    full = cg.sd_scaled_corr(sig, R)
    direct = np.zeros(g.shape[1])  # explicit loops: g^T Sigma g, Cov(a_z, b_z') = R_ab sd sd delta_zz' (a != b)
    for a in range(K):
        for b in range(K):
            for z in range(Z):
                for w in range(Z):
                    if a == b:
                        c = sig[a][z, w]
                    else:
                        c = R[a, b] * np.sqrt(sig[a][z, z] * sig[b][z, z]) * (z == w)
                    direct += g[a * Z + z] * c * g[b * Z + w]
    assert np.allclose(cg.quad(g, full), direct)
    # cross terms of the pairs add the difference to the independent form
    ind = cg.quad(g, cg.sd_scaled_corr(sig, np.eye(K)))
    assert np.allclose(cg.quad(g, full) - ind, cg.pair_terms(g, sig, R).sum((0, 1)))


def test_debiased_subtracts_trace():
    sig, R, g = _setup()
    P = g.shape[0]
    V = np.stack([np.eye(P) * 0.01 * (q + 1) for q in range(5)])
    full = cg.sd_scaled_corr(sig, R)
    assert np.allclose(cg.debiased(g, full, V), cg.quad(g, full) - np.array([0.01 * (q + 1) * np.trace(full) for q in range(5)]))


def test_corr_b2_equals_independent_at_r0_and_direct_form():
    sig, R, g = _setup()
    K, Z = 4, 3
    ind = sum(g[k * Z:(k + 1) * Z].T @ s @ g[k * Z:(k + 1) * Z] for k, s in enumerate(sig)).diagonal()
    assert np.allclose(cg.corr_b2(g, sig, np.eye(K)), ind)
    # 2 groups, 1 zone: B^2 = a^2 sa^2 + b^2 sb^2 + 2 r a b sa sb
    s2 = [np.array([[4.0]]), np.array([[9.0]])]
    g2, r = np.array([[2.0], [-1.0]]), 0.3
    Rm = np.array([[1, r], [r, 1.0]])
    assert np.allclose(cg.corr_b2(g2, s2, Rm), 4 * 4 + 9 + 2 * r * 2 * (-1) * 2 * 3)
    assert np.allclose(cg.corr_b2(g2, s2, np.eye(2)), 25.0)
