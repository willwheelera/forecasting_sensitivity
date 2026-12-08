import numpy as np

from experiments.case118_nested import scores
from lmpsens.bandcorr import cross_covariance, cross_term, cross_term_exact, joint_covariance


def test_cross_term_exact_value():
    gb, gs = np.array([[1.0], [2.0]]), np.array([[3.0], [-1.0]])
    M = np.array([[0.5, 0.1], [0.2, 0.4]])
    # 2 (1*(0.5*3 + 0.1*-1) + 2*(0.2*3 + 0.4*-1)) = 2 (1.4 + 0.4)
    assert np.allclose(cross_term_exact(gb, gs, M), [3.6])


def test_joint_covariance_pd_and_diag():
    rng = np.random.default_rng(1)
    A = rng.standard_normal((6, 6))
    C = A @ A.T + 6 * np.eye(6)
    d = np.sqrt(np.diag(C))
    C = C / np.outer(d, d)
    E = 0.7 * np.eye(6) + 0.3
    S = joint_covariance(C, E, 0.2, 0.1, -0.46)
    assert np.linalg.eigvalsh(S).min() > 0
    assert np.allclose(S[:6, 6:], cross_covariance(C, E, 0.2, 0.1, -0.46))


def test_cross_term_unbiased_after_noise_correction():
    # 1-D Gaussian, f = x + x^2 at mu = 0, sd = 1.5: g_b = sd (per unit b), g_s = 2 sd^2 (per unit log s)
    sd, M, n, reps = 1.5, np.array([[0.3]]), 20, 4000
    exact = 2 * sd * 0.3 * 2 * sd**2
    Sinv = np.array([[1 / sd**2]])
    rng = np.random.default_rng(7)
    T, Tn = [], []
    for _ in range(reps):
        x = sd * rng.standard_normal((n, 1))
        f = x + x**2
        fc = (f - f.mean(0)) * n / (n - 1)
        out = cross_term(lambda lo, hi: scores("bias", x[lo:hi], 0.0, np.array([sd]), Sinv),
                         lambda lo, hi: scores("spread", x[lo:hi], 0.0, np.array([sd]), Sinv), n, fc, M, batch=7)
        T.append(out["T"][0]), Tn.append(out["T_naive"][0])
    T, Tn = np.array(T), np.array(Tn)
    se = T.std() / np.sqrt(reps)
    assert abs(T.mean() - exact) < 3 * se
    assert abs(Tn.mean() - exact) > 3 * se  # the uncorrected estimator is biased


def test_cross_term_two_buses_nonsymmetric_M():
    # independent buses, f = x1 + 2 x2 + x1^2 + 0.5 x2^2: g_b = [sd1, 2 sd2], g_s = [2 sd1^2, sd2^2].
    # M is non-symmetric, so M vs M^T matters in the noise term W and in the influence (hence in se_T).
    sd = np.array([1.5, 0.8])
    M = np.array([[0.3, 0.1], [-0.2, 0.4]])
    gb, gs = np.array([sd[0], 2 * sd[1]]), np.array([2 * sd[0]**2, sd[1]**2])
    exact = 2 * gb @ M @ gs
    assert abs(exact - 2 * gb @ M.T @ gs) > 1.0
    Sinv = np.diag(1 / sd**2)
    n, reps = 400, 1500
    rng = np.random.default_rng(11)
    T, seT = [], []
    for _ in range(reps):
        x = sd * rng.standard_normal((n, 2))
        f = (x[:, 0] + 2 * x[:, 1] + x[:, 0]**2 + 0.5 * x[:, 1]**2)[:, None]
        fc = (f - f.mean(0)) * n / (n - 1)
        out = cross_term(lambda lo, hi: scores("bias", x[lo:hi], 0.0, sd, Sinv),
                         lambda lo, hi: scores("spread", x[lo:hi], 0.0, sd, Sinv), n, fc, M, batch=13)
        T.append(out["T"][0]), seT.append(out["se_T"][0])
    T = np.array(T)
    assert abs(T.mean() - exact) < 3 * T.std() / np.sqrt(reps)
    assert abs(np.mean(seT) / T.std() - 1) < 0.2  # analytic se(T) tracks the empirical sd of T
