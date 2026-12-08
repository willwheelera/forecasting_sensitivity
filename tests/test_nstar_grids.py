import numpy as np

from experiments import nstar_grids as ng


def test_deconvolved_variance_and_nstar_known():
    # Qbar_b = mu_b + inner noise, mu_b ~ N(0, 4) (sigma_dist = 2), inner sd 3 per sample, R = 1000: var1 = 9 -> n* = 9/4
    rng = np.random.default_rng(5)
    B, R = 4000, 1000
    Qbar = rng.normal(0, 2, B) + rng.normal(0, 3 / np.sqrt(R), B)
    s2 = np.full(B, 9.0)
    v, se = ng.deconvolved_var(Qbar, s2, R)
    assert abs(v - 4) < 4 * se
    _, _, n, _, _, _ = ng.nstar_b(9.0, Qbar, s2, R, np.random.default_rng(1), n_boot=50)
    assert abs(n - 9 / 4) < 0.3


def test_binary_var():
    assert abs(ng.binary_var(np.array([1, 0, 0, 0.0])) - 0.1875) < 1e-12


def test_tail_mean_var_matches_replication_variance_exponential():
    # Exp(1), c = 1: T = c + E[X - c | X > c] = 2 (memoryless); single-sample variance = 1 / P = e
    rng = np.random.default_rng(11)
    n, reps, c = 20000, 400, 1.0
    X = rng.exponential(1.0, (reps, n))
    T = np.array([ng.T0(x, c) for x in X])
    assert abs(T.mean() - 2) < 4 * T.std() / np.sqrt(reps)
    rep_var = n * T.var(ddof=1)  # replication variance of T0 times n
    est = np.mean([ng.tail_mean_var(x, c) for x in X[:50]])
    assert abs(est - np.e) < 0.1 * np.e
    assert abs(rep_var - est) < 0.25 * est
