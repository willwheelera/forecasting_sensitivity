import numpy as np
import pytest

from experiments import corr_tracking as ct
from experiments import spread_tracking as nst


def _hourly(seed, T=40):
    """Random hourly x (T, 24, Z) and its daily means X, Q (T, Z), P (T, P)."""
    rng = np.random.default_rng(seed)
    Z = nst.Z
    x = rng.standard_normal((T, 24, Z)) + 0.5 * rng.standard_normal((T, 24, 1))
    i, j = np.array(nst.PAIRS).T
    return x, x.mean(1), (x**2).mean(1), (x[:, :, i] * x[:, :, j]).mean(1)


def test_product_and_fisher_match_hourly():
    x, X, Q, P = _hourly(1)
    rng = np.random.default_rng(2)
    b = 0.3 * rng.standard_normal(X.shape)
    s = np.exp(0.2 * rng.standard_normal(X.shape))
    z = (x - b[:, None]) / s[:, None]
    i, j = np.array(nst.PAIRS).T
    prod = (z[:, :, i] * z[:, :, j]).mean(1)
    np.testing.assert_allclose(ct.product_obs(X, Q, P, b, s), prod, rtol=1e-10, atol=1e-12)
    r = prod / np.sqrt((z[:, :, i] ** 2).mean(1) * (z[:, :, j] ** 2).mean(1))
    # Fisher z needs only the bias: s_hat cancels within the day
    np.testing.assert_allclose(nst.fisher_obs(X, Q, P, b), np.arctanh(r), rtol=1e-9, atol=1e-10)


@pytest.mark.slow
def test_run_recovers_exact_on_synthetic():
    """Quadratic noise method (the one used on real data), synthetic with a slow bias centred by tracked_bias."""
    from experiments import shape_tracking as nsh
    lookup = nst.rho_lookup(n_days=4000)
    diffs, exact = [], []
    for k in range(3):
        days, obs, truth = nst.synthetic_rho(ct.SYN_SEED + k, lookup, bias=ct.SYN_BIAS)
        est, _ = ct.estimators(days, obs)
        est = {nm: est[nm] for nm in ("long-run", "ewma 90", "curve")}
        r = nsh.run(days, obs, 0, np.random.default_rng(k), truth=truth, noise="quadratic", est=est, reduce=True)
        for key in r["d2"]:
            diffs.append(r["d2"][key][0].mean() - r["exact"][key][0].mean())
            exact.append(r["exact"][key][0].mean())
    diffs, exact = np.array(diffs).reshape(3, -1), np.array(exact).reshape(3, -1)
    m, se = diffs.mean(0), diffs.std(0, ddof=1) / np.sqrt(3)
    assert np.all(np.abs(m) < 0.002 + 3 * se + 0.1 * exact.mean(0))


@pytest.mark.slow
def test_reduce_matches_full():
    from experiments import shape_tracking as nsh
    days, obs, truth = nst.synthetic_rho(ct.SYN_SEED, nst.rho_lookup(n_days=2000))
    est, _ = ct.estimators(days, obs)
    est = {nm: est[nm] for nm in ("long-run", "ewma 90")}
    full = nsh.run(days, obs, 4, np.random.default_rng(0), noise="quadratic", est=est)
    red = nsh.run(days, obs, 4, np.random.default_rng(0), noise="quadratic", est=est, reduce=True)
    for k, v in full["d2"].items():
        np.testing.assert_allclose(red["d2"][k], np.diagonal(v, axis1=1, axis2=2))
        np.testing.assert_allclose(np.stack(red["pooled"][k]), np.stack(nst.pooled_corr(v)))
