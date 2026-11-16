"""The between-year sd (tau) of experiments/nyiso_params recovers known parameter variation.

Synthetic errors (nyiso_params.synthetic): 11 zones, 12 years, AR(1) within each day (hourly autocorrelation 0.9), Gaussian.
Each calendar year draws b ~ N(0.5, 0.3) and log s ~ N(log 0.05, 0.15) per zone; skew and kurtosis are 0 and
constant, so their tau should be near 0. Sampling noise is subtracted, so tau must not absorb it.
"""

import numpy as np
from experiments import nyiso_params as npar


def test_tau_recovers_known_variation():
    df, tau_b, tau_s = npar.synthetic()
    days, n, pw, A, C = npar.daily_sums(df)
    par = npar.estimate(days, n, pw, A, C, n_boot=100, rng=np.random.default_rng(0))
    var = npar.variation(par)
    v = var[(var.grouping == "month") & (var.block == "all")]  # months align with the synthetic years
    tb = npar.pooled(v[v.parameter == "b"], "tau2")
    ts = npar.pooled(v[v.parameter == "log_s"], "tau2")
    assert abs(tb - tau_b) < 0.05, tb
    assert abs(ts - tau_s) < 0.025, ts
    assert npar.pooled(v[v.parameter == "skew"], "tau2") < 0.1
    assert npar.pooled(v[v.parameter == "rho"], "tau2") < 0.04


def test_t_mle_matches_scipy():
    """Grid MLE of 1/nu on standardised iid data agrees with scipy's full (location, scale, nu) MLE."""
    import scipy.stats
    rng = np.random.default_rng(0)
    for nu in (4.0, 8.0):
        x = rng.standard_t(nu, 5000)
        u = npar.argmax_u(npar.t_logpdf((x - x.mean()) / x.std(), npar.U_GRID).sum(0))
        assert abs(u - 1 / scipy.stats.t.fit(x)[0]) < 0.01, (nu, u)
    z = rng.standard_normal(5000)
    assert npar.argmax_u(npar.t_logpdf((z - z.mean()) / z.std(), npar.U_GRID).sum(0)) < 0.02


def test_pooled_tail_recovers_nu():
    """1/nu pooled over years recovers nu = 8 when heavy hours come in whole days (synthetic nu option)."""
    df, _, _ = npar.synthetic(nu=8.0, tau_b=0.0, tau_s=0.0)
    days = npar.daily_sums(df)[0]
    pt = npar.pooled_tail(days, npar.tail_loglik(df, days), 50, np.random.default_rng(0))
    x = pt[(pt.block == "all") & (pt.zone != "all") & (pt.period != "year")]
    assert abs(x.value.mean() - 0.125) < 0.015, x.value.mean()
    assert x.se.mean() < 0.02


def test_acf_se_recovers_known_persistence():
    """With an AR(1) across days (synthetic phi_day, w_day), tau_int of b matches the exact value from
    synthetic_daily_acov, and the autocorrelation-based se of b and log_s in month cells matches the actual spread
    of the estimates over cells (true values constant). The 1-day bootstrap alone is far too small."""
    df, _, _ = npar.synthetic(phi_day=0.7, w_day=0.5, b0=0.0, tau_b=0.0, tau_s=0.0)
    days, n, pw, A, C = npar.daily_sums(df)
    par, acf, tau = npar.acf_se(days, n, pw, A, C, None, n_boot=50, rng=np.random.default_rng(0))
    acov = npar.synthetic_daily_acov(0.9, 0.7, 0.5, kmax=3000)
    exact = {"b": 1 + 2 * acov[0, 1:].sum() / acov[0, 0], "log_s": 1 + 2 * acov[1, 1:].sum() / acov[1, 0]}
    for p in exact:
        t = tau[(tau.parameter == p) & (tau.block == "all")].tau_int.iloc[0]
        assert abs(t / exact[p] - 1) < 0.12, (p, t, exact[p])
    m = par[(par.grouping == "month") & (par.block == "all")]
    for p in ("b", "log_s"):
        x = m[m.parameter == p]
        emp = x.value.std(ddof=1)
        assert abs(np.sqrt((x.se**2).mean()) / emp - 1) < 0.06, (p, np.sqrt((x.se**2).mean()), emp)
        assert np.sqrt((x.se_iid**2).mean()) < 0.8 * emp


def test_var_mean_factor():
    """f(n) of an AR(1) ACF matches the brute-force variance of a mean of n correlated values."""
    a, n = 0.6, 20
    r = a ** np.arange(1, 40)
    S = a ** np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    assert abs(npar.var_mean_factor(r, n) - S.sum() / n) < 1e-12
