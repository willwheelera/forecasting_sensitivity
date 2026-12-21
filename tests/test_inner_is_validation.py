import numpy as np
import pytest

from experiments import inner_is_validation as iv


@pytest.mark.slow
def test_synthetic_nested_matches_exact(monkeypatch):
    """Noise-corrected nested variance of T over draws agrees with the exact one (ratio near 1) at reduced B and REPS."""
    monkeypatch.setattr(iv, "B", 40)
    monkeypatch.setattr(iv, "REPS", 3)
    df, _ = iv.run_synthetic()
    r = ((df.nested_var - df.noise_strat) / df.exact_var).groupby([df.E, df.bus]).mean()
    assert (r.between(0.6, 1.4)).all(), r
    assert (df.dropped == 0).all()


def test_scan_covers_every_event_row():
    """Each bus's scan includes all its event rows (bus B's line row (e1 - e2)/sqrt2 was missing; heavy weights fell on it)."""
    UB, scans, _ = iv.setup()
    for U, (V, loc, _) in zip(UB, scans):
        for u in U:
            assert np.any(np.all(np.isclose(V, u), 1)), u


@pytest.mark.slow
def test_noise_check_ratio_and_bias_at_R1000():
    """At R = 1000 (8 theta, 200 inner seeds each): var over seeds of T / mean stratified noise near 1 per bus (was 1.5 for bus B without
    the line row). Bias of mean T against T_exact in units of se = sqrt(se_T^2 + se_exact^2): the self-normalised T keeps an O(1/R) bias,
    ~7% at R = 100, so ~0.7% here, which is 3-5 pooled se per bus (14 of 16 rows above T_exact); the bounds allow that, not a proposal defect."""
    UB, scans, oms = iv.setup()
    d, mu, s = iv.noise_check(UB, scans, oms, R_=1000, n_theta=8, n_seed=200, return_theta=True)
    e = np.random.default_rng([iv.BASE, 0]).standard_normal((400_000, 3))
    ref = np.array([iv.T_exact(mu[i], s[i], UB["AB".index(b)], e, return_se=True) for i, b in zip(d.theta, d.bus)])
    r = (d.var_T / d.noise_strat).groupby(d.bus).mean()
    assert r.between(0.85, 1.2).all(), r
    diff, v = d.mean_T - ref[:, 0], d.se_T**2 + ref[:, 1] ** 2
    z = diff / np.sqrt(v)
    assert (z.abs() < 5).all(), z
    zb = diff.groupby(d.bus).sum() / np.sqrt(v.groupby(d.bus).sum())
    assert (zb.abs() < 6).all(), zb
