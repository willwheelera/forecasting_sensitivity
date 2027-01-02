import numpy as np
from scipy import stats

from experiments import bus_ranking as br


def test_groups_and_metrics():
    rng = np.random.default_rng(0)
    a, b = rng.uniform(10, 50, 200), rng.uniform(10, 50, 200)
    P = np.vstack([[20.0, 20.0, 30.0, 20.0], np.c_[a, a, b, a]])
    inv, rep = br.price_groups(P)
    assert len(rep) == 2 and inv[0] == inv[1] == inv[3] != inv[2]
    lam = np.c_[np.arange(1.0, 101.0), np.full(100, 7.0)]
    assert np.allclose(br.tail_mean(lam), [(91 + 100) / 2, 7.0])
    d = br.group_metrics(lam, np.array([0.0, 7.0]))
    assert np.allclose(d.mean_rise, [50.5, 0.0]) and np.allclose(d.sd, [lam[:, 0].std(ddof=1), 0.0])
    assert np.isclose(d.mean_rise_se[0], lam[:, 0].std(ddof=1) / 10) and d.tail_se[1] == 0.0 and d.sd_se[1] == 0.0
    assert list(d.rank_mean_rise) == [1, 2] and br.within_one_se(lam, d, "mean_rise") == 1


def test_normal_se():
    n, sig = 20000, 3.0
    lam = np.random.default_rng(1).normal(5.0, sig, (n, 1))
    d = br.group_metrics(lam, np.zeros(1))
    assert abs(d.sd_se[0] / (sig / np.sqrt(2 * n)) - 1) < 0.1
    # asymptotic se of the tail mean T = E[X | X > c]: sd(c + (X - c)_+ / 0.1) / sqrt(n), by quadrature
    z = np.linspace(-8, 8, 400001)
    c = 5.0 + sig * stats.norm.ppf(0.9)
    f = c + np.maximum(5.0 + sig * z - c, 0) / 0.1
    w = stats.norm.pdf(z) * (z[1] - z[0])
    se = np.sqrt((w * f ** 2).sum() - (w * f).sum() ** 2) / np.sqrt(n)
    assert abs(d.tail_se[0] / se - 1) < 0.1
    assert abs(d.tail_se[0] / br.boot_se(lam, np.random.default_rng(2), 200) - 1) < 0.2


def test_paired():
    x = np.random.default_rng(3).normal(0, 5, 500)
    lam = np.c_[x + 3.0, x]  # perfectly correlated, offset by a constant
    d = br.group_metrics(lam, np.zeros(2))
    for k in br.METRICS:
        assert np.allclose(br.paired_se_to_top(lam, d, k), 0, atol=1e-9)
    assert br.within_one_se(lam, d, "mean_rise") == 1  # unpaired se would count both


def test_forecast_row_splits_group():
    s = np.random.default_rng(4).uniform(10, 50, 100)
    P = np.vstack([[20.0, 25.0], np.c_[s, s]])
    inv, rep = br.price_groups(P)
    assert len(rep) == 2 and inv[0] != inv[1]
