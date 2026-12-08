import numpy as np

from experiments.battery_threshold import revenue_curve


def test_revenue_hand_case():
    # prices 10, 20, 40 with weights 1; N = 2, b = 10; c = 15: p = 2/3, T = 30, q = 1 - 1/9 = 8/9, R = 8/9 * 30 + 10/9
    lmp, w = np.array([40.0, 10.0, 20.0]), np.ones(3)
    R = revenue_curve(lmp, w, np.array([15.0, 25.0, 50.0]), N=2, b=10.0)
    np.testing.assert_allclose(R, [8 / 9 * 30 + 10 / 9, (1 - (2 / 3) ** 2) * 40 + (2 / 3) ** 2 * 10, 10.0])
    # bootstrap with counts equal to one each reproduces the plain curve
    Rb = revenue_curve(lmp, w, np.array([15.0, 25.0]), N=2, b=10.0, counts=np.ones((1, 3)))
    np.testing.assert_allclose(Rb[0], R[:2])
    # weights: doubling one sample's weight (mean not 1, but formula is linear in w)
    R2 = revenue_curve(lmp, np.array([1.0, 1.0, 2.0]), np.array([15.0]), N=1, b=0.0)  # p = 3/3, T = (40 + 40) / 3 / 1
    np.testing.assert_allclose(R2, [(40 + 40) / 3])


def test_payoff_sd_enumeration():
    from experiments.battery_threshold import payoff_sd
    lmp, b, c = np.array([10.0, 20.0, 40.0]), 10.0, 15.0
    X = [next((x for x in (a, a2) if x > c), b) for a in lmp for a2 in lmp]  # all 9 equally likely two-hour days
    np.testing.assert_allclose(payoff_sd(lmp, np.ones(3), c, N=2, b=b), np.std(X))


def test_load_nested_theta0_dir(tmp_path):
    import pandas as pd
    from experiments import battery_threshold as bt
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir(), b.mkdir()
    pd.DataFrame(dict(draw=[0, 0], lmp0=[30.0, 40.0])).to_parquet(a / "nested_samples.parquet")
    pd.DataFrame(dict(lmp_1486=[1.0, 2.0, 3.0])).to_parquet(b / "samples.parquet")
    t = bt.load_nested(a, theta0_dir=b)
    assert t[t.draw == -1].lmp.tolist() == [1.0, 2.0, 3.0] and t[t.draw == 0].lmp.tolist() == [30.0, 40.0]


def test_outer_direction_recovers_known_direction():
    from experiments import outer_direction as od
    rng = np.random.default_rng(0)
    w = np.array([1.0, 0.5, 0.0, 0.0, 0.3])

    def run(seed, B=400):
        r = np.random.default_rng(seed)
        X = r.standard_normal((B, 5))
        V = od.OFFSET + np.exp(0.2 + X @ w)
        return pd.DataFrame(dict(zip(od.PARAMS, X.T)), index=range(B)).assign(V=V)
    import pandas as pd
    res = od.analyse([run(1), run(2)], nboot=20)
    assert res["cos"][0] > 0.999
    np.testing.assert_allclose(res["all"]["beta"][1:], w, atol=0.05)
