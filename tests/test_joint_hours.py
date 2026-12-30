import numpy as np
import pandas as pd
from scipy import stats

from lmpsens import copula as cop
from lmpsens import joint_hours as jh
from lmpsens import zone_theta as zth


def toy_model(k=3):
    R = np.array([[1, .5, .2], [.5, 1, .4], [.2, .4, 1]])[:k, :k]
    return dict(sd=np.array([10., 20., 5.])[:k], R=R, nu=np.full(k, 6.0), g=np.array([.1, 0., -.1])[:k], b=np.zeros(k))


def test_ar1_weights_covariance():
    A = jh.ar1_weights(0.8, 5)
    C = A @ A.T
    assert np.allclose(C, 0.8 ** np.abs(np.subtract.outer(np.arange(5), np.arange(5))))


def test_block_hour0_matches_single_hour_and_lag1():
    m, n, rho = toy_model(), 40000, 0.9
    tab = cop.shape_table(m["nu"], m["g"])
    b, s = np.array([.1, 0., -.2]), 1.2
    x = jh.block_errors(np.random.default_rng(5), m, b, s, tab, n, 4, rho)
    assert x.shape == (n, 4, 3)
    x1 = zth.draw_errors(np.random.default_rng(5), m, b, s, tab, np.linalg.cholesky(m["R"]), n)
    assert np.allclose(x[:, 0], x1)  # same seed: hour 0 is the single-hour draw
    for h in range(1, 4):  # every hour has the single-hour marginals and between-bus correlation
        assert np.allclose(x[:, h].mean(0), x1.mean(0), atol=0.05 * m["sd"] * 3)
        assert np.allclose(x[:, h].std(0), x1.std(0), rtol=0.05)
        assert np.allclose(np.corrcoef(x[:, h].T), np.corrcoef(x1.T), atol=0.03)
    rs = stats.spearmanr(x[:, 0], x[:, 1]).statistic  # rank corr of the same bus in hours 0, 1 = (6/pi) asin(rho/2)
    assert np.allclose(np.diag(rs[:3, 3:]), 6 / np.pi * np.arcsin(rho / 2), atol=0.01)
    rs = stats.spearmanr(x[:, 0], x[:, 3]).statistic
    assert np.allclose(np.diag(rs[:3, 3:]), 6 / np.pi * np.arcsin(rho ** 3 / 2), atol=0.015)


def test_battery_stats_rule():
    lam = np.array([[1., 5., 6., 7.], [1., 1., 1., 9.], [1., 1., 1., 1.], [5., 1., 5., 5.]])
    st = jh.battery_stats(lam, 4.0, 8.0)
    assert np.allclose(st["none"], [0, 0, 1, 0]) and np.allclose(st["spike"], [0, 1, 0, 0])
    # row 0: hours 1, 2; row 1: hour 3 plus forced hour 2 (last unused); row 2: hours 3, 2; row 3: first two above c0, hours 0 and 2
    assert np.allclose(st["rev"], [11., 10., 2., 10.])


def test_block_is_matches_plain():
    m, rho, H = toy_model(), 0.9, 4
    tab = cop.shape_table(m["nu"], m["g"])
    mod = (np.array([.1, 0., -.2]), 1.1, m["nu"], m["g"])
    props = [dict(U=np.eye(3)[[j]], xs=np.eye(3)[[j]] * m["sd"][j] * 2.0, omega=np.ones(1), nu=4.0, sc=1.0) for j in (0, 1)]
    x = jh.block_errors(np.random.default_rng(1), m, mod[0], mod[1], tab, 200000, H, rho)[:, :, 0]
    c0, spike = np.quantile(x, 0.9), np.quantile(x, 0.99)
    ref = jh.battery_stats(x, c0, spike)
    xi, w, strat = jh.block_is_draw(np.random.default_rng(2), m, mod, tab, 5000, [7500, 7500], props, rho, H)
    assert xi.shape == (20000, H, 3) and np.all(w <= 20000 / 5000 + 1e-9) and np.bincount(strat).tolist() == [5000, 7500, 7500]
    assert abs(w.mean() - 1) < 0.03
    st = jh.battery_stats(xi[:, :, 0], c0, spike)
    for key in ("none", "spike", "mean", "rev"):
        r = ref[key]
        mu, se = jh.weighted_mean_se(st[key], w)
        assert abs(mu - r.mean()) < 4 * np.hypot(se, r.std() / np.sqrt(len(r))), (key, mu, se, r.mean())


def test_battery_rules_small_example():
    lam_e = np.array([[10., 50., 40., 60.], [10., 20., 20., 20.]])  # c0 = 30
    lam_m = np.array([[5., 11.], [1., 3.]])  # two charging hours, mean 8 and 2
    # d = 1: first hour above 30 sells (50; none -> last hour 20); d = 2: 50 + 40; 20 + 20 (none above, last two hours); d = 4: sum of all
    r1, c1 = jh.duration_net(lam_e, lam_m, 30., 1, eff=0.5)
    r2, c2 = jh.duration_net(lam_e, lam_m, 30., 2, eff=0.5)
    r4, c4 = jh.duration_net(lam_e, lam_m, 30., 4, eff=0.5)
    assert np.allclose(r1, [50, 20]) and np.allclose(r2, [90, 40]) and np.allclose(r4, [160, 70])
    assert np.allclose(c1, [16, 4]) and np.allclose(c2, [32, 8]) and np.allclose(c4, [64, 16])  # d * mean / eff
    s = jh.pair_sums(lam_e)
    assert np.allclose(s[0], [60, 50, 70, 90, 110, 100])
    assert jh.PAIRS[s[0].argmax()].tolist() == [1, 3]


def test_reversal_share_hand():
    V = np.array([40., 100., 120.])
    # K = 50 < V0 = 100: hold at theta0; reversed when V <= 50 -> 1/3. K = 100: V0 > K false: accept; reversed when V > 100 -> 1/3.
    # K = 150: accept; V > 150 never -> 0.
    assert np.allclose(jh.reversal_share(V, 100., np.array([50., 100., 150.])), [1 / 3, 1 / 3, 0.])


def test_coupled_latent_correlation():
    z = np.random.default_rng(1).standard_normal((200000, 3))
    y = jh.coupled_latent(np.random.default_rng(2), z, 0.8)
    assert np.allclose(y.std(0), 1, atol=0.01) and np.allclose((y * z).mean(0), 0.8, atol=0.01)


def test_hourly_scaling():
    from experiments import grid_cases as gc
    from lmpsens import matpower as mp

    assert gc.charging_hours() == (10, 11)
    for case in ("texas2k", "ny"):
        hrs = gc.EVENING + gc.charging_hours()
        ratio = gc.zone_load_ratio(case, hrs)
        assert np.allclose(ratio[list(gc.EVENING)].mean(axis=1), 1.0)
        ids = gc._bus_ids(case)
        snap = gc.load_network(case, "iso", 6000 if case == "texas2k" else None)
        sc = {h: gc.hour_inputs(case, h, ids)[0] for h in hrs}
        assert np.allclose(np.mean([sc[h] for h in gc.EVENING], 0), 1.0)
        assert snap is not None
    cf = np.array([gc.hour_inputs("texas2k", h, gc._bus_ids("texas2k"))[1] for h in gc.EVENING])
    assert np.allclose(cf.mean(0), mp.TEXAS2K_CF["B"], atol=6e-4)


def test_afternoon_model_is_the_12_15_fit():
    """m_mid has the 12-15 cell's raw bias / shapes and sd fraction, the evening correlation structure, and sd = sd_frac x load."""
    import pandas as pd
    from experiments import grid_cases as gc
    from experiments import nested

    c, net, zone_all = gc.load_network("ny")
    m = gc.build_model("ny", "skewt", c, zone_all)
    mm = gc.afternoon_model(m, "ny")
    raw = pd.read_parquet(gc.ROOT / "results" / "tracker_range" / "ny" / "shifts_12_15.parquet").pivot(index="zone", columns="parameter", values="raw")
    assert np.allclose(mm["b_zone"], raw.loc[m["zones"], "b"])
    assert not np.allclose(mm["b_zone"], m["b_zone"])
    assert np.allclose(mm["R"], m["R"])
    assert np.allclose(mm["sd"] / m["sd"], (mm["sd_frac"] / m["sd_frac"])[m["zone"]], rtol=1e-6)


def test_within_sd_hand_and_is():
    from experiments import joint_hours as ej

    f = np.array([0.0, 2.0, 4.0, 6.0])
    sd, se = ej.within_sd(f, None)
    assert abs(sd - np.sqrt(5.0)) < 1e-12  # plain: population sd of the rows
    rng = np.random.default_rng(0)
    y = rng.normal(0, 2, 40000)  # proposal N(0, 2^2) for the target N(0, 1): weights p / q
    w = (np.exp(-y ** 2 / 2) / np.sqrt(2 * np.pi)) / (np.exp(-y ** 2 / 8) / np.sqrt(8 * np.pi))
    sd, se = ej.within_sd(y, w)
    assert abs(sd - 1.0) < 4 * se + 0.02


def test_between_sd_removes_noise():
    x = np.array([0., 2., 4.])  # var 4
    assert np.isclose(jh.between_sd(x, np.full(3, 1.0)), np.sqrt(3))
    assert jh.between_sd(x, np.full(3, 5.0)) == 0.0


def test_hold_commit_evpi_by_hand():
    V = np.array([0., 10.])  # Vbar 5
    out = jh.hold_commit_evpi(V, np.array([5., 0., 20.]))
    assert np.allclose(out, [(5 + 10) / 2 - 5, 5 - 5, 0.0])


def test_pair_evpi_and_fitted_loss():
    ps = np.array([[4., 0, 0, 0, 0, 0], [0., 4, 0, 0, 0, 0]])  # avg best = 2, per-draw best = 4
    assert np.isclose(jh.pair_evpi(ps), (4 - 2) / 2)
    ps0 = np.array([0., 0, 0, 0, 0, 1.])  # fitted pair 5
    loss, ia, i0 = jh.fitted_pair_loss(ps, ps0)
    assert (ia, i0) == (0, 5) and np.allclose(loss, [2., 0.])


def test_risk_split_ratio():
    r = jh.risk_split_ratio(10., 5., np.array([4, 1]), 1.0)  # a = 25 and 100
    assert np.allclose(r, [0.5, 0.8])
    assert np.isclose(jh.risk_split_ratio(10., 5., 4, 2.0), 50 / 75)


def test_evpi_batched_matches_single():
    rng = np.random.default_rng(0)
    V, ps = rng.normal(size=(3, 50)), rng.normal(size=(3, 50, 6))
    K = np.array([-0.2, 0.3])
    assert np.allclose(jh.hold_commit_evpi(V, K)[1], jh.hold_commit_evpi(V[1], K))
    assert np.allclose(jh.pair_evpi(ps)[2], jh.pair_evpi(ps[2]))
    assert np.allclose(jh.hold_commit_evpi(V, V.mean(-1)[:, None])[:, 0], [jh.hold_commit_evpi(v, np.array([v.mean()]))[0] for v in V])


def test_simex_extrapolate_exact_polynomial():
    lams = np.arange(4.0)
    curve = np.stack([2 + 3 * lams + 0.5 * lams ** 2, 1 - lams], 1)
    assert np.allclose(jh.simex_extrapolate(lams, curve, 2), [2 - 3 + 0.5, 2])
    assert np.allclose(jh.simex_extrapolate(lams, curve[:, 1], 1), 2)


def test_simex_evpi_recovers_known_evpi():
    """True hold values N(0, 1): EVPI at K = mean is 1/sqrt(2 pi) = 0.399 (here the exact value of the noise-free draws); the noisy
    estimates (se 0.7) give a raw EVPI about 20 % high, the extrapolation brings it back. Pair case: 6 pairs, known true sums."""
    rng = np.random.default_rng(1)
    n, se0 = 20000, 0.7
    Vt = rng.normal(size=n)
    truth = jh.hold_commit_evpi(Vt, Vt.mean(-1, keepdims=True))[0]
    x, se = (Vt + se0 * rng.standard_normal(n))[:, None], np.full((n, 1), se0)
    fn = lambda X: jh.hold_commit_evpi(X[..., 0], X[..., 0].mean(-1)[..., None])[..., 0]
    raw, lin, quad = jh.simex_evpi(fn, x, se, jh.hour_noise(rng, 20, n, 1))
    assert raw > 1.15 * truth and abs(quad - truth) < 0.04 * truth and abs(lin - truth) > abs(quad - truth)
    H = rng.normal(size=(n, 4)) * 1.5 + np.array([1.0, 2.0, 0.5, 1.5])
    ses = np.full((n, 4), 1.2)
    truth_p = jh.pair_evpi(jh.pair_sums(H))
    raw, lin, quad = jh.simex_evpi(lambda X: jh.pair_evpi(jh.pair_sums(X)), H + ses * rng.standard_normal((n, 4)), ses, jh.hour_noise(rng, 20, n, 4))
    assert raw > 1.1 * truth_p and abs(quad - truth_p) < 0.06 * truth_p


def test_daylag_table_recovers_ar1(tmp_path, monkeypatch):
    from experiments import joint_hours as jhx

    rng = np.random.default_rng(3)
    rows = []
    for yr in (2018, 2019, 2020):
        days = pd.date_range(f"{yr}-06-01", f"{yr}-08-31")
        for h in jhx.HOURS:
            e = np.zeros(len(days))
            for i in range(1, len(days)):  # AR(1) over days, phi 0.5
                e[i] = 0.5 * e[i - 1] + np.sqrt(0.75) * rng.standard_normal()
            rows.append(pd.DataFrame(dict(t=days + pd.Timedelta(hours=h), zone="A", error=e + 5.0 * (yr - 2018))))
    (tmp_path / "data").mkdir()
    pd.concat(rows).to_parquet(tmp_path / "data" / "nyiso_errors.parquet")
    monkeypatch.setattr(jhx, "ROOT", tmp_path)
    t = jhx.daylag_table("nyiso", lag=1)
    assert list(t.index) == [2018, 2019, 2020] and abs(t.values.mean() - 0.5) < 0.1  # year mean shifts do not matter
    assert abs(jhx.daylag_table("nyiso", lag=2).values.mean() - 0.25) < 0.1
