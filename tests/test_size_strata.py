"""experiments/size_strata.py: predicted se against closed forms for Gaussian strata, the inner-size rule, rounding, and
nested.py --R-strata-from."""
import json

import numpy as np

from experiments import nested
from experiments import size_strata as ss


def gauss_strata(rng, B=400_000, R0=600):
    """Plain draws with stratum means m_h, outer variances v_h and constant inner variance s2 / R0 (exact moments known)."""
    W = np.full(4, 0.25)
    m, v, s2 = np.array([1.0, 2.0, 3.0, 6.0]), np.array([0.1, 0.2, 0.4, 2.0]), np.array([4.0, 4.0, 9.0, 30.0])
    h = rng.integers(0, 4, B)
    Y = m[h] + np.sqrt(v[h]) * rng.standard_normal(B) + np.sqrt(s2[h] / R0) * rng.standard_normal(B)
    return W, m, v, s2, h, Y[:, None], s2[h][:, None]


def direct_nested(rng, W, m, v, s2, nh, Rh, reps):
    """sd over reps of the strata run's mean and sigma_dist^2 for Gaussian strata, simulated directly: outer mu ~ N(m_h, v_h), inner
    Qbar = mu + N(0, s2_h / R_h), s2hat_h = s2_h chi2_{R_h - 1} / (R_h - 1); weights W_h / n_h, sigma^2 = weighted var - weighted mean s2hat / R_h."""
    mu = np.concatenate([m[k] + np.sqrt(v[k]) * rng.standard_normal((reps, nh[k])) for k in range(4)], 1)
    Rd, s2d, w = np.repeat(Rh, nh), np.repeat(s2, nh), np.repeat(W / nh, nh)
    y = mu + np.sqrt(s2d / Rd) * rng.standard_normal(mu.shape)
    s2h = s2d * rng.chisquare(Rd - 1, mu.shape) / (Rd - 1)
    mean = (w * y).sum(1)
    sig2 = (w * (y - mean[:, None]) ** 2).sum(1) / (1 - (w**2).sum()) - (w * s2h / Rd).sum(1)
    return mean.std(ddof=1), sig2.std(ddof=1)


def test_predict_se_matches_direct_nested_simulation():
    """predict_se, run on plain draws at R0 = 600, against a direct simulation of the stratified nested design with per stratum noise
    at R_h much smaller than R0 (the closed form missed the s2 estimation noise and the fourth moment of the inner noise there)."""
    rng = np.random.default_rng(20261209)
    R0 = 600
    W, m, v, s2, h, Y, S2 = gauss_strata(rng, R0=R0)
    nh, Rh = np.array([100, 200, 300, 900]), np.array([52, 52, 100, 500])
    se = ss.predict_se(Y, S2, h, W, nh, Rh, R0, reps=400)[0]
    mu = W @ m
    sig2 = W @ (v + (m - mu) ** 2)
    dm, ds = direct_nested(rng, W, m, v, s2, nh, Rh, 4000)
    assert np.isclose(se[0], dm / mu, rtol=0.1)
    assert np.isclose(se[1], ds / (2 * sig2), rtol=0.1)
    tiny = ss.predict_se(Y, S2, h, W, nh, np.array([8, 8, 8, 8]), R0, reps=400)[0]  # small R_h: the inner noise dominates
    dm, ds = direct_nested(rng, W, m, v, s2, nh, np.array([8, 8, 8, 8]), 4000)
    assert np.isclose(tiny[1], ds / (2 * sig2), rtol=0.12)


def test_noisy_draws_moments():
    """Added inner noise has variance s2 (1/R_h - 1/R0) and s2hat is unbiased, for Gaussian and Bernoulli rows; no noise at R_h >= R0."""
    rng = np.random.default_rng(3)
    R0, Rh, N = 600, 60, 400_000
    y = np.tile([0.2, 0.2], (1, N, 1))
    s2 = np.tile([0.3, 0.3], (1, N, 1))  # second row: a probability p = 0.2 with scaled Bernoulli variance 0.3 (p (a - p) = s2)
    v, s2h = ss.noisy_draws(y, s2, Rh, R0, np.array([False, True]), rng)
    assert np.allclose((v - y).var(1)[0], 0.3 * (1 / Rh - 1 / R0), rtol=0.03)
    assert np.allclose(s2h.mean(1)[0], 0.3, rtol=0.03)
    assert np.allclose((v - y).mean(1)[0], 0, atol=1e-3)
    v0, _ = ss.noisy_draws(y, s2, R0, R0, np.array([False, True]), rng)
    assert np.array_equal(v0, y)


def test_inner_R_and_rounding():
    rng = np.random.default_rng(1)
    R0 = 600
    W, m, v, s2, h, Y, S2 = gauss_strata(rng, B=100_000, R0=R0)
    sig2 = np.var(Y, ddof=1) - S2.mean() / R0
    assert np.allclose(ss.inner_R(Y, S2, h, R0, 4)[0], s2 / (0.01 * sig2))
    assert ss.round_R(np.array([7, 25, 103, 531])).tolist() == [52, 52, 104, 532]


def test_R_strata_from(tmp_path):
    (tmp_path / "strata_sizing.json").write_text(json.dumps(dict(K=4, n=3000, Rh=[52, 52, 104, 532], nh=[1, 2, 3, 4])))
    args = nested.parser().parse_args(["--case", "ny", "--R-strata-from", str(tmp_path)])
    nested.apply_sizing(args)
    assert (args.R_strata, args.strata_n, args.strata_K, args.strata_from) == ("52,52,104,532", 3000, 4, str(tmp_path))


def test_fit_time_fallback():
    """Rule 4: the se choice stands when it fits; else the largest n that fits; else the smallest n; each with WARNING lines."""
    grid = (2000, 3000, 4000)
    assert ss.fit_time(grid, [False, True, True], [1, 2, 3], 10) == (3000, [])
    assert ss.fit_time(grid, [False, False, False], [1, 2, 3], 10) == (4000, [])  # none met: largest n
    n, w = ss.fit_time(grid, [False, False, True], [5, 8, 12], 10)  # 4000 meets but is too slow: 3000 is the largest that fits
    assert n == 3000 and len(w) == 1 and w[0].startswith("WARNING")
    n, w = ss.fit_time(grid, [False, False, False], [5, 8, 12], 10)
    assert n == 3000 and len(w) == 1
    n, w = ss.fit_time(grid, [True, True, True], [11, 12, 13], 10)  # nothing fits: smallest n, two warnings
    assert n == 2000 and len(w) == 2


def test_plain_rate(tmp_path):
    """Solves/s from the last progress line of the plain run's log; RATE constant without a log."""
    d = tmp_path / "run"
    d.mkdir()
    assert ss.plain_rate(d, "ny") == (ss.RATE["ny"], "RATE constant")
    (tmp_path / "run.log").write_text("nested all: draws 8/24, 800 solves, 8 s, ETA 15 s\nnested all: draws 24/24, 2400 solves, 19.5 s, ETA 0 s\n")
    assert np.isclose(ss.plain_rate(d, "ny")[0], 2400 / 19.5)


def test_sizing_md_reports_wall_and_warnings():
    """sizing.md carries the predicted wall time, solve rate, timeout and the WARNING lines of rule 4."""
    res = dict(c=1.0, Rh=np.array([52, 52, 196, 720]), n=3000, nh=np.array([200, 1100, 400, 1300]), met=False, solves=2.0e6, R0=40,
               R_rows=np.ones((2, 4)), se=np.full((2, 2), 0.01), wall=15000.0, rate=250.0, rate_src="x.log", setup=1200.0,
               timeout=21600.0, warn=["WARNING: size_strata: test"], stop=None,
               drivers=[dict(row="a", R=40.0, med=1.0, sig2=1.0)] * 3 + [dict(row="b", R=718.2, med=2.0, sig2=0.5)],
               tried=[(0.5, [52] * 4, 2000, [1, 2, 3, 4], 0.03, 0.04, 9000.0), (1.0, [52, 52, 196, 720], 3000, [200, 1100, 400, 1300], 0.025, 0.03, 15000.0)])
    txt = "\n".join(ss.sizing_md("texas2k", "d", res, ["a", "b"], ["a", "b"], 2.5))
    assert "predicted wall 4.17 h" in txt and "250 solves/s" in txt and "timeout 21600 s" in txt
    assert "**WARNING: size_strata: test**" in txt and "| c 1 | [52, 52, 196, 720] | 3000 |" in txt
    assert ss.c_label(0.5, [10, 20, 30, 40]) == "R_h at floor" and ss.c_label(1.0, [10, 20, 30, 60]) == "c 1"


def test_driver_rows_and_stop(tmp_path):
    """Driving row per stratum (argmax of R_rows) in sizing.md; R_h > R0 gives a STOP line naming it, both files written, and a
    nonzero SystemExit."""
    import pytest

    R_rows = np.array([[40.0, 60.0, np.nan], [30.0, 900.0, np.nan]])
    med, sig2 = np.array([[4.0, 6.0, 1.0], [3.0, 90.0, 1.0]]), np.array([10.0, 10.0])
    drv = ss.driver_rows(R_rows, med, sig2, ["E[λ0]", "P(shed)"])
    assert [d["row"] for d in drv] == ["E[λ0]", "P(shed)", None] and drv[1]["R"] == 900.0 and drv[1]["med"] == 90.0
    Rh = ss.round_R(np.array([40.0, 900.0, 10.0]))
    assert ss.stop_line(np.array([52, 52, 52]), 600, drv) is None
    stop = ss.stop_line(Rh, 600, drv)
    assert stop.startswith("STOP") and "h1: R_h 900 from P(shed)" in stop and "median s2 90" in stop and "h0" not in stop
    res = dict(Rh=Rh, n=2000, nh=np.array([500, 500, 1000]), met=True, solves=1e6, R0=600, R_rows=R_rows, se=np.zeros((1, 2)),
               wall=1.0, rate=1.0, rate_src="x", setup=0.0, timeout=1.0, warn=[], stop=stop, drivers=drv,
               c=1.0, tried=[(1.0, [52, 52, 52], 2000, [500, 500, 1000], 0.01, 0.01, 1.0)])
    md = ss.sizing_md("ny", "d", res, ["E[λ0]"], ["E[λ0]", "P(shed)"], 2.5)
    assert f"**{stop}**" in md and "| h1 | 900 | P(shed) | 900 |" in md
    with pytest.raises(SystemExit) as e:
        ss.write_outputs(tmp_path, dict(stop=stop), md, stop)
    assert e.value.code != 0
    assert (tmp_path / "sizing.md").read_text().count("STOP") == 1 and json.loads((tmp_path / "strata_sizing.json").read_text())["stop"] == stop
    ss.write_outputs(tmp_path, dict(stop=None), md, None)  # no stop: returns


def test_choose_old_pshed_sets_R_h():
    """The 2026-12-09 rule: P(shed) needing a larger R than the E rows sets R_h, as it did then."""
    import pandas as pd

    rng = np.random.default_rng(5)
    B, R0, K = 4000, 600, 4
    h = rng.integers(0, K, B)
    z = rng.standard_normal((B, 1))
    from scipy import stats
    from lmpsens import outer_strata as os_
    h = os_.strata_of(z[:, 0], stats.norm.ppf(np.arange(1, K) / K))
    eq = 5.0 * z[:, 0] + 0.2 * rng.standard_normal(B)
    ps = 0.5 * z[:, 0] + 0.2 * rng.standard_normal(B)
    rows = []
    for q, y, s2 in (("E[λ0]", eq, 4.0), ("P(shed)", ps, 40.0)):  # P(shed): small spread, large inner variance
        rows.append(pd.DataFrame(dict(draw=np.arange(B), q=q, Qbar=y, s2=s2, R=R0)))
    per = pd.concat(rows)
    res = ss.choose_old(per, z, np.array([1.0]), ["E[λ0]", "P(shed)"], ["E[λ0]", "P(shed)"], n_grid=(2000,))
    assert res["R_rows"][1].min() > 5 * res["R_rows"][0].max()  # P(shed) would need far more
    assert np.array_equal(res["Rh"], ss.round_R(res["R_rows"][1]))
    assert all(d["row"] == "P(shed)" for d in res["drivers"])


def synthetic_plain(rng, B=4000, R0=600, K=4):
    """Plain draws of two rows (E[λ0], P(shed)) with outer spread growing with the stratum variable and inner variance large in the
    top stratum; returns per (long table), z (B, 1)."""
    import pandas as pd
    z = rng.standard_normal((B, 1))
    rows = []
    for q, a, s2 in (("E[λ0]", 3.0, 30.0), ("P(shed)", 0.3, 0.02)):
        y = 10.0 + a * z[:, 0] + 0.5 * a * np.exp(0.5 * z[:, 0]) * rng.standard_normal(B) + np.sqrt(s2 * np.exp(z[:, 0]) / R0) * rng.standard_normal(B)
        rows.append(pd.DataFrame(dict(draw=np.arange(B), q=q, Qbar=y, s2=s2 * np.exp(z[:, 0]), R=R0)))
    return pd.concat(rows), z


def test_choose_meets_targets_and_is_cheaper_than_old_rule():
    """With a feasible design, the search returns one meeting both se targets (re-checked with predict_se) at fewer solves than
    the old rule's (inner sd 0.1 sigma_dist) on the same plain draws."""
    per, z = synthetic_plain(np.random.default_rng(7))
    rows = ["E[λ0]", "P(shed)"]
    wall_of = lambda nh, Rh: float(nh @ Rh) / 100.0
    new = ss.choose(per, z, np.array([1.0]), rows, rows, wall_of=wall_of)
    old = ss.choose_old(per, z, np.array([1.0]), rows, rows, wall_of=wall_of)
    assert new["met"] and not new["warn"] and new["stop"] is None
    assert np.nanmax(new["se"][:, 0]) <= ss.SE_MEAN and np.nanmax(new["se"][:, 1]) <= ss.SE_SD
    assert new["wall"] <= old["wall"] and new["wall"] == wall_of(new["nh"], new["Rh"])
    assert all(t[-1] >= new["wall"] - 1e-9 for t in new["tried"] if t[4] <= ss.SE_MEAN and t[5] <= ss.SE_SD)  # cheapest meeting one


def test_choose_shortfall_and_time_limit(monkeypatch):
    """A limit nothing meets the targets within takes the smallest shortfall that fits, with a WARNING; a limit nothing fits gives two."""
    per, z = synthetic_plain(np.random.default_rng(8))
    rows = ["E[λ0]", "P(shed)"]
    wall_of = lambda nh, Rh: float(nh @ Rh)
    monkeypatch.setattr(ss, "SE_MEAN", 1e-3)  # unreachable target
    lim = 5e5
    tight = ss.choose(per, z, np.array([1.0]), rows, rows, wall_of=wall_of, limit=lim)
    assert tight["wall"] <= lim and not tight["met"] and len(tight["warn"]) >= 1 and tight["warn"][0].startswith("WARNING")
    none = ss.choose(per, z, np.array([1.0]), rows, rows, wall_of=wall_of, limit=1.0)
    assert len(none["warn"]) >= 2


def test_pick_design_prefers_cheapest_meeting():
    wE, wS = np.array([[0.03, 0.01], [0.01, 0.01]]), np.array([[0.03, 0.03], [0.03, 0.03]])
    wall = np.array([[1.0, 5.0], [3.0, 2.0]])
    assert ss.pick_design(wE, wS, wall, 10.0)[:3] == (1, 1, True)
    assert ss.pick_design(wE, wS, wall, 4.0)[:3] == (1, 1, True)
    assert ss.pick_design(wE, wS, wall, 1.5)[:3] == (0, 0, False) and len(ss.pick_design(wE, wS, wall, 1.5)[3]) == 1


def test_choose_stop_when_Rh_exceeds_R0():
    """R_h above the plain run's R0 (large inner variance: m_h c > R0) still sets the STOP line."""
    per, z = synthetic_plain(np.random.default_rng(9), R0=40)
    rows = ["E[λ0]", "P(shed)"]
    res = ss.choose(per, z, np.array([1.0]), rows, rows, c_grid=(4.0,), n_grid=(4000, 8000))
    assert res["Rh"].max() > res["R0"] and res["stop"] is not None and res["stop"].startswith("STOP")


def test_worst_sd_per_row_targets(monkeypatch):
    """P rows get their own se(sigma) target: 0.075 on a P row with se 0.075 counts as 1.5 x SE_SD; NaN drops the row."""
    se = np.array([[0.01, 0.04], [0.01, 0.075]])
    isP = np.array([False, True])
    monkeypatch.setattr(ss, "PSHED_SD", None)
    assert np.isclose(ss.worst_sd(se, isP), 0.075)
    monkeypatch.setattr(ss, "PSHED_SD", 0.075)
    assert np.isclose(ss.worst_sd(se, isP), 0.05)
    monkeypatch.setattr(ss, "PSHED_SD", float("nan"))
    assert np.isclose(ss.worst_sd(se, isP), 0.04)


def test_theta_matches_sd_scaled():
    from experiments import nested
    rng = np.random.default_rng(0)
    b = rng.normal(size=(200, 3)) * np.array([1.0, 10.0, 0.01])
    sd = b.std(0, ddof=1)
    assert nested.theta_matches(b + 1e-4 * sd, b)
    assert not nested.theta_matches(b + 0.05 * sd, b)
    assert not nested.theta_matches(b + rng.normal(size=b.shape) * sd * 0.2, b)


def test_backup_resume_exits_on_stop(tmp_path):
    import argparse
    import pytest
    from experiments import nested
    (tmp_path / "strata_sizing.json").write_text(json.dumps(dict(K=4, n=100, Rh=[1, 2, 3, 4], nh=[25] * 4, stop="STOP: R_h above R0")))
    with pytest.raises(SystemExit) as e:
        nested.apply_sizing(argparse.Namespace(R_strata_from=str(tmp_path), strata_from=None, resume=True))
    assert e.value.code == 0
    a = nested.apply_sizing(argparse.Namespace(R_strata_from=str(tmp_path), strata_from=None, resume=False))
    assert a.R_strata == "1,2,3,4"


def test_submit_strata_b_job_parses():
    from experiments.cluster import submit
    assert submit.nested_job("tx_nested_winter_strata_b") == ("tx", ("strata_b",), False)
    assert "tx_nested_winter_strata_b" in submit.INPUTS
