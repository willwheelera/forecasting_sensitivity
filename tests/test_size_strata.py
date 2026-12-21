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


def test_predict_se_matches_closed_form():
    rng = np.random.default_rng(20261209)
    R0 = 600
    W, m, v, s2, h, Y, S2 = gauss_strata(rng, R0=R0)
    nh, Rh = np.array([100, 200, 300, 900]), np.array([52, 52, 100, 500])
    se = ss.predict_se(Y, S2, h, W, nh, Rh, R0)[0]
    mu = W @ m
    vh = v + s2 / Rh  # outer + inner variance of one draw at R_h
    assert np.isclose(se[0], np.sqrt(np.sum(W**2 * vh / nh)) / mu, rtol=0.01)
    # at R_h = R0: var((Y - mu)^2) of N(m_h, v_h) is 2 v_h^2 + 4 v_h (m_h - mu)^2
    v0 = v + s2 / R0
    sig2 = W @ (v0 + (m - mu) ** 2) - W @ s2 / R0
    se0 = ss.predict_se(Y, S2, h, W, nh, np.full(4, R0), R0)[0]
    exact = np.sqrt(np.sum(W**2 * (2 * v0**2 + 4 * v0 * (m - mu) ** 2) / nh)) / (2 * sig2)
    assert np.isclose(se0[1], exact, rtol=0.02)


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
    res = dict(Rh=np.array([52, 52, 196, 720]), n=3000, nh=np.array([200, 1100, 400, 1300]), met=False, solves=2.0e6, R0=40,
               R_rows=np.ones((2, 4)), se=np.full((2, 2), 0.01), wall=15000.0, rate=250.0, rate_src="x.log", setup=1200.0,
               timeout=21600.0, warn=["WARNING: size_strata: test"], stop=None,
               drivers=[dict(row="a", R=40.0, med=1.0, sig2=1.0)] * 3 + [dict(row="b", R=718.2, med=2.0, sig2=0.5)],
               tried=[(2000, [1, 2, 3, 4], 0.03, 0.04, 9000.0), (3000, [200, 1100, 400, 1300], 0.025, 0.03, 15000.0)])
    txt = "\n".join(ss.sizing_md("texas2k", "d", res, ["a", "b"], ["a", "b"], 2.5))
    assert "predicted wall 4.17 h" in txt and "250 solves/s" in txt and "timeout 21600 s" in txt
    assert "**WARNING: size_strata: test**" in txt and "| 2.50 |" in txt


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
               tried=[(2000, [500, 500, 1000], 0.01, 0.01, 1.0)])
    md = ss.sizing_md("ny", "d", res, ["E[λ0]"], ["E[λ0]", "P(shed)"], 2.5)
    assert f"**{stop}**" in md and "| h1 | 900 | P(shed) | 900 |" in md
    with pytest.raises(SystemExit) as e:
        ss.write_outputs(tmp_path, dict(stop=stop), md, stop)
    assert e.value.code != 0
    assert (tmp_path / "sizing.md").read_text().count("STOP") == 1 and json.loads((tmp_path / "strata_sizing.json").read_text())["stop"] == stop
    ss.write_outputs(tmp_path, dict(stop=None), md, None)  # no stop: returns
