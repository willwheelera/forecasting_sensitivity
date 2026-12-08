"""OPF solve counts and reference inputs of the case118 scripts: Cache and Walk solve bookkeeping on a small 118-bus run
(Cache solves exactly once per region it finds; Walk's count includes its forecast solve), the plain-MC solve counts that
case118_is reads from the source summaries, and the reference changes case118_sensitivity reads from step_sizes."""

import numpy as np
import pandas as pd
import pytest

from experiments import case118_is as ci
from experiments import case118_sensitivity as cs
from experiments.case118_sampling import Cache, Regions, Walk
from lmpsens.matpower import pglib_case


def test_cache_and_walk_solve_counts():
    case, net = pglib_case()
    loaded = np.flatnonzero(case.pd > 0)
    P = np.zeros((net.n_bus, len(loaded)))
    P[loaded, np.arange(len(loaded))] = 1.0
    x = np.random.default_rng(20261124).standard_normal((300, len(loaded))) * 0.3 * case.pd[loaded]
    counts = {}
    for kind, cls in (("cache", Cache), ("walk", Walk)):
        table = Regions(net, case.pd, P, {})
        look, first = cls(table), {}
        reg = np.concatenate([look.assign(x[lo:lo + 100], lo, first) for lo in range(0, len(x), 100)])
        assert len(look.t_solve) == len(look.solve_sample)
        s = np.array(look.solve_sample)
        assert ((s >= 0) & (s < len(x)) | (s == -1)).all()
        counts[kind] = (len(look.t_solve), len(np.unique(reg)), s)
    assert counts["cache"][1] >= 3                       # several regions, so the counts are not trivial
    n_solve, n_reg, s = counts["cache"]
    assert n_solve == n_reg and (s >= 0).all()           # one solve per region found, at its first sample
    n_solve, n_reg, s = counts["walk"]
    assert s[0] == -1 and (s[1:] >= 0).all()             # the forecast solve is counted, once, first
    assert n_solve >= 1


def test_plain_solves_parse(tmp_path, monkeypatch):
    for fam, (tag, _) in ci.ALLBUS.items():
        d = tmp_path / "results" / "case118_nested" / tag
        d.mkdir(parents=True)
        k = 10 if fam == "t" else 20
        (d / "summary.md").write_text(f"x. Delta run 100,000 samples ({k} OPF solves); nested 1000 × 1,000 ({k + 1} OPF solves).\n")
    prod = tmp_path / "prod"
    prod.mkdir()
    (prod / "summary.md").write_text("| run | n | seed | solves |\n|---|---|---|---|\n| known plain | 1,000,000 | 5 | 77 |\n")
    monkeypatch.setattr(ci, "ROOT", tmp_path)
    monkeypatch.setattr(ci, "PROD", prod)
    n, k = ci.plain_solves()
    assert k == {"theta0 t": 10, "nested t": 11, "theta0 skewt": 20, "nested skewt": 21, "known IS": 77}
    assert n == {"theta0 t": 100_000, "nested t": 1_000_000, "theta0 skewt": 100_000, "nested skewt": 1_000_000,
                 "known IS": 1_000_000}


def test_step_deltas_read_season_pooled_rows(tmp_path, monkeypatch):
    rows = [(g, b, p, u, v) for g in ("season", "month") for b in ("all", "0-3") for u in ("pooled", "NYC")
            for p, v in zip(["b", "log_s", "rho", "inv_nu_k", "inv_nu"], [0.3, 0.2, 0.1, 0.02, 0.05])]
    st = pd.DataFrame(rows, columns=["grouping", "block", "parameter", "unit", "sigma"])
    st.loc[(st.grouping != "season") | (st.block != "all") | (st.unit != "pooled"), "sigma"] += 1.0   # wrong rows differ
    st.to_parquet(tmp_path / "step_sizes.parquet")
    monkeypatch.setattr(cs, "STEP_FILE", tmp_path / "step_sizes.parquet")
    assert cs.step_deltas() == {"bias": 0.3, "logs": 0.2, "rho": 0.1, "inv_nu": 0.02}


def test_region_cap_same_regions():
    """Regions(cap=...) keeps at most cap polytopes (plus pinned ones) yet gives the same region ids and LMPs as the
    uncapped table; evicted regions sampled again are solved again (restores)."""
    case, net = pglib_case()
    loaded = np.flatnonzero(case.pd > 0)
    P = np.zeros((net.n_bus, len(loaded)))
    P[loaded, np.arange(len(loaded))] = 1.0
    rng = np.random.default_rng(20261202)
    runs = [rng.standard_normal((200, len(loaded))) * 0.3 * case.pd[loaded] for _ in range(2)]
    out = {}
    for cap in (None, 3):
        net = pglib_case()[1]  # a fresh model each: LMPs depend on the solve history at ~1e-12
        table = Regions(net, case.pd, P, {}, cap=cap, pin=lambda lmp: lmp.max() > 30.0)
        reg = []
        for x in runs:  # two runs (caches) on one table, as in case118_is_prod
            look = Cache(table)
            reg.append(np.concatenate([look.assign(x[lo:lo + 50], lo, {}) for lo in range(0, len(x), 50)]))
            stored = [r for r in range(len(table.A)) if table.A[r] is not None]
            pinned = [r for r in stored if table.lmp[r].max() > 30.0]
            assert len(stored) - len(pinned) <= (cap or len(table.A))
            assert all(table.info[r]["label_rows"] is not None for r in stored)
        out[cap] = (np.concatenate(reg), np.array(table.lmp), table)
    (r0, l0, t0), (r1, l1, t1) = out[None], out[3]
    assert len(l0) >= 6 and t1.evictions > 0 and t1.restores > 0
    assert all(t1.A[r] is not None for r in range(len(t1.A)) if t1.lmp[r].max() > 30.0)  # pinned regions kept
    np.testing.assert_array_equal(r0, r1)
    np.testing.assert_allclose(l0, l1, rtol=0, atol=1e-9)  # extra solves shift the warm start: ~1e-12 $/MWh
    with pytest.raises(ValueError):
        Walk(t1)
