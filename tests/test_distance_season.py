import numpy as np
import pandas as pd

from experiments import distance
from experiments.distance import fit_season_model, predict_season, season_cells, season_cv
from experiments.params import PAIRS


def test_season_fits_recover_exact_curves():
    d = np.linspace(20, 600, 30)
    c0 = np.array([0.9, 0.7, 0.8, 0.6]); L = np.array([200.0, 400.0, 300.0, 500.0])
    c, l, _ = fit_season_model("C", d, predict_season(c0, L, d))
    assert np.allclose(c, c0, atol=1e-4) and np.allclose(l, L, rtol=1e-3)
    c, l, _ = fit_season_model("B", d, predict_season(c0, np.full(4, 300.0), d))
    assert np.allclose(c, c0, atol=1e-4) and np.allclose(l, 300.0, rtol=1e-3)
    c, l, _ = fit_season_model("A", d, predict_season(np.full(4, 0.8), np.full(4, 250.0), d))
    assert np.allclose(c, 0.8, atol=1e-4) and np.allclose(l, 250.0, rtol=1e-3)


def test_season_cells_months_and_variance():
    zones = [f"{distance.ZONES[a]}|{distance.ZONES[b]}" for a, b in PAIRS]
    rows = []
    for yr in (2000, 2001):
        for m in range(1, 13):
            for k, z in enumerate(zones):
                rows.append(dict(parameter="rho", grouping="month", block="all", zone=z, period=str(m), year=yr,
                                 value=yr * 100 + m + 1e-3 * k, se=0.1 * m))
    R, V, years = season_cells(pd.DataFrame(rows))
    # DJF of year 2000 = Dec 2000 + Jan 2001 + Feb 2001 labelled year 2000 in params: months 12, 1, 2 of label 2000
    assert np.allclose(R[0, 0, 0], np.mean([2000 * 100 + m for m in (12, 1, 2)]), atol=1e-2)
    assert np.allclose(V[0, 0, 0], sum((0.1 * m) ** 2 for m in (12, 1, 2)) / 9)


def test_held_out_year_not_in_fit():
    rng = np.random.default_rng(0)
    P, S, Y = 12, 4, 5
    zi, zj = np.array(PAIRS[:P]).T
    km = rng.uniform(50, 500, P)
    R = 0.8 * np.exp(-km[:, None, None] / 300) + 0.02 * rng.standard_normal((P, S, Y))
    V = np.full((P, S, Y), 1e-4)
    cv1 = season_cv(R, V, km, zi, zj)[0]["year"][1]
    R2 = R.copy(); R2[:, :, 2] += 5.0   # corrupt year 2: its own fold's score must change
    cv2 = season_cv(R2, V, km, zi, zj)[0]["year"][1]
    for m in "ABC":
        assert np.isfinite(cv1[m]).all()
        assert not np.isclose(cv1[m][2], cv2[m][2])      # its own score moves (target changed)
    # fold 2's fit uses only the other years, so refitting on them and scoring against the corrupted year must give the stored score
    Ym = np.nanmean(R[:, :, [0, 1, 3, 4]], 2)
    c0, L, _ = fit_season_model("C", km, Ym)
    e = np.mean((R2[:, :, 2] - predict_season(c0, L, km)) ** 2)
    assert np.isclose(e, cv2["C"][2])


def _synthetic(truth_groups, noise, seed=0, P=40, S=4, Y=6):
    rng = np.random.default_rng(seed)
    km = rng.uniform(30, 700, P)
    c0 = np.zeros(S); L = np.zeros(S)
    for g, (a, b) in truth_groups:
        c0[list(g)], L[list(g)] = a, b
    R = predict_season(c0, L, km)[:, :, None] + noise * rng.standard_normal((P, S, Y))
    zi = rng.integers(0, 8, P); zj = (zi + 1 + rng.integers(0, 7, P)) % 8
    return R, np.full((P, S, Y), noise**2), km, zi, zj


def test_partitions_reproduce_A_and_C():
    R, V, km, zi, zj = _synthetic([((0, 1), (0.9, 200.0)), ((2, 3), (0.6, 500.0))], 0.03)
    parts = distance.set_partitions([0, 1, 2, 3])
    assert len(parts) == 15
    cv3 = season_cv(R, V, km, zi, zj)[0]
    cvp = season_cv(R, V, km, zi, zj, models=parts)[0]
    for sch in cv3:
        assert np.allclose(cvp[sch][1][((0, 1, 2, 3),)], cv3[sch][1]["A"], rtol=0, atol=1e-12)
        assert np.allclose(cvp[sch][1][((0,), (1,), (2,), (3,))], cv3[sch][1]["C"], rtol=0, atol=1e-12)


def test_two_group_truth_recovered_by_that_partition():
    R, V, km, zi, zj = _synthetic([((0, 3), (0.9, 200.0)), ((1, 2), (0.5, 600.0))], 0.003)
    parts = distance.set_partitions([0, 1, 2, 3])
    cv = season_cv(R, V, km, zi, zj, models=parts)[0]
    truth = ((0, 3), (1, 2))
    assert truth in parts
    for sch in ("year", "zone"):
        mse = cv[sch][1]
        rows = distance.select_partitions(mse, parts)
        assert next(r for r in rows if r["simplest"])["partition"] == truth
        two = [q for q in parts if len(q) == 2 and q != truth]
        assert all(mse[truth].mean() < mse[q].mean() for q in two)


def test_select_partitions_by_hand():
    parts = [((0, 1, 2, 3),), ((0, 1), (2, 3)), ((0,), (1,), (2, 3)), ((0,), (1,), (2,), (3,))]
    A, T, U, C = parts
    base = np.array([1.0, 3.0, 2.0, 4.0, 2.5, 1.5])
    jit = np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])    # paired difference vs best has mean m and sd 1.0955*|s|
    def rows(mse):
        return {r["partition"]: r for r in distance.select_partitions(mse, parts)}
    # best U; T is U + 0.002 + small noise: se tiny -> excluded; with big noise it is within 1 se
    mse = {A: base + 1.0, C: base + 0.5, U: base, T: base + 0.002 + 0.001 * jit}
    r = rows(mse)
    assert r[U]["best"] and r[U]["within_1se"] and not r[T]["within_1se"]   # 0.002 > se = sd(0.001*jit)/sqrt(6) = 0.00045
    assert r[U]["simplest"]                                                # only U eligible
    mse[T] = base + 0.002 + 0.05 * jit                                     # same mean diff, se now 0.0224 > 0.002
    r = rows(mse)
    assert r[T]["within_1se"] and r[T]["simplest"] and not r[U]["simplest"]  # fewer groups wins (2 < 3)
    assert r[U]["best"] and r[U]["d_vs_best"] == 0
    # tie on groups: lower MSE wins
    two = ((0, 2), (1, 3))
    parts2 = parts + [two]
    mse2 = {**mse, two: base + 0.0001 + 0.05 * jit}
    rr = {x["partition"]: x for x in distance.select_partitions(mse2, parts2)}
    assert rr[two]["simplest"] and not rr[T]["simplest"]
    # paired se is the paired one: d_vs_A se from the difference, not from the two MSE se
    assert np.isclose(r[T]["se_vs_A"], (mse[T] - mse[A]).std(ddof=1) / np.sqrt(6))


def test_month_map_reproduces_season_grouping():
    names = list(distance.SEASONS)
    for q in distance.set_partitions(range(4)):
        mp = distance.season_partition_months(q)
        assert sorted(m for g in mp for m in g) == list(range(12))
        for g in mp:   # each month group is a union of whole seasons
            ss = {k for k, ms in enumerate(distance.SEASONS.values()) for m in g if m + 1 in ms}
            assert sorted(m + 1 for m in g) == sorted(m for k in ss for m in list(distance.SEASONS.values())[k])
        assert len(mp) == len(q)
        assert distance.month_groupings()[mp] == distance.partition_label(q, names)
    assert len(distance.month_groupings()) == 17
    assert distance.months_to_partition(distance.WARM_COLD["W1 Apr-Sep | Oct-Mar"]) == ((0, 1, 2, 9, 10, 11), (3, 4, 5, 6, 7, 8))


def test_month_cells_months_and_variance():
    zones = [f"{distance.ZONES[a]}|{distance.ZONES[b]}" for a, b in PAIRS]
    rows = [dict(parameter="rho", grouping="month", block="all", zone=z, period=str(m), year=yr,
                 value=yr * 100 + m + 1e-3 * k, se=0.1 * m)
            for yr in (2000, 2001) for m in range(1, 13) for k, z in enumerate(zones)]
    R, V, years = distance.month_cells(pd.DataFrame(rows))
    assert R.shape == (len(zones), 12, 2) and list(years) == [2000, 2001]
    assert np.allclose(R[3, 4, 1], 2001 * 100 + 5 + 3e-3)      # pair 3, May (index 4), label 2001
    assert np.allclose(V[0, 11, 0], (0.1 * 12) ** 2)            # Dec, label 2000


def test_constant_within_season_month_scores_equal_season_scores():
    rng = np.random.default_rng(3)
    P, Y = 40, 5
    km = rng.uniform(30, 700, P)
    zi = rng.integers(0, 8, P); zj = (zi + 1 + rng.integers(0, 7, P)) % 8
    Rs = predict_season(np.array([0.9, 0.7, 0.8, 0.6]), np.array([200., 400., 300., 500.]), km)[:, :, None] \
        + 0.03 * rng.standard_normal((P, 4, Y))
    Vs = np.full((P, 4, Y), 1e-3)
    month_season = {m: k for k, ms in enumerate(distance.SEASONS.values()) for m in ms}
    Rm = Rs[:, [month_season[m] for m in range(1, 13)], :]
    Vm = Vs[:, [month_season[m] for m in range(1, 13)], :]
    parts = distance.set_partitions(range(4))
    cvs = season_cv(Rs, Vs, km, zi, zj, models=parts)[0]
    cvm = season_cv(Rm, Vm, km, zi, zj, models=[distance.season_partition_months(q) for q in parts])[0]
    for sch in ("year", "zone"):
        for q in parts:
            assert np.allclose(cvs[sch][1][q], cvm[sch][1][distance.season_partition_months(q)], rtol=0, atol=1e-9)


def _combo_losses():
    year = {"A": np.array([1.0, 3.0, 1.0, 3.0]), "G": np.array([0.0, 2.0, 0.0, 2.0]), "B": np.array([0.0, 3.0, 0.0, 3.0])}
    zone = {"A": np.array([1.0, 2.0, 3.0]), "G": np.array([1.0, 1.0, 3.0]), "B": np.array([1.0, 2.0, 2.0])}
    return {"year": year, "zone": zone}


def test_combine_scores_by_hand():
    # year: se(G-A) = 0, se(B-A) = sqrt(1/3)/2, so s_year = half of that; zone: G-A = (0,-1,0), B-A = (0,0,-1), both se 1/3, s_zone = 1/3
    rows, s = distance.combine_scores(_combo_losses(), "A")
    r = {x["grouping"]: x for x in rows}
    s_year = np.sqrt(1 / 3) / 4
    assert np.isclose(s["year"], s_year) and np.isclose(s["zone"], 1 / 3)
    assert np.isclose(r["A"]["C"], 0)
    assert np.isclose(r["G"]["C"], 0.5 * (-1 / s_year - 1))
    assert np.isclose(r["B"]["C"], 0.5 * (-0.5 / s_year - 1))
    assert r["G"]["best"] and not r["B"]["best"]
    assert np.isclose(r["G"]["D"], 0) and np.isclose(r["G"]["se_D"], 0)
    assert np.isclose(r["B"]["D"], 0.5 * (0.5 / s_year))
    # se(B-G): year (0,1,0,1) -> sqrt(1/3)/2 = 2 s_year; zone (0,1,-1) -> sd 1, se 1/sqrt(3) = sqrt(3) s_zone
    assert np.isclose(r["B"]["se_D"], (2 + np.sqrt(3)) / 2) and np.isclose(r["B"]["se_D_indep"], 0.5 * np.sqrt(4 + 3))
    assert r["B"]["within_1se"]


def test_combine_scores_scale_invariant():
    base, _ = distance.combine_scores(_combo_losses(), "A")
    scaled = _combo_losses()
    scaled["zone"] = {g: 7.3 * v for g, v in scaled["zone"].items()}
    new, _ = distance.combine_scores(scaled, "A")
    for a, b in zip(base, new):
        for k in ("C", "D", "se_D", "se_D_indep"):
            assert np.isclose(a[k], b[k])


def test_simplest_within_and_combine_selection():
    # fewest groups among within; ties by lower score; not-within entries ignored
    assert distance.simplest_within([3, 1, 2, 2], [0.0, 5.0, 2.0, 1.0], [True, False, True, True]) == 3
    assert distance.simplest_within([3, 1, 2, 2], [0.0, 5.0, 2.0, 1.0], [True, True, True, True]) == 1
    # A (1 group) has D > se_D; G (2 groups) is best; B (3 groups) is within but more complex -> G selected
    rows, _ = distance.combine_scores(_combo_losses(), "A", {"A": 1, "G": 2, "B": 3})
    r = {x["grouping"]: x for x in rows}
    assert not r["A"]["within_1se"] and r["G"]["simplest"] and not r["B"]["simplest"] and r["B"]["ngroups"] == 3
    rows, _ = distance.combine_scores(_combo_losses(), "A", {"A": 1, "G": 3, "B": 2})
    assert [x["grouping"] for x in rows if x["simplest"]] == ["B"]
