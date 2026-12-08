"""Region look-up methods of experiments/region_lookup agree with case118_sampling.Cache.assign (method A), by
region key, on a small 118-bus sample; and the facet reduction keeps every polytope test unchanged."""

import numpy as np
import pytest

from experiments.region_lookup import CONFIGS, facet_rows, facet_rows_fast, network
from experiments.region_lookup import test_in as inside


def samples():
    net, pd0, P = network()
    rng = np.random.default_rng(20261116)
    sd = 0.1 * pd0[pd0 > 0]
    x = rng.standard_normal((3, 200, len(sd))) * sd * rng.choice([1.0, 2.5], (3, 200, 1))
    return net, pd0, P, x


def assign_all(meth, x):
    return [k for xb in x for k in meth.keys(meth.assign(xb))]


def test_methods_agree_with_cache_assign():
    net, pd0, P, x = samples()
    ref = assign_all(CONFIGS["A"](net, pd0, P, None, None), x)
    assert len(set(ref)) > 20
    for name, K, m in [("loop-region", None, None), ("loop-basis", 0, None), ("loop-basis", 5, None),
                       ("loop-walk", 0, None), ("loop-walk", 5, None), ("batch-region", None, 0.1),
                       ("batch-region", None, 0.01), ("batch-basis", 5, 0.1), ("batch-walk", 5, 0.1),
                       ("double-basis", 16, 0.99), ("double-basis", 1024, 0.999)]:
        meth = CONFIGS[name](net, pd0, P, K, m)
        for _ in range(2):  # cold, then warm on the same samples
            assert assign_all(meth, x) == ref, (name, K, m)


def test_facet_reduction_keeps_membership():
    net, pd0, P, x = samples()
    meth = CONFIGS["loop-region"](net, pd0, P, None, None)
    meth.assign(x[0])
    rng = np.random.default_rng(0)
    pts = x.reshape(-1, x.shape[-1])
    for r in range(3):
        A, b = meth.tab.A[r], meth.tab.b[r]
        f, _, _ = facet_rows(A, b, rng)
        assert 0 < f.sum() < len(b)
        # points inside the reduced polytope, scattered around the region's own point
        y = np.vstack([pts, meth.tab.pt[r] + rng.standard_normal((2000, A.shape[1])) * 5.0])
        assert np.array_equal(inside(y, A, b), inside(y, A[f], b[f]))


def test_facet_rows_duplicates_and_redundant():
    """Unit box in 3-D with one face duplicated and one redundant row: 6 facets, one copy of the duplicate kept."""
    I = np.eye(3)
    A = np.vstack([I, -I, I[:1], [[1.0, 1.0, 1.0]]])  # row 6 duplicates row 0; x+y+z <= 5 is redundant
    b = np.r_[np.ones(6), 1.0, 5.0]
    f, _, _ = facet_rows(A, b, np.random.default_rng(0), box=10.0)
    assert f[1:6].all() and not f[7] and f[0] + f[6] == 1


@pytest.mark.slow
def test_facet_rows_fast_matches_lp_per_row():
    """Clarkson-style facet_rows_fast finds the same facets as one LP per row (box with a duplicate and a redundant
    row; and three 118-bus regions, where it must also keep every polytope test unchanged)."""
    I = np.eye(3)
    A = np.vstack([I, -I, I[:1], [[1.0, 1.0, 1.0]]])
    b = np.r_[np.ones(6), 1.0, 5.0]
    f, _, _ = facet_rows_fast(A, b, np.random.default_rng(0), box=10.0)
    assert f[1:6].all() and not f[7] and f[0] + f[6] == 1
    net, pd0, P, x = samples()
    meth = CONFIGS["loop-region"](net, pd0, P, None, None)
    meth.assign(x[0])
    rng = np.random.default_rng(1)
    for r in range(3):
        A, b = meth.tab.A[r], meth.tab.b[r]
        f1, _, _ = facet_rows(A, b, rng)
        f2, _, _ = facet_rows_fast(A, b, rng)
        assert f1.sum() == f2.sum()
        y = np.vstack([x.reshape(-1, x.shape[-1]), meth.tab.pt[r] + rng.standard_normal((2000, A.shape[1])) * 5.0])
        assert np.array_equal(inside(y, A, b), inside(y, A[f2], b[f2]))
