"""Items 1 and 2: law of total variance ratio, theta0 95th percentile, 99.9th percentile of no-shed prices. Prints markdown."""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import common as C
from lmpsens import outer_is as oi
from lmpsens import opfpool as opool

NB = 1000
out = []
for case, bus_q in [("ny", "1486"), ("texas2k", "7049"), ("texas2k", "7293")]:
    q = f"E[λ{bus_q}]"
    g = C.nested_rows(case, q)
    h, K = g.stratum.to_numpy(), g.stratum.nunique()
    v, se2, m2 = g.Qbar.to_numpy(), (g.s2 / g.R).to_numpy(), g.m2.to_numpy()
    s = C.samples(case)
    lam0 = s[f"lmp_{bus_q}"].to_numpy()
    var0 = lam0.var(ddof=1)
    rng = np.random.default_rng([C.RUNS[case][4], 1219, int(bus_q)])
    pools = [np.flatnonzero(h == j) for j in range(K)]
    def est(i, l0):
        w = C.strat_weights(h[i], K)  # i ordered by stratum, labels sorted
        vt = oi.sigma_dist2(v[i], np.sqrt(se2[i]), w)
        within = float(w @ (m2[i] - v[i] ** 2 + se2[i]))  # E[Var(lam|theta_b)] with the inner noise of Qbar^2 removed
        return vt, within, vt / within, vt / l0.var(ddof=1)
    i0 = np.concatenate(pools)
    e0 = est(i0, lam0)
    B = np.array([est(np.concatenate([p[rng.integers(0, len(p), len(p))] for p in pools]), lam0[rng.integers(0, len(lam0), len(lam0))]) for _ in range(NB)])
    sd = B.std(0, ddof=1)
    p95 = np.quantile(lam0, 0.95)
    pb = np.array([np.quantile(lam0[rng.integers(0, len(lam0), len(lam0))], 0.95) for _ in range(300)])
    out.append(f"| {case} {bus_q} | {np.sqrt(e0[0]):.3f} ± {np.sqrt(e0[0])*sd[0]/2/e0[0]:.3f} | {e0[0]:.1f} ± {sd[0]:.1f} | {e0[1]:.1f} ± {sd[1]:.1f} | {var0:.1f} | {e0[2]:.4f} ± {sd[2]:.4f} | {e0[3]:.4f} ± {sd[3]:.4f} | {p95:.2f} ± {pb.std(ddof=1):.2f} |")
print("| bus | nested sd of E[lam] | Var_theta(E) | E_theta[Var(lam|theta)] | Var(lam|theta0) | ratio (total var) | ratio (theta0 stand-in) | P95 at theta0 |")
print("\n".join(out))

# item 2
print()
for case, bus in [("ny", "1486"), ("texas2k", "7293")]:
    s = C.samples(case)
    ok = s.shed_mw.to_numpy() <= opool.SHED_TOL
    x = s.loc[ok, f"lmp_{bus}"].to_numpy()
    rng = np.random.default_rng([C.RUNS[case][4], 1219, 2])
    qb = np.array([np.quantile(x[rng.integers(0, len(x), len(x))], 0.999) for _ in range(300)])
    print(case, bus, "n no-shed", len(x), "of", len(s), "q99.9 =", round(np.quantile(x, 0.999), 2), "+-", round(qb.std(ddof=1), 2), " all-sample q99.9:", round(np.quantile(s[f'lmp_{bus}'], 0.999), 2), "max no-shed", round(x.max(), 1))
