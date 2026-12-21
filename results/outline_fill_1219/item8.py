"""Item 8: variance gain of inner IS over plain inner sampling at equal solves, from nested.parquet (no solves).
G = E_theta[V_plain(theta) / n_inner] / E_theta[s2 / R] (stratum weights W_h/n_h); V_plain = nested.plain_variance_table, P(shed): Qbar(1-Qbar)."""
import numpy as np, pandas as pd
from results.outline_fill_1219 import common as C
from experiments import nested as nst
out = []
for case in C.RUNS:
    per = pd.read_parquet(C.ROOT / "results" / C.RUNS[case][0] / "nested.parquet")
    per = per[per.variant == "all"] if "variant" in per else per
    V = nst.plain_variance_table(per)
    V["P(shed)"] = per[per.q == "P(shed)"].sort_values("draw").Qbar.pipe(lambda x: x * (1 - x)).to_numpy()
    d1 = per[per.q == per.q.iloc[0]].sort_values("draw")
    h = d1.stratum.to_numpy(); w = C.strat_weights(h, 4)
    n = d1.n_inner.to_numpy(); R = d1.R.to_numpy()
    for q in V.columns:
        if q.startswith("T(") or q.startswith("E[λ_"): continue
        s2 = per[per.q == q].sort_values("draw").s2.to_numpy()
        v = V[q].to_numpy()
        ok = np.isfinite(v) & np.isfinite(s2)
        a = (w * v / n)[ok].sum() / w[ok].sum(); b = (w * s2 / R)[ok].sum() / w[ok].sum()
        out.append((case, q, a, b, a / b, int(n.sum())))
df = pd.DataFrame(out, columns=["case", "q", "mean_plain_var_Qbar", "mean_IS_var_Qbar", "G", "solves"])
pd.set_option("display.width", 200); print(df.round(4).to_string()); df.to_parquet(C.OUT / "item8.parquet")
