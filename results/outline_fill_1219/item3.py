"""Item 3: sd over outer draws / value at theta0 of P(lam > c), excess E[(lam-c)+] and tail mean T under a moderate cap and the VOLL cap.
c = 0.9 quantile of the VOLL-capped theta0 samples (as in the run). Strat. weights W_h/n_h, stratified bootstrap within strata (seed [seed,1219,3])."""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import common as C
from experiments import cap_sweep as cs, nstar_grids as ng
from experiments import nested as nst, outer_strata as es
from lmpsens import nested as lnest

NB = 1000
rows = []
for case, cap_mod in [("ny", 1000.0), ("texas2k", 1000.0)]:
    run_dir, tag, voll, bus, seed = C.RUNS[case]
    run = cs.load_run(case, tag)
    s = C.samples(case)
    x0 = s[f"lmp_{bus}"].to_numpy()
    c = np.quantile(x0, 0.9)
    K = len(run["W"])
    for cap in (cap_mod, voll):
        x = np.minimum(x0, cap)
        P0, E0 = (x > c).mean(), np.maximum(x - c, 0).mean()
        T0 = ng.T0(x, c)
        se0 = dict(P=np.sqrt(P0 * (1 - P0) / len(x)), E=np.maximum(x - c, 0).std(ddof=1) / np.sqrt(len(x)), T=np.sqrt(ng.tail_mean_var(x, c) / len(x)))
        Q0 = dict(P=P0, E=E0, T=T0)
        per = {k: [] for k in "PET"}
        for draws, lmp, W, strat in run["groups"]:
            lam = np.minimum(lmp, cap)
            R = run["meta"].set_index("draw").R.loc[draws].to_numpy()
            F = np.stack([(lam > c).astype(float), np.maximum(lam - c, 0)], -1)
            qb, s2 = nst.is_mean_var(F, W, np.array([P0, E0]), R[:, None], strat)
            for j, k in enumerate("PE"):
                per[k].append(pd.DataFrame(dict(draw=draws, Qbar=qb[:, j], se2=s2[:, j] / R)))
            SP, SL, NX = lnest.group_tail_sums(W, lam[..., None], c, strat, C.JK)
            _, Tjk, vjk = lnest.jackknife_tail(SP, SL, NX)
            per["T"].append(pd.DataFrame(dict(draw=draws, Qbar=Tjk[:, 0], se2=vjk[:, 0])))
        st = run["meta"].set_index("draw").stratum
        for k in "PET":
            d = pd.concat(per[k]).sort_values("draw", ignore_index=True)
            h = st.loc[d.draw].to_numpy()
            ok = np.isfinite(d.Qbar.to_numpy())
            rng = np.random.default_rng([seed, 1219, 3])
            est, se = es.boot_stratified(d.Qbar.to_numpy()[ok], np.sqrt(d.se2.to_numpy()[ok]), h[ok], run["W"], rng, NB, level=np.inf)
            sd, sd_se = est[1], se[1]
            r = sd / Q0[k]
            r_se = r * np.hypot(sd_se / sd, se0[k] / Q0[k])
            rows.append(dict(case=case, bus=bus, c=c, cap=cap, stat=k, Q0=Q0[k], Q0_se=se0[k], nested_mean=est[0], nested_mean_se=se[0], sd=sd, sd_se=sd_se, share=r, share_se=r_se, draws=int(ok.sum())))
df = pd.DataFrame(rows)
df.to_parquet(C.OUT / "item3.parquet")
print(df.to_string(float_format=lambda v: f"{v:.5g}"))
