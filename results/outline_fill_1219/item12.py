"""Item 12: is nested sd of excess = nested sd of E[lambda] a double read? Per-draw columns compared; M = E - excess = E[min(lam,c)]."""
import numpy as np, pandas as pd
from results.outline_fill_1219 import common as C
from experiments import outer_strata as es
for case, bus, ex in [("ny","1486","E[(λ1486−32.52)+]"),("texas2k","7293","E[(λ7293−231.18)+]"),("texas2k","7049","E[(λ7049−35.71)+]")]:
    e = C.nested_rows(case, f"E[λ{bus}]"); x = C.nested_rows(case, ex)
    h = e.stratum.to_numpy(); W = np.full(4, .25)
    print(case, bus, "same Qbar column?", np.array_equal(e.Qbar.to_numpy(), x.Qbar.to_numpy()), "max|E-X| per draw", np.abs(e.Qbar-x.Qbar).max())
    M = (e.Qbar - x.Qbar).to_numpy()
    w = C.strat_weights(h, 4)
    for lab, v, s in [("E", e.Qbar.to_numpy(), e.s2/e.R), ("excess", x.Qbar.to_numpy(), x.s2/x.R), ("M=E-excess", M, None)]:
        mu = (w*v).sum()/w.sum(); sd2 = (w*(v-mu)**2).sum()/w.sum()
        print(f"  {lab}: weighted mean {mu:.3f} weighted var of Qbar {sd2:.3f}", "" if s is None else f"minus mean inner var -> sigma_dist {np.sqrt(sd2-(w*s.to_numpy()).sum()/w.sum()):.4f}")
    print("  corr(E,X)", np.corrcoef(e.Qbar,x.Qbar)[0,1], " sd M", np.sqrt((w*(M-(w*M).sum()/w.sum())**2).sum()/w.sum()), "M mean", (w*M).sum()/w.sum())
