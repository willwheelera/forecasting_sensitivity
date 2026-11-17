"""Report the settings study (case118_is.py --design-only): gains by alpha, c, gamma, and agreement with an earlier
file on the settings they share.

usage: uv run python experiments/case118_is_design_report.py design_reweighted_g1_alpha.parquet design_reweighted_g1.parquet
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

D = str(Path(__file__).resolve().parents[1] / "results" / "case118_is") + "/"
new, old = pd.read_parquet(D + sys.argv[1]), pd.read_parquet(D + sys.argv[2])
key = ["alpha", "c", "gamma", "event"]
mg = new.merge(old, on=key, suffixes=("", "_old"))
for col in ("gain", "gain_se", "h_est", "max_w", "var_rse"):
    a, b = mg[col].to_numpy(), mg[col + "_old"].to_numpy()
    print(f"shared rows {len(mg)}: {col} max |diff| {np.nanmax(np.abs(a - b)):.3g}, nan mismatch {(np.isnan(a) != np.isnan(b)).sum()}")
r0 = new.iloc[0]
print(f"n {r0.n} seed {r0.seed} boot seed {r0.seed_boot}; h ESS {r0.h_ess_frac:.3f} max p/h {r0.h_max_w:.3g}; "
      f"sample {r0.seconds_sample:.1f} s reweight {r0.seconds_reweight:.2f} s")
hs = new[new.setting == 0].set_index("event")
for ev in ("any", "112"):
    r = hs.loc[ev]
    print(f"h estimate {ev}: hits {r.h_hits}, est/exact {r.h_est / r.exact:.3f} ± {r.h_se / r.exact:.3f}, z {r.h_z:.2f}")
for ev in ("any", "112"):
    d = new[new.event == ev]
    b = d[d.best].iloc[0]
    print(f"\n{ev}: best overall ({b.alpha:g}, {b.c:.3f}, {b.gamma:g}) gain {b.gain:.3g} ± {b.gain_se:.2g}, var_rse {b.var_rse:.3f}")
    print(" gamma 1: ratio to best ± se (gain ± se)")
    for a in sorted(d.alpha.unique()):
        dd = d[(d.alpha == a) & (d.gamma == 1.0)].sort_values("c")
        print(f"  a={a:g}: " + "  ".join(f"{r.c:.2f}: {r.ratio_best:.3f}±{r.ratio_best_se:.3f} ({r.gain:.3g}±{r.gain_se:.2g}, rse {r.var_rse:.2f})" for _, r in dd.iterrows()))
    print(" best c per alpha (gamma 1):")
    for a in sorted(d.alpha.unique()):
        dd = d[(d.alpha == a) & (d.gamma == 1.0)]
        r = dd.loc[dd.gain.idxmax()]
        print(f"  a={a:g}: c {r.c:.3f} gain {r.gain:.3g} ± {r.gain_se:.2g} ratio {r.ratio_best:.3f} ± {r.ratio_best_se:.3f}")
mw = new[(new.event == "any") & (new.gamma == 1.0)]
print("\nmax weight (any rows, gamma 1) per alpha: max over c, bound")
for a in sorted(mw.alpha.unique()):
    dd = mw[mw.alpha == a]
    print(f"  a={a:g}: max_w {dd.max_w.min():.3g}..{dd.max_w.max():.3g}  bound {dd.w_bound.iloc[0]:.0f}")
