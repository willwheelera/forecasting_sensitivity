"""Per-solve variance of the zone-proposal IS against the pooled (prod) proposal for P(shed), on the same fit and model.

No OPF solves. Reads results/<case>_is_zone/ml/samples.parquet (zone proposal, run 'IS skewt', stage 2 = iid draws of the
final mixture) and results/<case>_is_prod/cmp_pooled/samples.parquet (pooled proposal, produced by
`python -m experiments.is_prod --case <case> --proposal prod --families skewt --n N --n-plain 0 --tag cmp_pooled`, same
fit as the zone run). z = w 1(shed > 1e-6 MW); per-solve variance = var(z); ratio = var_pooled / var_zone (> 1: zone better).
se by bootstrap of both arms (B = 1000, seed 20262202). Writes results/is_zone_vs_pooled/summary.md.
Run: uv run python experiments/is_zone_vs_pooled.py [--case ny texas2k]"""
import argparse

import numpy as np
import pandas as pd

from experiments.is_ratio import ROOT, stage2_values

SEED, B = 20262202, 1000


def values(path, stage=None):
    """(n,) z = w 1(shed) of the 'IS skewt' run in the samples parquet at path. stage=2: the stage 2 rows with the stage 2
    weight p / q(omega2) (is_ratio.stage2_values); the stored log_w (p / q(omega_bar)) is only valid over all rows."""
    if stage == 2:
        return stage2_values(path.parent)
    s = pd.read_parquet(path, columns=["run", "log_w", "shed_mw"])
    s = s[s.run == "IS skewt"]
    return np.exp(s.log_w.to_numpy()) * (s.shed_mw.to_numpy() > 1e-6)


def var_ratio(zp, zz, rng):
    """(ratio var(zp) / var(zz), bootstrap se) for (n,) and (m,) iid value arrays."""
    bv = lambda z: z[rng.integers(0, len(z), (B, len(z)))].var(axis=1, ddof=1)
    r = zp.var(ddof=1) / zz.var(ddof=1)
    return r, (bv(zp) / bv(zz)).std(ddof=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", nargs="+", default=["ny", "texas2k"])
    L = ["# Zone vs pooled IS proposal, P(shed), same fit (skewt, raw ISO forecast errors)", "",
         f"Per-solve variance var(w 1(shed)); ratio pooled / zone > 1 means the zone proposal needs fewer solves. Bootstrap B = {B}, seed {SEED}.", "",
         "| case | zone N | zone P(shed) ± se | pooled N | pooled P(shed) ± se | var pooled / var zone ± se |", "|---|---|---|---|---|---|"]
    rng = np.random.default_rng(SEED)
    for case in ap.parse_args().case:
        zz = values(ROOT / "results" / f"{case}_is_zone" / "ml" / "samples.parquet", stage=2)
        zp = values(ROOT / "results" / f"{case}_is_prod" / "cmp_pooled" / "samples.parquet")
        r, se = var_ratio(zp, zz, rng)
        L.append(f"| {case} | {len(zz)} | {zz.mean():.4g} ± {zz.std(ddof=1) / np.sqrt(len(zz)):.2g} | {len(zp)} | "
                 f"{zp.mean():.4g} ± {zp.std(ddof=1) / np.sqrt(len(zp)):.2g} | {r:.2f} ± {se:.2f} |")
    out = ROOT / "results" / "is_zone_vs_pooled"
    out.mkdir(exist_ok=True)
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
