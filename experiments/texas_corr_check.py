"""Plain sampling at theta0 of texas2k with the pooled or the summer 16-19 zone correlation fit: P(lambda>c), P(shed), the shed
decomposition and T at bus 7293, c = the 0.9 quantile of the ML centre run (grid_cases.centre_thresholds) (as experiments/texas_tail.py section 3, se by 10 blocks).
Run: uv run python experiments/texas_corr_check.py --suffix '' | _s1619 [--variant pairz] [--n 20000]. Seed 20262300 (np.random.default_rng), one solve per sample.
Writes results/texas2k_corr_check/samples<suffix><variant>.parquet (lmp_7293, shed: bool) and results/texas2k_corr_check/summary<suffix or _pooled><variant>.txt."""
import argparse
import os
import sys
import time
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth

ap = argparse.ArgumentParser()
ap.add_argument("--suffix", default="")
ap.add_argument("--variant", default="", help="'' adopted per-zone beta, or pairz (free per-pair B)")
ap.add_argument("--n", type=int, default=20000)
ap.add_argument("--paired", nargs=2, metavar=("SUFFIX_A", "SUFFIX_B"), help="no solves: block-paired difference B - A from stored samples")
ap.add_argument("--seed", type=int, default=20262300)
args = ap.parse_args()
os.environ["LMPSENS_CORR_SUFFIX"] = args.suffix
os.environ["LMPSENS_CORR_VARIANT"] = args.variant
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from experiments import grid_cases as gc  # noqa: E402
from lmpsens.dcopf import DualFace  # noqa: E402

CASE, BUS = "texas2k", 7293
C0 = float(gc.centre_thresholds(CASE, [BUS], 5000.0)[0])  # 235.42 $/MWh; VOLL = shed cost 5000
ROOT_OUT = gc.ROOT / "results" / "texas2k_corr_check"


def stats(lmp, shed, c=C0):
    """dict P, Pshed, Pn (shed hours removed), T, Tn for one block of lmp (n,), shed (n,) bool."""
    ex = np.maximum(lmp - c, 0)
    P, E = (lmp > c).mean(), ex.mean()
    Pn, En = ((lmp > c) & ~shed).mean(), (ex * ~shed).mean()
    return dict(P=P, Pshed=shed.mean(), Pn=Pn, T=c + E / P, Tn=c + En / Pn)


def paired(sa, sb, nb=10):
    """Rows (name, B - A on all samples, se over nb blocks of the block differences) from stored sample files
    samples<sa>.parquet, samples<sb>.parquet (same n, same seed: block j of both arms uses the same normal draws)."""
    out = ROOT_OUT
    d = [pd.read_parquet(out / f"samples{x}.parquet") for x in (sa, sb)]
    cols = [(x[f"lmp_{BUS}"].to_numpy(), x["shed"].to_numpy().astype(bool)) for x in d]
    idx = np.array_split(np.arange(len(cols[0][0])), nb)
    full = [stats(*x) for x in cols]
    blk = [[stats(x[0][b], x[1][b]) for b in idx] for x in cols]
    L = [f"paired difference ({sb or 'pooled'}) - ({sa or 'pooled'}), {nb} blocks, se = sd of block differences / sqrt({nb})"]
    for k in full[0]:
        dv = np.array([q[k] - p[k] for p, q in zip(*blk)])
        L.append(f"{k} {full[1][k] - full[0][k]:+.5g} +- {dv.std(ddof=1) / np.sqrt(nb):.3g}")
    return L


def main():
    if args.paired:
        L = paired(*args.paired)
        print("\n".join(L))
        (ROOT_OUT / "summary_paired.txt").write_text("\n".join(L) + "\n")
        return
    c, net, zone_all = gc.load_network(CASE)
    m = gc.build_model(CASE, "skewt", c, zone_all)
    col = np.array([int(np.flatnonzero(c.bus_ids == BUS)[0])])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", args.seed)
    opool._W.update(net=net, face=DualFace(net), pd=c.pd, mon=mon, init=None)
    rng = np.random.default_rng(args.seed)
    t0 = time.perf_counter()
    blocks = (zth.sample(rng, m, min(2000, args.n - lo))[0] for lo in range(0, args.n, 2000))
    lmp, shed, st, _ = opool.solve_blocks(None, blocks, m["loaded"], col, col[0], 1000)
    t = time.perf_counter() - t0
    lmp, shed = lmp[:, 0], shed > opool.SHED_TOL
    out = gc.ROOT / "results" / "texas2k_corr_check"
    out.mkdir(exist_ok=True, parents=True)
    pd.DataFrame({f"lmp_{BUS}": lmp, "shed": shed}).to_parquet(out / f"samples{args.suffix}{args.variant}.parquet")
    mb = [stats(lmp[b], shed[b]) for b in np.array_split(np.arange(len(lmp)), 10)]
    full = stats(lmp, shed)
    L = [f"suffix '{args.suffix}' variant '{args.variant or 'adopted'}' n {len(lmp)} seed {args.seed} OPF solves {len(lmp)} (+{pilot['n']} pilot) time {t:.0f} s",
         f"zone corr C and bus model from results/texas2k_buscorr_frac{args.suffix}; ell {m['cp']['ell']:.1f} km, nug {m['nug']}"]
    for k, v in full.items():
        L.append(f"{k} {v:.5g} +- {np.std([x[k] for x in mb], ddof=1) / np.sqrt(10):.3g}")
    print("\n".join(L))
    (out / f"summary{args.suffix or '_pooled'}{args.variant}.txt").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
