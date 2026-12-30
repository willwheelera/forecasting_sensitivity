"""Paired direct runs over the bus-specific variance share nug (not identified by the zone fit) for the NY or Texas2k case (--case; Texas2k with its per-zone ERCOT shapes, buses of grid_cases.CASES).

Three models (grid_cases.build_model) identical except nug in NUGS, each at its equal-fit refit (corr_params). One
standard-normal array (n, k) from default_rng(seed) feeds every arm (common random numbers), pushed through each arm's
skew-t copula sampler; every sample is solved with the MonitoredOPF path of grid_cases. Per statistic: arm means, paired
differences f(nug_b) - f(nug_a) with se = sd(D)/sqrt(n), and the unpaired se sqrt((v_a + v_b)/n).
Writes results/ny_nug_paired/ (texas2k: results/texas2k_nug_paired/): samples.parquet (tidy: sample, nug, statistics), summary.md.
Units: lambda $/MWh, P dimensionless, errors MW. Seed: CASES[case]["seed"] + SEED_OFFSET (pilot: that + 1000).
"""

import argparse
import shutil
import time

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from lmpsens.dcopf import DualFace
from experiments import nested as nest
from lmpsens import copula as cop
from lmpsens import nested as lnest
from lmpsens import opfpool as opool

NUGS, SEED_OFFSET = (0.3, 0.5, 0.7), 20
OUT_DIR = dict(ny="ny_nug_paired", texas2k="texas2k_nug_paired")
PAIRS = [(0, 1), (2, 1), (2, 0)]  # (b, a): f(nugs[b]) - f(nugs[a])


def arm_errors(z, m):
    """Errors x (n, k) MW of model m from raw standard normals z (n, k) (copula of grid_cases.sample, same z every arm)."""
    return cop.copula_sample(z, m["b"], 1.0, m["sd"], m["R"], cop.shape_table(m["nu"], m["g"]),
                             *cop.marg(m))[0]


def batches(n, batch):
    """(start, size) of consecutive batches covering n samples."""
    return [(lo, min(batch, n - lo)) for lo in range(0, n, batch)]


def batch_normals(seed, j, m, k):
    """Raw standard normals (m, k) of batch j: default_rng(SeedSequence(seed, spawn_key=(j,))); the same for every arm
    and independent of the worker count (depends on seed, batch index and batch size only)."""
    return np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(j,))).standard_normal((m, k))


def paired_table(F, pairs=PAIRS):
    """F (A, n, S) per-arm per-sample statistics. Returns (means (A, S), rows) with rows (a, b, s, D mean, paired se,
    unpaired se): D_i = F[b, i, s] - F[a, i, s], paired se = sd(D)/sqrt(n), unpaired sqrt((v_a + v_b)/n)."""
    n = F.shape[1]
    v = F.var(1, ddof=1)
    rows = []
    for b, a in pairs:
        D = F[b] - F[a]
        rows.append((a, b, D.mean(0), D.std(0, ddof=1) / np.sqrt(n), np.sqrt((v[a] + v[b]) / n)))
    return F.mean(1), rows


def save_part(d, j, part, st):
    """Batch j of nug_paired.main (lmp, shed, up, dn arrays, solver stats st: t (chunks,), lp, resolves, basis, t_warm, lines) as d/part_<j>.npz, written atomically."""
    d.mkdir(parents=True, exist_ok=True)
    tmp = d / f"part_{j:04d}.tmp.npz"
    np.savez(tmp, lmp=part[0], shed=part[1], up=part[2], dn=part[3], t=np.asarray(st["t"]), **{k_: st[k_] for k_ in ("lp", "resolves", "basis", "t_warm", "lines")})
    tmp.replace(d / f"part_{j:04d}.npz")


def load_part(d, j):
    """Inverse of save_part: (part tuple, st dict)."""
    with np.load(d / f"part_{j:04d}.npz") as f:
        return (f["lmp"], f["shed"], f["up"], f["dn"]), dict(t=f["t"], **{k_: f[k_].item() for k_ in ("lp", "resolves", "basis", "t_warm", "lines")})


def main(args):
    global NUGS
    CASE = args.case
    if args.nugs:
        NUGS = tuple(float(v) for v in args.nugs.split(","))
    spec = gc.CASES[CASE]
    seed = (spec["seed"] + SEED_OFFSET) if args.seed is None else args.seed
    n = args.n
    assert args.batch % opool.PLAIN_CHUNK == 0, "--batch must be a multiple of PLAIN_CHUNK (else an arm straddles a chunk boundary)"
    out = gc.ROOT / "results" / (OUT_DIR[CASE] + args.tag)
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = gc.load_network(CASE)
    ms = [gc.build_model(CASE, "skewt", c, zone_all, nug=v) for v in NUGS]
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])
    mon, pilot = opool.start_solver(net, c.pd, ms[1], "monitored", seed)
    pool = opool.make_pool(gc.pool_source(CASE), args.workers, pilot["lines"])
    if pool is None:
        opool._W.update(net=net, face=DualFace(net), pd=c.pd, mon=mon, init=None)
    t0 = time.perf_counter()
    parts, n_resumed = [], 0  # per batch: lmp (A, m, L), shed (A, m), up, dn (A, m); x and z are dropped after each batch
    gc.check_resume_meta(out / "parts", dict(case=CASE, seed=seed, n=n, batch=args.batch, nugs=list(NUGS)), args.resume)
    sts_all = dict(t=[], lp=0, resolves=0, lines=0, basis=0, t_warm=0.0)
    try:
        for j, (lo, m_b) in enumerate(batches(n, args.batch)):
            if args.resume and (out / "parts" / f"part_{j:04d}.npz").exists():  # saved by the killed run (batch j depends on seed and j only)
                part, st = load_part(out / "parts", j)
                n_resumed += 1
            else:
                z = batch_normals(seed, j, m_b, len(ms[0]["sd"]))
                X = np.concatenate([arm_errors(z, m) for m in ms])
                del z
                lmp, shed, st, lb = opool.solve_chunks(pool, (X[i:i + opool.PLAIN_CHUNK] for i in range(0, len(X), opool.PLAIN_CHUNK)),
                                                    ms[0]["loaded"], cols, cols[0])
                del X
                part = (lmp.reshape(len(NUGS), m_b, -1), shed.reshape(len(NUGS), m_b), lb["up"].reshape(len(NUGS), m_b), lb["dn"].reshape(len(NUGS), m_b))
                save_part(out / "parts", j, part, st)
            parts.append(part)
            sts_all["t"].extend(st["t"])
            for k_ in ("lp", "resolves", "basis", "t_warm"):
                sts_all[k_] += st[k_]
            sts_all["lines"] = max(sts_all["lines"], st["lines"])
            el, nd = time.perf_counter() - t0, len(parts) - n_resumed
            print(f"batch {len(parts)}/{len(batches(n, args.batch))}: {len(NUGS) * (lo + m_b)} solves, {el:.0f} s, ETA {el * (len(batches(n, args.batch)) - len(parts)) / max(nd, 1):.0f} s", flush=True)
    finally:
        if pool is not None:
            pool.terminate()
    wall = time.perf_counter() - t0
    shutil.rmtree(out / "parts", ignore_errors=True)
    sts_all["t"] = np.array(sts_all["t"])
    sts = opool.solve_times(sts_all, len(NUGS) * n)
    lmp, shed, up, dn = (np.concatenate([p_[i] for p_ in parts], axis=1) for i in range(4))
    nS = len(NUGS) * n
    lmp, shed, lb = lmp.reshape(nS, -1), shed.reshape(nS), dict(up=up.reshape(nS), dn=dn.reshape(nS))
    A = len(NUGS)
    thr = np.quantile(lmp[n:2 * n], 0.9, axis=0)  # central arm, shared by all arms
    b0 = spec["buses"][0]
    names = ([f"E[λ{b}]" for b in spec["buses"]] + [f"P(λ{b}>{t:.2f})" for b, t in zip(spec["buses"], thr)]
             + ["P(shed)", f"E[λ_up {b0}]", f"E[λ_dn {b0}]", f"E[λ_up−λ_dn {b0}]"])
    F = lnest.statistic_matrix(lmp, shed, lb["up"], lb["dn"], thr).reshape(A, n, -1)
    means, rows = paired_table(F)
    cols_t = ["lmp_%d" % b for b in spec["buses"]] + ["exc_%d" % b for b in spec["buses"]] + ["shed", "lmp_up", "lmp_dn", "lmp_ud"]
    df = pd.DataFrame(F.reshape(A * n, -1), columns=cols_t)
    df.insert(0, "nug", np.repeat(NUGS, n))
    df.insert(0, "sample", np.tile(np.arange(n), A))
    df.to_parquet(out / "samples.parquet", index=False)

    L = [f"# {'NY' if CASE == 'ny' else CASE} paired nug runs (common random numbers)", "",
         f"n = {n} samples per arm, arms nug = {NUGS} (equal-fit refits, corr_params), same raw normals per batch (batch {args.batch}; batch j: default_rng(SeedSequence({seed}, spawn_key=(j,))), seed = "
         f"CASES['{CASE}'] seed + {SEED_OFFSET}; results depend on seed and batch size, not on workers), skew-t copula, marginal shapes zone_shapes default. "
         f"Units: λ $/MWh, P dimensionless. P(λ>thr): thr = 0.9 quantile of the nug = 0.5 arm, shared by all arms.", "",
         f"OPF solves: {nS} ({sts['lp']} LP solves incl. {sts['resolves']} re-solves), OPF time {sts['t_solve']:.0f} s "
         f"(sum over chunks), solve wall time {wall:.0f} s, workers {args.workers}, pilot seed {pilot['seed']}.", "",
         "## Arm means ± se", "", "| statistic | " + " | ".join(f"nug {v}" for v in NUGS) + " |", "|---|" + "---|" * A]
    se = F.std(1, ddof=1) / np.sqrt(n)
    for s, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(nest.fmt(means[a, s], se[a, s]) for a in range(A)) + " |")
    L += ["", "## Paired differences f(nug_b) − f(nug_a) as labelled in each column (not always high − low) ± paired se (unpaired se; ratio paired/unpaired)", "",
          "| statistic | " + " | ".join(f"f({NUGS[b]})−f({NUGS[a]})" for a, b, *_ in rows) + " |", "|---|" + "---|" * len(rows)]
    for s, nm in enumerate(names):
        L.append(f"| {nm} | " + " | ".join(f"{d[s]:.3g} ± {p[s]:.2g} ({u[s]:.2g}; {p[s] / max(u[s], 1e-300):.2f})" for _, _, d, p, u in rows) + " |")
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[4:6]), flush=True)
    print(f"{nS} solves, solve wall {wall:.0f} s")
    for s, nm in enumerate(names):
        print(nm, [f"{d[s]:.3g}±{p[s]:.2g} (r {p[s] / max(u[s], 1e-300):.2f})" for _, _, d, p, u in rows])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=("ny", "texas2k"), default="ny")
    ap.add_argument("--n", type=int, default=10_000)
    ap.add_argument("--batch", type=int, default=20_000)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--nugs", default="", help="comma list of 3 nug arms (default NUGS); e.g. the nug_cfg range ends and nug0")
    ap.add_argument("--tag", default="", help="suffix for the output dir")
    ap.add_argument("--resume", action="store_true", help="reuse the batches of results/.../parts/ left by a killed run (same seed, n and batch)")
    main(ap.parse_args())
