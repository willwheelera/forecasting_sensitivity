"""Process pool of DC-OPF solvers: worker setup, chunked solves, block progress and atomic saves."""
from lmpsens.dcopf import DualFace
from lmpsens.monitored import MonitoredOPF
import numpy as np
import pandas as pd
import time
from lmpsens import zone_theta as zth


SHED_TOL = 1e-6  # MW
SCARCE_KEYS = ("n_res", "n_line", "n_short")  # solve counters of scarcity pricing: samples with reserve price > 0 / line overload / reserve shortfall


def solve_samples(net, pd0, loaded, x, cols, target=None, face=None, mon=None, faces=True):
    """OPF of each row of x (n, k) MW added to the loads: LMP (n, len(cols)) $/MWh at bus indices cols, shed (n,) MW,
    and solve counters st: t (s, OPF wall time, face LPs excluded), lp (LP solves), resolves (constraint-generation
    re-solves), lines (lines monitored afterwards; 0 for direct), basis (direct solves made only to warm-start the
    face LPs, monitored path), t_warm (s, their time, also inside t_face; direct path: 0, the face LPs warm-start from
    the sample's own solve, which is inside t). mon None: one direct Network.solve per sample;
    else mon (a lmpsens.monitored.MonitoredOPF of net) solves the whole batch by constraint generation (its
    monitored set grows and is kept). With target (a bus index), also returns a dict of up/dn (n,) $/MWh, the max and
    min LMP at that bus over the optimal dual face (lmpsens.dcopf.DualFace, a separate model, so the OPF warm
    start is untouched), computed only where shed > SHED_TOL (the dual can be non-unique there; spill alone does not gate: at the forecast load
    texas2k already spills ~65 MW, and without shed the up - dn gap is only chord-slope tolerance) and set to
    the solver's LMP elsewhere and where the face LPs fail; gated (n,) bool, ok (n,) bool (all face LPs optimal and
    |D* - cost| check passed), dfail (n,) bool (|D* - cost| check failed), solves (int, face LPs actually solved), t_face (s, their total time).
    face: a DualFace of net to reuse (default: a new one). faces=False skips the face LPs (and their warm-start
    solves): up = dn = the solver LMP, ok all True, solves 0. The statistics use the capped price min(LMP, VOLL)
    (lmpsens.dcopf.capped_lmp), which is unique at a bus that sheds, so the face LPs are only a check. The gate is system
    shed, not shed at the bus, so uniqueness at a non-shedding bus is not proved; empirically, over 1.2M texas2k IS samples,
    min(up, VOLL) - min(dn, VOLL) <= 0.79 $/MWh."""
    n = len(x)
    D = np.repeat(pd0.astype(float)[None], n, 0)
    D[:, loaded] += x
    face = (DualFace(net) if face is None else face) if target is not None and faces else None
    j = None if target is None else int(np.flatnonzero(np.asarray(cols) == target)[0])
    ok, dfail, extra, t_face = np.ones(n, bool), np.zeros(n, bool), 0, 0.0
    up = dn = None

    def face_lps(i):  # face LPs of sample i; the Network's last solve must be at D[i]
        nonlocal extra, t_face
        t1 = time.perf_counter()
        u, d, ok[i] = face.bounds(D[i], cost[i], target, warm=True)
        t_face += time.perf_counter() - t1
        dfail[i], extra = not face.dstar_ok, extra + face.n_lps
        if ok[i]:  # failed face LPs fall back to the solver LMP for both, so one nan / inf can't poison a mean
            up[i], dn[i] = u, d

    t0 = time.perf_counter()
    if mon is None:
        lmp, shed, cost = np.empty((n, len(cols))), np.empty(n), np.empty(n)
        gated, rp, rsh, lsl = np.zeros(n, bool), np.zeros(n), np.zeros(n), np.zeros(n)
        if face is not None:
            up, dn = np.empty(n), np.empty(n)
        for i in range(n):  # one LP per sample: no vectorised form
            r = net.solve(D[i])
            lmp[i], shed[i], cost[i] = r.lmp[cols], r.shed.sum(), r.cost
            if net.scarcity is not None:
                rp[i] = r.reserve_price or 0.0
                rsh[i] = r.reserve_short or 0.0
                lsl[i] = 0.0 if r.line_slack is None else r.line_slack.sum()
            if face is not None:
                up[i] = dn[i] = lmp[i, j]
                gated[i] = shed[i] > SHED_TOL
                if gated[i]:
                    face_lps(i)
        st = dict(t=time.perf_counter() - t0 - t_face, lp=n, resolves=0, lines=0, basis=0, t_warm=0.0)
        if net.scarcity is not None:
            st.update(n_res=int((rp > 0).sum()), n_line=int((lsl > SHED_TOL).sum()), n_short=int((rsh > SHED_TOL).sum()))
    else:
        r = mon.solve_batch(D, lmp_cols=cols)
        lmp, shed, cost = r["lmp"], r["shed"], r["cost"]
        st = dict(t=time.perf_counter() - t0, lp=r["solves"] + r["resolves"] + r["direct"], resolves=r["resolves"],
                  direct=r["direct"], lines=r["monitored"], basis=0, t_warm=0.0, spill=r["spill"])  # spill (n,) MW, monitored path only
        if "rprice" in r:  # scarcity pricing: samples with a positive reserve price / with line overload (unweighted counts)
            st.update(n_res=int((r["rprice"] > 0).sum()), n_line=int((r["lslack"] > SHED_TOL).sum()), n_short=int((r["rshort"] > SHED_TOL).sum()))
        if face is not None:
            up, dn = lmp[:, j].copy(), lmp[:, j].copy()
            gated = shed > SHED_TOL
            for i in np.flatnonzero(gated):
                t1 = time.perf_counter()
                net.solve(D[i])  # a direct solve only for D*'s warm basis (texas2k: 0.34 s per sample vs 1.7 s cold)
                st["basis"] += 1
                st["t_warm"] += time.perf_counter() - t1
                face_lps(i)
    if target is None:
        return lmp, shed, st
    if face is None:  # faces off: no face LPs, the bounds collapse to the solver LMP
        up, dn, gated = lmp[:, j].copy(), lmp[:, j].copy(), shed > SHED_TOL
    bd = dict(up=up, dn=dn, gated=gated, ok=ok, dfail=dfail, solves=extra, t_face=t_face)
    if mon is not None and "rprice" in r:
        bd["rprice"] = r["rprice"]  # (n,) reserve price, $/MW-h; only with scarcity pricing
    elif mon is None and net.scarcity is not None:
        bd["rprice"] = rp
    return lmp, shed, st, bd


# samples per pool task; each chunk starts from a cold basis (texas2k: ~0.7 s for the first Network.solve, then
# ~20 ms), so chunks are long against that but short enough to balance across workers; IS samples also need face LPs
IS_CHUNK, PLAIN_CHUNK = 250, 1000


BLOCK = 5000  # samples drawn, solved and reduced at a time (peak memory ~ independent of n); a multiple of IS_CHUNK, PLAIN_CHUNK


PILOT_N, PILOT_SEED_OFFSET = 200, 1000  # monitored-set pilot: PILOT_N nominal draws, seed = case seed + offset


MON_RESET = 2  # a worker's monitored set is rebuilt from the seeded set once it exceeds MON_RESET times its size (see _solve_chunk)


_W = {}  # per-process solver state: net, face, pd, mon (MonitoredOPF or None)


def seed_monitored(net, pd0, loaded, x_pilot, P=None):
    """A MonitoredOPF of net whose set holds the lines constraint generation adds on the forecast load pd0 (N,) MW
    and on pd0 + the pilot errors x_pilot (m, k) MW at the loaded buses. P: its PTDF (L, N), if already built."""
    mon = MonitoredOPF(net, P=P)
    mon.solve_batch(pd0[None].astype(float))
    D = np.repeat(pd0.astype(float)[None], len(x_pilot), 0)
    D[:, loaded] += x_pilot
    mon.solve_batch(D)
    return mon


def start_solver(net, pd0, m, solver, seed):
    """The sampling solver for model m: (None, pilot) for solver 'direct'; for 'monitored', (MonitoredOPF seeded by
    seed_monitored from PILOT_N draws of sample(m) with seed + PILOT_SEED_OFFSET, pilot) with pilot: lines (the
    seeded set, a list; None for direct), seed, n, t (s, PTDF build + pilot solves)."""
    if solver == "direct":
        return None, dict(lines=None, seed=None, n=0, t=0.0)
    t0 = time.perf_counter()
    ps = seed + PILOT_SEED_OFFSET
    mon = seed_monitored(net, pd0, m["loaded"], zth.sample(np.random.default_rng(ps), m, PILOT_N)[0])
    return mon, dict(lines=list(mon.mon), seed=ps, n=PILOT_N, t=time.perf_counter() - t0)


def solver_text(solver, st, pilot):
    """Summary sentence on the OPF solver and its counters (solve_times st, start_solver pilot)."""
    if solver == "direct":
        return f"OPF: one direct Network.solve (B-theta form) per sample, {st['lp']} LP solves."
    return (f"OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for "
            f"the full network, flow check 1e-6 MW), set seeded from the forecast load and a {pilot['n']}-draw pilot "
            f"(seed {pilot['seed']}): {len(pilot['lines'])} lines, growing per worker to at most {st['lines']}; "
            f"{st['lp']} LP solves of which {st['resolves']} re-solves and {st.get('direct', 0)} samples with more than "
            f"{MonitoredOPF.K_DEFAULT} violated lines solved directly on the full network (pilot {pilot['t']:.1f} s, not counted); "
            f"plus {st['basis']} direct Network.solve calls only to warm-start the dual-face LPs of gated samples."
            + (f" Scarcity pricing (lmpsens.dcopf.Scarcity), unweighted theta0 samples: reserve price > 0 in {st['n_res']}, "
               f"reserve shortfall below the requirement in {st['n_short']}, line-limit overload in {st['n_line']} of them." if "n_res" in st else ""))


def hour_states(hours, mon, monitored):
    """{hour: solver state dict (net, face None, pd, mon, faces False, init)} for the hourly operating points `hours` ({hour: (pd_h (N,)
    MW, Network_h)}) of a worker. Each hour has its own MonitoredOPF (or None for direct solves, monitored None) seeded from `monitored`, with
    the PTDF of mon (the topology is the same at every hour) shared, so the cost of an hour is its Gurobi model."""
    return {h: dict(net=n_, face=None, pd=p_, faces=False, init=None if monitored is None else list(monitored),
                    mon=None if monitored is None else MonitoredOPF(n_, monitored=monitored, P=mon.P)) for h, (p_, n_) in hours.items()}


def _pool_init(source, barrier=None, monitored=None, faces=True):
    """Pool initializer: this process's own Network and DualFace, built once, and with monitored (a list of line
    indices) a MonitoredOPF starting from that set (else direct solves). source: a picklable no-argument callable
    returning (pd0 (N,) MW, Network) or with a third element {hour: (pd_h, Network_h)} (hourly operating points, see hour_states), e.g.
    experiments.grid_cases.pool_source(case), or a pair (pd0, picklable
    no-argument Network factory), e.g. for tests. barrier: if given, waited on when the build
    is done (make_pool uses it so the caller can wait for every worker). faces=False: no DualFace, face LPs skipped."""
    try:
        if callable(source):
            pd0, net, *hrs = source()
        else:
            pd0, net = source[0], source[1]()
            hrs = []
        mon = None if monitored is None else MonitoredOPF(net, monitored=monitored)
        _W.update(net=net, face=DualFace(net) if faces else None, pd=pd0, mon=mon, faces=faces,
                  init=None if monitored is None else list(monitored))
        if hrs:
            _W["hours"] = hour_states(hrs[0], mon, monitored)
    except BaseException:
        _W.clear()
        if barrier is not None:
            barrier.abort()  # make_pool's wait raises BrokenBarrierError now, not after its 1800 s timeout
        raise
    if barrier is not None:
        barrier.wait()


def _solve_chunk(task):
    """solve_samples on one chunk (x (m, k), loaded, cols, target[, hour]) with this process's solver (that hour's operating point
    from _W["hours"] when the task has an hour, else the snapshot's). The Gurobi models are
    reset first, so each chunk starts from a cold basis; the monitored set (if any) is kept, so it grows over the
    worker's chunks until it exceeds MON_RESET times the seeded set, when it is rebuilt from the seeded set (only degenerate-dual
    LMPs can depend on which worker solved which chunk)."""
    x, loaded, cols, target, *hr = task
    w = _W if not hr or hr[0] is None else _W["hours"][hr[0]]
    mon = w.get("mon")
    if mon is not None and w.get("init") is not None and len(mon.mon) > MON_RESET * max(len(w["init"]), 1):
        # Every row of the monitored set costs time in every later solve (the scan's extreme points grow it from ~14 to ~100 lines:
        # plain samples then solve 3-10x slower), so a set that has grown well past the seeded one is rebuilt from the seed.
        mon._model.dispose()
        mon = w["mon"] = MonitoredOPF(w["net"], monitored=w["init"], P=mon.P)
    (w["net"] if mon is None else mon)._model.reset()
    if w.get("face") is not None:
        w["face"]._model.reset()
    return solve_samples(w["net"], w["pd"], loaded, x, cols, target=target, face=w.get("face"), mon=mon,
                         faces=w.get("faces", True))


def make_pool(source, workers, monitored=None, faces=True):
    """Process pool of `workers` (spawn, so no Gurobi env is inherited) whose processes run _pool_init(source, barrier,
    monitored, faces), or None for workers <= 1. Returns only after every worker has finished _pool_init, so start-up is not
    in later timings. Close it with terminate() (or use it as a context manager)."""
    if workers <= 1:
        return None
    import multiprocessing

    ctx = multiprocessing.get_context("spawn")
    barrier = ctx.Barrier(workers + 1)
    pool = ctx.Pool(workers, initializer=_pool_init, initargs=(source, barrier, monitored, faces))
    try:
        barrier.wait(timeout=1800)
    except BaseException:
        pool.terminate()
        raise
    return pool


def solve_times(st, n):
    """Batch solve summary from solve_chunks' counters st over n samples: t_solve (s, OPF time summed over chunks),
    ms (per sample), t_chunk_max (s, slowest chunk), lp (sampling LP solves), resolves, lines (largest monitored
    set), basis (direct solves for face-LP warm starts), t_warm (s, their time), ms_warm (per sample, OPF + warm-start solves)."""
    t = np.asarray(st["t"])
    return dict(t_solve=t.sum(), ms=1e3 * t.sum() / max(n, 1), t_chunk_max=t.max(initial=0.0), lp=int(st["lp"]),
                resolves=int(st["resolves"]), direct=int(st.get("direct", 0)), lines=int(st["lines"]), basis=int(st["basis"]),
                ms_warm=1e3 * (t.sum() + st.get("t_warm", 0.0)) / max(n, 1), t_warm=float(st.get("t_warm", 0.0)),
                **{k_: int(st[k_]) for k_ in SCARCE_KEYS if k_ in st})


def solve_chunks(pool, chunks, loaded, cols, target):
    """solve_samples over an iterable of x chunks (m_j, k), in a process pool (pool.imap, chunk order kept) or, with
    pool None, in this process (_W set by the caller); outputs concatenated in sample order; counters: t (per-chunk
    OPF times, s), lp and resolves summed, lines the max; face solves and t_face summed."""
    tasks = ((x, loaded, cols, target) for x in chunks)
    return merge_solves(list(pool.imap(_solve_chunk, tasks) if pool is not None else map(_solve_chunk, tasks)), cols)


def merge_solves(outs, cols):
    """solve_chunks' outputs and counters from the list of per-chunk _solve_chunk outputs (chunk order)."""
    if not outs:  # no samples
        z, b = np.empty(0), np.zeros(0, bool)
        return (np.empty((0, len(cols))), z, dict(t=z, lp=0, resolves=0, direct=0, lines=0, basis=0, t_warm=0.0),
                dict(up=z, dn=z, gated=b, ok=b, dfail=b, solves=0, t_face=0.0))
    lmp, shed = (np.concatenate([o[j] for o in outs]) for j in range(2))
    st = dict(t=np.array([o[2]["t"] for o in outs]), lp=sum(o[2]["lp"] for o in outs),
              resolves=sum(o[2]["resolves"] for o in outs), direct=sum(o[2].get("direct", 0) for o in outs), lines=max(o[2]["lines"] for o in outs),
              basis=sum(o[2]["basis"] for o in outs), t_warm=sum(o[2]["t_warm"] for o in outs),
              **{k_: sum(o[2].get(k_, 0) for o in outs) for k_ in SCARCE_KEYS if any(k_ in o[2] for o in outs)})
    bd = {k_: (sum(o[3][k_] for o in outs) if k_ in ("solves", "t_face") else np.concatenate([o[3][k_] for o in outs]))
          for k_ in outs[0][3]}
    return lmp, shed, st, bd


def solve_blocks(pool, blocks, loaded, cols, target, size, on_block=None):
    """solve_chunks over an iterable of x blocks (b, k), each cut into chunks of `size` rows, one block at a time (the
    pool's task feeder would otherwise queue every chunk of a lazy iterable at once). Same outputs as solve_chunks
    on the concatenated blocks when every block but the last is a multiple of `size`. on_block(outs): called after each
    block with the list of per-block outputs so far (for progress lines and partial saves)."""
    outs = []
    for xb in blocks:
        outs.append(solve_chunks(pool, (xb[lo:lo + size] for lo in range(0, len(xb), size)), loaded, cols, target))
        if on_block is not None:
            on_block(outs)
    return cat_solves(outs)


def block_progress(label, n, every=None, save=None):
    """on_block callback for solve_blocks: one line per block (samples done of n, gated samples, elapsed, ETA, face LP
    time summed over workers); every `every` blocks (default: about 20 saves per run) and at the end, save(outs)."""
    t0, every_ = time.perf_counter(), every

    def cb(outs):
        nonlocal every_
        done, el = sum(len(o[1]) for o in outs), time.perf_counter() - t0
        gated = sum(int((o[1] > SHED_TOL).sum()) for o in outs)
        print(f"{label}: {done}/{n} samples, {gated} shed, {el:.0f} s, ETA {el * (n - done) / done:.0f} s, "
              f"face LPs + warm starts {sum(o[3]['t_face'] + o[2]['t_warm'] for o in outs):.0f} s", flush=True)
        if save is not None:
            every_ = every_ or max(1, round(n / len(outs[0][1]) / 20))
            if len(outs) % every_ == 0 or done >= n:
                save(outs)
    return cb


def save_is_partial(out, samp, res):
    """After each finished stage of is_main: the sample rows so far (same columns as samples.parquet) and the estimates
    so far (one row per run, the fields of the summary), so a run killed in a later stage keeps them."""
    write_atomic(pd.concat(samp, ignore_index=True), out / "samples_partial.parquet")
    pd.DataFrame.from_dict(res, orient="index").to_csv(out / "estimates_partial.csv")


def write_atomic(df, path):
    """df.to_parquet(path) through a temporary file and a rename, so a kill mid-write leaves the previous version."""
    tmp = path.with_suffix(".tmp")
    df.to_parquet(tmp, index=False)
    tmp.replace(path)


def cat_solves(outs):
    """Concatenate (lmp, shed, st, bd) outputs of solve_chunks / solve_blocks in order (counters summed, lines max)."""
    cat = np.concatenate
    lmp, shed = cat([o[0] for o in outs]), cat([o[1] for o in outs])
    sts = [o[2] for o in outs]
    st = dict(t=cat([s_["t"] for s_ in sts]), lp=sum(s_["lp"] for s_ in sts), resolves=sum(s_["resolves"] for s_ in sts), direct=sum(s_.get("direct", 0) for s_ in sts),
              lines=max(s_["lines"] for s_ in sts), basis=sum(s_["basis"] for s_ in sts),
              t_warm=sum(s_["t_warm"] for s_ in sts),
              **{k_: sum(s_.get(k_, 0) for s_ in sts) for k_ in SCARCE_KEYS if any(k_ in s_ for s_ in sts)})
    bd = {k_: (sum(o[3][k_] for o in outs) if k_ in ("solves", "t_face") else cat([o[3][k_] for o in outs]))
          for k_ in outs[0][3]}
    return lmp, shed, st, bd


def sheds(net, pd0, loaded, x):
    """(n,) bool: shedding > SHED_TOL MW for each row of x (n, k)."""
    return solve_samples(net, pd0, loaded, x, np.array([0]))[1] > SHED_TOL
