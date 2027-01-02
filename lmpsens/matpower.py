"""MATPOWER case files (e.g. PGLib-OPF) as DC networks.

`read_matpower` parses the numeric matrices of a version-2 MATPOWER .m file as plain text (nothing in
the file is executed). `from_matpower` builds a `dcopf.Network` from it with linear generator costs.
DC model, as MATPOWER's makeBdc: flow on a branch = (theta_from - theta_to) / (x * tap), tap 0 read as
1; out-of-service branches and generators are dropped; rate_a 0 means unlimited. Phase shifts and
shunt conductances are not modelled, so the loader refuses cases that have them.

PGLib-OPF case files live in data/pglib/, downloaded from github.com/power-grid-lib/pglib-opf at
PGLIB_TAG (commit PGLIB_COMMIT) as raw text; SHA-256 sums in PGLIB_SHA256.
"""

import re
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from lmpsens.dcopf import Network

PGLIB_DIR = Path(__file__).resolve().parents[1] / "data" / "pglib"
PGLIB_TAG = "v23.07"
PGLIB_COMMIT = "dc6be4b2f85ca0e776952ec22cbd4c22396ea5a3"
PGLIB_SHA256 = {"pglib_opf_case118_ieee.m": "b1af0833849040c04babc3700631cff0d9afa66b79c5d3e13ae79bdf516cec78"}

_BLOCK = re.compile(r"mpc\.(\w+)\s*=\s*\[(.*?)\]\s*;", re.S)
_SCALAR = re.compile(r"mpc\.(\w+)\s*=\s*([-+0-9.eE]+)\s*;")


@dataclass
class MatpowerCase:
    """Raw MATPOWER matrices (columns as in MATPOWER's CASEFORMAT), bus numbers as in the file."""

    base_mva: float
    bus: np.ndarray  # (N, >=13)
    gen: np.ndarray  # (G, >=10)
    branch: np.ndarray  # (L, >=11)
    gencost: np.ndarray  # (G, 4 + n)

    @property
    def bus_ids(self):
        """(N,) MATPOWER bus numbers; Network bus i is bus_ids[i]."""
        return self.bus[:, 0].astype(int)

    @property
    def pd(self):
        """(N,) nodal real-power load, MW."""
        return self.bus[:, 2].copy()

    def poly_cost(self):
        """(G, 3) polynomial cost coefficients (c0, c1, c2): cost = c0 + c1 p + c2 p^2, $/h with p in MW."""
        gc = self.gencost
        if (gc[:, 0] != 2).any():
            raise ValueError("only polynomial (model 2) generator costs are supported")
        out = np.zeros((len(gc), 3))
        for g, row in enumerate(gc):
            n = int(row[3])
            c = row[4:4 + n][::-1]  # file order is c(n-1) ... c0
            if n > 3 and (c[3:] != 0).any():  # PowerWorld writes cubics with zero c3 (Texas2k)
                raise ValueError(f"generator {g}: cost polynomial of degree {n - 1} > 2")
            out[g, :min(n, 3)] = c[:3]
        return out


def read_matpower(path) -> MatpowerCase:
    """Parse bus, gen, branch, gencost and baseMVA from a MATPOWER .m file (text only)."""
    text = Path(path).read_text(encoding="ascii")
    text = "\n".join(line.split("%", 1)[0] for line in text.splitlines())
    blocks = {}
    for name, body in _BLOCK.findall(text):
        rows = [r.split() for r in re.split(r"[;\n]", body) if r.strip()]
        blocks[name] = np.array(rows, dtype=float)
    scalars = {name: float(v) for name, v in _SCALAR.findall(text)}
    missing = {"bus", "gen", "branch", "gencost"} - set(blocks)
    if missing:
        raise ValueError(f"{path}: missing mpc.{', mpc.'.join(sorted(missing))}")
    return MatpowerCase(scalars.get("baseMVA", 100.0), blocks["bus"], blocks["gen"], blocks["branch"],
                        blocks["gencost"])


def pwl_segments(c1, c2, pmin, pmax, k):
    """Split generators with quadratic cost c1 p + c2 p^2 into k equal-width linear segments.

    Inputs (G,). Returns (owner (S,), cost (S,) $/MWh, lo (S,) MW, hi (S,) MW). A generator with c2 = 0 keeps one
    segment. Segment [a, b] of [pmin, pmax] costs the secant slope c1 + c2 (a + b), so the piecewise-linear cost
    equals the quadratic at every breakpoint; slopes rise with p since c2 >= 0, so the LP fills segments in order.
    The first segment's lower bound is pmin, the others' 0, as each segment is a separate variable of width b - a.
    """
    n = np.where(c2 > 0, k, 1)
    owner = np.repeat(np.arange(len(c1)), n)
    j = np.arange(len(owner)) - np.repeat(np.cumsum(n) - n, n)  # segment index within its generator
    w = (pmax - pmin)[owner] / n[owner]
    a = pmin[owner] + j * w
    cost = c1[owner] + c2[owner] * (2 * a + w)
    lo = np.where(j == 0, pmin[owner], 0.0)
    return owner, cost, lo, lo + w


def from_matpower(case, cost="linear", voll=1000.0, spill_cost=None, segments=4) -> Network:
    """Network for a MatpowerCase (or a path to one), loads not included (pass case.pd to solve).

    cost="linear": each in-service generator's offer is c1 of its polynomial cost ($/MWh); c0 and c2
    are dropped. cost="pwl": the quadratic c1 p + c2 p^2 is replaced by `segments` linear pieces between Pmin and
    Pmax (pwl_segments); each piece is its own generator variable at the same bus, so Network.gen_* are per
    segment, not per unit. c0 is dropped (it does not change dispatch or prices). Generator bounds are [Pmin, Pmax] (MW), flow limits rate_a (MW, 0 = unlimited),
    reactances x * tap (p.u.; only their ratios matter). The reference bus is the type-3 bus.
    """
    if not isinstance(case, MatpowerCase):
        case = read_matpower(case)
    if cost not in ("linear", "pwl"):
        raise ValueError(f"unknown cost model {cost!r}")
    bus, gen, br = case.bus, case.gen, case.branch
    index = {b: i for i, b in enumerate(case.bus_ids)}
    if (bus[:, 4] != 0).any():
        raise ValueError("bus shunt conductance Gs is not modelled")
    on = br[:, 10] > 0
    if (br[on, 9] != 0).any():
        raise ValueError("phase-shifting transformers are not modelled")
    tap = np.where(br[on, 8] == 0, 1.0, br[on, 8])
    rate = br[on, 5]
    g_on = gen[:, 7] > 0
    ref = np.flatnonzero(bus[:, 1] == 3)
    if len(ref) != 1:
        raise ValueError(f"expected one reference (type 3) bus, found {len(ref)}")
    gen_bus = np.array([index[int(b)] for b in gen[g_on, 0]])
    pc = case.poly_cost()[g_on]
    pmin, pmax = gen[g_on, 9], gen[g_on, 8]
    if cost == "pwl":
        owner, c, pmin, pmax = pwl_segments(pc[:, 1], pc[:, 2], pmin, pmax, segments)
        gen_bus = gen_bus[owner]
    else:
        c = pc[:, 1]
    return Network(
        n_bus=len(bus),
        lines=[(index[int(f)], index[int(t)]) for f, t in br[on, :2]],
        reactance=br[on, 3] * tap,
        flow_limit=np.where(rate > 0, rate, np.inf),
        gen_bus=list(gen_bus),
        gen_cost=c,
        gen_pmax=pmax,
        gen_pmin=pmin,
        voll=voll,
        spill_cost=spill_cost,
        ref_bus=int(ref[0]),
    )


def pglib_case(name="pglib_opf_case118_ieee.m"):
    """(MatpowerCase, linear-cost Network) for a PGLib file in data/pglib/, after checking its SHA-256."""
    import hashlib

    path = PGLIB_DIR / name
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if name in PGLIB_SHA256 and digest != PGLIB_SHA256[name]:
        raise ValueError(f"{path}: SHA-256 {digest} differs from the recorded {PGLIB_TAG} file")
    case = read_matpower(path)
    return case, from_matpower(case)


TEXAS2K = (Path(__file__).resolve().parents[1] / "data" / "Texas2k_series2025" / "Texas2k_series25_case1_summerpeak"
           / "Texas2k_series25_case1_summerpeak.m")


NY_ONPEAK = (Path(__file__).resolve().parents[1] / "data" / "UW_PERFORM_NY" / "On_Peak_2019_v23"
             / "nyiso_on_peak_v23_shunts_as_gen.m")


def texas2k_fuel():
    """(1099,) str fuel label per unit of the Texas2k case, from the `mpc.genfuel` cell array (file order)."""
    txt = TEXAS2K.read_text()
    return np.array(re.findall(r"'([^']*)'", txt[txt.index("mpc.genfuel"):].split("};")[0]))


TEXAS2K_MUST_RUN = ("wind", "solar", "hydro", "other", "wood", "nuclear")  # zero-cost units and nuclear (Pmin ~88% of Pmax)
TEXAS2K_MERIT = ("ng", "coal", "dfo")  # committed in merit order; the case has no storage units


def avg_cost(case):
    """(G,) average variable cost at Pmax, c1 + c2 Pmax ($/MWh), from the polynomial costs."""
    pc = case.poly_cost()
    return pc[:, 1] + pc[:, 2] * case.gen[:, 8]


def scale_gas_cost(case, fuel, target=26.5):
    """Copy of `case` with every gas ("ng") unit's cost polynomial multiplied by one factor F such that the median
    gas average variable cost at Pmax is `target` $/MWh. Returns (case, F). Nothing else changes.
    The median is over all 507 gas units (F = 5.31), deliberately, since all units are available; the median over
    in-service units only would give 5.48."""
    gas = fuel == "ng"
    factor = target / np.median(avg_cost(case)[gas])
    gc = np.asarray(case.gencost, float).copy()
    for i in np.flatnonzero(gas):  # model 2: the n cost coefficients sit in columns 4:4+n
        gc[i, 4:4 + int(gc[i, 3])] *= factor
    return replace(case, gencost=gc), float(factor)


def scale_renewables(case, fuel, wind=1.0, solar=1.0):
    """Copy of `case` with wind / solar Pmax multiplied by `wind` / `solar`. Wind and solar Pmin are set to 0 (the file
    has 102 wind units with Pmin > 0, which would force output and make sampled wind below Pmin infeasible);
    thermal Pmin is unchanged."""
    gen = case.gen.copy()
    ren = np.isin(fuel, ("wind", "solar"))
    f = np.where(fuel == "wind", wind, np.where(fuel == "solar", solar, 1.0))
    gen[:, 8] *= f
    gen[ren, 9] = 0.0
    return replace(case, gen=gen)


def net_load_mw(case, fuel):
    """Forecast net load, MW: total load minus wind and solar Pmax (their expected output).
    All units are treated as available, so this subtracts the Pmax of all wind/solar units, including the 95 with
    status 0 in the file (in-service wind + solar Pmax is 53.7 GW; all units give 74.1 GW)."""
    return case.pd.sum() - case.gen[np.isin(fuel, ("wind", "solar")), 8].sum()


def commit_merit(case, fuel, net_load, buffer_mw, on0=None, merit=TEXAS2K_MERIT, avail=None):
    """(G,) bool commitment by fuel cost only (no start-up costs, network ignored). Must-run units are on: by default
    the fuels of TEXAS2K_MUST_RUN, or the (G,) bool `on0` if given. Units of the fuels `merit` are added in increasing
    average variable cost at Pmax until committed dispatchable (non-wind/solar)
    capacity >= net_load + buffer_mw (MW). A unit whose Pmin would push committed Pmin above net_load is skipped.
    avail: optional (G,) bool, only these units may be added (default all). Raises ValueError if the target is not
    reached (the Pmin skip rule or too little capacity), with the shortfall in MW. Status-0 units of the file are candidates unless `avail` excludes them (NY does); the Pmin check uses dispatchable Pmin only, as net_load already removes wind/solar Pmax."""
    gen = case.gen
    on = np.isin(fuel, TEXAS2K_MUST_RUN) if on0 is None else np.array(on0, bool)
    disp = on & ~np.isin(fuel, ("wind", "solar"))
    cap, pmin = gen[disp, 8].sum(), gen[disp, 9].sum()
    cand = np.flatnonzero(np.isin(fuel, merit) & ~on & (True if avail is None else np.asarray(avail, bool)))
    cand = cand[np.argsort(avg_cost(case)[cand], kind="stable")]
    target = net_load + buffer_mw
    for i in cand:  # greedy over units, sequential by nature (skips depend on the running Pmin)
        if cap >= target:
            break
        if pmin + gen[i, 9] > net_load:
            continue
        on[i] = True
        cap += gen[i, 8]
        pmin += gen[i, 9]
    if cap < target - 1e-6:
        raise ValueError(f"commit_merit: committed dispatchable capacity {cap:.0f} MW is {target - cap:.0f} MW short of the target {target:.0f} MW")
    return on


def fast_start_pick(case, eligible, q_mw):
    """(G,) bool of the fast-start units: the `eligible` ((G,) bool) units in merit order (average cost at Pmax, ascending,
    ties in file order), taken until their summed Pmax first reaches `q_mw` MW (the unit that reaches it is included).
    q_mw <= 0 picks none. Case-neutral part of texas2k_fast_start_mask and ny_fast_start_mask."""
    cand = np.flatnonzero(eligible)
    cand = cand[np.argsort(avg_cost(case)[cand], kind="stable")]
    cum = np.cumsum(case.gen[cand, 8])
    take = cand[:int(np.searchsorted(cum, q_mw)) + 1] if q_mw > 0 else cand[:0]
    mask = np.zeros(len(case.gen), bool)
    mask[take] = True
    return mask


def with_fast_start(case, status, fs, **network_kw):
    """Copy of `case` with the quick-start units `fs` ((G,) bool, offline in `status`) rewritten: Pmin = 0 and a flat linear
    cost c1 = max(average cost at Pmax, dearest Network segment dispatched at forecast load (case.pd) on the committed set
    `status`), so they never undercut committed units. `network_kw` (cost, voll, spill_cost, segments) go to from_matpower
    for that floor solve. The unit status is not changed (callers OR `fs` into `status`)."""
    flat = avg_cost(case)[fs]  # before the cost rewrite
    base = from_matpower(with_status(case, status), **network_kw)
    sol = base.solve(case.pd)  # floor: dearest segment running at forecast load, so quick-start units are not dispatched there
    flat = np.maximum(flat, base.gen_cost[sol.gen > 1e-6].max())
    gen = case.gen.copy()
    gen[fs, 9] = 0.0  # quick-start units can run at any level up to Pmax
    gc_ = np.asarray(case.gencost, float).copy()
    for k, i in enumerate(np.flatnonzero(fs)):  # model 2, n coefficients [.., c1, c0] -> flat c1 = average cost at Pmax
        n = int(gc_[i, 3])
        gc_[i, 4:4 + n] = 0.0
        gc_[i, 3 + n - 1] = flat[k]
    return replace(case, gen=gen, gencost=gc_)


def texas2k_fast_start_mask(case, fuel, status, q_mw):
    """(G,) bool of the fast-start units: the offline gas units that follow the committed set in the same merit order
    (average cost at Pmax, ascending; `case` has the gas-scaled costs), taken until their summed Pmax first reaches `q_mw` MW.
    The case file carries no unit type (mpc.gentype and the AUX UnitTypeCode are 'UN' for all units), so the quick-start
    capacity q_mw is a calibrated parameter, not a unit list."""
    return fast_start_pick(case, (np.asarray(fuel) == "ng") & ~np.asarray(status, bool), q_mw)


def with_status(case, status):
    """Copy of `case` with generator status set to `status` ((G,) bool); from_matpower keeps only status 1."""
    gen = case.gen.copy()
    gen[:, 7] = np.asarray(status, float)
    return replace(case, gen=gen)


def texas2k_case(cost="pwl", segments=4, gas_target=None):
    """(MatpowerCase, Network) for the Texas2k Series25 summer-peak case (TAMU synthetic grid, 2751 buses; bus area
    column 6 = ERCOT weather zone, 1..8 as in data_prep/texas2k_zones.py). Default cost: the case's quadratic costs
    as `segments` linear pieces per generator, since c1 alone gives a near-flat price (4.65 $/MWh at base load).
    The case's own unit status is kept. gas_target (e.g. 26.5 $/MWh) rescales gas costs (scale_gas_cost); the default
    None leaves the original costs, so existing results do not change."""
    case = read_matpower(TEXAS2K)
    if gas_target is not None:
        case, _ = scale_gas_cost(case, texas2k_fuel(), gas_target)
    return case, from_matpower(case)


TEXAS2K_CF = {"B": (0.272, 0.445), "A": (0.327, 0.232)}  # (wind, solar) capacity factors


def scale_load(case, factor):
    """Copy of `case` with each bus's real and reactive load multiplied by factor ((N,) per bus, or a scalar)."""
    bus = case.bus.copy()
    bus[:, 2:4] *= np.reshape(factor, (-1, 1)) if np.ndim(factor) else factor
    return replace(case, bus=bus)


def texas2k_operating_point(base="B", buffer_mw=4705.0, gas_target=26.5, cost="pwl", segments=4, voll=5000.0,
                            spill_cost=30.0, fast_start_mw=None, cf=None, load_scale=None):
    """Documented Texas2k operating point for sampling runs. Returns dict with `case` (committed MatpowerCase),
    `network` (Network on the fixed committed set; solve with `case.pd` as load), `status` ((G,) bool), `net_load`
    (MW), `seg_unit` ((S,) int, unit index in the case's gen order for each Network generator variable) and
    `seg_fuel` ((S,) str), so wind/solar variables to perturb in pmax are `np.flatnonzero(np.isin(seg_fuel, ("wind",
    "solar")))`, `wind_cf`, `solar_cf`, `gas_factor`, `fuel`.
    Defaults (sources: notes/texas2k_operating_sources.md): gas costs scaled so the median gas average cost at Pmax
    is `gas_target` = 26.5 $/MWh (EIA 2025 CC heat rate x Henry Hub); all status-0 units available, Pmin unchanged;
    wind/solar Pmax = capacity factor x nameplate, base "B" = ERCOT Jul-Aug HE17-20 (wind 0.272, solar 0.445),
    "A" = annual (0.327, 0.232); load = the case's fixed load (85.8 GW); one merit-order commitment (commit_merit)
    on the expected net load (MW) plus `buffer_mw` = 2025 mean Reg-Up + ECRS + Non-Spin (4705 MW); shed at `voll` = 5000
    $/MWh (ERCOT offer cap HCAP, 16 TAC 25.509; 2025 RT system lambda reached 4992), spill at `spill_cost` = 30 $/MWh
    (lost production tax credit; 2025 ERCOT RT negative prices cluster at -26 to -37).
    fast_start_mw = Q (MW) adds quick-start units (texas2k_fast_start_mask): the offline gas units next in merit order until
    their Pmax sum reaches Q. They get Pmin = 0 and a flat linear cost, the larger of their average cost at Pmax and the dearest segment dispatched at forecast load, so they never
    undercut committed units; `status` includes them and `fast_start` ((G,) bool) marks them. None (default) or 0: off,
    nothing else changes.
    Hourly operating point (experiments/grid_cases.hour_inputs): cf = (wind, solar) capacity factors overriding `base`, and
    load_scale ((N,) per-bus factor on the case's load) give the hour's expected load and renewables; the merit-order commitment
    and the fast-start set are then recomputed for that hour's net load. This is pragmatic: the snapshot's method applied hour by
    hour (no start-up costs or inter-hour constraints), not a unit commitment."""
    wind, solar = TEXAS2K_CF[base] if cf is None else cf
    fuel = texas2k_fuel()
    case, factor = scale_gas_cost(read_matpower(TEXAS2K), fuel, gas_target)
    if load_scale is not None:
        case = scale_load(case, load_scale)
    case = scale_renewables(case, fuel, wind, solar)
    nl = net_load_mw(case, fuel)
    status = commit_merit(case, fuel, nl, buffer_mw)
    fs = texas2k_fast_start_mask(case, fuel, status, fast_start_mw) if fast_start_mw else np.zeros(len(status), bool)
    if fs.any():
        case = with_fast_start(case, status, fs, cost=cost, voll=voll, spill_cost=spill_cost, segments=segments)
    status = status | fs
    case = with_status(case, status)
    units = np.flatnonzero(status)
    if cost == "pwl":
        pc, g = case.poly_cost()[units], case.gen[units]
        owner = pwl_segments(pc[:, 1], pc[:, 2], g[:, 9], g[:, 8], segments)[0]
    else:
        owner = np.arange(len(units))
    seg_unit = units[owner]
    return dict(case=case, network=from_matpower(case, cost=cost, voll=voll, spill_cost=spill_cost, segments=segments),
                status=status, net_load=nl, fast_start=fs,
                seg_unit=seg_unit, seg_fuel=fuel[seg_unit],
                wind_cf=wind, solar_cf=solar, gas_factor=factor, fuel=fuel)


def ny_fuel():
    """(649,) str fuel label per unit of the UW PERFORM NY case, from the `mpc.genfuel` cell array (file order)."""
    txt = NY_ONPEAK.read_text()
    return np.array(re.findall(r"'([^']*)'", txt[txt.index("mpc.genfuel"):].split("};")[0]))


NY_MERIT = ("ng", "coal", "dfo", "rfo")  # thermal fuels of the NY case that ny_commit_merit may switch on or off; every other unit keeps the file's status


def ny_reserve_ratio():
    """k = online Pmax (all status-1 units incl. wind and solar, MW) over total load (MW) of the NY On-Peak case file, about 1.148:
    the summer commitment's capacity margin, which the winter merit-order commitment keeps."""
    c = read_matpower(NY_ONPEAK)
    return float(c.gen[c.gen[:, 7] > 0, 8].sum() / c.pd.sum())


NY_UNITS_TABLE = NY_ONPEAK.parent / "GenCostTable4MATPOWERv23_ShuntsNotShown.csv"  # 615 rows = the case's units without the 34 shunts, same order, bus and Pmax
NY_EIA860 = NY_ONPEAK.parents[2] / "eia860" / "ny_ratings_2019.parquet"  # data_prep/eia860_ratings.py: EIA-860 2019 capacities; the case Pmax equals its nameplate (season-neutral, tests/test_ny_case.py)


def ny_commit_merit(case):
    """(G,) bool merit-order commitment of the NY units at the load of `case` (case.pd.sum() MW), for seasons other than summer.
    Only thermal units that are on in the file (the 2019 On-Peak case; the file-off ones are off in the Off-Peak case too, so unavailable,
    not uneconomic) are candidates: the winter set is a merit-order subset of the file-on thermal units. Every unit that is on in the file and not of a thermal fuel in NY_MERIT (hydro, nuclear, import, wind, solar, other, wood, the
    zero-capacity and negative pseudo-units; all zero or near-zero marginal cost or fixed) stays on, as must-run; offline non-thermal
    units stay off. Thermal units (ng, coal, dfo, rfo; file-on only) are then added in increasing average cost at Pmax
    (commit_merit) until total online Pmax >= k * load, k = ny_reserve_ratio(); the target is passed to commit_merit as net_load =
    load - (wind + solar Pmax) with buffer (k - 1) * load, so that its dispatchable-capacity test is the total-Pmax test."""
    fuel, g = ny_fuel(), case.gen
    ws = g[np.isin(fuel, ("wind", "solar")) & (g[:, 7] > 0), 8].sum()
    load = case.pd.sum()
    on0 = (g[:, 7] > 0) & ~np.isin(fuel, NY_MERIT)
    return commit_merit(case, fuel, load - ws, (ny_reserve_ratio() - 1.0) * load, on0=on0, merit=NY_MERIT, avail=g[:, 7] > 0)


def ny_fast_start_mask(case, q_mw, status=None):
    """(G,) bool of NY quick-start units: the file's offline (status 0) gas ("ng") units with Pmax > 0 in merit order
    (average cost at Pmax), until their summed Pmax first reaches `q_mw` MW (fast_start_pick). Same rule as Texas2k."""
    g = case.gen
    off = (g[:, 7] <= 0) if status is None else ~np.asarray(status, bool)  # offline in the file, or in the given commitment
    return fast_start_pick(case, (ny_fuel() == "ng") & off & (g[:, 8] > 0), q_mw)


def ny_case(voll=2000.0, spill_cost=30.0, fast_start_mw=None, load_scale=None, merit_commit=False):
    """(MatpowerCase, Network) for the UW PERFORM NY 2019 on-peak case (1576 buses, 2366 lines, 411 of 649 units on).
    Bus zones come from data_prep/ny_zones.py (data/UW_PERFORM_NY/bus_zones.csv), not from the case's area column.
    The case's own unit status is kept; cost is its linear c1 (0-207 $/MWh; no in-service unit has c2 != 0, so a pwl
    cost would change nothing). The 411 "on" units include 34 zero-capacity shunt pseudo-generators, a +-1 MW zero-cost
    shunt at bus 1263, and two fixed negative units at buses 651 and 799 (-800, -836 MW, Pmin = Pmax, likely exports).
    Shed at `voll` = 2000 $/MWh (NYISO offer hard cap; 2025-06-24 average RT LBMPs reached ~1300-3500), spill at
    `spill_cost` = 30 $/MWh (lost production tax credit).
    fast_start_mw = Q (MW): as for texas2k_operating_point, the next offline gas units in merit order (ny_fast_start_mask)
    join with status 1, Pmin 0 and a flat cost floored at the dearest unit running at forecast load (with_fast_start); the
    case then has more units on than the file. None (default) or 0: the file's own commitment, nothing else changes.
    load_scale ((N,) per-bus factor on the load, hourly operating points): the file's commitment is kept at every hour (pragmatic: the
    snapshot's method; the file's renewables are kept too).
    merit_commit (non-summer seasons): True = replace the file's commitment by ny_commit_merit at the (scaled) load of this case; a (G,) bool
    array = apply that given commitment (the winter NY runs commit once at the evening peak, grid_cases.ny_peak_commitment, and use the same
    set at the snapshot and every hour); default False = the file's own status (summer, bit-identical)."""
    case = read_matpower(NY_ONPEAK)
    if load_scale is not None:
        case = scale_load(case, load_scale)
    if merit_commit is True or isinstance(merit_commit, np.ndarray):
        case = with_status(case, ny_commit_merit(case) if merit_commit is True else np.asarray(merit_commit, bool))
    if fast_start_mw:
        status = case.gen[:, 7] > 0
        fs = ny_fast_start_mask(case, fast_start_mw, status)
        case = with_status(with_fast_start(case, status, fs, voll=voll, spill_cost=spill_cost), status | fs)
    return case, from_matpower(case, voll=voll, spill_cost=spill_cost)
