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
from dataclasses import dataclass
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
            if n > 3:
                raise ValueError(f"generator {g}: cost polynomial of degree {n - 1} > 2")
            out[g, :n] = row[4:4 + n][::-1]  # file order is c(n-1) ... c0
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


def from_matpower(case, cost="linear", voll=1000.0, spill_cost=None) -> Network:
    """Network for a MatpowerCase (or a path to one), loads not included (pass case.pd to solve).

    cost="linear": each in-service generator's offer is c1 of its polynomial cost ($/MWh); c0 and c2
    are dropped. Generator bounds are [Pmin, Pmax] (MW), flow limits rate_a (MW, 0 = unlimited),
    reactances x * tap (p.u.; only their ratios matter). The reference bus is the type-3 bus.
    """
    if not isinstance(case, MatpowerCase):
        case = read_matpower(case)
    if cost != "linear":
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
    return Network(
        n_bus=len(bus),
        lines=[(index[int(f)], index[int(t)]) for f, t in br[on, :2]],
        reactance=br[on, 3] * tap,
        flow_limit=np.where(rate > 0, rate, np.inf),
        gen_bus=[index[int(b)] for b in gen[g_on, 0]],
        gen_cost=case.poly_cost()[g_on, 1],
        gen_pmax=gen[g_on, 8],
        gen_pmin=gen[g_on, 9],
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
