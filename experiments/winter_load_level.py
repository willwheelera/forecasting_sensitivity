"""Winter evening load level of the two grids: per-zone factor (Dec-Feb mean evening forecast load / summer mean evening forecast load of the
same hourly data, grid_cases.evening_factor) and the resulting total evening load (MW) of the snapshot network in each season.
Writes results/winter_load_level/summary.md.  Run: uv run python -m experiments.winter_load_level   (no randomness, no OPF solves)"""

import numpy as np
import pandas as pd

from experiments import grid_cases as gc


def main():
    lines = ["# Winter vs summer evening load level (MW; hours 16-19 average)\n"]
    for case in ("ny", "texas2k"):
        gc.set_season("summer")
        pd_s = gc.load_network(case)[0].pd.sum()
        gc.set_season("winter")
        fac, pd_w = gc.evening_factor(case), gc.load_network(case)[0].pd.sum()
        gc.set_season("summer")
        lines += [f"## {case}: total evening load summer {pd_s:.0f} MW, winter {pd_w:.0f} MW, ratio {pd_w / pd_s:.3f}\n",
                  fac.round(3).to_frame("winter/summer factor").to_markdown(), ""]
    out = gc.ROOT / "results" / "winter_load_level" / "summary.md"
    out.write_text("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
