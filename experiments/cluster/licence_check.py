"""Cluster test job: print the gurobipy and Gurobi versions, solve a tiny LP, then hand the remaining arguments to experiments.joint_hours.

    uv run python -m experiments.cluster.licence_check --case texas2k [joint_hours arguments]

Run by the TEST job of experiments/cluster/submit.py. A licence or version mismatch fails at the LP, in seconds, before the hourly code path starts.
"""
import sys

import gurobipy as gp


def tiny_lp():
    """Solve min x + 2y s.t. x + y >= 1, x, y >= 0 and return the optimal value (1.0)."""
    m = gp.Model()
    m.Params.OutputFlag = 0
    x, y = m.addVar(), m.addVar()
    m.addConstr(x + y >= 1)
    m.setObjective(x + 2 * y)
    m.optimize()
    return m.ObjVal


def main(argv=None):
    from experiments import joint_hours

    print("gurobipy", gp.__version__, "| Gurobi", ".".join(map(str, gp.gurobi.version())), flush=True)
    print("tiny LP objective", tiny_lp(), "(expected 1.0)", flush=True)
    joint_hours.main(sys.argv[1:] if argv is None else argv)


if __name__ == "__main__":
    main()
