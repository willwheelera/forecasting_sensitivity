import numpy as np
from experiments import nested as nst


def test_strata_inner_text_per_stratum_counts():
    txt = ("Inner samples: n0 = 300 from p_thetab (round(alpha R), alpha = 0.5, R = 600) shared by every test bus, and n_j = [300, 300] "
           "from bus j's own. Every bus uses all N = 1500 samples with w.")
    out = nst.strata_inner_text(txt, np.array([1024, 948]))
    assert "n0 = [512, 474]" in out and "R_h = [1024, 948]" in out
    assert "all N = [1536, 1422] samples" in out  # N_h = n0 + sum n_j = 1.5 R_h for two buses
    assert "R = 600" not in out and nst.strata_inner_text(out, np.array([1024, 948])) == out
