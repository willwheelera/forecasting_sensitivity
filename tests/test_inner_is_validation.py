import numpy as np
import pytest

from experiments import inner_is_validation as iv


@pytest.mark.slow
def test_synthetic_nested_matches_exact(monkeypatch):
    """Noise-corrected nested variance of T over draws agrees with the exact one (ratio near 1) at reduced B and REPS."""
    monkeypatch.setattr(iv, "B", 40)
    monkeypatch.setattr(iv, "REPS", 3)
    df, _ = iv.run_synthetic()
    r = ((df.nested_var - df.noise_strat) / df.exact_var).groupby([df.E, df.bus]).mean()
    assert (r.between(0.6, 1.4)).all(), r
    assert (df.dropped == 0).all()
