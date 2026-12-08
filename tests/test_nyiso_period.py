import numpy as np
import pandas as pd

from experiments.period import fold_index, season_cell

# Boundary days: Feb 29 / Mar 1 split season-years; Dec 31 / Jan 1 / Feb 28 share one.
DAYS = pd.DatetimeIndex(["2008-02-29", "2008-03-01", "2008-12-31", "2009-01-01", "2009-02-28",
                         "2009-03-01", "2026-02-28"])


def test_fold_index_season_year_boundaries():
    # Season-years: 2007, 2008, 2008, 2008, 2008, 2009, 2025.
    np.testing.assert_array_equal(fold_index(DAYS, [2008, 2025]), [-1, 0, 0, 0, 0, -1, 1])
    np.testing.assert_array_equal(fold_index(DAYS, [2009, 2007]), [1, -1, -1, -1, -1, 0, -1])


def test_season_cell_groups_winter_across_new_year():
    # Dec 2008 - Feb 2009 is one winter cell; Feb 2008 and Mar 2008 differ in season and year.
    np.testing.assert_array_equal(season_cell(DAYS), [0, 1, 2, 2, 2, 3, 4])
