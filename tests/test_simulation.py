import numpy as np
import pandas as pd
import pytest

import csawpy as cs


def test_gap_changes_family_before_scoring():
    starts = np.array([0, 50, 100, 150, 300, 350, 400, 450])
    windows = pd.DataFrame(dict(chrom="chr1", start=starts, end=starts + 100))
    truth = pd.Series([False] * 4 + [True] * 4)
    tests = pd.DataFrame({"PValue": [0.8] * 4 + [0.001, 0.03, 0.05, 0.1]})
    for gap, expected in [(0, [False, True]), (100, [True])]:
        ids = cs.merge_windows(windows, tol=gap).ids
        assert truth.groupby(ids).any().tolist() == expected
        assert (cs.combine_tests(ids, tests).FDR < 0.05).tolist() == expected


def test_duplicate_covariate_rejected():
    x = np.column_stack((np.ones(8), np.repeat([0, 1], 4), np.repeat([0, 1], 4)))
    with pytest.raises(ValueError, match="rank"):
        cs.test_windows(
            np.ones((10, 8)), x, [0, 1, 0], library_sizes=np.ones(8), dispersion=0.1
        )
