"""Check stable window IDs through GenomicRanges, csaw and regional BH."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import csawpy as cs

ROOT = Path(__file__).parents[1] / "reference" / "boundary"


def compare(fixture, shift=0):
    windows = pd.DataFrame(fixture["windows"]).set_index("id")
    fragments = pd.DataFrame(fixture["fragments"]).set_index("id")
    fragments.loc["f1", ["start", "end"]] += shift
    counts = cs.count_windows(windows, {"sample": fragments})
    assert counts.index.equals(windows.index)
    assert counts.loc["left", "sample"] == counts.loc["right", "sample"] == 1
    np.testing.assert_array_equal(counts["sample"], windows["count"])

    clusters = cs.merge_windows(windows, tol=2)
    ids = pd.Series(clusters.ids, index=windows.index)
    expected = pd.DataFrame(fixture["regions"]).set_index("id")
    assert ids.to_dict() == windows["region"].to_dict()
    bounds = expected[["chrom", "start", "end"]].reset_index(drop=True)
    pd.testing.assert_frame_equal(clusters.regions, bounds)
    combined = cs.combine_tests(ids, windows).set_index("region_id").loc[expected.index]
    for key in ("PValue", "FDR"):
        np.testing.assert_allclose(combined[key], expected[key], rtol=0, atol=1e-14)
    np.testing.assert_array_equal(combined.FDR < 0.05, expected.FDR < 0.05)


def test_nested_windows_and_gap_ties():
    fixture = json.loads((ROOT / "expected.json").read_text())
    compare(fixture)
    with pytest.raises(AssertionError):
        compare(fixture, shift=1)


def test_last_partial_window_is_omitted():
    windows = cs.sliding_windows({"chrA": 25, "chrB": 9}, width=10, spacing=10)
    assert windows.values.tolist() == [["chrA", 0, 10], ["chrA", 10, 20]]


def test_random_membership_matches_csaw():
    fixture = json.loads((ROOT / "random.json").read_text())
    for case in fixture["cases"]:
        windows = pd.DataFrame(case["windows"])
        clusters = cs.merge_windows(windows, tol=case["tol"])
        np.testing.assert_array_equal(clusters.ids, case["ids"])
        pd.testing.assert_frame_equal(clusters.regions, pd.DataFrame(case["regions"]))
