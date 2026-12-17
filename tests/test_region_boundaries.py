"""Check stable window IDs through GenomicRanges, csaw and regional BH."""

import json
import re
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


def fragments_from_reads(fixture):
    # SAM POS is one-based. Reverse reads extend from the alignment end, which
    # includes reference-consuming CIGAR operations. Clip at chromosome ends.
    ext, lengths, rows = fixture["ext"], fixture["lengths"], []
    for read in fixture["reads"]:
        left = read["pos"] - 1
        if read["reverse"]:
            span = sum(map(int, re.findall(r"(\d+)[MDN=X]", read["cigar"])))
            left += span - ext
        end = min(left + ext, lengths[read["chrom"]])
        rows.append((read["sample"], read["chrom"], max(left, 0), end))
    return pd.DataFrame(rows, columns=["sample", "chrom", "start", "end"])


def partial_windows(fixture, width=None):
    expected = pd.DataFrame(fixture["windows"]).set_index("id")
    width = fixture["width"] if width is None else width
    windows = cs.sliding_windows(fixture["lengths"], width, fixture["spacing"])
    windows.index = windows.chrom + ":" + windows.start.astype(str)
    windows.index += "-" + windows.end.astype(str)
    fragments = fragments_from_reads(fixture)
    pd.testing.assert_frame_equal(fragments, pd.DataFrame(fixture["fragments"]))
    samples = {s: f.drop(columns="sample") for s, f in fragments.groupby("sample")}
    counts = cs.count_windows(windows, samples)

    # csaw keeps windows truncated at chromosome ends. The intended difference
    # is exactly the set of R windows narrower than the requested width.
    dropped = expected.index.difference(windows.index)
    assert windows.index.isin(expected.index).all()
    assert set(dropped) == set(expected.index[expected.width < fixture["width"]])
    assert len(windows) + len(dropped) == len(expected)
    kept = expected.loc[windows.index]
    assert (kept.end - kept.start == kept.width).all()
    for sample in samples:
        np.testing.assert_array_equal(counts[sample], kept[f"csaw_{sample}"])
        np.testing.assert_array_equal(counts[sample], kept[f"granges_{sample}"])
    return dropped


def test_trailing_partial_windows_match_csaw_after_drop():
    fixture = json.loads((ROOT / "partial.json").read_text())
    assert (fixture["R"], fixture["csaw"]) == ("4.6.1", "1.46.0")
    dropped = partial_windows(fixture)
    assert sorted(dropped) == [
        "chrA:900-1000",
        "chrA:950-1000",
        "chrB:150-260",
        "chrB:200-260",
        "chrB:250-260",
        "chrC:0-100",
        "chrC:50-100",
    ]
    # Fragments in truncated windows are real counts that csawpy does not report.
    windows = pd.DataFrame(fixture["windows"]).set_index("id")
    assert windows.loc[dropped, ["csaw_s1", "csaw_s2"]].to_numpy().sum() == 19
    # A run with a narrower width would yield windows R never reported.
    with pytest.raises(AssertionError):
        partial_windows(fixture, width=fixture["width"] - 1)


def test_random_membership_matches_csaw():
    fixture = json.loads((ROOT / "random.json").read_text())
    for case in fixture["cases"]:
        windows = pd.DataFrame(case["windows"])
        clusters = cs.merge_windows(windows, tol=case["tol"])
        np.testing.assert_array_equal(clusters.ids, case["ids"])
        pd.testing.assert_frame_equal(clusters.regions, pd.DataFrame(case["regions"]))
