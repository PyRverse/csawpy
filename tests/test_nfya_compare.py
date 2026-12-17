"""Gate checks of the NF-YA comparison on committed csaw output, without BAMs."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

import csawpy as cs

ROOT = Path(__file__).parents[1] / "reference"
spec = importlib.util.spec_from_file_location("nfya", ROOT / "nfya" / "compare.py")
nfya = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nfya)


def fixture():
    data = json.loads((ROOT / "boundary" / "expected.json").read_text())
    windows = pd.DataFrame(data["windows"])
    return windows, pd.DataFrame(data["regions"])


def gate(ids):
    windows, regions = fixture()
    rows, call, _ = nfya.regional_gate(
        windows, windows, regions, ids, windows.PValue, nfya.BUDGETS["aggregation"]
    )
    return rows, call


def test_correct_grouping_passes_with_identical_window_pvalues():
    windows, _ = fixture()
    rows, call = gate(cs.merge_windows(windows, tol=2).ids)
    assert all(row["passed"] for row in rows), rows
    assert call["passed"] and call["r_calls"] == 2


def test_faulty_grouping_fails_although_window_pvalues_agree():
    windows, regions = fixture()
    wrong = nfya.faulty_ids(windows, tol=2)
    # The gap of exactly two bases between right and tie now splits a region.
    assert wrong.max() == len(regions) + 1
    rows, call = gate(wrong)
    failed = {row["quantity"] for row in rows if not row["passed"]}
    assert {"region_membership", "region_bounds", "region_count"} <= failed
    assert "region_fdr_per_window" in failed
    # Five regions instead of four: three regional calls instead of two.
    combined = cs.combine_tests(wrong, windows)
    assert (len(combined), int((combined.FDR < 0.05).sum())) == (5, 3)
    assert (regions.FDR < 0.05).sum() == 2


def test_budget_and_decision_helpers():
    row = nfya.numeric("x", ["a", "b"], [1.0, 2.0], [1.0, 2.0001], (2e-7, 2e-5))
    assert not row["passed"] and row["worst_id"] == "b" and row["n_outside"] == 1
    assert nfya.numeric("x", ["a"], [np.inf], [np.inf], (0, 0))["passed"]
    call = nfya.decisions("w", ["a", "b"], [0.04, 0.2], [0.06, 0.2])
    assert call["discordant"] == ["a"] and not call["passed"]
    assert nfya.exact("e", [[1, 2], [3, 4]], [[1, 2], [3, 5]])["n_outside"] == 1
