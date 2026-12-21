import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

import csawpy as cs

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location(
    "common_compare", ROOT / "reference/common/compare.py"
)
common = importlib.util.module_from_spec(spec)
spec.loader.exec_module(common)

DESIGN = np.column_stack((np.ones(4), [0, 0, 1, 1]))
OFFSET = np.log([3e5, 3.2e5, 4e5, 4.8e5])
GRID = 0.4757 + np.arange(-3e-5, 3.1e-5, 2e-6)
EMPTY_GROUP = np.array([[0, 0, 14, 21], [0, 0, 30, 25], [17, 12, 0, 0.0]])


def test_observer_keeps_the_ordinary_estimate():
    data = json.loads((ROOT / "reference/estimated-input.json").read_text())
    arrays = [np.array(data[k]) for k in ("counts", "design", "library_sizes")]
    seen = common.search(*arrays, np.ones(len(arrays[2])))
    assert seen["dispersion"] == cs.estimate_dispersion(*arrays)
    assert len(seen["path"]) > 5


def test_floored_determinant_matches_regular_matrices():
    info = np.array([[5.0, 2.0], [2.0, 3.0]])
    assert common.floored_logdet(info) == pytest.approx(np.log(11), abs=1e-14)
    singular = common.floored_logdet(np.array([[7.0, 7.0], [7.0, 7.0]]))
    assert singular == pytest.approx(np.log(1e-10) + np.log(7), abs=1)


def test_candidate_is_smooth_and_leaves_ordinary_windows_alone():
    values = [common.candidate_profile(EMPTY_GROUP, DESIGN, OFFSET, p) for p in GRID]
    assert common.jitter(GRID, np.array(values)) < 1e-11
    ordinary = np.array([[4, 9, 14, 21], [12, 8, 30, 25.0]])
    expected = common.profile(ordinary, DESIGN, OFFSET, GRID[:3])
    actual = [common.candidate_profile(ordinary, DESIGN, OFFSET, p) for p in GRID[:3]]
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-11)


@pytest.mark.xfail(strict=True, reason="unstable determinant for an empty group (#15)")
def test_runtime_objective_is_smooth_for_an_empty_group():
    values = common.profile(EMPTY_GROUP, DESIGN, OFFSET, GRID)
    assert common.jitter(GRID, values) < 1e-11


def test_archived_summary_keeps_the_original_failures():
    summary = json.loads((ROOT / "reports/common/summary.json").read_text())
    original = json.loads((ROOT / "reports/nfya/metrics.json").read_text())
    nfya = summary["nfya"]
    assert not nfya["passed"] and not original["passed"]
    checks = {row["quantity"]: row["n_outside"] for row in original["checks"]}
    ordinary = nfya["comparisons"]["ordinary"]
    assert {k: v["n_outside"] for k, v in ordinary.items()} == {
        k: checks[k] for k in ordinary
    }
    assert len(summary) == 22
    assert all(s["passed"] for name, s in summary.items() if name != "nfya")
    for s in summary.values():
        assert not common.outside(s["comparisons"]["candidate"])
