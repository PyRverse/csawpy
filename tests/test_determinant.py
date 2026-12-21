import json
from pathlib import Path

import numpy as np
import pytest

import csawpy as cs
from csawpy import _statistics as core

ROOT = Path(__file__).parents[1]
CASES = json.loads((ROOT / "reference/determinant/expected.json").read_text())


# One seed per design keeps CI short. Seed 98004 includes the dataset that exceeded
# the dispersion budget before #17. compare.py covers all twenty.
@pytest.mark.parametrize("case", CASES[3::4], ids=lambda c: f"{c['case']}-{c['seed']}")
def test_dispersion_with_empty_groups_matches_edger(case):
    actual = cs.estimate_dispersion(
        case["counts"], case["design"], case["library_sizes"]
    )
    expected = case["dispersion"]
    # edgeR's objective jitters for designs that need its iterative solver.
    iterative = case["case"] in ("covariate", "batch")
    rtol, atol = (1e-4, 1e-6) if iterative else (1e-6, 0)
    assert abs(actual - expected) <= atol + rtol * expected


def test_objective_is_smooth_for_every_design():
    grid = 0.47 + np.arange(-3e-5, 3.1e-5, 2e-6)
    x = (grid - grid.mean()) / 1e-5
    for case in CASES[::4]:
        design, offset = np.array(case["design"]), np.log(case["library_sizes"])
        for row in np.array(case["counts"], dtype=float)[:10]:
            values = [core._adjusted_loglik(row, design, offset, p**4) for p in grid]
            fitted = np.polyval(np.polyfit(x, values, 2), x)
            assert np.max(np.abs(values - fitted)) < 1e-10


def test_ordinary_windows_keep_the_full_determinant():
    case = next(c for c in CASES if c["case"] == "covariate")
    design, offset = np.array(case["design"]), np.log(case["library_sizes"])
    row = np.array(case["counts"], dtype=float)[20]
    _, mu, ll = core._fit(row, design, offset, 0.05)
    info = design.T @ ((mu / (1 + 0.05 * mu))[:, None] * design)
    expected = ll - np.linalg.slogdet(info)[1] / 2
    assert core._adjusted_loglik(row, design, offset, 0.05) == expected


def test_nfya_reports_keep_the_failure_and_the_fix():
    first, fixed = (
        json.loads((ROOT / f"reports/{name}/metrics.json").read_text())
        for name in ("nfya", "nfya-17")
    )
    assert not first["passed"] and fixed["passed"]
    assert first["reference"]["outputs"] == fixed["reference"]["outputs"]
    budgets = [
        [(c["quantity"], c["atol"], c["rtol"]) for c in report["checks"]]
        for report in (first, fixed)
    ]
    assert budgets[0] == budgets[1]
