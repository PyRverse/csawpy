"""Check the deviance at dispersions below 1e-4. See reference/deviance/README.md."""

import importlib.util
import warnings
from pathlib import Path

import numpy as np
import pytest

import csawpy as cs
from csawpy._edger import nb

FOLDER = Path(__file__).resolve().parents[1] / "reference/deviance"
spec = importlib.util.spec_from_file_location("deviance", FOLDER / "compare.py")
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)
RESULTS = {version: reference.read(version) for version in ("4.10.7", "5.0.1")}
DESIGN = np.array(RESULTS["5.0.1"]["high"]["design"])


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Only .* residual")
        yield


@pytest.mark.parametrize("name", reference.NAMES)
@pytest.mark.parametrize("version", RESULTS)
def test_each_edgeR_version_is_matched_by_its_deviance(version, name):
    record = RESULTS[version]
    old = version == "4.10.7"
    checks = reference.compare(record[name], record["dispersion"], edger4_deviance=old)
    for setting, quantity, difference, limit in checks:
        assert difference <= limit, (setting, quantity)


def test_the_comparison_can_tell_the_two_deviances_apart():
    record = RESULTS["5.0.1"]
    checks = reference.compare(
        record["high"], record["dispersion"], edger4_deviance=True
    )
    assert any(difference > 100 * limit for *_, difference, limit in checks)


def test_series_is_close_to_the_exact_deviance():
    y, mean, phi = np.array([[1000.0]]), np.array([[1300.0]]), 1e-5
    exact = 2 * (y * np.log(y / mean) + (y + 1 / phi) * np.log1p(300 / (y + 1 / phi)))
    corrected = nb.unit_deviance(y, mean, phi)
    old = nb.unit_deviance(y, mean, phi, nb.CUBIC_EDGER_4)
    assert corrected == pytest.approx(exact, rel=3e-5)
    assert old == pytest.approx(corrected - 2 / 3 * 300**3 * phi**2, rel=1e-9)
    assert abs(old / exact - 1) > 1e-5
    # Far above the count, the old series falls below zero and looks like a perfect fit.
    assert nb.unit_deviance(y, 1e5 + 0 * y, 9e-5, nb.CUBIC_EDGER_4) == 0
    assert nb.unit_deviance(y, 1e5 + 0 * y, 9e-5) > 1e5


@pytest.mark.parametrize("old", [False, True])
def test_the_option_reaches_every_deviance(monkeypatch, old):
    used, original = [], nb.unit_deviance

    def recorded(y, mean, dispersion, cubic=None):
        # The first fit of the dispersion grid is at 0.05, where the series is not used.
        if np.min(dispersion) < 1e-4:
            used.append(cubic)
        return original(y, mean, dispersion, cubic)

    monkeypatch.setattr(nb, "unit_deviance", recorded)
    case = RESULTS["5.0.1"]["covariate"]
    y, sizes = np.array(case["counts"]), case["library_sizes"]
    options = {"library_sizes": sizes, "edger4_deviance": old}
    cs.test_windows(y, DESIGN, coef=1, **options)
    cs.test_windows(y, DESIGN, [0, 1, 0], dispersion=5e-5, **options)
    cs.estimate_dispersion_trend(y, DESIGN, **options)
    assert set(used) == {0.0 if old else 2 / 3}


def test_the_option_belongs_to_the_current_method():
    y = np.array(RESULTS["5.0.1"]["groups"]["counts"])
    design = np.column_stack((np.ones(6), np.repeat([0, 1], 3)))
    with pytest.raises(ValueError, match="edger4_deviance"):
        cs.test_windows(
            y,
            design,
            [0, 1],
            library_sizes=[1e6] * 6,
            method="legacy",
            edger4_deviance=True,
        )
