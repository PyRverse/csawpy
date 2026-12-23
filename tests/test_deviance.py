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
GROUPS = np.column_stack((np.ones(8), np.repeat([0, 1], 4)))


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Only .* residual")
        warnings.filterwarnings("ignore", "P-values can be badly wrong")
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


def warned_windows(caught):
    texts = [str(w.message) for w in caught if "badly wrong" in str(w.message)]
    return [int(text.split(" are large in ")[1].split()[0]) for text in texts]


@pytest.mark.parametrize("old", [False, True])
def test_warning_goes_by_the_working_dispersion(old):
    """A dispersion that falls with the count is estimated above 1e-4."""
    rng = np.random.default_rng(1)
    mean = np.repeat(rng.lognormal(np.log(10_000), 1.2, (1000, 1)), 8, axis=1)
    phi = 5e-4 + 100 / mean
    y = rng.poisson(mean * rng.gamma(1 / phi, phi))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        table = cs.test_windows(
            y, GROUPS, coef=1, library_sizes=[1e6] * 8, edger4_deviance=old
        )
    working = table.dispersion / table.attrs["average_ql_dispersion"]
    assert (table.dispersion > 1e-3).all()
    assert (working < 1e-4).all()
    assert warned_windows(caught)[0] >= (working * y.max(axis=1) > 0.1).sum() > 900
    assert caught[0].filename == __file__


def test_warning_covers_the_average_ql_dispersion():
    """The series can make it so large that the final working dispersion looks safe."""
    rng = np.random.default_rng(1)
    mean = np.repeat(rng.exponential(30_000, (300, 1)), 8, axis=1)
    y = rng.poisson(mean * rng.gamma(1 / 8e-4, 8e-4, mean.shape))
    options = {"coef": 1, "library_sizes": [1e6] * 8, "dispersion": 2e-4}
    with pytest.warns(UserWarning, match="badly wrong"):
        table = cs.test_windows(y, GROUPS, **options)
    working = table.dispersion / table.attrs["average_ql_dispersion"]
    assert (working * y.max(axis=1)).max() < 0.1


@pytest.mark.parametrize(
    "mean, dispersion", [(3000, 0.05), (3000, 0), (30, 5e-5), (3000, 2e-4)]
)
def test_no_warning_where_the_series_is_good_or_not_used(mean, dispersion):
    y = np.random.default_rng(2).poisson(mean, (200, 8))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cs.test_windows(
            y, GROUPS, coef=1, library_sizes=[1e6] * 8, dispersion=dispersion
        )


def test_the_constant_can_change_a_call():
    """All reads of a window are in one sample. The exact p-value is far below both."""
    rng = np.random.default_rng(3)
    y = rng.poisson(rng.exponential(10_000, (300, 1)), (300, 8))
    y[50] = [0, 0, 100_000, 0, 0, 0, 0, 0]
    options = {"coef": 1, "library_sizes": [1e6] * 8, "dispersion": 9e-5}
    with pytest.warns(UserWarning, match="badly wrong"):
        old = cs.test_windows(y, DESIGN, edger4_deviance=True, **options)
        new = cs.test_windows(y, DESIGN, **options)
    assert old.FDR[50] < 0.05
    assert new.FDR[50] > 0.05
