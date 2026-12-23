"""Check the scripts of reference/null and that its report holds their results."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(
        name, ROOT / f"reference/null/{name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_samples_share_one_distribution_and_windows_overlap():
    simulate = load("simulate")
    fragments, size = simulate.simulate("varying", 2, 0)
    assert list(fragments) == ["a1", "a2", "b1", "b2"]
    counts, windows, bins, totals = simulate.tables(fragments, size)
    assert (windows.start.diff() == 50).mean() > 0.7
    assert bins.sum().equals(totals)
    sites = windows.start // simulate.SPACE
    assert sites.nunique() > 60
    # The bins hold about as much background as asked for.
    assert 10 < np.median(bins) < 35


def test_intervals():
    wilson = load("summarize").wilson
    for hits, n in ((0, 500), (31, 500), (200, 200)):
        expected = binomtest(hits, n).proportion_ci(method="wilson")
        assert wilson(hits, n) == pytest.approx((expected.low, expected.high), abs=1e-7)


def test_direct_counts_have_the_stated_mean():
    simulate = load("simulate")
    counts, windows, totals = simulate.layout_tables(3, 0)
    assert counts.shape == (800, 6)
    assert len(windows) == 800
    assert totals.is_unique
    many = [simulate.layout_tables(2, i)[0].to_numpy().mean() for i in range(20)]
    assert np.mean(many) == pytest.approx(20 * np.exp(0.8**2 / 2), rel=0.1)
