"""Check the scripts of reference/null and that its report holds their results."""

import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import binomtest

import csawpy as cs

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


@pytest.fixture(scope="module")
def results():
    table = pd.read_csv(ROOT / "reports/null/2026-12-23.csv.gz")
    assert len(table) == 11_100
    return load("summarize").summarize(table)


def test_report_has_the_archived_results(results):
    text = (ROOT / "reports/null/2026-12-23.md").read_text(encoding="utf-8")
    pattern = r"^\| `(\w+)` \| (\d) \| (\w+) \| (\d+) \|(.+)\|$"
    rows = re.findall(pattern, text, re.M)
    assert len(rows) == 24
    excess = {"current": 0, "legacy": 0}
    for scenario, samples, method, data_sets, cells in rows:
        kept = (results.scenario == scenario) & (results.samples == int(samples))
        kept &= results.method == {"current": "ql"}.get(method, method)
        region, window = (
            results[kept & (results.level == level)].squeeze()
            for level in ("region", "window")
        )
        assert region.data_sets == int(data_sets)
        cells = [cell.strip() for cell in cells.split("|")]
        for cell, row in zip(cells, (region, window), strict=False):
            assert cell.startswith("**") == row.excess
            shown = [float(x) for x in re.findall(r"[\d.]+", cell)]
            found = [100 * row[name] for name in ("share", "low", "high")]
            assert shown == pytest.approx(found, abs=0.0501)
        found = window.calls, 100 * window.p001
        assert [float(x) for x in cells[2:]] == pytest.approx(found, abs=0.00501)
        excess[method] += region.excess
    assert excess == {"current": 6, "legacy": 2}


def test_warning_states_the_archived_range(results):
    small = results[(results.level == "region") & (results.samples == 2)]
    rate = 100 * small.groupby("method").share.agg(["min", "max"])
    current, legacy = (
        f"{rate.loc[method, 'min']:.0f} to {rate.loc[method, 'max']:.0f} percent"
        for method in ("ql", "legacy")
    )
    counts = np.random.default_rng(1).negative_binomial(9, 0.3, (50, 4))
    design = [[1, 0], [1, 0], [1, 1], [1, 1]]
    text = f"{current} of data .* current method and {legacy} with the legacy"
    with pytest.warns(UserWarning, match=text):
        cs.test_windows(counts, design, coef=1, library_sizes=[1e6] * 4)


def test_direct_counts_have_the_stated_mean():
    simulate = load("simulate")
    counts, windows, totals = simulate.layout_tables(3, 0)
    assert counts.shape == (800, 6)
    assert len(windows) == 800
    assert totals.is_unique
    many = [simulate.layout_tables(2, i)[0].to_numpy().mean() for i in range(20)]
    assert np.mean(many) == pytest.approx(20 * np.exp(0.8**2 / 2), rel=0.1)
