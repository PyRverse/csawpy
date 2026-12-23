"""Check the data that the plots show, not their pixels."""

import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import csawpy as cs

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

BAM = Path(__file__).resolve().parents[1] / "reference/bam"
TABLE = pd.DataFrame(
    {
        "logCPM": [1.0, 2, 3, 4, 5],
        "logFC": [2.0, -1, 0.5, -0.2, 3],
        "FDR": [0.01, 0.05, 0.2, 0.9, 0.06],
    }
)


@pytest.fixture(autouse=True)
def close_figures():
    from matplotlib import pyplot

    yield
    pyplot.close("all")


@pytest.fixture(scope="module")
def data():
    files = {"a": BAM / "single-a.bam", "b": BAM / "single-b.bam"}
    return cs.window_counts(files, width=100, filter=0)


def test_fold_changes_are_grouped_by_call():
    ax = cs.plot_ma(TABLE)
    grey, up, down = (c.get_offsets().tolist() for c in ax.collections)
    assert up == [[1, 2]]
    assert down == [[2, -1]]
    assert grey == [[3, 0.5], [4, -0.2], [5, 3]]
    labels = [text.get_text() for text in ax.get_legend().get_texts()]
    assert labels == ["not significant (3)", "up (1)", "down (1)"]
    wider = cs.plot_ma(TABLE, fdr=0.1)
    assert wider.collections[1].get_offsets().tolist() == [[1, 2], [5, 3]]


def test_fold_changes_on_given_axes():
    from matplotlib import pyplot

    _, ax = pyplot.subplots()
    assert cs.plot_ma(TABLE, ax=ax) is ax
    assert len(pyplot.get_fignums()) == 1


def test_fold_change_plot_needs_one_fold_change():
    with pytest.raises(ValueError, match="no column logFC"):
        cs.plot_ma(TABLE.rename(columns={"logFC": "logFC.a"}))
    with pytest.raises(ValueError, match="no column logCPM"):
        cs.plot_ma(TABLE.drop(columns="logCPM"))


def test_region_shows_counts_per_million(data):
    region = pd.Series({"chrom": "chr2", "start": 1000, "end": 1500})
    factors = pd.Series({"b": 0.5, "a": 2.0})
    figure = cs.plot_region(data, region, margin=300, norm_factors=factors)
    assert [ax.get_title(loc="left") for ax in figure.axes] == ["a", "b"]
    windows = data.windows
    shown = (windows.chrom == "chr2") & (windows.end > 700) & (windows.start < 1800)
    assert shown.sum() > 10
    for ax in figure.axes:
        name = ax.get_title(loc="left")
        x, y = ax.lines[0].get_data()
        np.testing.assert_array_equal(x, windows.start[shown] + 50)
        size = data.library_sizes[name] * factors[name]
        np.testing.assert_allclose(y, data.counts[name][shown] / size * 1e6)
        assert ax.get_xlim() == (700, 1800)
        shaded = ax.patches[0].get_extents().transformed(ax.transData.inverted())
        assert (shaded.x0, shaded.x1) == pytest.approx((1000, 1500))
        # The filled area reaches from zero to the line, on one scale for all samples.
        area = ax.collections[0].get_paths()[0].get_extents()
        assert (area.y0, area.y1) == pytest.approx((0, y.max()))
        assert ax.get_ylim()[0] == 0
    first, second = (ax.get_ylim() for ax in figure.axes)
    assert first == second


def test_lines_break_where_windows_are_missing(data):
    windows = data.windows
    keep = ~((windows.chrom == "chr2") & windows.start.between(1200, 1300))
    part = replace(data, windows=windows[keep], counts=data.counts[keep])
    region = {"chrom": "chr2", "start": 1000, "end": 1500}
    x, y = cs.plot_region(part, region, margin=0).axes[0].lines[0].get_data()
    assert np.isnan(x).sum() == np.isnan(y).sum() == 1
    assert x[np.flatnonzero(np.isnan(x)) - 1] == 1200
    assert x[np.flatnonzero(np.isnan(x)) + 1] == 1400


@pytest.mark.parametrize("starts", [[1200], [1000, 1200, 1400, 1450]])
def test_window_without_neighbours_is_drawn_over_its_width(data, starts):
    windows = data.windows
    keep = (windows.chrom == "chr2") & windows.start.isin(starts)
    part = replace(data, windows=windows[keep], counts=data.counts[keep])
    assert len(part.counts) == len(starts)
    region = {"chrom": "chr2", "start": 1000, "end": 1500}
    ax = cs.plot_region(part, region).axes[0]
    x, y = ax.lines[0].get_data()
    value = part.counts["a"].to_numpy() / data.library_sizes["a"] * 1e6
    assert value[0] > 0
    if starts == [1200]:
        np.testing.assert_array_equal(x, [1200, 1300])
        np.testing.assert_allclose(y, [value[0]] * 2)
        assert ax.collections[0].get_paths()[0].get_extents().width == 100
    else:
        nan = np.nan
        right = [1000, 1100, nan, 1200, 1300, nan, 1450, 1500]
        np.testing.assert_array_equal(x, right)
        np.testing.assert_allclose(y, value[[0, 0, 0, 1, 1, 1, 2, 3]] + 0 * x)


def test_region_plot_refuses_other_input(data):
    region = {"chrom": "chr2", "start": 1000, "end": 1500}
    with pytest.raises(TypeError, match="result of window_counts"):
        cs.plot_region(data.counts, region)
    with pytest.raises(ValueError, match="no windows near chrZ:1000-1500"):
        cs.plot_region(data, region | {"chrom": "chrZ"})
    with pytest.raises(ValueError, match="different sample names"):
        cs.plot_region(data, region, norm_factors=pd.Series({"a": 1, "c": 1}))
    regions = data.windows.head(3)
    counted = cs.region_counts(BAM / "single-a.bam", regions)
    with pytest.raises(ValueError, match="given regions"):
        cs.plot_region(counted, region)


def test_matplotlib_is_only_needed_for_plots():
    code = (
        "import sys; sys.modules['matplotlib'] = None\n"
        "import pandas as pd, csawpy as cs\n"
        "try:\n"
        "    cs.plot_ma(pd.DataFrame({'logCPM': [1.0], 'logFC': [1.0], 'FDR': [1.0]}))\n"
        "except ImportError as error:\n"
        "    assert 'csawpy[plot]' in str(error)\n"
        "else:\n"
        "    raise SystemExit('no error')\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)
