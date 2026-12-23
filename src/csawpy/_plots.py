"""Plots of test results and of counts along the genome. They need matplotlib."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from ._counting import ReadCounts
from ._labels import match_samples
from ._statistics import _positive_vector

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

# Blue and vermilion stay distinct with the common forms of colour blindness.
_BLUE, _VERMILION, _GREY = "#0072B2", "#D55E00", "#8C8C8C"


def _pyplot():
    try:
        import matplotlib.pyplot as plt
    except ImportError as error:
        raise ImportError(
            "Plots need matplotlib, which is not installed. Install it with "
            "python -m pip install 'csawpy[plot]'"
        ) from error
    return plt


def _bare(ax):
    ax.spines[["top", "right"]].set_visible(False)


def plot_ma(table: pd.DataFrame, *, fdr: float = 0.05, ax: Axes | None = None) -> Axes:
    """Plot the log2 fold change of each window against its average abundance.

    ``table`` is the result of ``test_windows``, or ``windows`` of a
    ``BindingResult``. Windows with ``FDR`` up to ``fdr`` are shown as coloured
    triangles that point up or down. A cloud that is not centred on zero, or that
    bends, points to a bias that the normalization has not removed.
    """
    missing = [name for name in ("logCPM", "logFC", "FDR") if name not in table]
    if missing:
        raise ValueError(
            f"table has no column {', '.join(missing)}. Use the result of the default "
            "test for a single coefficient or contrast."
        )
    plt = _pyplot()
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 4.5), layout="constrained")
    x, y = table["logCPM"].to_numpy(), table["logFC"].to_numpy()
    called = table["FDR"].to_numpy() <= fdr
    # Many points make vector files huge, so they are drawn as an image there.
    points = {"linewidths": 0, "rasterized": len(table) > 5_000}
    for label, chosen, style in (
        ("not significant", ~called, {"c": _GREY, "marker": "o", "s": 8, "alpha": 0.4}),
        ("up", called & (y > 0), {"c": _VERMILION, "marker": "^", "s": 20}),
        ("down", called & (y <= 0), {"c": _BLUE, "marker": "v", "s": 20}),
    ):
        ax.scatter(
            x[chosen], y[chosen], label=f"{label} ({chosen.sum():,})", **style, **points
        )
    ax.axhline(0, color="black", linewidth=0.8, zorder=0)
    ax.set_xlabel("Average abundance (log2 CPM)")
    ax.set_ylabel("log2 fold change")
    ax.legend(
        title=f"Windows at FDR {fdr:g}",
        frameon=False,
        loc="lower center",
        ncols=3,
        bbox_to_anchor=(0.5, 1),
    )
    _bare(ax)
    return ax


def _outline(start, end, values, spacing):
    """Return the points to draw, with a gap where windows are missing.

    A window counts at its middle. One without neighbours would be a single point, which
    no line shows, so it is drawn from its start to its end.
    """
    middle = (start + end) / 2
    gap = np.concatenate(([True], np.diff(middle) > spacing, [True]))
    alone = gap[:-1] & gap[1:]
    x = np.repeat(middle, 1 + alone)
    y = np.repeat(values, 1 + alone, axis=0)
    first = np.arange(len(middle)) + np.cumsum(alone) - alone
    x[first[alone]], x[first[alone] + 1] = start[alone], end[alone]
    breaks = first[gap[:-1]][1:]
    return np.insert(x, breaks, np.nan), np.insert(y, breaks, np.nan, axis=0)


def plot_region(
    data: ReadCounts,
    region,
    *,
    norm_factors=None,
    margin: int = 1_000,
) -> Figure:
    """Plot the counts of each sample in the windows around a region.

    ``data`` is the result of ``window_counts``. ``region`` is a row of a region table,
    such as ``regions.loc[3]``, or a dict with ``chrom``, ``start`` and ``end``.
    ``margin`` bases are shown on both sides, and the region itself is shaded. Each line
    joins the middles of the windows. Counts are per million reads, after correction by
    ``norm_factors`` if given. Lines are broken where windows are missing, and a window
    without neighbours is a bar as wide as the window. Count with ``filter=0`` to see all
    windows.
    """
    if not isinstance(data, ReadCounts):
        raise TypeError("data must be a result of window_counts")
    if "spacing" not in data.settings:
        raise ValueError("counts in given regions cannot be drawn along the genome")
    chrom, start, end = (region[name] for name in ("chrom", "start", "end"))
    (norm_factors,) = match_samples(data.counts, norm_factors=norm_factors)
    sizes = data.library_sizes.to_numpy(dtype=float)
    if norm_factors is not None:
        sizes = sizes * _positive_vector(norm_factors, len(sizes), "norm_factors")
    windows = data.windows
    shown = (windows["chrom"] == chrom) & (windows["end"] > start - margin)
    shown &= windows["start"] < end + margin
    if not shown.any():
        raise ValueError(f"data has no windows near {chrom}:{start}-{end}")
    values = data.counts[shown].to_numpy() / sizes * 1e6
    limits = (windows[name][shown].to_numpy(dtype=float) for name in ("start", "end"))
    x, values = _outline(*limits, values, data.settings["spacing"])

    plt = _pyplot()
    figure, axes = plt.subplots(
        len(sizes),
        1,
        sharex=True,
        sharey=True,
        squeeze=False,
        figsize=(7, 1 + 0.75 * len(sizes)),
        layout="constrained",
    )
    for ax, name, column in zip(axes[:, 0], data.counts.columns, values.T, strict=True):
        ax.axvspan(start, end, color="#E8E8E8", linewidth=0)
        ax.fill_between(x, column, color=_BLUE, alpha=0.25, linewidth=0)
        ax.plot(x, column, color=_BLUE, linewidth=1.5)
        ax.set_title(name, loc="left", fontsize="medium", pad=3)
        ax.locator_params(axis="y", nbins=3)
        _bare(ax)
    ax.set_ylim(bottom=0)
    ax.yaxis.set_major_formatter(lambda value, _: f"{value:,g}")
    ax.set_xlim(max(start - margin, 0), end + margin)
    ax.xaxis.set_major_formatter(lambda value, _: f"{value:,.0f}")
    ax.locator_params(axis="x", nbins=5)
    ax.set_xlabel(f"Position on {chrom}")
    figure.supylabel("Counts per million", fontsize="medium")
    return figure
