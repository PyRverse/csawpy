# SPDX-License-Identifier: GPL-3.0-only
"""Merge windows into regions and combine their tests.

Adapted from mergeWindows, combineTests, getBestTest and mergeResults of csaw 1.46.0
by Aaron Lun and Gordon Smyth (GPL-3), and from groupedSimes, groupedHolmMin,
countGroupedDirection and summarizeGroupedDirection of metapod 1.20.0 by Aaron Lun
(GPL-3).
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd

from ._intervals import WindowClusters, _intervals
from ._labels import check_same_order
from ._statistics import _bh, test_windows

_DIRECTIONS = np.array(["none", "down", "up", "mixed"], dtype=object)


def merge_windows(windows, tol=100, max_width=None):
    """Merge windows by adjacent gaps, independent of test p-values.

    Within each chromosome, windows are sorted by start then end. A window joins
    the current region when its start minus the end of the preceding sorted
    window is at most ``tol``, as in csaw::mergeWindows. This is not single
    linkage: a nested window can start a new gap inside the current span, so
    reported regions may overlap. Region bounds span all member windows.

    ``max_width`` splits wider regions into equal parts no wider than this, and each
    window goes to the part that holds its midpoint. Regions can still be a little
    wider than ``max_width``, because whole windows are kept.

    IDs are one-based and aligned to the original input order. Negative tolerance
    requires overlap. Chromosomes retain their order of first appearance.
    """
    w = _intervals(windows)
    if isinstance(tol, bool) or not np.isfinite(tol) or int(tol) != tol:
        raise ValueError("tol must be a finite integer")
    if max_width is not None and (
        isinstance(max_width, bool)
        or not np.isfinite(max_width)
        or int(max_width) != max_width
        or max_width < 1
    ):
        raise ValueError("max_width must be a positive integer or None")
    if not len(w):
        empty = {"chrom": [], "start": [], "end": []}
        return WindowClusters(np.zeros(0, dtype=int), pd.DataFrame(empty, dtype=object))
    chrom, names = pd.factorize(w.chrom)
    order = np.lexsort((w.end, w.start, chrom))
    chrom = chrom[order]
    start, end = w.start.to_numpy()[order], w.end.to_numpy()[order]
    new = np.r_[True, (np.diff(chrom) != 0) | (start[1:] - end[:-1] > tol)]
    cluster = np.cumsum(new) - 1
    if max_width is not None:
        first = np.flatnonzero(new)
        left = start[first]
        full = np.maximum.reduceat(end, first) - left
        split = (full > max_width) & (np.bincount(cluster) > 1)
        parts = np.where(split, np.ceil(full / max_width), 1).astype(int)
        # The midpoint is that of the closed one-based interval, as in csaw.
        middle = (start + end) * 0.5 - left[cluster] - 0.5
        part = (middle / (full / parts)[cluster]).astype(int)
        part[parts[cluster] == 1] = 0
        # Leave out empty parts.
        key = (np.cumsum(parts) - parts)[cluster] + part
        cluster = np.unique(key, return_inverse=True)[1]
    ids = np.empty(len(w), dtype=int)
    ids[order] = cluster + 1
    # Members of split regions are not always next to each other.
    by_region = np.argsort(cluster, kind="stable")
    first = np.flatnonzero(np.r_[True, np.diff(cluster[by_region]) != 0])
    regions = pd.DataFrame(
        {
            "chrom": np.asarray(names, dtype=object)[chrom[by_region][first]],
            "start": start[by_region][first],
            "end": np.maximum.reduceat(end[by_region], first),
        }
    )
    return WindowClusters(ids, regions)


def _checked(ids, table):
    """Return group codes, group names and p-values."""
    ids = np.asarray(ids)
    if ids.ndim != 1 or len(ids) != len(table) or pd.isna(ids).any():
        raise ValueError("one nonmissing region ID is required per test")
    if "PValue" not in table:
        raise ValueError("table needs a PValue column")
    p = np.asarray(table.PValue, dtype=float)
    if np.any(~np.isfinite(p)) or np.any((p < 0) | (p > 1)):
        raise ValueError("p-values must be finite and between zero and one")
    group, names = pd.factorize(ids)
    return group, names, p


def _changes(table):
    """Return the fold change columns with the suffix each one gives to its results."""
    if "logFC" in table:
        return {"": np.asarray(table["logFC"], dtype=float)}
    return {
        name[len("logFC") :]: np.asarray(table[name], dtype=float)
        for name in table.columns
        if isinstance(name, str) and name.startswith("logFC.")
    }


def _by_group(group, p):
    """Sort by group and p-value. Ties keep the window order."""
    order = np.lexsort((p, group))
    first = np.flatnonzero(np.r_[True, np.diff(group[order]) != 0])
    size = np.diff(np.r_[first, len(order)])
    rank = np.arange(len(order)) - np.repeat(first, size) + 1
    return order, first, size, rank


def _last(hit, first):
    """Return the last sorted position in each group where ``hit`` holds, or -1."""
    return np.maximum.reduceat(np.where(hit, np.arange(len(hit)), -1), first)


def _summary(
    names, tested, windows_in, p, influential, significant, representative, changes
):
    """Build a region table. ``tested`` holds the group of each sorted window."""
    n = len(names)
    out = pd.DataFrame({"region_id": names, "num_tests": windows_in})
    order, group = tested

    def count(chosen):
        return np.bincount(group[chosen], minlength=n)

    for suffix, change in changes.items():
        change = change[order]
        out[f"num_up{suffix}"] = count(significant & (change > 0))
        out[f"num_down{suffix}"] = count(significant & (change < 0))
    out["PValue"] = p
    out["FDR"] = _bh(p)
    if len(changes) == 1:
        (change,) = changes.values()
        change = change[order]
        down, up = count(influential & (change < 0)), count(influential & (change > 0))
        out["direction"] = _DIRECTIONS[(down > 0) + 2 * (up > 0)]
    out["rep_test"] = representative
    for suffix, change in changes.items():
        out[f"rep_logFC{suffix}"] = change[representative]
    return out


def combine_tests(ids, table):
    """Unweighted Simes p-values per region, then BH across regions.

    Clusters must be defined independently of p-values. Do not cluster only
    significant windows. The rest follows csaw's combineTests:

    - ``num_up`` and ``num_down`` count windows by the sign of their fold change among
      those significant at FDR 0.05 within the region
    - ``direction`` gives the signs of the windows that determine the p-value: up,
      down, mixed or none
    - ``rep_test`` is the position, starting at zero, of a representative window, and
      ``rep_logFC`` its fold change

    Tables with several ``logFC.<name>`` columns get counts and fold changes for each,
    and no direction. Without fold changes these columns are left out.
    """
    group, names, p = _checked(ids, table)
    if not len(p):
        return _empty(table)
    order, first, size, rank = _by_group(group, p)
    group, p = group[order], p[order]
    ratio = p / rank
    smallest = np.minimum.reduceat(ratio, first)
    last = _last(ratio == smallest[group], first)
    place = np.arange(len(p))
    adjusted = p * (size[group] / rank)
    return _summary(
        names,
        (order, group),
        size,
        np.minimum(smallest * size, 1),
        place <= last[group],
        place <= _last(adjusted <= 0.05, first)[group],
        order[last],
        _changes(table),
    )


def best_tests(ids, table, *, by="PValue"):
    """Report the best window of each region, as csaw's getBestTest.

    With ``by="PValue"`` this is the window with the smallest p-value, corrected for
    the number of windows in the region. With ``by="logCPM"`` it is the most abundant
    window. Its choice does not depend on the p-values, so its p-value is used as it
    is. Columns are those of ``combine_tests``. ``num_up`` and ``num_down`` count
    windows significant at 0.05 after Holm's correction, or the best window alone.
    """
    if by not in ("PValue", "logCPM"):
        raise ValueError('by must be "PValue" or "logCPM"')
    group, names, p = _checked(ids, table)
    if not len(p):
        return _empty(table)
    if by == "logCPM":
        if "logCPM" not in table:
            raise ValueError("table needs a logCPM column")
        abundance = np.asarray(table.logCPM, dtype=float)
        if np.isnan(abundance).any():
            raise ValueError("logCPM cannot contain missing values")
        order, first, size, _ = _by_group(group, -abundance)
        best = order[first]
        single = np.ones(len(best), dtype=bool)
        return _summary(
            names,
            (best, group[best]),
            size,
            p[best],
            single,
            p[best] <= 0.05,
            best,
            _changes(table),
        )
    order, first, size, rank = _by_group(group, p)
    group, p = group[order], p[order]
    # Holm's correction stops at the first window that fails.
    failed = p * (size[group] - rank + 1) > 0.05
    place = np.arange(len(p))
    stop = np.minimum.reduceat(np.where(failed, place, len(p)), first)
    return _summary(
        names,
        (order, group),
        size,
        np.minimum(p[first] * size, 1),
        rank == 1,
        place < stop[group],
        order[first],
        _changes(table),
    )


def _empty(table):
    changes = _changes(table)
    columns = [
        "region_id",
        "num_tests",
        *(f"num_{sign}{suffix}" for suffix in changes for sign in ("up", "down")),
        "PValue",
        "FDR",
        *(["direction"] if len(changes) == 1 else []),
        "rep_test",
        *(f"rep_logFC{suffix}" for suffix in changes),
    ]
    return pd.DataFrame(columns=columns)


@dataclass(frozen=True)
class BindingResult:
    """Window tests, region tests, the region of each window and the best windows."""

    windows: pd.DataFrame
    regions: pd.DataFrame
    region_ids: np.ndarray
    best: pd.DataFrame | None = None


def _aggregate(windows, table, merge_gap, max_width):
    clusters = merge_windows(windows, tol=merge_gap, max_width=max_width)

    def located(summary):
        return clusters.regions.assign(
            region_id=np.arange(1, len(clusters.regions) + 1)
        ).merge(summary, on="region_id", validate="one_to_one", sort=False)

    return BindingResult(
        table,
        located(combine_tests(clusters.ids, table)),
        clusters.ids,
        located(best_tests(clusters.ids, table)),
    )


def merge_results(windows, table, *, merge_gap=100, max_width=None):
    """Merge tested windows and summarize each region, as csaw's mergeResults.

    ``table`` comes from ``test_windows`` and has one row for each window, in the same
    order and with the same index. Pass every tested window, not only significant ones.
    See ``merge_windows`` for ``merge_gap`` and ``max_width``, ``combine_tests`` for the
    ``regions`` of the result and ``best_tests`` for ``best``.
    """
    if len(table) != len(windows):
        raise ValueError("table and windows must have the same number of rows")
    if not table.index.equals(windows.index):
        raise ValueError("table and windows indices must match in order")
    return _aggregate(windows, table, merge_gap, max_width)


def analyze(
    counts,
    windows,
    design,
    contrast=None,
    *,
    library_sizes,
    dispersion=None,
    norm_factors=None,
    merge_gap=100,
    max_width=None,
    **options,
):
    """Test already abundance-filtered windows and aggregate every tested window.

    ``options`` are passed to ``test_windows``: ``offsets``, ``coef``, ``method``,
    ``robust``, ``abundance_trend`` and ``poisson_bound``. The default test is edgeR's
    current robust method. See ``merge_results`` for the region tables.

    Labelled inputs are matched by name, as in ``test_windows``. With plain counts, a
    dispersion Series or offsets DataFrame must have the same index as ``windows``, in
    the same order.
    """
    if len(counts) != len(windows):
        raise ValueError("counts and windows must have the same number of rows")
    if isinstance(counts, pd.DataFrame) and not counts.index.equals(windows.index):
        raise ValueError("counts and windows DataFrame indices must match in order")
    if not isinstance(counts, pd.DataFrame):
        for name, value in (
            ("dispersion", dispersion),
            ("offsets", options.get("offsets")),
        ):
            if isinstance(value, pd.Series | pd.DataFrame):
                check_same_order(
                    {"windows": windows.index, name: value.index}, "window labels"
                )
    tests = test_windows(
        counts,
        design,
        contrast,
        library_sizes=library_sizes,
        dispersion=dispersion,
        norm_factors=norm_factors,
        **options,
    )
    return _aggregate(windows, tests, merge_gap, max_width)
