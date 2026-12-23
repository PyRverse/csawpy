# SPDX-License-Identifier: GPL-3.0-only
"""csaw's background filter and loess offsets.

Adapted from filterWindowsGlobal, scaledAverage and normOffsets of csaw 1.46.0 by
Aaron Lun and Gordon Smyth (GPL-3). TMM factors are in _statistics.
"""

import numpy as np
import pandas as pd

from ._counting import ReadCounts
from ._edger import nb
from ._edger.numerics import CubicSpline
from ._edger.smooth import loess_fit
from ._labels import match_samples, reorder
from ._statistics import _counts, _positive_vector


def _is_whole(value, lowest):
    return (
        np.isscalar(value)
        and not isinstance(value, bool | np.bool_)
        and np.isfinite(value)
        and int(value) == value
        and value >= lowest
    )


def _with_samples_of(counts, other, label):
    """Put the columns of a second count table in the order of the first."""
    if isinstance(counts, pd.DataFrame) and isinstance(other, pd.DataFrame):
        columns = pd.Series(np.arange(other.shape[1]), index=other.columns)
        order = reorder(columns, counts.columns, label, "counts", "sample names")
        other = other.iloc[:, order.to_numpy()]
    y = _counts(other)
    if y.shape[1] != np.shape(counts)[1]:
        raise ValueError(f"{label} must have the same samples as counts")
    return y


def _widths(value, rows, label, rows_label):
    """Return one width for each row, matched by name if both sides have labels."""
    if isinstance(rows, pd.DataFrame):
        value = reorder(value, rows.index, label, rows_label, "row labels")
    n = len(rows)
    values = np.asarray(value, dtype=float)
    if (
        values.shape not in ((), (n,))
        or not np.all(np.isfinite(values))
        or np.any(values < 1)
    ):
        raise ValueError(f"{label} must be a length of at least 1, or one per row")
    return np.broadcast_to(values, n)


def _scaled_abundance(y, library_sizes, scale, prior_count):
    """Average log CPM as if each row were ``scale`` times narrower."""
    prior = prior_count * library_sizes / library_sizes.mean()
    offset = np.log(library_sizes + 2 * prior)
    out = np.empty(len(y))
    for i in nb.blocks(*y.shape):
        out[i] = nb.fit_mean(y[i] + scale[i, None] * prior, offset, 0.05)
    out = (out - np.log(scale) + np.log(1e6)) / np.log(2)
    # Rounded like all abundances, so that equal rows tie.
    return np.round(out, 12)


def _background_level(abundance, genome_rows, library_sizes, prior_count):
    """Median abundance over the genome, counting rows that were not kept as lowest."""
    seen = len(abundance) / genome_rows
    if seen > 1:
        return np.median(abundance)
    if seen < 0.5:
        empty = np.zeros((1, len(library_sizes)))
        return nb.average_log_cpm(empty, np.log(library_sizes), prior=prior_count)[0]
    return np.quantile(abundance, 1 - 0.5 / seen)


def _parts(counts, background, given):
    """Take the arguments of filter_windows_global from ReadCounts objects."""
    if not isinstance(counts, ReadCounts) or not isinstance(
        background, ReadCounts | None
    ):
        raise TypeError(
            "counts and background must both be results of window_counts, or both tables"
        )
    extra = [name for name, value in given.items() if value is not None]
    if extra:
        raise TypeError(
            f"{', '.join(extra)} cannot be given with results of window_counts, which "
            "already hold these values"
        )
    shown = counts if background is None else background
    parts = {
        "library_sizes": counts.library_sizes,
        "genome_rows": shown._genome_rows(),
    }
    if background is None:
        return counts.counts, None, parts
    totals = reorder(
        background.library_sizes,
        counts.library_sizes.index,
        "background",
        "counts",
        "sample names",
    )
    if not totals.equals(counts.library_sizes):
        raise ValueError(
            "counts and background have different library sizes. Count both from the "
            "same files with the same param."
        )
    for prefix, data in (("", counts), ("background_", background)):
        parts[f"{prefix}width"] = data.windows["end"] - data.windows["start"]
        parts[f"{prefix}fragment_length"] = data._fragment_length()
    return counts.counts, background.counts, parts


def filter_windows_global(
    counts,
    background=None,
    library_sizes=None,
    *,
    genome_rows=None,
    fragment_length=None,
    width=None,
    background_width=None,
    background_fragment_length=None,
    prior_count=2.0,
    grid_points=21,
):
    """Compare each window with the typical background, as csaw's filterWindowsGlobal.

    ``counts`` and ``background`` are results of ``window_counts`` for the same files
    and read filters, the second one with ``bin=True`` and a large width such as 10,000.
    Nothing else is needed then. Library sizes, widths, fragment lengths and the size
    of the genome are taken from them, as csaw does.

    Both can also be tables of counts for the same samples. Tables do not say how they
    were made, so more arguments are needed:

    - ``library_sizes`` are the totals of the whole libraries. Do not include
      normalization factors.
    - ``width`` and ``background_width`` are the widths of the windows and bins in
      bases, each one number or one per row. A Series is matched by name to the rows of
      a labelled count table.
    - ``fragment_length`` is the length that reads were extended to, or the average
      fragment length. It matters because a fragment is counted when any part of it
      touches a window.
    - ``background_fragment_length`` is the same for the bins, and equals
      ``fragment_length`` unless given. **Set it to 1 if each read was counted in one
      bin only**, as ``window_counts(bin=True)`` and csaw do. Forgetting this changes
      the result without an error.
    - ``genome_rows`` is the number of bins in the whole genome, including those left
      out of ``background`` for low counts: the sum over chromosomes of length /
      spacing, rounded up.

    With ``background=None``, the windows themselves show the background, and
    ``genome_rows`` is the number of windows in the genome at the spacing used. Widths
    are not needed then.

    Return a DataFrame with ``abundance``, the average log2 CPM of each window,
    ``background`` scaled to its width, and ``filter``, their difference. The guide
    keeps windows with ``filter`` above ``np.log2(3)``.
    """
    if isinstance(counts, ReadCounts) or isinstance(background, ReadCounts):
        given = {
            "library_sizes": library_sizes,
            "genome_rows": genome_rows,
            "fragment_length": fragment_length,
            "width": width,
            "background_width": background_width,
            "background_fragment_length": background_fragment_length,
        }
        counts, background, parts = _parts(counts, background, given)
        return filter_windows_global(
            counts,
            background,
            prior_count=prior_count,
            grid_points=grid_points,
            **parts,
        )
    if library_sizes is None or genome_rows is None:
        raise TypeError("tables of counts need library_sizes and genome_rows")
    y = _counts(counts)
    (library_sizes,) = match_samples(
        counts, by_column={"background": background}, library_sizes=library_sizes
    )
    lib = _positive_vector(library_sizes, y.shape[1], "library_sizes")
    if not _is_whole(genome_rows, 1):
        raise ValueError("genome_rows must be a positive integer")
    if not _is_whole(grid_points, 2):
        raise ValueError("grid_points must be an integer of at least 2")
    if not np.isfinite(prior_count) or prior_count <= 0:
        raise ValueError("prior_count must be finite and positive")
    abundance = _scaled_abundance(y, lib, np.ones(len(y)), prior_count)
    if background is None:
        level = np.full(
            len(y), _background_level(abundance, genome_rows, lib, prior_count)
        )
    else:
        bins = _with_samples_of(counts, background, "background")
        if width is None or background_width is None or fragment_length is None:
            raise ValueError(
                "width, background_width and fragment_length are needed with background"
            )
        if background_fragment_length is None:
            background_fragment_length = fragment_length
        for length in (fragment_length, background_fragment_length):
            if not _is_whole(length, 1):
                raise ValueError("fragment lengths must be positive integers")
        width = np.log(_widths(width, counts, "width", "counts") + fragment_length - 1)
        bin_width = _widths(
            background_width, background, "background_width", "background"
        )
        bin_width = bin_width + background_fragment_length - 1

        def level_at(log_width):
            scaled = _scaled_abundance(
                bins, lib, bin_width / np.exp(log_width), prior_count
            )
            return _background_level(scaled, genome_rows, lib, prior_count)

        points, position = np.unique(width, return_inverse=True)
        if len(points) <= grid_points:
            level = np.array([level_at(point) for point in points])[position]
        else:
            points = np.linspace(points[0], points[-1], int(grid_points))
            level = CubicSpline(points, [level_at(point) for point in points])(width)[0]
    return pd.DataFrame(
        {"abundance": abundance, "background": level, "filter": abundance - level},
        index=counts.index if isinstance(counts, pd.DataFrame) else None,
    )


def norm_offsets(
    counts, library_sizes=None, *, span=0.3, iterations=4, weights=None, target=None
):
    """Loess offsets for bias that depends on abundance, as csaw's normOffsets.

    Use them in place of TMM factors when a plot of log ratios against abundance shows
    a trend. For each sample, limma's loessFit smooths the log counts over the average
    abundance. ``span`` is the share of windows used around each point, ``iterations``
    the number of fits including robustness updates, and ``weights`` holds an optional
    weight for each window.

    Return natural-log offsets for each window and sample, for the ``offsets`` argument
    of ``test_windows``. Each row has the mean of the log library sizes. ``target``
    takes counts of other windows for the same samples and libraries. The trends are
    then learned from ``counts`` and the offsets returned for ``target``.

    Without ``library_sizes``, column sums are used. Give the fragment totals for
    overlapping windows.
    """
    y = _counts(counts)
    (library_sizes,) = match_samples(
        counts, by_column={"target": target}, library_sizes=library_sizes
    )
    lib = _positive_vector(
        y.sum(axis=0) if library_sizes is None else library_sizes,
        y.shape[1],
        "library_sizes",
    )
    if not np.isfinite(span) or not 0 < span <= 1:
        raise ValueError("span must lie in (0, 1]")
    if not _is_whole(iterations, 1):
        raise ValueError("iterations must be a positive integer")
    if weights is not None:
        if isinstance(counts, pd.DataFrame):
            weights = reorder(
                weights, counts.index, "weights", "counts", "window labels"
            )
        weights = _positive_vector(weights, len(y), "weights")

    def abundances(values):
        return nb.average_log_cpm(values, np.log(lib), prior=0.5) * np.log(2)

    x = abundances(y)
    logs = np.log(y + 0.5 * lib / lib.mean())
    fitted = loess_fit(x, logs, weights, span=span, iterations=int(iterations))
    labels = counts
    if target is not None:
        moved = abundances(_with_samples_of(counts, target, "target"))
        points, position, size = np.unique(x, return_inverse=True, return_counts=True)
        # R averages the trend over tied abundances before it interpolates.
        trend = np.column_stack(
            [np.bincount(position, weights=column) / size for column in fitted.T]
        )
        if len(points) == 1:
            fitted = np.tile(trend, (len(moved), 1))
        else:
            fitted = CubicSpline(points, trend.T)(moved).T
        labels = target
    offsets = np.mean(np.log(lib)) + fitted - fitted.mean(axis=1, keepdims=True)
    if not isinstance(labels, pd.DataFrame):
        return offsets
    columns = counts.columns if isinstance(counts, pd.DataFrame) else labels.columns
    return pd.DataFrame(offsets, index=labels.index, columns=columns)
