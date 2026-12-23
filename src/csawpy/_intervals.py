"""Genomic intervals use BED's zero-based, half-open coordinates throughout.

Clustering follows csaw::mergeWindows (Aaron Lun), without max.width or strands.
See NOTICE and docs/provenance.md for attribution and supported settings.
"""

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
import pandas as pd

from ._labels import few


def _intervals(value: pd.DataFrame) -> pd.DataFrame:
    if not isinstance(value, pd.DataFrame):
        raise TypeError("intervals must be a DataFrame with chrom, start, end")
    if not {"chrom", "start", "end"}.issubset(value):
        raise ValueError("intervals require chrom, start, end columns")
    out = value[["chrom", "start", "end"]].copy()
    if out.isna().any().any():
        raise ValueError("intervals cannot contain missing values")
    # Series.all() fails for empty tables with a "string" or categorical column.
    if not all(isinstance(name, str) and name for name in out.chrom):
        raise ValueError("chromosome names must be nonempty strings")
    for col in ("start", "end"):
        raw = out[col].to_numpy()
        if len(raw) and raw.dtype.kind not in "iuf":
            raise ValueError(
                "coordinates must be numeric integers, not strings or booleans"
            )
        if raw.dtype.kind in "iu" and np.any(raw > 2**53):
            raise ValueError("coordinates exceed the exact float64 integer range")
        a = out[col].to_numpy(dtype=float)
        if (
            np.any(~np.isfinite(a))
            or np.any(a != np.floor(a))
            or np.any(a < 0)
            or np.any(a > 2**53)
        ):
            raise ValueError(
                "coordinates must be nonnegative exactly representable integers"
            )
        out[col] = a.astype(np.int64)
    if (out.end <= out.start).any():
        raise ValueError("interval ends must exceed starts")
    return out


def sliding_windows(
    chrom_sizes: Mapping[str, int], width: int = 150, spacing: int = 50
) -> pd.DataFrame:
    """Generate full-width windows; incomplete terminal windows are omitted."""
    if (
        isinstance(width, bool)
        or isinstance(spacing, bool)
        or int(width) != width
        or int(spacing) != spacing
        or min(width, spacing) <= 0
    ):
        raise ValueError("width and spacing must be positive integers")
    width, spacing = int(width), int(spacing)
    rows = []
    for chrom, size in chrom_sizes.items():
        if isinstance(size, bool) or int(size) != size or size < 0:
            raise ValueError("chromosome lengths must be nonnegative integers")
        rows.extend(
            (chrom, s, s + width) for s in range(0, int(size) - width + 1, int(spacing))
        )
    return _intervals(pd.DataFrame(rows, columns=["chrom", "start", "end"]))


def count_windows(
    windows: pd.DataFrame, fragments: Mapping[str, pd.DataFrame]
) -> pd.DataFrame:
    """Count each fragment once in each overlapping window.

    Supply already filtered/extended fragments. Paired-end mates must be collapsed
    to one fragment before this call. No MAPQ/duplicate/strand inference is done.

    A sample whose fragments share no chromosome name with the windows raises a
    ValueError, because "chr1" against "1" would otherwise give a column of zeros
    that looks like lost binding. An empty fragment table is allowed and counts as
    zero. Names that match only in part are not reported.
    """
    w = _intervals(windows)
    if not fragments:
        raise ValueError("at least one sample of fragments is required")
    output = np.zeros((len(w), len(fragments)), dtype=np.int64)
    chroms = pd.unique(w.chrom)
    for j, (sample, f) in enumerate(fragments.items()):
        f = _intervals(f)
        if len(w) and len(f) and not f.chrom.isin(chroms).any():
            raise ValueError(
                f"sample {sample!r} shares no chromosome name with the windows: "
                f"fragments have {few(pd.unique(f.chrom))}, windows have "
                f"{few(chroms)}. If the names are right and the sample has no "
                "fragments there, pass an empty table for it."
            )
        for chrom in chroms:
            mask = (w.chrom == chrom).to_numpy()
            frag = f[f.chrom == chrom]
            starts = np.sort(frag.start.to_numpy())
            ends = np.sort(frag.end.to_numpy())
            output[mask, j] = np.searchsorted(
                starts, w.loc[mask, "end"], side="left"
            ) - np.searchsorted(ends, w.loc[mask, "start"], side="right")
    return pd.DataFrame(output, index=windows.index, columns=list(fragments))


@dataclass(frozen=True)
class WindowClusters:
    ids: np.ndarray
    regions: pd.DataFrame


def merge_windows(windows: pd.DataFrame, tol: int = 100) -> WindowClusters:
    """Merge windows by adjacent gaps, independent of test p-values.

    Within each chromosome, windows are sorted by start then end. A window joins
    the current region when its start minus the end of the preceding sorted
    window is at most ``tol``, as in csaw::mergeWindows. This is not single
    linkage: a nested window can start a new gap inside the current span, so
    reported regions may overlap. Region bounds span all member windows.

    IDs are one-based and aligned to the original input order. Negative tolerance
    requires overlap. Chromosomes retain their order of first appearance.
    """
    w = _intervals(windows)
    if isinstance(tol, bool) or not np.isfinite(tol) or int(tol) != tol:
        raise ValueError("tol must be a finite integer")
    ids = np.zeros(len(w), dtype=int)
    regions = []
    for chrom in pd.unique(w.chrom):
        idx = np.flatnonzero(w.chrom.to_numpy() == chrom)
        order = idx[np.lexsort((w.end.to_numpy()[idx], w.start.to_numpy()[idx]))]
        left = right = previous_end = None
        for i in order:
            start, end = int(w.iloc[i].start), int(w.iloc[i].end)
            if previous_end is None or start - previous_end > tol:
                regions.append([chrom, start, end])
                left, right = start, end
            else:
                right = max(right, end)
                regions[-1] = [chrom, left, right]
            previous_end = end
            ids[i] = len(regions)
    return WindowClusters(ids, pd.DataFrame(regions, columns=["chrom", "start", "end"]))
