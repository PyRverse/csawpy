"""Check the vectorized interval functions against the loops they replaced."""

import numpy as np
import pandas as pd
import pytest

import csawpy as cs

COLUMNS = ["chrom", "start", "end"]


def slow_sliding(sizes, width, spacing):
    rows = [
        (chrom, s, s + width)
        for chrom, size in sizes.items()
        for s in range(0, size - width + 1, spacing)
    ]
    out = pd.DataFrame(rows, columns=COLUMNS)
    return out.astype({"start": np.int64, "end": np.int64})


def slow_counts(windows, fragments):
    return [
        sum(
            c == chrom and s < end and e > start
            for c, s, e in fragments.itertuples(index=False)
        )
        for chrom, start, end in windows[COLUMNS].itertuples(index=False)
    ]


def slow_merge(w, tol):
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
    return ids, pd.DataFrame(regions, columns=COLUMNS)


def intervals(rng, n, names=("c2", "c1", "c10")):
    start = rng.integers(0, 80, n)
    return pd.DataFrame(
        {
            "chrom": rng.choice(names, n).tolist(),
            "start": start,
            "end": start + rng.integers(1, 30, n),
        },
        index=rng.permutation(n) + 5,
    )


@pytest.mark.parametrize("sizes", [{}, {"a": 3}, {"a": 100, "b": 9, "c": 10, "d": 0}])
@pytest.mark.parametrize("width, spacing", [(10, 5), (10, 10), (7, 13)])
def test_sliding_windows(sizes, width, spacing):
    pd.testing.assert_frame_equal(
        cs.sliding_windows(sizes, width, spacing), slow_sliding(sizes, width, spacing)
    )


@pytest.mark.parametrize("seed", range(25))
def test_counts_and_regions(seed):
    rng = np.random.default_rng(seed)
    windows = intervals(rng, int(rng.integers(0, 40)))
    # One fragment chromosome has no window and one window chromosome no fragment.
    fragments = intervals(rng, 60, ("c1", "other", "c2"))
    if len(windows) and not windows.chrom.isin(["c1", "c2"]).any():
        windows.loc[windows.index[0], "chrom"] = "c1"
    counts = cs.count_windows(windows, {"x": fragments, "y": fragments.iloc[:0]})
    assert counts.index.equals(windows.index)
    assert counts.dtypes.tolist() == [np.int64, np.int64]
    assert counts["x"].tolist() == slow_counts(windows, fragments)
    assert not counts["y"].any()

    for tol in (-7, 0, 3, 2**63):
        ids, regions = slow_merge(windows, tol)
        merged = cs.merge_windows(windows, tol)
        assert merged.ids.dtype == ids.dtype
        np.testing.assert_array_equal(merged.ids, ids)
        pd.testing.assert_frame_equal(merged.regions, regions)


def test_categorical_chromosomes():
    plain = intervals(np.random.default_rng(3), 30)
    category = plain.astype({"chrom": "category"})
    pd.testing.assert_frame_equal(
        cs.count_windows(category, {"x": category}),
        cs.count_windows(plain, {"x": plain}),
    )
    pd.testing.assert_frame_equal(
        cs.merge_windows(category).regions, cs.merge_windows(plain).regions
    )
