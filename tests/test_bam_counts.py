"""Arguments, names, warnings and the way BAM counts feed the other functions."""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from bam_writer import record, write_bam

import csawpy as cs

CHROMS = {"chr2": 2000, "chr10": 1000, "chr1": 120}
ROOT = Path(__file__).parents[1] / "reference" / "bam"


def single(rng, n=80, chroms=CHROMS):
    sizes = list(chroms.values())
    places = sorted(
        (tid, int(rng.integers(sizes[tid] - 30)))
        for tid in rng.integers(len(sizes), size=n)
    )
    return [
        record(f"r{i}", 16 * int(rng.integers(2)), int(tid), pos, 30, "30M")
        for i, (tid, pos) in enumerate(places)
    ]


@pytest.fixture
def files(tmp_path):
    rng = np.random.default_rng(1)
    return {
        name: write_bam(tmp_path / f"{name}.bam", CHROMS, single(rng))
        for name in ("a", "b", "c", "d")
    }


def test_result_feeds_the_other_functions(files):
    result = cs.window_counts(files, width=100, filter=5)
    assert result.windows.columns.tolist() == ["chrom", "start", "end"]
    assert result.counts.index.equals(result.windows.index)
    assert (result.windows.end - result.windows.start).eq(100).all()
    assert result.library_sizes.to_dict() == dict.fromkeys(files, 80)
    assert result.fragments["ext"].tolist() == [100] * 4
    assert result.fragments["read_length"].tolist() == [30] * 4
    design = pd.DataFrame({"mean": 1, "group": [0, 1, 0, 1]}, index=list("acbd"))
    background = cs.window_counts(files, width=500, bin=True)
    factors = cs.tmm_factors(background.counts, library_sizes=result.library_sizes)
    tested = cs.analyze(
        result.counts,
        result.windows,
        design.iloc[::-1],
        contrast=[0, 1],
        library_sizes=result.library_sizes.iloc[::-1],
        norm_factors=pd.Series(factors, index=result.counts.columns),
        dispersion=0.1,
    )
    assert len(tested.regions)


def test_same_counts_as_prepared_fragments(files):
    """All complete windows, in the order and with the counts of the older route."""
    result = cs.window_counts(files, width=100, ext=None, filter=0)
    windows = cs.sliding_windows(CHROMS, width=100, spacing=50)
    pd.testing.assert_frame_equal(result.windows, windows)
    assert result.chrom_sizes == CHROMS
    fragments = {}
    for name in files:
        rows = []
        index = {"a": 0, "b": 1, "c": 2, "d": 3}[name]
        rng = np.random.default_rng(1)
        for _ in range(index + 1):
            records = single(rng)
        for item in records:
            tid, pos = np.frombuffer(item, "<i4", 2, 4).tolist()
            rows.append((list(CHROMS)[tid], pos, pos + 30))
        fragments[name] = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    expected = cs.count_windows(windows, fragments)
    pd.testing.assert_frame_equal(result.counts, expected)
    regions = windows.sample(frac=0.3, random_state=1)
    result = cs.region_counts(files, regions, ext=None)
    pd.testing.assert_frame_equal(result.counts, expected.loc[regions.index])
    pd.testing.assert_frame_equal(result.windows, regions)
    categories = regions.astype({"chrom": "category"})
    again = cs.region_counts(files, categories, ext=None)
    pd.testing.assert_frame_equal(result.counts, again.counts)


def test_partial_windows(files):
    whole = cs.window_counts(files, width=150, shift=20, filter=0)
    every = cs.window_counts(files, width=150, shift=20, filter=0, partial=True)
    assert whole.library_sizes.equals(every.library_sizes)
    width = every.windows.end - every.windows.start
    assert (width < 150).any()
    kept = every.windows[width == 150].reset_index(drop=True)
    pd.testing.assert_frame_equal(whole.windows, kept)
    # chr1 has 120 bases, so it has no complete window.
    assert "chr1" not in set(whole.windows.chrom)
    assert whole.settings["partial"] is False


def test_file_names(files, tmp_path):
    paths = list(files.values())
    result = cs.window_counts(paths, filter=0)
    assert result.counts.columns.tolist() == ["a.bam", "b.bam", "c.bam", "d.bam"]
    one = cs.window_counts(str(paths[0]), filter=0)
    assert one.counts["a.bam"].tolist() == result.counts["a.bam"].tolist()
    series = cs.window_counts(pd.Series(files), filter=0)
    assert series.counts.columns.tolist() == list(files)
    with pytest.raises(ValueError, match="same file name"):
        cs.window_counts([paths[0], paths[0]])
    with pytest.raises(ValueError, match="duplicate"):
        cs.window_counts(pd.Series(paths[:2], index=["a", "a"]))
    with pytest.raises(ValueError, match="at least one"):
        cs.window_counts([])
    with pytest.raises(FileNotFoundError):
        cs.window_counts(tmp_path / "absent.bam")


def test_extension_by_name(files):
    lengths = {"d": 200, "a": 50, "c": None, "b": 70}
    result = cs.window_counts(files, ext=lengths, filter=0)
    ext = result.fragments["ext"]
    assert ext[["a", "b", "d"]].tolist() == [50, 70, 200] and pd.isna(ext["c"])
    listed = cs.window_counts(files, ext=[50, 70, None, 200], filter=0)
    pd.testing.assert_frame_equal(result.counts, listed.counts)
    alone = cs.window_counts(files["d"], ext=200, filter=0)
    assert alone.counts["d.bam"].tolist() == result.counts["d"].tolist()
    with pytest.raises(ValueError, match="different sample names"):
        cs.window_counts(files, ext={"a": 5})
    with pytest.raises(ValueError, match="one length for each"):
        cs.window_counts(files, ext=[5, 6])


def test_chromosome_names(files, tmp_path):
    rng = np.random.default_rng(2)

    def other(chroms):
        path = write_bam(tmp_path / "other.bam", chroms, single(rng, 9, chroms))
        return {"a": files["a"], "other": path}

    # The first file sets the order, and only shared chromosomes are used.
    with pytest.warns(UserWarning, match="different chromosomes"):
        result = cs.window_counts(other({"chr10": 1000, "x": 99, "chr2": 2000}))
    assert list(result.chrom_sizes) == ["chr2", "chr10"]
    with pytest.raises(ValueError, match="no chromosome name in common"):
        cs.window_counts(other({"2": 2000, "10": 1000}))
    with pytest.raises(ValueError, match="same genome"):
        cs.window_counts(other({**CHROMS, "chr10": 1001}))
    # Only the chromosomes used must agree.
    mixed = other({**CHROMS, "chr10": 1001, "x": 99})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        param = cs.ReadParam(restrict=["chr1", "chr2"])
        result = cs.window_counts(mixed, param=param)
    assert list(result.chrom_sizes) == ["chr2", "chr1"]
    with pytest.raises(ValueError, match="no chromosome 'x'"):
        cs.window_counts(mixed, param=cs.ReadParam(restrict=["chr1", "x"]))


def test_interval_names(files):
    regions = pd.DataFrame({"chrom": ["2", "10"], "start": [0, 5], "end": [50, 90]})
    with pytest.raises(ValueError, match="regions shares no chromosome name"):
        cs.region_counts(files, regions)
    with pytest.raises(ValueError, match="discard shares no chromosome name"):
        cs.window_counts(files, param=cs.ReadParam(discard=regions))
    regions["chrom"] = ["chr2", "10"]
    with pytest.warns(UserWarning, match="regions on '10' get zero counts"):
        result = cs.region_counts(files, regions)
    assert result.counts.iloc[1].eq(0).all()
    # Library sizes include chromosomes without a region.
    assert result.library_sizes.eq(80).all()
    empty = cs.region_counts(files, regions.iloc[:0])
    assert empty.counts.shape == (0, 4) and empty.library_sizes.eq(80).all()


def test_regions_that_restrict_leaves_out(files):
    """The names match, so this is not an error. csaw returns zeros too."""
    regions = pd.DataFrame({"chrom": ["chr10"], "start": [0], "end": [900]})
    param = cs.ReadParam(restrict="chr2")
    with pytest.warns(UserWarning, match="regions on 'chr10' get zero counts"):
        result = cs.region_counts(files, regions, param=param)
    expected = cs.window_counts(files, param=param).library_sizes
    assert result.counts.to_numpy().tolist() == [[0] * 4]
    assert result.library_sizes.equals(expected) and expected.gt(0).all()


def test_blacklist_needs_the_whole_read(tmp_path):
    path = write_bam(
        tmp_path / "x.bam",
        CHROMS,
        [record(f"r{i}", 0, 0, 90 + i, 30, "10M") for i in range(31)],
    )

    def total(*rows):
        discard = pd.DataFrame(rows, columns=["chrom", "start", "end"])
        result = cs.window_counts(path, param=cs.ReadParam(discard=discard))
        return result.library_sizes.item()

    assert total(("chr2", 100, 120)) == 31 - 11
    # Reads that cross from one interval to the next are kept.
    assert total(("chr2", 100, 110), ("chr2", 110, 120)) == 31 - 2
    assert total(("chr2", 100, 120), ("chr2", 105, 107)) == 31 - 11
    assert total(("chr10", 100, 120)) == 31


def test_pairs_need_paired_reads(files):
    for pe in ("both", "first", "second"):
        with pytest.raises(ValueError, match="no paired reads"):
            cs.window_counts(files, param=cs.ReadParam(pe=pe))
    with pytest.raises(ValueError, match="no paired reads"):
        cs.get_pe_sizes(files["a"])
    with pytest.raises(ValueError, match="pe='both'"):
        cs.get_pe_sizes(ROOT / "paired-a.bam", cs.ReadParam())


@pytest.mark.parametrize(
    "options",
    [
        {"pe": "yes"},
        {"max_frag": 0},
        {"max_frag": 1.5},
        {"dedup": 1},
        {"minq": -1},
        {"minq": True},
        {"forward": "+"},
        {"forward": True, "pe": "both"},
        {"restrict": []},
        {"restrict": [1]},
        {"discard": pd.DataFrame({"chrom": ["a"], "start": [5], "end": [5]})},
    ],
)
def test_invalid_read_settings(options):
    with pytest.raises(ValueError):
        cs.ReadParam(**options)


@pytest.mark.parametrize(
    "options",
    [
        {"spacing": 0},
        {"width": 0},
        {"width": 2.5},
        {"width": np.nan},
        {"ext": 0},
        {"ext": True},
        {"final_ext": 0},
        {"shift": -1},
        {"shift": 50},
        {"ext": 2**31},
        {"ext": [100, 100, 100, 2**63 - 1]},
        {"final_ext": 2**31},
        {"width": 2**63 - 1},
        {"spacing": 2**70},
        {"spacing": 2**63, "shift": 2**62},
        {"filter": np.nan},
        {"filter": True},
        {"bin": 1},
        {"partial": "yes"},
    ],
)
def test_invalid_window_settings(files, options):
    with pytest.raises(ValueError):
        cs.window_counts(files, **options)
    with pytest.raises(TypeError, match="ReadParam"):
        cs.window_counts(files, param={"minq": 10})


def test_longest_lengths(files):
    """Lengths up to the largest BAM position cover a whole chromosome."""
    longest = 2**31 - 1
    result = cs.window_counts(files, width=longest, ext=longest, filter=0, partial=True)
    assert (result.windows["end"] == result.windows["chrom"].map(CHROMS)).all()
    ends = cs.window_counts(files, ext=max(CHROMS.values()), filter=0)
    far = cs.window_counts(files, ext=longest, filter=0)
    pd.testing.assert_frame_equal(far.counts, ends.counts)


def test_equal_settings_in_other_types(files):
    expected = cs.window_counts(files, width=100, ext=50, filter=3)
    result = cs.window_counts(
        files, width=np.int64(100), ext=pd.Series(50.0, index=files), filter=3.0
    )
    pd.testing.assert_frame_equal(result.counts, expected.counts)
