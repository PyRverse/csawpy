"""The background filter with results of window_counts. See reference/filter/README.md."""

import gzip
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import csawpy as cs

BAM = Path(__file__).resolve().parents[1] / "reference/bam"
EXPECTED = BAM.parent / "filter/expected.json.gz"
CASES = json.loads(gzip.decompress(EXPECTED.read_bytes()))["cases"]
REGIONS = pd.DataFrame(
    {"chrom": ["chr10", "chr2", "chr1"], "start": [0, 99, 149], "end": [1200, 400, 200]}
)
WINDOWS = {
    "wide": {"width": 150, "ext": 110},
    "unextended": {"width": 100, "spacing": 33, "ext": None, "filter": 4},
    "final": {"width": 100, "ext": [80, 151], "final_ext": 100, "filter": 4},
    "mixed": {"width": 100, "ext": [None, 151], "filter": 4},
    "shift": {"width": 100, "shift": 22, "filter": 0},
    "fine": {"width": 300, "spacing": 5, "filter": 0},
}
BINS = {
    "bin": {"width": 700, "bin": True},
    "all": {"width": 700, "bin": True, "filter": 0},
    "small": {"width": 20, "bin": True},
}
KEYS = ["chrom", "start", "end"]


def count(pe, options, partial=True):
    kind = "paired" if pe == "both" else "single"
    files = [BAM / f"{kind}-a.bam", BAM / f"{kind}-b.bam"]
    param = cs.ReadParam(pe=pe)
    if options is REGIONS:
        return cs.region_counts(files, REGIONS, param=param)
    return cs.window_counts(files, partial=partial, param=param, **options)


def test_there_are_cases():
    assert len(CASES) == 50


@pytest.mark.parametrize(
    "case", CASES, ids=lambda c: f"{c['pe']}-{c['windows']}-{c['bins']}"
)
def test_filter_matches_csaw(case):
    data = count(case["pe"], WINDOWS.get(case["windows"], REGIONS))
    bins = None if case["bins"] is None else count(case["pe"], BINS[case["bins"]])
    found = data.windows.join(cs.filter_windows_global(data, bins))
    columns = ["abundance", "background", "filter"]
    expected = pd.DataFrame({name: case[name] for name in KEYS + columns})
    if case["windows"] != "regions":  # csaw sorts chromosomes by name.
        found, expected = (t.sort_values(KEYS) for t in (found, expected))
    assert found[KEYS].to_numpy().tolist() == expected[KEYS].to_numpy().tolist()
    np.testing.assert_allclose(found[columns], expected[columns], rtol=0, atol=1e-10)


def test_counts_and_tables_agree():
    data, bins = count("none", WINDOWS["wide"]), count("none", BINS["bin"])
    options = {
        "genome_rows": sum(-(-size // 700) for size in data.chrom_sizes.values()),
        "width": data.windows.end - data.windows.start,
        "background_width": bins.windows.end - bins.windows.start,
        "fragment_length": 110,
    }
    tables = data.counts, bins.counts, data.library_sizes
    found = cs.filter_windows_global(data, bins)
    right = cs.filter_windows_global(*tables, **options, background_fragment_length=1)
    pd.testing.assert_frame_equal(found, right)
    forgotten = cs.filter_windows_global(*tables, **options)
    assert np.abs(found["filter"] - forgotten["filter"]).min() > 0.1


@pytest.mark.parametrize("option", [{"prior_count": 7}, {"grid_points": 2}])
def test_other_options_apply_to_window_counts(option):
    data = count("none", WINDOWS["wide"])
    bins = count("none", BINS["bin"])
    found = cs.filter_windows_global(data, bins, **option)
    right = cs.filter_windows_global(
        data.counts,
        bins.counts,
        data.library_sizes,
        genome_rows=sum(-(-size // 700) for size in data.chrom_sizes.values()),
        width=data.windows.end - data.windows.start,
        background_width=bins.windows.end - bins.windows.start,
        fragment_length=110,
        background_fragment_length=1,
        **option,
    )
    pd.testing.assert_frame_equal(found, right)
    assert not found.equals(cs.filter_windows_global(data, bins))


def test_windows_left_out_at_the_end_are_not_low():
    """Bins missing for their width do not count as bins without reads."""
    data = count("none", WINDOWS["wide"], partial=False)
    bins = count("none", BINS["all"], partial=False)
    assert len(bins.counts) == bins._genome_rows()
    for name, options in WINDOWS.items():
        every = count("none", options | {"filter": 0}, partial=False)
        assert every._genome_rows() == len(every.counts), name
    level = cs.filter_windows_global(data, bins)
    # With every bin present, the background is the median bin.
    seen = cs.filter_windows_global(
        data.counts,
        bins.counts,
        data.library_sizes,
        genome_rows=1,
        width=150,
        background_width=700,
        fragment_length=110,
        background_fragment_length=1,
    )
    pd.testing.assert_frame_equal(level, seen)


def test_misuse_is_refused():
    data, bins = count("none", WINDOWS["wide"]), count("none", BINS["bin"])
    with pytest.raises(TypeError, match="both be results of window_counts"):
        cs.filter_windows_global(data, bins.counts)
    with pytest.raises(TypeError, match="both be results of window_counts"):
        cs.filter_windows_global(data.counts, bins, data.library_sizes, genome_rows=9)
    with pytest.raises(TypeError, match="width cannot be given"):
        cs.filter_windows_global(data, bins, width=150)
    with pytest.raises(TypeError, match="need library_sizes and genome_rows"):
        cs.filter_windows_global(data.counts, bins.counts)
    other = replace(bins, library_sizes=bins.library_sizes + 1)
    with pytest.raises(ValueError, match="different library sizes"):
        cs.filter_windows_global(data, other)
    renamed = replace(bins, library_sizes=bins.library_sizes.add_prefix("x"))
    with pytest.raises(ValueError, match="different sample names"):
        cs.filter_windows_global(data, renamed)
    with pytest.raises(ValueError, match="given regions"):
        cs.filter_windows_global(count("none", REGIONS))
    empty = replace(data, fragments=data.fragments.assign(ext=pd.NA, read_length=pd.NA))
    with pytest.raises(ValueError, match="fragment length of .* unknown"):
        cs.filter_windows_global(empty, bins)


def test_samples_in_another_order():
    data, bins = count("none", WINDOWS["wide"]), count("none", BINS["bin"])
    expected = cs.filter_windows_global(data, bins)
    turned = replace(
        bins, counts=bins.counts.iloc[:, ::-1], library_sizes=bins.library_sizes[::-1]
    )
    pd.testing.assert_frame_equal(cs.filter_windows_global(data, turned), expected)
