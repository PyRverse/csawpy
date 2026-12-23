"""Compare BAM reading and counting with csaw on the files in reference/bam.

The limits are in reference/bam/README.md: everything must be equal.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import csawpy as cs
from csawpy import _bam

ROOT = Path(__file__).parents[1] / "reference" / "bam"
EXPECTED = json.loads((ROOT / "expected.json").read_text())
DISCARD = pd.read_csv(ROOT / "discard.csv")
STRICT = {"minq": 10, "dedup": True, "discard": DISCARD}
PARAMS = {
    "default": {},
    "quality": {"minq": 10},
    "dedup": {"dedup": True},
    "discard": {"discard": DISCARD},
    "restrict": {"restrict": ["chr1", "chr10"]},
    "all": STRICT,
    "forward": {"forward": True},
    "reverse": {"forward": False},
    "first": {"pe": "first"},
    "second": {"pe": "second", "minq": 10, "discard": DISCARD},
    "pairs": {"pe": "both"},
    "short": {"pe": "both", "max_frag": 200},
    "long": {"pe": "both", "max_frag": 10**8},
    "pairs_restrict": {"pe": "both", "restrict": "chr10"},
    "chr2": {"restrict": "chr2"},
    "chr10": {"restrict": "chr10"},
    "chr1_discard": {"restrict": "chr1", "discard": DISCARD},
    "pairs_all": {"pe": "both", "max_frag": 400, **STRICT},
}
WINDOWS = {
    "default": {},
    "wide": {"width": 150, "ext": 110},
    "all": {"width": 10, "filter": 0},
    "shift": {"width": 100, "shift": 22, "filter": 0},
    "gap": {"width": 20, "spacing": 60, "shift": 59, "filter": 0},
    "unextended": {"width": 100, "spacing": 33, "ext": None, "filter": 4},
    "final": {"width": 100, "ext": [80, 151], "final_ext": 100, "filter": 4},
    "final_mixed": {"width": 100, "ext": [None, 151], "final_ext": 33, "filter": 4},
    "bin": {"width": 100, "bin": True},
    "small_bin": {"width": 7, "bin": True},
    "large_bin": {"width": 2000, "bin": True},
}
CASES = [
    pytest.param(
        case, id="-".join((case["files"][0][:-4], case["param"], kind, case[kind]))
    )
    for case in EXPECTED["cases"]
    for kind in ("windows", "regions")
    if kind in case
]


@pytest.fixture(params=["whole", "pieces"])
def pieces(request, monkeypatch):
    """Read everything at once, or use the records of each block separately."""
    if request.param == "pieces":
        monkeypatch.setattr(_bam, "_PIECE", 1)


def table(chrom, start, end, counts):
    """Return the rows ordered by position, so that R's row order does not matter."""
    rows = pd.DataFrame({"chrom": chrom, "start": start, "end": end})
    rows = pd.concat([rows, pd.DataFrame(counts)], axis=1)
    rows = rows.sort_values(["chrom", "start", "end"])
    return rows.astype({"chrom": object}).to_numpy().tolist()


def compare(result, case):
    assert result.library_sizes.tolist() == case["library_sizes"]
    for name in ("ext", "read_length"):
        lengths = [None if pd.isna(n) else n for n in result.fragments[name]]
        assert lengths == case[name]
    assert result.counts.dtypes.eq(np.int64).all()
    assert result.counts.columns.tolist() == case["files"]


@pytest.mark.usefixtures("pieces")
@pytest.mark.parametrize("case", CASES)
def test_counts(case):
    files = [ROOT / name for name in case["files"]]
    param = cs.ReadParam(**PARAMS[case["param"]])
    if "regions" in case:
        options = WINDOWS[case["regions"]]
        options = {k: options[k] for k in ("ext", "final_ext") if k in options}
        regions = pd.DataFrame(EXPECTED["regions"])
        result = cs.region_counts(files, regions, param=param, **options)
        compare(result, case)
        assert result.counts.to_numpy().tolist() == case["counts"]
        return
    options = WINDOWS[case["windows"]]
    result = cs.window_counts(files, param=param, partial=True, **options)
    compare(result, case)
    ours = table(*(result.windows[c] for c in result.windows), result.counts.to_numpy())
    theirs = table(case["chrom"], case["start"], case["end"], case["counts"])
    assert ours == theirs

    # By default only windows cut short by a chromosome end are missing.
    result = cs.window_counts(files, param=param, **options)
    compare(result, case)
    ours = table(*(result.windows[c] for c in result.windows), result.counts.to_numpy())
    width = options.get("width", 50)
    assert ours == [row for row in theirs if row[2] - row[1] == width]


@pytest.mark.usefixtures("pieces")
@pytest.mark.parametrize("case", EXPECTED["sizes"], ids=lambda c: c["file"][:8])
def test_fragment_lengths(case):
    param = cs.ReadParam(**PARAMS[case["param"]])
    result = cs.get_pe_sizes(ROOT / case["file"], param)
    assert result.sizes.tolist() == case["sizes"]
    names = [name.replace(".", "_") for name in case["diagnostics"]]
    assert result.diagnostics.index.tolist() == names
    assert result.diagnostics.tolist() == list(case["diagnostics"].values())


def test_cases_are_informative():
    """The cases must cover cut windows, large counts and every pairing outcome."""
    cut = [
        case
        for case in EXPECTED["cases"]
        if "windows" in case
        and len(set(np.subtract(case["end"], case["start"]).tolist())) > 1
    ]
    assert len(cut) > 5
    assert len(EXPECTED["cases"]) == 57
    for case in EXPECTED["sizes"]:
        diagnostics = case["diagnostics"]
        lost = "restrict" not in case["param"]
        assert all(n > 0 for k, n in diagnostics.items() if lost or k != "inter.chr")
