# Adapted from PyRverse/saturna add09ff (GPL-3.0-or-later).
"""Negative controls for archive inspection without building or installing."""

import runpy
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
check_files = runpy.run_path(str(ROOT / "scripts/check_distributions.py"))[
    "check_files"
]


def test_archive_requires_original_notices():
    expected = {"NOTICE": "NOTICE"}
    check_files({"NOTICE": (ROOT / "NOTICE").read_bytes()}, expected)
    with pytest.raises(ValueError, match="Missing"):
        check_files({}, expected)
    with pytest.raises(ValueError, match="Content differs"):
        check_files({"NOTICE": b""}, expected)


def test_archive_rejects_untracked_inputs():
    with pytest.raises(ValueError, match="unexpected"):
        check_files({"local.csv": b"sample"}, {})


@pytest.mark.parametrize(
    "path",
    [
        bytes(ROOT),
        b"/".join([b"", b"home", b"example"]),
        b"\\".join([b"C:", b"Users", b"example"]),
    ],
)
def test_metadata_rejects_local_paths(path):
    with pytest.raises(ValueError, match="Machine-specific"):
        check_files({"METADATA": path}, {"METADATA": None})
