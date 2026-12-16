# Adapted from PyRverse/saturna add09ff (GPL-3.0-or-later).
"""Negative controls for archive inspection without building or installing."""

import runpy
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
script = runpy.run_path(str(ROOT / "scripts/check_distributions.py"))
check_files = script["check_files"]
index_bytes = script["index_bytes"]


def checkout(path):
    return (ROOT / path).read_bytes()


def test_archive_requires_original_notices():
    expected = {"NOTICE": "NOTICE"}
    check_files({"NOTICE": checkout("NOTICE")}, expected, checkout)
    with pytest.raises(ValueError, match="Missing"):
        check_files({}, expected, checkout)
    with pytest.raises(ValueError, match="Content differs"):
        check_files({"NOTICE": b""}, expected, checkout)


@pytest.mark.skipif(shutil.which("git") is None, reason="requires git")
def test_archive_rejects_unstaged_edit(tmp_path):
    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True, capture_output=True)

    git("init", "-q")
    (tmp_path / "report.json").write_bytes(b"committed")
    git("add", "report.json")
    (tmp_path / "report.json").write_bytes(b"regenerated")

    def read(path):
        return index_bytes(path, tmp_path)

    expected = {"report.json": "report.json"}
    check_files({"report.json": b"committed"}, expected, read)
    with pytest.raises(ValueError, match="Content differs"):
        check_files({"report.json": b"regenerated"}, expected, read)


def test_archive_rejects_untracked_inputs():
    with pytest.raises(ValueError, match="unexpected"):
        check_files({"local.csv": b"sample"}, {})


def test_root_home_does_not_match_every_file(monkeypatch):
    monkeypatch.setenv("HOME", "/")
    check_files({"METADATA": b"Name: csawpy/"}, {"METADATA": None})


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
