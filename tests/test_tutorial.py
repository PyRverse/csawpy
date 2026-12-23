"""Run every Python block of docs/tutorial.md in order, as a reader would."""

import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

import csawpy as cs

TUTORIAL = Path(__file__).resolve().parents[1] / "docs/tutorial.md"


def test_tutorial_runs(tmp_path):
    pytest.importorskip("matplotlib")
    text = TUTORIAL.read_text(encoding="utf-8")
    blocks = re.findall(r"```(\w+)\n(.*?)```", text, re.S)
    script = tmp_path / "tutorial.py"
    code = "\n".join(body for language, body in blocks if language == "python")
    script.write_text(code, encoding="utf-8")
    run = subprocess.run(
        [sys.executable, script],
        cwd=tmp_path,
        env=os.environ | {"MPLCONFIGDIR": str(tmp_path)},
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, run.stderr
    # Matplotlib may say on a slow machine that it builds its font list.
    assert not [x for x in run.stderr.splitlines() if "font cache" not in x]
    shown = "".join(body for language, body in blocks if language == "text")
    assert len(shown.splitlines()) == 4
    for line in shown.splitlines():
        assert line in run.stdout.splitlines()

    bed = pd.read_csv(tmp_path / "regions.bed", sep="\t", header=None)
    regions = pd.read_csv(tmp_path / "regions.csv")
    called = regions[regions.FDR <= 0.05]
    assert bed[[0, 1, 2]].to_numpy().tolist() == (
        called[["chrom", "start", "end"]].to_numpy().tolist()
    )
    assert bed[4].between(0, 1000).all()
    assert set(called.direction) == {"up"}
    for name in ("ma.png", "region.png"):
        assert (tmp_path / name).stat().st_size > 5_000
    # The hand-written files are complete BAM files with every read in the index.
    param = cs.ReadParam(restrict="chr2")
    result = cs.window_counts(tmp_path / "control-1.bam", param=param, filter=0)
    assert result.library_sizes.item() > 1_000
