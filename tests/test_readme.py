"""Run the first Python example in the README as a user would."""

import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from bam_writer import record, write_bam

README = Path(__file__).resolve().parents[1] / "README.md"
EXAMPLES = re.findall(r"```python\n(.*?)```", README.read_text(encoding="utf-8"), re.S)


def run(code, tmp_path):
    script = tmp_path / "example.py"
    script.write_text(code, encoding="utf-8")
    subprocess.run([sys.executable, script], cwd=tmp_path, check=True)


def test_first_readme_example_runs(tmp_path):
    run(EXAMPLES[0], tmp_path)


def test_readme_bam_example_runs(tmp_path):
    rng = np.random.default_rng(1)
    for name in [f"{group}-{i}" for group in ("control", "treated") for i in (1, 2, 3)]:
        # Few windows have enough reads, which keeps the test fast.
        starts = np.sort(rng.integers(0, [2_000] * 300 + [40_000] * 100)).tolist()
        reads = [record(f"r{i}", 0, 0, s, 30, "50M") for i, s in enumerate(starts)]
        write_bam(tmp_path / f"{name}.bam", {"chr1": 40_100}, reads)
    run(EXAMPLES[1] + "\nassert len(result.regions)\n", tmp_path)
