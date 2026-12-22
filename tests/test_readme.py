"""Run the first Python example in the README as a user would."""

import re
import subprocess
import sys
from pathlib import Path


def test_first_readme_example_runs(tmp_path):
    readme = Path(__file__).resolve().parents[1] / "README.md"
    code = re.search(r"```python\n(.*?)```", readme.read_text(encoding="utf-8"), re.S)[
        1
    ]
    script = tmp_path / "example.py"
    script.write_text(code, encoding="utf-8")
    subprocess.run([sys.executable, script], cwd=tmp_path, check=True)
