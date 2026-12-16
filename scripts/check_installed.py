# Adapted from PyRverse/saturna add09ff (GPL-3.0-or-later).
"""Run the quickstart in an isolated interpreter outside the checkout."""

import runpy
import sysconfig
import tomllib
from importlib.metadata import version
from pathlib import Path

import numpy as np

import csawpy

root = Path(__file__).resolve().parents[1]
module = Path(csawpy.__file__).resolve()
site = Path(sysconfig.get_path("purelib")).resolve()
if (
    Path.cwd().is_relative_to(root)
    or module.is_relative_to(root)
    or not module.is_relative_to(site)
):
    raise RuntimeError(f"Expected an external install, loaded {module}")
expected = tomllib.loads((root / "pyproject.toml").read_text())["project"]["version"]
if not csawpy.__version__ == version("csawpy") == expected:
    raise RuntimeError("Package and distribution versions must match pyproject.toml")

result = runpy.run_path(str(root / "examples/quickstart.py"))["result"]
np.testing.assert_array_equal(result.regions.start, [0, 500, 1000])
np.testing.assert_array_equal(result.regions.num_tests, [2, 2, 2])
np.testing.assert_array_equal(result.regions.FDR < 0.05, [True, False, False])
print(f"Installed csawpy {expected} at {module} passed the quickstart checks")
