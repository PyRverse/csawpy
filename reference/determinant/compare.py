"""Compare estimated dispersions and tests with edgeR when some groups are empty.

Usage: python reference/determinant/compare.py R_DIR OUTPUT.csv

R_DIR comes from generate.R. "before" repeats the 0.1.0rc1 determinant. Exits 1
if any current comparison is outside the frozen window or dispersion budgets.
"""

import importlib.util
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

import csawpy as cs
from csawpy import _statistics as core

spec = importlib.util.spec_from_file_location(
    "nfya_compare", Path(__file__).parents[1] / "nfya/compare.py"
)
nfya = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nfya)
COLUMNS = ("F", "PValue", "FDR", "deviance", "ql_posterior")


def before(y, x, offset, phi):
    """The adjusted likelihood of 0.1.0rc1, unstable when a mean approaches zero."""
    _, mu, ll = core._fit(y, x, offset, phi)
    info = x.T @ ((mu / (1 + phi * mu))[:, None] * x)
    return ll - np.linalg.slogdet(info)[1] / 2


def inspect(path):
    ref = json.loads(path.read_text())
    y, x, sizes = (
        np.array(ref[k], dtype=float) for k in ("counts", "design", "library_sizes")
    )
    row = {k: ref[k] for k in ("case", "seed", "dispersion", "r_jitter")}
    for name, function in (("before", before), ("current", core._adjusted_loglik)):
        with patch.object(core, "_adjusted_loglik", function):
            phi = cs.estimate_dispersion(y, x, sizes)
        table = cs.test_windows(
            y, x, ref["contrast"], library_sizes=sizes, dispersion=phi, method="legacy"
        )
        gate = nfya.numeric(
            "phi", [""], [ref["dispersion"]], [phi], nfya.BUDGETS["dispersion"]
        )
        fdr = np.array(ref["tests"]["FDR"])
        row |= {
            f"{name}_relative": phi / ref["dispersion"] - 1,
            f"{name}_dispersion_passed": gate["passed"],
            f"{name}_values_outside": sum(
                nfya.numeric(
                    c, range(len(y)), ref["tests"][c], table[c], nfya.STATISTIC
                )["n_outside"]
                for c in COLUMNS
            ),
            f"{name}_changed_calls": int(np.sum((fdr < 0.05) != (table.FDR < 0.05))),
        }
    return row | {"r_calls": int(np.sum(fdr < 0.05))}


def main(source, output):
    paths = sorted(source.glob("*-*.json"))
    with ProcessPoolExecutor(12) as pool:
        table = pd.DataFrame(pool.map(inspect, paths))
    table.to_csv(output, index=False, lineterminator="\n")
    print(table.to_string())
    passed = table.current_dispersion_passed & (table.current_values_outside == 0)
    return int(not passed.all())


if __name__ == "__main__":
    sys.exit(main(*map(Path, sys.argv[1:])))
