"""Compare csawpy with both edgeR versions at dispersions below 1e-4.

Usage: python reference/deviance/compare.py OUTPUT.csv

Writes one row for each check and exits with status 1 if a limit in README.md is missed.
"""

import gzip
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import csawpy as cs

HERE = Path(__file__).resolve().parent
NAMES = ("groups", "covariate", "high")


def read(version):
    path = HERE / f"edgeR-{version}.json.gz"
    return json.loads(gzip.decompress(path.read_bytes()))


def check_p(actual, expected, limit, log_limit):
    a, e = np.asarray(actual), np.asarray(expected)
    large = e > 1e-10
    yield "p", np.abs(a[large] / e[large] - 1).max(initial=0), limit
    logs = np.log10(a[~large]) - np.log10(e[~large])
    yield "log10_p", np.abs(logs).max(initial=0), log_limit
    calls = [
        cs.combine_tests(np.arange(len(p)), pd.DataFrame({"PValue": p})).FDR <= 0.05
        for p in (a, e)
    ]
    yield "changed_calls", int((calls[0] != calls[1]).sum()), 0


def compare(case, dispersion, **options):
    """Yield setting, quantity, difference and limit for one data set."""
    y, design = np.array(case["counts"]), np.array(case["design"], dtype=float)
    lib = case["library_sizes"]
    test = {"coef": 1, "robust": False, "library_sizes": lib, **options}
    given = cs.test_windows(y, design, dispersion=dispersion, **test)
    for row in check_p(given.PValue, case["p_given"], 1e-6, 1e-5):
        yield "given", *row
    yield "given", "logFC", np.abs(given.logFC - case["logFC_given"]).max(), 1e-6
    estimated = cs.test_windows(y, design, **test)
    for row in check_p(estimated.PValue, case["p_estimated"], 1e-4, 1e-2):
        yield "estimated", *row
    trend = cs.estimate_dispersion_trend(y, design, lib, **options).dispersion
    yield "estimated", "trend", np.abs(trend / case["trend"] - 1).max(), 1e-4


def main(output):
    warnings.filterwarnings("ignore", "Only .* residual")
    rows = []
    for version, old in (("4.10.7", True), ("5.0.1", False)):
        record = read(version)
        for name in NAMES:
            found = compare(record[name], record["dispersion"], edger4_deviance=old)
            rows += [(version, name, *row) for row in found]
    columns = ["edgeR", "data", "dispersion", "quantity", "difference", "limit"]
    table = pd.DataFrame(rows, columns=columns)
    table["passed"] = table.difference <= table.limit
    table.to_csv(output, index=False, float_format="%.2g", lineterminator="\n")
    print(table.to_string())
    return int(not table.passed.all())


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
