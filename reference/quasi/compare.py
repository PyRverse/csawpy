"""Measure the largest differences between csawpy and the R results in this folder.

The R results come from edgeR 4.10.7, so csawpy uses its deviance here.

Writes one row for each case and quantity to a CSV file, and exits with status 1 if any
limit in README.md is missed. tests/test_quasi.py also checks the filter, offsets,
factors and region tables.
Usage: python reference/quasi/compare.py OUTPUT.csv
"""

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import csawpy as cs

HERE = Path(__file__).resolve().parent
DEFAULT = {"p": 1e-6, "log10_p": 1e-5, "dispersion": 1e-6, "trend": 1e-6}
POISSON = {"p": 1e-4, "log10_p": 1e-2, "dispersion": 1e-2, "trend": 1e-4}


def read(name):
    return pd.read_csv(HERE / f"{name}.csv.gz")


def columns(table, prefix):
    names = [c for c in table if c.startswith(prefix) and c[len(prefix) :].isdigit()]
    return table[names].to_numpy()


def relative(actual, expected):
    return float(np.max(np.abs(np.asarray(actual) / np.asarray(expected) - 1)))


def absolute(actual, expected):
    return float(np.max(np.abs(np.asarray(actual) - np.asarray(expected))))


def fdr(p):
    ids = np.arange(len(p))
    return cs.combine_tests(ids, pd.DataFrame({"PValue": np.asarray(p)})).FDR


def p_values(actual, expected, limits):
    a, e = np.asarray(actual), np.asarray(expected)
    large = e > 1e-10
    yield "p", relative(a[large], e[large]) if large.any() else 0.0, limits["p"]
    if not large.all():
        difference = absolute(np.log10(a[~large]), np.log10(e[~large]))
        yield "log10_p", difference, limits["log10_p"]
    changed = int(np.sum((fdr(a) <= 0.05) != (fdr(e) <= 0.05)))
    yield "changed_calls", changed, 0


def compare_case(name, case):
    limits = POISSON if name == "poisson" else DEFAULT
    table, design = read(name), np.array(case["design"], dtype=float)
    y, lib = columns(table, "y"), case["library_sizes"]
    if case["contrast"]:
        test = {"contrast": np.array(case["contrast"], dtype=float)}
    else:
        test = {"coef": (np.atleast_1d(case["coef"]) - 1).tolist()}
    if case["offsets"]:
        test["offsets"] = columns(table, "o")
    for setting, robust in (("robust", True), ("default", False)):
        found = cs.test_windows(
            y, design, library_sizes=lib, robust=robust, edger4_deviance=True, **test
        )
        for row in p_values(found.PValue, table[f"p_{setting}"], limits):
            yield setting, *row
    changes = found.filter(regex="^logFC").to_numpy()
    yield "both", "logFC", absolute(changes, columns(table, "logFC")), 1e-6
    yield "both", "logCPM", absolute(found.logCPM, table.logCPM), 1e-9
    for ours, theirs in (
        ("common_dispersion", "common"),
        ("ql_common", "ql"),
        ("average_ql_dispersion", "average_ql"),
    ):
        difference = relative(found.attrs[ours], case[theirs])
        yield "both", ours, difference, limits["dispersion"]
    if not case["offsets"]:
        trend = cs.estimate_dispersion_trend(
            y, design, lib, edger4_deviance=True
        ).dispersion
        yield "both", "trend", relative(trend, table.trend), limits["trend"]


def compare_nfya():
    record = json.loads((HERE / "nfya.json").read_text())
    windows, expected, bins = (
        read("nfya_windows"),
        read("nfya_tests"),
        read("nfya_bins"),
    )
    y, lib = columns(windows, "y"), record["library_sizes"]
    stat = cs.filter_windows_global(
        y,
        columns(bins, "y"),
        lib,
        genome_rows=record["bins_in_genome"],
        width=windows.end - windows.start,
        background_width=bins.width,
        fragment_length=110,
        background_fragment_length=1,
    )
    yield "both", "filter", absolute(stat["filter"], windows["filter"]), 1e-10
    keep = (stat["filter"] > np.log2(3)).to_numpy()
    yield "both", "windows_kept", abs(int(keep.sum()) - record["kept"]), 0
    factors = cs.tmm_factors(columns(bins, "y"), lib)
    yield "both", "tmm", relative(factors, record["norm_factors"]), 1e-12
    offsets = cs.norm_offsets(y[keep], lib)
    yield "both", "offsets", absolute(offsets, columns(expected, "o")), 1e-8
    design = np.column_stack((np.ones(4), [0, 0, 1, 1]))
    kept = windows[keep].reset_index(drop=True).assign(chrom="chr19")
    for setting, options in (
        ("robust", {"norm_factors": factors}),
        ("default", {"norm_factors": factors, "robust": False}),
        ("offset", {"offsets": offsets}),
    ):
        result = cs.analyze(
            y[keep],
            kept,
            design,
            coef=1,
            library_sizes=lib,
            merge_gap=1000,
            edger4_deviance=True,
            **options,
        )
        for row in p_values(result.windows.PValue, expected[f"p_{setting}"], DEFAULT):
            yield setting, *row
        if setting == "robust":
            regions = read("nfya_regions")
            for name, value, limit in p_values(
                result.regions.PValue, regions.PValue, DEFAULT
            ):
                yield setting, f"region_{name}", value, limit


def main(output):
    warnings.filterwarnings("ignore", "Only .* residual")
    cases = json.loads((HERE / "cases.json").read_text())
    rows = [(n, *row) for n, case in cases.items() for row in compare_case(n, case)]
    rows += [("nfya", *row) for row in compare_nfya()]
    table = pd.DataFrame(
        rows, columns=["case", "setting", "quantity", "difference", "limit"]
    )
    table["passed"] = table.difference <= table.limit
    table.to_csv(output, index=False, float_format="%.2g", lineterminator="\n")
    print(table.to_string())
    return int(not table.passed.all())


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
