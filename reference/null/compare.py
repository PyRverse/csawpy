"""Compare the p-values of simulate.py and test.R, with the limits of README.md.

Usage: python reference/null/compare.py SAVE_DIR REPORT.json

The exit status is 1 if a limit is missed.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

LIMITS = {"ql": (0, 1e-6), "legacy": (2e-7, 2e-5)}  # absolute and relative


def main():
    folder, report = Path(sys.argv[1]), Path(sys.argv[2])
    rows = []
    for path in sorted(folder.glob("*.R")):
        name, method, _ = path.name.rsplit(".", 2)
        windows = len(pd.read_csv(folder / f"{name}.windows.csv", usecols=["start"]))
        ours, theirs = (
            np.split(np.fromfile(path.with_suffix(end), "<f8"), [windows])
            for end in (".python", ".R")
        )
        for level, p, q in zip(("window", "region"), ours, theirs, strict=True):
            absolute, relative = LIMITS[method]
            used = np.minimum(p, q) > 1e-10
            miss = np.abs(p - q)[used] > absolute + relative * q[used]
            calls = [false_discovery_control(x) <= 0.05 for x in (p, q)]
            rows.append(
                {
                    "data": name,
                    "samples": int(name.split("-")[1]),
                    "method": method,
                    "level": level,
                    "tests": len(p),
                    "largest_relative_difference": float(
                        np.max(np.abs(p / q - 1)[used], initial=0)
                    ),
                    "p_values_over_limit": int(miss.sum()),
                    "calls_R": int(calls[1].sum()),
                    "calls_changed": int((calls[0] != calls[1]).sum()),
                }
            )
    table = pd.DataFrame(rows)
    groups = table.groupby(["samples", "method", "level"], sort=False)
    result = groups.agg(
        data_sets=("data", "size"),
        tests=("tests", "sum"),
        largest_relative_difference=("largest_relative_difference", "max"),
        p_values_over_limit=("p_values_over_limit", "sum"),
        data_sets_with_calls_R=("calls_R", lambda x: int((x > 0).sum())),
        calls_R=("calls_R", "sum"),
        calls_changed=("calls_changed", "sum"),
    ).reset_index()
    missed = table[(table.p_values_over_limit > 0) | (table.calls_changed > 0)]
    summary = {
        "pass": missed.empty,
        "groups": json.loads(result.to_json(orient="records", double_precision=15)),
        "missed": json.loads(missed.to_json(orient="records", double_precision=15)),
    }
    report.write_text(json.dumps(summary, indent=2) + "\n", newline="\n")
    print(result.to_string())
    print("PASS" if missed.empty else "FAIL")
    return not missed.empty


if __name__ == "__main__":
    sys.exit(main())
