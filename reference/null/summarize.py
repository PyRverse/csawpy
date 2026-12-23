"""Summarize the results of simulate.py. See README.md.

Usage: python reference/null/summarize.py ALL.csv RESULT.csv ...

ALL.csv gets every line, sorted. The tables for the report are printed.
"""

import sys

import numpy as np
import pandas as pd

KEYS = ["scenario", "samples", "method"]


def wilson(hits, n, z=1.959964):
    """Return a 95 percent interval for a share."""
    centre = (hits + z**2 / 2) / (n + z**2)
    half = z / (n + z**2) * np.sqrt(hits * (n - hits) / n + z**2 / 4)
    return centre - half, centre + half


def summarize(table):
    rows = []
    for keys, group in table.groupby(KEYS, sort=False):
        failed = group.error.notna()
        good = group[~failed]
        for level in ("region", "window"):
            calls = good[f"{level}_calls"]
            low, high = wilson((calls > 0).sum(), len(good))
            rows.append(
                dict(zip(KEYS, keys, strict=True))
                | {
                    "level": level,
                    "data_sets": len(good),
                    "errors": int(failed.sum()),
                    "tests": good[f"{level}_tests"].mean(),
                    "with_calls": int((calls > 0).sum()),
                    "share": (calls > 0).mean(),
                    "low": low,
                    "high": high,
                    "excess": low > 0.05,
                    "calls": calls.mean(),
                    "p05": good[f"{level}_p05"].mean(),
                    "p001": good[f"{level}_p001"].mean(),
                }
            )
    return pd.DataFrame(rows)


def main():
    table = pd.concat([pd.read_csv(path) for path in sys.argv[2:]], ignore_index=True)
    order = {
        "varying": 0,
        "constant": 1,
        "large": 2,
        "rough": 3,
        "layout": 4,
        "ql": 0,
        "legacy": 1,
    }
    table = table.sort_values(
        [*KEYS, "number"], key=lambda x: x.map(order) if x.name in KEYS[::2] else x
    )
    if table.duplicated([*KEYS, "number"]).any():
        raise SystemExit("The files repeat some data sets")
    table.to_csv(sys.argv[1], index=False, float_format="%.6g", lineterminator="\n")
    print(summarize(table).to_string(index=False, float_format="%.4f"))


if __name__ == "__main__":
    main()
