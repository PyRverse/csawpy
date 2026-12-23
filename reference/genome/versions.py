"""Find which package changes the calls between two Bioconductor releases.

Usage: python reference/genome/versions.py NAME R_DIR VERSIONS_DIR OUT.json CALLS.csv

R_DIR has the results of run.R with the reference versions. VERSIONS_DIR has the results
of versions.R as NAME-old.json, NAME-limma4.json, NAME-edgeR5.json and NAME-both.json.
CALLS.csv lists every call that differs between the reference and both new packages,
and whether one new package alone is enough to change it.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

NEW = ("limma4", "edgeR5", "both")


def main():
    name, results, folder, out, listed = sys.argv[1], *map(Path, sys.argv[2:])

    def read(file, kind="<i4"):
        return np.fromfile(results / file, kind)

    def places(prefix, rows=slice(None)):
        levels = (results / f"{prefix}.levels").read_text().split()
        chrom = np.array(levels, dtype=object)[read(f"{prefix}.chrom")[rows] - 1]
        ends = [read(f"{prefix}.{x}")[rows] for x in ("start", "end")]
        return pd.DataFrame({"chrom": chrom, "start": ends[0], "end": ends[1]})

    tables = {"window": places("windows", read("kept")), "region": places("regions")}
    n = len(tables["window"])
    p = {}
    for test in ("robust", "plain"):
        for version in ("old", *NEW):
            values = np.fromfile(folder / f"{name}-{version}.{test}", "<f8")
            for level, part in zip(tables, np.split(values, [n]), strict=True):
                p[test, version, level] = part
    fdr = {key: false_discovery_control(value) for key, value in p.items()}
    summary, calls = {}, []
    for (test, version, level), value in p.items():
        if version == "old":
            continue
        before = fdr[test, "old", level] <= 0.05
        after = fdr[test, version, level] <= 0.05
        change = np.abs(value / p[test, "old", level] - 1)
        summary.setdefault(test, {}).setdefault(version, {})[level] = {
            "tests": len(value),
            "p_values_changed_by_more_than_1e-6": int((change > 1e-6).sum()),
            "median_relative_change": float(np.median(change)),
            "largest_relative_change": float(change.max()),
            "calls_before": int(before.sum()),
            "calls_lost": int((before & ~after).sum()),
            "calls_gained": int((after & ~before).sum()),
        }
    for level, table in tables.items():
        called = {v: fdr["robust", v, level] <= 0.05 for v in ("old", *NEW)}
        rows = np.flatnonzero(called["old"] != called["both"])
        part = table.iloc[rows].reset_index(drop=True)
        part.insert(0, "kind", level)
        for version in ("old", "both"):
            part[f"p_{version}"] = p["robust", version, level][rows]
            part[f"FDR_{version}"] = fdr["robust", version, level][rows]
        for version in ("limma4", "edgeR5"):
            part[f"changed_by_{version}_alone"] = (called[version] != called["old"])[
                rows
            ]
        calls.append(part)
    info = {
        v: json.loads((folder / f"{name}-{v}.json").read_text()) for v in ("old", *NEW)
    }
    result = {"data": name, "changes": summary, "fits": info}
    out.write_text(json.dumps(result, indent=2) + "\n", newline="\n")
    calls = pd.concat(calls, ignore_index=True)
    calls.to_csv(listed, index=False, float_format="%.10g", lineterminator="\n")
    print(name, len(calls), "calls differ")


if __name__ == "__main__":
    main()
