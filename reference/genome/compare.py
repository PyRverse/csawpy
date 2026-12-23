"""Compare the results of run.R and run.py, with the limits of README.md.

Usage: python reference/genome/compare.py NAME R_DIR PY_DIR REPORT.json [CALLS.csv]

Regions and windows called in one language only are written to CALLS.csv. The exit
status is 1 if a limit is missed.
"""

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

import csawpy as cs

KEYS = ["chrom", "start", "end"]
SMALL = 1e-10


class Results:
    """Files written by one language, with rows sorted by position."""

    def __init__(self, folder, chroms, samples):
        self.folder, self.chroms, self.samples = Path(folder), chroms, samples
        self.info = json.loads((self.folder / "run.json").read_text())

    def ints(self, name):
        return np.fromfile(self.folder / name, "<i4").astype(np.int64)

    def floats(self, name):
        return np.fromfile(self.folder / name, "<f8")

    def by_sample(self, name, kind="ints"):
        return getattr(self, kind)(name).reshape(self.samples, -1).T

    def ranges(self, name):
        """Return chromosome number in the order of the settings, start and end."""
        levels = (self.folder / f"{name}.levels").read_text().split()
        number = np.array([self.chroms.index(level) for level in levels])
        chrom = number[self.ints(f"{name}.chrom") - 1]
        return np.column_stack(
            (chrom, self.ints(f"{name}.start"), self.ints(f"{name}.end"))
        )


def order(ranges):
    return np.lexsort(ranges.T[::-1])


def largest(x):
    return float(np.max(np.asarray(x), initial=0))


def p_difference(ours, theirs):
    """Return the largest relative difference, and the largest one in log10 if tiny."""
    tiny = np.minimum(ours, theirs) <= SMALL
    relative = largest(np.abs(ours[~tiny] / theirs[~tiny] - 1))
    floor = np.finfo(float).tiny
    logs = np.log10(np.maximum(np.stack((ours[tiny], theirs[tiny])), floor))
    return relative, largest(np.abs(logs[0] - logs[1]))


def main():
    name, r_dir, py_dir, report = sys.argv[1:5]
    settings = json.loads(Path(__file__).with_name("datasets.json").read_text())[name]
    chroms, n = settings["param"]["restrict"], len(settings["files"])
    r, py = (Results(folder, chroms, n) for folder in (r_dir, py_dir))
    checks, counted = {}, {}

    def check(label, value, limit):
        value = float(value)
        checks[label] = {"value": value, "limit": limit, "pass": value <= limit}

    def same(label, ours, theirs):
        equal = np.array_equal(ours, theirs)
        checks[label] = {"value": equal, "limit": "identical", "pass": equal}
        return equal

    def close_p(label, ours, theirs):
        relative, logs = p_difference(ours, theirs)
        check(f"{label}, relative", relative, 1e-6)
        check(f"{label}, log10 if tiny", logs, 1e-5)

    # Counting and filtering
    same("library sizes", py.ints("totals"), r.ints("totals"))
    rows = {}
    for kind in ("windows", "bins"):
        ranges = [x.ranges(kind) for x in (py, r)]
        rows[kind] = [order(x) for x in ranges]
        counted[kind] = [len(x) for x in ranges]
        ours, theirs = (x[i] for x, i in zip(ranges, rows[kind], strict=True))
        if not same(f"{kind}: coordinates", ours, theirs):
            raise SystemExit(f"The {kind} differ, so nothing else can be compared")
        ours, theirs = (
            x.by_sample(f"{kind}.counts")[i]
            for x, i in zip((py, r), rows[kind], strict=True)
        )
        same(f"{kind}: counts", ours, theirs)
        if kind == "windows":
            window_counts, window_ranges = theirs, ranges[1][rows[kind][1]]
    filters = [
        x.floats("filter")[i] for x, i in zip((py, r), rows["windows"], strict=True)
    ]
    check("filter values", largest(np.abs(filters[0] - filters[1])), 1e-10)
    # Position of each kept window among all windows sorted by place.
    place = []
    for x, i in zip((py, r), rows["windows"], strict=True):
        rank = np.empty(len(i), dtype=np.int64)
        rank[i] = np.arange(len(i))
        place.append(rank[x.ints("kept")])
    kept = [np.argsort(x) for x in place]
    if not same("kept windows", place[0][kept[0]], place[1][kept[1]]):
        raise SystemExit("Different windows were kept, so the tests cannot be compared")
    counted["kept"] = [len(x) for x in place]

    # Normalization and tests from start to end
    if settings["normalize"] == "tmm":
        ours, theirs = py.floats("scaling"), r.floats("scaling")
        check("TMM factors, relative", largest(np.abs(ours / theirs - 1)), 1e-12)
    else:
        ours, theirs = (
            x.by_sample("scaling", "floats")[i]
            for x, i in zip((py, r), kept, strict=True)
        )
        check("loess offsets", largest(np.abs(ours - theirs)), 1e-8)
    phi = [x.info["common_dispersion"] for x in (py, r)]
    check("common dispersion, relative", abs(phi[0] / phi[1] - 1), 1e-6)
    tests = {
        column: [
            x.floats(f"tests.{column}")[i] for x, i in zip((py, r), kept, strict=True)
        ]
        for column in ("logFC", "logCPM", "PValue")
    }
    close_p("window p-values", *tests["PValue"])
    check("log2 fold change", largest(np.abs(np.subtract(*tests["logFC"]))), 1e-6)
    check("average log2 CPM", largest(np.abs(np.subtract(*tests["logCPM"]))), 1e-9)
    fdr = [false_discovery_control(p) for p in tests["PValue"]]
    calls = [x <= 0.05 for x in fdr]
    same("window calls", *calls)
    counted["window calls"] = [int(x.sum()) for x in calls]
    margins = {"windows": float(np.abs(fdr[1] - 0.05).min())}
    where = window_ranges[place[1][kept[1]]]
    listed = [table_of("window", where, tests["PValue"], fdr, calls, chroms)]

    # Regions from start to end
    ranges = [x.ranges("regions") for x in (py, r)]
    sort = [order(x) for x in ranges]
    counted["regions"] = [len(x) for x in ranges]
    ours, theirs = (x[i] for x, i in zip(ranges, sort, strict=True))
    if same("regions: coordinates", ours, theirs):
        for kind in ("combined", "best"):
            for column in ("num.tests", "num.up.logFC", "num.down.logFC", "direction"):
                same(
                    f"regions: {kind} {column}",
                    *(
                        x.ints(f"{kind}.{column}")[i]
                        for x, i in zip((py, r), sort, strict=True)
                    ),
                )
            # Compare the chosen window by its position in the genome.
            same(
                f"regions: {kind} window",
                *(
                    p[x.ints(f"{kind}.rep.test")[i] - 1]
                    for x, p, i in zip((py, r), place, sort, strict=True)
                ),
            )
            p = [
                x.floats(f"{kind}.PValue")[i]
                for x, i in zip((py, r), sort, strict=True)
            ]
            q = [x.floats(f"{kind}.FDR")[i] for x, i in zip((py, r), sort, strict=True)]
            close_p(f"region p-values, {kind}", *p)
            region_calls = [x <= 0.05 for x in q]
            same(f"region calls, {kind}", *region_calls)
            if kind == "combined":
                counted["region calls"] = [int(x.sum()) for x in region_calls]
                margins["regions"] = float(np.abs(q[1] - 0.05).min())
                listed.append(table_of("region", theirs, p, q, region_calls, chroms))

    # The same inputs: R's kept windows and factors, and R's window p-values
    samples = list(settings["files"])
    counts = pd.DataFrame(window_counts[place[1]], columns=samples)
    windows = pd.DataFrame(window_ranges[place[1]], columns=KEYS)
    windows["chrom"] = np.array(chroms, dtype=object)[windows["chrom"]]
    scaling = (
        {"norm_factors": r.floats("scaling")}
        if settings["normalize"] == "tmm"
        else {"offsets": r.by_sample("scaling", "floats")}
    )
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Only .* residual")
        table = cs.test_windows(
            counts,
            pd.DataFrame(settings["design"], index=samples),
            settings["contrast"],
            library_sizes=r.ints("totals"),
            edger4_deviance=True,
            **scaling,
        )
    p = r.floats("tests.PValue")
    close_p("same inputs: window p-values", table.PValue.to_numpy(), p)
    same(
        "same inputs: window calls",
        table.FDR.to_numpy() <= 0.05,
        false_discovery_control(p) <= 0.05,
    )
    theirs = pd.DataFrame({"logFC": r.floats("tests.logFC"), "PValue": p})
    merged = cs.merge_results(
        windows,
        theirs,
        merge_gap=settings["merge"]["gap"],
        max_width=settings["merge"]["max_width"],
    )
    for kind, found in (("combined", merged.regions), ("best", merged.best)):
        back = r.ints("regions.ids")[found["rep_test"]] - 1
        expected = r.floats(f"{kind}.PValue")[back]
        check(
            f"same inputs: region p-values, {kind}, relative",
            largest(np.abs(found["PValue"] / expected - 1)),
            1e-12,
        )
        same(
            f"same inputs: {kind} window",
            found["rep_test"].to_numpy() + 1,
            r.ints(f"{kind}.rep.test")[back],
        )

    p = tests["PValue"]
    result = {
        "data": name,
        "pass": all(x["pass"] for x in checks.values()),
        "numbers of rows, Python and R": counted,
        "smallest distance of an FDR from 0.05 in R": margins,
        "median relative difference of window p-values": float(
            np.median(np.abs(p[0] / p[1] - 1))
        ),
        "checks": checks,
        "library_sizes": py.ints("totals").tolist(),
        "R": r.info,
        "Python": py.info,
        "sha256": settings["sha256"],
    }
    Path(report).write_text(json.dumps(result, indent=2) + "\n", newline="\n")
    listed = pd.concat(listed, ignore_index=True)
    if len(sys.argv) > 5:
        listed.to_csv(sys.argv[5], index=False, lineterminator="\n")
    for label, x in checks.items():
        print("pass" if x["pass"] else "FAIL", label, x["value"])
    print(counted, "calls that differ:", len(listed))
    return not result["pass"]


def table_of(kind, ranges, p, fdr, calls, chroms):
    """List the rows called in one language only."""
    rows = np.flatnonzero(calls[0] != calls[1])
    table = pd.DataFrame(ranges[rows], columns=KEYS)
    table["chrom"] = np.array(chroms, dtype=object)[table["chrom"]]
    table.insert(0, "kind", kind)
    for i, language in enumerate(("python", "R")):
        table[f"p_{language}"] = p[i][rows]
        table[f"FDR_{language}"] = fdr[i][rows]
    return table


if __name__ == "__main__":
    sys.exit(main())
