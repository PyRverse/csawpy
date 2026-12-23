"""Run csawpy on large BAM files and compare every number with large.R.

Usage: python compare_large.py CONFIG.json R_DIR REPORT.json [CASE ...]

Each case runs in a new process, so that its peak memory is its own. The exit status
is 1 if anything differs. There is no tolerance. See README.md.
"""

import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

import csawpy as cs

COLUMNS = ["chrom", "start", "end"]


def intervals(path):
    return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=COLUMNS)


def peak_mb():
    import resource

    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)


def run(config, folder, name):
    case = config["cases"][name]
    options = {k: case[k] for k in ("pe", "minq", "dedup", "max_frag") if k in case}
    if "discard" in case:
        options["discard"] = intervals(case["discard"])
    param = cs.ReadParam(restrict=case.get("restrict"), **options)
    files = {key: config["files"][key] for key in case["files"]}

    def reference(field):
        return np.fromfile(folder / f"{name}.{field}", "<i4").astype(np.int64)

    began, cpu = time.perf_counter(), time.process_time()
    if case["call"] == "sizes":
        result = cs.get_pe_sizes(*files.values(), param)
    else:
        keys = ["width", "spacing", "shift", "ext", "final_ext", "filter", "bin"]
        options = {key: case[key] for key in keys if key in case}
        if case["call"] == "windows":
            result = cs.window_counts(files, partial=True, param=param, **options)
        else:
            regions = intervals(case["regions"])
            result = cs.region_counts(files, regions, param=param, **options)
    record = {
        "cpu_seconds": round(time.process_time() - cpu, 1),
        "elapsed_seconds": round(time.perf_counter() - began, 1),
        "peak_mb": peak_mb(),
    }
    if case["call"] == "sizes":
        record["rows"] = len(result.sizes)
        record["fragments"] = [len(result.sizes)]
        checks = {
            "sizes": np.array_equal(result.sizes, reference("sizes")),
            "diagnostics": np.array_equal(result.diagnostics, reference("diagnostics")),
        }
    else:
        n = len(files)
        levels = (folder / f"{name}.levels").read_text().split("\n")
        theirs = pd.DataFrame(
            {
                "chrom": np.array(levels, dtype=object)[reference("chrom") - 1],
                "start": reference("start"),
                "end": reference("end"),
            }
        )
        theirs = theirs.join(pd.DataFrame(reference("counts").reshape(n, -1).T))
        ours = result.windows.reset_index(drop=True)
        ours = ours.join(pd.DataFrame(result.counts.to_numpy()))
        if case["call"] == "windows":
            ours, theirs = (
                x.sort_values(COLUMNS, ignore_index=True) for x in (ours, theirs)
            )
        same_rows = len(ours) == len(theirs)
        lengths = result.fragments.astype("float64").fillna(-(2.0**31))
        columns = np.concatenate([result.library_sizes, *lengths.to_numpy().T])
        checks = {
            "coordinates": same_rows
            and all(ours[c].tolist() == theirs[c].tolist() for c in COLUMNS),
            "counts": same_rows
            and np.array_equal(ours[range(n)].to_numpy(), theirs[range(n)].to_numpy()),
            "library_sizes_and_lengths": np.array_equal(columns, reference("columns")),
        }
        record["rows"] = len(ours)
        record["fragments"] = result.library_sizes.tolist()
        record["sum_of_counts"] = int(result.counts.to_numpy().sum())
    record["equal"] = {key: bool(value) for key, value in checks.items()}
    record["R"] = json.loads((folder / f"{name}.run.json").read_text())
    return record


def main():
    config = json.loads(Path(sys.argv[1]).read_text())
    folder, report = Path(sys.argv[2]), Path(sys.argv[3])
    names = sys.argv[4:] or list(config["cases"])
    if report.name == "-":
        print(json.dumps(run(config, folder, names[0])))
        return 0
    results = json.loads(report.read_text())["cases"] if report.exists() else {}
    for name in names:
        command = [sys.executable, __file__, *sys.argv[1:3], "-", name]
        output = subprocess.run(command, check=True, capture_output=True, text=True)
        results[name] = json.loads(output.stdout)
        print(name, results[name], flush=True)
    versions = {
        "python": platform.python_version(),
        "platform": f"{platform.system()} {platform.machine()}",
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "csaw": sorted({case["R"]["csaw"] for case in results.values()}),
    }
    # Settings go into the report with file names only.
    calls = {
        name: {
            key: Path(value).name if key in ("discard", "regions") else value
            for key, value in config["cases"][name].items()
        }
        for name in results
    }
    summary = {
        "versions": versions,
        "sha256": config["sha256"],
        "calls": calls,
        "cases": results,
    }
    report.write_text(json.dumps(summary, indent=2) + "\n", newline="\n")
    passed = all(all(case["equal"].values()) for case in results.values())
    print("PASS" if passed else "FAIL")
    return not passed


if __name__ == "__main__":
    sys.exit(main())
