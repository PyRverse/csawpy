"""The csawpy workflow from BAM files to regions on a whole genome.

Usage: python reference/genome/run.py NAME BAM_DIR OUT_DIR

See README.md. compare.py reads the results, which are laid out as those of run.R.
"""

import hashlib
import json
import platform
import resource
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import csawpy as cs

DIRECTIONS = ["none", "down", "up", "mixed"]


def sha256(path):
    with open(path, "rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def source_sha256():
    """Return one checksum for the Python files of the csawpy that is imported."""
    folder = Path(cs.__file__).parent
    digest = hashlib.sha256()
    for path in sorted(folder.rglob("*.py")):
        digest.update(f"{path.relative_to(folder).as_posix()}\0".encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def peak_mb():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)


def read_param(options, folder):
    options = dict(options)
    if "discard" in options:
        options["discard"] = pd.read_csv(
            folder / options["discard"],
            sep="\t",
            header=None,
            usecols=[0, 1, 2],
            names=["chrom", "start", "end"],
        )
    return cs.ReadParam(**options)


def main():
    name, folder, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    settings = json.loads(Path(__file__).with_name("datasets.json").read_text())[name]
    for file, expected in settings["sha256"].items():
        if sha256(folder / file) != expected:
            raise SystemExit(f"{file} has another checksum")
    out.mkdir(parents=True, exist_ok=True)
    seconds = {}
    clock = [time.process_time(), time.perf_counter()]

    def lap(step):
        now = [time.process_time(), time.perf_counter()]
        cpu, elapsed = (round(b - a, 1) for a, b in zip(clock, now, strict=True))
        seconds[step] = {"cpu": cpu, "elapsed": elapsed}
        clock[:] = now

    param = read_param(settings["param"], folder)
    files = {sample: folder / file for sample, file in settings["files"].items()}
    design = pd.DataFrame(settings["design"], index=list(files))
    start_mb = peak_mb()

    data = cs.window_counts(files, partial=True, param=param, **settings["windows"])
    lap("windows")
    bins = cs.window_counts(
        files, width=settings["bins"], bin=True, partial=True, param=param
    )
    lap("bins")
    stat = cs.filter_windows_global(data, bins)["filter"].to_numpy()
    lap("filter")
    keep = stat > np.log2(3)
    counts = data.counts[keep].reset_index(drop=True)
    windows = data.windows[keep].reset_index(drop=True)
    if settings["normalize"] == "tmm":
        factors = cs.tmm_factors(bins.counts, bins.library_sizes)
        scaling = {"norm_factors": pd.Series(factors, index=counts.columns)}
    else:
        scaling = {"offsets": cs.norm_offsets(counts, data.library_sizes)}
    lap("normalize")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Only .* residual")
        table = cs.test_windows(
            counts,
            design,
            settings["contrast"],
            library_sizes=data.library_sizes,
            edger4_deviance=True,
            **scaling,
        )
    lap("test")
    merge = settings["merge"]
    result = cs.merge_results(
        windows, table, merge_gap=merge["gap"], max_width=merge["max_width"]
    )
    lap("regions")
    peak = peak_mb()

    def save(name, values):
        values = np.asarray(values)
        kind = "<f8" if values.dtype.kind == "f" else "<i4"
        values.astype(kind).T.tofile(out / name)

    def save_ranges(name, table):
        codes, levels = pd.factorize(table["chrom"])
        save(f"{name}.chrom", codes + 1)
        save(f"{name}.start", table["start"].to_numpy(dtype=np.int64))
        save(f"{name}.end", table["end"].to_numpy(dtype=np.int64))
        (out / f"{name}.levels").write_text("\n".join(levels) + "\n")

    for name, x in (("windows", data), ("bins", bins)):
        save_ranges(name, x.windows)
        save(f"{name}.counts", x.counts)
    save("totals", data.library_sizes)
    save("filter", stat)
    save("kept", np.flatnonzero(keep))
    ((_, value),) = scaling.items()
    save("scaling", value)
    for column in ("logFC", "logCPM", "F", "PValue"):
        save(f"tests.{column}", table[column])
    save_ranges("regions", result.regions)
    save("regions.ids", result.region_ids)
    names = {
        "num_tests": "num.tests",
        "num_up": "num.up.logFC",
        "num_down": "num.down.logFC",
        "PValue": "PValue",
        "FDR": "FDR",
        "direction": "direction",
        "rep_test": "rep.test",
        "rep_logFC": "rep.logFC",
    }
    for kind, regions in (("combined", result.regions), ("best", result.best)):
        for ours, theirs in names.items():
            values = regions[ours]
            if ours == "direction":
                values = values.map(DIRECTIONS.index) + 1
            elif ours == "rep_test":
                values = values + 1
            save(f"{kind}.{theirs}", values)
    record = {
        "python": platform.python_version(),
        "platform": f"{platform.system()} {platform.machine()}",
        "packages": {
            "csawpy": cs.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "pandas": pd.__version__,
        },
        "csawpy_source_sha256": source_sha256(),
        "common_dispersion": table.attrs["common_dispersion"],
        "seconds": seconds,
        "start_mb": start_mb,
        "peak_mb": peak,
    }
    (out / "run.json").write_text(json.dumps(record, indent=2) + "\n")
    calls = (table.FDR <= 0.05).sum(), (result.regions.FDR <= 0.05).sum()
    print(len(data.counts), len(counts), len(result.regions), *calls)


if __name__ == "__main__":
    main()
