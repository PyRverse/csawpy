"""Compare the common-dispersion searches of csawpy and edgeR and their effect on tests.

Usage: python reference/common/compare.py TRACE_DIR NFYA_R_DIR NEW_OUTPUT_DIR

TRACE_DIR comes from trace.R and NFYA_R_DIR from reference/nfya/generate.R.
Writes summary.json, datasets.csv and nfya-windows.csv. Exits 1 if any ordinary
comparison fails a frozen budget. All other comparisons are diagnostics.
"""

import argparse
import importlib.util
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy import linalg, optimize

import csawpy as cs
from csawpy import _statistics as core

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "nfya_compare", HERE.parent / "nfya/compare.py"
)
nfya = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nfya)
COLUMNS = nfya.WINDOW_COLUMNS


def floored_logdet(info):
    """Log-determinant with pivots below 1e-10 counted as 1e-10, after edgeR compute_apl.

    edgeR adds a different constant for a floored pivot. A constant per window
    does not move the optimum.
    """
    _, pivots, _ = linalg.ldl(info)
    values = np.abs(linalg.eigvalsh(pivots))
    return np.sum(np.log(np.maximum(values, 1e-10)))


def candidate_profile(y, design, offset, par):
    """Diagnostic, not runtime: snap vanishing means to zero and floor the pivots."""
    phi, value = par**4, 0.0
    for row in y:
        _, mu, ll = core._fit(row, design, offset, phi)
        mu = np.where(mu < 1e-6, 0.0, mu)
        weights = mu / (1 + phi * mu)
        value += ll - floored_logdet(design.T @ (weights[:, None] * design)) / 2
    return value


def candidate_search(y, design, sizes, factors):
    """Maximize candidate_profile with the bounds and tolerance of the runtime."""
    y = y[y.sum(axis=1) >= 5]
    offset = np.log(sizes * factors)
    result = optimize.minimize_scalar(
        lambda par: -candidate_profile(y, design, offset, par),
        bounds=(1e-4, 4**0.25),
        method="bounded",
        options={"xatol": 1e-5},
    )
    return {"dispersion": float(result.x**4)}


def search(y, design, sizes, factors, xatol=None):
    """Run estimate_dispersion, recording evaluations and optionally tightening xatol."""
    original = optimize.minimize_scalar
    seen = {}

    def observe(objective, **options):
        path = []

        def recorded(x):
            path.append((float(x), float(objective(x))))
            return path[-1][1]

        if xatol is not None:
            options["options"] = {"xatol": xatol}
        result = original(recorded, **options)
        seen.update(path=path, stop=result.message)
        return result

    with patch.object(core.optimize, "minimize_scalar", observe):
        seen["dispersion"] = cs.estimate_dispersion(
            y, design, sizes, norm_factors=factors
        )
    return seen


def profile(y, design, offset, pars):
    """The objective of estimate_dispersion, summed over the given windows."""
    totals = []
    for par in pars:
        total = 0.0
        for row in y:
            _, mu, ll = core._fit(row, design, offset, par**4)
            weights = mu / (1 + par**4 * mu)
            total += (
                ll - np.linalg.slogdet(design.T @ (weights[:, None] * design))[1] / 2
            )
        totals.append(total)
    return np.array(totals)


def jitter(grid, values):
    """Largest departure from a quadratic across a grid of width 6e-5."""
    if not np.any(values):
        return 0.0
    x = (np.asarray(grid) - np.mean(grid)) / 1e-5
    return float(np.max(np.abs(values - np.polyval(np.polyfit(x, values, 2), x))))


def budgets(expected, actual):
    rows = [
        nfya.numeric(c, np.arange(len(actual)), expected[c], actual[c], nfya.STATISTIC)
        for c in COLUMNS
    ]
    return {
        r["quantity"]: {k: r[k] for k in ("n_outside", "max_abs", "max_rel")}
        for r in rows
    }


def outside(result):
    return {k: v["n_outside"] for k, v in result.items() if v["n_outside"]}


def load(path):
    ref = json.loads(Path(path).read_text())
    arrays = [ref[k] for k in ("counts", "design", "library_sizes", "norm_factors")]
    return ref, *(np.array(a, dtype=float) for a in arrays)


def job(path, name, dispersion=None):
    """One independent piece of work for one dataset."""
    ref, y, design, sizes, factors = load(path)
    interior = np.setdiff1d(np.arange(len(y)), np.array(ref["boundary"], int) - 1)
    offset = np.log(sizes * factors)
    if name == "default":
        return search(y, design, sizes, factors)
    if name == "tight":
        return search(y, design, sizes, factors, xatol=1e-9)
    if name == "interior":
        return search(y[interior], design, sizes, factors)
    if name == "candidate":
        return candidate_search(y, design, sizes, factors)
    if name == "profiles":
        boundary = np.delete(y, interior, axis=0)
        path_pars = [p for p, _ in ref["default"]["path"]]
        return {
            "grid": profile(boundary, design, offset, ref["grid"]),
            "boundary": profile(boundary, design, offset, path_pars),
            "interior": profile(y[interior], design, offset, path_pars),
        }
    return cs.test_windows(
        y,
        design,
        ref["contrast"],
        library_sizes=sizes,
        dispersion=dispersion,
        norm_factors=factors,
    )


SEARCHES = ("default", "tight", "interior", "candidate")


def inspect(path, found, tables):
    ref, y, _, sizes, factors = load(path)
    r = {k: pd.DataFrame(ref[k]) for k in ("at_default", "at_tight")}
    comparisons = {
        # What users see.
        "ordinary": budgets(r["at_default"], tables["default"]),
        # One dispersion in both tools: only the fits and tests differ.
        "shared_r_dispersion": budgets(r["at_default"], tables["r"]),
        # One implementation: only the dispersion differs.
        "python_dispersion_effect": budgets(tables["r"], tables["default"]),
        # R's ordinary search against its own tighter search.
        "r_default_against_r_tight": budgets(r["at_tight"], r["at_default"]),
        "candidate": budgets(r["at_default"], tables["candidate"]),
    }
    r_phi = ref["default"]["dispersion"]
    phi = {name: found[name]["dispersion"] for name in SEARCHES}
    row = nfya.numeric(
        "dispersion", ["common"], [r_phi], [phi["default"]], nfya.BUDGETS["dispersion"]
    )
    calls = nfya.decisions(
        "windows", np.arange(len(y)), r["at_default"].FDR, tables["default"].FDR
    )
    root = r_phi**0.25
    profiles = found["profiles"]
    shift = np.array(ref["boundary_on_path"]) - profiles["boundary"]
    summary = {
        "name": str(ref["name"]),
        "windows": len(y),
        "windows_in_search": ref["used"],
        "boundary_windows": len(ref["boundary"]),
        "max_offset_difference": float(
            np.max(np.abs(np.log(sizes * factors) - ref["offset"]))
        ),
        "effective_library_sizes": (sizes * factors).tolist(),
        "dispersion": {
            "r": r_phi,
            "r_tight": ref["tight"]["dispersion"],
            "r_without_boundary": ref["interior"]["dispersion"],
            "python": phi["default"],
            "python_tight": phi["tight"],
            "python_without_boundary": phi["interior"],
            "candidate": phi["candidate"],
            "within_budget": row["passed"],
        },
        "fourth_root_difference": {
            "ordinary": phi["default"] ** 0.25 - root,
            "without_boundary": phi["interior"] ** 0.25
            - ref["interior"]["dispersion"] ** 0.25,
            "candidate": phi["candidate"] ** 0.25 - root,
        },
        "evaluations": {
            "r": len(ref["default"]["path"]),
            "python": len(found["default"]["path"]),
        },
        "python_stop": found["default"]["stop"],
        "objective": {
            "max_interior_difference_on_r_path": float(
                np.max(np.abs(profiles["interior"] - ref["interior_on_path"]))
            ),
            "boundary_difference_on_r_path": [float(shift.min()), float(shift.max())],
            "r_boundary_jitter": jitter(ref["grid"], np.array(ref["boundary_on_grid"])),
            "python_boundary_jitter": jitter(ref["grid"], profiles["grid"]),
        },
        "comparisons": comparisons,
        "decisions": {
            k: calls[k] for k in ("r_calls", "python_calls", "discordant", "passed")
        },
        "warnings": ref["warnings"],
        "paths": {
            "r": ref["default"]["path"],
            "python": [[x, -v] for x, v in found["default"]["path"]],
        },
    }
    summary["passed"] = bool(
        not outside(comparisons["ordinary"]) and row["passed"] and calls["passed"]
    )
    return summary, r


def regions(source, python):
    """Repeat the frozen regional gates of the NF-YA comparison on each p-value set."""
    windows = pd.read_csv(source / "windows.csv")
    reference = pd.read_csv(source / "regions.csv")
    retained = windows[["chrom", "start", "end"]]
    ids = cs.merge_windows(retained, tol=100).ids
    result = {}
    for name in ("default", "r", "candidate"):
        rows, call, combined = nfya.regional_gate(
            retained, windows, reference, ids, python[name].PValue, nfya.STATISTIC
        )
        result[name] = {
            "regions": len(combined),
            "checks": {
                r["quantity"]: {"n_outside": r["n_outside"], "max_rel": r["max_rel"]}
                for r in rows
            },
            "calls": [call["r_calls"], call["python_calls"]],
            "discordant": call["discordant"],
            "passed": all(r["passed"] for r in rows) and call["passed"],
        }
    return windows, reference, result


def failing_windows(windows, reference, r, python):
    """Follow every window outside its deviance or BH budget through each stage."""
    expected, actual = r["at_default"], python["default"]
    shared = python["r"]
    limit = {
        c: nfya.STATISTIC[0] + nfya.STATISTIC[1] * expected[c].abs() for c in COLUMNS
    }
    bad = {
        c: (actual[c] - expected[c]).abs().to_numpy() > limit[c]
        for c in ("deviance", "FDR")
    }
    rows = []
    r_rank = expected.PValue.rank(method="min").astype(int)
    p_rank = actual.PValue.rank(method="min").astype(int)
    fdr = reference.set_index("id").FDR
    for i in np.flatnonzero(bad["deviance"] | bad["FDR"]):
        row = {
            "id": windows.id[i],
            "failed": " ".join(c for c in bad if bad[c][i]),
            "r_rank": r_rank[i],
            "python_rank": p_rank[i],
            "region": windows.region[i],
            "region_fdr_r": fdr[windows.region[i]],
        }
        for c in ("deviance", "ql_posterior", "F", "PValue", "FDR"):
            row[f"{c}_r"] = expected[c][i]
            row[f"{c}_relative"] = actual[c][i] / expected[c][i] - 1
            row[f"{c}_shared_relative"] = shared[c][i] / expected[c][i] - 1
        rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("nfya", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=16)
    args = parser.parse_args(argv)
    # Largest dataset first so its long searches start immediately.
    paths = {p.stem: p for p in sorted(args.trace.glob("*.json"), reverse=True)}
    with ProcessPoolExecutor(args.jobs) as pool:
        found = {
            (name, kind): pool.submit(job, path, kind)
            for kind in (*SEARCHES, "profiles")
            for name, path in paths.items()
        }
        found = {key: future.result() for key, future in found.items()}
        tables = {}
        for name, path in paths.items():
            phi = {k: found[name, k]["dispersion"] for k in ("default", "candidate")}
            phi["r"] = load(path)[0]["default"]["dispersion"]
            for kind, value in phi.items():
                tables[name, kind] = pool.submit(job, path, "table", value)
        tables = {key: future.result() for key, future in tables.items()}
    summaries = {}
    for name in sorted(paths):
        python = {k: tables[name, k] for k in ("default", "r", "candidate")}
        pieces = {k: found[name, k] for k in (*SEARCHES, "profiles")}
        summaries[name], r = inspect(paths[name], pieces, python)
    # "nfya" sorts last, so r and python hold its tables here.
    windows, reference, regional = regions(args.nfya, python)
    # The trace must reproduce the archived reference table exactly.
    for column in COLUMNS:
        if not np.array_equal(windows[column], r["at_default"][column]):
            raise RuntimeError(f"The R trace differs from the reference in {column}")
    summaries["nfya"]["regions"] = regional
    summaries["nfya"]["passed"] &= regional["default"]["passed"]
    args.output.mkdir(parents=True)
    failing_windows(windows, reference, r, python).to_csv(
        args.output / "nfya-windows.csv", index=False, lineterminator="\n"
    )
    pd.DataFrame(
        {
            "dataset": name,
            "r_dispersion": s["dispersion"]["r"],
            "python_dispersion": s["dispersion"]["python"],
            "boundary_windows": s["boundary_windows"],
            **{
                f"{k}_fourth_root_difference": v
                for k, v in s["fourth_root_difference"].items()
            },
            "r_boundary_jitter": s["objective"]["r_boundary_jitter"],
            "python_boundary_jitter": s["objective"]["python_boundary_jitter"],
            **{
                f"{key}_outside": sum(v["n_outside"] for v in values.values())
                for key, values in s["comparisons"].items()
            },
            "r_calls": s["decisions"]["r_calls"],
            "python_calls": s["decisions"]["python_calls"],
            "discordant": len(s["decisions"]["discordant"]),
            "passed": s["passed"],
        }
        for name, s in summaries.items()
    ).to_csv(args.output / "datasets.csv", index=False, lineterminator="\n")
    (args.output / "summary.json").write_text(
        json.dumps(nfya.strict(summaries), indent=2, allow_nan=False) + "\n"
    )
    for name, s in summaries.items():
        print(
            name,
            "PASS" if s["passed"] else "FAIL",
            outside(s["comparisons"]["ordinary"]),
        )
    return int(not all(s["passed"] for s in summaries.values()))


if __name__ == "__main__":
    sys.exit(main())
