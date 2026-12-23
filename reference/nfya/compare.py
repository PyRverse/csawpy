"""Compare csawpy with the NF-YA chr19 R reference in docs/nfya-protocol.md.

Run reference/nfya/generate.R first. Requires samtools and the input BAMs.
Writes metrics.json, discrepancies.csv, decisions.csv and summary.md to the
output directory. Exits with status 1 when any frozen criterion fails.
"""

import argparse
import hashlib
import importlib.util
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import csawpy as cs

HERE = Path(__file__).resolve().parent
SAMPLES = ["SRR074398", "SRR074399", "SRR074417", "SRR074418"]
DESIGN = np.array([[1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]])
CONTRAST = [0.0, 1.0]
ALPHA = 0.05
# Frozen budgets from docs/nfya-protocol.md: (absolute, relative).
STATISTIC = (2e-7, 2e-5)
BUDGETS = {
    "tmm": (0.0, 1e-12),
    "dispersion": (1e-6, 1e-4),
    "logFC_nonboundary": (2e-4, 2e-5),
    "aggregation": (1e-14, 0.0),
}
WINDOW_COLUMNS = [
    "F",
    "PValue",
    "FDR",
    "deviance",
    "ql_posterior",
    "prior_variance",
    "prior_df",
    "df_residual",
    "df_total",
]


def load_check():
    spec = importlib.util.spec_from_file_location("nfya_check", HERE / "check.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def ids(frame):
    return frame.chrom + ":" + frame.start.astype(str) + "-" + frame.end.astype(str)


def numeric(name, ids_, expected, actual, budget):
    """Compare two aligned arrays under |a - e| <= atol + rtol * |e|."""
    atol, rtol = budget
    e = np.asarray(expected, dtype=float)
    a = np.asarray(actual, dtype=float)
    same = (e == a) | (np.isnan(e) & np.isnan(a))
    with np.errstate(invalid="ignore"):
        diff = np.where(same, 0.0, np.abs(a - e))
        rel = np.where(same, 0.0, diff / np.abs(e))
        outside = ~same & ~(diff <= atol + rtol * np.abs(e))
    worst = (
        int(np.nanargmax(np.where(np.isfinite(diff), diff, np.inf))) if len(e) else 0
    )
    return {
        "quantity": name,
        "n": len(e),
        "n_outside": int(outside.sum()),
        "max_abs": float(np.nanmax(diff)) if len(e) else 0.0,
        "max_rel": float(np.nanmax(rel)) if len(e) else 0.0,
        "atol": atol,
        "rtol": rtol,
        "worst_id": str(ids_[worst]) if len(e) else "",
        "r_value": float(e[worst]) if len(e) else float("nan"),
        "python_value": float(a[worst]) if len(e) else float("nan"),
        "passed": bool(not outside.any()),
    }


def exact(name, expected, actual):
    expected, actual = np.asarray(expected), np.asarray(actual)
    shape = expected.shape == actual.shape
    mismatch = (
        int(np.sum(np.any(expected != actual, axis=tuple(range(1, expected.ndim)))))
        if shape and expected.ndim > 1
        else int(np.sum(expected != actual))
        if shape
        else -1
    )
    return {
        "quantity": name,
        "n": int(len(expected)),
        "n_outside": mismatch,
        "max_abs": float("nan"),
        "max_rel": float("nan"),
        "atol": 0.0,
        "rtol": 0.0,
        "worst_id": "",
        "r_value": float("nan"),
        "python_value": float("nan"),
        "passed": bool(shape and mismatch == 0),
    }


def decisions(family, keys, expected_fdr, actual_fdr):
    r = np.asarray(expected_fdr) < ALPHA
    p = np.asarray(actual_fdr) < ALPHA
    discordant = [str(k) for k in np.asarray(keys)[r != p]]
    return {
        "family": family,
        "n": len(r),
        "r_calls": int(r.sum()),
        "python_calls": int(p.sum()),
        "discordant": discordant,
        "r_closest_margin": float(np.min(np.abs(np.asarray(expected_fdr) - ALPHA))),
        "python_closest_margin": float(np.min(np.abs(np.asarray(actual_fdr) - ALPHA))),
        "passed": not discordant,
    }


def region_checks(windows, r_windows, r_regions, ids_, pvalues, prefix):
    """Gate membership, bounds and Simes/BH for one grouping of retained windows.

    ``pvalues`` are the window p-values fed to Simes. With R's own p-values the
    aggregation budget applies; with Python's end-to-end p-values the
    statistic budget applies.
    """
    clusters_ids = np.asarray(ids_)
    rows = [exact(f"{prefix}region_membership", r_windows.region, clusters_ids)]
    bounds = (
        pd.DataFrame(
            {"chrom": windows.chrom, "start": windows.start, "end": windows.end}
        )
        .assign(region=clusters_ids)
        .groupby("region", sort=True)
        .agg(chrom=("chrom", "first"), start=("start", "min"), end=("end", "max"))
        .reset_index(drop=True)
    )
    expected = r_regions[["chrom", "start", "end"]].reset_index(drop=True)
    same_shape = bounds.shape == expected.shape
    rows.append(
        exact(
            f"{prefix}region_bounds",
            expected.to_numpy() if same_shape else expected.to_numpy()[:0],
            bounds.to_numpy() if same_shape else bounds.to_numpy()[:1],
        )
    )
    combined = cs.combine_tests(clusters_ids, pd.DataFrame({"PValue": pvalues}))
    combined = combined.set_index("region_id").sort_index()
    # Per-window view keeps comparisons defined even when groupings differ.
    r_lookup = r_regions.set_index("id")
    expected_p = r_lookup.PValue.loc[r_windows.region].to_numpy()
    expected_fdr = r_lookup.FDR.loc[r_windows.region].to_numpy()
    actual_p = combined.PValue.loc[clusters_ids].to_numpy()
    actual_fdr = combined.FDR.loc[clusters_ids].to_numpy()
    return rows, expected_p, expected_fdr, actual_p, actual_fdr, combined


def faulty_ids(windows, tol=100):
    """Off-by-one merging: a strict gap < tol rule, so a gap of exactly tol splits."""
    return cs.merge_windows(windows, tol=tol - 1).ids


def regional_gate(windows, r_windows, r_regions, ids_, pvalues, budget, prefix=""):
    rows, ep, ef, ap, af, combined = region_checks(
        windows, r_windows, r_regions, ids_, pvalues, prefix
    )
    keys = r_windows.id.to_numpy()
    rows.append(numeric(f"{prefix}simes_p_per_window", keys, ep, ap, budget))
    rows.append(numeric(f"{prefix}region_fdr_per_window", keys, ef, af, budget))
    if len(combined) == len(r_regions):
        region_keys = r_regions.id.astype(str).to_numpy()
        rows.append(
            numeric(
                f"{prefix}simes_p",
                region_keys,
                r_regions.PValue,
                combined.PValue,
                budget,
            )
        )
        rows.append(
            numeric(
                f"{prefix}region_fdr", region_keys, r_regions.FDR, combined.FDR, budget
            )
        )
        call = decisions(
            f"{prefix}regions", r_regions.id.to_numpy(), r_regions.FDR, combined.FDR
        )
    else:
        rows.append(exact(f"{prefix}region_count", [len(r_regions)], [len(combined)]))
        call = decisions(f"{prefix}regions_per_window", keys, ef, af)
    return rows, call, combined


def python_pipeline(root):
    check = load_check()
    retained, bins = check.prepare(root)
    fragments = {s: check.read_fragments(root / f"{s}.bam") for s in SAMPLES}
    sizes = np.array([len(f) for f in fragments.values()], dtype=float)
    windows = cs.sliding_windows({"chr19": check.LENGTH}, width=150, spacing=50)
    counts = cs.count_windows(windows, fragments)
    keep = cs.filter_windows(counts, sizes, min_cpm=20, min_samples=2)
    background = bins[SAMPLES].to_numpy()
    factors = cs.tmm_factors(background, sizes, weighted=True)
    y = counts.loc[keep, SAMPLES]
    phi = cs.estimate_dispersion(y, DESIGN, sizes, norm_factors=factors)
    table = cs.test_windows(
        y,
        DESIGN,
        CONTRAST,
        library_sizes=sizes,
        dispersion=phi,
        norm_factors=factors,
        poisson_bound=True,
        method="legacy",
    )
    return {
        "check_retained": retained.reset_index(drop=True),
        "windows": windows,
        "counts": counts,
        "bins": bins,
        "sizes": sizes,
        "keep": keep,
        "factors": factors,
        "dispersion": phi,
        "table": table.reset_index(drop=True),
        "retained": windows.loc[keep].reset_index(drop=True),
    }


def compare(py, reference):
    r_all = pd.read_csv(reference / "all_windows.csv")
    r_bins = pd.read_csv(reference / "bins.csv")
    r_windows = pd.read_csv(reference / "windows.csv")
    r_regions = pd.read_csv(reference / "regions.csv")
    record = json.loads((reference / "provenance.json").read_text())
    rows = []

    # Counts, order and filters must be identical.
    rows.append(exact("all_window_ids", r_all.id, ids(py["windows"])))
    rows.append(exact("all_window_counts", r_all[SAMPLES], py["counts"][SAMPLES]))
    rows.append(exact("bin_ids", r_bins.id, ids(py["bins"])))
    rows.append(exact("bin_counts", r_bins[SAMPLES], py["bins"][SAMPLES]))
    rows.append(exact("library_sizes", record["library_sizes"], py["sizes"]))
    rows.append(exact("retained_ids", r_windows.id, ids(py["retained"])))
    retained_counts = py["counts"].loc[py["keep"], SAMPLES].to_numpy()
    rows.append(exact("retained_counts", r_windows[SAMPLES], retained_counts))
    rows.append(
        exact(
            "check_py_retained",
            ids(py["check_retained"]),
            ids(py["retained"]),
        )
    )

    rows.append(
        numeric("tmm", SAMPLES, record["norm_factors"], py["factors"], BUDGETS["tmm"])
    )
    rows.append(
        numeric(
            "dispersion",
            ["common"],
            [record["common_dispersion"]],
            [py["dispersion"]],
            BUDGETS["dispersion"],
        )
    )
    table = py["table"]
    keys = r_windows.id.to_numpy()
    for col in WINDOW_COLUMNS:
        rows.append(numeric(col, keys, r_windows[col], table[col], STATISTIC))
    y = r_windows[SAMPLES].to_numpy()
    nonboundary = (y[:, :2].sum(axis=1) > 0) & (y[:, 2:].sum(axis=1) > 0)
    rows.append(
        numeric(
            "logFC_nonboundary",
            keys[nonboundary],
            r_windows.logFC[nonboundary],
            table.logFC[nonboundary],
            BUDGETS["logFC_nonboundary"],
        )
    )
    calls = [decisions("windows", keys, r_windows.FDR, table.FDR)]

    retained = py["retained"]
    ids_ = cs.merge_windows(retained, tol=100).ids
    region_rows, region_call, combined = regional_gate(
        retained, r_windows, r_regions, ids_, table.PValue, STATISTIC
    )
    rows += region_rows
    calls.append(region_call)
    agg_rows, agg_call, _ = regional_gate(
        retained,
        r_windows,
        r_regions,
        ids_,
        r_windows.PValue,
        BUDGETS["aggregation"],
        prefix="aggregation_",
    )
    rows += agg_rows
    calls.append(agg_call)

    # Negative control: identical R window p-values, faulty grouping.
    wrong = faulty_ids(retained)
    control_rows, control_call, control_combined = regional_gate(
        retained,
        r_windows,
        r_regions,
        wrong,
        r_windows.PValue,
        BUDGETS["aggregation"],
        prefix="control_",
    )
    pairs = pd.DataFrame({"r": r_windows.region.to_numpy(), "wrong": wrong})
    split = pairs.groupby("r").wrong.nunique()
    split = split[split > 1].index
    shift = next(r for r in control_rows if r["quantity"].endswith("fdr_per_window"))
    control = {
        "description": (
            "R window p-values with an off-by-one merge rule (gap < 100 bp), "
            "so a gap of exactly 100 bp starts a new region"
        ),
        "window_pvalues_identical": True,
        "regions": len(control_combined),
        "r_regions_split": len(split),
        "windows_in_split_regions": int(pairs.r.isin(split).sum()),
        "max_abs_change_region_fdr_per_window": shift["max_abs"],
        "region_calls": int((control_combined.FDR < ALPHA).sum()),
        "failed_checks": [r["quantity"] for r in control_rows if not r["passed"]]
        + ([] if control_call["passed"] else [control_call["family"]]),
    }
    control["detected"] = bool(control["failed_checks"])

    diagnostic = cs.test_windows(
        py["counts"].loc[py["keep"], SAMPLES],
        DESIGN,
        CONTRAST,
        library_sizes=py["sizes"],
        dispersion=record["common_dispersion"],
        norm_factors=record["norm_factors"],
        method="legacy",
    ).reset_index(drop=True)
    conditional = [
        numeric(f"conditional_{col}", keys, r_windows[col], diagnostic[col], STATISTIC)
        for col in WINDOW_COLUMNS
    ]
    passed = (
        all(r["passed"] for r in rows)
        and all(c["passed"] for c in calls)
        and control["detected"]
    )
    return {
        "rows": rows,
        "calls": calls,
        "control": control,
        "conditional": conditional,
        "passed": passed,
        "record": record,
        "boundary_windows": int((~nonboundary).sum()),
        "regions": int(len(combined)),
        "table": table,
    }


def strict(value):
    """Replace NaN and infinities with null so metrics.json is strict JSON."""
    if isinstance(value, dict):
        return {k: strict(v) for k, v in value.items()}
    if isinstance(value, list | tuple):
        return [strict(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def digest_frame(frame):
    text = frame.to_csv(index=False, float_format="%.17g", lineterminator="\n")
    return hashlib.sha256(text.encode()).hexdigest()


def write(result, py, output):
    output.mkdir(parents=True, exist_ok=True)
    metrics = {
        "protocol": "docs/nfya-protocol.md",
        "passed": result["passed"],
        "environment": {
            "python": platform.python_version(),
            "csawpy": cs.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "pandas": pd.__version__,
        },
        "reference": {
            key: result["record"][key]
            for key in ("R", "packages", "inputs", "outputs", "warnings", "rerun")
        },
        "python": {
            "library_sizes": py["sizes"].astype(int).tolist(),
            "norm_factors": py["factors"].tolist(),
            "common_dispersion": py["dispersion"],
            "retained": int(py["keep"].sum()),
            "regions": result["regions"],
            "boundary_windows": result["boundary_windows"],
            "window_table_sha256": digest_frame(result["table"]),
        },
        "checks": result["rows"],
        "decisions": result["calls"],
        "negative_control": result["control"],
        "conditional_on_r_dispersion": result["conditional"],
    }
    (output / "metrics.json").write_text(
        json.dumps(strict(metrics), indent=2, allow_nan=False) + "\n"
    )
    pd.DataFrame(result["rows"] + result["conditional"]).to_csv(
        output / "discrepancies.csv",
        index=False,
        float_format="%.6g",
        lineterminator="\n",
    )
    pd.DataFrame(
        [
            {k: (" ".join(v) if k == "discordant" else v) for k, v in call.items()}
            for call in result["calls"]
        ]
    ).to_csv(
        output / "decisions.csv", index=False, float_format="%.6g", lineterminator="\n"
    )
    lines = [
        "# NF-YA chr19 comparison",
        "",
        f"Overall: {'PASS' if result['passed'] else 'FAIL'}",
        "",
        "| Quantity | n | Outside | Max abs | Max rel | Budget | Status |",
        "| --- | ---: | ---: | ---: | ---: | --- | --- |",
    ]
    for r in result["rows"] + result["conditional"]:
        status = "pass" if r["passed"] else "FAIL"
        if r["quantity"].startswith("conditional_"):
            status = "diagnostic " + status.lower()
        lines.append(
            f"| {r['quantity']} | {r['n']} | {r['n_outside']} | {r['max_abs']:.3g} "
            f"| {r['max_rel']:.3g} | {r['atol']:g} + {r['rtol']:g} rel | {status} |"
        )
    lines += ["", "| Family | n | R calls | Python calls | Discordant | Status |"]
    lines += ["| --- | ---: | ---: | ---: | --- | --- |"]
    for c in result["calls"]:
        lines.append(
            f"| {c['family']} | {c['n']} | {c['r_calls']} | {c['python_calls']} "
            f"| {' '.join(c['discordant']) or 'none'} | {'pass' if c['passed'] else 'FAIL'} |"
        )
    control = result["control"]
    lines += [
        "",
        f"Negative control: {control['description']}. "
        f"{control['r_regions_split']} R regions holding "
        f"{control['windows_in_split_regions']} windows were split, giving "
        f"{control['regions']} regions and a maximum regional FDR change of "
        f"{control['max_abs_change_region_fdr_per_window']:.3g} per window. "
        f"Detected: {control['detected']} by {', '.join(control['failed_checks'])}.",
    ]
    (output / "summary.md").write_text("\n".join(lines) + "\n")
    return lines


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="BAM directory")
    parser.add_argument("--reference", type=Path, required=True, help="R output")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    py = python_pipeline(args.input)
    result = compare(py, args.reference)
    print("\n".join(write(result, py, args.output)))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
