"""Simulate studies without any true difference and count the false calls.

Usage: python reference/null/simulate.py SCENARIO SAMPLES FIRST LAST OUT.csv [SAVE_DIR]

SAMPLES is the number of samples in each group. Data sets FIRST to LAST - 1 are made and
tested, and one line for each and each method is added to OUT.csv. SAVE_DIR gets the
counts for test.R and the p-values for compare.py. See README.md.
"""

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import csawpy as cs

SCENARIOS = {
    "varying": {"sites": 80, "prior_df": 20, "methods": ["ql", "legacy"]},
    "constant": {"sites": 80, "prior_df": np.inf, "methods": ["ql"]},
    "large": {"sites": 2000, "prior_df": 20, "methods": ["ql"]},
    "rough": {"sites": 80, "prior_df": 10, "methods": ["ql", "legacy"]},
    "layout": {"sites": 200, "prior_df": 10, "methods": ["ql", "legacy"]},
}
SPACE, BIN = 50_000, 10_000  # bases for each site, and bin width
FRAGMENT = 110
DISPERSION = 0.07
BACKGROUND = 20  # fragments for each bin and sample


def simulate(scenario, n, number):
    """Return fragments of 2 n samples that all come from the same distribution."""
    settings = SCENARIOS[scenario]
    code = list(SCENARIOS).index(scenario)
    rng = np.random.default_rng([20261223, code, n, number])
    sites = settings["sites"]
    size = sites * SPACE
    centre = np.arange(sites) * SPACE + rng.integers(5_000, SPACE - 5_000, sites)
    spread = rng.uniform(60, 200, sites)
    mean = 30 * np.exp(rng.normal(0, 0.7, sites))
    phi = np.full(sites, DISPERSION)
    if scenario == "rough":
        phi = 0.04 + 0.5 / mean
    if np.isfinite(settings["prior_df"]):
        phi *= settings["prior_df"] / rng.chisquare(settings["prior_df"], sites)
    fragments = {}
    for group in "ab":
        for i in range(n):
            depth = rng.uniform(0.7, 1.4)
            # One random level for the whole site, so its windows vary together.
            level = depth * mean * rng.gamma(1 / phi, phi)
            of = np.repeat(np.arange(sites), rng.poisson(level))
            bound = rng.normal(centre[of], spread[of]).astype(np.int64)
            noise = rng.integers(0, size, rng.poisson(depth * BACKGROUND * size / BIN))
            start = np.clip(np.concatenate((bound, noise)), 0, size - FRAGMENT)
            fragments[f"{group}{i + 1}"] = np.sort(start)
    return fragments, size


def tables(fragments, size):
    """Count fragments in windows and, by their first base, in bins."""
    windows = cs.sliding_windows({"chr1": size}, width=150, spacing=50)
    frames = {
        name: pd.DataFrame({"chrom": "chr1", "start": s, "end": s + FRAGMENT})
        for name, s in fragments.items()
    }
    counts = cs.count_windows(windows, frames)
    bins = pd.DataFrame(
        {k: np.bincount(s // BIN, minlength=size // BIN) for k, s in fragments.items()}
    )
    totals = pd.Series({name: len(s) for name, s in fragments.items()})
    stat = cs.filter_windows_global(
        counts,
        bins,
        totals,
        genome_rows=len(bins),
        width=150,
        background_width=BIN,
        fragment_length=FRAGMENT,
        background_fragment_length=1,
    )
    keep = (stat["filter"] > np.log2(3)).to_numpy()
    return counts[keep], windows[keep], bins, totals


def layout_tables(n, number):
    """Return counts drawn directly for four windows at each site. See README.md."""
    rng = np.random.default_rng([20261223, list(SCENARIOS).index("layout"), n, number])
    sites = SCENARIOS["layout"]["sites"]
    mean = 20 * np.exp(rng.normal(0, 0.8, sites))
    phi = (0.04 + 0.5 / mean) * 10 / rng.chisquare(10, sites)
    depth = rng.permutation(np.linspace(0.8, 1.2, 2 * n))
    level = rng.gamma(1 / phi, phi, (2 * n, sites)).T[:, None]
    # Five pieces of a site. A window has two of them and shares one with the next.
    piece = rng.gamma(50, 1 / 50, (sites, 5, 2 * n))
    pieces = rng.poisson(mean[:, None, None] / 2 * depth * level * piece)
    names = [f"{group}{i + 1}" for group in "ab" for i in range(n)]
    counts = pieces[:, :4] + pieces[:, 1:]
    counts = pd.DataFrame(counts.reshape(-1, 2 * n), columns=names)
    start = np.add.outer(np.arange(sites) * SPACE, np.arange(4) * 75).ravel()
    windows = pd.DataFrame({"chrom": "chr1", "start": start, "end": start + 150})
    return counts, windows, pd.Series((1e6 * depth).astype(int), index=names)


def summary(p):
    fdr = np.asarray(
        cs.combine_tests(np.arange(len(p)), pd.DataFrame({"PValue": p})).FDR
    )
    return {
        "tests": len(p),
        "calls": int((fdr <= 0.05).sum()),
        "p05": float((p <= 0.05).mean()),
        "p001": float((p <= 0.001).mean()),
    }


def main():
    scenario, n, first, last = sys.argv[1], *map(int, sys.argv[2:5])
    out = Path(sys.argv[5])
    save = Path(sys.argv[6]) if len(sys.argv) > 6 else None
    for number in range(first, last):
        if scenario == "layout":
            counts, windows, totals = layout_tables(n, number)
            factors = pd.Series(1.0, index=totals.index)
        else:
            counts, windows, bins, totals = tables(*simulate(scenario, n, number))
            factors = pd.Series(cs.tmm_factors(bins, totals), index=totals.index)
        design = pd.DataFrame({"all": 1, "b": [0] * n + [1] * n}, index=totals.index)
        rows = []
        for method in SCENARIOS[scenario]["methods"]:
            row = {
                "scenario": scenario,
                "samples": n,
                "number": number,
                "method": method,
            }
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    result = cs.analyze(
                        counts,
                        windows,
                        design,
                        coef="b",
                        library_sizes=totals,
                        norm_factors=factors,
                        merge_gap=100,
                        max_width=5_000,
                        method=method,
                        edger4_deviance=method == "ql",
                    )
            except (ValueError, RuntimeError, ArithmeticError) as error:
                rows.append(row | {"error": f"{type(error).__name__}: {error}"})
                continue
            row["error"] = ""
            row["dispersion"] = float(result.windows.dispersion.iloc[0])
            for level, table in (
                ("window", result.windows),
                ("region", result.regions),
            ):
                values = summary(table.PValue.to_numpy())
                row |= {f"{level}_{key}": value for key, value in values.items()}
            rows.append(row)
            if save:
                stem = save / f"{scenario}-{n}-{number}"
                p = np.concatenate((result.windows.PValue, result.regions.PValue))
                p.tofile(f"{stem}.{method}.python")
        if save:
            table = windows.reset_index(drop=True).join(counts.reset_index(drop=True))
            table.to_csv(f"{stem}.windows.csv", index=False)
            if scenario != "layout":  # It has no bins, and all its factors are 1.
                bins.to_csv(f"{stem}.bins.csv", index=False)
            Path(f"{stem}.json").write_text(json.dumps(totals.tolist()))
        pd.DataFrame(rows).to_csv(out, mode="a", header=not out.exists(), index=False)


if __name__ == "__main__":
    main()
