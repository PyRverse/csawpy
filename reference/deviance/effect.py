"""Measure what the constant in edgeR 4.10.7's deviance does to csawpy's results.

Usage: python reference/deviance/effect.py SOURCE OUTPUT.csv [GENOME_DIR ...]

SOURCE is grid, quasi, null or genome. Tests every data set with three deviances and
writes one row for each data set and deviance, compared with the exact formula.
GENOME_DIR is an R_DIR of reference/genome. See README.md.
"""

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import csawpy as cs
from csawpy._edger import nb

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "quasi"), str(ROOT / "null")]
MEANS, DISPERSIONS = (30, 300, 3_000, 30_000), (0, 1e-5, 5e-5, 1e-3, 0.05)
COVARIATE = [0.1, 0.9, -0.4, 1.3, 0.2, -1.1, 0.6, 0.5]


def series(factor):
    """Return edgeR's deviance with this factor in the last term of the series."""

    def unit_deviance(y, mean, dispersion, *_, **__):
        out = ORIGINAL(y, mean, dispersion)
        phi = nb._dispersions(dispersion, y.shape)
        small = phi < 1e-4
        if small.any():
            a, m, f = y[small] + 1e-8, mean[small] + 1e-8, phi[small]
            r = a - m
            last = 0.5 * r * r * f * (1 + f * (factor * r - a))
            with np.errstate(all="ignore"):
                out[small] = np.maximum(2 * (a * np.log(a / m) - r - last), 0)
        return out

    return unit_deviance


def exact(y, mean, dispersion, *_, **__):
    """Return the deviance without a series or cancellation."""
    y, mean = y + 1e-8, mean + 1e-8
    f = nb._dispersions(dispersion, y.shape)
    with np.errstate(all="ignore"):
        u = f * (mean - y) / (1 + f * y)
        ratio = np.where(np.abs(u) > 1e-300, np.log1p(u) / u, 1)
        out = 2 * (y * np.log(y / mean) + (mean - y) * ratio)
    return np.maximum(out, 0)


ORIGINAL = nb.unit_deviance
FORMS = {"exact": exact, "edgeR 4.10.7": series(0.0), "corrected": series(2 / 3)}


def grid():
    """Make the simulated data sets."""
    for a, mean in enumerate(MEANS):
        for b, dispersion in enumerate(DISPERSIONS):
            for design in ("groups", "covariate"):
                n = 3 if design == "groups" else 4
                rng = np.random.default_rng([20261223, a, b, n])
                scale = rng.uniform(0.5, 2, 2 * n)
                mu = np.outer(rng.exponential(mean, 1000), scale)
                mu[:100, n:] *= 2
                if dispersion:
                    mu *= rng.gamma(1 / dispersion, dispersion, mu.shape)
                x = np.column_stack((np.ones(2 * n), np.repeat([0, 1], n)))
                if design == "covariate":
                    x = np.column_stack((x, COVARIATE))
                name = f"grid {design} {mean} {dispersion:g}"
                yield name, rng.poisson(mu), x, 1e6 * scale, {"coef": 1}


def quasi_cases():
    from compare import columns, read

    for name, case in json.loads((ROOT / "quasi/cases.json").read_text()).items():
        table = read(name)
        if case["contrast"]:
            options = {"contrast": np.array(case["contrast"], dtype=float)}
        else:
            options = {"coef": (np.atleast_1d(case["coef"]) - 1).tolist()}
        if case["offsets"]:
            options["offsets"] = columns(table, "o")
        design = np.array(case["design"], dtype=float)
        yield (
            f"quasi {name}",
            columns(table, "y"),
            design,
            case["library_sizes"],
            options,
        )
    record = json.loads((ROOT / "quasi/nfya.json").read_text())
    windows = read("nfya_windows")
    y = columns(windows, "y")[(windows["filter"] > np.log2(3)).to_numpy()]
    x = np.column_stack((np.ones(4), [0, 0, 1, 1]))
    options = {"coef": 1, "norm_factors": record["norm_factors"]}
    yield "quasi NF-YA", y, x, record["library_sizes"], options


def null_cases():
    from simulate import SCENARIOS, layout_tables, simulate, tables

    for scenario in SCENARIOS:
        for n in (2, 3, 5):
            for number in range(50):
                if scenario == "layout":
                    y, _, totals = layout_tables(n, number)
                    factors = np.ones(2 * n)
                else:
                    y, _, bins, totals = tables(*simulate(scenario, n, number))
                    factors = cs.tmm_factors(bins, totals)
                x = np.column_stack((np.ones(2 * n), np.repeat([0, 1], n)))
                options = {"coef": 1, "norm_factors": factors}
                name = f"null {scenario} {n} {number}"
                yield name, y.to_numpy(), x, totals.to_numpy(), options


def far_fits(y, mean, dispersion, design):
    """Say which fits end over one standard error of the score from the maximum."""
    with np.errstate(all="ignore"):
        variance = 1 + mean * dispersion
        score = np.abs(((y - mean) / variance) @ design)
        information = (mean / variance) @ design**2
        return ~(score <= np.sqrt(information)).all(axis=1) & (y.sum(axis=1) > 0)


def test(y, design, library_sizes, options):
    fits = []
    fit = nb.fit

    def recorded(y, offset, dispersion, design, *args, **kwargs):
        out = fit(y, offset, dispersion, design, *args, **kwargs)
        if kwargs.get("finish", True):
            phi = nb._dispersions(dispersion, y.shape)
            fits.append(int(far_fits(y, out[1], phi, design).sum()))
        return out

    nb.fit = recorded
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            table = cs.test_windows(y, design, library_sizes=library_sizes, **options)
    finally:
        nb.fit = fit
    return table, sum(fits)


def rows(name, *data):
    found = {}
    for form, function in FORMS.items():
        nb.unit_deviance = function
        try:
            found[form] = test(*data)
        except (ValueError, RuntimeError, ArithmeticError) as error:
            yield {"data": name, "deviance": form, "error": str(error)}
    if "exact" not in found:
        return
    standard = found["exact"][0]
    p = standard.PValue.to_numpy()
    for form, (table, far) in found.items():
        q = table.PValue.to_numpy()
        large = (p > 1e-10) | (q > 1e-10)
        with np.errstate(divide="ignore"):
            change = np.abs(q[large] / p[large] - 1)
        logs = table.filter(regex="^logFC") - standard.filter(regex="^logFC")
        yield {
            "data": name,
            "deviance": form,
            "windows": len(p),
            "dispersion": table.dispersion.iloc[0],
            "average_ql": table.attrs["average_ql_dispersion"],
            "calls": int((table.FDR <= 0.05).sum()),
            "calls_changed": int(((table.FDR <= 0.05) != (standard.FDR <= 0.05)).sum()),
            "p_changed_1_percent": int((change > 0.01).sum()),
            "largest_p_change": change.max(initial=0),
            "largest_logFC_change": np.abs(logs.to_numpy()).max(),
            "far_fits": far,
            "error": "",
        }


def genome_cases(folders):
    datasets = json.loads((ROOT / "genome/datasets.json").read_text())
    for folder in map(Path, folders):
        name = folder.name.split("-")[0]
        case = datasets[name]
        columns = len(case["files"])
        kept = np.fromfile(folder / "kept", "<i4")
        y = np.fromfile(folder / "windows.counts", "<i4").reshape(columns, -1).T[kept]
        scaling = np.fromfile(folder / "scaling", "<f8")
        options = {"contrast": case["contrast"]}
        if case["normalize"] == "tmm":
            options["norm_factors"] = scaling
        else:
            options["offsets"] = scaling.reshape(columns, -1).T
        x = np.column_stack(list(case["design"].values()))
        yield f"genome {name}", y, x, np.fromfile(folder / "totals", "<i4"), options


def main(source, output, *folders):
    cases = {"grid": grid, "quasi": quasi_cases, "null": null_cases}
    found = genome_cases(folders) if source == "genome" else cases[source]()
    result = []
    for name, *data in found:
        result += rows(name, *data)
        pd.DataFrame(result).to_csv(output, index=False, float_format="%.4g")


if __name__ == "__main__":
    main(*sys.argv[1:])
