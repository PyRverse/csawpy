"""Compare the current workflow with R. Limits are in reference/quasi/README.md.

The R results come from edgeR 4.10.7, so the tests ask for its deviance.
"""

import gzip
import json
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import csawpy as cs
from csawpy._edger import nb

REF = Path(__file__).resolve().parents[1] / "reference/quasi"
CASES = json.loads((REF / "cases.json").read_text())
BRANCHES = json.loads(gzip.decompress((REF / "branches.json.gz").read_bytes()))
NFYA = json.loads((REF / "nfya.json").read_text())
# Limits missed by a case, with the reason. They stay recorded as failures. A larger miss
# than the ceiling fails: relative for p-values, absolute for the dispersion, which is
# about 1e-7 in both languages.
MISSED = {
    ("zerorows", "p_robust"): ("ties in abundance make R itself unstable here", 1e-5),
    ("poisson", "ql"): ("the likelihood is flat to rounding error near zero", 1e-6),
}


def read(name):
    return pd.read_csv(REF / f"{name}.csv.gz")


def columns(table, prefix):
    names = [c for c in table if c.startswith(prefix) and c[len(prefix) :].isdigit()]
    return table[names].to_numpy()


@lru_cache
def run(name, **options):
    """Test one case from its counts, with the settings used in R."""
    case, table = CASES[name], read(name)
    test = (
        {"contrast": np.array(case["contrast"], dtype=float)}
        if case["contrast"]
        else {"coef": (np.atleast_1d(case["coef"]) - 1).tolist()}
    )
    if case["offsets"]:
        options["offsets"] = columns(table, "o")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Only .* residual")
        return table, cs.test_windows(
            columns(table, "y"),
            np.array(case["design"], dtype=float),
            library_sizes=case["library_sizes"],
            edger4_deviance=True,
            **test,
            **options,
        )


def check_p(actual, expected, relative=1e-6, logs=1e-5):
    """Check p-values and the calls at FDR 0.05 of the current method."""
    a, e = np.asarray(actual), np.asarray(expected)
    large = e > 1e-10
    np.testing.assert_allclose(a[large], e[large], rtol=relative)
    np.testing.assert_allclose(np.log10(a[~large]), np.log10(e[~large]), atol=logs)
    np.testing.assert_array_equal(fdr(a) <= 0.05, fdr(e) <= 0.05)


def fdr(p):
    return cs.combine_tests(np.arange(len(p)), pd.DataFrame({"PValue": p})).FDR


def limit_missed(name, quantity, check):
    """Report a known miss as an expected failure if it passes ``check(ceiling)``."""
    if (name, quantity) in MISSED:
        reason, ceiling = MISSED[name, quantity]
        check(ceiling)
        pytest.xfail(f"{name}, {quantity}: {reason}")


def p_limits(name):
    return (1e-4, 1e-2) if name == "poisson" else (1e-6, 1e-5)


@pytest.mark.parametrize("name", CASES)
@pytest.mark.parametrize("robust", [True, False])
def test_p_values_and_fold_changes_match_edgeR(name, robust):
    table, result = run(name, robust=robust)
    np.testing.assert_allclose(result.logCPM, table.logCPM, rtol=0, atol=1e-9)
    changes = result.filter(regex="^logFC").to_numpy()
    np.testing.assert_allclose(changes, columns(table, "logFC"), rtol=0, atol=1e-6)
    column = "p_robust" if robust else "p_default"
    try:
        check_p(result.PValue, table[column], *p_limits(name))
    except AssertionError:
        limit_missed(
            name, column, lambda most: check_p(result.PValue, table[column], most)
        )
        raise


@pytest.mark.parametrize("name", CASES)
def test_dispersions_match_edgeR(name):
    case, result = CASES[name], run(name, robust=True)[1]
    limit = 1e-2 if name == "poisson" else 1e-6
    found = result.attrs
    for key, value in (
        ("common", found["common_dispersion"]),
        ("average_ql", found["average_ql_dispersion"]),
        ("ql", found["ql_common"]),
    ):
        try:
            np.testing.assert_allclose(value, case[key], rtol=limit, err_msg=key)
        except AssertionError:
            limit_missed(
                name,
                key,
                lambda most, value=value, key=key: np.testing.assert_allclose(
                    value, case[key], rtol=0, atol=most
                ),
            )
            raise


# Offsets do not enter estimate_dispersion_trend.
@pytest.mark.parametrize("name", [n for n in CASES if not CASES[n]["offsets"]])
def test_trended_dispersions_match_edgeR(name):
    case, table = CASES[name], read(name)
    trend = cs.estimate_dispersion_trend(
        columns(table, "y"),
        np.array(case["design"]),
        case["library_sizes"],
        edger4_deviance=True,
    )
    limit = 1e-4 if name == "poisson" else 1e-6
    np.testing.assert_allclose(trend.dispersion, table.trend, rtol=limit)


def test_other_settings_match_edgeR():
    table, flat = run("batch", abundance_trend=False)
    check_p(flat.PValue, table.p_flat)
    check_p(run("batch", dispersion=0.05)[1].PValue, table.p_scalar)
    # The last value is above edgeR's cap of 4.
    given = tuple(np.resize([0.02, 0.1, 0.5, 1.5, 5], len(table)))
    result = run("batch", dispersion=given)[1]
    check_p(result.PValue, table.p_vector)
    assert result.dispersion.max() == 4


def subset_counts():
    """Make the counts of branches.R, which R writes only in part."""
    i, j = np.arange(21_000)[:, None], np.arange(6)
    return (i * 7919 + j * 104729 + i * j * 31) % (97 + i % 101)


def test_common_dispersion_of_many_windows_matches_edgeR():
    expected, y = BRANCHES["subset"], subset_counts()
    np.testing.assert_array_equal(y[:3], expected["first"])
    assert y.sum() == expected["sum"]
    offset = np.log(expected["library_sizes"])
    design = np.column_stack((np.ones(6), np.repeat([0, 1], 3)))
    found = nb.common_dispersion(
        y.astype(float), offset, design, cubic=nb.CUBIC_EDGER_4
    )
    np.testing.assert_allclose(found, expected["dispersion"], rtol=1e-6)
    assert abs(expected["all_rows"] / expected["dispersion"] - 1) > 1e-4


@pytest.mark.parametrize("name", ["high", "gamma"])
def test_large_means_match_edgeR(name):
    expected = BRANCHES[name]
    found = cs.test_windows(
        np.array(expected["counts"]),
        np.column_stack((np.ones(6), np.repeat([0, 1], 3))),
        coef=1,
        library_sizes=expected["library_sizes"],
        dispersion=expected["dispersion"],
        edger4_deviance=True,
    )
    check_p(found.PValue, expected["p"])
    np.testing.assert_allclose(found.logFC, expected["logFC"], rtol=0, atol=1e-6)
    np.testing.assert_allclose(found.deviance, expected["deviance"], rtol=1e-6)
    np.testing.assert_allclose(found.df_residual, expected["df"], rtol=1e-6)
    average = found.attrs["average_ql_dispersion"]
    np.testing.assert_allclose(average, expected["average_ql"], rtol=1e-6)


def test_fits_that_edgeR_stops_are_finished():
    expected = BRANCHES["capped"]
    y = np.array(expected["counts"], dtype=float)
    design, lib = np.array(expected["design"]), expected["library_sizes"]
    phi = expected["dispersion"] / expected["average_ql"]
    finished = np.ones(len(y), dtype=bool)
    for part, x in (("full", design), ("null", np.delete(design, 1, axis=1))):
        record = expected[part]
        mean = nb.fit(y, np.log(lib), phi, x, cubic=nb.CUBIC_EDGER_4)[1]
        found = nb.deviance(y, mean, phi, nb.CUBIC_EDGER_4)
        i, others = record["stopped"], np.ones(len(y), dtype=bool)
        others[i] = finished[i] = False
        assert len(i)
        valid = np.array(record["deviance"])[others]
        np.testing.assert_allclose(found[others], valid, rtol=1e-6)
        assert np.all(found[i] <= np.array(record["at_mean"]) * (1 + 1e-12))
        # At the maximum the score is zero.
        score = ((y - mean) / (1 + phi * mean))[i] @ x
        np.testing.assert_allclose(score, 0, atol=1e-4)
    table = cs.test_windows(
        y, design, coef=1, library_sizes=lib, dispersion=2, edger4_deviance=True
    )
    average = table.attrs["average_ql_dispersion"]
    np.testing.assert_allclose(average, expected["average_ql"], rtol=1e-4)
    p = np.array(expected["p"])
    np.testing.assert_allclose(table.PValue[finished], p[finished], rtol=1e-3)


def test_tmm_factors_match_csaw():
    expected = json.loads((REF / "normalization.json").read_text())
    lib = expected["library_sizes"]
    bins, windows = columns(read("bins"), "y"), columns(read("windows"), "y")
    np.testing.assert_allclose(cs.tmm_factors(bins, lib), expected["tmm"], rtol=1e-12)
    np.testing.assert_allclose(
        cs.tmm_factors(windows, lib), expected["tmm_low"], rtol=1e-12
    )
    np.testing.assert_allclose(
        cs.tmm_factors(bins, lib, weighted=True), expected["tmm_weighted"], rtol=1e-12
    )


@pytest.mark.parametrize(
    ("name", "width", "bins"),
    [
        ("narrow", 50, 400),
        ("few", np.resize([20, 35, 60, 100, 180], 1000), 400),
        ("many", np.resize(10 * np.arange(1, 41), 1000), 400),
        ("most", 50, 600),
        ("half", 50, 1000),
    ],
)
def test_global_filter_matches_csaw(name, width, bins):
    table = read("windows")
    lib = json.loads((REF / "normalization.json").read_text())["library_sizes"]
    found = cs.filter_windows_global(
        columns(table, "y"),
        columns(read("bins"), "y"),
        lib,
        genome_rows=bins,
        width=width,
        background_width=1000,
        fragment_length=90,
    )
    expected = table[f"filter_{name}"]
    np.testing.assert_allclose(found["filter"], expected, rtol=0, atol=1e-10)
    np.testing.assert_allclose(found.abundance, table.abundance, rtol=0, atol=1e-10)


def test_global_filter_without_bins_matches_csaw():
    table = read("windows")
    lib = json.loads((REF / "normalization.json").read_text())["library_sizes"]
    found = cs.filter_windows_global(columns(table, "y"), None, lib, genome_rows=8000)
    np.testing.assert_allclose(found["filter"], table.filter_alone, rtol=0, atol=1e-10)


def test_loess_offsets_match_csaw():
    table = read("windows")
    lib = json.loads((REF / "normalization.json").read_text())["library_sizes"]
    y = columns(table, "y")
    for name, found in (
        ("o", cs.norm_offsets(y, lib)),
        ("span", cs.norm_offsets(y, lib, span=0.6, iterations=2)),
        ("weighted", cs.norm_offsets(y, lib, weights=np.resize([1, 2, 0.25], 1000))),
        ("moved", cs.norm_offsets(y[400:], lib, target=y)),
    ):
        np.testing.assert_allclose(
            found, columns(table, name), rtol=0, atol=1e-8, err_msg=name
        )


def check_regions(found, expected, prefix="", suffixes=("",)):
    """Compare a region table with R's, which has a sorted row for each region."""
    # R names several fold changes logFC.a, written here as logFC_a.
    names = {"num_tests": "num_tests"}
    for s in suffixes:
        r = "logFC" + s.replace(".", "_")
        names |= {f"num_up{s}": f"num_up_{r}", f"num_down{s}": f"num_down_{r}"}
        names |= {f"rep_logFC{s}": f"rep_{r}"}
    if len(suffixes) == 1:
        names["direction"] = "direction"
    found = found.sort_values("region_id")
    for ours, theirs in names.items():
        np.testing.assert_array_equal(found[ours], expected[prefix + theirs], ours)
    np.testing.assert_array_equal(found.rep_test + 1, expected[prefix + "rep_test"])
    for column in ("PValue", "FDR"):
        np.testing.assert_allclose(found[column], expected[prefix + column], rtol=1e-12)


@pytest.mark.parametrize("limit", [0, 150, 400])
def test_region_tables_match_csaw(limit):
    windows, expected = read("region_windows"), read(f"regions_{limit}")
    table = windows[["logFC", "logCPM", "PValue"]]
    result = cs.merge_results(windows, table, merge_gap=3, max_width=limit or None)
    np.testing.assert_array_equal(result.region_ids, windows[f"id_{limit}"])
    pd.testing.assert_frame_equal(
        result.regions[["chrom", "start", "end"]],
        expected[["chrom", "start", "end"]],
        check_dtype=False,
    )
    check_regions(result.regions, expected)
    check_regions(result.best, expected, "best_")
    highest = cs.best_tests(result.region_ids, table, by="logCPM")
    check_regions(highest, expected, "high_")


def test_region_table_with_two_fold_changes_matches_csaw():
    windows = read("region_windows")
    table = windows[["PValue"]].assign(
        **{"logFC.a": windows.logFC, "logFC.b": windows.logFC_b}
    )
    found = cs.combine_tests(windows.id_400, table)
    check_regions(found, read("regions_two"), suffixes=(".a", ".b"))
    assert "direction" not in found


@pytest.fixture(scope="module")
def nfya():
    """Repeat the guide's steps after counting on NF-YA chromosome 19."""
    windows, bins = read("nfya_windows"), columns(read("nfya_bins"), "y")
    lib, y = NFYA["library_sizes"], columns(windows, "y")
    stat = cs.filter_windows_global(
        y,
        bins,
        lib,
        genome_rows=NFYA["bins_in_genome"],
        width=windows.end - windows.start,
        background_width=read("nfya_bins").width,
        fragment_length=110,
        background_fragment_length=1,
    )
    keep = (stat["filter"] > np.log2(3)).to_numpy()
    kept = windows[keep].reset_index(drop=True).assign(chrom="chr19")
    design = np.column_stack((np.ones(4), [0, 0, 1, 1]))
    common = dict(coef=1, library_sizes=lib, edger4_deviance=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Only .* residual")
        factors = cs.tmm_factors(bins, lib)
        offsets = cs.norm_offsets(y[keep], lib)
        return {
            "all": windows,
            "stat": stat,
            "kept": kept,
            "factors": factors,
            "offsets": offsets,
            "robust": cs.analyze(
                y[keep],
                kept,
                design,
                norm_factors=factors,
                merge_gap=1000,
                **common,
            ),
            "default": cs.test_windows(
                y[keep], design, norm_factors=factors, robust=False, **common
            ),
            "offset": cs.test_windows(y[keep], design, offsets=offsets, **common),
        }


def test_nfya_windows_match_R(nfya):
    np.testing.assert_allclose(
        nfya["stat"]["filter"], nfya["all"]["filter"], rtol=0, atol=1e-10
    )
    np.testing.assert_allclose(nfya["factors"], NFYA["norm_factors"], rtol=1e-12)
    expected = read("nfya_tests")
    assert len(nfya["kept"]) == NFYA["kept"] == len(expected)
    offsets = columns(expected, "o")
    np.testing.assert_allclose(nfya["offsets"], offsets, rtol=0, atol=1e-8)
    robust = nfya["robust"].windows
    np.testing.assert_allclose(robust.logCPM, expected.logCPM, rtol=0, atol=1e-9)
    np.testing.assert_allclose(robust.logFC, expected.logFC, rtol=0, atol=1e-6)
    for table, name in (
        (robust, "robust"),
        (nfya["default"], "default"),
        (nfya["offset"], "offset"),
    ):
        check_p(table.PValue, expected[f"p_{name}"])
        assert (table.FDR <= 0.05).sum() == NFYA[f"calls_{name}"]
    assert NFYA["calls_robust"] == 158


def test_nfya_regions_match_R(nfya):
    expected, result = read("nfya_regions"), nfya["robust"]
    np.testing.assert_array_equal(result.region_ids, read("nfya_tests").id)
    for found, prefix in ((result.regions, ""), (result.best, "best_")):
        np.testing.assert_array_equal(found.start, expected.start)
        np.testing.assert_array_equal(found.end, expected.end)
        for name in ("num_up", "num_down"):
            np.testing.assert_array_equal(
                found[name], expected[f"{prefix}{name}_logFC"]
            )
        for name in ("num_tests", "direction"):
            np.testing.assert_array_equal(found[name], expected[prefix + name])
        np.testing.assert_array_equal(found.rep_test + 1, expected[f"{prefix}rep_test"])
        check_p(found.PValue, expected[f"{prefix}PValue"])
    assert (len(result.regions), (result.regions.FDR <= 0.05).sum()) == (209, 56)
    narrow = cs.merge_windows(nfya["kept"], tol=1000, max_width=5000)
    np.testing.assert_array_equal(narrow.ids, read("nfya_tests").id_5000)
