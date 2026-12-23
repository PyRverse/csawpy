"""Options, labels and errors of the current workflow. test_quasi compares it with R."""

import ast
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from test_vectorized_intervals import slow_merge

import csawpy as cs
from csawpy._edger import nb

DESIGN = np.column_stack((np.ones(6), np.repeat([0, 1], 3), [0, 1, 0, 1, 0, 1]))
SAMPLES = [f"s{i}" for i in range(6)]
SIZES = np.array([1.0, 1.2, 0.8, 1.1, 0.9, 1.3]) * 1e6


@pytest.fixture(scope="module")
def inputs():
    rng = np.random.default_rng(1)
    mean = rng.gamma(2, 20, (80, 1)) * SIZES / 1e6
    counts = rng.negative_binomial(10, 10 / (10 + mean))
    index = [f"w{i}" for i in range(80)]
    return {
        "counts": pd.DataFrame(counts, index, SAMPLES),
        "design": pd.DataFrame(DESIGN, SAMPLES, ["base", "group", "batch"]),
        "library_sizes": pd.Series(SIZES, SAMPLES),
    }


def intervals(index):
    start = np.arange(len(index)) * 100
    return pd.DataFrame({"chrom": "chr1", "start": start, "end": start + 150}, index)


def test_coefficients_by_name_position_and_contrast_agree(inputs):
    expected = cs.test_windows(**inputs, coef="group")
    for options in ({"coef": 1}, {"coef": ["group"]}, {"contrast": [0, 1, 0]}):
        found = cs.test_windows(**inputs, **options)
        np.testing.assert_allclose(found, expected, rtol=1e-6)
    assert list(expected.columns[:5]) == ["logFC", "logCPM", "F", "PValue", "FDR"]


def test_joint_test_names_each_fold_change(inputs):
    joint = cs.test_windows(**inputs, coef=["group", "batch"])
    contrast = pd.DataFrame(
        {"group": [0, 1, 0], "batch": [0, 0, 1]}, ["base", "group", "batch"]
    )
    # Rows are matched to the design by name.
    other = cs.test_windows(**inputs, contrast=contrast.iloc[::-1])
    np.testing.assert_allclose(other, joint, rtol=1e-6)
    assert list(joint.columns[:2]) == ["logFC.group", "logFC.batch"]
    assert joint.attrs["df_test"] == 2
    single = cs.test_windows(**inputs, coef="group")
    np.testing.assert_allclose(joint["logFC.group"], single.logFC, rtol=1e-12)


def test_legacy_method_takes_a_coefficient(inputs):
    options = {"method": "legacy", "dispersion": 0.1}
    by_name = cs.test_windows(**inputs, coef="group", **options)
    by_contrast = cs.test_windows(**inputs, contrast=[0, 1, 0], **options)
    pd.testing.assert_frame_equal(by_name, by_contrast)
    assert "logCPM" not in by_name


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({}, "contrast or coef"),
        ({"coef": 1, "contrast": [0, 1, 0]}, "contrast or coef"),
        ({"coef": 3}, "not a coefficient"),
        ({"coef": -1}, "not a coefficient"),
        ({"coef": "missing"}, "not a coefficient"),
        ({"coef": True}, "names or zero-based"),
        ({"coef": []}, "one or more"),
        ({"coef": ["group", 1]}, "one or more"),
        ({"contrast": np.ones((3, 2))}, "independent"),
        ({"contrast": np.ones((2, 1))}, "contrast"),
        ({"coef": 1, "method": "v4"}, "method"),
        ({"coef": 1, "poisson_bound": True}, "poisson_bound"),
        ({"coef": 1, "method": "legacy", "robust": True}, "legacy"),
        ({"coef": 1, "method": "legacy", "offsets": np.zeros((80, 6))}, "legacy"),
        ({"coef": [1, 2], "method": "legacy", "dispersion": 0.1}, "one contrast"),
        ({"coef": 1, "offsets": np.zeros((80, 5))}, "shape of counts"),
        ({"coef": 1, "offsets": np.full((80, 6), np.nan)}, "finite"),
        ({"coef": 1, "dispersion": -1}, "nonnegative"),
    ],
)
def test_wrong_options_raise(inputs, options, message):
    with pytest.raises(ValueError, match=message):
        cs.test_windows(**inputs, **options)


def test_offsets_replace_factors(inputs):
    lib = np.log(SIZES)
    factors = np.exp(np.linspace(-0.1, 0.1, 6))
    by_factor = cs.test_windows(
        **inputs, coef="group", norm_factors=pd.Series(factors, SAMPLES)
    )
    offsets = pd.DataFrame(
        np.tile(lib + np.log(factors), (80, 1)), inputs["counts"].index, SAMPLES
    )
    expected = cs.test_windows(**inputs, coef="group", offsets=offsets)
    # A constant added to a row does not matter, and labels are matched on both sides.
    shifted = offsets.add(np.linspace(-5, 5, 80), axis=0).iloc[::-1, ::-1]
    found = cs.test_windows(**inputs, coef="group", offsets=shifted)
    np.testing.assert_allclose(found.PValue, expected.PValue, rtol=1e-6)
    # Factors also enter the abundance, so the two routes agree only closely.
    np.testing.assert_allclose(expected.logFC, by_factor.logFC, atol=1e-3)
    with pytest.raises(ValueError, match="either offsets or norm_factors"):
        cs.test_windows(**inputs, coef=1, offsets=offsets, norm_factors=factors)
    with pytest.raises(ValueError, match="offsets and counts have different"):
        cs.test_windows(**inputs, coef=1, offsets=offsets.rename({"w0": "x"}))


def test_offset_columns_are_compared_with_other_labels(inputs):
    y = inputs["counts"].to_numpy()
    labelled = {"design": inputs["design"], "library_sizes": inputs["library_sizes"]}
    offsets = pd.DataFrame(np.log(SIZES) + np.zeros((80, 6)), columns=SAMPLES)
    options = {"coef": "group", "dispersion": 0.1}
    cs.test_windows(y, **labelled, offsets=offsets, **options)
    with pytest.raises(ValueError, match="offsets list the same sample names"):
        cs.test_windows(y, **labelled, offsets=offsets.iloc[:, ::-1], **options)
    with pytest.raises(ValueError, match="different sample names"):
        cs.test_windows(y, **labelled, offsets=offsets.add_prefix("x"), **options)
    options["dispersion"] = pd.Series(0.1, range(80, 0, -1))
    with pytest.raises(ValueError, match="different window labels"):
        cs.test_windows(y, **labelled, offsets=offsets, **options)


def test_repeated_names_raise(inputs):
    y, design = inputs["counts"], inputs["design"].set_axis(["i", "x", "x"], axis=1)
    options = {"library_sizes": inputs["library_sizes"], "dispersion": 0.1}
    for coef in ("x", [1, 2]):
        with pytest.raises(ValueError, match="several coefficients"):
            cs.test_windows(y, design, coef=coef, **options)
    contrast = pd.DataFrame(
        [[0, 0], [1, 0], [0, 1]], inputs["design"].columns, ["d", "d"]
    )
    with pytest.raises(ValueError, match="duplicate column names"):
        cs.test_windows(y, inputs["design"], contrast, **options)


@pytest.mark.parametrize(
    ("coefficients", "spread", "phi"), [(1, 3, 0.1), (2, 0.5, 2.0)]
)
def test_dispersed_fits_reach_the_maximum(coefficients, spread, phi):
    """Scoring alone leaves some of these fits short, for one mean and for a slope."""
    rng = np.random.default_rng(3)
    mean = rng.exponential(500, (2000, 1))
    y = rng.negative_binomial(1 / phi, 1 / (1 + phi * mean), (2000, 6))
    y = y[y.any(axis=1)].astype(float)
    offset = rng.normal(0, spread, y.shape)
    x = np.column_stack((np.ones(6), [0.1, 0.5, -0.3, 0.7, 0.2, -0.9]))
    x = x[:, :coefficients]
    mean = nb.fit(y, offset, phi, x)[1]
    score = ((y - mean) / (1 + phi * mean)) @ x
    np.testing.assert_allclose(score, 0, atol=2e-3)


def test_fits_that_cannot_be_finished_raise(monkeypatch):
    y, x = np.array([[1.0, 5, 9]]), np.array([[1.0, 0], [1, 1], [1, 3]])
    monkeypatch.setattr(nb, "_solve_damped", lambda a, score, damping: score * np.nan)
    with pytest.raises(RuntimeError, match="failed to converge for 1 windows"):
        nb._finish(y, np.zeros((1, 3)), np.ones((1, 3)), x, np.zeros((1, 2)))


def test_few_replicates_warn_and_more_do_not(inputs):
    counts, lib = inputs["counts"].iloc[:, :4], inputs["library_sizes"][:4]
    design = pd.DataFrame(DESIGN[[0, 1, 3, 4], :2], SAMPLES[:4])
    for method in ("ql", "legacy"):
        with pytest.warns(
            UserWarning, match="Only 2 residual degrees.*4 to 12 percent"
        ):
            cs.test_windows(
                counts,
                design,
                coef=1,
                library_sizes=lib,
                method=method,
                dispersion=0.1,
            )
    # The warning names the line of the user.
    options = {"coef": 1, "library_sizes": lib, "dispersion": 0.1}
    with pytest.warns(UserWarning, match="Only 2") as caught:
        cs.test_windows(counts, design, **options)
        cs.analyze(counts, intervals(counts.index), design, **options)
    assert [Path(w.filename).name for w in caught] == [Path(__file__).name] * 2
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cs.test_windows(**inputs, coef=1)


def test_trended_dispersion_can_be_used_for_the_test(inputs):
    trend = cs.estimate_dispersion_trend(**inputs)
    assert trend.index.equals(inputs["counts"].index)
    result = cs.test_windows(**inputs, coef=1, dispersion=trend.dispersion)
    np.testing.assert_array_equal(result.dispersion, trend.dispersion)


def test_windows_without_enough_counts():
    zeros = np.zeros((10, 6), dtype=int)
    with pytest.raises(ValueError, match="at least 5 counts"):
        cs.test_windows(zeros, DESIGN, coef=1, library_sizes=SIZES)


def test_empty_windows_get_p_one(inputs):
    counts = inputs["counts"].to_numpy().copy()
    counts[3] = 0
    result = cs.test_windows(counts, DESIGN, coef=1, library_sizes=SIZES)
    assert result.PValue[3] == 1
    assert np.isfinite(result).all().all()


def test_filter_labels_and_errors(inputs):
    counts, lib = inputs["counts"], inputs["library_sizes"]
    options = {
        "genome_rows": 80,
        "width": 150,
        "background_width": 1000,
        "fragment_length": 100,
    }
    expected = cs.filter_windows_global(counts, counts * 3, lib, **options)
    found = cs.filter_windows_global(
        counts, (counts * 3).iloc[:, ::-1], lib[::-1], **options
    )
    pd.testing.assert_frame_equal(found, expected)
    assert found.index.equals(counts.index)
    widths = pd.Series(np.arange(80) + 100, counts.index)
    options_by_row = options | {"width": widths, "background_width": widths * 10}
    expected = cs.filter_windows_global(counts, counts * 3, lib, **options_by_row)
    options_by_row = {
        name: value[::-1] if name.endswith("width") else value
        for name, value in options_by_row.items()
    }
    found = cs.filter_windows_global(counts, counts * 3, lib, **options_by_row)
    pd.testing.assert_frame_equal(found, expected)
    for name in ("width", "background_width"):
        wrong = options | {name: widths.add_prefix("z")}
        with pytest.raises(ValueError, match=f"^{name} and .* different row labels"):
            cs.filter_windows_global(counts, counts, lib, **wrong)
    with pytest.raises(ValueError, match="background and counts have different"):
        cs.filter_windows_global(
            counts, counts.set_axis(range(6), axis=1), lib, **options
        )
    with pytest.raises(ValueError, match="different order"):
        cs.filter_windows_global(
            counts.to_numpy(), counts.iloc[:, ::-1], lib, **options
        )
    with pytest.raises(ValueError, match="same samples"):
        cs.filter_windows_global(counts.to_numpy(), np.ones((5, 2)), SIZES, **options)
    for name in ("width", "background_width", "fragment_length"):
        with pytest.raises(ValueError, match="are needed"):
            cs.filter_windows_global(counts, counts, lib, **options | {name: None})
    for wrong in (
        {"genome_rows": 0},
        {"width": 0},
        {"fragment_length": 0},
        {"prior_count": 0},
        {"grid_points": 1},
    ):
        with pytest.raises(ValueError):
            cs.filter_windows_global(counts, counts, lib, **options | wrong)


def test_offset_labels_and_errors(inputs):
    counts, lib = inputs["counts"], inputs["library_sizes"]
    offsets = cs.norm_offsets(counts, lib)
    assert offsets.index.equals(counts.index)
    assert offsets.columns.equals(counts.columns)
    np.testing.assert_allclose(offsets.mean(axis=1), np.log(SIZES).mean())
    np.testing.assert_allclose(
        cs.norm_offsets(counts, lib, target=counts.iloc[:7, ::-1]),
        offsets.iloc[:7],
        atol=1e-12,
    )
    with pytest.raises(ValueError, match="different order"):
        cs.norm_offsets(counts.to_numpy(), lib, target=counts.iloc[:, ::-1])
    for wrong in ({"span": 0}, {"iterations": 0}, {"weights": np.zeros(80)}):
        with pytest.raises(ValueError):
            cs.norm_offsets(counts, lib, **wrong)


def random_windows(rng, n):
    start = rng.integers(0, 3000, n)
    return pd.DataFrame(
        {
            "chrom": rng.choice(["b", "a", "c"], n),
            "start": start,
            "end": start + rng.choice([1, 20, 150, 900], n),
        }
    )


def test_merging_equals_a_loop():
    rng = np.random.default_rng(2)
    for tol in (-10, 0, 5, 60):
        for n in (1, 2, 30, 120):
            windows = random_windows(rng, n)
            found, (ids, regions) = (
                cs.merge_windows(windows, tol),
                slow_merge(windows, tol),
            )
            np.testing.assert_array_equal(found.ids, ids)
            pd.testing.assert_frame_equal(found.regions, regions)


def test_maximum_width_splits_regions_in_equal_parts():
    windows = pd.DataFrame(
        {
            "chrom": "chr1",
            "start": np.arange(10) * 100,
            "end": np.arange(10) * 100 + 100,
        }
    )
    assert cs.merge_windows(windows, 0, max_width=1000).ids.max() == 1
    split = cs.merge_windows(windows, 0, max_width=400)
    np.testing.assert_array_equal(np.bincount(split.ids)[1:], [3, 4, 3])
    # One wide window is never split.
    assert len(cs.merge_windows(windows[:1], 0, max_width=10).regions) == 1
    for wrong in (0, 1.5, True, np.inf):
        with pytest.raises(ValueError, match="max_width"):
            cs.merge_windows(windows, 0, max_width=wrong)


def test_region_summary_by_hand():
    table = pd.DataFrame(
        {
            "logFC": [1, -1, 2, 0, -3],
            "logCPM": [1, 5, 5, 2, 9],
            "PValue": [0.01, 0.02, 0.9, 0.5, 0.04],
        }
    )
    ids = ["x", "x", "x", "y", "z"]
    regions = cs.combine_tests(ids, table)
    assert regions.region_id.tolist() == ["x", "y", "z"]
    np.testing.assert_allclose(regions.PValue, [0.03, 0.5, 0.04])
    assert regions.num_up.tolist() == [1, 0, 0]
    assert regions.num_down.tolist() == [1, 0, 1]
    assert regions.direction.tolist() == ["mixed", "none", "down"]
    # Both p-values give 0.03, and csaw then reports the larger one.
    assert regions.rep_test.tolist() == [1, 3, 4]
    best = cs.best_tests(ids, table)
    assert best.rep_test.tolist() == [0, 3, 4]
    np.testing.assert_allclose(best.PValue, [0.03, 0.5, 0.04])
    abundant = cs.best_tests(ids, table, by="logCPM")
    assert abundant.rep_test.tolist() == [1, 3, 4]
    np.testing.assert_allclose(abundant.PValue, [0.02, 0.5, 0.04])
    with pytest.raises(ValueError, match="logCPM"):
        cs.best_tests(ids, table[["PValue"]], by="logCPM")
    with pytest.raises(ValueError, match="by must be"):
        cs.best_tests(ids, table, by="F")


def test_tables_without_fold_changes_or_rows():
    found = cs.combine_tests([1, 1], pd.DataFrame({"PValue": [0.1, 0.2]}))
    assert list(found) == ["region_id", "num_tests", "PValue", "FDR", "rep_test"]
    empty = cs.combine_tests([], pd.DataFrame({"PValue": [], "logFC": []}))
    assert empty.empty and "direction" in empty
    assert empty.FDR.dtype == float


def test_analyze_equals_its_steps(inputs):
    windows = intervals(inputs["counts"].index)
    options = {"merge_gap": 0, "max_width": 1000}
    result = cs.analyze(windows=windows, **inputs, coef="group", **options)
    table = cs.test_windows(**inputs, coef="group")
    steps = cs.merge_results(windows, table, **options)
    pd.testing.assert_frame_equal(result.windows, table)
    pd.testing.assert_frame_equal(result.regions, steps.regions)
    pd.testing.assert_frame_equal(result.best, steps.best)
    assert result.regions.num_tests.sum() == 80
    with pytest.raises(ValueError, match="indices must match"):
        cs.merge_results(windows, table.iloc[::-1])
    with pytest.raises(ValueError, match="number of rows"):
        cs.merge_results(windows, table[:5])


def test_edgeR_code_stays_separate():
    """The edgeR part must not use GPL-3-only code, so that others can reuse it."""
    folder = Path(cs.__file__).parent / "_edger"
    allowed = {"numpy", "scipy", "math", "dataclasses"}
    for path in folder.glob("*.py"):
        text = path.read_text(encoding="utf-8")
        assert text.startswith("# SPDX-License-Identifier: GPL-3.0-or-later\n")
        for node in ast.walk(ast.parse(text)):
            if isinstance(node, ast.Import):
                assert {a.name.split(".")[0] for a in node.names} <= allowed
            elif isinstance(node, ast.ImportFrom):
                assert node.level == 1 or node.module.split(".")[0] in allowed
