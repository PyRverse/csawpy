"""Labelled inputs are matched by name and never silently used by position."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import csawpy as cs

DATA = json.loads(
    (Path(__file__).parents[1] / "reference" / "covariate-input.json").read_text()
)
SAMPLES = [f"s{i}" for i in range(len(DATA["library_sizes"]))]
COEFFICIENTS = [f"b{i}" for i in range(len(DATA["contrast"]))]
WINDOWS = [f"w{i}" for i in range(len(DATA["counts"]))]


@pytest.fixture
def labelled():
    """One analysis with every input labelled and in the same order."""
    n = len(SAMPLES)
    return {
        "counts": pd.DataFrame(DATA["counts"], WINDOWS, SAMPLES),
        "design": pd.DataFrame(DATA["design"], SAMPLES, COEFFICIENTS, dtype=float),
        "contrast": pd.Series(DATA["contrast"], COEFFICIENTS, dtype=float),
        "library_sizes": pd.Series(DATA["library_sizes"], SAMPLES),
        "norm_factors": pd.Series(np.linspace(0.9, 1.1, n), SAMPLES),
        "dispersion": pd.Series(np.linspace(0.05, 0.2, len(WINDOWS)), WINDOWS),
    }


def plain(inputs):
    return {name: value.to_numpy() for name, value in inputs.items()}


def intervals(index):
    start = np.arange(len(index)) * 200
    return pd.DataFrame({"chrom": "chr1", "start": start, "end": start + 150}, index)


def sample_calls(inputs):
    """Every function that takes sample labels, on the same inputs."""
    sizes = inputs["library_sizes"]
    few_rows = inputs["counts"][:15]
    test = {k: v for k, v in inputs.items() if k != "dispersion"} | {"dispersion": 0.1}
    return {
        "tmm_factors": lambda: cs.tmm_factors(inputs["counts"], sizes),
        "filter_windows": lambda: cs.filter_windows(
            inputs["counts"], sizes, min_cpm=50, min_samples=3
        ),
        "estimate_dispersion": lambda: cs.estimate_dispersion(
            few_rows, inputs["design"], sizes, norm_factors=inputs["norm_factors"]
        ),
        "test_windows": lambda: cs.test_windows(**test).to_numpy(),
        "analyze": lambda: cs.analyze(
            windows=intervals(WINDOWS), **test
        ).windows.to_numpy(),
    }


FUNCTIONS = [
    "tmm_factors",
    "filter_windows",
    "estimate_dispersion",
    "test_windows",
    "analyze",
]


@pytest.mark.parametrize("function", FUNCTIONS)
def test_reordered_labels_give_the_same_numbers(labelled, function):
    expected = sample_calls(plain(labelled))[function]()
    np.testing.assert_array_equal(sample_calls(labelled)[function](), expected)
    shuffled = dict(labelled)
    for name in ("design", "library_sizes", "norm_factors", "contrast"):
        shuffled[name] = labelled[name].iloc[::-1]
    np.testing.assert_array_equal(sample_calls(shuffled)[function](), expected)


def test_tmm_factors_stay_an_array_in_the_order_of_counts(labelled):
    counts, sizes = labelled["counts"], labelled["library_sizes"]
    factors = cs.tmm_factors(counts, sizes)
    assert type(factors) is np.ndarray
    order = SAMPLES[::-1]
    # The reference sample is chosen from the data, so only rounding can differ.
    np.testing.assert_allclose(
        cs.tmm_factors(counts[order], sizes), factors[::-1], rtol=1e-12
    )


def test_dispersion_series_is_matched_to_windows(labelled):
    expected = cs.test_windows(**labelled)
    shuffled = labelled | {"dispersion": labelled["dispersion"].iloc[::-1]}
    pd.testing.assert_frame_equal(cs.test_windows(**shuffled), expected, rtol=0, atol=0)
    result = cs.analyze(windows=intervals(WINDOWS), **shuffled)
    pd.testing.assert_frame_equal(result.windows, expected, rtol=0, atol=0)
    wrong = labelled["dispersion"].rename({"w3": "other"})
    with pytest.raises(ValueError, match="dispersion and counts.*'w3'.*'other'"):
        cs.test_windows(**labelled | {"dispersion": wrong})


@pytest.mark.parametrize("function", FUNCTIONS)
@pytest.mark.parametrize(
    ("index", "message"),
    [
        (["x", *SAMPLES[1:]], "different sample names.*'s0'.*Only in.*'x'"),
        ([SAMPLES[1], *SAMPLES[1:]], "duplicate sample names: 's1'"),
        ([None, *SAMPLES[1:]], "missing sample names"),
        (range(len(SAMPLES)), "has the default labels 0, 1, 2"),
    ],
)
def test_wrong_sample_names_raise(labelled, function, index, message):
    labelled["library_sizes"] = labelled["library_sizes"].set_axis(index)
    with pytest.raises(ValueError, match=message):
        sample_calls(labelled)[function]()


@pytest.mark.parametrize("name", ["design", "norm_factors"])
@pytest.mark.parametrize("function", FUNCTIONS[2:])
def test_design_and_factors_are_checked_too(labelled, function, name):
    labelled[name] = labelled[name].rename({"s2": "other"})
    with pytest.raises(ValueError, match=f"{name} and counts.*'s2'.*'other'"):
        sample_calls(labelled)[function]()


def test_message_names_only_the_first_few(labelled):
    sizes = labelled["library_sizes"].add_prefix("x")
    message = f"'s0', 's1', 's2' and {len(SAMPLES) - 3} more"
    with pytest.raises(ValueError, match=message):
        cs.tmm_factors(labelled["counts"], sizes)


def test_a_missing_sample_is_named(labelled):
    sizes = labelled["library_sizes"].iloc[1:]
    with pytest.raises(ValueError, match="Missing from library_sizes: 's0'"):
        cs.filter_windows(labelled["counts"], sizes)


def test_default_labels_of_counts_do_not_match_names(labelled):
    labelled["counts"].columns = range(len(SAMPLES))
    with pytest.raises(ValueError, match="counts has the default labels"):
        cs.tmm_factors(labelled["counts"], labelled["library_sizes"])


def test_default_labels_on_both_sides_are_accepted(labelled):
    expected = cs.tmm_factors(
        *(plain(labelled)[k] for k in ("counts", "library_sizes"))
    )
    counts = labelled["counts"].set_axis(range(len(SAMPLES)), axis=1)
    sizes = labelled["library_sizes"].reset_index(drop=True)
    np.testing.assert_array_equal(cs.tmm_factors(counts, sizes), expected)


@pytest.mark.parametrize("function", ["test_windows", "analyze"])
def test_contrast_names_must_match_the_design(labelled, function):
    labelled["contrast"] = labelled["contrast"].rename({"b1": "other"})
    with pytest.raises(ValueError, match="coefficient names.*'b1'.*'other'"):
        sample_calls(labelled)[function]()


def test_contrast_is_put_in_the_order_of_the_design(labelled):
    # The shared contrast reads the same backwards, so it cannot show this.
    values = [0.0, 1.0, -0.5]
    expected = cs.test_windows(**plain(labelled) | {"contrast": values})
    labelled["contrast"] = pd.Series(values, COEFFICIENTS).iloc[::-1]
    np.testing.assert_array_equal(cs.test_windows(**labelled), expected)


def test_duplicate_names_in_counts_raise(labelled):
    # Both list the same set of names, so only the duplicate check can object.
    labelled["counts"].columns = [SAMPLES[1], *SAMPLES[1:]]
    sizes = labelled["library_sizes"].iloc[1:]
    with pytest.raises(ValueError, match="counts has duplicate sample names: 's1'"):
        cs.tmm_factors(labelled["counts"], sizes)


def test_duplicate_names_in_the_first_input_raise(labelled):
    labelled["counts"] = labelled["counts"].to_numpy()
    names = [SAMPLES[1], *SAMPLES[1:]]
    for name in ("design", "library_sizes", "norm_factors"):
        labelled[name] = labelled[name].set_axis(names)
    with pytest.raises(ValueError, match="design has duplicate sample names: 's1'"):
        cs.test_windows(**labelled)


def test_duplicate_names_in_a_later_input_raise(labelled):
    labelled["counts"] = labelled["counts"].to_numpy()
    names = [SAMPLES[1], *SAMPLES[1:]]
    labelled["library_sizes"] = labelled["library_sizes"].set_axis(names)
    with pytest.raises(ValueError, match="library_sizes has duplicate sample names"):
        cs.test_windows(**labelled)


def test_plain_counts_need_agreeing_labels(labelled):
    expected = cs.test_windows(**plain(labelled))
    labelled["counts"] = labelled["counts"].to_numpy()
    pd.testing.assert_frame_equal(cs.test_windows(**labelled), expected, rtol=0, atol=0)
    reversed_sizes = labelled["library_sizes"].iloc[::-1]
    with pytest.raises(ValueError, match="in a different order"):
        cs.test_windows(**labelled | {"library_sizes": reversed_sizes})
    unnamed_design = labelled["design"].reset_index(drop=True)
    with pytest.raises(ValueError, match="design has the default labels"):
        cs.test_windows(**labelled | {"design": unnamed_design})


def test_plain_arrays_stay_positional_next_to_labelled_counts(labelled):
    expected = cs.test_windows(**plain(labelled))
    mixed = plain(labelled) | {"counts": labelled["counts"]}
    np.testing.assert_array_equal(cs.test_windows(**mixed), expected)


def test_analyze_checks_dispersion_against_windows_for_plain_counts(labelled):
    labelled["counts"] = labelled["counts"].to_numpy()
    windows = intervals(WINDOWS)
    assert len(cs.analyze(windows=windows, **labelled).windows) == len(WINDOWS)
    labelled["dispersion"] = labelled["dispersion"].iloc[::-1]
    with pytest.raises(ValueError, match="in a different order"):
        cs.analyze(windows=windows, **labelled)


def test_tuple_names_are_matched(labelled):
    names = pd.MultiIndex.from_tuples([(name, 1) for name in SAMPLES])
    counts = labelled["counts"].set_axis(names, axis=1)
    sizes = labelled["library_sizes"]
    expected = cs.tmm_factors(counts, sizes.to_numpy())
    np.testing.assert_array_equal(
        cs.tmm_factors(counts, sizes.set_axis(names).iloc[::-1]), expected
    )
    with pytest.raises(ValueError, match="different sample names"):
        cs.tmm_factors(counts, sizes)


def test_no_shared_chromosome_name_raises():
    windows = cs.sliding_windows({"chr1": 300, "chr2": 300})
    good = pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [60]})
    with pytest.raises(ValueError, match="sample 'b'.*have '1', windows have 'chr1'"):
        cs.count_windows(windows, {"a": good, "b": good.assign(chrom="1")})
    # Empty samples and partly shared names are ordinary data.
    partly = pd.concat([good, good.assign(chrom="chrUn")])
    counts = cs.count_windows(windows, {"a": good, "b": good.iloc[:0], "c": partly})
    assert counts.b.sum() == 0
    np.testing.assert_array_equal(counts.a, counts.c)


@pytest.mark.parametrize("dtype", ["object", "string", "category"])
def test_empty_fragments_of_any_text_type_count_as_zero(dtype):
    windows = cs.sliding_windows({"chr1": 300})
    table = pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [60]})
    empty = table.astype({"chrom": dtype}).iloc[:0]
    assert cs.count_windows(windows, {"a": empty}).a.tolist() == [0] * len(windows)


def test_pytest_does_not_collect_the_public_function(tmp_path):
    script = tmp_path / "test_user.py"
    script.write_text("from csawpy import test_windows\n\ndef test_ok():\n    pass\n")
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", script],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, run.stdout + run.stderr
    assert "1 passed" in run.stdout
