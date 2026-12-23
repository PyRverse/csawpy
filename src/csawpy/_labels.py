"""Match labelled inputs by name, so that a different order cannot go unnoticed.

Only pandas objects carry labels. Labels are never ignored when there is another
set to compare them with, including the default 0, 1, 2, ... index: such an index
may stand for any order, so using it by position would be a guess.
"""

import numpy as np
import pandas as pd

_SHOWN = 3


def few(names):
    """Quote the first few names for an error message."""
    text = ", ".join(repr(name) for name in names[:_SHOWN])
    rest = len(names) - _SHOWN
    return f"{text} and {rest} more" if rest > 0 else text


def _is_default(index):
    return isinstance(index, pd.RangeIndex) and index.start == 0 and index.step == 1


def _check_unique(index, label, kind):
    # An object array also covers MultiIndex, whose names are tuples.
    if pd.isna(np.asarray(index, dtype=object)).any():
        raise ValueError(f"{label} has missing {kind}")
    if not index.is_unique:
        names = list(index[index.duplicated()].unique())
        raise ValueError(f"{label} has duplicate {kind}: {few(names)}")


def _difference(index, target, label, target_label, kind):
    """Describe how two sets of names differ, or return None if they do not."""
    names, wanted = set(index), set(target)
    absent = [name for name in target if name not in names]
    extra = [name for name in index if name not in wanted]
    if not absent and not extra:
        return None
    message = f"{label} and {target_label} have different {kind}."
    if absent:
        message += f" Missing from {label}: {few(absent)}."
    if extra:
        message += f" Only in {label}: {few(extra)}."
    for name, labels in ((label, index), (target_label, target)):
        if _is_default(labels):
            message += f" {name} has the default labels 0, 1, 2, ..., not names."
    return message + " Set matching names, or use to_numpy() to match by position."


def reorder(value, target, label, target_label, kind):
    """Return a Series or DataFrame in the order of ``target``; pass others through."""
    if not isinstance(value, (pd.Series, pd.DataFrame)):
        return value
    index = value.index
    _check_unique(target, target_label, kind)
    _check_unique(index, label, kind)
    if index.equals(target):
        return value
    message = _difference(index, target, label, target_label, kind)
    if message:
        raise ValueError(message)
    position = {name: i for i, name in enumerate(index)}
    return value.iloc[[position[name] for name in target]]


def check_same_order(labelled, kind):
    """Require identical labels when nothing says which order the counts follow.

    ``labelled`` maps argument names to indices. A single one has nothing to be
    compared with and is accepted.
    """
    if len(labelled) < 2:
        return
    (first, target), *others = labelled.items()
    for label, index in others:
        _check_unique(target, first, kind)
        _check_unique(index, label, kind)
        if index.equals(target):
            continue
        message = _difference(index, target, label, first, kind)
        raise ValueError(
            message
            or f"{label} and {first} list the same {kind} in a different order, and "
            "counts has no labels to show which is right. Pass counts as a DataFrame."
        )


def match_samples(counts, *, by_column=None, **values):
    """Return ``values`` in the sample order of ``counts``, matched by name.

    ``by_column`` maps argument names to matrices with a column for each sample. With
    plain counts their columns must agree with the other labels. With labelled counts
    the caller matches them.
    """
    kind = "sample names"
    if isinstance(counts, pd.DataFrame):
        return [
            reorder(value, counts.columns, label, "counts", kind)
            for label, value in values.items()
        ]
    labelled = {
        label: value.columns
        for label, value in (by_column or {}).items()
        if isinstance(value, pd.DataFrame)
    }
    labelled |= {
        label: value.index
        for label, value in values.items()
        if isinstance(value, (pd.Series, pd.DataFrame))
    }
    check_same_order(labelled, kind)
    return list(values.values())
