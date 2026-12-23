"""Score the pinned R simulations and preserve rejected replicates."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import csawpy as cs


def score(truth, bh, prefix):
    calls = np.asarray(bh) < 0.05
    return {
        prefix + "_fdp": (calls & ~truth).sum() / max(1, calls.sum()),
        prefix + "_power": calls[truth].mean() if truth.any() else np.nan,
        prefix + "_calls": calls.sum(),
    }


def outside(x, y):
    return (~np.isclose(x, y, atol=2e-7, rtol=2e-5)).sum()


def compare(seed, ref):
    x = np.column_stack(
        (np.ones(8), np.repeat([0, 1], 4), [-1, 1, -2, 2, 1, -2, 2, -1])
    )
    fit = cs.test_windows(
        ref.loc[:, "s1":"s8"],
        x,
        [0, 1, 0],
        library_sizes=np.linspace(0.7, 1.4, 8) * 1e6,
        dispersion=0.1,
        method="legacy",
    )
    windows = pd.DataFrame(dict(chrom="chr1", start=ref.start, end=ref.start + 100))
    rows = []
    for gap in (0, 100):
        ids = cs.merge_windows(windows, tol=gap).ids
        key = f"region{gap}"
        if not np.array_equal(ids, ref[key]):
            raise ValueError("Region membership changed")
        expected = ref.groupby(key).first()
        result = cs.combine_tests(ids, fit).set_index("region_id").loc[expected.index]
        truth = ref.groupby(key).truth.any().to_numpy()
        bh = expected[f"bh{gap}"].to_numpy()
        wc = ((fit.FDR < 0.05) != (ref.bh < 0.05)).sum()
        rc = ((result.FDR.to_numpy() < 0.05) != (bh < 0.05)).sum()
        w = outside(fit.PValue, ref.p) + outside(fit.FDR, ref.bh)
        r = outside(result.PValue, expected[f"p{gap}"]) + outside(result.FDR, bh)
        rows.append(
            dict(
                seed=seed,
                case="mixed" if truth.any() else "all_null",
                gap=gap,
                regions=len(result),
                positives=truth.sum(),
                window_outside=w,
                region_outside=r,
                window_changes=wc,
                region_changes=rc,
                failed=bool(w + r + wc + rc),
                **score(truth, result.FDR, "py"),
                **score(truth, bh, "r"),
            )
        )
    return rows


if __name__ == "__main__":
    source, destination = map(Path, sys.argv[1:])
    rows = []
    for seed in [*range(97101, 97121), *range(97201, 97221)]:
        ref = pd.read_csv(source / f"{seed}.csv")
        try:
            if "error" in ref:
                raise ValueError(ref.error.iloc[0])
            rows.extend(compare(seed, ref))
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            rows.append(dict(seed=seed, failed=True, rejection=str(exc)))
    report = pd.DataFrame(rows)
    report.to_csv(destination, index=False, mode="x")
    print(report.failed.value_counts())
    raise SystemExit(int(report.failed.any()))
