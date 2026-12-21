# Dispersion estimates with empty groups

When every library of a group has zero counts, the fitted mean approaches zero and
the Cox-Reid information matrix becomes singular. Through 0.1.0rc1 before #17,
`estimate_dispersion` used the determinant as computed. It varied with rounding
and could move the optimizer. The [trace for #15](../common/README.md) shows this
on NF-YA.

## Change

Samples with a fitted mean below 1e-6 no longer enter the matrix, and the
determinant covers only the coefficient directions the other samples identify.
For a given window this differs from edgeR's floored determinant by a constant,
which does not move the optimum. The arithmetic is unchanged when no mean falls
below 1e-6.

## Results

Twenty datasets, five designs by seeds 98001-98004, were generated before the
comparison. Each has 300 windows, eight libraries, true dispersion 0.05 and ten
windows with an empty group. The table counts F, p, BH, deviance and posterior
values outside the frozen 2e-7 + 2e-5 relative budget, out of 6,000 per design.

| Design | Before | Current | Largest relative dispersion difference, before / current |
| --- | ---: | ---: | --- |
| Two groups | 913 | 0 | 1.8e-4 / 7.8e-9 |
| Two groups, one mean per group | 0 | 0 | 7.9e-9 / 7.8e-9 |
| Three groups | 961 | 0 | 6.5e-5 / 1.1e-8 |
| Group and continuous covariate | 695 | 99 | 5.9e-5 / 4.4e-5 |
| Group and batch | 1,541 | 4 | 1.1e-4 / 2.5e-5 |

Calls at BH 0.05 matched edgeR in every dataset before and after. One two-group
dataset had also exceeded the 1e-6 + 1e-4 dispersion budget. All now meet it.

**The covariate and batch designs still have 103 values outside** in four of eight
datasets, 96 of them in one. For these designs edgeR uses an iterative solver that
stops at means of 2e-8 to 8e-8, so its own objective jitters by 4e-8 to 9e-8. It is
smooth to about 1e-12 for the other designs. Copying that jitter would not make
the estimate more accurate.

The full NF-YA benchmark now [passes](../../reports/nfya-17/summary.md) all of its
original budgets. The [first report](../../reports/nfya/summary.md), which fails,
is kept.

## Reproduce

```sh
Rscript --vanilla reference/determinant/generate.R R_DIR
python reference/determinant/compare.py R_DIR results.csv
```

Requires R 4.6.1, edgeR 4.10.7 and limma 3.68.4. The comparison exits 1 because of
the 103 values. [results.csv](results.csv) has every dataset, and
`expected.json` is the fixture used by `tests/test_determinant.py`. Measured on
Linux x86-64.
