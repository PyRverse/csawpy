# A constant in edgeR's deviance

For dispersions below 1e-4, edgeR computes the deviance of a count with a short series.
Its last term has the factor 2/3. edgeR 4.10.7 writes `2/3` in C, which divides whole
numbers and gives 0. edgeR 5.0.1 writes `2.0 / 3.0`. csawpy had copied the 0. This page
measures what the mistake does and decides what csawpy uses.

Everything up to "Results" was written and committed before any of this was run.

## What was known before

- The sister package Surva had the same term. There one simulated gene got counts about
  4.5 times too high.
- From the formula: without the term, the series falls below zero, and is set to zero, when
  a fitted mean is far above the count and larger than about 2 / dispersion. A fit can then
  stop at once, as if it were perfect. This concerns only designs that are not separate
  groups, because groups are fitted without the deviance.
- The term is about r^3 d^2 / 1.5 for a residual r and a dispersion d, so it should not
  matter for low counts, or for dispersions of 1e-4 or more.

## Data

- **Existing data**: the 17 simulated data sets, the unusual branches and NF-YA chromosome
  19 of [reference/quasi](../quasi/README.md), the first 50 data sets of each design of
  [reference/null](../null/README.md), and the three [whole genomes](../genome/README.md)
  from their filtered windows.
- **A grid of 40 simulated data sets** with 1,000 windows: average counts of 30, 300, 3,000
  and 30,000, dispersions of 0, 1e-5, 5e-5, 1e-3 and 0.05, and two designs, 3 against 3
  samples and 4 against 4 with a covariate. A tenth of the windows changes twofold.

Each is tested with the default settings and three deviances: that of edgeR 4.10.7, the
corrected series, and the exact formula written so that it keeps its digits.

## Rule for the decision

The mistake is material if in any data set, with the exact formula as the standard, it

1. changes a call at FDR 0.05,
2. changes a p-value above 1e-10 by more than 1 percent, or
3. ends a fit more than one standard error of the score from the maximum of the likelihood,

and the corrected series does so in fewer windows. Then the corrected series becomes the
default, and one option gives that of edgeR 4.10.7. Otherwise csawpy keeps the 0.

## Comparison with R

`generate.R` runs once with edgeR 4.10.7 and once with edgeR 5.0.1 on three data sets of 300
windows with a dispersion of 5e-5: `groups` (3 against 3, average count 3,000), `covariate`
(4 against 4 with a covariate, 3,000) and `high` (the same, 20,000). A tenth of the windows
changes fivefold. csawpy with each deviance is compared with the edgeR version that has it.
`robust=FALSE` is used, because limma 4 changed the robust moderation.

| Quantity | Limit |
| --- | --- |
| Dispersion given: p-value above 1e-10 | relative 1e-6 |
| Dispersion given: p-value of 1e-10 or below | 1e-5 in log10 units |
| Dispersion given: log2 fold change | absolute 1e-6 |
| Dispersion estimated: p-value above 1e-10 | relative 1e-4 |
| Dispersion estimated: p-value of 1e-10 or below | 1e-2 in log10 units |
| Trended dispersion | relative 1e-4 |
| Calls at FDR 0.05 | identical |

These are the limits of [reference/quasi](../quasi/README.md) for ordinary and for
near-Poisson data. A window whose fit csawpy finishes and edgeR does not would count as a
miss and be named.

## Results

Added after the runs of 2026-12-23. Nothing above was changed.

**The mistake is material by rule 3, so csawpy now uses the corrected series.** The option
`edger4_deviance=True` gives the deviance of edgeR 4.10.7. **It has no effect on ordinary
data, and it changed no call anywhere.**

### Effect in csawpy

Only data sets of the grid with a dispersion below 1e-4 and average counts of 300 or more
show more than traces. The first three columns compare the two series with each other. The
last two count fits that end more than one standard error of the score from the maximum.
There were 1,000 windows, and up to four fits for each.

| Design | Average count | Dispersion | Largest change of a p-value | p-values changed by over 1 percent | Calls changed | Bad fits, edgeR 4.10.7 | Bad fits, corrected |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| groups | 300 | 5e-5 | 0.5% | 0 | 0 | 0 | 0 |
| groups | 3,000 | 5e-5 | 5% | 16 | 0 | 0 | 0 |
| groups | 30,000 | 1e-5 | 2% | 10 | 0 | 0 | 0 |
| groups | 30,000 | 5e-5 | 11% | 71 | 0 | 0 | 0 |
| covariate | 300 | 5e-5 | 0.02% | 0 | 0 | 0 | 0 |
| covariate | 3,000 | 1e-5 | 1% | 0 | 0 | **10** | 0 |
| covariate | 3,000 | 5e-5 | 15% | 30 | 0 | **15** | 0 |
| covariate | 30,000 | 1e-5 | 5% | 21 | 0 | **59** | 46 |
| covariate | 30,000 | 5e-5 | 35% | 63 | 0 | **80** | 67 |

- In the other 31 data sets of the grid no p-value changes by more than 0.1 percent, and
  every fit is good.
- The 17 simulated data sets and NF-YA chromosome 19 of `reference/quasi` have no changed
  call or bad fit. Their p-values with either series are within 3.1e-6 of those with the
  exact formula. The near-Poisson case, with average counts of 30, is within 3e-10.
- The 750 data sets without true differences have dispersions of 0.025 or more. Both series
  give the same results there: the largest difference from the exact formula is 3.0e-5 for
  both, in `layout`, which is known to be unstable, and no call changes.
- The three whole genomes have dispersions of 0.044 to 0.080. No call changes, and p-values
  are within 1.1e-9 of those with the exact formula.
- The unusual branches of `reference/quasi` have dispersions of 1 or more, or test only the
  common dispersion. Contrary to the plan above, they were not run with `effect.py`. Their tests
  passed with both series.

The first three columns were computed after the first look at the results. The planned
table, [effect.csv.gz](effect.csv.gz), compares each series with the exact formula.

### The series itself is a larger problem

**For large counts, both series are far from the exact deviance**, because a short series is
only good while the dispersion times the count is far below one. Compared with the exact
formula, the corrected series is no better for p-values than the old one:

| Average count | Dispersion | p-values wrong by over 1 percent, of 1,000 | Largest error of a p-value above 1e-10 | Calls changed |
| ---: | ---: | ---: | ---: | ---: |
| 300 | 5e-5 | 0 to 1 | 1.3% | 0 |
| 3,000 | 1e-5 | 0 to 45 | 27% | 0 |
| 3,000 | 5e-5 | 299 to 332 | threefold | 0 |
| 30,000 | 1e-5 | 683 to 704 | sixfold | 3 to 5 |
| 30,000 | 5e-5 | 847 to 853 | without limit | 5 to 7 |

The two numbers are for the two designs, with the corrected series. edgeR 5.0.1 has the same
series and so the same problem. csawpy follows it, and does not use the exact formula yet.
This is a [known limitation](../../docs/support.md#large-counts-with-hardly-any-variation).
Such data are unusual: repeated runs of one library, or large regions with hardly any
variation between samples.

### Comparison with R

**All 48 checks pass**, 24 with each edgeR version ([results.csv](results.csv)). Both used
limma 3.68.4. With a given dispersion p-values agree within 2.2e-7 relative, and with an
estimated one within 4.4e-7. The two edgeR versions differ from each other by up to 6.8
percent on the same data. In two of the three data sets the trended dispersion is at the lower end of
edgeR's range in every window, so it was hardly tested there.

The older comparisons in [reference/quasi](../quasi/README.md) now name the option, and their
numbers are unchanged. Before the option was added to them, they also met their
limits with the corrected series, with the same two known misses.

## Reproduce

```sh
Rscript --vanilla reference/deviance/generate.R reference/deviance
python reference/deviance/compare.py results.csv
python reference/deviance/effect.py grid OUTPUT.csv
```

Run `generate.R` once for each edgeR version. `effect.py` also takes `quasi`, `null` and
`genome` in place of `grid`.
