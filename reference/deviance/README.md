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

Added after the runs of 2026-12-23. Nothing above was changed. A review on the same day
found that the first version of this part gave the wrong condition and understated the
errors. The follow-up study, the errors in both directions and the warning were added then.

**The mistake is material by rule 3, so csawpy now uses the corrected series.** The option
`edger4_deviance=True` gives the deviance of edgeR 4.10.7. In the data sets planned above,
which include the real ones, the constant changed no call. It
[can change calls](#the-dispersion-in-the-results-does-not-show-the-problem) in other data.

### When the series is used

The quasi-likelihood test divides the dispersion by the average QL dispersion. It is this
**working dispersion** that is compared with 1e-4, not the `dispersion` in the results. The
two were almost equal in most of the grid, where all windows of a data set have the same
true dispersion.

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

The first three columns were computed after the first look at the results. They are in
[followup.csv.gz](followup.csv.gz), in the columns that start with `constant`. The planned
table, [effect.csv.gz](effect.csv.gz), compares each series with the exact formula.

### The series itself is a larger problem

**For large counts, both series are far from the exact deviance**, because a short series is
only good while the working dispersion times the count is far below one. Compared with the
exact formula, the corrected series is no better for p-values than the old one:

| Average count | Dispersion | p-values wrong by over 1 percent, of 1,000 | Largest error, p-value too large | Largest error, p-value too small | Calls changed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 300 | 5e-5 | 0 to 1 | 0.2% | 1.3% | 0 |
| 3,000 | 1e-5 | 0 to 45 | 1.2 times | 1.4 times | 0 |
| 3,000 | 5e-5 | 299 to 332 | 3 times | **10 times** | 0 |
| 30,000 | 1e-5 | 683 to 704 | 6 times | **85 times** | 3 to 5 |
| 30,000 | 5e-5 | 847 to 853 | without limit | **2,000 times** | 5 to 7 |

The two numbers are for the two designs, with the corrected series. The errors are the larger
of the two designs, for windows where one of the two p-values is above 1e-10. The planned
table has only the relative change, which cannot exceed 100 percent for a p-value that is
too small. The first version of this page therefore missed the errors in that direction.

With the corrected series and a covariate, 46 and 67 fits still stop far from the maximum
at average counts of 30,000. No error is raised. With the exact formula there are none.

edgeR 5.0.1 has the same series and so the same problem. csawpy follows it, and does not use
the exact formula yet. This is a
[known limitation](../../docs/support.md#large-counts-at-small-working-dispersions).

### The dispersion in the results does not show the problem

These data sets were added after the review, with 1,000 windows in 4 against 4 samples, with
and without a covariate. All numbers are for the corrected series against the exact formula.

| Data | `dispersion` in the results | Working dispersion | p-values wrong by over 1 percent | Data sets with changed calls |
| --- | ---: | ---: | ---: | ---: |
| 18 with a dispersion that falls with the count, **default settings** | 6e-4 to 3e-3 | 1e-6 to 8e-5 | 442 to 798 | 16, up to 5 calls |
| 6 with a given dispersion below the true one | 2e-4 to 2e-3 | 2e-7 to 3e-5 | 20 to 586 | 1, 3 calls |
| 1 with a given dispersion of 9e-5, where eight windows have all reads in one sample | 9e-5 | 9e-5 | 714 | 1, 2 calls |

- In the first 18, true dispersions were 2e-4 to 5e-4 plus 10 to 100 divided by the average
  count, with a median count of 5,000 or 10,000. P-values were up to about 700 times too small, or
  too large without limit.
- The two series differed by over 1 percent in up to 610 p-values of a data set, and by up to
  6.7 times, but in no call. In 18 similar data sets with other random numbers, which are not
  archived, the constant changed one call in each of two.
- In the last data set the constant changes a call. One of the eight windows is called with
  the exact formula and with the old constant, but not with the corrected one. For another
  the p-value is 0.0035 with the old constant, 6e-70 with the corrected one and 2e-216 with
  the exact formula. **Neither series can be trusted there.**

### The warning

csawpy now gives a `UserWarning` if, at any step of the test, the working dispersion is below
1e-4 and its product with the largest count of a window is above 0.1. The limit was not
tuned: the relative error of the series is about the third power of this product for small
changes, so 0.1 percent there.

Every data set above in which a p-value was wrong by over 1 percent gives the warning, and
every window whose fit stopped far from the maximum is among those counted in it. The other
windows are not safe either. Up to 133 of them in one data set had a p-value wrong by over 1
percent, and in three data sets a call of one of them changed, because all windows share the
average QL dispersion and the moderation. Five data sets of the grid had a warning with
no p-value wrong by over 1 percent. The other data of this study, with working dispersions of
0.025 or more or, in one case, average counts of 30, are far from the limits.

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
python reference/deviance/effect.py varying OUTPUT.csv
```

Run `generate.R` once for each edgeR version. `effect.py` also takes `quasi`, `null` and
`genome` in place of `grid`. `followup.csv.gz` is the output for `grid` and `varying`.
`effect.csv.gz` was made before the columns after `far_fits` were added. The earlier columns
are identical in both for `grid`.
