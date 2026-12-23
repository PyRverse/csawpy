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
