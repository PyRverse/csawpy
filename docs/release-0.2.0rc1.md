# Release record for 0.2.0rc1

**Not yet released.** This page describes the state prepared for release. Nothing has been
tagged or uploaded. The reference is csaw 1.46.0 with edgeR 4.10.7 and limma 3.68.4
(Bioconductor 3.23) in R 4.6.1.

## What is new

- BAM files can be read: windows, bins, own regions and fragment lengths, for single-end and
  paired-end data.
- edgeR's current robust quasi-likelihood test, with several coefficients or contrasts.
- One constant of this test is that of edgeR 5.0.1, because edgeR 4.10.7
  [has it wrong](../reference/deviance/README.md). `edger4_deviance=True` gives the numbers
  of edgeR 4.10.7.
- csaw's background filter, loess offsets, and fuller region tables with a limit on the
  width.
- pandas tables are [matched by name](coming-from-r.md#main-differences).
- Two plots, a [tutorial](tutorial.md) and a page for people
  [coming from R](coming-from-r.md).

## Changed defaults

Code written for 0.1.0rc2 can give other results or an error:

- `test_windows` and `analyze` use edgeR's current method. P-values and calls can change a
  lot, and fold changes are shrunk. `method="legacy"` gives the earlier numbers.
- `tmm_factors` no longer weights the log ratios. `weighted=True` gives the earlier factors.
- Tables in a different order are matched by name. Names that do not fit raise an error.
- Region tables have more columns. Select them by name.

The [changelog](../CHANGELOG.md) has the full list.

## Evidence

| Study | Result |
| --- | --- |
| [Counts from BAM files](../reports/bam/2026-12-23.md), also with [csaw 1.48.0](../reports/bam/2026-12-23-csaw-1.48.0.md) | passed, all counts equal |
| [Background filter](../reference/filter/README.md) | passed, 50 cases |
| [Current test, normalization and regions](../reference/quasi/README.md), simulated data and NF-YA chromosome 19 | 194 of 196 checks passed, **2 failed**, no changed call |
| [Three whole genomes](../reports/genome/2026-12-23.md) from BAM files to regions | passed, no changed call |
| [The same with Bioconductor 3.24](../reports/genome/2026-12-23-csaw-1.48.0.md) | NF-YA passed, **H3K9ac and K562 failed**; 341 calls differ in H3K9ac |
| [False positives without true differences](../reports/null/2026-12-23.md) | **too many in 6 of 15 settings** of the current method and 2 of 9 of the legacy method, in R too; p-values of 3 of 750 data sets compared with R **failed**, no changed call |
| [Deviance at small dispersions](../reference/deviance/README.md) | 48 of 48 checks passed, with edgeR 4.10.7 and 5.0.1 |
| [Legacy method](validation.md#legacy-method) | passed, except [103 of 30,000 values](../reference/determinant/README.md) with empty groups; an [earlier failure](../reports/nfya/summary.md) was [fixed](../reports/nfya-17/summary.md) |

**The comparisons with edgeR 4.10.7 are not of the exact default.** Those of the current test
name `edger4_deviance=True` or were made before the constant was corrected. On the simulated
data and NF-YA chromosome 19 of the third row, the correction changed no call and p-values by
less than 1e-5 relative. On the three whole genomes it changed no call, and p-values stayed
within 1.1e-9 of the exact formula with both constants. These effects were measured within
Python. The comparisons with R on whole genomes and on data without true differences were not
repeated.

## Known failures

- **False positives.** Up to 12 percent of data sets without any difference had a call at FDR
  0.05, where at most 5 percent should. csawpy repeats R here. See
  [few replicates](support.md#few-replicates).
- **Very low counts, and data with hardly any variation**, missed two limits. R is about as
  unstable there. See
  [unstable cases](support.md#unstable-cases-in-edgers-current-method).
- **Large counts at small working dispersions** can get p-values that are badly wrong, far
  too small or too large, in edgeR too. Some fits stop early there. csawpy gives a warning.
  See [the limitation](support.md#large-counts-at-small-working-dispersions).
- **Bioconductor 3.24** gives other calls in one of three studies.
- **Fits that edgeR does not finish** are finished by csawpy, so
  [p-values differ](support.md#fits-that-edger-does-not-finish) there.

The [support page](support.md#known-limitations) describes these and others.

## Limits

- Comparisons with R ran on Linux x86-64 only, on three real studies.
- Missing: local and control filters, weighted region tests, annotation, `correlateReads`,
  CRAM files, marking duplicates, tagwise dispersions and observation weights.
- Matching R does not show that calls are right. Power was not studied.
- All studies were designed, run and judged within the project.

## Review

**No independent statistician has reviewed this version.**

## Before a release

- CI passes on the release commit: tests, Ruff and both archives in clean environments.
- The tests pass with the built wheel on Windows and macOS.
- The first README example runs from the built wheel.
- The README says how to install the version from PyPI.
- The changelog gets the date.
