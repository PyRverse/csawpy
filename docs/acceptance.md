# How results are judged against R

These rules say when a csawpy result counts as agreeing with R. They are the
project's own rules. No independent statistician has reviewed them.

## Reference versions

| Package | Used so far (Bioconductor 3.23) | Target for new engines (Bioconductor 3.24) |
| --- | --- | --- |
| csaw | 1.46.0 | 1.48.0 |
| edgeR | 4.10.7 | 5.0.1 |
| limma | 3.68.4 | 4.0.1 |
| metapod | 1.20.0 | 1.22.0 |
| GenomicRanges | 1.64.0 | 1.66.0 |
| Rsamtools | 2.28.0 | 2.30.1 |

Every comparison in this repository was made with the 3.23 versions under R 4.6.1.
**Only reading BAM files and three whole-genome analyses have also been compared with
3.24**, which was released on 2026-11-26, and the deviance at small dispersions with its
edgeR 5.0.1. The current QL method follows edgeR 4.10.7 and limma 3.68.4 from 3.23, except
for one constant that edgeR 5.0.1 [corrected](../reference/deviance/README.md). limma 4.0.1
changed its robust moderation and edgeR 5.0.1 the dispersion of large QL fits, so the two
releases can give
[different results](../reports/genome/2026-12-23-csaw-1.48.0.md). The 3.23 results stay as
a second check.

## Three separate judgements

Each data set gets three answers. A pass in one does not make up for a failure in
another.

1. **Same inputs.** Each calculation starts from the same numbers in both
   languages, for example R's window p-values passed to the region test. The
   results must agree tightly, and counts, region membership and region bounds
   must be identical.
2. **End to end.** Both languages start from the same data and run every step.
   They must test the same windows and regions, give missing values in the same
   places and make the same calls at the stated FDR, 0.05 unless the protocol says
   otherwise. The report lists every call that differs and the closest margins.
3. **Compared with R itself.** Reordering the samples should not matter, but it
   changes R's results slightly. R is rerun with the samples in other orders, using
   every distinct order if there are fewer than 20. The remaining Python
   differences are reported next to R's own, with the number of windows and
   regions affected by each. A difference no larger than R's own is explained, but
   a missed limit is still reported as missed.

## Rules for limits and failures

- Data, settings and limits are written down before the comparison is run. They do
  not change after the results are seen.
- A failed comparison is reported as failed. A later fix gets a new report, and the
  old one stays.
- A comparison with no calls in either language says little about agreement on
  calls, and the report must say so.
- Matching R is not evidence of error control. If R's method gives false positives,
  a faithful port gives them too. Error control needs its own study with known truth. The
  [null simulation](../reports/null/2026-12-23.md) is one, and it found an excess.

## What has been judged so far

| Evidence | Same inputs | End to end | Compared with R itself |
| --- | --- | --- | --- |
| [Synthetic fixtures](validation.md) | Pass | Pass, starting from prepared counts | Not in the repository |
| [NF-YA chromosome 19, first report](../reports/nfya/summary.md) | Pass | **Fail**: 19 deviances and 1 adjusted p-value | Not in the repository |
| [NF-YA chromosome 19, after the fix](../reports/nfya-17/summary.md) | Pass | Pass, but neither language makes a call | Not in the repository |
| [Correlated-window simulation](../reference/simulation/README.md) | Not a separate check | Pass | Not in the repository |
| [Synthetic BAM files](../reference/bam/README.md), 3.23 and 3.24 | Pass, all counts equal | Not a test of calls | Not needed, there is no rounding |
| [Large BAM files](../reports/bam/2026-12-23.md), 3.23 | Pass, all counts equal | Not a test of calls | Not needed, there is no rounding |
| [Large BAM files](../reports/bam/2026-12-23-csaw-1.48.0.md), 3.24 | Pass, all counts equal | Not a test of calls | Not needed, there is no rounding |
| [Windows with an empty group](../reference/determinant/README.md) | Not a separate check | **Fail**: 103 of 30,000 values, with no changed call | Not in the repository |
| [Current workflow, 17 simulated data sets](../reference/quasi/README.md) | Pass | **Fail**: 2 of 184 checks, with no changed call | 9.3e-6 for p-values and 0.999 for the dispersion in the two failed cases, both larger than the Python differences |
| [Less common parts of the current method](../reference/quasi/README.md) | Pass, except for 3 windows that edgeR does not finish, see below | Not a separate check | Not in the repository |
| [Current workflow, NF-YA chromosome 19](../reference/quasi/README.md) | Pass | Pass, starting from R's counts | Not in the repository |
| [Whole genomes from BAM files](../reports/genome/2026-12-23.md), 3 studies, 3.23 | Pass | Pass, no call differs | No call changes. For p-values, 2.1e-9 at most, less than the largest Python differences |
| [Whole genomes from BAM files](../reports/genome/2026-12-23-csaw-1.48.0.md), 3 studies, 3.24 | **Fail** for H3K9ac and K562 | **Fail** for H3K9ac, with 341 calls that differ, and for K562, with none | No call changes, but in H3K9ac a p-value of R 3.24 moves by up to 0.35 percent. Python differs by far more. The cause is known: edgeR 5 and limma 4 differ from 3.23 |
| [Data without true differences](../reports/null/2026-12-23.md), 750 simulated data sets | Not a separate check | **Fail**: p-values in 3 data sets, with no changed call | In these three, R moves by up to 1.6e-6 with samples reordered, and by up to 3.4e-5 if its dispersion changes by 1e-10 or less |
| [Deviance at small dispersions](../reference/deviance/README.md), 3 simulated data sets, edgeR 4.10.7 and 5.0.1 | Pass | Pass, 48 of 48 checks | Not in the repository |
| [Background filter from window counts](../reference/filter/README.md) | Pass | Not a test of calls | Not in the repository |

The BAM comparisons were judged by the [limits](../reference/bam/README.md) set for
them, and those of the current workflow by the limits in [its own page](../reference/quasi/README.md).
The others use the legacy method. They predate this page and were judged by the limits in
[validation.md](validation.md) and the [NF-YA protocol](nfya-protocol.md).
All ran on Linux x86-64. The R results for the first row, the fixtures with prepared
counts, were made on Windows. Those for the BAM files were made on Linux.

## Deliberate differences from R

A difference is deliberate only if it is on this list. Anything else is a defect or
a missing feature. Different defaults are listed in
[Coming from R](coming-from-r.md).

| Name | csawpy | R |
| --- | --- | --- |
| Partial windows | Leaves out windows that pass a chromosome end. `window_counts(partial=True)` keeps them as csaw does | `windowCounts` keeps them, cut short |
| Empty groups, legacy method | Samples with fitted means near zero do not enter the Cox–Reid determinant | edgeR uses a floored determinant |
| Dispersion rows, legacy method | Uses every window with enough counts | `dispCoxReid` does the same below 20,000 windows. From there it uses an evenly spaced subset of 10,000 to 14,999 by default |
| Abundances | Rounded to twelve decimals in the current method, so that windows with equal counts tie on every machine | Not rounded. Ties can depend on the order of the samples |
| Fits stopped at the step limit | Finished with Newton's method in the current method, or an error. Dispersion estimates keep edgeR's unfinished fits | Stops after 250 steps, or 50 for a design of separate groups, and then uses a deviance or coefficient that is not valid for the window |
| Constant of the deviance | The right value, as in edgeR 5.0.1. `edger4_deviance=True` gives the other one | edgeR 4.10.7 divides whole numbers and gets 0 in place of 2/3. This [matters](../reference/deviance/README.md) only if the dispersion divided by the average QL dispersion is below 1e-4 |
| Large counts at such small dispersions | A warning, because [p-values can be badly wrong](support.md#large-counts-at-small-working-dispersions) in both | No warning |
| Few replicates | A warning for two or fewer residual degrees of freedom | No warning |
| Region order | Chromosomes in order of first appearance | `mergeWindows` uses the order of the sequence levels |
| Order of BAM counts | Chromosomes in the order of the first file's header | Sorted by name, depending on the locale |
| Fragment lengths | Sorted | In the order in which pairs were found |
| Damaged BAM files | An error, also for a missing end-of-file marker | May return partial counts with a message from htslib |
| Chromosome lengths | An error if BAM files disagree on a chromosome used | A warning, and the shorter length is used |
| Names in `restrict` | An error if a BAM file does not have one | Ignored |
| Unpaired data | An error if `pe` asks for pairs and there are none | Zero counts |
| Missing values | Missing region IDs or p-values raise an error | `combineTests` drops or ignores them |
| Sample names | Labelled inputs are matched by name, or raise an error | edgeR uses the design and library sizes by position |
| Chromosome names | An error if a sample shares no name with the windows, regions or blacklist | `regionCounts` returns zeros |
