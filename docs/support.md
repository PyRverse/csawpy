# Supported surface

This page describes version 0.2.0rc1, with its [evidence](release-0.2.0rc1.md). Version
[0.1.0rc2](release-0.1.0rc2.md) has only prepared fragments and windows, weighted TMM, the
legacy QL test and Simes/BH region tests. See also
[Coming from R](coming-from-r.md) for each csaw function and
[How results are judged against R](acceptance.md).

| Operation | Status and boundary |
| --- | --- |
| Read BAM files | Sorted by coordinate, with a `.bai` or `.csi` index. Needs no other program or package. No CRAM and no remote files |
| Windows, bins, regions and fragment lengths from BAM files | Implemented for single-end and paired-end reads, with csaw's filters; [exact comparison with csaw](../reports/bam/2026-12-23.md) |
| Count fragment/window overlaps | Implemented, integer counts; BED half-open intervals; GenomicRanges reference checked |
| Chromosome names | A sample with fragments but no chromosome name in common with the windows raises an error; an empty sample counts as zero |
| Sample, coefficient and window labels | pandas labels are matched by name; different, duplicate or missing names raise an error; plain arrays are used by position |
| Generate sliding windows | Implemented; complete windows only, no trailing short window (csaw windowCounts keeps truncated ones; R fixture checks the difference) |
| TMM normalization | Unweighted as csaw's default, or weighted; R reference checked; estimate from background bins |
| Loess offsets | csaw normOffsets with span, iterations, weights and other target windows |
| Background filter | csaw filterWindowsGlobal, with bins or with the windows themselves; [compared for 50 cases](../reference/filter/README.md) from BAM files |
| Other filter | `filter_windows`, a simple CPM/sample-count rule that is not from csaw |
| Design | Full-rank numeric design with positive residual df; one or more contrasts or coefficients tested together |
| Current QL test (default) | edgeR 4.10.7 glmQLFit and glmQLFTest with robust and trended moderation, factors or offsets, fold changes shrunk with a prior count of 0.125. One constant is that of edgeR 5.0.1, unless `edger4_deviance=True` |
| Dispersion for the current test | Common dispersion of the most abundant windows, or supplied scalar/vector up to 4 |
| Trended dispersion | `estimate_dispersion_trend`, as estimateDisp; not used by the test unless passed to it |
| Legacy QL test | `method="legacy"`: nonrobust, untrended, one contrast, no shrinkage; Poisson bound; supplied dispersion or unweighted common Cox–Reid estimate. Slow: 1,000 windows took 8 to 17 seconds with an estimated dispersion |
| Region merging | Adjacent gaps in chromosome, start and end order, optional maximum width; no strand |
| Region tests | Unweighted Simes then BH, up and down counts, direction, representative and best window |
| Few replicates | A warning for two or fewer residual degrees of freedom |
| Large counts at small working dispersions | A warning, because [p-values can be badly wrong](#large-counts-at-small-working-dispersions) |
| Tagwise dispersion, observation weights, minimum fold change tests | Not available |
| Plots | `plot_ma` for fold changes against abundance, `plot_region` for counts around a region; need matplotlib, the optional extra `plot` |
| Annotation | Not available |

Three rules for correct use:

- Merge **all tested windows** by location. Merging only significant windows is invalid.
- Library sizes are numbers of mapped fragments. Counts in overlapping windows do not sum to
  a library size.
- Counts have windows in rows and samples in columns. Coordinates are zero-based and
  half-open, as in BED files.

Invalid counts, rank-deficient designs, incompatible dimensions, nonpositive
library sizes, and invalid p-values raise errors. A negative-binomial
fit that does not converge raises an error, except for
[large counts at small working dispersions](#large-counts-at-small-working-dispersions).
Where edgeR stops after a fixed number of
steps, csawpy finishes the fit with Newton's method. All-zero windows within
an informative dataset have p=1; an entirely zero dataset cannot estimate the
moderation prior and raises an error. Nonzero windows with no residual df produce
a warning and must be inspected.

The legacy common-dispersion optimizer uses all rows with at least five counts, with no
systematic subset. The current method uses the most abundant windows. From 20,000 of
these, or roughly 400,000 windows in total, it takes edgeR's evenly spaced subset.

## Not included

These are not in csawpy and are not claimed to match csaw or edgeR:

- Marking duplicates, SAM and CRAM files, and choosing the extension length from the
  reads (csaw's `correlateReads`).
- csaw `filterWindowsLocal`, `filterWindowsControl` and `filterWindowsProportion`.
- Tagwise dispersion, observation weights, `glmLRT` and `glmTreat`.
- Changes in edgeR 5 and limma 4. The reference versions are edgeR 4.10.7 and limma
  3.68.4. On [three whole genomes](../reports/genome/2026-12-23-csaw-1.48.0.md) the newer
  versions changed no call in two, and 308 of about 182,000 window calls and 33 of about
  13,500 region calls in the third.
- Strand-aware or sign-aware merging and weighted regional tests.
- Annotation and other plots than the two above.

## Reading BAM files

Files must be sorted by coordinate and indexed. Chromosomes are read one after the
other, and only the reads still waiting for their mate are kept, so memory does not grow
with the number of reads. It grows with the number of windows, and with reads whose
mate never appears. `get_pe_sizes` returns one length for each pair.

Reading stops with an error in these cases, where csaw may return partial counts:

- a damaged or cut file, including one cut exactly between two blocks. A file without the
  end-of-file marker is refused, even if it is complete. csaw accepts such files;
- a file that is not sorted, or a malformed header or record;
- a missing index, or one that does not fit. Each chromosome used must start where the one
  before it ends, and the number of reads must match the index. The age of the index is
  not checked;
- no chromosome name in common, or a name in `restrict` that a file does not have;
- `pe="both"`, `"first"` or `"second"` for a file without paired reads.

Only the chromosomes used are read, so damage elsewhere in a file is not reported.
`get_pe_sizes` reads the whole file, as csaw does, because it reports the number of all
reads.

Mates are matched by a 128-bit hash of the read name, with position, strand and read
number. Two names with the same hash at the same place would be confused. This is
possible in theory and has not been seen.

The reader runs on one thread. [Time and memory](../reports/bam/2026-12-23.md) were
measured on Linux x86-64 only. One paired-end file with 43 million mapped reads took about
four minutes of processor time and 250 MB, 1.8 times as long as csaw.

## Known limitations

### Unstable cases in edgeR's current method

Two of 196 checks of the current method [missed their limit](../reference/quasi/README.md).
With very low counts many windows have equal abundances, and p-values then depend
slightly on rounding. In edgeR, reordering such windows moved p-values by up to 0.35
percent. For data without extra variation the QL dispersion is almost zero and poorly
determined. Neither changed a call. csawpy rounds abundances to twelve decimals so that
equal windows stay equal.

Designs with a covariate can also be sensitive when a whole group has no counts in some
windows. In 2 of 12 further random designs, p-values above 1e-10 differed from edgeR by up
to 1.4e-5 and 6.2e-5 relative, with no changed call. In one of them edgeR itself moved as
much when samples were reordered. In the other edgeR was stable and csawpy was not. These
trials are not archived.

### Large counts at small working dispersions

**P-values can be badly wrong here, in csawpy and in edgeR**, far too small as well as far too
large. csawpy gives a `UserWarning`.

The test divides the dispersion by the average QL dispersion. If this working dispersion is
below 1e-4, edgeR computes the deviance with a short series, and so does csawpy. The series is
only good while the working dispersion times the count is far below one.

- In simulated data with a dispersion of 5e-5, about a third of the p-values were wrong by
  more than 1 percent at average counts of 3,000, by up to 10 times. At 30,000 most were, by
  up to 2,000 times or more, and up to 7 of about 105 calls changed. With average counts of
  300, 1 p-value of 2,000 was.
- **The column `dispersion` does not show the problem.** With default settings, it was 6e-4 to
  3e-3 in data whose dispersion falls with the count, and still up to 80 percent of the
  p-values were wrong. Look at `dispersion / attrs["average_ql_dispersion"]`.
- With a covariate, fits can stop far from the maximum there without an error.

If you get the warning, do not rely on the calls. The other windows of the data set can be
affected too. It needs windows or regions with more than 1,000 reads in a sample, and either
samples that vary hardly more than chance, such as repeated runs of one library, or a
dispersion that is too low for many windows. The real data sets tested here have working dispersions of 0.04 or
more and are not affected. [The study](../reference/deviance/README.md) has the numbers.

edgeR 4.10.7 also has a wrong constant in this series. csawpy uses the corrected one, which
does not solve the problem.

### Fits that edgeR does not finish

With a covariate or batch and a dispersion of about 0.5 or higher, or with offsets that differ
a lot between samples, edgeR can stop a fit before the maximum. It then reports a
deviance or coefficient that is not valid for that window, without a warning. csawpy
finishes these fits, so its p-values can be very different there. In an
[archived example](../reference/quasi/README.md) this concerned 3 of 300 windows, with
p-values such as 0.34 in csawpy and 0.007 in edgeR. Such a window can also shift the other
p-values slightly, by up to 0.1 percent in one trial. Dispersion estimates still use the
unfinished fits, as in edgeR.

The deviance formula of edgeR has a jump where mean times dispersion passes one million.
A fit can stop at this jump, short of the maximum, in both languages. This was seen only
with extreme simulated offsets.

### Few replicates

At FDR 0.05, at most 5 percent of data sets without any true difference should have a call.
In a [simulation](../reports/null/2026-12-23.md) with 2 against 2 samples it was 4 to 12
percent with edgeR's current method, depending on the setting, and 4 to 7 percent with the
legacy method. csawpy warns for two or fewer residual degrees of freedom but still reports
the results. More replicates did not remove the excess everywhere: with 3 against 3 samples
it was 3 to 12 percent and with 5 against 5 samples 3 to 8. R made the same calls in
the 750 data sets compared. In three of them, p-values missed the limit of the comparison, by
up to 8.1e-6 relative. Each has a window that is fitted almost exactly, and edgeR's
own p-values are about as unstable there. Real data can be worse than simulated data.

### Estimated dispersion with empty groups, legacy method

A window with zero counts in a whole group once made the common dispersion depend
on rounding. This caused the 19 deviance failures and one BH failure in the
[first NF-YA report](../reports/nfya/summary.md). After the fix for #17 the
benchmark [passes](../reports/nfya-17/summary.md) with its original budgets.

Designs with a covariate or batch term can still miss the 2e-7 + 2e-5 relative
window budget when some windows have an empty group. In the
[comparison](../reference/determinant/README.md) this affected four of eight such
datasets, with no changed calls. edgeR's own objective is not smooth there.

Decision agreement on NF-YA is weakly tested because neither tool calls any window
or region at adjusted p < 0.05. The closest margins are 0.0127 for windows and
0.0669 for regions.

### Trailing partial windows

`sliding_windows` omits windows that would extend past a chromosome end, while
csaw keeps them truncated. `reference/boundary/partial.json` tests this
difference: after dropping exactly the R windows narrower than the requested
width, the remaining counts match csaw and GenomicRanges exactly.

### Simulation error control

This applies to the legacy method. In the correlated-window simulation (`reference/simulation/README.md`), 2 of
20 all-null runs had regional calls at each merge gap. The mean regional FDP
was 0.100 ± 0.069 (Monte Carlo SE). Python and R agreed exactly, but with this
uncertainty the study does not establish regional error control.
