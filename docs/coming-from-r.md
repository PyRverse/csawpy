# Coming from R

This page compares csawpy with csaw 1.46.0 (Bioconductor 3.23). BAM counting was also
compared with 1.48.0 (Bioconductor 3.24). csawpy is an independent port. It covers a part
of csaw.

This page describes version 0.2.0rc1. Version 0.1.0rc2 lacks most of it.

- **supported**: same calculation and same defaults, within tested limits.
- **different**: does the same job, but the defaults give other results.
- **partial**: agrees with csaw for the options it has. Other options are missing.
- **missing**: no counterpart.

## Exported functions

These are all 53 functions exported by csaw 1.46.0.

| csaw | csawpy | Status | Notes |
| --- | --- | --- | --- |
| `asDGEList` | none | missing | Pass counts, library sizes and factors as arguments |
| `calculateCPM` | none | missing | |
| `checkBimodality` | none | missing | |
| `clusterFDR` | none | missing | |
| `clusterWindows` | none | missing | |
| `clusterWindowsList` | none | missing | |
| `combineOverlaps` | none | missing | |
| `combineTests` | `combine_tests` | partial | No weights. The threshold for `num_up` and `num_down` is fixed at 0.05 |
| `consolidateOverlaps` | none | missing | Defunct in csaw |
| `consolidateTests` | none | missing | Defunct in csaw |
| `consolidateWindows` | none | missing | Defunct in csaw |
| `controlClusterFDR` | none | missing | |
| `correlateReads` | none | missing | Fragment length must come from another tool |
| `csawUsersGuide` | none | missing | Opens the csaw book |
| `detailRanges` | none | missing | |
| `empiricalFDR` | none | missing | |
| `empiricalOverlaps` | none | missing | |
| `extractReads` | none | missing | |
| `filterWindows` | none | missing | Defunct in csaw. `filter_windows` is a different filter |
| `filterWindowsControl` | none | missing | |
| `filterWindowsGlobal` | `filter_windows_global` | supported | Give it the results of `window_counts`, as in csaw. For plain tables of counts, widths, fragment lengths and genome size are arguments, and bins in which each read was counted once need `background_fragment_length=1` |
| `filterWindowsLocal` | none | missing | |
| `filterWindowsProportion` | none | missing | |
| `findMaxima` | none | missing | |
| `findOverlapsList` | none | missing | |
| `getBestOverlaps` | none | missing | |
| `getBestTest` | `best_tests` | partial | No weights |
| `getPESizes` | `get_pe_sizes` | supported | Lengths are sorted. csaw's order has no meaning |
| `getWidths` | none | missing | |
| `maximizeCcf` | none | missing | |
| `mergeResults` | `merge_results`, `analyze` | partial | `analyze` also runs the window tests. No weights, `signs` or strand option |
| `mergeResultsList` | none | missing | |
| `mergeWindows` | `merge_windows` | partial | No `signs` or strand option |
| `mergeWindowsList` | none | missing | |
| `minimalTests` | none | missing | |
| `mixedClusters` | none | missing | Deprecated in csaw |
| `mixedOverlaps` | none | missing | |
| `mixedTests` | none | missing | |
| `normFactors` | `tmm_factors` | supported | `weighted=TRUE` is `weighted=True` |
| `normOffsets` | `norm_offsets` | supported | |
| `overlapResults` | none | missing | |
| `overlapResultsList` | none | missing | |
| `profileSites` | none | missing | |
| `readParam` | `ReadParam` | partial | Same settings and defaults, except `forward=NULL`, which only `strandedCounts` uses |
| `reform` | none | missing | |
| `regionCounts` | `region_counts` | supported | `count_windows` does the same for prepared fragments |
| `scaleControlFilter` | none | missing | |
| `scaledAverage` | none | missing | |
| `strandedCounts` | none | missing | |
| `summitOverlaps` | none | missing | |
| `upweightSummit` | none | missing | |
| `windowCounts` | `window_counts` | different | Leaves out windows cut short by a chromosome end. `partial=True` gives csaw's windows. For prepared fragments use `sliding_windows` and `count_windows` |
| `wwhm` | none | missing | |

csaw also exports the `readParam` class and its `$`, `show` and `reform` methods. Use
attributes such as `param.minq`, and `dataclasses.replace(param, minq=20)` instead of
`reform`.

`filter_windows` is **not** a csaw filter, although the names are close. It keeps
windows that reach a CPM in a number of samples. csaw's `filterWindowsGlobal`
compares each window with the background in large bins.

## edgeR functions used in csaw workflows

| edgeR 4.10.7 | csawpy | Status | Notes |
| --- | --- | --- | --- |
| `calcNormFactors`, `normLibSizes` | `tmm_factors` | different | TMM only. edgeR's default is `weighted=True` here |
| `dispCoxReid` | `estimate_dispersion` | partial | No weights or offset matrix |
| `estimateDisp` | `estimate_dispersion_trend` | partial | No tagwise dispersions, weights or offsets |
| `glmQLFit`, `glmQLFTest` | `test_windows` | partial | `robust=TRUE` is the default, as in the csaw guide. No weights. `edger4_deviance=True` gives the deviance of 4.10.7, see below. `method="legacy"` has only `abundance.trend=FALSE`, `robust=FALSE`, `prior.count=0` |
| `glmFit`, `glmLRT`, `glmTreat` | none | missing | |

## Main differences

**Test method.** `test_windows` runs `estimateDisp`, `glmQLFit(y, design, robust=TRUE)`
and `glmQLFTest`, as the csaw book does. On NF-YA chromosome 19 it calls the same 158 of
716 windows as edgeR. Version 0.1.0rc2 used edgeR's older method, which is still there as
`method="legacy"`. The two can differ a lot. In a trial on 2,111 NF-YA windows, edgeR
called 317 windows with its current method and `robust=TRUE`, and none with the older one. The trial is not
archived in the repository, and nobody knows which calls are correct.

**A corrected constant.** edgeR 4.10.7 has a mistake in the deviance, which edgeR 5.0.1
corrected. csawpy uses the right value. Results change only if the dispersion divided by the
average QL dispersion is below 1e-4 and windows have hundreds of reads or more. P-values
[can be badly wrong](support.md#large-counts-at-small-working-dispersions) there in all
versions, and csawpy gives a warning.
`edger4_deviance=True` in `test_windows`, `analyze` and `estimate_dispersion_trend` gives the
numbers of edgeR 4.10.7. [Details](../reference/deviance/README.md).

**Background bins.** csaw counts each read in one bin only, but counts a fragment in
every window it touches. `filter_windows_global(data, bins)` knows this from the results
of `window_counts`. If you pass tables such as `bins.counts` instead, add
`background_fragment_length=1`. The default for tables assumes that a fragment is counted
in every bin it touches, as `count_windows` does. The wrong choice gives no error: on
NF-YA chromosome 19 it keeps 721 windows, not 716.

csaw always counts windows and bins cut short by a chromosome end as part of the genome.
csawpy does so with `partial=True`. Without it, these windows are not in the results, and
the size of the genome is the number of complete windows. The median background can then
differ slightly from csaw's.

**Supplied dispersions.** With `dispersion` given, `test_windows` computes abundances at
a dispersion of 0.05, as edgeR does for a `DGEList` without estimated dispersions. After
`estimateDisp`, edgeR keeps the abundances from there. Passing the trended dispersion to
the test therefore gives p-values up to 2 percent away from
`glmQLFit(y, design, dispersion=y$trended.dispersion)` in one simulated data set.

**Input.** csaw keeps counts, windows and totals in one object. `window_counts` and
`region_counts` also return one object. `filter_windows_global` and `plot_region` take
it as it is, but the other functions take its parts:
`result.counts`, `result.windows` and `result.library_sizes`, which csaw calls
`totals`. You can also pass your own fragments as DataFrames with `chrom`, `start` and
`end` to `count_windows`. Library sizes must then be given. Reading BAM files needs
0.2.0rc1.

| R | Python |
| --- | --- |
| `readParam(pe="both", max.frag=400, minq=20, dedup=TRUE)` | `cs.ReadParam(pe="both", max_frag=400, minq=20, dedup=True)` |
| `windowCounts(files, width=150, ext=110, param=param)` | `cs.window_counts(files, width=150, ext=110, param=param)` |
| `ext=list(c(100, NA), 200)` | `ext=[100, None], final_ext=200` |
| `windowCounts(files, bin=TRUE, width=10000, param=param)` | `cs.window_counts(files, bin=True, width=10000, param=param)` |
| `getPESizes(file, param)$sizes` | `cs.get_pe_sizes(file, param).sizes` |
| `filterWindowsGlobal(data, bins)$filter` | `cs.filter_windows_global(data, bins)["filter"]` |

The [tutorial](tutorial.md) shows the whole workflow in both languages.

**Which reads count.** The rules are csaw's, and some are easy to miss:

- Duplicates must be marked in the file before. `dedup=True` only leaves them out.
- Without `minq`, reads that failed quality checks are counted. So are unmapped reads
  that the aligner placed next to their mate.
- `pe="none"` counts both reads of a pair, which counts most fragments twice. Use
  `pe="both"` for paired-end data.
- A read in the blacklist `discard` is left out only if its whole alignment lies in one
  interval. Read extension does not matter, and touching intervals are not joined.
- Pairs are found by name, position, strand and read number. The "proper pair" flag is
  not used. Pairs longer than `max_frag` are left out.

**Chromosome order.** csaw sorts chromosomes by name, and the order depends on the
locale of the R session. csawpy keeps the order in the header of the first BAM file, on
every system. Compare results by coordinates and not by row number.

**Coordinates.** csawpy uses zero-based, half-open intervals. The R range 901-1000
is `start=900, end=1000`.

**Sample names.** This needs 0.2.0rc1. Version 0.1.0rc2 uses every input by position.
Counts, design, library sizes and factors are matched by name when
they carry labels:

- A labelled input with the same names in another order is put in the order of the
  counts columns. Different, duplicate or missing names raise an error.
- The labels 0, 1, 2, ... that pandas adds by default are not names. If one side has
  them and the other has real names, an error is raised, because nothing shows that
  the orders agree. Set the names, or call `to_numpy()` to match by position. If both
  sides have these labels, they match.
- Plain arrays and lists are used by position. If counts is a plain array, the
  labelled inputs must agree with each other in names and order.
- A contrast Series is matched to the design columns, and a dispersion Series to the
  window labels of counts.
- An offsets DataFrame is matched to counts on both rows and columns.
- Width Series in `filter_windows_global` are matched to the rows of the count tables.
- `tmm_factors` returns a plain array in the order of its counts columns. Use
  `pd.Series(factors, index=counts.columns)` to keep the names.

**Chromosome names.** `count_windows` raises an error if a sample has fragments but
shares no chromosome name with the windows, such as `1` against `chr1`. Names that
match only in part are not reported. This check also needs 0.2.0rc1.
`window_counts` and `region_counts` raise the same kind of error, and warn if the files
list different chromosomes. If a chromosome used has another length in one of the files,
they raise an error. csaw warns and uses the shorter length. Regions whose chromosomes
are only left out by `restrict` get zero counts, as in csaw, with a warning.

**Defaults.**

| Setting | csaw or edgeR | csawpy |
| --- | --- | --- |
| Window width | Equal to the spacing, 50 | The same in `window_counts`. 150 in `sliding_windows` |
| Read extension | 100 | The same in `window_counts`. None in `count_windows` |
| Low-count filter while counting | Sum of at least 10 | The same in `window_counts`. None in `count_windows` |
| Windows at a chromosome end | Kept, cut short | Left out, unless `partial=True` in `window_counts` |
| Merge distance | Must be given | 100 |
| Robust moderation | `robust=FALSE` in edgeR, `TRUE` in the csaw guide | On |
| Rows for the common dispersion, `method="legacy"` | All with at least 5 counts. From 20,000 rows, a subset of 10,000 to 14,999 | All with at least 5 counts |
| Fold change shrinkage, `method="legacy"` | `prior.count=0.125` | None |

**Output.** `test_windows` returns `logFC`, `logCPM`, `F`, `PValue` and `FDR` with the
dispersion and moderation values. In R, `FDR` comes from `topTags`. Region tables use the
names `num_tests`, `num_up`, `num_down`, `direction`, `rep_test` and `rep_logFC`.
`rep_test` counts from zero, not one. Missing region IDs or p-values raise an error.

**Small studies.** `test_windows` warns if two or fewer residual degrees of freedom are
left. edgeR does not.

## Other Python tools

Checked in December 2026. Names, versions and features may have changed.

- **edgeR's test for other data:** [edgePython](https://github.com/pachterlab/edgePython) and
  pyedger are ports that stayed close to edgeR in trial runs.
  [edger-official](https://github.com/SmythLab/edger-official) comes from the edgeR
  authors, needs Python 3.13, and had a ready-made wheel only for Linux x86-64. We
  have not run it.
- **Counting reads:** [deepTools](https://github.com/deeptools/deepTools) counts reads
  from BAM files in bins. It does not follow csaw's rules. We have not run it.
- **Testing called peaks:** pydiffbind works in the style of DiffBind and tests with
  PyDESeq2. We have not run it.

We found no other Python port of csaw. The PyPI project named `csaw` is unrelated.
To use all of csaw from Python, call R, for example through rpy2.
