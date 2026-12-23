# Coming from R

This page compares csawpy with csaw 1.46.0 (Bioconductor 3.23). csawpy is an
independent port. It covers a small part of csaw, and none of csaw's functions is
covered completely.

- **supported**: same calculation and same defaults. No function has this status yet.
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
| `combineTests` | `combine_tests` | partial | Unweighted Simes and BH. No weights, direction or representative window |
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
| `filterWindowsGlobal` | none | missing | `filter_windows` is not a replacement |
| `filterWindowsLocal` | none | missing | |
| `filterWindowsProportion` | none | missing | |
| `findMaxima` | none | missing | |
| `findOverlapsList` | none | missing | |
| `getBestOverlaps` | none | missing | |
| `getBestTest` | none | missing | |
| `getPESizes` | none | missing | |
| `getWidths` | none | missing | |
| `maximizeCcf` | none | missing | |
| `mergeResults` | `analyze` | partial | Also runs the window tests. No best window and no maximum width |
| `mergeResultsList` | none | missing | |
| `mergeWindows` | `merge_windows` | partial | No `signs`, `max.width` or strand option |
| `mergeWindowsList` | none | missing | |
| `minimalTests` | none | missing | |
| `mixedClusters` | none | missing | Deprecated in csaw |
| `mixedOverlaps` | none | missing | |
| `mixedTests` | none | missing | |
| `normFactors` | `tmm_factors` | different | Always weighted. csaw's default is `weighted=FALSE` |
| `normOffsets` | none | missing | |
| `overlapResults` | none | missing | |
| `overlapResultsList` | none | missing | |
| `profileSites` | none | missing | |
| `readParam` | none | missing | Filter reads before making fragment tables |
| `reform` | none | missing | |
| `regionCounts` | `count_windows` | partial | Counts prepared fragments in any intervals. No BAM input or totals |
| `scaleControlFilter` | none | missing | |
| `scaledAverage` | none | missing | |
| `strandedCounts` | none | missing | |
| `summitOverlaps` | none | missing | |
| `upweightSummit` | none | missing | |
| `windowCounts` | `sliding_windows`, `count_windows` | partial | Prepared fragments only. No BAM input, read extension, filter or totals |
| `wwhm` | none | missing | |

csaw also exports the `readParam` class and its `$`, `show` and `reform` methods.
They have no counterpart.

`filter_windows` is **not** a csaw filter, although the names are close. It keeps
windows that reach a CPM in a number of samples. csaw's `filterWindowsGlobal`
compares each window with the background in large bins.

## edgeR functions used in csaw workflows

| edgeR 4.10.7 | csawpy | Status | Notes |
| --- | --- | --- | --- |
| `calcNormFactors`, `normLibSizes` | `tmm_factors` | partial | Weighted TMM only |
| `dispCoxReid` | `estimate_dispersion` | partial | No weights or offset matrix |
| `estimateDisp` | none | missing | No trended or tagwise dispersion |
| `glmQLFit`, `glmQLFTest` | `test_windows` | partial | Only `legacy=TRUE`, `abundance.trend=FALSE`, `robust=FALSE`, `prior.count=0`, one contrast |
| `glmFit`, `glmLRT` | none | missing | |

## Main differences

**Test method.** The csaw book fits `glmQLFit(y, design, robust=TRUE)`, which uses
edgeR's current quasi-likelihood method. csawpy only has the older one, without a
trend or robust moderation. The calls can differ a lot. In a trial on 2,111 NF-YA
windows, edgeR 4.10.7 called 329 windows at FDR 0.05 with its default method and
none with the older method. csawpy also called none. With a filter closer to the
book's, 158 and 140 windows were called, 137 of them shared. These trial runs are
not archived in the repository, and nobody knows which calls are correct.

**Input.** csaw reads BAM files and keeps the results in one object. csawpy takes
fragments as DataFrames with `chrom`, `start` and `end`, and passes counts, design
and library sizes as separate arguments. Library sizes must be given. They are the
fragment totals that `windowCounts` calls `totals`.

**Coordinates.** csawpy uses zero-based, half-open intervals. The R range 901-1000
is `start=900, end=1000`.

**Sample names.** This is newer than 0.1.0rc2, which uses every input by position.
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
- `tmm_factors` returns a plain array in the order of its counts columns. Use
  `pd.Series(factors, index=counts.columns)` to keep the names.

**Chromosome names.** `count_windows` raises an error if a sample has fragments but
shares no chromosome name with the windows, such as `1` against `chr1`. Names that
match only in part are not reported. This check is also newer than 0.1.0rc2.

**Defaults.**

| Setting | csaw or edgeR | csawpy |
| --- | --- | --- |
| Window width | Equal to the spacing, 50 | 150, with spacing 50 |
| Read extension | 100 | None. Extend fragments first |
| Low-count filter while counting | Sum of at least 10 | None |
| Windows at a chromosome end | Kept, cut short | Left out |
| TMM weighting | Off in `normFactors` | On |
| Merge distance | Must be given | 100 |
| Rows for the common dispersion | All with at least 5 counts. From 20,000 rows, a subset of 10,000 to 14,999 | All with at least 5 counts |
| Fold change shrinkage | `prior.count=0.125` | None |

**Output.** `test_windows` returns `logFC`, `F`, `PValue` and `FDR` with the
dispersion and moderation values, but no `logCPM`. In R, `FDR` comes from `topTags`.
Region tables have `num_tests`, `PValue` and `FDR`. They lack csaw's counts of up and
down windows, direction and representative window. Missing region IDs or p-values
raise an error.

## Other Python tools

Checked in December 2026. Names, versions and features may have changed.

- **edgeR's current test:** [edgePython](https://github.com/pachterlab/edgePython) and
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
