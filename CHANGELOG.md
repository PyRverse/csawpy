# Changelog

## 0.2.0rc1 (not yet released)

Evidence, known failures and limits are on the [release page](docs/release-0.2.0rc1.md).

**Changed defaults. Results of `test_windows`, `analyze` and `tmm_factors` differ from
0.1.0rc2 unless the old options are named.**

- `test_windows` and `analyze` use edgeR's current quasi-likelihood method with robust
  moderation, as the csaw guide does. Before, they used edgeR's older method. P-values
  and calls can change a lot. Fold changes are now shrunk, and the table has a `logCPM`
  column. `deviance`, `df_residual` and `ql_dispersion` hold edgeR's values adjusted for
  small counts. `method="legacy"` gives the earlier numbers unchanged.
- `tmm_factors` no longer weights the log ratios, as csaw's `normFactors`.
  `weighted=True` gives the earlier factors.
- Region tables have more columns between and after the earlier ones. Select columns by
  name. Region p-values can differ from before in the last digit.

New:

- Joint tests of several coefficients or contrasts, `coef` as a short form for a
  coefficient, and offset matrices.
- `estimate_dispersion_trend`: common and trended dispersion as edgeR's `estimateDisp`.
- `filter_windows_global`: csaw's background filter. `filter_windows` is unchanged. It
  takes the results of `window_counts` directly, with their widths, fragment lengths and
  genome size, and [agrees with csaw](reference/filter/README.md) in 50 cases.
- `norm_offsets`: csaw's loess offsets.
- `plot_ma` and `plot_region`. They need matplotlib, the optional extra `plot`.
- A [tutorial](docs/tutorial.md) from BAM files to a BED file, beside the R calls.
- `merge_windows` can limit the width of regions with `max_width`.
- `combine_tests` reports up and down windows, direction and a representative window.
  `best_tests` reports the best window of each region. `merge_results` does both, and
  `BindingResult` has a `best` table.
- The current method uses the right value of a constant in the deviance that edgeR 4.10.7 has
  wrong and edgeR 5.0.1 corrected. It matters only for windows with hundreds of reads or
  more, if the dispersion divided by the average QL dispersion is below 1e-4.
  `edger4_deviance=True` gives the numbers of edgeR 4.10.7. See
  [the study](reference/deviance/README.md).
- A `UserWarning` for large counts under the same condition. P-values can be badly wrong
  there with either constant, as in edgeR. See
  [support](docs/support.md#large-counts-at-small-working-dispersions).
- Negative-binomial fits that edgeR stops before the maximum are finished, or raise an
  error, except in the case above. P-values of such windows differ from edgeR. See
  [support](docs/support.md#fits-that-edger-does-not-finish).
- A `UserWarning` for two or fewer residual degrees of freedom, such as 2 against 2
  samples. In a [simulation without true differences](reports/null/2026-12-23.md) up to 12
  percent of such data sets had a call at FDR 0.05. R made the same calls in the 750 data
  sets compared, with p-values over the limit of the comparison in three.
- [Comparison on three whole genomes](reports/genome/2026-12-23.md) from BAM files to
  regions. No call differs from Bioconductor 3.23. With
  [3.24](reports/genome/2026-12-23-csaw-1.48.0.md) one of three data sets has 341 calls
  that differ, because of changes in edgeR 5 and limma 4.
- [Comparison with R](reference/quasi/README.md) on simulated data and NF-YA. Two of 196
  checks missed their limits, by less than edgeR's own change when samples are
  reordered.
- **BAM files can be read.** `window_counts` counts reads or fragments in sliding windows
  or bins, `region_counts` counts them in given intervals, and `get_pe_sizes` returns
  fragment lengths and pairing numbers. `ReadParam` has csaw's read filters. Single-end
  and paired-end files work, sorted by coordinate and indexed. No other program or package
  is needed. Counts equal csaw [1.46.0](reports/bam/2026-12-23.md) and
  [1.48.0](reports/bam/2026-12-23-csaw-1.48.0.md) in every comparison.
  Damaged, incomplete, unsorted or wrongly indexed files raise `BamError`.
- `sliding_windows`, `count_windows` and `merge_windows` are faster for many windows. Their
  results are unchanged.
- **Labelled inputs are matched by name.** Design rows, library sizes, normalization
  factors, contrasts and per-window dispersions given as pandas objects are put in
  the order they belong in. Before, they were used by position, so a different order
  gave wrong results without an error. Different, duplicate or missing names now
  raise a `ValueError`, including pandas' default labels facing real names. Code that
  mixed named and unnamed tables must set the names or pass `to_numpy()`. Results
  for inputs already in the same order are unchanged.
- `count_windows` raises a `ValueError` if a sample has fragments but shares no
  chromosome name with the windows. It returned zeros before.
- Empty fragment tables whose `chrom` column has pandas' `string` or `category` type
  count as zero. They raised a `TypeError` before.
- pytest no longer collects `test_windows` when a test file imports it.
- New pages: [Coming from R](docs/coming-from-r.md) and
  [How results are judged against R](docs/acceptance.md). The README is shorter and lists
  what is missing near the top. Notes for developers moved to
  [CONTRIBUTING.md](CONTRIBUTING.md).

## 0.1.0rc2

- Common dispersion no longer depends on rounding when a window has no counts in
  a group. Estimates change slightly for such data. The NF-YA benchmark passes
  its original budgets (#17).
- The licence is GPL-3.0-only, because csaw is GPL-3 without an "or later" grant
  (PR #20).
- Packaging metadata and platform tests. See [docs/release-0.1.0rc2.md](docs/release-0.1.0rc2.md).

## 0.1.0rc1 (not published)

Release candidate for prepared fragments and windows, weighted TMM, legacy
nonrobust untrended edgeR QL tests and unweighted Simes/BH region tests. Not
tagged or published.

- Installed wheels and source archives are tested in clean environments
  outside the checkout, including the minimum NumPy, SciPy and pandas
  versions (#5, PR #7).
- Frozen protocol for the NF-YA chromosome 19 benchmark (#2, PR #8).
- Region membership follows csaw's adjacent-gap rule on consecutive sorted
  windows, fixing nested windows before a new region. Boundary fixtures cover
  one-base overlaps, touching ends, duplicates, gap ties and 150 seeded csaw
  cases (#9 and #1, PR #10).
- Correlated-window simulation of regional error and power against csaw and
  edgeR (#4, PR #11).
- R fixture for trailing partial windows. The difference from csaw
  windowCounts is tested by stable window ID (#1, PR #12).
- NF-YA chr19 benchmark against csaw and edgeR with machine-readable metrics
  and a grouping negative control. Two window budgets fail and are kept as a
  documented limitation (#3, PR #13).
- Traced the NF-YA common-dispersion difference to unstable Cox-Reid
  log-determinants in windows with an empty group. No runtime change (#15).
- Release evidence, support scope, provenance and notices updated (#6).

## 0.1.0a1

Initial implementation adapted from csaw 1.46.0, edgeR 4.10.7 and limma 3.68.4,
with committed R reference fixtures.
