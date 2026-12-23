# Validation and limits

This page describes version 0.2.0rc1. The [release page](release-0.2.0rc1.md) lists all
evidence and failures.

## Current workflow

The background filter, TMM factors, loess offsets, current QL test and region tables are
compared with csaw 1.46.0, edgeR 4.10.7, limma 3.68.4 and metapod 1.20.0 in
[reference/quasi](../reference/quasi/README.md). That page has the data, the limits set
beforehand, the results and the two missed checks. `python -m pytest tests/test_quasi.py`
repeats the comparison.

In a trial outside the repository, 99,454 simulated windows in 8 samples gave p-values
within 1.1e-9 relative of edgeR's, for two groups and with a covariate.

**Whole genomes.** Three public studies were run from BAM files to regions in both
languages, with [data and limits](../reference/genome/README.md) set beforehand:
[Bioconductor 3.23](../reports/genome/2026-12-23.md) passes on all three, and
[3.24](../reports/genome/2026-12-23-csaw-1.48.0.md) on one.

**False calls.** A [simulation without true differences](../reports/null/2026-12-23.md) found
more false calls than FDR 0.05 allows in 6 of 15 settings of the current method and in 2 of
9 of the legacy method. R makes the same calls in the 750
data sets compared, but p-values missed their limit in three of them.

**The deviance at small working dispersions.** csawpy uses a constant that edgeR 5.0.1 corrected.
[A study](../reference/deviance/README.md) shows what this changes, and compares both
constants with the edgeR version that has them. The comparisons with edgeR 4.10.7 above use
its constant, with `edger4_deviance=True`.

## Legacy method

The rest of this page is about `method="legacy"` and weighted TMM factors, the only
method up to version 0.1.0rc2. The scripts name these options, and their numbers have not
changed.

`reference/generate.R` generates real reference outputs from csaw 1.46.0,
edgeR 4.10.7, and limma 3.68.4 under R 4.6.1. The checked-in fixtures cover
100-window two-group, covariate, sparse/zero, and estimated-dispersion cases.
They also test TMM, common Cox–Reid dispersion, merging, Simes/BH regional tests,
and BED/GenomicRanges overlap conversion.

Tests compare intermediate deviances, posterior dispersions, prior parameters,
degrees of freedom, F statistics, p-values and adjusted p-values. Test quantities
use relative tolerance 2e-5 plus absolute 2e-7. TMM uses relative 1e-12; common
dispersion uses relative 1e-4 plus absolute 1e-6. Region probabilities use 1e-14.

Unshrunk log2 fold changes on non-boundary fits use relative 2e-5 plus absolute
2e-4: edgeR's generic GLM solver stops at a different convergence criterion than
the Python solver. The measured largest discrepancy on the covariate fixture is
about 1.14e-4 log2 units. Boundary coefficients approximate infinite effects and
are intentionally not tested as finite, identifiable quantities; their final
test statistics are compared. No universal numerical tolerance is asserted.

`python reference/compare.py` refreshes the measured JSON and Markdown report,
including decisions at FDR 0.05. Passing these fixtures establishes bounded
numerical agreement, not general biological validity. The correlated-window
simulation and the one-chromosome NF-YA benchmark below extend this evidence.
For this method, genome-wide data, donor and design robustness and independent scientific
review remain needed before a stable research release. Release evidence is
in [release-0.1.0rc1.md](release-0.1.0rc1.md).

## Reading BAM files

`reference/bam/` holds six small synthetic BAM files with csaw's results for 57 count
calls and 9 fragment length calls. `tests/test_bam_reference.py` requires equal windows,
counts, library sizes, lengths and pairing numbers. `tests/test_bam_damage.py` cuts,
changes and mislabels files. Damage that can be seen must give an error, or else the
correct result. A changed record in a block with a valid checksum can look like a real
read. For those, the tests only require that nothing crashes or hangs.

The fixtures come from csaw 1.46.0, and csaw 1.48.0 gives the same numbers. Larger files
were compared separately with [1.46.0](../reports/bam/2026-12-23.md) and
[1.48.0](../reports/bam/2026-12-23-csaw-1.48.0.md), because they are not in the
repository. See the [description and limits](../reference/bam/README.md).

## Coordinate and membership check

Run `Rscript --vanilla reference/boundary/generate.R` and
`python -m pytest -q tests/test_region_boundaries.py`. The fixture uses
GenomicRanges counts and csaw 1.46.0 membership and regional tests.
BED [9,10) maps to closed [10,10] in R. It overlaps [0,10) by one base
and only touches [10,20). Moving it one base right reverses both counts.
A 25-base chromosome with width and spacing ten gives two full windows.

`csaw::windowCounts` 1.46.0 keeps truncated windows at the end of a
chromosome. With width 150 and spacing 50 on a 1,000-base chromosome it
reports 20 windows and ends with 901-1000 and 951-1000 in R coordinates.
csawpy reports 18 and omits windows that would extend past the end, so
every window has the same width and the same chance to collect fragments.
For a parity comparison, drop R windows narrower than the requested width
and set `filter=0` so csaw keeps windows with low counts.

`Rscript --vanilla reference/boundary/partial.R` writes this intended
difference to `reference/boundary/partial.json`. It builds two temporary
single-end BAMs on chromosomes of 1,000, 260 and 100 bases and runs
`windowCounts(width=150, spacing=50, ext=110, shift=0, filter=0, bin=FALSE)`
with `readParam(pe="none", minq=NA, dedup=FALSE)`. Reads cover both strands,
a deletion, a skipped region, a soft clip and clipping at both chromosome
ends. GenomicRanges counts of the extended fragments must equal the csaw
counts before the file is written. Two runs produce identical bytes.

`tests/test_region_boundaries.py` rebuilds the fragments from the reads,
counts csawpy windows and compares them by `chrom:start-end` ID. It requires
the R windows missing from csawpy to be exactly the seven narrower than 150
bases, which hold 19 of the R counts, including both windows of the 100-base
chromosome. Every remaining window must match both count sets exactly.
A width of 149 produces windows R never reported and fails.

In chromosome, start and end order, compare each start to the immediately
preceding end. At tolerance two, [0,10), [3,5), [10,20) produce IDs 1,1,2.
The earlier running-maximum rule grouped all three and produced three
regions across the fixture instead of four. The new rule keeps the full
span of each region, even when nested windows make separate regions
overlap. A gap of exactly two joins [10,20) and [22,27). A gap of three
starts a new region. Duplicates retain distinct test IDs.

Chromosome order follows first appearance. Restore IDs to input order and
align combined tests by region ID because Python emits those rows in first
appearance order. All eight counts, region IDs and bounds must match exactly.
Compare Simes probabilities and BH at absolute tolerance 1e-14, including
two calls at adjusted p < 0.05.

`Rscript --vanilla reference/boundary/random.R` writes 150 seeded cases with
1 to 14 windows on up to four chromosomes in unsorted order, tolerances from
-8 to 7, duplicates and nested windows. The test requires the csaw IDs and
region bounds and order exactly. The earlier running-maximum rule fails it.

## NF-YA chromosome 19 benchmark

This applies `docs/nfya-protocol.md` without changing its budgets. Download
and check the inputs as the protocol describes, then run

```sh
Rscript --vanilla reference/nfya/generate.R BAM_DIR R_DIR
python reference/nfya/compare.py --input BAM_DIR --reference R_DIR --output OUT_DIR
```

`generate.R` verifies the input hashes, writes every nondefault and relevant
default argument explicitly, records versions, warnings, messages and output
hashes in `provenance.json`, and writes the per-window results outside the
repository. `compare.py` reruns the Python preparation, matches windows by
`chrom:start-end` ID in R order and samples in protocol order, and exits with
status 1 if any frozen criterion fails. Archived outputs are in
`reports/nfya/` with the R record as `r-provenance.json`.

Measured on 2026-12-17 with Python 3.11, two complete runs from new
directories gave byte-identical R outputs and reports. **Result: FAIL.**

- All 1,228,629 window counts, 6,143 bin counts, library sizes, the 2,111
  retained windows, 567 regions, their membership and bounds match exactly.
- TMM factors match exactly. Common dispersion differs by 2.7e-5 relative,
  inside its 1e-6 + 1e-4 budget.
- End to end, window deviances fail for 19 windows (largest 2.27e-5
  relative) and window BH for one window (2.45e-5 relative). F, p-values,
  QL posteriors, priors, df and nonboundary log fold changes pass.
  Five windows with all zero counts in one group are boundary fits.
- Region Simes p-values and BH pass at 2e-7 + 2e-5 relative. With R's
  window p-values, Python's aggregation matches within 1.11e-16.
- Neither language calls any window or region at adjusted p < 0.05. The
  closest margins are 0.0127 for windows and 0.0669 for regions, so the
  decision criterion is met but weakly tested on these data.

Diagnostic, not a protocol criterion: with R's dispersion and TMM factors
supplied, every window statistic agrees within 1.45e-5 relative. The
dispersion difference is within the optimizer tolerance, which the frozen
budgets allow but do not propagate. No runtime change was made. A later
[trace](../reference/common/README.md) found that unstable log-determinants
in the five boundary windows cause it. After the
[fix for #17](../reference/determinant/README.md), the same benchmark
[passes](../reports/nfya-17/summary.md) with every budget unchanged. The numbers
in this section describe the first report.
See [Known limitations](support.md#known-limitations).

The negative control keeps R's window p-values and merges with an
off-by-one rule, gap < 100 bp. It splits two R regions holding 19 windows
and changes per-window regional FDR by up to 0.33. Membership, bounds,
region count and Simes/BH checks fail as required. No call changes here
because there are none at 0.05. `tests/test_nfya_compare.py` applies the
same rule to the committed csaw boundary fixture, where it changes two
regional calls to three, and needs no BAMs.

The R comparison uses `calcNormFactors`, which edgeR 4.10.7 reports as
renamed to `normLibSizes`. csaw `normFactors` with `weighted=TRUE` gives
identical factors. Its default, `weighted=FALSE`, does not, so it is not
used. htslib reports that the BAM indexes are older than the BAMs. The
index hashes match the protocol. These results cover one chromosome and
make no biological or genome-wide claim.
