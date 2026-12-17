# Validation and limits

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
numerical agreement, not general biological validity. Broad null/power studies,
real ChIP-seq datasets, donor/design robustness, and independent scientific
review remain needed before a stable research release.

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
two calls at adjusted p < 0.05. Maximum-width splitting remains unsupported.

`Rscript --vanilla reference/boundary/random.R` writes 150 seeded cases with
1 to 14 windows on up to four chromosomes in unsorted order, tolerances from
-8 to 7, duplicates and nested windows. The test requires the csaw IDs and
region bounds and order exactly. The earlier running-maximum rule fails it.
