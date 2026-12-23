# Supported surface

Release 0.1.0rc2 covers prepared fragments and windows, weighted TMM, legacy
nonrobust untrended edgeR QL tests and unweighted Simes/BH region tests. The
evidence is reviewed in [release-0.1.0rc2.md](release-0.1.0rc2.md). See also
[Coming from R](coming-from-r.md) for each csaw function and
[How results are judged against R](acceptance.md). Label matching and the chromosome
name check are newer than this release.

| Operation | Status and boundary |
| --- | --- |
| Count fragment/window overlaps | Implemented, integer counts; BED half-open intervals; GenomicRanges reference checked |
| Chromosome names | A sample with fragments but no chromosome name in common with the windows raises an error; an empty sample counts as zero |
| Sample, coefficient and window labels | pandas labels are matched by name; different, duplicate or missing names raise an error; plain arrays are used by position |
| Generate sliding windows | Implemented; complete windows only, no trailing short window (csaw windowCounts keeps truncated ones; R fixture checks the difference) |
| TMM normalization | Weighted TMM, edgeR reference checked; estimate from background bins |
| Abundance filtering | Simple CPM/sample-count rule; not csaw filterWindowsGlobal |
| NB dispersion | Supplied scalar/vector, or unweighted common Cox–Reid estimate on all eligible features |
| GLM | Full-rank numeric design with positive residual df, one numeric contrast |
| QL tests | Legacy, nonrobust, untrended, no coefficient shrinkage; Poisson bound |
| Region merging | Adjacent gaps in chromosome, start and end order, no strand or maximum-width split |
| Region tests | Unweighted Simes then BH; no direction/representative-test summaries |
| Current edgeR v4 default QL | Deferred; never silently substituted |
| Robust moderation, tagwise/trended dispersion, weights | Deferred |
| BAM I/O, annotation, plots | Deferred; preprocessed fragments/counts accepted |

Invalid counts, rank-deficient designs, incompatible dimensions, nonpositive
library sizes, and invalid p-values raise errors. Numerical nonconvergence raises
an error rather than returning a successful-looking test. All-zero windows within
an informative dataset have p=1; an entirely zero dataset cannot estimate the
moderation prior and raises an error. Nonzero windows with no residual df produce
a warning and must be inspected.

The common-dispersion optimizer uses all rows with at least five counts, with no
systematic subset. Default R csaw workflows often use more elaborate filtering,
normalization, dispersion, and robust QL options. A result under this explicitly
supported model is not a claim of equivalence to every csaw workflow.

## Outside the release scope

These are not part of 0.1.0rc2 and are not claimed to match csaw or edgeR:

- BAM or SAM reading, read extension, duplicate and MAPQ filtering, and
  paired-end mate reconstruction. `reference/nfya/check.py` is optional
  benchmark tooling that calls samtools, not package API.
- Truncated windows at chromosome ends, which csaw windowCounts keeps.
- csaw `filterWindowsGlobal`, `filterWindowsLocal` and other background filters.
- The edgeR v4 default QL method, robust or abundance-trended moderation,
  trended or tagwise dispersion, observation weights and coefficient shrinkage.
- Multi-degree-of-freedom tests and more than one contrast per call.
- Strand-aware merging, maximum-width splitting, weighted regional tests and
  direction or representative-window summaries.
- Annotation, plotting, blacklists and genome-wide workflows.

## Known limitations

### Estimated dispersion with empty groups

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

In the correlated-window simulation (`reference/simulation/README.md`), 2 of
20 all-null runs had regional calls at each merge gap. The mean regional FDP
was 0.100 ± 0.069 (Monte Carlo SE). Python and R agreed exactly, but with this
uncertainty the study does not establish regional error control.
