# Supported surface

Release 0.1.0rc1 covers prepared fragments and windows, weighted TMM, legacy
nonrobust untrended edgeR QL tests and unweighted Simes/BH region tests. The
evidence is reviewed in [release-0.1.0rc1.md](release-0.1.0rc1.md).

| Operation | Status and boundary |
| --- | --- |
| Count fragment/window overlaps | Implemented, integer counts; BED half-open intervals; GenomicRanges reference checked |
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

These are not part of 0.1.0rc1 and are not claimed to match csaw or edgeR:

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

### NF-YA chr19 window statistics

The NF-YA chromosome 19 benchmark (`docs/nfya-protocol.md`, archived in
`reports/nfya/`) fails two frozen window budgets of 2e-7 + 2e-5 relative.
Window deviance fails for 19 windows, at most 2.27e-5 relative, and window
BH fails for one window, 2.45e-5 relative. The common dispersion is
0.0511933 in R and 0.0511947 in Python. That is 2.7e-5 relative, within its
own 1e-6 + 1e-4 budget. With R's dispersion and TMM factors supplied, all
window statistics agree within 1.45e-5 relative.

The [dispersion trace](../reference/common/README.md) (#15) found the cause. Five
windows have zero counts in one group, and csawpy's Cox-Reid log-determinant is
numerically unstable there. Without them the two estimates agree within 1e-8
relative. A separate fix is recommended.

Counts, region membership, TMM factors, Simes/BH and decisions agree. Neither
language calls any window or region at adjusted p < 0.05. The closest margins
are 0.0127 for windows and 0.0669 for regions, so decision parity is only
weakly tested. The budgets and the failing report are kept.

Maintainer scope decision, 2026-12-17: this is a documented limitation, with
no runtime change.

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
