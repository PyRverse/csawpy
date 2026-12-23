# Supported surface

Release 0.1.0rc2 covers prepared fragments and windows, weighted TMM, legacy
nonrobust untrended edgeR QL tests and unweighted Simes/BH region tests. The
evidence is reviewed in [release-0.1.0rc2.md](release-0.1.0rc2.md). See also
[Coming from R](coming-from-r.md) for each csaw function and
[How results are judged against R](acceptance.md). Label matching, the chromosome
name check and reading BAM files are newer than this release.

| Operation | Status and boundary |
| --- | --- |
| Read BAM files | Sorted by coordinate, with a `.bai` or `.csi` index. Needs no other program or package. No CRAM and no remote files |
| Windows, bins, regions and fragment lengths from BAM files | Implemented for single-end and paired-end reads, with csaw's filters; [exact comparison with csaw](../reports/bam/2026-12-23.md) |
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
| Annotation, plots | Deferred |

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

- BAM reading and counting. It is available after 0.1.0rc2, as described below.
- Marking duplicates, SAM and CRAM files, and choosing the extension length from the
  reads (csaw's `correlateReads`).
- Truncated windows at chromosome ends, which csaw windowCounts keeps. After
  0.1.0rc2, `window_counts(partial=True)` returns them.
- csaw `filterWindowsGlobal`, `filterWindowsLocal` and other background filters.
- The edgeR v4 default QL method, robust or abundance-trended moderation,
  trended or tagwise dispersion, observation weights and coefficient shrinkage.
- Multi-degree-of-freedom tests and more than one contrast per call.
- Strand-aware merging, maximum-width splitting, weighted regional tests and
  direction or representative-window summaries.
- Annotation, plotting and genome-wide workflows.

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
