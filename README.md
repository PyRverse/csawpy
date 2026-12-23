# csawpy

**Window-based differential binding in Python.** Pronounced “seesaw pie”.

Part of [PyRverse](https://github.com/PyRverse). Version 0.1.0rc2 is a **release
candidate of a partial native port** of a specified csaw/edgeR workflow. Python
analyses require no R runtime. The supported workflow has R-generated reference
tests, simulations and comparisons on three whole genomes, with failures and exclusions
listed in [the evidence so far](https://github.com/PyRverse/csawpy/blob/main/docs/acceptance.md)
and the [release evidence](https://github.com/PyRverse/csawpy/blob/main/docs/release-0.1.0rc2.md).
It has not had independent scientific review.

## What works and what is missing

csawpy is an independent port. The authors of csaw did not make or endorse it. It
follows csaw 1.46.0 and edgeR 4.10.7 (Bioconductor 3.23).

From BAM files to region tables it follows the steps and defaults of the csaw guide:
counting in windows, background filter, TMM factors or loess offsets, edgeR's current
robust quasi-likelihood (QL) test, and region tables. It cannot replace csaw for a normal
analysis yet:

- **Most of this is new.** It is not in version 0.1.0rc2. Duplicates must be marked
  beforehand. CRAM is not supported.
- **False positives can be more common than the FDR says.** In
  [simulated data without any difference](https://github.com/PyRverse/csawpy/blob/main/reports/null/2026-12-23.md),
  3 to 12 percent of data sets had a call at FDR 0.05 with edgeR's current method. At most
  5 percent should. With 2 against 2 samples it was 4 to 12 percent, and more replicates
  did not always help. R made the same calls in the 750 data sets compared, but in three
  of them p-values missed the limit set for the comparison. csawpy warns about designs with
  very few replicates.
- **Some csaw functions are missing**, such as local and control filters, weighted
  region tests and annotation.

**Three whole genomes were compared from BAM files to regions**, and csawpy and R made
[the same calls in all of them](https://github.com/PyRverse/csawpy/blob/main/reports/genome/2026-12-23.md):
NF-YA (2 against 2 samples, 2,152 regions), H3K9ac (2 against 2, 13,537 regions) and
paired-end ATAC-seq (8 against 8, 327 regions), all with windows of 150 bases. This shows agreement with csaw on three
studies. It does not show that the calls are true. The newer
[Bioconductor 3.24](https://github.com/PyRverse/csawpy/blob/main/reports/genome/2026-12-23-csaw-1.48.0.md)
gives other calls for 308 windows and 33 regions of the H3K9ac data, because edgeR and
limma changed.

In [196 checks against R](https://github.com/PyRverse/csawpy/blob/main/reference/quasi/README.md),
two missed their limit, by less than edgeR's own change when samples are reordered.

From BAM files to regions, csawpy took 5 to 17 minutes of processor time for these
genomes, 0.9 to 1.8 times as much as R, and 0.8 to 2.6 GB of memory, 0.4 to 0.8 times as
much. This was one run each on a busy machine.

**The defaults have changed since version 0.1.0rc2.** That version used edgeR's older
QL method and weighted TMM factors. `method="legacy"` and `tmm_factors(weighted=True)`
give the old results.

See [Coming from R](https://github.com/PyRverse/csawpy/blob/main/docs/coming-from-r.md)
for every csaw function, and
[How results are judged against R](https://github.com/PyRverse/csawpy/blob/main/docs/acceptance.md).

## Install and run

```sh
python -m pip install csawpy==0.1.0rc2
```

Python 3.11 or newer is required.

The example needs the version in this repository, not 0.1.0rc2. It simulates counts in
place of real ones.

```python
import numpy as np
import pandas as pd
import csawpy as cs

# 5,000 windows in 3 control and 3 treated samples. Windows 100 to 119 change.
rng = np.random.default_rng(1)
names = ["c1", "c2", "c3", "t1", "t2", "t3"]
windows = cs.sliding_windows({"chr1": 250_100}, width=150, spacing=50)
mean = np.full((len(windows), 6), 2.0)
mean[::20] = mean[1::20] = 30
mean[100:120] = [20, 20, 20, 80, 80, 80]
counts = pd.DataFrame(rng.negative_binomial(20, 20 / (20 + mean)), columns=names)
bins = pd.DataFrame(rng.poisson(40, (50, 6)), columns=names)
library_sizes = pd.Series(1_000_000, index=names)

# Keep windows at 3 times the background or more.
stat = cs.filter_windows_global(
    counts,
    bins,
    library_sizes,
    genome_rows=len(bins),
    width=150,
    background_width=5_000,
    fragment_length=100,
)
keep = stat["filter"] > np.log2(3)

design = pd.DataFrame({"control": 1, "treated": [0, 0, 0, 1, 1, 1]}, index=names)
result = cs.analyze(
    counts[keep],
    windows[keep],
    design,
    coef="treated",
    library_sizes=library_sizes,
    norm_factors=pd.Series(cs.tmm_factors(bins, library_sizes), index=names),
    merge_gap=100,
    max_width=5_000,
)
columns = ["chrom", "start", "end", "num_tests", "direction", "PValue", "FDR"]
print(result.regions.sort_values("PValue")[columns].head())
```

The [tutorial](https://github.com/PyRverse/csawpy/blob/main/docs/tutorial.md) goes from
BAM files to a BED file, with the R calls beside the Python ones.

## Count reads from BAM files

The files must be sorted by coordinate and indexed. No other program is needed, on any
system. This is newer than version 0.1.0rc2.

```python
import numpy as np
import pandas as pd
import csawpy as cs

files = {
    f"{group}-{i}": f"{group}-{i}.bam"
    for group in ("control", "treated")
    for i in (1, 2, 3)
}
param = cs.ReadParam(minq=20, dedup=True)
data = cs.window_counts(files, width=150, ext=110, param=param)
bins = cs.window_counts(files, width=10_000, bin=True, param=param)

# Keep windows at 3 times the background or more.
stat = cs.filter_windows_global(data, bins)
keep = stat["filter"] > np.log2(3)

factors = cs.tmm_factors(bins.counts, bins.library_sizes)
design = pd.DataFrame({"control": 1, "treated": [0, 0, 0, 1, 1, 1]}, index=list(files))
result = cs.analyze(
    data.counts[keep],
    data.windows[keep],
    design,
    coef="treated",
    library_sizes=data.library_sizes,
    norm_factors=pd.Series(factors, index=list(files)),
    merge_gap=100,
    max_width=5_000,
)
```

For paired-end data use `cs.ReadParam(pe="both", max_frag=400)`, which counts each pair
as one fragment. `cs.get_pe_sizes("sample.bam")` returns the fragment lengths, to choose
`max_frag`. `cs.region_counts` counts in regions of your own.

Windows that a chromosome end cuts short are left out, unless `partial=True`. Without
`minq`, unmapped reads placed next to their mate are counted, as in csaw. See
[which reads count](https://github.com/PyRverse/csawpy/blob/main/docs/coming-from-r.md#main-differences).
Damaged or incomplete files raise an error.

## Supported workflow

1. Count reads with `window_counts`. Or supply mapped, filtered fragments as BED-style
   `chrom/start/end` DataFrames and count overlaps with `count_windows`, or supply
   prepared window counts.
2. Keep windows above the background with `filter_windows_global(data, bins)`, where both
   are results of `window_counts`. With your own tables of counts you must describe them.
   For bins in which each read was counted once, set `background_fragment_length=1`.
   `filter_windows` is a simple CPM rule and not a csaw filter.
3. Compute `tmm_factors` on the bins, or `norm_offsets` on the kept windows if log
   ratios change with abundance. Pass mapped-fragment library sizes. Counts in
   overlapping windows do not sum to a library size.
4. Call `analyze`, or `test_windows` and then `merge_results`. Merge **all tested
   windows** by location. Merging only significant windows is invalid.
5. Look at the result with `plot_ma` and `plot_region`, which need matplotlib:
   `python -m pip install 'csawpy[plot]'`.

Coordinates are zero-based, half-open. Counts have windows in rows and samples
in columns. `region_ids` correspond to input window order, including unsorted
input.

Samples are matched by name when counts is a DataFrame and the design is a DataFrame,
or library sizes and factors are Series. Another order is corrected. Different,
duplicate or missing names raise an error, and so do pandas' default labels 0, 1, 2,
... facing real names. A contrast Series is matched to the design columns. Plain
arrays and lists are used by position, so check their order. `tmm_factors` returns a
plain array in the order of its counts columns. **Version 0.1.0rc2 does not do this:
it uses every input by position.**
[Details](https://github.com/PyRverse/csawpy/blob/main/docs/coming-from-r.md#main-differences).

## Statistical contract

The default test follows edgeR 4.10.7: `estimateDisp`, `glmQLFit(robust=TRUE)` and
`glmQLFTest`. The dispersion is a common one from the most abundant windows, or given
by the user. Log2 fold changes are shrunk with a prior count of 0.125.

`method="legacy"` targets edgeR with `legacy=TRUE`, `robust=FALSE`,
`abundance.trend=FALSE`, `prior.count=0`, and the Poisson lower bound enabled. Its fold
changes are not shrunk. It is slow: with an estimated dispersion, 1,000 windows took
8 to 17 seconds.

Neither method has observation weights, tagwise dispersions or tests against a minimum
fold change. See
[the support matrix](https://github.com/PyRverse/csawpy/blob/main/docs/support.md) and [validation](https://github.com/PyRverse/csawpy/blob/main/docs/validation.md).

## Development

```sh
python -m pip install -e '.[dev]'
python -m pytest
python -m ruff check .
python -m build
python examples/quickstart.py
python reference/compare.py
python reference/quasi/compare.py results.csv
```

Regenerate reference data with `Rscript reference/generate.R reference` in the
pinned R environment described in `reference/provenance.json`. R is required
only for regenerating reference outputs, not for ordinary testing or use.

GNU GPL-3.0-only. The files in `src/csawpy/_edger`, which use only edgeR, limma, locfit
and R, are also offered under GPL-3.0-or-later. Original method authors are credited in [NOTICE](https://github.com/PyRverse/csawpy/blob/main/NOTICE)
and [provenance](https://github.com/PyRverse/csawpy/blob/main/docs/provenance.md). PyRverse is independent of Bioconductor and
the original package maintainers.

## Test an installed build

Start in a clean Git checkout with the development dependencies installed and
an empty `dist/`. Run `python -m build` and `bash scripts/check_distributions.sh`.
On Python 3.11, repeat with
`bash scripts/check_distributions.sh numpy==1.26.0 scipy==1.11.0 pandas==2.1.0`.

Each archive is installed into a fresh temporary environment outside the
checkout. The check verifies the installed version, import location and
quickstart region counts, coordinates and FDR decisions.
CI keeps installation logs in the `installed-<version>` artifacts.

Stage intended new files before running the archive check. It compares
the source distribution with the Git file list and the wheel with package
files, license texts and metadata. Contents must match the Git index, so
build before `python reference/compare.py` rewrites the tracked reports.
Review tracked inputs for redistribution rights and sensitive data.
Automated path checks cannot establish either.
