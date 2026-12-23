# csawpy

**Window-based differential binding in Python.** Pronounced “seesaw pie”.

Part of [PyRverse](https://github.com/PyRverse). Version 0.1.0rc2 is a **release
candidate of a partial native port** of a specified csaw/edgeR workflow. Python
analyses require no R runtime. The supported workflow has R-generated reference
tests, a correlated-window simulation and a one-chromosome NF-YA ChIP-seq
benchmark, with failures and exclusions listed in the
[release evidence](https://github.com/PyRverse/csawpy/blob/main/docs/release-0.1.0rc2.md). It has not had independent
scientific review or genome-wide validation.

## What works and what is missing

csawpy is an independent port. The authors of csaw did not make or endorse it. It
follows csaw 1.46.0 and edgeR 4.10.7 (Bioconductor 3.23).

It can count reads from BAM files in windows, compute weighted TMM factors, test
windows with one contrast, merge them into regions and combine their p-values. It
cannot replace csaw for a normal analysis yet:

- **Reading BAM files is new.** It is not in version 0.1.0rc2. The counts equal csaw's in
  [every comparison so far](https://github.com/PyRverse/csawpy/blob/main/reports/bam/2026-12-23.md).
  Duplicates must be marked beforehand. CRAM is not supported.
- **It uses edgeR's older quasi-likelihood method**, not the current robust one that
  the csaw guide uses. The two can call different windows.
- **It is slow for whole genomes.** With an estimated dispersion, 1,000 windows took
  8 to 17 seconds on a busy machine. A genome can have hundreds of thousands.
- **csaw's filters, loess offsets and full region tables are missing.**
  `filter_windows` is a simple CPM rule, not a csaw filter.
- **False positives are possible in small studies.** In a pilot with 50 simulated
  data sets of 2 against 2 samples and no true difference, 6 had at least one call
  at FDR 0.05. edgeR had the same 6 with the same older method and 11 with its
  version 4 default. The pilot is too small to show which method is better or that
  errors are controlled. Matching R does not prove a call right.

The speed figure and the pilot are trial runs. They are not archived in the
repository.

See [Coming from R](https://github.com/PyRverse/csawpy/blob/main/docs/coming-from-r.md)
for every csaw function, and
[How results are judged against R](https://github.com/PyRverse/csawpy/blob/main/docs/acceptance.md).

## Install and run

```sh
python -m pip install csawpy==0.1.0rc2
```

Python 3.11 or newer is required.

```python
import numpy as np
import pandas as pd
import csawpy as cs

counts = np.array(
    [
        [50, 60, 120, 130],
        [40, 45, 90, 95],
        [100, 90, 95, 100],
        [70, 75, 68, 72],
        [30, 35, 32, 34],
        [80, 85, 78, 83],
    ]
)
windows = pd.DataFrame(
    {
        "chrom": ["chr1"] * 6,
        "start": [0, 50, 500, 550, 1000, 1050],
        "end": [150, 200, 650, 700, 1150, 1200],
    }
)
design = np.column_stack([np.ones(4), [0, 0, 1, 1]])
result = cs.analyze(
    counts,
    windows,
    design,
    contrast=[0, 1],
    library_sizes=[1_000_000] * 4,
    dispersion=0.1,
)
print(result.regions[["chrom", "start", "end", "PValue", "FDR"]])
```

The example uses a supplied NB dispersion of 0.1 for illustration. Omitting it
estimates a common Cox–Reid dispersion. Select an appropriate design, dispersion
strategy, and abundance filter for the experiment before interpreting results.

## Count reads from BAM files

The files must be sorted by coordinate and indexed. No other program is needed, on any
system. This is newer than version 0.1.0rc2.

```python
import csawpy as cs

files = {
    "control-1": "control-1.bam",
    "control-2": "control-2.bam",
    "treated-1": "treated-1.bam",
    "treated-2": "treated-2.bam",
}
param = cs.ReadParam(minq=20, dedup=True)
data = cs.window_counts(files, width=150, ext=110, param=param)
background = cs.window_counts(files, width=10_000, bin=True, param=param)
factors = cs.tmm_factors(background.counts, library_sizes=background.library_sizes)
result = cs.analyze(
    data.counts,
    data.windows,
    design=[[1, 0], [1, 0], [1, 1], [1, 1]],
    contrast=[0, 1],
    library_sizes=data.library_sizes,
    norm_factors=factors,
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
2. Compute `tmm_factors` on background bins and pass the resulting factors with
   mapped-fragment library sizes. Counts in overlapping windows do not sum to a
   library size. `filter_windows` provides a simple CPM filter.
3. Call `test_windows` or `analyze` with a numeric design and one contrast.
4. Merge **all tested windows** by location and combine their evidence using
   Simes, then BH across regions. Clustering only significant windows is invalid.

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

The QL implementation targets **edgeR's legacy mode**, with `robust=FALSE`,
`abundance.trend=FALSE`, `prior.count=0`, and the Poisson lower bound enabled.
This is a supported older model in current edgeR, not its v4 default. Log fold
changes are unshrunk. Scalar or per-window NB dispersions are accepted; automatic
estimation currently supplies a common dispersion only.

Current limitations include csaw global background filtering, robust/abundance-trended moderation, edgeR v4 adjusted
deviances, tagwise dispersion estimation, multi-df tests, weighted regional
tests, strand-aware merging, and max-width clustering. See
[the support matrix](https://github.com/PyRverse/csawpy/blob/main/docs/support.md) and [validation](https://github.com/PyRverse/csawpy/blob/main/docs/validation.md).

## Development

```sh
python -m pip install -e '.[dev]'
python -m pytest
python -m ruff check .
python -m build
python examples/quickstart.py
python reference/compare.py
```

Regenerate reference data with `Rscript reference/generate.R reference` in the
pinned R environment described in `reference/provenance.json`. R is required
only for regenerating reference outputs, not for ordinary testing or use.

GNU GPL-3.0-only. Original method authors are credited in [NOTICE](https://github.com/PyRverse/csawpy/blob/main/NOTICE)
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
