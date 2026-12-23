# csawpy

csawpy finds regions where protein binding or chromatin accessibility differs between
groups of ChIP-seq or ATAC-seq samples. It is a Python port of a part of the Bioconductor
package [csaw](https://bioconductor.org/packages/csaw/), with the statistical test of
edgeR, and it needs no R. It counts reads from BAM files in windows, removes background,
normalizes, tests each window and combines the windows into regions. The name is pronounced
"seesaw pie".

This is version **0.2.0rc1**, a release candidate that is not yet released. csawpy belongs
to [PyRverse](https://github.com/PyRverse). It is an independent project, not made or
endorsed by the authors of csaw, and no independent statistician has reviewed it.

## What is missing

- Local and control filters, weighted region tests, annotation, and an estimate of the
  fragment length. [Coming from R](https://github.com/PyRverse/csawpy/blob/main/docs/coming-from-r.md)
  lists every csaw function.
- Marking duplicates, and reading CRAM files. Duplicates must be marked beforehand.
- edgeR's tagwise dispersions, observation weights and tests against a minimum fold change.
- The newest Bioconductor. csawpy follows csaw 1.46.0 and edgeR 4.10.7 from Bioconductor
  3.23, except for [one corrected constant](https://github.com/PyRverse/csawpy/blob/main/reference/deviance/README.md).
  3.24 gave
  [other calls](https://github.com/PyRverse/csawpy/blob/main/reports/genome/2026-12-23-csaw-1.48.0.md)
  for 308 windows and 33 regions in one of three studies.
- Exact agreement with R in every case. On three whole genomes
  [no call differed](https://github.com/PyRverse/csawpy/blob/main/reports/genome/2026-12-23.md),
  but some comparisons
  [missed their limits](https://github.com/PyRverse/csawpy/blob/main/docs/release-0.2.0rc1.md#known-failures).

## Small studies

**False positives can be more common than the FDR says, in csawpy as in R.** In
[simulated data without any difference](https://github.com/PyRverse/csawpy/blob/main/reports/null/2026-12-23.md),
3 to 12 percent of data sets had a call at FDR 0.05. At most 5 percent should. With 2
against 2 samples it was 4 to 12 percent, and more replicates did not always help. Use at
least three samples in each group. csawpy warns if two or fewer residual degrees of freedom
are left. A result that matches R is not proof that it is right.

## Install

Python 3.11 or newer is required. Until 0.2.0rc1 is released, install it from GitHub:

```sh
python -m pip install "csawpy @ git+https://github.com/PyRverse/csawpy"
```

The version on PyPI, 0.1.0rc2, cannot read BAM files, uses edgeR's older test, and matches
samples by position and not by name. The examples below need 0.2.0rc1.

The two plots also need matplotlib, version 3.8 or newer.

## First example

This simulates counts in place of real ones.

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

## From BAM files

The files must be sorted by coordinate and indexed.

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

For paired-end data use `cs.ReadParam(pe="both", max_frag=400)` and leave out `ext`. The
[tutorial](https://github.com/PyRverse/csawpy/blob/main/docs/tutorial.md) explains each step,
from BAM files to a BED file, with the R calls beside the Python ones.

## More

- [Tutorial](https://github.com/PyRverse/csawpy/blob/main/docs/tutorial.md)
- [Coming from R](https://github.com/PyRverse/csawpy/blob/main/docs/coming-from-r.md):
  functions, defaults and differences
- [What is supported, and known limitations](https://github.com/PyRverse/csawpy/blob/main/docs/support.md)
- [How results are judged against R](https://github.com/PyRverse/csawpy/blob/main/docs/acceptance.md)
  and [all evidence for 0.2.0rc1](https://github.com/PyRverse/csawpy/blob/main/docs/release-0.2.0rc1.md)
- [Changelog](https://github.com/PyRverse/csawpy/blob/main/CHANGELOG.md) and
  [contributing](https://github.com/PyRverse/csawpy/blob/main/CONTRIBUTING.md)

csawpy is licensed under **GPL-3.0-only**, like csaw. The files in `src/csawpy/_edger`, which
use only edgeR, limma, locfit and R, are also offered under GPL-3.0-or-later. See
[NOTICE](https://github.com/PyRverse/csawpy/blob/main/NOTICE) and
[provenance](https://github.com/PyRverse/csawpy/blob/main/docs/provenance.md). Please cite
the original methods.
