# Tutorial: from BAM files to a list of regions

This page follows the main workflow of the [csaw guide](https://bioconductor.org/books/release/csawBook/)
in Python. Each step also shows the R call that does the same. For the functions that
have no counterpart yet, see [Coming from R](coming-from-r.md).

You need csawpy 0.2.0rc1, and matplotlib for the two plots. Until this version is
released, install it from GitHub:

```sh
python -m pip install 'csawpy[plot] @ git+https://github.com/PyRverse/csawpy'
```

## Example files

With your own BAM files, skip this step. They must be sorted by coordinate and indexed,
with duplicates already marked, for example with `samtools markdup`.

Here we make six small files with single-end reads: three control and three treated
samples. There are 100 binding sites, and the first 15 are three times stronger in the
treated samples. The code writes the BAM format directly, so that no other program is
needed. You do not have to understand it.

```python
import struct
import zlib

import numpy as np

rng = np.random.default_rng(3)
chroms = {"chr1": 3_000_000, "chr2": 1_000_000}
samples = ["control-1", "control-2", "control-3", "treated-1", "treated-2", "treated-3"]
site = np.arange(100) * 40_000 + rng.integers(5_000, 35_000, 100)
strength = rng.uniform(30, 120, 100)

RECORD = np.dtype(
    [("size", "<i4"), ("chrom", "<i4"), ("start", "<i4"), ("name_length", "u1")]
    + [("quality", "u1"), ("bin", "<u2"), ("operations", "<u2"), ("flag", "<u2")]
    + [("bases", "<i4"), ("mate", "<i4", 2), ("length", "<i4"), ("name", "S10")]
    + [("cigar", "<u4"), ("sequence", "u1", 25), ("base_quality", "u1", 50)]
)


def compress(data):
    """Pack data in the blocks of a BAM file and return the start of each block."""
    packed, starts = b"", []
    for i in range(0, len(data), 60_000):
        block = data[i : i + 60_000]
        engine = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = engine.compress(block) + engine.flush()
        starts.append(len(packed))
        packed += bytes.fromhex("1f8b08040000000000ff060042430200")
        packed += struct.pack("<H", len(body) + 25) + body
        packed += struct.pack("<II", zlib.crc32(block), len(block))
    end = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    return packed + end, starts


def write_bam(path, fragments):
    """Write one read of 50 bases for each fragment, and an index."""
    fragments = np.sort(fragments)
    reverse = rng.random(len(fragments)) < 0.5
    place = np.where(reverse, fragments + 60, fragments)
    place = np.sort(place * 2 + reverse)  # The strand travels in the last bit.
    on_second = place // 2 >= chroms["chr1"]
    reads = np.zeros(len(place), RECORD)
    reads["size"], reads["name_length"] = RECORD.itemsize - 4, 10
    reads["chrom"] = on_second
    reads["start"] = place // 2 - on_second * chroms["chr1"]
    reads["quality"], reads["flag"] = 40, 16 * (place % 2)
    reads["operations"], reads["cigar"], reads["bases"] = 1, 50 << 4, 50
    reads["mate"], reads["base_quality"], reads["sequence"] = -1, 30, 0x11
    reads["name"] = [f"r{i:08d}" for i in range(len(reads))]
    head = b"BAM\x01" + struct.pack("<ii", 0, len(chroms))
    for name, size in chroms.items():
        head += struct.pack("<i", 5) + name.encode() + b"\0" + struct.pack("<i", size)
    packed, starts = compress(head + reads.tobytes())
    index = b"BAI\x01" + struct.pack("<i", len(chroms))
    first = 0
    for n in np.bincount(on_second, minlength=2):
        ends = [len(head) + RECORD.itemsize * i for i in (first, first + n)]
        ends = [starts[e // 60_000] << 16 | e % 60_000 for e in ends]
        index += struct.pack("<iIi2Q", 2, 0, 1, *ends)
        index += struct.pack("<Ii4Q", 37450, 2, *ends, n, 0) + struct.pack("<i", 0)
        first += n
    with open(path, "wb") as bam, open(f"{path}.bai", "wb") as bai:
        bam.write(packed)
        bai.write(index)


for sample in samples:
    change = np.where((np.arange(100) < 15) & sample.startswith("treated"), 3, 1)
    level = strength * change * rng.gamma(20, 1 / 20, 100)
    bound = np.repeat(site, rng.poisson(level))
    bound = rng.normal(bound, 80).astype(int)
    background = rng.integers(0, 3_990_000, 8_000)
    fragments = np.concatenate([bound, background])
    # No fragment may cross from one chromosome to the other.
    fragments = fragments[abs(fragments - 3_000_000) > 200]
    write_bam(f"{sample}.bam", fragments)
```

## 1. Count reads in windows

```python
import csawpy as cs

files = {sample: f"{sample}.bam" for sample in samples}
param = cs.ReadParam(minq=20, dedup=True)
data = cs.window_counts(files, width=150, ext=110, param=param)
print(len(data.windows), "windows")
print(data.library_sizes)
```

```r
param <- readParam(minq=20, dedup=TRUE)
data <- windowCounts(files, width=150, ext=110, param=param)
```

```text
1366 windows
```

- `width` is the window size. A window of 150 bases starts every 50 bases. Use about 10
  for transcription factors with sharp peaks and 150 for histone marks.
- `ext` is the average fragment length, to which reads are extended. csaw estimates it
  with `correlateReads`, which csawpy does not have. Take it from your library
  preparation or from another program, such as MACS3 `predictd`.
- `minq=20` leaves out reads that map poorly, and `dedup=True` marked duplicates.
- Windows with fewer than 10 reads in all samples together are left out.

For paired-end data use `cs.ReadParam(pe="both", max_frag=400)`. No `ext` is needed then.
To leave out a blacklist, pass a table with `chrom`, `start` and `end` as `discard`.

`data.counts` has a row for each window and a column for each sample. `data.windows` has
their positions, counted from zero, with the end not included, as in BED files.

## 2. Remove windows without binding

Most windows hold only background. Counts in large bins show how high it is. Keep
windows at three times the background or more:

```python
bins = cs.window_counts(files, width=10_000, bin=True, param=param)
stat = cs.filter_windows_global(data, bins)
keep = stat["filter"] > np.log2(3)
print(keep.sum(), "windows kept")
```

```r
bins <- windowCounts(files, bin=TRUE, width=10000, param=param)
stat <- filterWindowsGlobal(data, bins)
keep <- stat$filter > log2(3)
```

```text
999 windows kept
```

Pass the two results themselves, and not only their tables of counts. They know the
widths, fragment lengths and genome size that the comparison needs.

The filter must not look at the groups. Do not choose windows by their fold change or
p-value.

## 3. Normalize

Factors from the bins correct for differences in composition between the libraries:

```python
import pandas as pd

factors = pd.Series(cs.tmm_factors(bins.counts, bins.library_sizes), index=samples)
```

```r
kept <- normFactors(bins, se.out=data[keep, ])
```

If the plot below shows a cloud that bends, use offsets instead, and pass
`offsets=offsets` in place of `norm_factors` in the next step:

```python
offsets = cs.norm_offsets(data.counts[keep], data.library_sizes)
```

```r
kept <- normOffsets(data[keep, ])
```

In R, start this alternative from `data` too, and not from the result of `normFactors`.
Factors that the object still holds would change the p-values.

Factors from bins keep a real global change in binding visible. Offsets remove it.

## 4. Test windows and merge them into regions

```python
design = pd.DataFrame({"control": 1, "treated": [0, 0, 0, 1, 1, 1]}, index=samples)
result = cs.analyze(
    data.counts[keep],
    data.windows[keep],
    design,
    coef="treated",
    library_sizes=data.library_sizes,
    norm_factors=factors,
    merge_gap=100,
    max_width=5_000,
)
regions = result.regions
called = regions[regions.FDR <= 0.05]
print(len(regions), "regions tested")
print(len(called), "regions called")
print(
    called[["chrom", "start", "end", "num_tests", "direction", "PValue", "FDR"]].head()
)
```

```r
y <- asDGEList(kept)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design, robust=TRUE)
tested <- glmQLFTest(fit, coef=2)
merged <- mergeResults(kept, tested$table, tol=100,
                       merge.args=list(max.width=5000))
```

```text
100 regions tested
15 regions called
```

- `result.windows` has the test of each window. `result.regions` has one p-value for
  each region, which combines those of its windows. `FDR` is corrected for all regions.
  Report regions, not windows.
- `direction` says if the windows behind the p-value go up, down or both ways.
- `result.best` has the strongest window of each region. Its `rep_logFC` is a good
  fold change to report.
- `merge_gap` joins windows at most 100 bases apart. `max_width` splits very long regions.

For other comparisons give `contrast`, a list with one number for each column of the
design. Add columns to the design for batches or pairs.

**Use at least three samples in each group, and more if you can.** See how often
[studies without any difference](../reports/null/2026-12-23.md) gave false calls.

## 5. Look at the result

```python
import matplotlib

matplotlib.use("Agg")  # Only needed without a screen.
ax = cs.plot_ma(result.windows)
ax.figure.savefig("ma.png", dpi=100)
```

![Fold change against abundance](images/ma.png)

Unchanged windows should lie around zero from left to right. Here the group on top are
the 15 sites that change.

For the counts around the best region, count again without the filter for low counts,
which leaves gaps:

```python
best = regions.loc[regions.PValue.idxmin()]
near = cs.ReadParam(minq=20, dedup=True, restrict=best.chrom)
every = cs.window_counts(files, width=150, ext=110, filter=0, param=near)
figure = cs.plot_region(every, best)
figure.savefig("region.png", dpi=100)
```

![Counts around a region](images/region.png)

Library sizes come from the chromosomes in `restrict` only, so the heights here are reads
per million on this chromosome.

## 6. Write a BED file

A BED file opens in genome browsers such as IGV. Its score must be a whole number from 0
to 1,000. Here it is -10 times the log10 of the FDR:

```python
bed = called[["chrom", "start", "end"]].copy()
bed["name"] = called.direction + "_" + called.region_id.astype(str)
bed["score"] = (-10 * np.log10(called.FDR)).clip(0, 1000).round().astype(int)
bed.to_csv("regions.bed", sep="\t", header=False, index=False)
regions.to_csv("regions.csv", index=False)
```

```r
rtracklayer::export(merged$regions[merged$combined$FDR <= 0.05], "regions.bed")
```

## What this page does not cover

- **Annotation.** csawpy does not say which genes are near a region. Use the BED file with
  another tool, for example `bedtools closest`.
- **Fragment length**, local and control filters, and tests in genes or called peaks.
- **Whether a result can be trusted.** The same numbers as R do not make a call right.
  See [How results are judged against R](acceptance.md) and
  [Known limitations](support.md#known-limitations).
