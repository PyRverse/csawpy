# Whole genome, from BAM files to regions

The complete workflow in both languages: count windows and bins, remove background,
normalize, test, and merge windows into regions. Three public studies, every
chromosome except the mitochondrial one, unplaced sequences and, for K562, which comes
from a woman, chrY.

Everything up to "Results" was written and committed before the comparison was run.

## What was known before

This is not a blind test. For NF-YA, trial scripts had already been run on the same
files, with the same settings, using csaw 1.46.0 and edgeR 4.10.7. They found the same
13,726,159 windows, 32,063 windows after the filter, 5,923 regions and 2,152 region
calls, and p-values within 3e-9 relative. Agreement on NF-YA is therefore expected. The
new run repeats this with reviewed scripts and more checks. The other two data sets had
not been used with csawpy in any form.

## Data

| Name | Study | Files |
| --- | --- | --- |
| `nfya` | NF-YA ChIP-seq in mouse, 2 embryonic stem cell against 2 terminal neuron samples, single-end | GEO GSE25532, BAM files from chipseqDBData |
| `h3k9ac` | H3K9ac ChIP-seq in mouse, 2 pro-B against 2 mature B cell samples, single-end | Revilla-I-Domingo et al. 2012, GEO GSE38046, BAM files from chipseqDBData |
| `k562` | ATAC-seq in human K562 cells, panobinostat against DMSO at 4, 12, 24 and 48 hours, 2 samples each, 16 together, paired-end | ENCODE, W. Greenleaf's laboratory, 8 experiments |

`k562` has all libraries of the panobinostat series and of the control experiments that
ENCODE names for them. ENCODE marks these libraries as having extremely low read depth,
about 0.8 to 6 million read pairs each. They are useful to compare two programs, and not
to study the drug. ENCODE had removed duplicates and poor alignments from these files.

`datasets.json` has file names, SHA-256 checksums and every setting. The files are not in
the repository. They come from ExperimentHub (`chipseqDBData`) and from
`https://www.encodeproject.org/files/ACCESSION/@@download/ACCESSION.bam`. ENCODE has no
index files, so `samtools index` makes them.

## Settings

- `nfya`: mapping quality 20, marked duplicates left out, reads extended to 110 bases, bins
  of 10,000, TMM factors. The files, mapping quality and extension are those of the csaw
  guide's first example, but the analysis is not. See the correction below.
- `h3k9ac`: as in the guide's H3K9ac chapter. Mapping quality 20, duplicates kept, a
  blacklist, reads extended to 154 bases, bins of 2,000, loess offsets in place of TMM
  factors.
- `k562`: read pairs up to 1,000 bases, mapping quality 20, a blacklist, bins of
  10,000, TMM factors. The design has a term for each time and one for the drug.

All use windows of 150 bases every 50 bases, windows with 10 or more reads, the filter at
3 times the background, edgeR's current robust quasi-likelihood test, gaps up to 100 bases
and regions up to 5,000.

**Correction after the runs.** This page had said that `nfya` is "as in the csaw guide's
first example". The settings were not changed, but that was wrong. The guide counts in
windows of **10 bases** and keeps marked duplicates. This comparison uses windows of 150
bases and leaves duplicates out, as the trial before it did. Windows of 10 bases were not
compared on a whole genome, only on [chromosome 19](../quasi/README.md).

## Limits

| Quantity | Limit |
| --- | --- |
| Windows and bins: coordinates, counts, library sizes | identical |
| Filter values | absolute 1e-10 |
| Windows kept by the filter | identical |
| TMM factors | relative 1e-12 |
| Loess offsets | absolute 1e-8 |
| Common dispersion | relative 1e-6 |
| Window and region p-values above 1e-10 | relative 1e-6 |
| Window and region p-values of 1e-10 or below | 1e-5 in log10 units |
| log2 fold change | absolute 1e-6 |
| Average log2 CPM | absolute 1e-9 |
| Regions: coordinates, numbers of windows, direction, representative and best window | identical |
| Window and region calls at FDR 0.05 | identical |
| Region p-values from R's window p-values | relative 1e-12 |

They are the limits of [reference/quasi](../quasi/README.md), with calls and regions added.
Each data set is judged as [acceptance.md](../../docs/acceptance.md) asks:

1. **Same inputs.** Python tests R's kept windows, in R's order, with R's factors or
   offsets. Python merges and combines R's window p-values.
2. **End to end.** Both start from the BAM files.
3. **Compared with R itself.** R tests its kept windows again with the samples in three
   other orders: reversed, rotated by one, and odd before even positions. TMM factors and
   offsets are computed again.

Every call that differs is listed, with the closest margins to 0.05. Time and memory are
reported without a limit.

### Bioconductor 3.24

R runs the same script again with csaw 1.48.0, edgeR 5 and limma 4, and Python is compared
with it under the same limits. csawpy follows Bioconductor 3.23, and limma 4 changed its
robust moderation, so **window p-values are expected to miss their limit**. This run
serves to list the calls that change and to find the cause. To find it, R tests the same
kept windows with each combination of the old and new edgeR and limma, with
`robust=TRUE` and `robust=FALSE`.

## Results

Added after the runs of 2026-12-23. Nothing above was changed, except the read depth of
K562, which had said "about 1 to 6 million", and the description of `nfya`, corrected
above. No limit or setting was changed.

- [Bioconductor 3.23](../../reports/genome/2026-12-23.md): **all three data sets pass**, and
  no call differs.
- [Bioconductor 3.24](../../reports/genome/2026-12-23-csaw-1.48.0.md): NF-YA passes, **H3K9ac
  and K562 fail**. In H3K9ac 308 of 182,000 window calls and 33 of 13,500 region calls
  differ. No call differs in K562. A change in limma 4 and one in edgeR 5 explain all of it.
  `versions.py` and `cause.R`, which show this, were written after the differences were
  seen.

## Reproduce

```sh
Rscript --vanilla reference/genome/run.R NAME BAM_DIR R_DIR
python reference/genome/run.py NAME BAM_DIR PY_DIR
python reference/genome/compare.py NAME R_DIR PY_DIR REPORT.json CALLS.csv

# Once with each of the four package combinations: old, limma4, edgeR5 and both
Rscript --vanilla reference/genome/versions.R NAME R_DIR VERSIONS_DIR/NAME-old.json
python reference/genome/versions.py NAME R_DIR VERSIONS_DIR VERSIONS.json CALLS.csv
Rscript --vanilla reference/genome/cause.R NAME R_DIR VERSIONS_DIR LIMMA4_FIT.R CAUSE.json
```

`NAME` is a key of `datasets.json`. Both `run` scripts check the checksums first, which is
not part of the measured time. `compare.py` ends with status 1 if a limit is missed.
`versions.R` makes the tests with other versions of edgeR and limma, chosen by `R_LIBS`.
`cause.R` says how to make `LIMMA4_FIT.R`.
