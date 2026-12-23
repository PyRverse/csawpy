# Provenance

The implemented algorithms were inspected and adapted from upstream source;
this is not a clean-room claim. Retained author notices are in `NOTICE`, and the
combined adaptation is distributed under GPL-3.0-only. csaw declares GPL-3 without
an "or later" grant, and the edgeR and limma terms, GPL (>= 2), permit version 3.

| Source | Pin / audited functions |
| --- | --- |
| [csaw](https://github.com/bioc/csaw/tree/ce50500871243747fae230c752dc2d4fec5093ee) | 1.46.0; mergeWindows, mergeResults, combineTests, getBestTest, normFactors, normOffsets, scaledAverage, filterWindowsGlobal; readParam, windowCounts, regionCounts, getPESizes and their internal functions for read extraction, pairing, resizing and counting (single_reads.cpp, pair_reads.cpp, intersector.cpp, get_rle_counts.cpp) |
| [metapod](https://bioconductor.org/packages/metapod/) | 1.20.0, GPL-3; groupedSimes, groupedHolmMin, countGroupedDirection, summarizeGroupedDirection |
| [edgeR](https://github.com/bioc/edgeR/tree/27ba7b39d819e68df2ecdea9f32a4b6039b2a0b5) | 4.10.7; calcNormFactors, dispCoxReid, estimateDisp, aveLogCPM, addPriorCount, mglmOneGroup, mglmLevenberg, glmQLFit, glmQLFTest, src/ql_weights.c |
| edgeR | 5.0.1; one constant of the deviance in src/compute_nbdev.c, 2/3, which 4.10.7 divides as whole numbers |
| [limma](https://bioconductor.org/packages/limma/) | 3.68.4; fitFDist and squeezeVar in legacy untrended mode, fitFDistUnequalDF1, loessFit, weightedLowess, chooseLowessSpan |
| [locfit](https://cran.r-project.org/package=locfit) | 1.5-9.12, GPL (>= 2); local constant fits |
| R stats | 4.6.1, GPL (>= 2); optimize, spline and lowess |

**Current method.** `src/csawpy/_edger/` is rewritten in NumPy from edgeR, limma,
locfit and R. It keeps their starting values, stopping rules and smoothing details.
`constants.py` holds the 2,196 Chebyshev coefficients of edgeR's `src/ql_weights.c`.
Nothing in this folder comes from csaw or metapod, so its files are offered under
GPL-3.0-or-later and can be reused under those terms. `_normalize.py` and `_regions.py`
are adapted from csaw and metapod and are GPL-3.0-only, like the package.

**Legacy method.** The NB log-link solver is a Python Fisher-scoring implementation
with step halving. It does not copy edgeR's C optimizer. Numerical comparisons are
scoped to the recorded fixtures and tolerances.

The BAM reader (`_bam.py`) was written from the
[SAM/BAM specification](https://samtools.github.io/hts-specs/). It contains no htslib or
Samtools code. The counting and pairing rules follow csaw, but csaw's loops over single
reads were replaced by operations on many reads at once.

References:

- Lun ATL, Smyth GK (2016). csaw: a Bioconductor package for differential binding
  analysis of ChIP-seq data using sliding windows. Nucleic Acids Research 44:e45.
  https://doi.org/10.1093/nar/gkv1191
- Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor package for
  differential expression analysis of digital gene expression data.
  https://doi.org/10.1093/bioinformatics/btp616
- Robinson MD, Oshlack A (2010). A scaling normalization method for differential
  expression analysis of RNA-seq data. https://doi.org/10.1186/gb-2010-11-3-r25
- Lun ATL, Chen Y, Smyth GK (2016). It's DE-licious: a recipe for differential
  expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR.
  https://doi.org/10.1007/978-1-4939-3578-9_19
- Phipson B, Lee S, Majewski IJ, Alexander WS, Smyth GK (2016). Robust hyperparameter
  estimation protects against hypervariable genes and improves power to detect
  differential expression. https://doi.org/10.1214/16-AOAS920
- Smyth GK (2004). Linear models and empirical Bayes methods for assessing
  differential expression in microarray experiments.
  https://doi.org/10.2202/1544-6115.1027

The core reference fixtures are synthetic, generated with seed 20261022. Runtime
versions and settings are recorded in `reference/provenance.json`; file hashes
are in `reference/manifest.json`. The boundary fixtures (`reference/boundary/`)
and the correlated-window simulation (`reference/simulation/`) are also
synthetic and state the R and package versions they used.

The BAM files in `reference/bam/` are synthetic. The large file comparison also uses the
first part of ENCODE file [ENCFF763VOJ](https://www.encodeproject.org/files/ENCFF763VOJ/),
a public paired-end ChIP-seq library. Only checksums and summary numbers are committed.

The NF-YA benchmark uses public mouse ChIP-seq from GEO
[GSE25532](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25532), as
prepared by Aaron Lun in chipseqDBData 1.28.0 (CC BY 4.0 package terms). The
BAM files are not redistributed. The repository has input hashes
(`reference/nfya/sha256.txt`), summary metrics (`reports/nfya/`) and, for the current
method, counts and results of chromosome 19 windows (`reference/quasi/nfya*`). Credit the data producers and the chipseqDBData author when using
these results. No patient data or private paths are committed.

The whole-genome comparison (`reference/genome/`, `reports/genome/`) uses the same NF-YA
files and these public data, of which only checksums, summary numbers and the coordinates
and p-values of 341 windows and regions are committed:

- H3K9ac ChIP-seq in mouse B cells, GEO
  [GSE38046](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38046), by
  Revilla-I-Domingo R et al. (2012), The EMBO Journal 31:3130-3146, as prepared in
  chipseqDBData.
- ATAC-seq in K562 cells with panobinostat and DMSO, from the ENCODE portal, by the
  laboratory of William Greenleaf. `reference/genome/datasets.json` has the 16 file
  accessions.
- ENCODE exclusion lists ENCFF547MET (mm10) and ENCFF356LFX (GRCh38).

The settings of the H3K9ac analysis follow the csaw book by Aaron Lun. The NF-YA analysis
uses the book's files, mapping quality and fragment length, but windows of 150 bases, not
10, and leaves marked duplicates out.
`reference/genome/cause.R` reads limma's function from an installed limma 4. No code of
edgeR 5 or limma 4 is in the repository, except for the constant named above.

The distribution scripts and their tests are adapted from PyRverse/saturna
(GPL-3.0-or-later), as noted in each file.
