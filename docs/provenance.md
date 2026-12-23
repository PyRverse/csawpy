# Provenance

The implemented algorithms were inspected and adapted from upstream source;
this is not a clean-room claim. Retained author notices are in `NOTICE`, and the
combined adaptation is distributed under GPL-3.0-only. csaw declares GPL-3 without
an "or later" grant, and the edgeR and limma terms, GPL (>= 2), permit version 3.

| Source | Pin / audited functions |
| --- | --- |
| [csaw](https://github.com/bioc/csaw/tree/ce50500871243747fae230c752dc2d4fec5093ee) | 1.46.0; mergeWindows, combineTests, readParam, windowCounts, regionCounts, getPESizes and their internal functions for read extraction, pairing, resizing and counting (single_reads.cpp, pair_reads.cpp, intersector.cpp, get_rle_counts.cpp) |
| [edgeR](https://github.com/bioc/edgeR/tree/27ba7b39d819e68df2ecdea9f32a4b6039b2a0b5) | 4.10.7; calcNormFactors, dispCoxReid, glmQLFit, glmQLFTest |
| [limma](https://bioconductor.org/packages/limma/) | Runtime 3.68.4; fitFDist, squeezeVar, legacy untrended mode |

The BAM reader (`_bam.py`) was written from the
[SAM/BAM specification](https://samtools.github.io/hts-specs/). It contains no htslib or
Samtools code. The counting and pairing rules follow csaw, but csaw's loops over single
reads were replaced by operations on many reads at once.

The NB log-link solver is a Python Fisher-scoring implementation with step
halving. It does not copy edgeR's C optimizer. Numerical comparisons are scoped
to the recorded fixtures and tolerances. Region p-values implement the
unweighted Simes procedure; no metapod source is redistributed.

References:

- Lun ATL, Smyth GK (2016). csaw: a Bioconductor package for differential binding
  analysis of ChIP-seq data using sliding windows. Nucleic Acids Research 44:e45.
  https://doi.org/10.1093/nar/gkv1191
- Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor package for
  differential expression analysis of digital gene expression data.
  https://doi.org/10.1093/bioinformatics/btp616
- Robinson MD, Oshlack A (2010). A scaling normalization method for differential
  expression analysis of RNA-seq data. https://doi.org/10.1186/gb-2010-11-3-r25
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
BAM files and per-window derived data are not redistributed. Only input hashes
(`reference/nfya/sha256.txt`) and summary metrics (`reports/nfya/`) are
committed. Credit the data producers and the chipseqDBData author when using
these results. No patient data or private paths are committed.

The distribution scripts and their tests are adapted from PyRverse/saturna
(GPL-3.0-or-later), as noted in each file.
