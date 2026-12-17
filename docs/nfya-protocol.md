# NF-YA chromosome 19 protocol

Freeze this plan before fitting. Use mouse NF-YA ChIP-seq from
[GSE25532](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25532)
and Aaron Lun's [chipseqDBData 1.28.0](https://bioconductor.org/packages/3.23/data/experiment/html/chipseqDBData.html)
(NF-YA resource 1.0.0, CC BY 4.0 package terms). Credit the data producers
and respect the [GEO terms](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html).
Keep the BAMs, indexes and derived data outside the repository.

| Group | GEO | SRA | Retained chr19 fragments |
| --- | --- | --- | ---: |
| Embryonic stem cells | GSM632038 | SRR074398 | 318901 |
| Embryonic stem cells | GSM632039 | SRR074399 | 302174 |
| Terminal neurons | GSM632057 | SRR074417 | 406345 |
| Terminal neurons | GSM632058 | SRR074418 | 481115 |

Use this order and two biological replicate libraries per state. The preparation
record lists one run per library, without technical splits. Exclude input
SRR074401, other targets and cell states. Donor pairing and batch effects
cannot be resolved here. Differentiation and processing effects may coincide.
Limit inference to a reproducibility comparison on one chromosome.

## Input check

Use Python with the package installed, samtools 1.25 and about 5 GB for inputs.
The public ExperimentHub files have SHA-256 hashes in `reference/nfya/sha256.txt`.

```sh
work=$(mktemp -d)
base=https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/chipseqDBData/nfya/1.0.0
while read -r digest file
do
  curl -fL "$base/$file" -o "$work/$file" || exit 1
done < reference/nfya/sha256.txt
python reference/nfya/check.py "$work"
```

The package's make-data-nfya script uses Rsubread unique alignments to mm10,
coordinate sorting and Picard duplicate marking. Keep primary mapped single-end
chr19 reads with MAPQ ≥20 and no QC failure, duplicate or supplementary flag.
Extend each aligned 5′ base to 110 bp in strand direction. Reverse ends include
reference-consuming CIGAR operations. Clip fragments at both chromosome
ends, as csaw windowCounts does. No retained read overlaps the first 300
or last 366 bases of chr19 in these libraries, so clipping changes no
count here. Check forward and reverse examples at zero and the clipping
rule. Represent BED [start, end) as [start+1, end] in GRanges. Count each
fragment once per overlapping interval. Removing duplicates and omitting a
blacklist are choices for this benchmark. They were not checked against
the csaw book workflow for these data.

On 61,431,566 bases, generate full 150 bp windows every 50 bp and disjoint
full 10 kb background bins from zero. Use all 6,143 bins. Of 1,228,629 windows
keep the 2,111 with ≥20 CPM in at least two libraries using retained fragment
totals above. The checker writes these ordered windows and bins with counts.
BAM preparation is optional benchmark tooling outside the package API.

For the R reference, count chr19 with `windowCounts(width=150, spacing=50,
ext=110, filter=0)` and `readParam(minq=20, dedup=TRUE, restrict="chr19")`.
Require its totals to equal the fragment counts above. csaw keeps truncated
trailing windows, so drop the three windows narrower than 150 bp. Count bins
with the same call and `width=10000, spacing=10000`, then drop the one
trailing bin narrower than 10 kb. Do not use `bin=TRUE`, which counts each
read once by its 5′ end instead of counting extended fragments. Apply the
CPM filter above in both languages, not csaw's default `filter=10`.

## Frozen model and comparison

Use R 4.6.1, csaw 1.46.0, edgeR 4.10.7 and limma 3.68.4. Require identical
overlap counts, order, filters, membership and region bounds. Use weighted
TMM on background counts with the listed library sizes. Apply log(size ×
factor) offsets. Fit intercept and neuron indicator with contrast (0, 1).
Estimate common Cox–Reid dispersion on all retained rows with total ≥5,
without subsampling. Use legacy QL, no trend, robust moderation or coefficient
shrinkage, and enable the Poisson bound. Record warnings and failed fits.

Apply BH over retained windows. Separately merge retained windows with
csaw's adjacent-gap rule. Sort by start and end. A window joins the current
region when its start is at most 100 bp past the preceding window's end.
Use no width split. Use unweighted Simes then BH across regions. Require
identical adjusted p < 0.05 decisions for each family and report counts,
closest margins and discordant IDs.

Use existing absolute plus relative budgets against R. TMM uses 1e-12
relative, dispersion 1e-6 + 1e-4 relative and nonboundary log2 fold
changes 2e-4 + 2e-5 relative. Compare window statistics and end-to-end
probabilities within 2e-7 + 2e-5 relative. Also check region aggregation
with identical input p-values at 1e-14 absolute. Keep boundary estimates
and failures visible. No genome-wide or biological calibration claim.
