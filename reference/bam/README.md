# BAM reading and counting compared with csaw

The BAM files here are synthetic. `simulate.py` writes them with fixed seeds, and
`generate.R` indexes them with Rsamtools and runs csaw on them:

```sh
python reference/bam/simulate.py
Rscript --vanilla reference/bam/generate.R
```

`paired-htslib.bam` holds the reads of `paired-a.bam`, sorted and written again by
Rsamtools, so that the reader also sees a file made by htslib. Sorting changes the order
of reads at one position. Pairs that share a name and a position are then matched
differently, so csaw's results for the two files differ a little. `discard.csv` is the blacklist, with
zero-based, half-open intervals.

The files include duplicates, secondary, supplementary and quality-failed reads,
every CIGAR operation, unmapped reads placed at a position, missing mates, wrong mate
fields, pairs on two chromosomes, pairs that start at one position, repeated read
names and names of 254 characters. `edges.bam` has reads of no length around a
blacklisted interval, and mean read lengths that end in one half. Two files use very small blocks, so that records
and pairs are split between them.

## Limits, set before the comparison

There is no tolerance. For each call in `expected.json`:

- The windows must be the same set, compared by chromosome, start and end. Row order
  is not compared, because csaw's depends on the locale.
- Every count, library size, extension length and rounded mean read or fragment
  length must be equal.
- Fragment lengths must be equal after sorting, and so must all six pairing numbers.

`tests/test_bam_reference.py` checks this, also with every block read separately.
The counting code had matched csaw on other simulated files before these limits were
written, so they describe what was expected.

## Large files

`large.R` and `compare_large.py` run the same calls in csaw and csawpy on real files,
which are not in the repository. A JSON file names the files, their SHA-256 sums and the
calls. The limits are the same: every window, count, library size, fragment length and
pairing number must be equal. Time and memory are recorded, without a limit. The dated
reports are in `reports/bam/`. `intervals.py` writes the made-up regions and the mouse
blacklist.

## Bioconductor 3.24

[acceptance.md](../../docs/acceptance.md) asks for a comparison of new file readers with
csaw 1.48.0. The limits are the same and were written down before the runs: csaw 1.48.0
must give every number in `expected.json`, and csawpy must equal csaw 1.48.0 in every
call on the large files.

```sh
Rscript --vanilla reference/bam/generate.R OTHER.json
python reference/bam/compare_versions.py OTHER.json REPORT.json
```
