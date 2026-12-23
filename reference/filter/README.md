# Background filter with counts from BAM files

`filterWindowsGlobal` of csaw 1.46.0, called with the results of `windowCounts` and
`regionCounts` for the synthetic files in [reference/bam](../bam/README.md). It takes
widths, fragment lengths and the size of the genome from these objects.
`cs.filter_windows_global(data, bins)` has to do the same.

The cases cover single and paired reads, unextended and resized reads, windows and bins
cut short by a chromosome end, bins with and without the empty ones, shifted windows,
windows of more than 21 widths, given regions, and the windows as their own background.

## Limits

Written before the Python results were seen. Abundances, background levels and filter
values agree within 1e-10, the limit used in [reference/quasi](../quasi/README.md). They
do not change after the results are seen. Counts and windows must be equal, which
`tests/test_bam_reference.py` already checks for most of them.

Python uses `partial=True` here, because csaw keeps windows cut short by a chromosome
end.

## Files

- `generate.R` writes `expected.json.gz`: `Rscript --vanilla reference/filter/generate.R`
- `tests/test_filter_counts.py` makes the comparison.

## Result

All 50 cases were within the limit when they were first compared.
