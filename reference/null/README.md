# False calls without true differences

How often does the workflow report something when nothing differs? All samples of a data
set come from the same distribution, so every call is false.

This page, up to "Result", was written and committed before the study was run. Eleven
data sets with other numbers (900000 and higher) were used to try the scripts and measure
their speed. None had a false call. Two of them were also compared with R and agreed.
They are not part of the study.

## Data

Each data set is one chromosome with a binding site in every 50,000 bases. For each
sample, fragments of 110 bases are placed around the sites and at random as background,
about 20 in every 10,000 bases. The average number at a site follows a log-normal
distribution with median 30. Sequencing depth varies between samples from 0.7 to 1.4.

The level of a site varies between samples with a gamma distribution. All windows of a
site share this level, as they do in real data. On top of it come Poisson counts, so the
counts of a site are negative binomial. Windows of 150 bases every 50 bases overlap, and
one fragment is counted in several windows.

| Scenario | Sites | Dispersion | Methods | Data sets for each design |
| --- | ---: | --- | --- | ---: |
| `varying` (main) | 80 | differs between sites, around 0.07 (scaled inverse chi-square, 20 df) | current and legacy | 500 |
| `constant` | 80 | 0.07 at every site | current | 500 |
| `large` | 2,000 | as `varying` | current | 200 |
| `rough` (added later) | 80 | 0.04 + 0.5 / mean of the site, and differs more between sites (10 df) | current and legacy | 500 |
| `layout` (added last) | 200 | as `rough` | current and legacy | 500 |

Designs are 2 against 2, 3 against 3 and 5 against 5 samples. `large` has fewer data sets
because of its running time. The legacy method is too slow for it.

A dispersion of 0.07 is a typical value for ChIP-seq in the csaw guide. The other numbers
are choices of this project, not estimates from a study. The simulation has no batch
effects, no differences in enrichment quality and no outlier samples, which real studies
do have. Real error rates can therefore be higher.

**Addition.** `rough` was added on 2026-12-23, when the first 85 data sets of `varying`
had been made and the first 50, with 2 against 2 samples, had been looked at. One of
them had a false call. An earlier pilot had found many more, 11 in 50. It had used
stronger and more variable differences between samples, above all at weak sites. `rough`
has the dispersions of that pilot, so that this study does not replace it with an easier
case. It has the same number of data sets, analysis and measures as `varying`, and was
committed before it was run.

**Second addition.** `layout` was added on the same day, after the results of all other
scenarios had been seen. In `rough`, 41 of 500 data sets with 2 against 2 samples had a
false call, 8 percent and not the pilot's 22. `layout` repeats the other features of the
pilot: 200 sites with four windows each, every window sharing half its reads with the
next, a lower median of 20 reads, no background, no filter, and sequencing depths that are
known and need no TMM factors. Counts are drawn directly. If the pilot was typical, about 22
percent will have a call. It has the same number of data sets, analysis of p-values and
measures, and was committed before it was run. It is not compared with R.

## Analysis

The complete workflow after counting: background filter at 3 times the background, TMM
factors from bins of 10,000 bases, `analyze` with gaps up to 100 bases and regions up to
5,000. Dispersions are estimated. Both methods get the same windows and factors.

## What is measured

- **Main result:** the share of data sets with at least one region at FDR 0.05, and the
  same for windows. Without true differences this share is the false discovery rate, so
  it should not be above 0.05.
- The average number of false calls, and the share of p-values up to 0.05 and 0.001.

Shares of data sets have 95 percent Wilson intervals. An **excess** is reported if the
whole interval lies above 0.05. An interval that includes 0.05 does not show that errors
are controlled. Data sets that raise an error are counted and reported. Nothing is
adjusted after the results are seen.

## The same data in R

The first 50 data sets of each design in `varying` and `rough` are also tested in R,
starting from the kept windows, the bins and the library sizes, with csaw 1.46.0, edgeR
4.10.7 and limma 3.68.4. The limits are:

| Quantity | Current method | Legacy method |
| --- | --- | --- |
| Window and region p-values above 1e-10 | relative 1e-6 | 2e-7 + relative 2e-5 |
| Window and region calls at FDR 0.05 | identical | identical |

They are the limits of [reference/quasi](../quasi/README.md) and
[validation.md](../../docs/validation.md).

**Addition after review.** The comparison above leaves out `constant`, `large` and
`layout`, and the highest rates of false calls come from the last. On 2026-12-23, after all
Python results had been reported, the first 50 data sets of each design in these three
scenarios were added, with the same limits. This is not a blind test for `layout`. A
reviewer had already tested its data sets 0 to 59 in R with the current method. No call had
changed, but data sets 3, 38 and 41 with 2 against 2 samples had missed the limit for
p-values, with differences up to 8.1e-6. **`layout` is therefore expected to fail.**
`constant` and `large` had not been compared.

For each data set that misses a limit with the current method, `sensitivity.R` measures
how far R's own p-values move when the samples are reordered, and when its dispersion
is changed by 1e-12 to 1e-10 of its value. This explains a miss and does not turn it into
a pass.

## Result

[Report of 2026-12-23](../../reports/null/2026-12-23.md): **an excess in 6 of 15 settings
with the current method and in 2 of 9 with the legacy method.** Up to 12 percent of data
sets had a false call. R makes the same calls in all 750 data sets compared. **The
comparison with R fails for `layout`:** p-values missed their limit in the three data sets
known before. It passes for the other four scenarios.

## Files

- `simulate.py` makes and tests the data sets.
- `summarize.py` makes the tables of the report.
- `test.R` tests saved data sets in R, and `compare.py` compares the p-values.
- `sensitivity.R` measures how stable R's own p-values are.

```sh
python reference/null/simulate.py varying 2 0 50 varying.csv SAVE_DIR
python reference/null/simulate.py varying 2 50 500 varying.csv
python reference/null/summarize.py results.csv varying.csv ...
Rscript --vanilla reference/null/test.R SAVE_DIR
python reference/null/compare.py SAVE_DIR REPORT.json
Rscript --vanilla reference/null/sensitivity.R SAVE_DIR REPORT.json SENSITIVITY.json
```
