# Current quasi-likelihood workflow

R results for the parts of the csaw guide that follow counting: background filter,
TMM factors, loess offsets, edgeR's current quasi-likelihood (QL) test and region
tables. Made with csaw 1.46.0, edgeR 4.10.7, limma 3.68.4 and metapod 1.20.0 under
R 4.6.1.

## Limits

These limits were committed before the finished Python code was compared with these
files. They were chosen after trial code had been compared with other, similar data.
They do not change after the results are seen.

| Quantity | Limit |
| --- | --- |
| p-value above 1e-10 | relative 1e-6 |
| p-value of 1e-10 or below | 1e-5 in log10 units |
| log2 fold change | absolute 1e-6 |
| Average log2 CPM | absolute 1e-9 |
| Common dispersion, QL dispersion, average QL dispersion | relative 1e-6 |
| Trended dispersion | relative 1e-6 |
| Calls at FDR 0.05 | identical |
| TMM factors | relative 1e-12 |
| Filter values and abundances | absolute 1e-10 |
| Loess offsets | absolute 1e-8 |
| Region membership, bounds, counts, direction, representative and best window | identical |
| Region p-values from R's window p-values | relative 1e-12 |

Near-Poisson data (`poisson`) have wider limits, because the dispersion is close to
zero and the likelihood is almost flat there. In trials edgeR's own p-values moved by
up to 1.3e-5 relative when it was rerun on a text copy of the same input. The limits
are: p-values relative 1e-4 and 1e-2 in log10 units, the three dispersions relative
1e-2, trended dispersion relative 1e-4. Its other limits are the same as above.

### Less common parts of edgeR

`branches.json.gz` was added after a review found parts of the method that no other file
reaches. Its limits were also committed before the Python results were seen.

- `subset`: the common dispersion of 21,000 windows, where edgeR uses a subset.
  Relative 1e-6.
- `high` and `gamma`: means near 3e4 and 3e6 with a dispersion of 1. Adjusted deviances
  and degrees of freedom relative 1e-6. P-values, fold changes and average QL dispersion
  as in the table.
- `capped`: a covariate and a dispersion of 2, where edgeR stops some fits after 250
  steps. Its deviances for these rows are not valid. For the other rows, deviances agree
  within relative 1e-6. For the stopped rows, the Python deviance is not above the one at
  edgeR's last fitted means. P-values of windows with no stopped fit agree within
  relative 1e-3, because all windows share the moderation. Average QL dispersion:
  relative 1e-4.

## Files

| Files | Contents |
| --- | --- |
| `cases.json` and one table per case | Counts, designs and R's results for 17 simulated data sets |
| `windows`, `bins`, `normalization.json` | Filter values, loess offsets and TMM factors |
| `region_windows`, `regions_*` | 1,500 random windows with their region tables at three width limits and with two fold changes |
| `nfya*` | Mouse NF-YA ChIP-seq, chromosome 19: window and bin counts with R's results |
| `branches.json.gz` | The less common parts described above |
| `reorder.json` | How far edgeR's own results move when samples or windows are reordered |
| `results.csv` | The Python differences measured by `compare.py` |

- Nine ordinary designs: `low`, `empty`, `batch`, `covariate`, `offset`, `outlier`,
  `poisson`, `small` (60 windows) and `contrast`.
- Five edge cases: `zerorows` (counts so low that some windows are empty), `overcap`
  (dispersion above edgeR's limit of 4), `covempty` (an empty group with a covariate),
  `paired`, and `wide` (60 samples).
- Three more: `anova` (two contrasts tested together, with batch, covariate and
  offsets), `coefs` (two coefficients) and `four` (four windows).

`batch` also has results without the abundance trend and with dispersions given by the
user. NF-YA uses windows of 10 bases, reads extended to 110, bins of 10,000 bases and
the guide's filter at 3 times the background. Its file keeps windows above 2.5 times
the background. The reads are from GEO GSE25532, as prepared by Aaron Lun in
chipseqDBData 1.28.0.

## Results

`compare.py` ran on Linux x86-64 with Python 3.11. **Two of 196 checks missed their
limit.** The limits were not changed, and the tests mark both as expected failures.

| Case | Missed check | Difference | Limit | edgeR with samples reordered |
| --- | --- | ---: | ---: | ---: |
| `zerorows`, robust | p-value | 1.8e-6 | 1e-6 | 9.3e-6 |
| `poisson` | QL dispersion | 0.23 | 0.01 | 0.999 |

Both are smaller than edgeR's own change when the samples are listed in another order.
In `zerorows` many windows share the same few abundances, and smoothing depends on how
rounding orders them. Reordering the windows moves edgeR's p-values by up to 3.5e-3
there. In `poisson` the dispersion is about 1e-7, and the likelihood is flat to its last
digits. The p-values of that case pass.

Calls at FDR 0.05 are identical in every data set. In the other 15:

- p-values above 1e-10 agree within 1.8e-8.
- Fold changes agree within 4.2e-9 log2 units and trended dispersions within 5e-10,
  the rounding of the files.

On NF-YA, both languages keep 716 windows. Both call 158 windows with the robust
method, 159 without it and 28 with loess offsets, and 56 of 209 regions. P-values agree
within 6.7e-10.

The agreement above holds for these files. In 2 of 12 further random designs with a
covariate, where some windows had no counts in a whole group, p-values differed by up to
1.4e-5 and 6.2e-5 relative, more than the limit here. No call changed. Those trials are not
archived.

The less common parts are checked by `tests/test_quasi.py` and are not among the 196
checks. All were within their limits. Dispersion of the subset: 1.0e-10. Large means:
p-values 6.2e-10, deviances 5.1e-11. In `capped`, edgeR stopped two full fits and one null
fit among 300 windows. Its p-values for these three windows are 0.007, 0.17 and 0.078.
With finished fits they are 0.34, 0.063 and 0.060. The other windows agree within 2.3e-6.

The same NF-YA windows were used while trial code was developed, so they are not an
independent test. Matching edgeR does not show that calls are right or that errors are
controlled.

## Reproduce

```sh
Rscript --vanilla reference/quasi/generate.R DIR
Rscript --vanilla reference/quasi/reorder.R DIR
Rscript --vanilla reference/quasi/nfya.R BAM_DIR DIR
Rscript --vanilla reference/quasi/branches.R DIR
python reference/quasi/compare.py results.csv
```

`BAM_DIR` holds the files listed in `reference/nfya/sha256.txt`. Two runs of
`generate.R` gave identical files. `compare.py` exits with status 1 because of the two
missed checks. The tests fail if a miss grows beyond a fixed ceiling, 1e-5 relative for
the p-value and 1e-6 absolute for the dispersion, or if a call changes.
