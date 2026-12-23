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
