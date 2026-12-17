# NF-YA chr19 comparison

Overall: FAIL

| Quantity | n | Outside | Max abs | Max rel | Budget | Status |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| all_window_ids | 1228629 | 0 | nan | nan | 0 + 0 rel | pass |
| all_window_counts | 1228629 | 0 | nan | nan | 0 + 0 rel | pass |
| bin_ids | 6143 | 0 | nan | nan | 0 + 0 rel | pass |
| bin_counts | 6143 | 0 | nan | nan | 0 + 0 rel | pass |
| library_sizes | 4 | 0 | nan | nan | 0 + 0 rel | pass |
| retained_ids | 2111 | 0 | nan | nan | 0 + 0 rel | pass |
| retained_counts | 2111 | 0 | nan | nan | 0 + 0 rel | pass |
| check_py_retained | 2111 | 0 | nan | nan | 0 + 0 rel | pass |
| tmm | 4 | 0 | 0 | 0 | 0 + 1e-12 rel | pass |
| dispersion | 1 | 0 | 1.38e-06 | 2.7e-05 | 1e-06 + 0.0001 rel | pass |
| F | 2111 | 0 | 0.000157 | 0.000112 | 2e-07 + 2e-05 rel | pass |
| PValue | 2111 | 0 | 2.45e-06 | 2.47e-05 | 2e-07 + 2e-05 rel | pass |
| FDR | 2111 | 1 | 3.71e-06 | 2.45e-05 | 2e-07 + 2e-05 rel | FAIL |
| deviance | 2111 | 19 | 0.000156 | 2.27e-05 | 2e-07 + 2e-05 rel | FAIL |
| ql_posterior | 2111 | 0 | 1.89e-05 | 1.27e-05 | 2e-07 + 2e-05 rel | pass |
| prior_variance | 2111 | 0 | 8.49e-06 | 8.96e-06 | 2e-07 + 2e-05 rel | pass |
| prior_df | 2111 | 0 | 2.4e-05 | 3.64e-06 | 2e-07 + 2e-05 rel | pass |
| df_residual | 2111 | 0 | 0 | 0 | 2e-07 + 2e-05 rel | pass |
| df_total | 2111 | 0 | 2.4e-05 | 3.16e-06 | 2e-07 + 2e-05 rel | pass |
| logFC_nonboundary | 2106 | 0 | 6.5e-07 | 5.55e-05 | 0.0002 + 2e-05 rel | pass |
| region_membership | 2111 | 0 | nan | nan | 0 + 0 rel | pass |
| region_bounds | 567 | 0 | nan | nan | 0 + 0 rel | pass |
| simes_p_per_window | 2111 | 0 | 2.38e-06 | 2.16e-05 | 2e-07 + 2e-05 rel | pass |
| region_fdr_per_window | 2111 | 0 | 4.66e-06 | 1.95e-05 | 2e-07 + 2e-05 rel | pass |
| simes_p | 567 | 0 | 2.38e-06 | 2.16e-05 | 2e-07 + 2e-05 rel | pass |
| region_fdr | 567 | 0 | 4.66e-06 | 1.95e-05 | 2e-07 + 2e-05 rel | pass |
| aggregation_region_membership | 2111 | 0 | nan | nan | 0 + 0 rel | pass |
| aggregation_region_bounds | 567 | 0 | nan | nan | 0 + 0 rel | pass |
| aggregation_simes_p_per_window | 2111 | 0 | 1.11e-16 | 2.53e-16 | 1e-14 + 0 rel | pass |
| aggregation_region_fdr_per_window | 2111 | 0 | 1.11e-16 | 3.61e-16 | 1e-14 + 0 rel | pass |
| aggregation_simes_p | 567 | 0 | 1.11e-16 | 2.53e-16 | 1e-14 + 0 rel | pass |
| aggregation_region_fdr | 567 | 0 | 1.11e-16 | 3.61e-16 | 1e-14 + 0 rel | pass |
| conditional_F | 2111 | 0 | 2.99e-06 | 9.96e-08 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_PValue | 2111 | 0 | 2.22e-08 | 5.59e-07 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_FDR | 2111 | 0 | 3.56e-08 | 3.51e-07 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_deviance | 2111 | 0 | 8.14e-07 | 1.45e-05 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_ql_posterior | 2111 | 0 | 3.03e-07 | 1.04e-07 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_prior_variance | 2111 | 0 | 4.72e-08 | 4.98e-08 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_prior_df | 2111 | 0 | 1.36e-06 | 2.06e-07 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_df_residual | 2111 | 0 | 0 | 0 | 2e-07 + 2e-05 rel | diagnostic pass |
| conditional_df_total | 2111 | 0 | 1.36e-06 | 1.79e-07 | 2e-07 + 2e-05 rel | diagnostic pass |

| Family | n | R calls | Python calls | Discordant | Status |
| --- | ---: | ---: | ---: | --- | --- |
| windows | 2111 | 0 | 0 | none | pass |
| regions | 567 | 0 | 0 | none | pass |
| aggregation_regions | 567 | 0 | 0 | none | pass |

Negative control: R window p-values with an off-by-one merge rule (gap < 100 bp), so a gap of exactly 100 bp starts a new region. 2 R regions holding 19 windows were split, giving 569 regions and a maximum regional FDR change of 0.33 per window. Detected: True by control_region_membership, control_region_bounds, control_simes_p_per_window, control_region_fdr_per_window, control_region_count.

Known limitation and maintainer scope decision: see [docs/support.md](../../docs/support.md#known-limitations).
