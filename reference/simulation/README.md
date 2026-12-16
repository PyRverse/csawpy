# Correlated windows

R 4.6.1 seeds 97101–97120 for null and 97201–97220 for mixed.
Eight independent libraries have relative depth 0.7 to 1.4, a balanced
group and an estimable continuous nuisance term. Sum adjacent NB tiles
into overlapping 100 bp windows. Use 40 blocks of four windows each,
with 50 bp gaps within pairs of blocks and 250 bp between pairs.
Boost every tile in every fifth block threefold in treated samples for
mixed runs. A region is positive if any member is planted. Freeze
membership before testing at gaps 0 and 100. Use fixed dispersion 0.1,
legacy untrended nonrobust QL and Poisson bound. Require exact membership
and BH decisions at 0.05, window and regional probability tolerance
2e-7 plus 2e-5 relative. Record rejected runs and per-replicate regional
FDP (zero for no calls) and power (undefined for null) with Monte Carlo SE
(sample SD divided by square root of completed runs), target ≤0.1.

Run from the repository root with the pinned packages and a new directory.

```sh
work=$(mktemp -d)
Rscript --vanilla reference/simulation/generate.R "$work"
python reference/simulation/compare.py "$work" "$work/results.csv"
```

Compare the output with [the archived runs](results.csv). The comparison
exits 1 for a failed gate or rejected run. Null runs carry the case label
`all_null` because pandas reads a bare `null` as missing. Use
`python -m pytest -q tests/test_simulation.py` for the small CI check.

## Observations with csaw 1.46.0, edgeR 4.10.7 and limma 3.68.4

All 40 fits and 80 gap comparisons passed. Region IDs, window and
region decisions agreed. No designs were rejected in the study.
The CI regression separately rejects a duplicated covariate.

| Scenario | Gap | Regions | Mean regional FDP ± MCSE | Power ± MCSE |
| --- | ---: | ---: | ---: | ---: |
| Null | 0 | 40 | 0.100 ± 0.069 | undefined |
| Null | 100 | 20 | 0.100 ± 0.069 | undefined |
| Mixed | 0 | 40 | 0.021 ± 0.012 | 1 ± 0 |
| Mixed | 100 | 20 | 0.011 ± 0.008 | 1 ± 0 |

Both implementations met the precision target. Two of 20 all-null runs
had calls at each gap, leaving substantial uncertainty about error control.
Power saturated for eight positive regions. Combining a null block with
a positive neighbor changes the testing family and can hide localization
errors. Results depend on the fixed dispersion and simple tile correlation.
