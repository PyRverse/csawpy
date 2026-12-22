# Changelog

## 0.1.0rc2

- Common dispersion no longer depends on rounding when a window has no counts in
  a group. Estimates change slightly for such data. The NF-YA benchmark passes
  its original budgets (#17).
- The licence is GPL-3.0-only, because csaw is GPL-3 without an "or later" grant
  (PR #20).
- Packaging metadata and platform tests. See [docs/release-0.1.0rc2.md](docs/release-0.1.0rc2.md).

## 0.1.0rc1 (not published)

Release candidate for prepared fragments and windows, weighted TMM, legacy
nonrobust untrended edgeR QL tests and unweighted Simes/BH region tests. Not
tagged or published.

- Installed wheels and source archives are tested in clean environments
  outside the checkout, including the minimum NumPy, SciPy and pandas
  versions (#5, PR #7).
- Frozen protocol for the NF-YA chromosome 19 benchmark (#2, PR #8).
- Region membership follows csaw's adjacent-gap rule on consecutive sorted
  windows, fixing nested windows before a new region. Boundary fixtures cover
  one-base overlaps, touching ends, duplicates, gap ties and 150 seeded csaw
  cases (#9 and #1, PR #10).
- Correlated-window simulation of regional error and power against csaw and
  edgeR (#4, PR #11).
- R fixture for trailing partial windows. The difference from csaw
  windowCounts is tested by stable window ID (#1, PR #12).
- NF-YA chr19 benchmark against csaw and edgeR with machine-readable metrics
  and a grouping negative control. Two window budgets fail and are kept as a
  documented limitation (#3, PR #13).
- Traced the NF-YA common-dispersion difference to unstable Cox-Reid
  log-determinants in windows with an empty group. No runtime change (#15).
- Release evidence, support scope, provenance and notices updated (#6).

## 0.1.0a1

Initial implementation adapted from csaw 1.46.0, edgeR 4.10.7 and limma 3.68.4,
with committed R reference fixtures.
