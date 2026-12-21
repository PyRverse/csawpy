# Release evidence for 0.1.0rc1

csawpy 0.1.0rc1 is a release candidate for prepared fragments and windows,
weighted TMM, legacy nonrobust untrended edgeR QL tests and unweighted
Simes/BH region tests, compared with R 4.6.1, csaw 1.46.0, edgeR 4.10.7 and
limma 3.68.4. It is not tagged or published. Publishing artifacts is a
separate maintainer decision. Features outside this scope are listed in the
[support matrix](support.md#outside-the-release-scope).

## Prerequisites

| Issue | Merged PRs (merge commit) | Evidence |
| --- | --- | --- |
| #1 Interval boundaries and region membership | #10 (`5257ef2`), #12 (`1c70a58`) | [validation.md](validation.md#coordinate-and-membership-check), `reference/boundary/`, `tests/test_region_boundaries.py` |
| #2 NF-YA benchmark protocol | #8 (`905701b`) | [nfya-protocol.md](nfya-protocol.md), `reference/nfya/check.py`, `reference/nfya/sha256.txt` |
| #3 Benchmark against csaw and edgeR | #13 (`8117cea`) | [validation.md](validation.md#nf-ya-chromosome-19-benchmark), [summary.md](../reports/nfya/summary.md), [metrics.json](../reports/nfya/metrics.json) |
| #4 Regional error and power | #11 (`c96c611`) | [simulation README](../reference/simulation/README.md), [results.csv](../reference/simulation/results.csv), `tests/test_simulation.py` |
| #5 Installed distributions | #7 (`853859d`) | `scripts/check_distributions.sh`, `scripts/check_installed.py`, `tests/test_distributions.py`, CI distribution steps |
| #9 Adjacency with nested windows | #10 (`5257ef2`) | `reference/boundary/random.json`, `tests/test_region_boundaries.py` |

All listed issues are closed. No open issue reports an unresolved correctness
problem.

## Discrepancies, failures and exclusions

- **Runtime changed after this sign-off.** #17 fixed the common dispersion for
  windows with an empty group, and the NF-YA benchmark now
  [passes](../reports/nfya-17/summary.md). The entry below describes the runtime
  signed off here.
- **NF-YA window budgets (#3), failed and retained.** Against 2e-7 + 2e-5
  relative, window deviance fails for 19 windows (largest 2.27e-5 relative)
  and window BH for one window (2.45e-5 relative). Common dispersion is
  0.0511933 in R and 0.0511947 in Python, 2.7e-5 relative and within its own
  1e-6 + 1e-4 budget. With R's dispersion and factors supplied, all window
  statistics agree within 1.45e-5 relative. Counts, membership, TMM factors,
  Simes/BH and decisions agree. Neither language calls a window or region at
  0.05 (closest margins 0.0127 and 0.0669), so decision parity is weakly
  tested. Maintainer scope decision, 2026-12-17: documented
  [limitation](support.md#nf-ya-chr19-window-statistics), no runtime change.
- **Truncated windows (#1), intended difference.** csaw windowCounts keeps
  windows truncated at chromosome ends. csawpy omits them. The R fixture
  requires the dropped set to be exactly the seven R windows narrower than
  150 bp. All other counts match csaw and GenomicRanges exactly. The NF-YA
  benchmark drops three such windows and one truncated bin.
- **Simulation null FDP (#4).** All 40 fits and 80 gap comparisons agreed
  with R. In all-null runs the mean regional FDP was 0.100 ± 0.069 at both
  gaps, with calls in 2 of 20 runs. The uncertainty is too large to
  establish regional error control. Mixed runs had power 1 for eight
  positive regions.
- **Log fold changes.** Non-boundary log fold changes use a 2e-4 + 2e-5
  relative budget because the GLM solvers stop at different criteria.
  Boundary fits, with zero counts in one group, are excluded from the logFC
  comparison. Their test statistics are compared.
- **Deliberate scope limits.** BAM reading, csaw background filters, current
  edgeR default QL, robust or trended moderation, weights, strand-aware or
  maximum-width merging and weighted regional tests are excluded. See the
  [support matrix](support.md#outside-the-release-scope).

## Verification

Runtime source last changed in #10 (`5257ef2`). The NF-YA benchmark,
simulation and boundary fixtures used that runtime. This release change
alters only the version string, documentation and notices. The archived
`reports/parity.json` and `reports/nfya/metrics.json` record version 0.1.0a1
because they were produced before this change, with the same runtime source.

Remote CI on main at `8117cea` (workflow run 49990020220, 2026-12-17)
passed both jobs, test (3.11) and test (3.13). The 3.11 job includes the
minimum-dependency distribution check. CI for this PR's head must also pass
before merging.

Local checks of this branch on Linux used Python 3.11.18, NumPy 2.4.6,
SciPy 1.17.1 and pandas 3.1.2 with one OpenBLAS thread:

| Command | Result |
| --- | --- |
| `python -m pytest -q` | 43 passed |
| `python -m ruff check .` and `python -m ruff format --check .` | passed |
| `python -m build --no-isolation` | built `csawpy-0.1.0rc1.tar.gz` and the wheel |
| `python scripts/check_distributions.py` | 65 source and 8 wheel files verified |
| `bash scripts/check_distributions.sh` | wheel and sdist each installed in a fresh environment with NumPy 2.4.6, SciPy 1.17.1 and pandas 3.1.2; `pip check` clean; quickstart passed |
| `bash scripts/check_distributions.sh numpy==1.26.0 scipy==1.11.0 pandas==2.1.0` | same, with the minimum versions |
| `python examples/quickstart.py` | three regions; the first is called at FDR 0.05 |
| `python reference/compare.py` (disposable copy) | exit 0; largest change in a recorded maximum error 6.54e-13; no decision disagreements; parity.md unchanged |
| `git diff --check` | clean |

The installed check imports csawpy from a fresh environment outside the
checkout, checks the version against the project metadata and runs the
documented quickstart.

## Reports

| Evidence | Human-readable | Machine-readable |
| --- | --- | --- |
| Synthetic R fixtures | [validation.md](validation.md), [parity.md](../reports/parity.md) | [parity.json](../reports/parity.json) |
| Boundaries and membership | [validation.md](validation.md#coordinate-and-membership-check) | `reference/boundary/expected.json`, `random.json`, `partial.json` |
| Correlated-window simulation | [simulation README](../reference/simulation/README.md) | [results.csv](../reference/simulation/results.csv) |
| NF-YA chr19 | [summary.md](../reports/nfya/summary.md) | [metrics.json](../reports/nfya/metrics.json), [discrepancies.csv](../reports/nfya/discrepancies.csv), [decisions.csv](../reports/nfya/decisions.csv), [r-provenance.json](../reports/nfya/r-provenance.json) |

## Review policy

The main branch ruleset requires pull requests with resolved review threads
and zero required approvals. The maintainer merges after reviewing the
change and confirming green CI. This sign-off records the maintainer's
review. It does not claim independent approval or domain review by a
second reviewer.
