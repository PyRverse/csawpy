# Release record for 0.1.0rc2

The first version prepared for PyPI. The scope is that of
[0.1.0rc1](release-0.1.0rc1.md), which holds the earlier evidence and was not published.

## Changes since 0.1.0rc1

- **The common dispersion changed for windows with an empty group** (#17, PR #18).
  The NF-YA benchmark now [passes](../reports/nfya-17/summary.md) its original
  budgets. No call changed in any comparison.
- 103 differences remain in covariate and batch designs, where edgeR's own
  objective is unstable. See the [known limitations](support.md#known-limitations).
- The licence changed from GPL-3.0-or-later to GPL-3.0-only, because csaw is GPL-3
  without an "or later" grant (PR #20).
- Packaging metadata and platform tests.

## Checks

CI must pass on the release commit before it is tagged:

- the test suite, Ruff and both archives in clean environments, with current and
  minimum dependencies (Linux x86-64);
- one built wheel on Linux, macOS and Windows with Python 3.11 to 3.14;
- the first README example, run as a user would.

Comparisons with R were run on Linux x86-64 only.

## Review

The maintainer reviewed and merged this release. No independent statistical
review has taken place.
