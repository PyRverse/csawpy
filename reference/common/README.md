# Common-dispersion trace

This study for #15 finds where the common-dispersion calculations of csawpy and
edgeR 4.10.7 first differ on the NF-YA chr19 benchmark, and what that does to the
window and region results. **The runtime, budgets and
[original failing report](../../reports/nfya/summary.md) are unchanged.**

**Update for #17:** the defect described here is fixed. This page and
`reports/common` record the runtime at commit 652b253. With the current runtime
`compare.py` passes every comparison and exits 0. See
[the fix](../determinant/README.md).

## Finding

Five of the 2,111 windows have zero counts in both libraries of one group. Their
fitted mean in that group should be zero. The Cox-Reid adjustment takes the
log-determinant of a matrix that is then nearly singular.

- **edgeR** returns a mean of exactly 0 and replaces the vanishing pivot with a
  fixed floor. Its objective is smooth to 2.4e-13 near the optimum.
- **csawpy** stops iterating at a mean near 3e-9 and uses the determinant as
  computed. The result changes erratically by up to 9.4e-7 between neighbouring
  dispersions.

This is a numerical defect in csawpy. The jitter is as large as the differences
the optimizer must resolve near its 1e-5 tolerance, so the search takes a
different path and stops 3.2e-6 away on the searched fourth-root scale.

| NF-YA search | R dispersion | Python dispersion | Fourth-root difference |
| --- | ---: | ---: | ---: |
| Ordinary | 0.0511933046 | 0.0511946850 | 3.2e-6 |
| Without the five windows | 0.0513422345 | 0.0513422346 | 3.0e-10 |
| Candidate, all windows | 0.0511933046 | 0.0511933047 | 3.3e-10 |

Everything before this point agrees. Offsets are identical and effective
library sizes come from identical TMM factors. Log-likelihoods, summed over the
other 2,106 windows, give objectives within 1.1e-7 on every point R evaluated.
The five windows also differ by a nearly constant 67.63 in total, which does
not affect the optimum.

Both searches stop by the same nominal tolerance, 1e-5 on the fourth root of
dispersion. R's ordinary estimate is itself 1.3e-6 from its own search at 1e-9.

## Effect on windows and regions

| Comparison on NF-YA | Deviance outside | BH outside |
| --- | ---: | ---: |
| Ordinary, R against Python | 19 | 1 |
| R's dispersion in both tools | 0 | 0 |
| Python at its own against R's dispersion | 19 | 1 |
| R ordinary against R at tolerance 1e-9 | 0 | 0 |
| Candidate against R | 0 | 0 |

The other seven window quantities have no failures in any row. The whole
discrepancy therefore comes from the dispersion value.

- **Deviance:** the 19 windows are 2.0e-5 to 2.3e-5 below R, just over the budget.
  Moderation halves this in the posterior, and F and p-values stay within budget.
- **BH:** `chr19:43675000-43675150` has rank 227 in both tools, and its adjusted
  value differs by the same 2.45e-5 as its p-value. The p-value passes because the
  absolute part of the budget covers a small number. The adjusted value is nine
  times larger and does not.
- **Regions:** all 567 regions, their membership, bounds, Simes and BH values pass.
- **Decisions:** neither tool calls a window or region at 0.05, so agreement on
  decisions is only weakly tested here.

[nfya-windows.csv](../../reports/common/nfya-windows.csv) follows all 20 windows
through each stage.

## Synthetic controls

The committed estimated-dispersion fixture and 20 new datasets (seeds
97301-97320, 500 windows, four libraries, true dispersion 0.05, fourfold change
in every tenth window) were fixed before fitting. All 21 pass every budget with
identical calls, 42 to 53 per synthetic dataset. Only seed 97311 has a window
with an empty group. It shows the same jitter (2.7e-7) without a failure.

## Recommendation

Fix the determinant in a separate change. The diagnostic candidate in
`compare.py` sets means below 1e-6 to zero and floors pivots below 1e-10. It
removes all 20 NF-YA failures and causes none in the 21 controls. Before
adoption it needs:

- a review of the mean threshold;
- designs with covariates, where edgeR uses another solver and an empty group
  does not reduce to a zero pivot so simply;
- a rerun of every archived comparison.

Tightening the optimizer instead would not remove the jitter.

## Reproduce

Prepare the inputs and R reference as described in the
[NF-YA protocol](../../docs/nfya-protocol.md), including its data terms. Run from
the repository root with the pinned R packages.

```sh
Rscript --vanilla reference/common/trace.R R_DIR TRACE_DIR
python reference/common/compare.py TRACE_DIR R_DIR OUTPUT_DIR
```

`compare.py` exits 1 because the ordinary NF-YA comparison fails. It takes under a
minute with 16 processes (`--jobs`). `trace.R` stops unless its observer returns
the ordinary `dispCoxReid` estimate, and `compare.py` stops unless the trace
equals the reference table. Keep `TRACE_DIR` outside the repository because it
holds derived counts. No R warnings were raised.

The archived results are in [reports/common](../../reports/common). They were made
with Python 3.11, NumPy 2.4.6 and SciPy 1.17.1 on Linux x86-64 with one OpenBLAS
thread. The jitter depends on rounding, so other platforms can stop elsewhere.
