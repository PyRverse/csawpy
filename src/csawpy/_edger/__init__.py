# SPDX-License-Identifier: GPL-3.0-or-later
"""Negative-binomial models and quasi-likelihood tests, after edgeR and limma.

Adapted for NumPy from edgeR 4.10.7, limma 3.68.4, locfit 1.5-9.12 and the C code of
the R stats package that edgeR includes. All of them are GPL (>= 2) and credited in
NOTICE. Nothing in this folder comes from csaw or metapod, which are GPL-3 only, so it
can be reused under GPL-3.0-or-later. It needs only NumPy and SciPy.

- ``nb``: fitting, Cox-Reid likelihood, average log CPM and dispersions
- ``quasi``: the quasi-likelihood fit and test
- ``weights`` and ``constants``: adjustments for small counts
- ``moderation``: robust empirical Bayes shrinkage of variances
- ``smooth`` and ``numerics``: local regression, splines and one-dimensional search

These functions expect checked arrays, with one row for each window or gene. Counts are
floats. Offsets are natural logs, one for each sample or a full matrix. A dispersion is
a single number, one value for each row, or a full matrix.
"""
