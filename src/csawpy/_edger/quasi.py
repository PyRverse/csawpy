# SPDX-License-Identifier: GPL-3.0-or-later
"""edgeR's current quasi-likelihood fit and F-test.

Adapted from glmQLFit and glmQLFTest with legacy=FALSE, src/ql_glm.c, glmLRT and predFC
of edgeR 4.10.7 (GPL >= 2).
"""

from dataclasses import dataclass

import numpy as np
from scipy import stats

from . import nb
from .moderation import squeeze_variances
from .smooth import choose_span, lowess
from .weights import MAX_DISPERSION, deviance_weights


@dataclass(frozen=True)
class QuasiFit:
    """A fitted model. ``deviance`` and ``df`` are adjusted for small counts.

    ``cubic`` is the constant of the deviance, see nb.CUBIC. ``poor_series`` marks rows
    where the series for the deviance may have been inaccurate at any step.
    """

    y: np.ndarray
    offset: np.ndarray
    design: np.ndarray
    dispersion: np.ndarray | float
    average_ql: float
    raw_deviance: np.ndarray
    deviance: np.ndarray
    df: np.ndarray
    variance: np.ndarray
    posterior: np.ndarray
    prior_variance: np.ndarray
    prior_df: np.ndarray
    cubic: float
    poor_series: np.ndarray

    @property
    def working_dispersion(self):
        return self.dispersion / self.average_ql


def _leverages(mean, dispersion, design):
    """Return the diagonal of each weighted hat matrix."""
    phi = nb._dispersions(dispersion, mean.shape)
    weight = mean / (1 + mean * phi)
    _, group = nb.one_way_groups(design)
    if group is not None:
        out = np.zeros(mean.shape)
        for k in range(design.shape[1]):
            j = group == k
            total = weight[:, j].sum(axis=1, keepdims=True)
            out[:, j] = np.divide(
                weight[:, j], total, out=np.zeros((len(out), j.sum())), where=total > 0
            )
        return out
    scaled = np.sqrt(weight)[:, :, None] * design
    q, r = np.linalg.qr(scaled)
    out = np.sum(q**2, axis=2)
    # As in R, a column that adds almost nothing to the earlier ones is dropped.
    pivots = np.abs(np.einsum("nii->ni", r))
    length = np.sqrt(np.sum(scaled**2, axis=1))
    for i in np.flatnonzero(np.any(pivots <= 1e-7 * length, axis=1)):
        u, singular, _ = np.linalg.svd(scaled[i], full_matrices=False)
        kept = singular > 1e-7 * singular[0]
        out[i] = np.sum(u[:, kept] ** 2, axis=1)
    return out


def _adjust(y, mean, dispersion, average_ql, design, cubic):
    """Return the adjusted deviance, df and quasi-dispersion of each row."""
    dev, df = np.empty(len(y)), np.empty(len(y))
    for i in nb.blocks(*y.shape):
        phi = nb._dispersions(nb.row_values(dispersion, i), y[i].shape)
        working = phi / average_ql
        alpha, kappa = deviance_weights(mean[i] / average_ql, phi)
        residual = 1 - _leverages(mean[i], working, design)
        used = residual >= 1e-4
        unit = nb.unit_deviance(y[i], mean[i], working, cubic)
        dev[i] = np.sum(unit * alpha, axis=1, where=used)
        df[i] = np.sum(residual * kappa, axis=1, where=used)
    variance = np.divide(dev, df, out=np.zeros(len(y)), where=df >= 1e-4)
    return dev, df, variance


def _average_ql(y, mean, dispersion, design, abundance, cubic):
    """Return edgeR's average quasi-dispersion, from the high end of a lowess trend.

    Also say for which rows the series for the deviance may have been inaccurate.
    """
    average, poor = 1.0, np.zeros(len(y), dtype=bool)
    for _ in range(2):
        poor |= nb.series_is_poor(y, dispersion / average)
        _, df, variance = _adjust(y, mean, dispersion, average, design, cubic)
        kept = df > 1e-8
        if not kept.any():
            raise ValueError("no windows with residual degrees of freedom")
        trend = lowess(abundance[kept], variance[kept] ** 0.25, 0.5, 3)
        average = max(np.quantile(trend, 0.9), 1.0) ** 4
    return average, poor


def _fit_blocks(y, offset, dispersion, design, cubic):
    mean, dev = np.empty(y.shape), np.empty(len(y))
    for i in nb.blocks(*y.shape):
        phi = nb.row_values(dispersion, i)
        mean[i] = nb.fit(y[i], offset[i], phi, design, cubic=cubic)[1]
        dev[i] = nb.deviance(y[i], mean[i], phi, cubic)
    return mean, dev


def top_dispersion(y, offset, design, abundance, cubic=nb.CUBIC):
    """Return the common dispersion of the most abundant rows."""
    n = len(y)
    df = design.shape[0] - design.shape[1]
    count = int(np.ceil(choose_span(n * np.sqrt(df), 20, 0.02) * n))
    top = np.argsort(-abundance, kind="stable")[:count]
    return nb.common_dispersion(y[top], offset[top], design, cubic=cubic)


def fit(
    y,
    offset,
    design,
    abundance,
    *,
    dispersion=None,
    robust=False,
    abundance_trend=True,
    cubic=nb.CUBIC,
):
    """Fit the model and moderate the quasi-dispersions.

    ``abundance`` is the average log CPM. Without a dispersion, estimate a common one
    from the most abundant rows. Larger values than 4 are lowered to 4, the limit of the
    adjustment for small counts.
    """
    offset = np.broadcast_to(np.asarray(offset, dtype=float), y.shape)
    if dispersion is None:
        dispersion = top_dispersion(y, offset, design, abundance, cubic)
    dispersion = np.minimum(np.asarray(dispersion, dtype=float), MAX_DISPERSION)
    mean, _ = _fit_blocks(y, offset, dispersion, design, cubic)
    average, poor = _average_ql(y, mean, dispersion, design, abundance, cubic)
    mean, raw = _fit_blocks(y, offset, dispersion / average, design, cubic)
    dev, df, variance = _adjust(y, mean, dispersion, average, design, cubic)
    posterior, prior, prior_df = squeeze_variances(
        variance, df, abundance if abundance_trend else None, robust=robust
    )
    return QuasiFit(
        y,
        offset,
        design,
        dispersion,
        average,
        raw,
        dev,
        df,
        variance,
        posterior,
        prior,
        prior_df,
        cubic,
        poor | nb.series_is_poor(y, dispersion / average),
    )


def null_design(design, contrast):
    """Return the design under the hypothesis, and how many conditions it imposes."""
    rank = np.linalg.matrix_rank(contrast)
    return design @ np.linalg.qr(contrast, mode="complete")[0][:, rank:], rank


def f_test(fitted, contrast=None, coef=None, *, prior_count=0.125):
    """Test the columns of a contrast matrix, or coefficients by position, together.

    Return the shrunken log2 fold changes, one column for each contrast, with the F
    statistic, its two degrees of freedom and the p-value.
    """
    y, offset, design = fitted.y, fitted.offset, fitted.design
    if contrast is None:
        contrast = np.eye(design.shape[1])[:, coef]
        reduced, rank = np.delete(design, coef, axis=1), len(coef)
    else:
        reduced, rank = null_design(design, contrast)
    phi = fitted.working_dispersion
    _, null = _fit_blocks(y, offset, phi, reduced, fitted.cubic)
    ratio = np.maximum(null - fitted.raw_deviance, 0) / rank
    statistic = np.divide(
        ratio,
        fitted.posterior,
        out=np.where(ratio > 0, np.inf, 0.0),
        where=fitted.posterior > 0,
    )
    residual = len(y) * (design.shape[0] - design.shape[1])
    total = np.minimum(fitted.prior_df + fitted.df, residual)
    with np.errstate(invalid="ignore"):
        p = stats.f.sf(statistic, rank, total)
    p = np.where(statistic == 0, 1.0, p)
    change = np.empty((len(y), contrast.shape[1]))
    for i in nb.blocks(*y.shape):
        values, shifted = nb.add_prior(y[i], offset[i], prior_count)
        coefficients = nb.fit(
            values, shifted, nb.row_values(phi, i), design, cubic=fitted.cubic
        )[0]
        change[i] = coefficients @ contrast / np.log(2)
    return change, statistic, rank, total, p
