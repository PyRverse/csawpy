# SPDX-License-Identifier: GPL-3.0-or-later
"""Empirical Bayes moderation when the degrees of freedom differ between rows.

Adapted from fitFDistUnequalDF1 and squeezeVar of limma 3.68.4 (GPL >= 2).
"""

import numpy as np
from scipy import special, stats

from .numerics import brent_minimum
from .smooth import choose_span, loess_fit


def _log_minus_digamma(x):
    return np.log(x) - special.digamma(x)


def adjust_bh(p):
    """Benjamini-Hochberg adjusted p-values, without missing values."""
    order = np.argsort(-p, kind="stable")
    rank = np.arange(len(p), 0, -1)
    out = np.empty(len(p))
    out[order] = np.minimum(1, np.minimum.accumulate(len(p) / rank * p[order]))
    return out


def _fit_prior(variance, df, covariate, prior_weight):
    """Fit a scaled F distribution. Return its scale and denominator df."""
    informative = (variance > 0) & (prior_weight > 0)
    count = np.count_nonzero(informative)
    if count < 2:
        raise ValueError("too few windows with residual variation to estimate a prior")
    if count == 2:
        covariate, prior_weight = None, np.ones(len(variance))
    positive = np.maximum(variance, 1e-12 * np.median(variance[informative]))
    half = df / 2
    e = np.log(positive) + _log_minus_digamma(half)
    weight = prior_weight / special.polygamma(1, half)
    if covariate is None:
        level = np.sum(weight * e) / weight.sum()
    else:
        with np.errstate(invalid="ignore", divide="ignore"):
            scaled = weight / np.quantile(weight, 0.75)
        span = choose_span(len(e), small_n=500)
        level = loess_fit(
            covariate, e, scaled, span=span, iterations=1, limits=(1e-8, 1e2)
        )

    def objective(share):
        prior = share / (1 - share)
        scale = prior * np.exp(level - _log_minus_digamma(prior))
        terms = (
            -(half + prior) * np.log1p(half * positive / scale)
            - half * np.log(scale)
            + special.gammaln(half + prior)
            - special.gammaln(prior)
        )
        return -2 * np.sum(prior_weight * terms)

    share = brent_minimum(objective, 0.5, 0.9998, np.finfo(float).eps ** 0.25)
    prior = share / (1 - share)
    return np.exp(level - _log_minus_digamma(prior)), 2 * prior


def _outlier_df(right_tail, statistic, df, prior_df):
    """Lower the prior df of rows that are too variable for the fitted prior."""
    n = len(statistic)
    expected = (n - stats.rankdata(statistic) + 0.5) / n
    ordinary = np.minimum(right_tail / expected, 1)
    if ordinary.min() == 1:
        return np.full(n, prior_df)
    # Choose the df that puts the most extreme row at the median.
    i = right_tail.argmin()
    lowest = 0.0
    if right_tail[i] > 0:
        lowest = np.log(0.5) / np.log(right_tail[i]) * prior_df
        log_tail = stats.f.logsf(statistic[i], df[i], lowest)
        lowest = np.log(0.5) / log_tail * lowest
    shrunk = ordinary * prior_df + (1 - ordinary) * lowest
    # Make them increase with the tail probability.
    order = np.argsort(right_tail, kind="stable")
    ordered = shrunk[order]
    means = np.cumsum(ordered) / np.arange(1, n + 1)
    k = means.argmin()
    ordered[: k + 1] = means[k]
    out = np.empty(n)
    out[order] = np.maximum.accumulate(ordered)
    return out


def _prior(variance, df, covariate, robust):
    prior_weight = np.ones(len(variance))
    # Rows with almost no residual df say nothing about the prior.
    empty = df < 0.01
    prior_weight[empty] = 0
    df = np.where(empty, 1, df)
    count = np.count_nonzero((variance > 0) & ~empty)
    scale, prior_df = _fit_prior(variance, df, covariate, prior_weight)
    everywhere = np.full(len(variance), prior_df)
    if not robust or count == 2:
        return scale, everywhere
    statistic = variance / scale
    right = stats.f.sf(statistic, df, prior_df)
    left = 1 - right
    low = left < 0.001
    left[low] = stats.f.cdf(statistic[low], df[low], prior_df)
    not_outlier = adjust_bh(2 * np.minimum(left, right))
    not_outlier[not_outlier > 0.3] = 1
    if not_outlier.min() == 1:
        return scale, everywhere
    scale, prior_df = _fit_prior(variance, df, covariate, not_outlier)
    # limma 3.68.4 keeps the statistic and tail of the first fit here.
    return scale, _outlier_df(right, statistic, df, prior_df)


def squeeze_variances(variance, df, covariate=None, *, robust=False):
    """Return the posterior variances, prior variances and prior df of each row.

    ``covariate`` gives the prior variance a trend. With ``robust``, rows with unusual
    variances have less influence on the prior and are shrunk less.
    """
    variance = np.where(df == 0, 0, variance)
    if len(variance) < 3:
        return variance, variance.copy(), np.zeros(len(variance))
    scale, prior_df = _prior(variance, df, covariate, robust)
    scale = np.broadcast_to(scale, variance.shape).copy()
    total = df + prior_df
    posterior = np.divide(
        df * variance + prior_df * scale, total, out=scale.copy(), where=total > 0
    )
    return posterior, scale, prior_df
