# SPDX-License-Identifier: GPL-3.0-or-later
"""Scaling that makes the deviance of small counts behave like a chi-square value.

Adapted from src/ql_weights.c of edgeR 4.10.7 (GPL >= 2). edgeR approximates the mean
and variance of the unit deviance by Chebyshev polynomials, in pieces over the mean.
"""

import numpy as np

from . import constants as c

LOW_DISPERSION = 0.736
MAX_DISPERSION = 4.0
# Pieces over the mean m: upper edges, then a and b in x = (2m - a) / b.
_POISSON = {
    "alpha": (
        (0.02, 0.4249, 1.5, 3.544),
        (0.02, 0.4449, 1.9249, 5.044, 23.544),
        (0.02, 0.4049, 1.0751, 2.044, 16.456),
    ),
    "kappa": (
        (0.02, 0.4966, 1.5, 4.2714),
        (0.02, 0.5166, 1.9966, 5.7714, 24.2714),
        (0.02, 0.4766, 1.0034, 2.7714, 15.7286),
    ),
}
_LOW_SMALL = {
    "alpha": (
        (0.01, 0.33, 1.77, 4, 10),
        (0.01, 0.34, 2.1, 5.77, 14, 30),
        (0.01, 0.32, 1.44, 2.23, 6, 10),
    ),
    "kappa": (
        (0.01, 0.33, 1.3, 4, 10),
        (0.01, 0.34, 1.63, 5.3, 14, 30),
        (0.01, 0.32, 0.97, 2.7, 6, 10),
    ),
}
_LOW_MEDIUM = ((25, 30, 40), (45, 55, 70, 100), (5, 5, 10, 20))
_HIGH_SMALL = {
    "alpha": (
        (0.01, 0.43, 3.62, 10, 30),
        (0.02, 0.44, 4.05, 13.62, 40, 80),
        (0.02, 0.42, 3.19, 6.38, 20, 20),
    ),
    "kappa": (
        (0.01, 0.5, 3.88, 10, 30),
        (0.02, 0.51, 4.38, 13.88, 40, 80),
        (0.02, 0.49, 3.38, 6.12, 20, 20),
    ),
}


def _chebyshev(x, order):
    out = np.empty((len(x), order))
    out[:, 0] = 1
    out[:, 1] = x
    for i in range(2, order):
        out[:, i] = 2 * x * out[:, i - 1] - out[:, i - 2]
    return out


def _locate(mean, pieces):
    """Return the piece each mean falls in and its position there, from -1 to 1."""
    edges, a, b = pieces
    piece = np.searchsorted(edges, mean, side="right")
    return piece, (2 * mean - np.take(a, piece)) / np.take(b, piece)


def _curve(table, row, basis):
    return np.einsum("ij,ij->i", table[row], basis)


def _surface(table, piece, x, y):
    """Evaluate a two-way polynomial with separate coefficients for each piece."""
    out = np.empty(len(x))
    order = table.shape[2]
    for k in np.unique(piece):
        i = piece == k
        out[i] = np.einsum(
            "ij,ij->i", _chebyshev(x[i], order) @ table[k].T, _chebyshev(y[i], order)
        )
    return out


def _tail(mean, kind):
    if kind == "alpha":
        return 1 - 1 / (6 * mean) - 1 / (2 * mean * mean)
    return 1 - 1 / (2.5 * mean * mean)


def _vanish(mean, kind):
    """The limiting behaviour as the mean goes to zero."""
    log = np.log(mean)
    if kind == "alpha":
        return log / (1 + log) ** 2
    return mean * (log / (1 + log)) ** 2


def _poisson(mean, kind):
    table = c.ALPHA_POISSON if kind == "alpha" else c.KAPPA_POISSON
    piece, x = _locate(mean, _POISSON[kind])
    out = _curve(table, piece, _chebyshev(x, 10))
    tiny = piece == 0
    # edgeR's stored alpha coefficients have the opposite sign here.
    sign = -1 if kind == "alpha" else 1
    out[tiny] *= sign * _vanish(mean[tiny], kind)
    large = mean >= 20
    out[large] = _tail(mean[large], kind)
    return out


def _low(mean, dispersion, kind):
    """Dispersions below 0.736."""
    small, medium, large = (
        (c.ALPHA_LOW_SMALL, c.ALPHA_LOW_MEDIUM, c.ALPHA_LOW_LARGE)
        if kind == "alpha"
        else (c.KAPPA_LOW_SMALL, c.KAPPA_LOW_MEDIUM, c.KAPPA_LOW_LARGE)
    )
    y = dispersion / 0.368 - 1
    out = np.empty(len(mean))
    i = mean <= 20
    if i.any():
        piece, x = _locate(mean[i], _LOW_SMALL[kind])
        out[i] = _surface(small, piece, x, y[i]) * _poisson(mean[i], kind)
    i = (mean > 20) & (mean <= 60)
    if i.any():
        piece, x = _locate(mean[i], _LOW_MEDIUM)
        basis = _chebyshev(y[i], 7)
        left, right = _curve(medium, piece, basis), _curve(medium, piece + 1, basis)
        blend = _curve(medium, piece + 5, _chebyshev(x, 7))
        out[i] = (right + (left - right) * blend) * _tail(mean[i], kind)
    i = mean > 60
    if i.any():
        edges = (80, 120, 250)[: len(large) - 1]
        piece = np.searchsorted(edges, mean[i], side="left")
        out[i] = _curve(large, piece, _chebyshev(y[i], 6)) * _tail(mean[i], kind)
    return out


def _high(mean, dispersion, kind):
    """Dispersions from 0.736 to 4."""
    small, large = (
        (c.ALPHA_HIGH_SMALL, c.ALPHA_HIGH_LARGE)
        if kind == "alpha"
        else (c.KAPPA_HIGH_SMALL, c.KAPPA_HIGH_LARGE)
    )
    y = dispersion / 2 - 1
    out = np.empty(len(mean))
    i = mean < 50
    if i.any():
        m = mean[i]
        piece, x = _locate(m, _HIGH_SMALL[kind])
        value = _surface(small, piece, x, y[i])
        tiny = piece == 0
        value[tiny] *= _vanish(m[tiny], kind)
        out[i] = value
    i = (mean >= 50) & (mean < 5000)
    if i.any():
        m = mean[i]
        piece = np.searchsorted((100, 1000), m, side="right")
        x = np.choose(piece, (200 / m - 3, (2000 / m - 11) / 9, 2500 / m - 1.5))
        basis = _chebyshev(y[i], 10)
        left, right = _curve(large, piece, basis), _curve(large, piece + 1, basis)
        out[i] = left + (right - left) * _curve(large, piece + 4, _chebyshev(x, 10))
    i = mean >= 5000
    if i.any():
        out[i] = _chebyshev(y[i], 10) @ large[3]
    return out


def deviance_weights(mean, dispersion):
    """Return the factors for the unit deviances and for their degrees of freedom.

    The dispersion must not exceed ``MAX_DISPERSION``.
    """
    shape = np.shape(mean)
    mean = np.ravel(mean)
    dispersion = np.broadcast_to(dispersion, shape).ravel()
    out = np.zeros((2, len(mean)))
    seen = mean >= 1e-32
    low = dispersion < LOW_DISPERSION
    for i, function in ((seen & low, _low), (seen & ~low, _high)):
        if i.any():
            for row, kind in zip(out, ("alpha", "kappa"), strict=True):
                row[i] = function(mean[i], dispersion[i], kind)
    return out.reshape(2, *shape)
