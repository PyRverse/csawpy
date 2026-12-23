# SPDX-License-Identifier: GPL-3.0-or-later
"""One-dimensional search and cubic splines with the rules of R.

``brent_minimum`` follows Brent_fmin and ``CubicSpline`` follows fmm_spline of the R
stats package (GPL >= 2). edgeR 4.10.7 includes the second and the peak search in
src/interpolator.c. SciPy's versions stop or treat the end points differently.
"""

import math

import numpy as np
from scipy import linalg


def brent_minimum(function, lower, upper, tol):
    """Minimise a function of one variable as R's ``optimize`` does."""
    golden = (3 - math.sqrt(5)) / 2
    eps = math.sqrt(np.finfo(float).eps)
    a, b = lower, upper
    v = w = x = a + golden * (b - a)
    step = previous = 0.0
    fv = fw = fx = function(x)
    while True:
        middle = (a + b) / 2
        tol1 = eps * abs(x) + tol / 3
        tol2 = 2 * tol1
        if abs(x - middle) <= tol2 - (b - a) / 2:
            return x
        p = q = r = 0.0
        if abs(previous) > tol1:
            # Fit a parabola.
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2 * (q - r)
            p, q = (-p, q) if q > 0 else (p, -q)
            r, previous = previous, step
        if abs(p) >= abs(q * r / 2) or p <= q * (a - x) or p >= q * (b - x):
            previous = b - x if x < middle else a - x
            step = golden * previous
        else:
            step = p / q
            u = x + step
            if u - a < tol2 or b - u < tol2:
                step = tol1 if x < middle else -tol1
        u = x + (step if abs(step) >= tol1 else math.copysign(tol1, step or -1))
        fu = function(u)
        if fu <= fx:
            a, b = (a, x) if u < x else (x, b)
            v, fv, w, fw, x, fx = w, fw, x, fx, u, fu
        else:
            a, b = (u, b) if u < x else (a, u)
            if fu <= fw or w == x:
                v, fv, w, fw = w, fw, u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu


class CubicSpline:
    """Splines through the rows of ``y``. Cubics through the outer four points fix the ends.

    ``x`` must be strictly increasing.
    """

    def __init__(self, x, y):
        x, y = np.asarray(x, dtype=float), np.atleast_2d(y)
        n = len(x)
        h = np.diff(x)
        slope = np.diff(y, axis=1) / h
        second = np.zeros(y.shape)
        if n > 2:
            right = np.zeros(y.shape)
            right[:, 1:-1] = np.diff(slope, axis=1)
            if n > 3:
                third = right[:, 1:-1] / (x[2:] - x[:-2])
                start = third[:, 1] - third[:, 0]
                stop = third[:, -1] - third[:, -2]
                right[:, 0] = start * h[0] ** 2 / (x[3] - x[0])
                right[:, -1] = -stop * h[-1] ** 2 / (x[-1] - x[-4])
            band = np.zeros((3, n))
            band[0, 1:] = band[2, :-1] = h
            band[1, 1:-1] = 2 * (h[:-1] + h[1:])
            band[1, 0], band[1, -1] = -h[0], -h[-1]
            second = linalg.solve_banded((1, 1), band, right.T).T
        self.x, self.y = x, y
        self.b = slope - h * (second[:, 1:] + 2 * second[:, :-1])
        self.c = 3 * second[:, :-1]
        self.d = np.diff(second, axis=1) / h

    def __call__(self, at):
        """Evaluate every row at ``at``. The outer cubics continue past the ends."""
        i = np.clip(np.searchsorted(self.x, at, side="right") - 1, 0, len(self.x) - 2)
        t = at - self.x[i]
        return self.y[:, i] + t * (self.b[:, i] + t * (self.c[:, i] + t * self.d[:, i]))

    def argmax(self):
        """Return where each row peaks, searching next to its largest value only."""
        rows = np.arange(len(self.y))
        top = self.y.argmax(axis=1)
        best, where = self.y[rows, top], self.x[top].copy()
        for k in (top - 1, top):
            ok = np.flatnonzero((k >= 0) & (k < len(self.x) - 1))
            i = k[ok]
            b, c, d = self.b[ok, i], self.c[ok, i], self.d[ok, i]
            with np.errstate(invalid="ignore", divide="ignore"):
                t = (-c - np.sqrt(c * c - 3 * d * b)) / (3 * d)
                inside = (t > 0) & (t < self.x[i + 1] - self.x[i])
                value = ((d * t + c) * t + b) * t + self.y[ok, i]
                better = inside & (value > best[ok])
            best[ok[better]] = value[better]
            where[ok[better]] = (t + self.x[i])[better]
        return where
