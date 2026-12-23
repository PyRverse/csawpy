# SPDX-License-Identifier: GPL-3.0-or-later
"""Negative-binomial log-linear models, one for each row, fitted together.

Adapted from edgeR 4.10.7 (GPL >= 2): glm.c, compute_nbdev.c, compute_apl.c,
add_prior_count.c, compute_cpm.c, estimateDisp.R, dispCoxReid.R and systematicSubset.R.
One constant of the deviance is that of edgeR 5.0.1, see CUBIC.
The solvers keep edgeR's starting values, damping and stopping rules, because results
near a boundary depend on them. edgeR gives up after a fixed number of steps; the few
rows left then are finished here by Newton's method.
"""

import numpy as np
from scipy import special

from .numerics import CubicSpline, brent_minimum
from .smooth import choose_span, local_mean

# Counts handled at once. Larger blocks are faster and need more memory.
BLOCK = 800_000
_LOG2 = np.log(2)
_GRID = np.linspace(-10, 10, 21)
# Below this dispersion the deviance is computed with a short series. The quasi-likelihood
# test passes the dispersion divided by the average quasi-dispersion.
SERIES_LIMIT = 1e-4
# Factor of the last term in this series. edgeR 4.10.7 writes 2/3 in whole numbers, which
# gives 0. edgeR 5.0.1 has the right value.
CUBIC = 2 / 3
CUBIC_EDGER_4 = 0.0


def blocks(rows, samples):
    """Split rows into slices, which bounds the memory for temporary arrays."""
    n, size = rows, -(-BLOCK // samples)
    return [slice(i, min(i + size, n)) for i in range(0, n, size)]


def row_values(value, rows):
    """Select rows of a dispersion or offset, unless it is shared by all of them."""
    value = np.asarray(value, dtype=float)
    return value if value.ndim == 0 else value[rows]


def _offsets(offset, shape):
    return np.broadcast_to(np.asarray(offset, dtype=float), shape)


def _dispersions(dispersion, shape):
    dispersion = np.asarray(dispersion, dtype=float)
    if dispersion.ndim == 1:
        dispersion = dispersion[:, None]
    return np.broadcast_to(dispersion, shape)


def unit_deviance(y, mean, dispersion, cubic=CUBIC):
    """Return the deviance of each count.

    edgeR uses an expansion near the Poisson limit and a gamma limit for large
    dispersed means, where the exact formula loses all its digits. The expansion is
    only good while the dispersion times the count and the mean is far below one, see
    series_is_poor.
    """
    y = y + 1e-8
    mean = mean + 1e-8
    phi = _dispersions(dispersion, y.shape)
    with np.errstate(all="ignore"):
        ratio = np.log(y / mean)
        poisson = phi < SERIES_LIMIT
        size = 1 / np.where(poisson, 1, phi)
        out = 2 * (y * ratio + (y + size) * np.log((mean + size) / (y + size)))
        gamma = mean * phi > 1e6
        if gamma.any():
            m = mean[gamma]
            out[gamma] = (
                2 * ((y[gamma] - m) / m - ratio[gamma]) * m / (1 + m * phi[gamma])
            )
        if poisson.any():
            a, m, f = y[poisson], mean[poisson], phi[poisson]
            r = a - m
            last = 0.5 * r * r * f * (1 + f * (cubic * r - a))
            out[poisson] = 2 * (a * ratio[poisson] - r - last)
        return np.maximum(out, 0)


def series_is_poor(y, dispersion):
    """Say in which rows the series is used although it may be inaccurate.

    For a small change its relative error is about the third power of the dispersion
    times the count, so 0.1 percent at the limit used here. It is larger for big changes.
    """
    phi = np.asarray(dispersion, dtype=float)
    return (phi < SERIES_LIMIT) & (phi * y.max(axis=1) > 0.1)


def deviance(y, mean, dispersion, cubic=CUBIC):
    return unit_deviance(y, mean, dispersion, cubic).sum(axis=1)


def one_way_groups(design):
    """Return a representative row and the group of each sample, or (None, None).

    This applies when the design has as many distinct rows as columns. Each group then
    has its own mean and can be fitted on its own.
    """
    size = np.abs(design).max(axis=0, initial=0)
    rounded = np.round(design / np.where(size > 0, size, 1), 12) + 0.0
    unique, first, group = np.unique(
        rounded, axis=0, return_index=True, return_inverse=True
    )
    if len(unique) != design.shape[1]:
        return None, None
    return first, np.ravel(group)


def _finish(y, offset, phi, design, beta):
    """Bring fits that scoring left unfinished to the maximum of the likelihood.

    Fisher scoring can swing around the maximum when counts are very dispersed. The
    likelihood is concave in the coefficients, so Newton steps with the observed
    information, halved until the likelihood stops falling, do reach it.
    """
    products = (design[:, :, None] * design[:, None, :]).reshape(len(design), -1)
    p = design.shape[1]

    def likelihood(rows, beta):
        eta = offset[rows] + beta @ design.T
        with np.errstate(over="ignore", invalid="ignore"):
            mean, f = np.exp(eta), phi[rows]
            log = np.log1p(f * mean)
            size = np.divide(log, f, out=mean.copy(), where=f > 0)
            return np.sum(y[rows] * (eta - log) - size, axis=1), mean

    beta, active = beta.copy(), np.arange(len(y))
    value, mean = likelihood(active, beta)
    for _ in range(200):
        scale = 1 + phi[active] * mean
        score = ((y[active] - mean) / scale) @ design
        weight = mean / scale * ((1 + phi[active] * y[active]) / scale)
        information = (weight @ products).reshape(-1, p, p)
        damping = 1e-13 * np.einsum("nii->ni", information).max(axis=1) + 1e-13
        step = _solve_damped(information, score, damping)
        gain = np.sum(score * step, axis=1)
        go = ~(gain < 1e-10)
        for _ in range(60):
            i = np.flatnonzero(go)
            if not len(i):
                break
            new = beta[active[i]] + step[i]
            new_value, new_mean = likelihood(active[i], new)
            better = new_value >= value[i]
            j = i[better]
            beta[active[j]] = new[better]
            value[j], mean[j] = new_value[better], new_mean[better]
            go[j] = False
            step[i[~better]] /= 2
        # Without a better point the fit is as good as rounding allows, if edgeR's own
        # stopping rule holds as well.
        more = np.where(go, ~(gain < 1e-6), ~(gain < 1e-10))
        if go[more].any():
            break
        active, value, mean = active[more], value[more], mean[more]
        if not len(active):
            return beta
    raise RuntimeError(
        f"negative-binomial fit failed to converge for {len(active)} windows"
    )


def fit_mean(y, offset, dispersion, start=None):
    """Fit one log mean to each row by Fisher scoring, as mglmOneGroup.

    Rows without counts give minus infinity.
    """
    offset = _offsets(offset, y.shape)
    phi = _dispersions(dispersion, y.shape)
    size = np.exp(offset)
    with np.errstate(divide="ignore"):
        beta = np.log((y / size).mean(axis=1))
    active = np.flatnonzero(np.isfinite(beta))
    if start is not None:
        beta[active] = start[active]
    current = beta[active]
    y, size, phi = y[active], size[active], phi[active]
    for _ in range(50):
        if not len(active):
            break
        mean = np.exp(current)[:, None] * size
        variance = 1 + mean * phi
        step = ((y - mean) / variance).sum(axis=1) / (mean / variance).sum(axis=1)
        current = current + step
        beta[active] = current
        more = ~(np.abs(step) < 1e-10)
        if not more.all():
            active, current = active[more], current[more]
            y, size, phi = y[more], size[more], phi[more]
    if len(active):
        ratio = np.log((y / size).mean(axis=1))
        current = np.where(np.isfinite(current), current, ratio)[:, None]
        one = np.ones((y.shape[1], 1))
        beta[active] = _finish(y, np.log(size), phi, one, current)[:, 0]
    return beta


def _solve_damped(information, score, damping):
    """Solve for a scoring step in each row by Cholesky factors.

    ``damping`` is added to the diagonals and raised in place, tenfold at a time, where
    a matrix is not positive definite.
    """
    n, p = score.shape
    lower = np.zeros((n, p, p))
    rows = np.arange(n)
    while len(rows):
        failed = np.zeros(len(rows), dtype=bool)
        a, factor = information[rows], np.zeros((len(rows), p, p))
        for j in range(p):
            head = factor[:, j, :j]
            pivot = a[:, j, j] + damping[rows] - np.sum(head**2, axis=1)
            failed |= ~(pivot > 0)
            factor[:, j, j] = np.sqrt(np.where(failed, 1, pivot))
            below = a[:, j + 1 :, j] - np.einsum(
                "nik,nk->ni", factor[:, j + 1 :, :j], head
            )
            factor[:, j + 1 :, j] = below / factor[:, j, j][:, None]
        lower[rows[~failed]] = factor[~failed]
        rows = rows[failed]
        # A matrix with missing values can never be factored.
        if len(rows) and not np.isfinite(information[rows]).all():
            raise FloatingPointError("negative-binomial fit overflowed")
        damping[rows] *= 10
    step = score.copy()
    for j in range(p):
        step[:, j] -= np.sum(lower[:, j, :j] * step[:, :j], axis=1)
        step[:, j] /= lower[:, j, j]
    for j in reversed(range(p)):
        step[:, j] -= np.sum(lower[:, j + 1 :, j] * step[:, j + 1 :], axis=1)
        step[:, j] /= lower[:, j, j]
    return step


def _null_start(y, offset, phi, design):
    """Start from equal expression in all samples, as mglmLevenberg."""
    size = np.exp(offset)
    weight = size / (1 + phi * size)
    level = np.log((y * weight / size).sum(axis=1) / weight.sum(axis=1))
    ones = np.linalg.lstsq(design, np.ones(len(design)), rcond=None)[0]
    return level[:, None] * ones


def _fit_levenberg(y, offset, phi, design, start, finish, cubic):
    """Fisher scoring with Levenberg damping, as fit_leven_vec in glm.c."""
    n, p = len(y), design.shape[1]
    coefficients = np.full((n, p), np.nan)
    means = np.zeros(y.shape)
    # Rows without counts keep missing coefficients and means of zero.
    active = np.flatnonzero(y.max(axis=1) >= 1e-10)
    if not len(active):
        return coefficients, means
    y, offset, phi = y[active], offset[active], phi[active]
    if start is None:
        beta = _null_start(y, offset, phi, design)
    else:
        beta = start[active].copy()
    products = (design[:, :, None] * design[:, None, :]).reshape(len(design), -1)
    top = y.max(axis=1)
    mean = np.exp(offset + beta @ design.T)
    dev = deviance(y, mean, phi, cubic)
    damping = np.zeros(len(active))
    largest = np.full(len(active), -1.0)
    for iteration in range(250):
        variance = 1 + mean * phi
        score = ((y - mean) / variance) @ design
        information = ((mean / variance) @ products).reshape(-1, p, p)
        diagonal = np.einsum("nii->ni", information)
        largest = np.maximum(largest, diagonal.max(axis=1))
        if iteration == 0:
            damping = np.maximum(largest * 1e-6, 1e-13)
        step = np.empty(beta.shape)
        done = np.zeros(len(y), dtype=bool)
        first = np.zeros(len(y), dtype=bool)
        pending, attempt = np.arange(len(y)), 0
        while len(pending):
            attempt += 1
            i = pending
            lam = damping[i]
            step[i] = _solve_damped(information[i], score[i], lam)
            damping[i] = lam
            new_beta = beta[i] + step[i]
            with np.errstate(over="ignore"):
                new_mean = np.exp(offset[i] + new_beta @ design.T)
            new_dev = deviance(y[i], new_mean, phi[i], cubic)
            negligible = new_dev / top[i] < 1e-13
            done[i] |= negligible
            better = (new_dev <= dev[i]) | negligible
            j = i[better]
            beta[j], mean[j], dev[j] = (
                new_beta[better],
                new_mean[better],
                new_dev[better],
            )
            first[j] = attempt == 1
            worse = i[~better]
            damping[worse] *= 2
            stuck = damping[worse] / largest[worse] > 1e13
            done[worse[stuck]] = True
            pending = worse[~stuck]
        done |= np.sum(score * step, axis=1) < 1e-6
        coefficients[active[done]] = beta[done]
        means[active[done]] = mean[done]
        if done.all():
            return coefficients, means
        damping[first] /= 10
        go = ~done
        active, y, offset, phi, top = (v[go] for v in (active, y, offset, phi, top))
        beta, mean, dev = beta[go], mean[go], dev[go]
        damping, largest = damping[go], largest[go]
    if finish:
        beta = _finish(y, offset, phi, design, beta)
        mean = np.exp(offset + beta @ design.T)
    coefficients[active], means[active] = beta, mean
    return coefficients, means


def fit(y, offset, dispersion, design, start=None, *, finish=True, cubic=CUBIC):
    """Fit each row and return its coefficients, on the natural log scale, and means.

    ``start`` takes coefficients from an earlier fit. ``finish=False`` keeps rows where
    edgeR gives up, near the maximum, as they are. Groups without counts get very
    negative coefficients and means of zero.
    """
    offset = _offsets(offset, y.shape)
    p = design.shape[1]
    if p == 0:
        return np.zeros((len(y), 0)), np.exp(offset)
    phi = _dispersions(dispersion, y.shape)
    first, group = one_way_groups(design)
    if group is None:
        return _fit_levenberg(y, offset, phi, design, start, finish, cubic)
    levels = np.empty((len(y), p))
    if start is not None:
        start = start @ design[first].T
    for k in range(p):
        j = group == k
        guess = None if start is None else start[:, k]
        levels[:, k] = fit_mean(y[:, j], offset[:, j], phi[:, j], guess)
    levels = np.maximum(levels, -1e8)
    coefficients = np.linalg.solve(design[first], levels.T).T
    return coefficients, np.exp(offset + levels[:, group])


def _log_gamma(y, size):
    """Return the log gamma function of ``y + size``, by table for a common size."""
    top = int(y.max(initial=0))
    if size.strides == (0, 0) and top < y.size:
        return special.gammaln(np.arange(top + 1) + size[0, 0])[y.astype(np.intp)]
    return special.gammaln(y + size)


def log_likelihood(y, mean, dispersion):
    """Return the log-likelihood of each row. Counts must be whole numbers.

    Means of exactly zero belong to groups without counts and contribute nothing.
    """
    phi = _dispersions(dispersion, y.shape)
    seen = mean > 0
    m = np.where(seen, mean, 1)
    poisson = phi <= 0
    if poisson.all():
        out = y * np.log(m) - m
    else:
        size = (
            np.broadcast_to(1 / phi[0, 0], y.shape)
            if phi.strides == (0, 0)
            else 1 / np.where(poisson, 1, phi)
        )
        both = np.log(m + size)
        out = (
            y * np.log(m)
            - y * both
            + size * np.log(size)
            - size * both
            + _log_gamma(y, size)
            - special.gammaln(size)
        )
        if poisson.any():
            out[poisson] = (y * np.log(m) - m)[poisson]
    out = out - _log_gamma(y, np.broadcast_to(1.0, y.shape))
    return np.where(seen, out, 0).sum(axis=1)


def _half_log_determinant(matrix):
    """Return half the log determinant of each information matrix.

    edgeR replaces the half log of a pivot below 1e-10 by log(1e-10). Pivots that are
    only rounding error of a large diagonal are treated in the same way here.
    """
    a = matrix.copy()
    out = np.zeros(len(a))
    floor = np.maximum(1e-10, 1e-14 * np.einsum("nii->ni", a))
    for k in reversed(range(a.shape[1])):
        pivot = a[:, k, k].copy()
        ok = pivot >= floor[:, k]
        safe = np.where(ok, pivot, 1)
        out += np.where(ok, 0.5 * np.log(safe), np.log(1e-10))
        column = np.where(ok[:, None], a[:, :k, k], 0)
        a[:, :k, :k] -= column[:, :, None] * column[:, None, :] / safe[:, None, None]
    return out


def adjusted_profile_likelihood(
    y, offset, dispersion, design, start=None, *, cubic=CUBIC
):
    """Return the Cox-Reid adjusted log-likelihood of each row, and its coefficients.

    Unfinished fits are kept, so that estimated dispersions follow edgeR closely.
    """
    coefficients, mean = fit(
        y, offset, dispersion, design, start, finish=False, cubic=cubic
    )
    value = log_likelihood(y, mean, dispersion)
    weight = mean / (1 + _dispersions(dispersion, y.shape) * mean)
    p = design.shape[1]
    if p == 1:
        # Like edgeR, leave out the constant that depends on the design.
        with np.errstate(divide="ignore"):
            value -= 0.5 * np.log(np.abs(weight.sum(axis=1)))
    else:
        products = (design[:, :, None] * design[:, None, :]).reshape(len(design), -1)
        value -= _half_log_determinant((weight @ products).reshape(-1, p, p))
    return value, coefficients


def add_prior(y, offset, prior):
    """Add a prior count in proportion to each library, and twice that to its size."""
    size = np.exp(_offsets(offset, y.shape))
    added = prior * size / size.mean(axis=1, keepdims=True)
    return y + added, np.log(size + 2 * added)


def average_log_cpm(y, offset, dispersion=0.05, prior=2.0):
    """Return the average log2 counts per million of each row, as aveLogCPM.

    Values are rounded to twelve decimals. Rows with equal counts then tie on every
    machine, and the smoothers treat tied and nearly tied values differently.
    """
    out = np.empty(len(y))
    offset = _offsets(offset, y.shape)
    for i in blocks(*y.shape):
        values, shifted = add_prior(y[i], offset[i], prior)
        out[i] = fit_mean(values, shifted, row_values(dispersion, i))
    return np.round((out + np.log(1e6)) / _LOG2, 12)


def _systematic_subset(size, order_by):
    ratio = len(order_by) // size
    if ratio <= 1:
        return np.arange(len(order_by))
    return np.argsort(order_by, kind="stable")[ratio // 2 :: ratio]


def common_dispersion(y, offset, design, *, min_row_sum=5, subset=10_000, cubic=CUBIC):
    """Return the common dispersion between 0 and 4, as dispCoxReid.

    With at least twice ``subset`` rows, use rows spread evenly over the abundances.
    """
    offset = _offsets(offset, y.shape)
    keep = y.sum(axis=1) >= min_row_sum
    y, offset = y[keep], offset[keep]
    if not len(y):
        raise ValueError(f"no windows have at least {min_row_sum} counts")
    if subset is not None and subset <= len(y) / 2:
        keep = _systematic_subset(subset, average_log_cpm(y, offset))
        y, offset = y[keep], offset[keep]

    def objective(root):
        return -sum(
            adjusted_profile_likelihood(y[i], offset[i], root**4, design, cubic=cubic)[
                0
            ].sum()
            for i in blocks(*y.shape)
        )

    return float(brent_minimum(objective, 0.0, 4**0.25, 1e-5) ** 4)


def _independent_columns(design):
    columns = []
    for j in range(design.shape[1]):
        if np.linalg.matrix_rank(design[:, [*columns, j]]) > len(columns):
            columns.append(j)
    return design[:, columns]


def _likelihood_grid(y, offset, design, cubic):
    """Return the adjusted likelihood of each row over the grid of dispersions.

    Samples whose count and mean are zero carry no information, and are left out
    together with the coefficients that only they determine.
    """
    out = np.zeros((len(y), len(_GRID)))
    empty = np.empty(y.shape, dtype=bool)
    for i in blocks(*y.shape):
        mean = fit(y[i], offset[i], 0.05, design)[1]
        empty[i] = (y[i] < 1e-4) & (mean < 1e-4)
    patterns, member = np.unique(empty, axis=0, return_inverse=True)
    order = np.argsort(np.ravel(member), kind="stable")
    ends = np.cumsum(np.bincount(np.ravel(member), minlength=len(patterns)))
    for pattern, rows in zip(patterns, np.split(order, ends[:-1]), strict=True):
        kept = ~pattern
        reduced = design if kept.all() else _independent_columns(design[kept])
        if reduced.shape[0] == reduced.shape[1]:
            continue
        for block in blocks(len(rows), y.shape[1]):
            i = np.ix_(rows[block], kept)
            counts, shifts, start = y[i], offset[i], None
            for j, value in enumerate(_GRID):
                out[rows[block], j], start = adjusted_profile_likelihood(
                    counts, shifts, 0.1 * 2**value, reduced, start, cubic=cubic
                )
    return out


def estimate_dispersions(y, library_sizes, offset, design, *, trend=True, cubic=CUBIC):
    """Return the common dispersion, average log CPM and trended dispersion.

    This is edgeR's estimateDisp without tagwise dispersions. Rows with fewer than five
    counts are left out and get the trend at the lowest abundance used. ``offset`` is
    for fitting, and ``library_sizes`` include any normalization factors.
    """
    offset = _offsets(offset, y.shape)
    used = y.sum(axis=1) >= 5
    if not used.any():
        raise ValueError("no windows have at least 5 counts")
    grid = _likelihood_grid(y[used], offset[used], design, cubic)
    common = 0.1 * 2 ** CubicSpline(_GRID, grid.sum(axis=0)).argmax()[0]
    abundance = average_log_cpm(y, np.log(library_sizes), common)
    if not trend:
        return common, abundance, None
    covariate = abundance[used]
    smoothed = local_mean(covariate, grid, choose_span(len(grid)))
    fitted = 0.1 * 2 ** CubicSpline(_GRID, smoothed).argmax()
    trended = np.full(len(y), fitted[covariate.argmin()])
    trended[used] = fitted
    return common, abundance, trended
