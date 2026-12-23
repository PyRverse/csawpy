# SPDX-License-Identifier: GPL-3.0-or-later
"""Local regression on one covariate.

- ``lowess`` follows src/clowess.c of edgeR 4.10.7, which is R's lowess.
- ``weighted_lowess`` and ``loess_fit`` follow limma 3.68.4.
- ``local_mean`` follows locfit 1.5-9.12 for degree zero, as edgeR calls it.

All are GPL (>= 2). They fit at selected points and interpolate between them, and the
results depend on how those points and their neighbours are chosen.
"""

import numpy as np

_THRESHOLD = 1e-7


def choose_span(n, small_n=50, min_span=0.3):
    """limma's chooseLowessSpan: larger spans for fewer points."""
    return min(min_span + (1 - min_span) * (small_n / n) ** (1 / 3), 1.0)


def _lowess_frames(x, count, delta):
    """List the points to fit, each with its ``count`` nearest neighbours.

    Each entry holds the point, the first neighbour, the end of the range that can have
    weight, the bandwidth and the last point with the same covariate.
    """
    n = len(x)
    # Python floats are much faster than array elements in this loop.
    values = x.tolist()
    left, right, i = 0, count - 1, 0
    frames = []
    while True:
        at = values[i]
        while right < n - 1 and at - values[left] > values[right + 1] - at:
            left += 1
            right += 1
        width = max(at - values[left], values[right] - at)
        stop = np.searchsorted(x, at + 0.999 * width, side="right")
        tied = np.searchsorted(x, at, side="right") - 1
        frames.append((i, left, max(stop, i + 1), width, tied))
        if tied >= n - 1:
            return frames
        i = max(tied + 1, np.searchsorted(x, at + delta, side="right") - 1)


def _lowess_pass(x, y, frames, robustness):
    fitted = np.empty(len(x))
    spread = 0.001 * (x[-1] - x[0])
    last = -1
    for i, left, stop, width, tied in frames:
        near = x[left:stop]
        distance = np.abs(near - x[i])
        with np.errstate(invalid="ignore", divide="ignore"):
            weight = (1 - (distance / width) ** 3) ** 3
        weight[distance <= 0.001 * width] = 1
        weight[distance > 0.999 * width] = 0
        weight *= robustness[left:stop]
        total = weight.sum()
        if total <= 0:
            fitted[i] = y[i]
        else:
            weight /= total
            if width > 0:
                centre = weight @ near
                variance = weight @ (near - centre) ** 2
                if np.sqrt(variance) > spread:
                    weight *= (x[i] - centre) / variance * (near - centre) + 1
            fitted[i] = weight @ y[left:stop]
        if last < i - 1:
            share = (x[last + 1 : i] - x[last]) / (x[i] - x[last])
            fitted[last + 1 : i] = share * fitted[i] + (1 - share) * fitted[last]
        fitted[i + 1 : tied + 1] = fitted[i]
        last = tied
    return fitted


def lowess(x, y, span, iterations):
    """R's lowess with its default spacing. ``y`` may hold several columns.

    ``x`` need not be sorted. ``iterations`` counts the robustness updates.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    columns = y.reshape(len(x), -1)
    out = np.empty(columns.shape)
    n = len(x)
    if n < 2:
        return y.copy()
    order = np.argsort(x, kind="stable")
    x = x[order]
    frames = _lowess_frames(
        x, max(2, min(n, int(span * n + 1e-7))), 0.01 * (x[-1] - x[0])
    )
    for j in range(columns.shape[1]):
        values = columns[order, j]
        robustness = np.ones(n)
        for step in range(iterations + 1):
            fitted = _lowess_pass(x, values, frames, robustness)
            residual = np.abs(values - fitted)
            if step == iterations:
                break
            ordered = np.sort(residual)
            scale = 3 * (ordered[n // 2] + ordered[n - n // 2 - 1])
            if scale < _THRESHOLD * residual.mean():
                break
            with np.errstate(invalid="ignore", divide="ignore"):
                robustness = (1 - (residual / scale) ** 2) ** 2
            robustness[residual <= 0.001 * scale] = 1
            robustness[residual > 0.999 * scale] = 0
        out[order, j] = fitted
    return out.reshape(y.shape)


def _spacing(x, points):
    """limma's distance between fitted points, which ignores the widest gaps."""
    if points >= len(x):
        return 0.0
    covered = np.cumsum(np.sort(np.diff(x)))
    gaps = np.arange(points)
    return np.min(covered[len(covered) - 1 - gaps] / (points - gaps))


def _seeds(x, delta):
    n = len(x)
    seeds = [0]
    while True:
        at = x[seeds[-1]]
        i = np.searchsorted(x, at + delta, side="right")
        # Adding rounds differently from subtracting, and limma subtracts.
        while i < n and x[i] - at <= delta:
            i += 1
        while i - 1 > seeds[-1] and x[i - 1] - at > delta:
            i -= 1
        if i >= n - 1:
            return [*seeds, n - 1]
        seeds.append(int(i))


def _weighted_frame(x, weight, cumulative, seed, target):
    """Extend from a point to the nearest others until their weight reaches ``target``."""
    n = len(x)
    at = x[seed]
    left = right = seed
    total = weight[seed]
    if total < target and n > 1000:
        # Skip ahead by bisection to a radius that is still too small.
        low, high = 0.0, max(at - x[0], x[-1] - at)
        for _ in range(60):
            radius = (low + high) / 2
            i = np.searchsorted(x, at - radius, side="left")
            j = np.searchsorted(x, at + radius, side="right")
            if cumulative[j] - cumulative[i] < target:
                low = radius
            else:
                high = radius
        low *= 1 - 1e-12
        left = min(seed, int(np.searchsorted(x, at - low, side="left")))
        right = max(seed, int(np.searchsorted(x, at + low, side="right")) - 1)
        total = cumulative[right + 1] - cumulative[left]
    while total < target and (left > 0 or right < n - 1):
        if right == n - 1 or (left > 0 and at - x[left - 1] < x[right + 1] - at):
            left -= 1
            total += weight[left]
        else:
            right += 1
            total += weight[right]
    width = max(at - x[left], x[right] - at)
    left = int(np.searchsorted(x, x[left], side="left"))
    right = int(np.searchsorted(x, x[right], side="right"))
    return seed, left, right, width


def _weighted_pass(x, y, weight, frames, robustness):
    fitted = np.empty(len(x))
    step = (x[-1] - x[0]) / len(x)
    last = 0
    for i, left, stop, width in frames:
        near, values = x[left:stop], y[left:stop]
        w = weight[left:stop] * robustness[left:stop]
        if width < _THRESHOLD:
            fitted[i] = (w @ values) / w.sum()
        else:
            w = (1 - (np.abs(x[i] - near) / width) ** 3) ** 3 * w
            total = w.sum()
            centre, mean = (w @ near) / total, (w @ values) / total
            variance = w @ (near - centre) ** 2
            fitted[i] = mean
            if variance >= _THRESHOLD:
                covariance = w @ ((near - centre) * (values - mean))
                fitted[i] += covariance / variance * (x[i] - centre)
        if i - last > 1:
            gap = x[i] - x[last]
            if gap > _THRESHOLD * step:
                slope = (fitted[i] - fitted[last]) / gap
                fitted[last + 1 : i] = fitted[i] + slope * (x[last + 1 : i] - x[i])
            else:
                fitted[last + 1 : i] = (fitted[i] + fitted[last]) / 2
        last = i
    return fitted


def weighted_lowess(x, y, weight, span, iterations, points=200):
    """limma's weightedLowess. ``iterations`` counts all fits, including the first."""
    order = np.argsort(x, kind="stable")
    x, y, weight = x[order], y[order], weight[order]
    cumulative = np.concatenate(([0.0], np.cumsum(weight)))
    target = cumulative[-1] * span
    frames = [
        _weighted_frame(x, weight, cumulative, seed, target)
        for seed in _seeds(x, _spacing(x, points))
    ]
    robustness = np.ones(len(x))
    for step in range(iterations):
        fitted = _weighted_pass(x, y, weight, frames, robustness)
        if step == iterations - 1:
            break
        residual = np.abs(y - fitted)
        rank = np.argsort(residual, kind="stable")
        half = np.cumsum(weight[rank])
        middle = np.flatnonzero(half >= cumulative[-1] / 2)[0]
        scale = 6 * residual[rank[middle]]
        if half[middle] == cumulative[-1] / 2:
            scale = 3 * (residual[rank[middle]] + residual[rank[middle + 1]])
        if scale <= _THRESHOLD * residual.mean():
            break
        robustness = np.where(residual < scale, (1 - (residual / scale) ** 2) ** 2, 0)
    out = np.empty(len(x))
    out[order] = fitted
    return out


def loess_fit(x, y, weight=None, *, span=0.3, iterations=4, limits=(1e-5, 1e5)):
    """limma's loessFit. ``y`` may hold several columns that share the weights.

    Equal weights count as no weights, and then the classic lowess is used. With very
    few points and unequal weights a weighted line is fitted.
    """
    n = len(x)
    if span < 1 / n:
        return np.array(y, dtype=float)
    if weight is not None:
        weight = np.clip(np.nan_to_num(weight, posinf=np.inf), *limits)
        if np.ptp(weight) < 1e-15:
            weight = None
    if weight is None:
        return lowess(x, y, span, iterations - 1)
    columns = np.asarray(y, dtype=float).reshape(n, -1)
    if n < 4 + 1 / span:
        root = np.sqrt(weight)[:, None]
        line = np.column_stack((np.ones(n), x))
        fitted = line @ np.linalg.lstsq(root * line, root * columns, rcond=None)[0]
    else:
        fitted = np.column_stack(
            [
                weighted_lowess(x, column, weight, span, iterations)
                for column in columns.T
            ]
        )
    return fitted.reshape(np.shape(y))


def _locfit_vertices(x, span):
    """Choose locfit's evaluation points and bandwidths.

    Intervals are halved until they are short compared with the bandwidths at their
    ends. A point inside a very short interval copies the mean of the two ends.
    """
    n = len(x)
    count = int(np.floor(n * span + 1e-12))

    def bandwidth(at):
        if count >= n:
            return max(at - x[0], x[-1] - at) * (count / n)
        i = np.searchsorted(x, at)
        near = np.abs(x[max(0, i - count) : i + count] - at)
        return np.partition(near, count - 1)[count - 1]

    points = [x[0], x[-1]]
    widths = [bandwidth(x[0]), bandwidth(x[-1])]
    parents = [None, None]
    pending = [(0, 1)]
    while pending:
        a, b = pending.pop()
        length = points[b] - points[a]
        low = min(widths[a], widths[b]) or max(widths[a], widths[b])
        ratio = length / low if low > 0 else 2 * length / (x[-1] - x[0])
        if ratio <= 0.8:
            continue
        copy = length < 0.8 * min(widths[a], widths[b])
        points.append((points[a] + points[b]) / 2)
        parents.append((a, b) if copy else None)
        widths.append((widths[a] + widths[b]) / 2 if copy else bandwidth(points[-1]))
        middle = len(points) - 1
        pending += [(middle, b), (a, middle)]
    return points, widths, parents


def local_mean(x, y, span):
    """Smooth the columns of ``y`` by tricube-weighted means, as locfit(deg = 0)."""
    if span * len(x) < 2 or len(x) < 2:
        return y.copy()
    if np.ptp(x) == 0:
        return np.tile(y.mean(axis=0), (len(x), 1))
    order = np.argsort(x, kind="stable")
    ordered, values = x[order], y[order]
    points, widths, parents = _locfit_vertices(ordered, span)
    fitted = np.empty((len(points), y.shape[1]))
    for i, (at, width, parent) in enumerate(zip(points, widths, parents, strict=True)):
        total = 0.0
        if parent is None:
            low = np.searchsorted(ordered, at - width, side="left")
            high = np.searchsorted(ordered, at + width, side="right")
            distance = np.abs(ordered[low:high] - at)
            if width > 0:
                weight = np.clip(1 - (distance / width) ** 3, 0, None) ** 3
            else:
                weight = (distance == 0).astype(float)
            total = weight.sum()
        if total > 0:
            fitted[i] = weight @ values[low:high] / total
        else:
            a, b = parent if parent is not None else (0, 1)
            fitted[i] = (fitted[a] + fitted[b]) / 2
    rank = np.argsort(points)
    points = np.asarray(points)[rank]
    # Constant fits have no slope, so locfit joins them by straight lines.
    return np.column_stack([np.interp(x, points, f) for f in fitted[rank].T])
