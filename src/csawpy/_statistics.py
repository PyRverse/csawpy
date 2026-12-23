"""Window tests, dispersions and TMM factors; sources are credited in NOTICE.

The current quasi-likelihood (QL) method is in the _edger folder. The code here for
method="legacy" corresponds to edgeR with legacy=TRUE, robust=FALSE,
abundance.trend=FALSE and prior.count=0.
"""

import sys
import warnings

import numpy as np
import pandas as pd
from scipy import linalg, optimize, special, stats

from ._edger import nb, quasi
from ._labels import check_same_order, few, match_samples, reorder


def _counts(counts):
    original = np.asarray(counts)
    if original.dtype.kind not in "iuf":
        raise ValueError("counts must be numeric integers, not strings or booleans")
    if original.dtype.kind in "iu" and np.any(original > 2**53):
        raise ValueError("counts exceed the exact float64 integer range")
    y = np.asarray(counts, dtype=float)
    if y.ndim != 2 or min(y.shape) == 0 or not np.all(np.isfinite(y)) or np.any(y < 0):
        raise ValueError(
            "counts must be a nonempty finite nonnegative feature-by-sample matrix"
        )
    if np.any(y != np.floor(y)) or np.any(y > 2**53):
        raise ValueError("counts must be integers no greater than 2**53")
    return y


def _positive_vector(values, n, label):
    a = np.asarray(values, dtype=float)
    if a.shape != (n,) or np.any(~np.isfinite(a)) or np.any(a <= 0):
        raise ValueError(f"{label} must contain {n} finite positive values")
    return a


def _design(design, n):
    x = np.asarray(design, dtype=float)
    if x.ndim != 2 or x.shape[0] != n or x.shape[1] == 0 or not np.all(np.isfinite(x)):
        raise ValueError("design must be a finite samples-by-coefficients matrix")
    if np.linalg.matrix_rank(x) != x.shape[1] or x.shape[1] >= n:
        raise ValueError(
            "design must have full column rank and positive residual degrees of freedom"
        )
    return x


def _bh(p):
    p = np.asarray(p, dtype=float)
    valid = np.isfinite(p)
    out = np.full(p.shape, np.nan)
    v = p[valid]
    if not len(v):
        return out
    order = np.argsort(v, kind="stable")
    adjusted = np.minimum.accumulate(
        (v[order] * len(v) / np.arange(1, len(v) + 1))[::-1]
    )[::-1]
    back = np.empty_like(v)
    back[order] = np.minimum(1, adjusted)
    out[valid] = back
    return out


def tmm_factors(
    counts,
    library_sizes=None,
    *,
    weighted=False,
    reference=None,
    logratio_trim=0.3,
    sum_trim=0.05,
):
    """TMM normalization factors with product one.

    The default takes plain trimmed means, as csaw's normFactors. With
    ``weighted=True``, log ratios count by their precision, as in edgeR's
    normLibSizes. That was the only choice up to version 0.1.0rc2.

    For a binding workflow, estimate these on background bins with mapped-fragment
    library sizes, then apply the factors to the selected windows.

    With counts as a DataFrame, a library_sizes Series is matched to its columns by
    name. The result is a plain array in the column order of ``counts``. If the
    windows list the samples in another order, label it first:
    ``pd.Series(factors, index=counts.columns)``.
    """
    y = _counts(counts)
    (library_sizes,) = match_samples(counts, library_sizes=library_sizes)
    lib = _positive_vector(
        y.sum(axis=0) if library_sizes is None else library_sizes,
        y.shape[1],
        "library_sizes",
    )
    if not (0 <= logratio_trim < 0.5 and 0 <= sum_trim < 0.5):
        raise ValueError("trimming fractions must lie in [0, 0.5)")
    y = y[np.any(y > 0, axis=1)]
    if len(y) == 0 or y.shape[1] == 1:
        return np.ones(len(lib))
    if reference is None:
        q75 = np.quantile(y, 0.75, axis=0) / lib
        reference = (
            np.argmax(np.sqrt(y).sum(axis=0))
            if np.median(q75) < 1e-20
            else np.argmin(np.abs(q75 - q75.mean()))
        )
    if (
        isinstance(reference, bool)
        or int(reference) != reference
        or not 0 <= reference < y.shape[1]
    ):
        raise ValueError("reference must be a zero-based sample column index")
    factors = np.ones(y.shape[1])
    r = y[:, int(reference)]
    for j, o in enumerate(y.T):
        good = (o > 0) & (r > 0)
        obs, ref = o[good], r[good]
        if len(obs) == 0:
            continue
        m = np.log2((obs / lib[j]) / (ref / lib[int(reference)]))
        a = (np.log2(obs / lib[j]) + np.log2(ref / lib[int(reference)])) / 2
        # The variances are used only as weights.
        v = (lib[j] - obs) / lib[j] / obs + (lib[int(reference)] - ref) / lib[
            int(reference)
        ] / ref
        if np.max(np.abs(m)) < 1e-6:
            continue
        if weighted and np.any(v <= 0):
            raise ValueError(
                "library_sizes must exceed individual feature counts for weighted TMM"
            )
        n = len(m)
        lo_m, lo_a = np.floor(n * logratio_trim) + 1, np.floor(n * sum_trim) + 1
        mr, ar = stats.rankdata(m), stats.rankdata(a)
        keep = (mr >= lo_m) & (mr <= n + 1 - lo_m) & (ar >= lo_a) & (ar <= n + 1 - lo_a)
        if np.any(keep) and weighted:
            factors[j] = 2 ** (np.sum(m[keep] / v[keep]) / np.sum(1 / v[keep]))
        elif np.any(keep):
            factors[j] = 2 ** np.mean(m[keep])
    return factors / np.exp(np.mean(np.log(factors)))


def filter_windows(counts, library_sizes, *, min_cpm=1.0, min_samples=2):
    """Simple abundance filter, explicitly distinct from csaw filterWindowsGlobal.

    A library_sizes Series is matched to the columns of a counts DataFrame by name.
    """
    y = _counts(counts)
    (library_sizes,) = match_samples(counts, library_sizes=library_sizes)
    lib = _positive_vector(library_sizes, y.shape[1], "library_sizes")
    if (
        not np.isfinite(min_cpm)
        or min_cpm < 0
        or isinstance(min_samples, bool)
        or int(min_samples) != min_samples
        or not 1 <= min_samples <= y.shape[1]
    ):
        raise ValueError("invalid CPM or sample threshold")
    return np.sum(y / lib * 1e6 >= min_cpm, axis=1) >= min_samples


def _loglik(y, mu, phi):
    if phi <= 1e-12:
        return np.sum(special.xlogy(y, mu) - mu - special.gammaln(y + 1))
    r = 1 / phi
    return np.sum(
        special.gammaln(y + r)
        - special.gammaln(r)
        - special.gammaln(y + 1)
        + special.xlogy(y, mu / (mu + r))
        - r * np.log1p(mu / r)
    )


def _fit(y, x, offset, phi):
    if x.shape[1] == 0:
        mu = np.exp(offset)
        return np.zeros(0), mu, _loglik(y, mu, phi)
    beta = np.linalg.lstsq(x, np.log(y + 0.5) - offset, rcond=None)[0]
    mu = np.exp(np.clip(offset + x @ beta, -40, 40))
    ll = _loglik(y, mu, phi)
    for _ in range(150):
        score = x.T @ ((y - mu) / (1 + phi * mu))
        if np.max(np.abs(score)) < 1e-8:
            break
        w = mu / (1 + phi * mu)
        step = np.linalg.lstsq(x.T @ (w[:, None] * x), score, rcond=None)[0]
        scale = 1.0
        accepted = False
        for _ in range(30):
            candidate = beta + scale * step
            new_mu = np.exp(np.clip(offset + x @ candidate, -40, 40))
            new_ll = _loglik(y, new_mu, phi)
            if new_ll >= ll - 1e-10:
                beta, mu, ll = candidate, new_mu, new_ll
                accepted = True
                break
            scale *= 0.5
        if not accepted:
            if np.max(np.abs(score)) < 1e-5:
                break
            raise RuntimeError("negative-binomial fit failed to converge")
    else:
        raise RuntimeError("negative-binomial fit exceeded iteration limit")
    return beta, mu, ll


def _adjusted_loglik(y, x, offset, phi):
    """Cox-Reid adjusted profile log-likelihood of one window.

    Means that converge to zero make the information matrix singular, and its
    determinant then depends on where the solver stopped. In that case use only
    the coefficient directions identified by the other samples. This differs from
    the floored determinant of edgeR by a constant for the window.
    """
    _, mu, ll = _fit(y, x, offset, phi)
    positive = mu >= 1e-6
    if not np.all(positive):
        _, singular, basis = np.linalg.svd(x[positive], full_matrices=False)
        x = x[positive] @ basis[singular > singular[0] * 1e-10].T
        mu = mu[positive]
    info = x.T @ ((mu / (1 + phi * mu))[:, None] * x)
    sign, logdet = np.linalg.slogdet(info)
    return ll - logdet / 2 if sign > 0 else -np.inf


def _deviance(y, mu, phi):
    if phi <= 1e-12:
        return max(0.0, 2 * np.sum(special.xlogy(y, y / mu) - y + mu))
    return max(
        0.0,
        2
        * np.sum(
            special.xlogy(y, y / mu)
            - (y + 1 / phi) * np.log((1 + phi * y) / (1 + phi * mu))
        ),
    )


def _moderate(var, df):
    # limma squeezeVar(...legacy=TRUE,robust=FALSE,covariate=NULL).
    if len(var) < 3:
        return var.copy(), np.zeros(len(var)), var.copy()
    valid = (df > 0) & np.isfinite(var)
    if not np.any(valid):
        raise ValueError("no windows with residual degrees of freedom")
    v, d = var[valid], df[valid]
    if len(v) == 1:
        return var.copy(), np.zeros(len(var)), var.copy()
    med = np.median(v)
    v = np.maximum(v, 1e-5 * (med if med > 0 else 1))
    e = np.log(v) + np.log(d / 2) - special.digamma(d / 2)
    ev = np.var(e, ddof=1) - np.mean(special.polygamma(1, d / 2))
    if ev <= 0:
        prior_df = np.inf
        prior_var = np.mean(v)
        post = np.full(len(var), prior_var)
    else:
        root = optimize.brentq(lambda z: special.polygamma(1, np.exp(z)) - ev, -30, 40)
        prior_df = 2 * np.exp(root)
        prior_var = np.exp(
            e.mean() + special.digamma(prior_df / 2) - np.log(prior_df / 2)
        )
        post = (df * var + prior_df * prior_var) / (df + prior_df)
    return post, np.full(len(var), prior_df), np.full(len(var), prior_var)


def estimate_dispersion(
    counts, design, library_sizes, *, norm_factors=None, min_row_sum=5
):
    """Common NB dispersion by Cox-Reid adjusted profile likelihood.

    Matches the unweighted, unsubsampled edgeR dispCoxReid objective on [0,4].
    ``test_windows`` uses it with ``method="legacy"``. See
    ``estimate_dispersion_trend`` for edgeR's estimateDisp.
    Labelled inputs are matched by sample name, as in ``test_windows``.
    """
    y = _counts(counts)
    design, library_sizes, norm_factors = match_samples(
        counts, design=design, library_sizes=library_sizes, norm_factors=norm_factors
    )
    x = _design(design, y.shape[1])
    lib = _positive_vector(library_sizes, y.shape[1], "library_sizes")
    norm = (
        np.ones(y.shape[1])
        if norm_factors is None
        else _positive_vector(norm_factors, y.shape[1], "norm_factors")
    )
    if not np.isfinite(min_row_sum) or min_row_sum < 0:
        raise ValueError("min_row_sum must be finite and nonnegative")
    y = y[y.sum(axis=1) >= max(min_row_sum, 1)]
    if not len(y):
        raise ValueError("no windows pass min_row_sum")
    offset = np.log(lib * norm)

    def objective(fourth_root):
        phi = fourth_root**4
        value = 0.0
        for row in y:
            value -= _adjusted_loglik(row, x, offset, phi)
        return value

    result = optimize.minimize_scalar(
        objective, bounds=(1e-4, 4**0.25), method="bounded", options={"xatol": 1e-5}
    )
    if not result.success:
        raise RuntimeError("dispersion optimization failed")
    return float(result.x**4)


def estimate_dispersion_trend(
    counts, design, library_sizes, *, norm_factors=None, edger4_deviance=False
):
    """Common and abundance-trended NB dispersions, as edgeR's estimateDisp.

    Return a DataFrame with the average log2 CPM and the trended dispersion of each
    window. Its ``attrs`` hold the common dispersion. Tagwise dispersions are not
    estimated. The current QL test does not use the trend, but it is useful for plots
    of variability and can be passed to ``test_windows``. The p-values then differ a
    little from edgeR's ``glmQLFit(y, design, dispersion=y$trended.dispersion)``, which
    keeps the abundances of ``estimateDisp``. See ``dispersion`` in ``test_windows``.
    Labelled inputs are matched by sample name, as in ``test_windows``, which also
    describes ``edger4_deviance``.
    """
    y = _counts(counts)
    design, library_sizes, norm_factors = match_samples(
        counts, design=design, library_sizes=library_sizes, norm_factors=norm_factors
    )
    x = _design(design, y.shape[1])
    lib = _effective_sizes(library_sizes, norm_factors, y.shape[1])
    common, abundance, trended = nb.estimate_dispersions(
        y, lib, np.log(lib), x, cubic=_cubic(edger4_deviance)
    )
    table = pd.DataFrame(
        {"logCPM": abundance, "dispersion": trended},
        index=counts.index if isinstance(counts, pd.DataFrame) else None,
    )
    table.attrs["common_dispersion"] = float(common)
    return table


def _cubic(edger4_deviance):
    return nb.CUBIC_EDGER_4 if edger4_deviance else nb.CUBIC


def _effective_sizes(library_sizes, norm_factors, n):
    lib = _positive_vector(library_sizes, n, "library_sizes")
    if norm_factors is None:
        return lib
    return lib * _positive_vector(norm_factors, n, "norm_factors")


def _coefficient_positions(coef, design):
    """Find coefficients by name in a labelled design, or by zero-based position."""
    p = np.shape(design)[1]
    wanted = [coef] if np.isscalar(coef) or isinstance(coef, tuple) else list(coef)
    columns = list(design.columns) if isinstance(design, pd.DataFrame) else [*range(p)]
    if not wanted or len(set(wanted)) != len(wanted):
        raise ValueError("coef must name one or more different coefficients")
    positions = []
    for name in wanted:
        if isinstance(name, bool | np.bool_):
            raise ValueError("coef must hold names or zero-based positions")
        if name in columns:
            if columns.count(name) > 1:
                raise ValueError(f"design has several coefficients named {name!r}")
            positions.append(columns.index(name))
        elif isinstance(name, int | np.integer) and 0 <= name < p:
            positions.append(int(name))
        else:
            raise ValueError(f"coef {name!r} is not a coefficient of the design")
    if len(set(positions)) != len(positions):
        raise ValueError("coef must name one or more different coefficients")
    names = [columns[i] for i in positions]
    if len(set(names)) != len(names):
        raise ValueError(f"design has several coefficients with one name: {few(names)}")
    return positions, names


def _contrast_matrix(contrast, design):
    """Return a coefficients-by-contrasts matrix and the names of the contrasts."""
    if isinstance(design, pd.DataFrame):
        contrast = reorder(
            contrast, design.columns, "contrast", "design", "coefficient names"
        )
    c = np.asarray(contrast, dtype=float)
    names = (
        list(contrast.columns)
        if isinstance(contrast, pd.DataFrame)
        else range(1, c.shape[1] + 1 if c.ndim == 2 else 2)
    )
    if len(set(names)) != len(names):
        raise ValueError(f"contrast has duplicate column names: {few(names)}")
    if c.ndim == 1:
        c = c[:, None]
    if (
        c.ndim != 2
        or c.shape[0] != np.shape(design)[1]
        or c.shape[1] == 0
        or not np.all(np.isfinite(c))
        or not np.any(c != 0)
    ):
        raise ValueError(
            "contrast must be a finite nonzero coefficient vector, or a matrix with "
            "one such column for each contrast"
        )
    if np.linalg.matrix_rank(c) != c.shape[1]:
        raise ValueError("the columns of contrast must be linearly independent")
    return c, names


def _window_dispersion(dispersion, n):
    phi = np.asarray(dispersion, dtype=float)
    if phi.shape not in ((), (n,)) or np.any(~np.isfinite(phi)) or np.any(phi < 0):
        raise ValueError("dispersion must be a nonnegative scalar or per-window vector")
    return phi


def _window_offsets(offsets, counts, shape, library_sizes):
    """Check offsets and give each row the mean of the log library sizes."""
    kind = "sample names"
    if isinstance(offsets, pd.DataFrame) and isinstance(counts, pd.DataFrame):
        offsets = reorder(offsets.T, counts.columns, "offsets", "counts", kind).T
        offsets = reorder(offsets, counts.index, "offsets", "counts", "window labels")
    values = np.asarray(offsets, dtype=float)
    if values.shape != shape or not np.all(np.isfinite(values)):
        raise ValueError("offsets must be a finite matrix with the shape of counts")
    return values - values.mean(axis=1, keepdims=True) + np.mean(np.log(library_sizes))


def _outside():
    """Return the warning level of the first caller that is not in this package."""
    level, frame = 1, sys._getframe(1)
    while frame.f_back and frame.f_globals.get("__name__", "").startswith("csawpy."):
        level, frame = level + 1, frame.f_back
    return level


def _warn_few_replicates(x):
    df = x.shape[0] - x.shape[1]
    if df > 2:
        return
    warnings.warn(
        f"Only {df} residual degree{'s' if df > 1 else ''} of freedom "
        f"({x.shape[0]} samples, {x.shape[1]} coefficients). In simulations with "
        "2 against 2 samples and no true difference, 4 to 12 percent of data sets had a "
        "call at FDR 0.05 with edgeR's current method and 4 to 7 percent with the legacy "
        "method. At most 5 percent should. Treat calls as candidates and add replicates "
        "if you can.",
        UserWarning,
        stacklevel=_outside(),
    )


def _warn_poor_series(poor):
    if not poor.any():
        return
    warnings.warn(
        "P-values can be badly wrong. The dispersion divided by the average QL "
        f"dispersion is below 1e-4 and counts are large in {poor.sum()} of {len(poor)} "
        "windows. edgeR's formula for the deviance, also used here, is inaccurate there, "
        "and this can affect the other windows too. See 'Large counts at small working "
        "dispersions' in docs/support.md.",
        UserWarning,
        stacklevel=_outside(),
    )


def test_windows(
    counts,
    design,
    contrast=None,
    *,
    library_sizes,
    dispersion=None,
    norm_factors=None,
    offsets=None,
    coef=None,
    method="ql",
    robust=None,
    abundance_trend=None,
    poisson_bound=None,
    edger4_deviance=False,
):
    """Quasi-likelihood (QL) F-tests for each window.

    The default, ``method="ql"``, is edgeR's current method with ``robust=True``, as in
    the csaw guide: estimateDisp, glmQLFit and glmQLFTest of edgeR 4.10.7. Log2 fold
    changes are shrunk with edgeR's prior count of 0.125. ``method="legacy"`` is the
    older method without robust or trended moderation or shrinkage. It was the only
    one up to version 0.1.0rc2, and its numbers have not changed.

    Give either a ``contrast`` or ``coef``. ``coef`` is a coefficient's name in a
    design DataFrame or its position, starting at zero. A list of coefficients, or a
    matrix with one contrast in each column, is tested jointly, and the table then has
    one ``logFC.<name>`` column for each. The legacy method takes one contrast.

    ``dispersion=None`` estimates a common dispersion. The current method uses the most
    abundant windows for this, and lowers given values above 4 to 4. With a given
    dispersion, abundances (``logCPM``) are computed at a dispersion of 0.05, as edgeR
    does for a DGEList without estimated dispersions. ``offsets`` takes a matrix from
    ``norm_offsets`` in place of ``norm_factors``. ``robust=False`` and
    ``abundance_trend=False`` switch off those parts of the current method.
    ``poisson_bound`` applies to the legacy method and is on by
    default. All-zero windows receive p=1; failed numerical fits raise an error.

    ``edger4_deviance=True`` repeats a mistake of edgeR 4.10.7 in the deviance, which
    edgeR 5.0.1 corrected. It matters only where the ``dispersion`` column divided by
    ``attrs["average_ql_dispersion"]`` is below 1e-4. The option is for exact
    comparisons with edgeR 4 and applies to the current method.

    A UserWarning is given for two or fewer residual degrees of freedom, such as 2
    against 2 samples. Another one is given if, at any step, the dispersion divided
    by the average QL dispersion is below 1e-4 but its product with the largest count of
    a window is above 0.1. P-values can then be badly wrong with either deviance, as in
    edgeR.

    Labels are matched by name and put in the order of ``counts``: the index of a
    design DataFrame and of library_sizes and norm_factors Series against the
    columns of a counts DataFrame, the index of a contrast against the columns of a
    design DataFrame, and the index of a dispersion Series against the rows of a
    counts DataFrame. An offsets DataFrame is matched on both. Different, duplicate or
    missing names raise a ValueError, and so does a default 0, 1, 2, ... index facing
    real names. If counts is a plain array, the labelled sample inputs must agree in
    names and order. Plain arrays and lists are used by position, and so is any label
    with nothing to be compared with, such as a dispersion Series next to a plain
    counts array.
    """
    if method not in ("ql", "legacy"):
        raise ValueError('method must be "ql" or "legacy"')
    if method == "legacy" and (robust or abundance_trend or offsets is not None):
        raise ValueError(
            'method="legacy" has no robust, abundance_trend or offsets option'
        )
    if method == "ql" and poisson_bound:
        raise ValueError('poisson_bound applies only to method="legacy"')
    if method == "legacy" and edger4_deviance:
        raise ValueError('edger4_deviance applies only to method="ql"')
    if offsets is not None and norm_factors is not None:
        raise ValueError("give either offsets or norm_factors")
    if (contrast is None) == (coef is None):
        raise ValueError("give either contrast or coef")
    y = _counts(counts)
    design, library_sizes, norm_factors = match_samples(
        counts,
        by_column={"offsets": offsets},
        design=design,
        library_sizes=library_sizes,
        norm_factors=norm_factors,
    )
    if isinstance(counts, pd.DataFrame):
        dispersion = reorder(
            dispersion, counts.index, "dispersion", "counts", "window labels"
        )
    elif isinstance(offsets, pd.DataFrame) and isinstance(dispersion, pd.Series):
        check_same_order(
            {"offsets": offsets.index, "dispersion": dispersion.index}, "window labels"
        )
    x = _design(design, y.shape[1])
    if coef is None:
        c, names = _contrast_matrix(contrast, design)
        positions = None
    else:
        positions, names = _coefficient_positions(coef, design)
        c = np.eye(x.shape[1])[:, positions]
    lib = _effective_sizes(library_sizes, norm_factors, y.shape[1])
    if dispersion is not None:
        dispersion = _window_dispersion(dispersion, len(y))
    if method == "legacy":
        if c.shape[1] != 1:
            raise ValueError('method="legacy" tests one contrast at a time')
        poisson_bound = True if poisson_bound is None else poisson_bound
        table = _legacy_tests(y, x, c[:, 0], lib, dispersion, poisson_bound)
    else:
        offset = np.log(lib)
        if offsets is not None:
            offset = _window_offsets(offsets, counts, y.shape, lib)
        table = _current_tests(
            y,
            x,
            c,
            positions,
            names,
            lib,
            offset,
            dispersion,
            robust is None or robust,
            abundance_trend is None or abundance_trend,
            _cubic(edger4_deviance),
        )
    if isinstance(counts, pd.DataFrame):
        table.index = counts.index
    _warn_few_replicates(x)
    return table


# The public name starts with "test_", so pytest would otherwise collect it.
test_windows.__test__ = False


def _current_tests(
    y,
    x,
    c,
    positions,
    names,
    lib,
    offset,
    dispersion,
    robust,
    abundance_trend,
    cubic,
):
    if dispersion is None:
        common, abundance, _ = nb.estimate_dispersions(
            y, lib, offset, x, trend=False, cubic=cubic
        )
    else:
        abundance = nb.average_log_cpm(y, np.log(lib))
    fitted = quasi.fit(
        y,
        offset,
        x,
        abundance,
        dispersion=dispersion,
        robust=robust,
        abundance_trend=abundance_trend,
        cubic=cubic,
    )
    change, statistic, rank, total, p = quasi.f_test(
        fitted, None if positions is not None else c, positions
    )
    _warn_poor_series(fitted.poor_series)
    labels = ["logFC"] if len(names) == 1 else [f"logFC.{name}" for name in names]
    table = pd.DataFrame(dict(zip(labels, change.T, strict=True)))
    table = table.assign(
        logCPM=abundance,
        F=statistic,
        PValue=p,
        FDR=_bh(p),
        dispersion=np.broadcast_to(fitted.dispersion, len(y)),
        deviance=fitted.deviance,
        df_residual=fitted.df,
        ql_dispersion=fitted.variance,
        ql_posterior=fitted.posterior,
        prior_df=fitted.prior_df,
        prior_variance=fitted.prior_variance,
        df_total=total,
    )
    table.attrs.update(
        method=f"edgeR 4 QL; robust={bool(robust)}; "
        f"abundance_trend={bool(abundance_trend)}; shrunk logFC",
        df_test=int(rank),
        average_ql_dispersion=float(fitted.average_ql),
    )
    if dispersion is None:
        table.attrs.update(
            common_dispersion=float(common), ql_common=float(fitted.dispersion)
        )
    return table


def _legacy_tests(y, x, c, lib, dispersion, poisson_bound):
    if dispersion is None:
        dispersion = estimate_dispersion(y, x, lib)
    phi = np.broadcast_to(np.asarray(dispersion, dtype=float), len(y)).copy()
    offset = np.log(lib)
    reduced = x @ linalg.null_space(c[None, :])
    df = np.full(len(y), y.shape[1] - x.shape[1], dtype=float)
    dev, lr, logfc = np.zeros((3, len(y)))
    fits = []
    for i, row in enumerate(y):
        if not np.any(row):
            df[i] = 0
            fits.append(np.zeros(y.shape[1]))
            continue
        beta, mu, ll = _fit(row, x, offset, phi[i])
        _, _, ll0 = _fit(row, reduced, offset, phi[i])
        dev[i] = _deviance(row, mu, phi[i])
        lr[i] = max(0, 2 * (ll - ll0))
        logfc[i] = c @ beta / np.log(2)
        nonzero = ~((mu < 1e-4) & (row < 1e-4))
        df[i] = nonzero.sum() - (
            np.linalg.matrix_rank(x[nonzero]) if np.any(nonzero) else 0
        )
        fits.append(mu)
    raw = np.divide(dev, df, out=np.zeros(len(y)), where=df > 0)
    post, prior_df, prior_var = _moderate(raw, df)
    total_df = np.minimum(prior_df + df, len(y) * (y.shape[1] - x.shape[1]))
    fstat = np.divide(lr, post, out=np.where(lr > 0, np.inf, 0.0), where=post > 0)
    pval = stats.f.sf(fstat, 1, total_df)
    zero = y.sum(axis=1) == 0
    pval[zero] = 1
    if poisson_bound:
        for i, row in enumerate(y):
            if not zero[i] and np.any(post[i] * (1 + phi[i] * fits[i]) < 1):
                _, _, ll = _fit(row, x, offset, 0)
                _, _, ll0 = _fit(row, reduced, offset, 0)
                pval[i] = max(pval[i], stats.chi2.sf(max(0, 2 * (ll - ll0)), 1))
    if np.any((df == 0) & ~zero):
        warnings.warn(
            "Some nonzero windows have no residual degrees of freedom; inspect df_residual",
            RuntimeWarning,
            stacklevel=_outside(),
        )
    table = pd.DataFrame(
        {
            "logFC": logfc,
            "F": fstat,
            "PValue": pval,
            "FDR": _bh(pval),
            "dispersion": phi,
            "deviance": dev,
            "df_residual": df,
            "ql_dispersion": raw,
            "ql_posterior": post,
            "prior_df": prior_df,
            "prior_variance": prior_var,
            "df_total": total_df,
        },
    )
    table.attrs["method"] = "edgeR legacy nonrobust untrended QL; unshrunk logFC"
    return table
