"""Statistics of weighted posterior samples, used by ``Sampler.summary()``"""

import numpy as np

from .smc import effective_sample_size
from .warn import warn

# summary() warns about the parameters whose 1D posterior density at the median is
# below this fraction of the density at the main mode: the median falls between modes
# (or on a flat tail far from a peak at a prior limit). Unimodal posteriors, also
# moderately skewed ones, keep the ratio above this value (e.g.: it is 0.5 for an
# exponential)
MODE_GAP = 0.4
# summary() also warns about the parameters with a second mode: a secondary peak of
# the KDE separated from a higher one by a valley below MODE_VALLEY times its height,
# whose basin (the mass between the lowest points that separate it from higher peaks,
# or the limits) holds more than MODE_MINOR_MASS of the posterior. It catches the
# bimodal posteriors whose median falls on the shoulder of a peak, missed by
# MODE_GAP. The basin mass ignores small bumps on the flank or tail of a peak, and the
# limits are strict enough that unimodal posteriors (symmetric, skewed, heavy-tailed or
# flat), sampled with a few hundred weighted points, are rarely flagged. The warning
# is about the joint posterior: it gives the values of all the parameters in the two
# solutions (see warn_mode_gaps())
MODE_VALLEY = 0.5
MODE_MINOR_MASS = 0.2
# Order of the parameters in the table of the two solutions
TABLE_ORDER = ("met", "loga", "bf_min", "bf_amp", "dm", "Av", "DR", "Rv")
# summary() warns about the parameters with more than this fraction of the posterior
# within 1% of the width of the prior from one of its limits (a flat posterior gives
# ~0.01): the posterior piles up against that limit and is truncated by it. Limits at
# the lowest valid value of a parameter (e.g.: Av=0, DR=0) are not checked, as low
# values there are expected; limits at the edges of the isochrone grid (met, loga)
# give their own warning, as only a wider grid can extend them
EDGE_FRAC_WARN = 0.1
# Parameters whose valid range is that of the isochrone grid
GRID_PARAMS = ("met", "loga")


def weighted_stats(
    x: np.ndarray, weights: np.ndarray, bounds: np.ndarray
) -> dict[str, np.ndarray]:
    """Weighted median, mean, main mode, STDDEV, and 16th and 84th percentiles of
    each column of ``x``, the density at the median relative to that at the mode
    (``gap``), and the mass, limits and valley depth of the second mode (``split,
    split_lo, split_hi, split_depth``, see :py:func:`second_mode`).

    :param x: Samples, shape ``(N, n_cols)``
    :type x: np.ndarray
    :param weights: Importance weights of the samples
    :type weights: np.ndarray
    :param bounds: ``(min, max)`` limits of each column, shape ``(n_cols, 2)``
    :type bounds: np.ndarray

    :return: Dictionary with the keys ``median, mean, mode, std, p16, p84, gap,
        split, split_lo, split_hi, split_depth``, each an array with one value per
        column
    :rtype: dict[str, np.ndarray]
    """
    w_sum = np.sum(weights)
    mean = np.sum(weights[:, None] * x, axis=0) / w_sum
    var = np.sum(weights[:, None] * (x - mean) ** 2, axis=0) / w_sum
    p16, p50, p84 = np.percentile(
        x, (16, 50, 84), axis=0, weights=weights, method="inverted_cdf"
    )
    n_cols = x.shape[1]
    mode, gap = np.array(p50, dtype=float), np.ones(n_cols)
    split = np.zeros(n_cols)
    split_lo, split_hi, split_depth = np.full((3, n_cols), np.nan)
    for j, (lo, hi) in enumerate(bounds):
        kde = weighted_kde(x[:, j], weights, lo, hi)
        if kde is None:  # no spread: the mode is the median
            continue
        grid, dens = kde
        mode[j] = grid[np.argmax(dens)]
        gap[j] = np.interp(p50[j], grid, dens) / dens.max()
        split[j], _, split_lo[j], split_hi[j], split_depth[j] = second_mode(grid, dens)
    return {
        "median": p50,
        "mean": mean,
        "mode": mode,
        "std": np.sqrt(var),
        "p16": p16,
        "p84": p84,
        "gap": gap,
        "split": split,
        "split_lo": split_lo,
        "split_hi": split_hi,
        "split_depth": split_depth,
    }


def second_mode(
    grid: np.ndarray, dens: np.ndarray
) -> tuple[float, float, float, float, float]:
    """Mass, location, limits and valley depth of the largest secondary peak of a
    density that is separated from a higher peak by a valley below ``MODE_VALLEY``
    times its height.

    The peaks are found on the density padded with zeros, so that a posterior that
    piles up against a limit where it is reflected (see :py:func:`weighted_kde`) has
    a peak there. The valley of a peak is its base level (its height minus its
    topographic prominence), the higher of the lowest points that separate it from a
    higher peak (or from the ends) on each side, and its mass is that of its basin,
    the density between those two lowest points. Small bumps on the flank or the tail
    of a peak have a small basin.

    :param grid: Points where the density is evaluated
    :type grid: np.ndarray
    :param dens: Density (not normalized)
    :type dens: np.ndarray

    :return: Fraction of the mass in the basin of the largest such secondary peak,
        its location, the limits of its basin (its two lowest points, ``-inf`` or
        ``inf`` at the ends of the grid), and its base level relative to its height
        (smaller: deeper valley), or ``(0, nan, nan, nan, nan)`` if there is none
    :rtype: tuple[float, float, float, float, float]
    """
    from scipy.signal import find_peaks

    none = (0.0, np.nan, np.nan, np.nan, np.nan)
    total = float(np.sum(dens))
    padded = np.concatenate([[0.0], dens, [0.0]])
    idx, props = find_peaks(padded, prominence=0.0)
    if len(idx) < 2 or total <= 0:
        return none
    cum = np.concatenate([[0.0], np.cumsum(dens)])
    main = idx[np.argmax(padded[idx])]
    best = none
    for i, prom, lb, rb in zip(
        idx, props["prominences"], props["left_bases"], props["right_bases"]
    ):
        height = padded[i]
        if i == main or (height - prom) >= MODE_VALLEY * height:
            continue
        # Density strictly between the bases (padded indices lb, rb)
        m = float(cum[rb - 1] - cum[lb]) / total
        if m > best[0]:
            lo = float(grid[lb - 1]) if lb > 0 else -np.inf
            hi = float(grid[rb - 1]) if rb <= len(dens) else np.inf
            best = (m, float(grid[i - 1]), lo, hi, float((height - prom) / height))
    return best


def edge_fractions(
    samples: np.ndarray, weights: np.ndarray, bounds: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Fraction of the posterior (sum of the weights) within ``1%`` of the width of
    the prior from its lower and upper limits.

    :param samples: Samples, shape ``(N, n_params)``
    :type samples: np.ndarray
    :param weights: Importance weights of the samples
    :type weights: np.ndarray
    :param bounds: ``(min, max)`` limits of each prior, shape ``(n_params, 2)``
    :type bounds: np.ndarray

    :return: ``(edge_low, edge_high)``, one value per parameter
    :rtype: tuple[np.ndarray, np.ndarray]
    """
    w_sum = np.sum(weights)
    low, high = bounds.T
    edge = 0.01 * (high - low)
    edge_low = np.sum(weights[:, None] * (samples <= low + edge), axis=0) / w_sum
    edge_high = np.sum(weights[:, None] * (samples >= high - edge), axis=0) / w_sum
    return edge_low, edge_high


def warn_edges(
    names: list[str],
    edge_low: np.ndarray,
    edge_high: np.ndarray,
    bounds: np.ndarray,
    valid: np.ndarray,
) -> None:
    """Warn about the parameters whose posterior piles up against a limit of its
    prior (more than ``EDGE_FRAC_WARN`` of the posterior within ``1%`` of the width of
    the prior from it, see :py:func:`edge_fractions`). Limits at the lowest valid
    value of a parameter (e.g.: ``Av=0``) are not checked; limits at the edges of the
    isochrone grid (``met, loga``) give their own warning.

    :param names: Names of the parameters
    :type names: list[str]
    :param edge_low: Fraction of the posterior at the lower limit, per parameter
    :type edge_low: np.ndarray
    :param edge_high: Fraction of the posterior at the upper limit, per parameter
    :type edge_high: np.ndarray
    :param bounds: ``(min, max)`` limits of each prior, shape ``(n_params, 2)``
    :type bounds: np.ndarray
    :param valid: ``(min, max)`` valid values of each parameter (the isochrone grid
        for ``met, loga``), shape ``(n_params, 2)``
    :type valid: np.ndarray
    """
    for par, fracs, lims, valid_lims in zip(
        names, zip(edge_low, edge_high), bounds, valid
    ):
        for side, frac, lim, valid_lim in zip(
            ("lower", "upper"), fracs, lims, valid_lims
        ):
            if frac <= EDGE_FRAC_WARN:
                continue
            at_valid = bool(np.isclose(lim, valid_lim))
            if at_valid and par not in GRID_PARAMS:
                # Lowest valid value of the parameter (e.g.: Av=0): expected
                continue
            pct = f"{100 * frac:.0f}% of it within 1% of the width of the prior"
            if at_valid:
                msg = (
                    f"The posterior of '{par}' piles up against the {side} limit of "
                    + f"the isochrone grid ({lim:.4g}; {pct}): the solution may lie "
                    + "outside the grid"
                )
            else:
                msg = (
                    f"The posterior of '{par}' piles up against the {side} limit of "
                    + f"its prior ({lim:.4g}; {pct}): the prior is probably too narrow"
                )
            # The warning points to the caller of this function
            warn(msg, stacklevel=2)


def warn_mode_gaps(
    names: list[str],
    samples: np.ndarray,
    weights: np.ndarray,
    stats: dict[str, np.ndarray],
    median: dict[str, float],
    mode: dict[str, float],
) -> None:
    """Warn about a multimodal posterior.

    If any parameter has a second mode that holds more than ``MODE_MINOR_MASS`` of
    the posterior (see :py:func:`second_mode`), a single warning gives the weight and
    the median of every parameter of the two solutions. The modes are joint: a
    parameter can take different values in each one although its own 1D posterior
    has no separate second mode (e.g. the tail of the main mode fills the valley). The
    samples are split by the flagged parameter with the deepest valley: those within
    the basin of its second mode form the second solution. Otherwise, it warns (once
    per parameter) about the parameters whose density at the median is below
    ``MODE_GAP`` times that at the main mode (median between separate modes, or far
    from the main one).

    :param names: Names of the parameters
    :type names: list[str]
    :param samples: Samples, shape ``(N, n_params)``
    :type samples: np.ndarray
    :param weights: Importance weights of the samples
    :type weights: np.ndarray
    :param stats: Output of :py:func:`weighted_stats` for ``samples``: the keys
        ``gap, split, split_lo, split_hi, split_depth`` are used
    :type stats: dict[str, np.ndarray]
    :param median: Median of each parameter
    :type median: dict[str, float]
    :param mode: Main mode of each parameter
    :type mode: dict[str, float]
    """
    flagged = np.flatnonzero(stats["split"] > MODE_MINOR_MASS)
    if flagged.size:
        j = flagged[np.argmin(stats["split_depth"][flagged])]
        second = (samples[:, j] > stats["split_lo"][j]) & (
            samples[:, j] < stats["split_hi"][j]
        )
        # Both solutions have samples, unless the KDE (smoothed) and the samples
        # disagree, as with very few distinct samples
        if second.any() and not second.all():
            w2 = weights[second].sum() / weights.sum()
            med1, med2 = (
                np.percentile(
                    samples[m], 50, axis=0, weights=weights[m], method="inverted_cdf"
                )
                for m in (~second, second)
            )
            # One row per parameter, in the order of TABLE_ORDER, values aligned
            order = sorted(range(len(names)), key=lambda k: TABLE_ORDER.index(names[k]))
            pars = ", ".join(f"'{names[k]}'" for k in order if k in flagged)
            col1 = [f"{med1[k]: .4g}" for k in order]
            w_name = max(len(n) for n in names) + 1
            w_col1 = max(map(len, col1))
            rows = [
                f"{names[k] + ':':<{w_name}} {c1:<{w_col1}} / {med2[k]:.4g}"
                for k, c1 in zip(order, col1)
            ]
            warn(
                f"The posterior is multimodal (second mode in {pars}). Medians of "
                + f"the two solutions ({100 * (1 - w2):.0f}% / {100 * w2:.0f}% of "
                + "the posterior):",
                # The warning points to the caller of this function
                stacklevel=2,
                lines=[
                    *rows,
                    "The median, mean and percentiles do not describe a single "
                    + "solution: inspect the posterior",
                ],
            )
            return
    for par, g in zip(names, stats["gap"]):
        if g < MODE_GAP:
            warn(
                f"The posterior of '{par}' is multimodal or strongly skewed: its "
                + f"density at the median ({median[par]:.4g}) is "
                + f"{100 * g:.0f}% of that at its main mode "
                + f"({mode[par]:.4g}). The median, mean and percentiles "
                + "do not describe a single solution: inspect the posterior",
                # The warning points to the caller of this function
                stacklevel=2,
            )


def ess_unique(samples: np.ndarray, weights: np.ndarray) -> float:
    """Effective sample size of the distinct samples: the weights of identical
    samples are summed.

    :param samples: Samples, shape ``(N, n_params)``
    :type samples: np.ndarray
    :param weights: Importance weights of the samples
    :type weights: np.ndarray

    :return: Effective sample size
    :rtype: float
    """
    _, inv = np.unique(samples, axis=0, return_inverse=True)
    w_unique = np.bincount(inv.ravel(), weights=weights)
    return effective_sample_size(w_unique)


def weighted_kde(
    x: np.ndarray, weights: np.ndarray, lo: float = -np.inf, hi: float = np.inf
) -> tuple[np.ndarray, np.ndarray] | None:
    """Gaussian kernel density estimate of the 1D samples ``x`` with (unnormalized)
    importance ``weights``, evaluated on a regular grid.

    The bandwidth follows Silverman's rule, ``0.9 * min(std, IQR / 1.349) *
    ESS**(-1/5)``, with the weighted ``std`` and interquartile range, and the
    effective sample size of the distinct samples (:py:func:`ess_unique`: copies of
    the same point, from resampling and rejected MCMC moves, add no information and
    would make the bandwidth too narrow). The robust ``IQR`` term keeps the
    bandwidth from merging separate modes. The weighted samples are binned on a grid
    with a spacing of ``1/5`` of the bandwidth (between 64 and 4096 points) that
    spans the samples (plus 3 bandwidths, within ``[lo, hi]``), and convolved with
    the kernel. The density is reflected at the limits ``lo, hi`` reached by the
    grid (e.g. those of the prior), so that a posterior that piles up against a
    limit keeps its maximum there.

    :param x: Samples
    :type x: np.ndarray
    :param weights: Importance weights of the samples
    :type weights: np.ndarray
    :param lo: Lower limit of the samples
    :type lo: float
    :param hi: Upper limit of the samples
    :type hi: float

    :return: ``(grid, density)`` (density not normalized), or ``None`` if the
        samples have no spread
    :rtype: tuple[np.ndarray, np.ndarray] | None
    """
    w = weights / np.sum(weights)
    mean = np.sum(w * x)
    std = float(np.sqrt(np.sum(w * (x - mean) ** 2)))
    q25, q75 = np.percentile(x, (25, 75), weights=w, method="inverted_cdf")
    iqr = float(q75 - q25) / 1.349
    spread = min(std, iqr) if iqr > 0 else std
    # No spread (up to the rounding errors of the weighted mean, e.g. all samples are
    # copies of the same point)
    if not spread > 1e-10 * max(abs(float(mean)), 1.0):
        return None
    bw = 0.9 * spread * ess_unique(x[:, None], w) ** (-0.2)

    a, b = max(lo, float(x.min()) - 3 * bw), min(hi, float(x.max()) + 3 * bw)
    n_grid = int(np.clip((b - a) / (bw / 5), 64, 4096))
    dx = (b - a) / n_grid
    hist, edges = np.histogram(x, bins=n_grid, range=(a, b), weights=w)
    n_k = int(np.ceil(4 * bw / dx))
    kernel = np.exp(-0.5 * (np.arange(-n_k, n_k + 1) * dx / bw) ** 2)

    def first_bins(h: np.ndarray) -> np.ndarray:
        """First n_k values of h, zero padded"""
        out = np.zeros(n_k)
        out[: min(n_k, len(h))] = h[:n_k]
        return out

    # Mirror the histogram at the limits reached by the grid, zeros elsewhere
    left = first_bins(hist)[::-1] if a == lo else np.zeros(n_k)
    right = first_bins(hist[::-1]) if b == hi else np.zeros(n_k)
    dens = np.convolve(np.concatenate([left, hist, right]), kernel, mode="same")
    return 0.5 * (edges[1:] + edges[:-1]), dens[n_k : n_k + n_grid]
