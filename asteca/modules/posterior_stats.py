"""Statistics of weighted posterior samples, used by ``Sampler.summary()``"""

import numpy as np

from .smc import effective_sample_size
from .warn import warn

# summary() warns about the parameters whose 1D posterior density at the median is
# below this fraction of the density at the main mode: the median falls between modes
# (or on a flat tail far from a peak at a prior limit). Unimodal shapes (normal,
# half-normal, exponential, lognormal) sampled with 300-800 weighted samples gave
# ratios >= 0.5 in tests; the 500-cluster UCC batch flagged 44 of 2280 marginals,
# mostly bimodal posteriors
MODE_GAP = 0.4


def weighted_stats(
    x: np.ndarray, weights: np.ndarray, bounds: np.ndarray
) -> dict[str, np.ndarray]:
    """Weighted median, mean, main mode, STDDEV, and 16th and 84th percentiles of
    each column of ``x``, and the density at the median relative to that at the mode
    (``gap``).

    :param x: Samples, shape ``(N, n_cols)``
    :type x: np.ndarray
    :param weights: Importance weights of the samples
    :type weights: np.ndarray
    :param bounds: ``(min, max)`` limits of each column, shape ``(n_cols, 2)``
    :type bounds: np.ndarray

    :return: Dictionary with the keys ``median, mean, mode, std, p16, p84, gap``, each
        an array with one value per column
    :rtype: dict[str, np.ndarray]
    """
    w_sum = np.sum(weights)
    mean = np.sum(weights[:, None] * x, axis=0) / w_sum
    var = np.sum(weights[:, None] * (x - mean) ** 2, axis=0) / w_sum
    p16, p50, p84 = np.percentile(
        x, (16, 50, 84), axis=0, weights=weights, method="inverted_cdf"
    )
    mode, gap = np.array(p50, dtype=float), np.ones(x.shape[1])
    for j, (lo, hi) in enumerate(bounds):
        kde = weighted_kde(x[:, j], weights, lo, hi)
        if kde is None:  # no spread: the mode is the median
            continue
        grid, dens = kde
        mode[j] = grid[np.argmax(dens)]
        gap[j] = np.interp(p50[j], grid, dens) / dens.max()
    return {
        "median": p50,
        "mean": mean,
        "mode": mode,
        "std": np.sqrt(var),
        "p16": p16,
        "p84": p84,
        "gap": gap,
    }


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


def warn_mode_gaps(
    names: list[str],
    gap: np.ndarray,
    median: dict[str, float],
    mode: dict[str, float],
) -> None:
    """Warn about the parameters whose density at the median is below ``MODE_GAP``
    times that at the main mode (median between separate modes, or far from the main
    one).

    :param names: Names of the parameters
    :type names: list[str]
    :param gap: Density at the median relative to that at the mode, per parameter
    :type gap: np.ndarray
    :param median: Median of each parameter
    :type median: dict[str, float]
    :param mode: Main mode of each parameter
    :type mode: dict[str, float]
    """
    for par, g in zip(names, gap):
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
    effective sample size of the weights. The robust ``IQR`` term keeps the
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
    bw = 0.9 * spread * effective_sample_size(w) ** (-0.2)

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
