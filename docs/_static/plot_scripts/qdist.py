"""Mass ratio distributions of the binary systems, drawn with the same functions that
ASteCA uses to generate the synthetic clusters (asteca.modules.synthetic.precompute),
so that the figures follow the code"""

import matplotlib.pyplot as plt
import numpy as np

from asteca.modules.synthetic import imfs
from asteca.modules.synthetic import precompute as pre


def main():
    # Same style as the plots in the tutorials
    plt.style.use("../asteca.mplstyle")

    rng = np.random.default_rng(12345)
    qmass_plot(rng)
    qunif_plot(rng)


def mass_ratios(gamma, rng, m1=None, N=50000):
    """Mass ratios of N binary systems as drawn by ASteCA: inverse of the cumulative
    distribution at uniform random values. The D&K distribution depends on the
    primary masses m1 (gamma interpolated in log10(m1))"""
    lm_knots, g_knots, q_cdf, q_edges = pre.mass_ratio_dist(gamma)
    u = rng.uniform(0.0, 1.0, N if m1 is None else m1.size)
    if q_cdf.size > 0:
        # Histogram of q (uniform within each bin)
        return np.interp(u, q_cdf, q_edges)
    if lm_knots.size == 1:
        g = np.full(u.size, g_knots[0])
    else:
        g = np.interp(np.log10(m1), lm_knots, g_knots)
    return u ** (1.0 / (g + 1.0))


def bar_hist(ax, q, N_bins, color, ls, label):
    y, edges = np.histogram(q, N_bins, range=(0.0, 1.0))
    x = 0.5 * (edges[:-1] + edges[1:])
    ax.bar(
        x,
        y / q.size,
        width=edges[1] - edges[0],
        align="center",
        fill=False,
        ls=ls,
        lw=2,
        edgecolor=color,
        alpha=0.5,
        label=label,
    )


def qmass_plot(rng, N_m=50000):
    _fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(8, 6))

    bar_hist(
        ax1,
        mass_ratios("fisher_stepped", rng, N=N_m),
        10,
        "red",
        ":",
        "Fisher (2005; stepped)",
    )
    bar_hist(
        ax1,
        mass_ratios("fisher_peaked", rng, N=N_m),
        10,
        "blue",
        "-.",
        "Fisher (2005; peaked)",
    )
    ax1.set_ylim(0, 0.26)
    ax1.set_ylabel(r"$Frequency;\;f(q)$")
    ax1.legend()

    bar_hist(
        ax2, mass_ratios("raghavan", rng, N=N_m), 20, "green", "--", "Raghavan (2010)"
    )
    # Primary masses from the Chabrier et al. (2014) IMF (the default of ASteCA)
    m1 = imfs.imf_inverse_cdf("chabrier_2014")(rng.uniform(0.0, 1.0, N_m))
    bar_hist(
        ax2, mass_ratios("D&K", rng, m1=m1), 10, "k", "--", "Duchene & Kraus (2013)"
    )
    ax2.set_ylim(0, 0.26)
    ax2.set_xlabel(r"$q=m_2/m_1$")
    ax2.set_ylabel(r"$Frequency;\;f(q)$")
    ax2.legend()

    plt.savefig("../qdist_mass.webp", dpi=300, bbox_inches="tight")
    plt.close()


def qunif_plot(rng, N_m=50000):
    _fig, ax = plt.subplots(figsize=(8, 3))
    for gamma, color, ls in (
        (-0.25, "red", "--"),
        (0.0, "blue", "-."),
        (2.0, "green", "--"),
    ):
        q = mass_ratios(gamma, rng, N=N_m)
        bar_hist(ax, q, 10, color, ls, rf"$\gamma=${gamma:.2f}")
    ax.set_ylim(0, 0.29)
    ax.set_xlabel(r"$q=m_2/m_1$")
    ax.set_ylabel(r"$Frequency;\;f(q)$")
    ax.legend()
    plt.savefig("../qdist_unif.webp", dpi=300, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    main()
