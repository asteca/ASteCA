import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba

import asteca


def main():
    # Same style as the plots in the tutorials
    plt.style.use("../asteca.mplstyle")

    # Isochrones parameters
    isochs = asteca.Isochrones(
        model="parsec",
        isochs_path="../isochrones/parsec",
        mag="Gmag",
        color=("G_BPmag", "G_RPmag"),
        # Effective wavelengths (Angstrom), required by the default CCMO law
        magnitude_effl=6390.7,
        color_effl=(5182.58, 7825.08),
        verbose=3,
    )

    # Synthetic clusters parameters (default extinction law, CCMO)
    synthcl = asteca.Synthetic(isochs, seed=142)

    # The synthetic cluster is not calibrated: no photometric uncertainties are added
    # Same parameters as the example in synthetic_mod.rst
    params = {
        "met": 0.0152,
        "loga": 8.0,
        "bf_min": 0.0,
        "bf_amp": 1.0,
        "Rv": 3.1,
        "DR": 0.0,
        "Av": 0.1,
        "dm": 8,
    }
    # Generate synthetic cluster, and its isochrone (cut against a synthetic cluster
    # with the same number of stars)
    synth_clust = synthcl.generate(params, N_stars=2000)
    isoch_arr = synthcl.get_isochrone(params, N_stars=2000)

    binar_idx = ~np.isnan(synth_clust[-1])
    y_synth = synth_clust[0]
    x_synth = synth_clust[1]

    _fig, ax = plt.subplots(figsize=(6, 6))
    # Isochrone below the stars (the single systems lie on it, as no uncertainties
    # are added)
    ax.plot(isoch_arr[1], isoch_arr[0], c="k", lw=1, zorder=0, label="Isochrone")

    # Single and binary synthetic systems: semi-transparent points with a thin black
    # edge, as in the tutorials
    for i, (msk, label) in enumerate(
        ((~binar_idx, "Single systems"), (binar_idx, "Binary systems"))
    ):
        ax.scatter(
            x_synth[msk],
            y_synth[msk],
            s=25,
            fc=to_rgba(f"C{i}", 0.25),
            ec="k",
            lw=0.15,
            label=f"{label}, N={msk.sum()}",
        )

    ax.set_xlabel("$G_{BP}-G_{RP}$")
    ax.set_ylabel("$G$")
    ax.legend(loc="upper right")
    ax.invert_yaxis()

    plt.savefig("../synthplot.webp", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
