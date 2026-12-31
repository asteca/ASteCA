import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba

import asteca

# Same models and number of stars as the examples in synthetic_mod.rst
PARAMS_LIST = [
    {"met": 0.0152, "loga": 7.5, "dm": 8.0, "Av": 0.1, "DR": 0.0},
    {"met": 0.0152, "loga": 8.5, "dm": 9.0, "Av": 0.5, "DR": 0.5},
    {"met": 0.025, "loga": 9.5, "dm": 10.0, "Av": 1.0, "DR": 0.0},
]
N_STARS = 1000


def main():
    # Same style as the plots in the tutorials
    plt.style.use("../asteca.mplstyle")

    # Same object as the example in synthetic_mod.rst (default extinction law, CCMO)
    synthcl = asteca.Synthetic(
        isochs_model="parsec",
        isochs_path="../isochrones/parsec",
        mag="Gmag",
        color=("G_BPmag", "G_RPmag"),
        # Effective wavelengths (Angstrom), required by the default CCMO law
        magnitude_effl=6390.7,
        color_effl=(5182.58, 7825.08),
        seed=457304,
        verbose=0,
    )

    # The object is not calibrated: no magnitude cut and no photometric uncertainties
    synth_arrs = [synthcl.generate(p, N_stars=N_STARS) for p in PARAMS_LIST]
    isochs = [synthcl.get_isochrone(p) for p in PARAMS_LIST]

    # The batch call of the 'Generating in batches' section gives the same clusters
    batch_params = {k: [p[k] for p in PARAMS_LIST] for k in PARAMS_LIST[0]}
    synth_list = synthcl.generate(batch_params, N_stars=N_STARS)
    for a, b in zip(synth_arrs, synth_list, strict=True):
        np.testing.assert_array_equal(a, b)

    _fig, axes = plt.subplots(1, 3, figsize=(15, 6), sharex=True, sharey=True)
    for ax, params, synth, isoch in zip(axes, PARAMS_LIST, synth_arrs, isochs):
        binar_idx = ~np.isnan(synth[-1])
        # Isochrone below the stars (with DR=0 the single systems lie on it, as no
        # uncertainties are added)
        ax.plot(isoch[1], isoch[0], c="k", lw=1, zorder=0)
        # Single and binary synthetic systems: semi-transparent points with a thin
        # black edge, as in the tutorials
        for i, (msk, label) in enumerate(
            ((~binar_idx, "Single systems"), (binar_idx, "Binary systems"))
        ):
            ax.scatter(
                synth[1][msk],
                synth[0][msk],
                s=20,
                fc=to_rgba(f"C{i}", 0.25),
                ec="k",
                lw=0.15,
                label=f"{label}, N={msk.sum()}",
            )
        txt = "\n".join(
            (
                f"met={params['met']}",
                f"loga={params['loga']}",
                f"dm={params['dm']}",
                f"Av={params['Av']}",
                f"DR={params['DR']}",
            )
        )
        ax.text(0.04, 0.04, txt, transform=ax.transAxes, va="bottom", fontsize=12)
        ax.legend(loc="upper right")
        ax.set_xlabel("$G_{BP}-G_{RP}$")
    axes[0].set_ylabel("$G$")
    axes[0].invert_yaxis()
    plt.subplots_adjust(wspace=0.04)

    plt.savefig("../synthplot.webp", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
