import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import asteca

# Posterior medians of the fundamental parameters of NGC 2682 (UCC members), fitted
# with asteca.Sampler (DR=0 preferred). The metallicity is [Fe/H]
MODEL = {"met": 0.029, "loga": 9.562, "dm": 9.669, "Av": 0.087, "DR": 0.0}
# Solar metallicity used to convert the isochrones' Z to [Fe/H]
Z_SOLAR = 0.0152
# Marker area per solar mass
S_MSUN = 25


def main():
    # Same style as the plots in the tutorials
    plt.style.use("../asteca.mplstyle")

    obs = pd.read_csv("../ngc2682.csv")
    cluster = asteca.Cluster(
        mag=obs["Gmag"],
        e_mag=obs["e_Gmag"],
        color=obs["BP-RP"],
        e_color=obs["e_BP-RP"],
        verbose=0,
    )
    synthcl = asteca.Synthetic(
        isochs_model="parsec",
        isochs_path="../isochrones/parsec_subgrid",
        mag="Gmag",
        color=("G_BPmag", "G_RPmag"),
        z_to_FeH=Z_SOLAR,
        ext_law="GAIADR3",
        def_params={"loga": 9.7},
        seed=457304,
        verbose=0,
    )
    synthcl.calibrate(cluster)

    # All the parameters fixed (empty 'params_std'): the models differ only in their
    # random realization. The young isochrones are used for the BSS masses
    props = synthcl.derive_properties(
        MODEL, {}, isochs_young_path="../isochrones/parsec_young"
    )
    st = props["stars"]

    # Most probable class of each star, and its mass: primary mass for single
    # systems, primary plus secondary for binary systems, BSS mass for BSSs
    probs = np.array([st["single_prob"], st["binar_prob"], st["bss_prob"]])
    valid = np.isfinite(probs).all(axis=0)
    cls = np.argmax(np.nan_to_num(probs, nan=-1), axis=0)
    mass = np.select(
        [cls == 0, cls == 1, cls == 2],
        [st["mass_single"], st["mass_single"] + st["mass_binar"], st["mass_bss"]],
    )

    isoch = synthcl.get_isochrone(MODEL)

    _fig, ax = plt.subplots(figsize=(6, 7))
    # Same marker for all classes, so that the areas are proportional to the masses.
    # Binary systems drawn first: they overlap the single systems
    styles = {1: ("Binary", "C3"), 0: ("Single", "C0"), 2: ("BSS", "C2")}
    for i, (label, c) in styles.items():
        msk = valid & (cls == i)
        ax.scatter(
            obs["BP-RP"][msk],
            obs["Gmag"][msk],
            s=S_MSUN * mass[msk],
            c=c,
            alpha=0.6,
            ec="k",
            lw=0.2,
            label=f"{label}, N={msk.sum()}",
        )
        print(
            f"{label}: N={msk.sum()}, mass={np.nanmin(mass[msk]):.2f}-"
            + f"{np.nanmax(mass[msk]):.2f}"
        )
    ax.plot(isoch[1], isoch[0], c="k", lw=0.8, zorder=0)

    # Legends in the empty region to the right of the main sequence
    handles, labels = ax.get_legend_handles_labels()
    order = [1, 0, 2]
    leg = ax.legend(
        [handles[i] for i in order],
        [labels[i] for i in order],
        loc="upper right",
        bbox_to_anchor=(1, 0.73),
    )
    # Equal markers in the legend (1 Msun)
    for h in leg.legend_handles:
        h.set_sizes([S_MSUN])  # pyright: ignore[reportAttributeAccessIssue]
    ax.add_artist(leg)
    # Marker sizes for reference
    sizes = [
        Line2D(
            [],
            [],
            ls="",
            marker="o",
            mfc="none",
            mec="k",
            ms=np.sqrt(S_MSUN * m),
            label=f"{m} $M_\\odot$",
        )
        for m in (0.5, 1, 2)
    ]
    ax.legend(handles=sizes, loc="upper right", bbox_to_anchor=(1, 0.5))

    x, y = obs["BP-RP"][valid], obs["Gmag"][valid]
    ax.set_xlim(x.min() - 0.15, np.percentile(x, 99.9) + 0.15)
    ax.set_ylim(y.max() + 0.3, y.min() - 0.5)
    ax.set_xlabel("$G_{BP}-G_{RP}$")
    ax.set_ylabel("$G$")
    ax.text(0.04, 0.96, "NGC 2682", transform=ax.transAxes, va="top")

    plt.savefig("../stellar_props.webp", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
