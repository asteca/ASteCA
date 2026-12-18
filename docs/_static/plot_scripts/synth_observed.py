import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba

import asteca

# Members of each cluster from the UCC (https://ucc.ar), with the magnitude cut at the
# 90th percentile, and posterior medians of their fundamental parameters, fitted with
# asteca.Sampler. Metallicities are [Fe/H]. DR=0 was preferred for ngc2243 and ngc2682
CLUSTERS = {
    "ngc2243": {"met": -0.426, "loga": 9.526, "dm": 13.063, "Av": 0.215, "DR": 0.0},
    "collinder261": {
        "met": -0.193,
        "loga": 9.801,
        "dm": 12.133,
        "Av": 0.548,
        "DR": 1.197,
    },
    "ngc2682": {"met": 0.029, "loga": 9.562, "dm": 9.669, "Av": 0.087, "DR": 0.0},
}
# Names shown in the plot
LABELS = {"ngc2243": "NGC 2243", "collinder261": "Collinder 261", "ngc2682": "NGC 2682"}
# Solar metallicity used to convert the isochrones' Z to [Fe/H]
Z_SOLAR = 0.0152


def main():
    # Same style as the plots in the tutorials
    plt.style.use("../asteca.mplstyle")

    # Sub-grid of the PARSEC Gaia isochrones (Z=0.0051-0.0171, log(age)=9.5-9.9), that
    # covers the three clusters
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

    _fig, axes = plt.subplots(1, 3, figsize=(15, 6))
    for ax, (name, params) in zip(axes, CLUSTERS.items()):
        obs = pd.read_csv(f"../{name}.csv")
        cluster = asteca.Cluster(
            mag=obs["Gmag"],
            e_mag=obs["e_Gmag"],
            color=obs["BP-RP"],
            e_color=obs["e_BP-RP"],
            verbose=0,
        )
        synthcl.calibrate(cluster)
        synth = synthcl.generate(params)
        isoch = synthcl.get_isochrone(params)
        print(f"{name}: N_obs={obs.shape[0]}, N_synth={synth.shape[1]}")

        msk = np.isfinite(obs[["Gmag", "BP-RP"]]).all(axis=1)
        ax.scatter(
            obs["BP-RP"][msk],
            obs["Gmag"][msk],
            s=15,
            fc=to_rgba("grey", 0.3),
            ec="k",
            lw=0.15,
            label=f"Observed, N={msk.sum()}",
        )
        ax.scatter(
            synth[1],
            synth[0],
            s=15,
            fc=to_rgba("C0", 0.3),
            ec="k",
            lw=0.15,
            label=f"Synthetic, N={synth.shape[1]}",
        )
        # Least extincted edge of the synthetic cluster (DR is not applied), above
        # the stars
        ax.plot(isoch[1], isoch[0], c="C1", lw=1.5, zorder=3)

        ax.text(0.04, 0.96, LABELS[name], transform=ax.transAxes, va="top")
        ax.legend(loc="upper right")

        # Limits of the observed and synthetic stars (not of the isochrone), without
        # the few reddest outliers (the blue stragglers are kept)
        x = np.concatenate([obs["BP-RP"][msk], synth[1]])
        y = np.concatenate([obs["Gmag"][msk], synth[0]])
        ax.set_xlim(x.min() - 0.15, np.percentile(x, 99.9) + 0.15)
        ax.set_ylim(y.max() + 0.3, y.min() - 0.5)
        ax.set_xlabel("$G_{BP}-G_{RP}$")
    axes[0].set_ylabel("$G$")

    plt.savefig("../synth_observed.webp", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
