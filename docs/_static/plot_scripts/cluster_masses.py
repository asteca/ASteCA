import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import asteca

# Posterior medians of the fundamental parameters of NGC 2682 (UCC members), fitted
# with asteca.Sampler (DR=0 preferred). The metallicity is [Fe/H]
MODEL = {"met": 0.029, "loga": 9.562, "dm": 9.669, "Av": 0.087, "DR": 0.0}
# Median (RA, DEC) of the UCC members, used to estimate the ambient density
RADEC_C = (132.848, 11.817)
# Solar metallicity used to convert the isochrones' Z to [Fe/H]
Z_SOLAR = 0.0152


def bracket(ax, x0, x1, y, label):
    """Horizontal bracket from x0 to x1 at height y, with a label above it"""
    ax.plot([x0, x0, x1, x1], [y - 0.06, y, y, y - 0.06], c="k", lw=0.8)
    ax.text((x0 + x1) / 2, y + 0.04, label, ha="center", va="bottom")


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

    # All the parameters fixed (empty 'params_std'), as in 'stellar_props.py'. The
    # random values are shared by the models, so all of them are identical
    props = synthcl.derive_properties(MODEL, {}, radec_c=RADEC_C, return_arrays=True)
    cl = props["cluster"]

    parts = {
        "M_obs": ("$M_{obs}$", "C0"),
        "M_phot": ("$M_{phot}$", "C9"),
        "M_evol": ("$\\Delta M_{evol}$", "C1"),
        "M_dyn": ("$\\Delta M_{dyn}$", "C3"),
    }
    mass = {k: float(np.mean(v)) for k, v in cl.items() if k.startswith("M_")}
    print(mass)

    _fig, ax = plt.subplots(figsize=(10, 2.6))
    left = 0.0
    for k, (label, c) in parts.items():
        w = mass[k]
        ax.barh(0, w, left=left, height=0.5, color=c, alpha=0.7, ec="k", lw=0.5)
        ax.text(left + w / 2, -0.32, label, ha="center", va="top")
        ax.text(left + w / 2, -0.52, f"{w:.0f}", ha="center", va="top")
        left += w

    for k, y, label in (("M_actual", 0.38, "$M_{a}$"), ("M_init", 0.72, "$M_{i}$")):
        bracket(ax, 0, mass[k], y, f"{label} = {mass[k]:.0f}")

    ax.text(0.01, 0.95, "NGC 2682", transform=ax.transAxes, va="top")
    ax.set_xlim(0, 1.03 * mass["M_init"])
    ax.set_ylim(-0.85, 1.05)
    ax.set_yticks([])
    ax.set_xlabel("Mass [$M_{\\odot}$]")

    plt.savefig("../cluster_masses.webp", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
