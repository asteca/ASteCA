import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba
from matplotlib.patches import Ellipse

import asteca

# Fitted parameters of the observed cluster (asteca.Sampler medians, from the
# goodness of fit tutorial)
BEST = {"met": 0.019, "loga": 8.064, "dm": 8.220, "Av": 0.414}
# Distance modulus offset of the wrong model shown in the middle panel
DM_WRONG = 0.5
# Distance modulus offsets of the right panel
DM_OFFSETS = np.linspace(-1, 1, 21)
# Sizes of the random subsamples of the observed cluster, and number of subsamples
# drawn for each size (the full cluster is also used)
N_SUB = (50, 200)
N_REP = 30
# Default kernel widths of Synthetic.cmd_overlap()
H_MAG, H_COL = 0.3, 0.075


def main():
    # Same style as the plots in the tutorials
    plt.style.use("../asteca.mplstyle")
    # Hide the poor match warnings of cmd_overlap()
    warnings.simplefilter("ignore")

    isochs = asteca.Isochrones(
        model="parsec",
        isochs_path="../isochrones/parsec",
        mag="Gmag",
        color=("G_BPmag", "G_RPmag"),
        magnitude_effl=6390.7,
        color_effl=(5182.58, 7825.08),
        verbose=0,
    )
    synthcl = asteca.Synthetic(isochs, seed=457304, verbose=0)

    obs_df = pd.read_csv("../cluster.csv")
    msk = np.isfinite(obs_df[["Gmag", "BP-RP", "e_Gmag", "e_BP-RP"]]).all(axis=1)
    obs_df = obs_df[msk].reset_index(drop=True)

    # CMD panels: full observed cluster, best fit and wrong (larger dm) models
    synthcl.calibrate(make_cluster(obs_df))
    wrong = BEST | {"dm": BEST["dm"] + DM_WRONG}
    cmds = []
    for params in (BEST, wrong):
        D, D_std = synthcl.cmd_overlap(params)
        synth = synthcl.generate(params)
        cmds.append((synth[0], synth[1], D, D_std))

    # D versus the distance modulus offset, for random subsamples of the observed
    # cluster. Each subsample gets its own seed: with a shared seed the small
    # subsamples would all be compared with (nearly) the same synthetic stars
    rng = np.random.default_rng(1234)
    curves = {}
    for N in (len(obs_df), *N_SUB):
        n_rep = N_REP if N < len(obs_df) else 1
        D_arr = np.zeros((n_rep, len(DM_OFFSETS)))
        for r in range(n_rep):
            if N < len(obs_df):
                idx = rng.choice(len(obs_df), N, replace=False)
                synthcl = asteca.Synthetic(
                    isochs, seed=int(rng.integers(100000)), verbose=0
                )
                synthcl.calibrate(make_cluster(obs_df.iloc[idx]))
            for j, ddm in enumerate(DM_OFFSETS):
                params = BEST | {"dm": BEST["dm"] + ddm}
                D_arr[r, j] = synthcl.cmd_overlap(params)[0]
        curves[N] = D_arr
        print(f"N={N} done")

    mplot(obs_df, cmds, curves)


def make_cluster(df):
    return asteca.Cluster(
        mag=df["Gmag"].values,
        e_mag=df["e_Gmag"].values,
        color=df["BP-RP"].values,
        e_color=df["e_BP-RP"].values,
        verbose=0,
    )


def mplot(obs_df, cmds, curves):
    fig, axs = plt.subplots(1, 3, figsize=(15, 5))

    titles = ("Fitted parameters", f"Fitted parameters, dm + {DM_WRONG}")
    for ax, (mag, col, D, D_std), title in zip(axs[:2], cmds, titles):
        ax.scatter(
            obs_df["BP-RP"],
            obs_df["Gmag"],
            s=20,
            fc=to_rgba("C0", 0.25),
            ec="k",
            lw=0.15,
            label=f"Observed, N={len(obs_df)}",
        )
        ax.scatter(
            col,
            mag,
            s=20,
            fc=to_rgba("C1", 0.25),
            ec="k",
            lw=0.15,
            label=f"Synthetic, N={len(mag)}",
        )
        # Kernel widths: the scale at which the two CMDs are compared
        ax.add_patch(
            Ellipse(
                (2.4, 10.0),
                2 * H_COL,
                2 * H_MAG,
                fc="none",
                ec="k",
                lw=1.2,
            )
        )
        ax.text(2.4, 9.45, r"$(h_C, h_G)$", ha="center", va="bottom")
        ax.set_title(f"{title}\n$D={D:.3f}$, $D_{{std}}={D_std:.3f}$")
        ax.set_xlabel("$G_{BP}-G_{RP}$")
        ax.set_xlim(-0.2, 3.0)
        ax.set_ylim(19.2, 8.5)
        ax.legend(loc="lower left")
    axs[0].set_ylabel("$G$")

    # D versus the distance modulus offset
    ax = axs[2]
    for i, N in enumerate(sorted(curves)):
        D_arr = curves[N]
        mean = D_arr.mean(0)
        ax.plot(DM_OFFSETS, mean, c=f"C{i}", marker="o", ms=4, label=f"N={N}")
        if len(D_arr) > 1:
            ax.fill_between(
                DM_OFFSETS,
                mean - D_arr.std(0),
                mean + D_arr.std(0),
                color=f"C{i}",
                alpha=0.2,
                lw=0,
            )
    ax.axhline(0.25, c="k", ls="--", lw=1, label="$D=0.25$")
    ax.axhline(0, c="grey", ls=":", lw=1)
    ax.axvline(DM_WRONG, c="grey", ls=":", lw=1)
    ax.set_xlabel(r"$\Delta\,$dm")
    ax.set_ylabel("$D$")
    ax.set_title("Observed cluster subsamples")
    ax.legend(loc="upper center")

    fig.tight_layout()
    # plt.show()
    plt.savefig("../cmd_overlap.webp", dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
