# Scripts for the documentation images

Each image in `docs/_static/` used by the documentation is made by one of these
scripts. Run them from this folder (e.g. `python bss_region.py`): they read the data
and isochrones in `docs/_static/`, use the same style as the tutorials
(`../asteca.mplstyle`), and write the image directly to `docs/_static/`.

| Image(s)                                                       | Script           |
|----------------------------------------------------------------|------------------|
| `asteca_icon.webp`, `favicon.ico`                              | `asteca_icon.py` (uses `asteca_icon.dat`) |
| `binar_distr.webp`                                             | `binar_distr.py` |
| `bss_region.webp`                                              | `bss_region.py`  |
| `cmd_overlap.webp`                                             | `cmd_overlap.py` (uses `../cluster.csv`) |
| `dr_models_geometry.webp`, `dr_models_distr.webp`, `dr_models_cmd.webp` | `dr_models.py` |
| `ext_law.webp`                                                 | `ext_law.py`     |
| `IMFs.webp`                                                    | `IMFs.py`        |
| `isoch_models.webp`                                            | `isoch_models.py` |
| `mag_correct.webp`                                             | `mag_correct.py` (uses `../kronberger31_field.csv`) |
| `qdist_mass.webp`, `qdist_unif.webp`                           | `qdist.py`       |
| `synthplot.webp`                                               | `synthplot.py`   |
| `synth_observed.webp`                                          | `synth_observed.py` (uses `../ngc2243.csv`, `../collinder261.csv`, `../ngc2682.csv` and `../isochrones/parsec_subgrid`) |
| `stellar_props.webp`                                           | `stellar_props.py` (uses `../ngc2682.csv`, `../isochrones/parsec_subgrid` and `../isochrones/parsec_young`) |
| `cluster_masses.webp`                                          | `cluster_masses.py` (uses `../ngc2682.csv` and `../isochrones/parsec_subgrid`) |

`gen_bss_csv.py` makes the data file `cluster_bss.csv` (used by the post-processing
tutorial), adding synthetic BSSs to `cluster.csv`. Running it again overwrites that
file.

`ngc2243.csv`, `collinder261.csv` and `ngc2682.csv` hold the Gaia photometry
(`Gmag, e_Gmag, BP-RP, e_BP-RP`) of the UCC members of these clusters, cut at their
90th magnitude percentile. `isochrones/parsec_subgrid/` holds the PARSEC v1.2S Gaia
EDR3 isochrones with `Zini=0.0051-0.0171` and `logAge=9.5-9.9` (all the nodes of the
full grid in these ranges, unchanged), which cover the metallicities of these
clusters. `isochrones/parsec_young/` holds those with
`Zini=0.0161` (the closest to NGC 2682) and `logAge=6.0-7.0`, used for the BSS masses.
Both are kept out of `isochrones/parsec/`, which the tutorials load whole.
