import dataclasses
from collections.abc import Sequence
from typing import TYPE_CHECKING, overload

import numpy as np

from .cluster import Cluster
from .modules.synthetic.engine import ObservedData, SynthEngine
from .modules.warn import warn

if TYPE_CHECKING:
    from .sampler import Sampler

# Default values of the fundamental parameters, used for those not in 'def_params'
DEFAULT_PARAMS = {
    "met": 0.0152,
    "loga": 8.0,
    "bf_min": 0.09,
    "bf_amp": 0.94,
    "Rv": 3.1,
    "DR": 0.0,
    "Av": 0.2,
    "dm": 9.0,
}
# Default metallicity if the isochrones were loaded as [Fe/H] (see the 'z_to_FeH'
# argument of Synthetic), instead of DEFAULT_PARAMS["met"] (a z value)
DEFAULT_FEH = 0.0

# Number of synthetic stars requested by generate() (object not calibrated) above which
# a warning about the memory required is shown
N_STARS_WARN = 1_000_000
# Approximate peak memory used per synthetic star requested in that case (the random
# values, the candidates and the synthetic cluster): 185 to 220 bytes measured with
# 10^6 and 3*10^6 stars
BYTES_PER_STAR = 220

# cmd_overlap(): largest D value of a good fit, and number of D_std that D must exceed
# for a poor fit warning (so that a correct model with few stars, for which D
# fluctuates strongly, does not trigger it)
D_GOOD_FIT = 0.25
D_NSIGMA_WARN = 3


class Synthetic:
    """Define a :py:class:`Synthetic` object.

    Load a set of theoretical isochrones and use them to generate a
    :py:class:`Synthetic` object. This object is used to generate synthetic clusters
    given a :py:class:`Cluster <asteca.Cluster>` object and a set of input fundamental
    parameters (metallicity, age, distance, extinction, etc.).

    See the :ref:`ref_create_synth` section for details on the isochrones, and the
    :ref:`synthetic_module` section for details on the synthetic clusters.

    :param isochs_model: Isochrone service that generated the files, one of:
        `PARSEC <http://stev.oapd.inaf.it/cgi-bin/cmd_3.7>`__,
        `MIST <https://waps.cfa.harvard.edu/MIST/>`__, or
        `BASTI <http://basti-iac.oa-abruzzo.inaf.it/isocs.html>`__.
    :type isochs_model: str
    :param isochs_path: Path to the file or folder that contains the files for the
        theoretical isochrones
    :type isochs_path: str
    :param mag: Magnitude's filter name as defined in the theoretical isochrones.
        Example for Gaia's ``G`` magnitude: ``"Gmag"``
    :type mag: str
    :param color: Tuple containing the filter names that generate the first color
        defined. The correct format is: ``("filter1", "filter2")``, where ``filter1``
        and ``filter2`` are the names of the filters that are combined to generate
        the color. The order is important because the color will be generated as:
        ``filter1-filter2``. Example for Gaia's 'BP-RP' color:
        ``("G_BPmag", "G_RPmag")``
    :type color: tuple
    :param color2: Second color to use in the analysis. Same format as that
        used by the ``color`` parameter
    :type color2: tuple | None
    :param magnitude_effl: Effective lambda (in Angstrom) for the magnitude filter
    :type magnitude_effl: float | None
    :param color_effl: Effective lambdas for the filters that make up the ``color``.
        E.g.: ``(1111.11, 2222.22)`` where ``1111.11`` and ``2222.22`` are the
        effective lambdas (in Angstrom) for each filter, in the same order as
        ``color``
    :type color_effl: tuple | None
    :param color2_effl: Same as ``color_effl`` but for a second (optional) color
    :type color2_effl: tuple | None
    :param z_to_FeH: If ``None``, the default ``z`` values in the isochrones will be
        used to generate the synthetic clusters. If ``float``, it must represent the
        solar metallicity for these isochrones. The metallicity values will then be
        converted to ``[FeH]`` values, to be used by the
        :py:meth:`asteca.Synthetic.generate` method
    :type z_to_FeH: float | None
    :param parsec_rm_stages: If the isochrones are PARSEC, this value indicates which
        stages should be removed (all equal or larger than this value). The value is
        set to ``9.0`` by default which corresponds to the *post_AGB* stage still
        "`in preparation <http://stev.oapd.inaf.it/cmd/faq.html>`__"
    :type parsec_rm_stages: float
    :param def_params: Default values of the fundamental parameters, used for the
        parameters not given when generating a synthetic cluster. The parameters not
        included here (all of them if ``None`` is given) take the following values::

            {
                "met": 0.0152,
                "loga": 8.0,
                "bf_min": 0.09,
                "bf_amp": 0.94,
                "Rv": 3.1,
                "DR": 0.0,
                "Av": 0.2,
                "dm": 9.0,
            }

        If the isochrones were loaded with metallicities as ``[Fe/H]`` (see the
        ``z_to_FeH`` argument), the default metallicity is ``"met": 0.0`` (solar) instead.
        A warning is shown if a default value is not valid (e.g.: a metallicity or age
        outside the range of the isochrones); the parameter must then be given each
        time a synthetic cluster is generated
    :type def_params: dict[str, float] | None
    :param IMF_name: Name of the initial mass function used to populate the isochrones,
        one of ``salpeter_1955, kroupa_2001, chabrier_2014``
    :type IMF_name: str
    :param gamma: Distribution function for the mass ratio of the binary systems,
        float (``> -1``) or one of ``D&K, fisher_stepped, fisher_peaked, raghavan``.
        The mass ratio of each binary system is drawn from it, given its primary mass
        (``D&K`` exponents are interpolated in primary mass, see
        :ref:`synthetic_module`)
    :type gamma: float | str
    :param ext_law: Extinction law, one of ``CCMO, GAIADR3``.
        If ``GAIADR3`` is selected, the magnitude and first
        color defined in the :py:class:`Synthetic` and
        :py:class:`Cluster <asteca.Cluster>` objects are assumed to be Gaia's
        (E)DR3 **G** and **(BP-RP)** respectively. A second color can not be used with
        this law (a ``ValueError`` is raised if one is defined); use ``CCMO`` instead.
        The ``Rv`` parameter has no effect with this law (its coefficients were derived
        for a single extinction curve, ``Rv~3.1``); a warning is shown if the default
        ``Rv`` value in ``def_params`` is not ``3.1``
    :type ext_law: str
    :param DR_distribution: Model for the differential reddening, one of
        ``foreground, internal``. ``foreground``: dust-free cluster behind a patchy
        foreground screen. ``internal``: dust mixed with the cluster stars, behind a
        uniform foreground screen. In both models the absorption of each star is
        ``Av + f * DR`` with ``f`` in ``[0, 1]``, i.e.: ``Av`` is the minimum and
        ``Av + DR`` the maximum absorption. The model can be changed at any time
        by setting the ``DR_distribution`` attribute of the object (e.g.:
        ``synthcl.DR_distribution = "internal"``), without re-creating or
        re-calibrating it. It is used by all the methods that generate synthetic
        clusters and by :py:class:`asteca.Sampler`. All the models use the same
        random values, so they can be compared without random noise
    :type DR_distribution: str
    :param seed: Random seed. If ``None`` a random integer will be generated and used
    :type seed: int | None
    :param verbose: Verbose level. A value of ``0`` hides all output
    :type verbose: int

    :raises ValueError: If any of the attributes is not recognized as a valid option,
        or there are missing required attributes
    :raises FileNotFoundError: If no files are found in ``isochs_path``
    """

    # Private (not part of the public API): column names of the initial mass,
    # metallicity, age and EEP (Equivalent Evolutionary Point) in the isochrone
    # files. If None (default), the names defined internally for each model are used
    # (isochrone_loader.PHOT_SYSTS_DATA). Only needed if an isochrone service changes
    # the format of its files; set it on the class (or a subclass) before creating
    # the object, with the four keys required ('eep_col' is None for isochrones with
    # no EEPs). For MIST ('met_col') and BASTI ('met_col', 'age_col') these are the
    # labels of the values in the files' headers, not column names. E.g. for PARSEC:
    #   asteca.Synthetic._column_names = {
    #       "mass_col": "Mini", "met_col": "Zini", "age_col": "logAge", "eep_col": None
    #   }
    _column_names: dict | None = None

    def __init__(  # noqa: DOC503, RUF100
        self,
        isochs_model: str,
        isochs_path: str,
        mag: str,
        color: tuple,
        *,
        color2: tuple | None = None,
        magnitude_effl: float | None = None,
        color_effl: tuple | None = None,
        color2_effl: tuple | None = None,
        z_to_FeH: float | None = None,
        parsec_rm_stages: float = 9.0,
        def_params: dict[str, float] | None = None,
        IMF_name: str = "chabrier_2014",
        gamma: float | str = "D&K",
        ext_law: str = "CCMO",
        DR_distribution: str = "foreground",
        seed: int | None = None,
        verbose: int = 1,
    ) -> None:
        self.isochs_model = isochs_model
        self.isochs_path = isochs_path
        self.mag = mag
        self.color = color
        self.color2 = color2
        self.magnitude_effl = magnitude_effl
        self.color_effl = color_effl
        self.color2_effl = color2_effl
        self.z_to_FeH = z_to_FeH
        self.parsec_rm_stages = parsec_rm_stages

        # Check that the number of colors match
        if self.color2 is not None and self.color2_effl is None:
            raise ValueError(
                "Second color is defined but its effective lambdas are missing."
            )
        if self.color2 is None and self.color2_effl is not None:
            raise ValueError(
                "Lambdas for the second color are defined but second color is missing."
            )
        # Check model input
        self.isochs_model = self.isochs_model.upper()
        models = ("PARSEC", "MIST", "BASTI")
        if self.isochs_model not in models:
            raise ValueError(
                f"Model '{self.isochs_model}' not recognized. Should be one of {models}"
            )
        if self.z_to_FeH is not None and not isinstance(self.z_to_FeH, float):
            raise ValueError(
                "'z_to_FeH' must be a float representing the solar metallicity"
                + " for the isochrones."
            )

        defaults = dict(DEFAULT_PARAMS)
        # With the metallicities loaded as [Fe/H] the default is the solar value
        if self.z_to_FeH is not None:
            defaults["met"] = DEFAULT_FEH
        self.def_params = {**defaults, **(def_params or {})}
        unknown = self.def_params.keys() - DEFAULT_PARAMS.keys()
        if unknown:
            raise ValueError(
                f"Parameter(s) {sorted(unknown)} in 'def_params' not recognized"
            )
        self.IMF_name = IMF_name
        self.gamma = gamma
        self.ext_law = ext_law
        # Validated by the property setter
        self.DR_distribution = DR_distribution
        self.seed: int = (
            int(np.random.randint(0, 100_000)) if seed is None else int(seed)
        )
        self.verbose = verbose

        # Check options: gamma distribution, IMF function, extinction law
        options = {
            "gamma": (
                self.gamma,
                ("D&K", "fisher_stepped", "fisher_peaked", "raghavan"),
            ),
            "IMF": (self.IMF_name, ("salpeter_1955", "kroupa_2001", "chabrier_2014")),
            "Extinction law": (self.ext_law, ("CCMO", "GAIADR3")),
        }
        for name, (value, valid) in options.items():
            if name == "gamma" and not isinstance(value, str):
                continue  # numeric gamma values are allowed
            if value not in valid:
                raise ValueError(
                    f"{name} '{value}' not recognized. Should be one of {valid}"
                )

        self._print("\nInstantiating synthetic object")
        from .modules import isochrone_loader
        from .modules.synthetic import precompute as pre

        # Load the isochrone files. The raw tracks are only used to build the ones
        # with the color filters added below, so they are not stored
        raw_tracks, color_filters, self.met_age_dict, N_isoch_files = (
            isochrone_loader.load(
                self.isochs_model,
                self.isochs_path,
                self.mag,
                self.color,
                self.color2,
                self._column_names,
                self.parsec_rm_stages,
            )
        )
        # Convert z to FeH if requested
        met_n = "z  "
        if self.z_to_FeH is not None:
            self.met_age_dict["met"] = isochrone_loader.z_to_feh(
                self.met_age_dict["met"], self.z_to_FeH
            )
            met_n = "FeH"
        # Metallicity and age ranges
        self.zmin = self.met_age_dict["met"].min()
        self.zmax = self.met_age_dict["met"].max()
        self.amin = self.met_age_dict["loga"].min()
        self.amax = self.met_age_dict["loga"].max()

        # Number of points per isochrone (for isochrones with EEPs this is the number
        # of EEPs)
        N_met, N_age, _, _ = raw_tracks.shape
        self._print(f"Isochrones     : {self.isochs_model}", 1)
        self._print(f"N_files        : {N_isoch_files}", 1)
        self._print(f"N_mets         : {N_met}", 1)
        self._print(f"N_ages         : {N_age}", 1)
        # self._print(f"N_points       : {N_pts}", 1)
        if self.z_to_FeH is not None:
            self._print(f"Solar z value  : {self.z_to_FeH}", 1)
        self._print(f"{met_n}  range     : [{self.zmin}, {self.zmax}]", 1)
        self._print(f"loga range     : [{self.amin}, {self.amax}]", 1)
        self._print(f"Magnitude      : {self.mag}", 1)
        self._print(f"Color          : {self.color[0]}-{self.color[1]}", 1)
        if self.color2 is not None:
            self._print(f"Color2         : {self.color2[0]}-{self.color2[1]}", 1)

        # Add the first filter of each color to the theoretical isochrones, used to
        # obtain the photometry of the binary systems. Their secondary masses are
        # obtained for each synthetic star, from the mass-ratio distribution
        theor_tracks = pre.add_color_filters(
            self.color, self.color2, raw_tracks, color_filters
        )
        del raw_tracks, color_filters
        q_dist = pre.mass_ratio_dist(self.gamma)

        # Index of the initial mass row of the synthetic clusters
        m_ini_idx = 2  # (0->mag, 1->color, 2->mass_ini)
        if self.color2 is not None:
            m_ini_idx = 3  # (0->mag, 1->color, 2->color2, 3->mass_ini)

        # Set tolerances for the ranges of the isochrones in `generate()`
        age_tol = 0.01
        met_tol = 0.001  # z
        if self.z_to_FeH is not None:
            met_tol = 0.01  # FeH

        if self.ext_law in ("GAIADR3",):
            if self.magnitude_effl is not None or self.color_effl is not None:
                warn(
                    f"Extinction law '{self.ext_law}' does not require effective lambda"
                    + " values for the magnitude and first color (assumed to be 'G' "
                    + "and 'BP-RP', respectively)."
                )

            if self.color2_effl is not None:
                raise ValueError(
                    f"\nExtinction law '{self.ext_law}' does not apply to the "
                    "second color.\nUse the 'CCMO' extinction law if you need to "
                    "process a second color"
                )

            # The Rv parameter is not used by this law
            if self.def_params.get("Rv", 3.1) != 3.1:
                warn(
                    f"Extinction law '{self.ext_law}' does not use the 'Rv' parameter: "
                    + f"the default value Rv={self.def_params['Rv']} will have no effect."
                )

        # Get extinction coefficients for these filters (no rows for GAIADR3)
        ext_coefs = np.zeros((0, 4))
        if self.ext_law == "CCMO":
            if self.magnitude_effl is None or self.color_effl is None:
                raise ValueError(
                    f"Extinction law '{self.ext_law}' requires effective lambda\n"
                    + "values for the magnitude and first color."
                )
            ext_coefs = pre.ccmo_filter_coefs(
                self.magnitude_effl,
                self.color_effl,
                self.color2_effl,
            )

        # IMF data used to draw the masses of the candidate stars of the synthetic
        # clusters (see generate.draw_candidates())
        # self._print("(Tabulating IMF)", 1)
        imf_x, imf_y, imf_cdf, imf_lut = pre.imf_cdf_tables(
            self.IMF_name, theor_tracks, m_ini_idx
        )

        # Data that defines the synthetic clusters, and the single entry point used to
        # generate them (one or many) and to evaluate their likelihood (Sampler)
        self._engine = SynthEngine(
            met_age_dict=self.met_age_dict,
            met_tol=met_tol,
            age_tol=age_tol,
            def_params=self.def_params,
            m_ini_idx=m_ini_idx,
            theor_tracks=theor_tracks,
            ext_law=self.ext_law,
            ext_coefs=ext_coefs,
            # No random values: this engine is never used to generate synthetic
            # clusters. calibrate() replaces it with one sized for the observed
            # cluster, and an object not calibrated uses one sized for 'N_stars'
            # (see _sized_engine())
            rand_floats={},
            imf_knots=(imf_x, imf_y),
            imf_cdf=imf_cdf,
            imf_lut=imf_lut,
            q_dist=q_dist,
        )
        # Engine used by an object not calibrated, and its number of stars
        self._engine_uncal: tuple[int, SynthEngine] | None = None
        # Observed cluster data, set by calibrate()
        self._obs: ObservedData | None = None
        # Turn-off points used to define the BSS region, stored by the last call to
        # derive_properties()
        self.turn_off_points: dict | None = None
        # Path and young isochrones loaded from it, used to estimate the BSS masses if
        # 'isochs_young_path' is given to derive_properties() (see _young_isochs())
        self._young_cache: tuple[str, tuple[np.ndarray, np.ndarray, int]] | None = None

        # Validate the default values with the same checks as the parameters of the
        # synthetic clusters. An invalid value is only an error if it is used
        try:
            self._engine.validate_params(None)
        except ValueError as err:
            warn(
                f"Invalid 'def_params': {err}. The parameter must be included in "
                + "'params' when generating synthetic clusters"
            )

        self._print(f"Extinction law : {self.ext_law}", 1)
        self._print(f"Diff reddening : {self.DR_distribution}", 1)
        self._print(f"IMF            : {self.IMF_name}", 1)
        self._print(f"Gamma dist     : {self.gamma}", 1)
        self._print(f"Default params : {self.def_params}", 1)
        self._print(f"Random seed    : {self.seed}", 1)
        self._print("Synthetic clusters object generated")

    @property
    def DR_distribution(self) -> str:
        """Differential reddening model used to generate the synthetic clusters, one
        of ``foreground, internal`` (see :py:class:`Synthetic`). It can be changed at
        any time, e.g.: ``synthcl.DR_distribution = "internal"``. Setting a model that
        is not recognized raises a ``ValueError``
        """
        return self._DR_distribution

    @DR_distribution.setter
    def DR_distribution(self, name: str) -> None:
        from .modules.synthetic import precompute as pre

        if name not in pre.DR_MODELS:
            raise ValueError(
                f"Differential reddening model '{name}' not recognized. Should be "
                + f"one of {pre.DR_MODELS}"
            )
        self._DR_distribution = name

    def _print(self, mssg: str, level: int = 0) -> None:
        """Verbose print method"""
        if self.verbose > level:
            print(mssg)

    def calibrate(self, cluster: Cluster):
        """Calibrate a :py:class:`Synthetic` object based on a
        :py:class:`Cluster` object .

        Use the data obtained from your observed cluster, stored in the
        :py:class:`Cluster` object, to calibrate a :py:class:`Synthetic` object.
        The observed cluster is also binned into a Hess diagram (with the number of
        bins set from Knuth's rule, see :ref:`ref_binning`), used by the likelihood of the
        :py:class:`asteca.Sampler` (see :ref:`sampler_module`).

        Calibration and CMD overlap use only stars with a finite magnitude and
        finite values in every defined color. The original rows are retained for
        :py:meth:`derive_properties`.

        The random values used to generate the synthetic clusters are drawn for the
        number of stars of the observed cluster, from the object's seed, so the
        results for a cluster do not depend on the clusters calibrated before.

        See the :ref:`synthetic_module` section for more details.

        :param cluster: :py:class:`Cluster` object with the
            processed data from your observed cluster
        :type cluster: Cluster

        :raises ValueError:
            - If required 'Cluster' attributes are missing
            - If the number of colors defined in the :py:class:`Cluster` and
              :py:class:`Synthetic` objects do not match
            - If fewer than four stars have complete photometry, or a required
              uncertainty has no finite values among those stars
        """
        from .modules.synthetic import likelihood as lh
        from .modules.synthetic import precompute as pre

        required = ("mag", "e_mag", "color", "e_color")
        values = [getattr(cluster, attr) for attr in required]
        for attr, v in zip(required, values):
            if v is None:
                raise ValueError(
                    f"Attribute '{attr}' is required to calibrate 'Cluster' object."
                )
        mag, e_mag, color, e_color = values

        # Check that the number of colors match
        if self.color2 is not None and cluster.color2 is None:
            raise ValueError(
                "Two colors were defined in 'Synthetic' but a single color\n"
                + "was defined in 'cluster'."
            )
        if self.color2 is None and cluster.color2 is not None:
            raise ValueError(
                "Two colors were defined in 'cluster' but a single color\n"
                + "was defined in 'synthetic'."
            )

        # All Hess diagrams and the synthetic clusters must use the same stars.
        colors = [c for c in (color, cluster.color2) if c is not None]
        valid = np.isfinite([mag, *colors]).all(axis=0)
        fit_mag = mag[valid]
        fit_colors = [c[valid] for c in colors]
        N_stars = fit_mag.size
        if N_stars < 4:
            raise ValueError(
                "Knuth binning requires at least 4 stars with valid photometry"
            )
        lkl = lh.Tremmel(fit_mag, fit_colors)
        rand_floats = self._rand_floats(N_stars)

        # All the data is obtained before it is stored, so that the object is left
        # unchanged if any step fails. The synthetic clusters have the number of
        # stars, the maximum magnitude and the uncertainties of the observed cluster
        engine = dataclasses.replace(
            self._engine,
            rand_floats=rand_floats,
            max_mag=float(fit_mag.max()),
            err_dist=pre.error_distribution(
                fit_mag,
                e_mag[valid],
                e_color[valid],
                cluster.e_color2[valid] if cluster.e_color2 is not None else None,
                rand_floats["norm"][1],
            ),
            N_synth=N_stars,
        )
        obs = ObservedData(
            fit_cmd=(fit_mag, fit_colors[0]),
            mag=mag,
            e_mag=e_mag,
            colors=[color, cluster.color2],
            e_colors=[e_color, cluster.e_color2],
            star_id=cluster.star_id,
            ra=cluster.ra,
            dec=cluster.dec,
            lkl=lkl,
        )
        self._engine, self._obs = engine, obs

        self._print("\nCalibrated observed cluster")
        self._print(f"N_stars_obs    : {engine.N_synth}", 1)
        self._print(f"Max magnitude  : {engine.max_mag:.2f}", 1)
        self._print("Error distribution loaded", 1)

    @overload
    def generate(
        self,
        params: dict[str, float] | None = None,
        N_stars: int | None = None,
        *,
        show_errors: bool = False,
    ) -> np.ndarray: ...

    @overload
    def generate(
        self,
        params: dict,
        N_stars: int | None = None,
        *,
        show_errors: bool = False,
    ) -> np.ndarray | list[np.ndarray]: ...

    def generate(
        self,
        params: dict | None = None,
        N_stars: int | None = None,
        *,
        show_errors: bool = False,
    ) -> np.ndarray | list[np.ndarray]:
        """Generate a synthetic cluster, or a batch of synthetic clusters.

        The synthetic cluster is generated according to the parameters given in
        the ``params`` dictionary, using the data of the :py:class:`Synthetic` object
        (calibrated or not, see below).

        The ``params`` dictionary can include values for all or some of the parameters.
        E.g. of a dictionary with some fundamental parameters:
        ``params = {"met": 0.0152, "loga": 8.1, "Av": 0.2, "DR": 0.0, "Rv": 3.1,
        "dm": 9.7}``
        If no ``params`` dictionary is given, an empty one is used and the default values
        defined in the :py:class:`Synthetic` object are used to generate the synthetic
        cluster.

        If the object was calibrated with :py:meth:`calibrate`, the synthetic cluster
        contains up to the same number of stars as the observed cluster (with valid
        photometry), and is cut at its maximum magnitude and assigned its
        uncertainties; ``N_stars`` is ignored, with a warning if it is given.
        Otherwise, ``N_stars`` stars are generated with no magnitude cut and no
        uncertainties.

        If any parameter is a 1D array or sequence, the result is a list of
        synthetic clusters, even for a single model. Scalars, zero-dimensional
        arrays and length-one sequences are shared across models. All other
        arrays must have the same length. For example, for an array ``x`` of
        shape ``(N_models, N_params)`` with parameter names in ``names``, use
        ``params = dict(zip(names, x.T))``.

        Each cluster is identical to the one generated separately with scalar
        parameters. With `numba <https://numba.pydata.org/>`__ installed, the
        whole batch is generated in a single compiled call. Without numba,
        batching offers no speedup over a loop.

        This method is the entry point to combine the synthetic clusters with a
        likelihood or distance and a sampler of the user's choosing (see
        :ref:`own_lkl_sampler`).

        A ``ValueError`` is raised if a parameter is not recognized, if ``met`` or
        ``loga`` are outside of the ranges of the loaded isochrones, if any of
        ``bf_min, bf_amp, Av, DR, dm`` is negative, if ``Rv<=0``, or if any value is
        ``nan``. The same checks apply to every model in a batch.

        :param params: Dictionary of fundamental parameters, each a scalar or
            a one-dimensional array or sequence of values.
        :type params: dict | None
        :param N_stars: Number of synthetic stars to generate, ``100`` if ``None``.
            Only used if the object was not calibrated; after calling
            :py:meth:`calibrate` the synthetic clusters contain up to as many stars as
            the observed cluster (with valid photometry), and this argument is ignored
            with a warning. The memory required grows with it (``~0.2`` GB per million
            stars), a warning is shown above ``10^6`` stars.
        :type N_stars: int | None
        :param show_errors: If ``True``, print the reason for an empty synthetic
            cluster. Ignored for batches.
        :type show_errors: bool

        :return: Returns a ``np.array`` containing a synthetic cluster
            with the data ``[mag, c1, (c2), mass, mass_b]``, where ``mag`` is
            the magnitude, ``c1`` is the color, ``c2`` is the optional second color,
            and ``mass, mass_b`` are the masses of the primary and secondary components
            of the binary systems, respectively (if generated). If the system is a
            single star, ``mass_b`` is ``NaN``. A batch returns a list with one
            such array per model.
        :rtype: np.ndarray | list[np.ndarray]
        """
        if N_stars is None:
            N_stars = 100
        elif self._obs is not None:
            warn(
                f"'N_stars={N_stars}' is ignored: the object is calibrated, and the "
                + "number of stars is set by the observed cluster "
                + f"(up to {self._engine.N_synth})",
                stacklevel=2,
            )

        # Validation broadcasts scalars and length-one arrays to the same shape.
        if params and any(
            np.ndim(v) == 1 for v in params.values() if not np.isscalar(v)
        ):
            engine = self._sized_engine(N_stars)
            return engine.synth_batch(
                engine.validate_params(params), self.DR_distribution
            )

        _, synth_arr = self._synth_one(params, N_stars, show_errors=show_errors)

        return synth_arr

    def cmd_overlap(  # noqa: DOC502, RUF100
        self,
        params: dict[str, float],
        h_mag: float = 0.3,
        h_col: float = 0.075,
    ) -> tuple[float, float]:
        """Goodness of fit of the synthetic cluster generated with the ``params``
        parameters, that can be compared across observed clusters with any number of
        stars.

        The synthetic cluster is generated internally with :py:meth:`generate`, i.e.
        ``params`` is defined in the same way (e.g.: the best fit or median
        parameters returned by :py:meth:`asteca.Sampler.summary`).

        The value is ``D = 1 - 2 * K_os / (K_oo + K_ss)``, where ``K_os`` is the mean
        value of a Gaussian kernel (with widths ``h_mag`` and ``h_col``) over all the
        pairs of observed and synthetic stars, and ``K_oo`` and ``K_ss`` are the mean
        values over the pairs of distinct observed stars and of distinct synthetic
        stars. ``D`` is the normalized squared difference between the observed and
        synthetic densities in the CMD (magnitude and first color), both smoothed
        with the kernel: ``0`` means the same distribution and ``1`` means no overlap.

        Since stars are never compared with themselves, a synthetic cluster drawn
        from the same distribution as the observed one gives ``D=0`` on average for
        any number of stars, and a given mismatch gives on average the same ``D`` for
        any number of stars. Individual values fluctuate around ``0`` and can be
        negative: ``D<0`` is a match within the noise (compare it with ``D_std``),
        not an error. Values are not clipped to ``0``, as this would bias their
        average upwards. ``D<=0.25`` is a reasonable general threshold for a good
        fit (see :ref:`cmd_overlap`). A warning is shown if ``D>0.25`` and
        ``D>3*D_std`` (i.e.: too large to be a fluctuation of a correct model, which
        for clusters with few stars requires larger values). The kernel widths set
        the scale at which the
        CMDs are compared, so the same values must be used for all the clusters
        whose ``D`` values are compared.

        For large clusters (more than ~550 observed and synthetic stars) the sums
        over the pairs of stars are computed on a grid, which is much faster and
        gives the same ``D`` up to a small fraction of ``D_std``.

        The observed cluster is the one passed to :py:meth:`calibrate`.

        :param params: Dictionary with the values of the fundamental parameters used
            to generate the synthetic cluster, see :py:meth:`generate`
        :type params: dict[str, float]
        :param h_mag: Width of the Gaussian kernel in magnitude, defaults to ``0.3``
        :type h_mag: float
        :param h_col: Width of the Gaussian kernel in color, defaults to ``0.075``
        :type h_col: float

        :raises ValueError: If :py:meth:`calibrate` was not called, if the observed
            cluster has fewer than ``10`` stars with valid photometry, if the
            synthetic cluster has fewer than ``10`` stars (e.g.: an empty synthetic
            cluster, for parameters that place all the stars below the maximum
            magnitude), or in the same cases as :py:meth:`generate`

        :return: ``(D, D_std)``, where ``D_std`` is the approximate standard
            deviation of ``D`` for a synthetic cluster drawn from the same
            distribution as the observed one (it decreases with the number of stars)
        :rtype: tuple[float, float]
        """
        obs = self._require_calibrated()

        from .modules.synthetic import likelihood as lh

        # Same synthetic cluster as generate(params)
        # isochrone, synth_clust = self._synth_one(params, isoch_flag=True)
        _, synth_clust = self._synth_one(params, isoch_flag=False)

        D, D_std = lh.cmd_overlap(*obs.fit_cmd, synth_clust, h_mag, h_col)

        # Poor fit: D above the threshold of a good fit, and too large to be a
        # fluctuation of a correct model
        if D > D_GOOD_FIT and D > D_NSIGMA_WARN * D_std:
            warn(
                f"CMD overlap D={D:.3f} (D_std={D_std:.3f}) is larger than "
                + f"{D_GOOD_FIT}: the synthetic cluster is a poor match to the "
                + "observed cluster. Check the parameters (e.g.: a fit stuck in a "
                + "wrong solution) and the observed cluster (e.g.: strong field "
                + "contamination)"
            )

        # Turn-off check: the observed and synthetic stars inside a box around the
        # turn-off are compared with the cmd_overlap() statistic. The check is skipped
        # if the box contains few stars.

        # if synth_clust.size == 0:
        #     return D, D_std

        # # Turn-off point of the isochrone up to the maximum mass of the synthetic
        # # cluster, as in derive_properties()
        # max_mass = synth_clust[self._engine.m_ini_idx].max()
        # if (isochrone[self._engine.m_ini_idx] < max_mass).sum() < 2:
        #     return D, D_std
        # to = sst.turn_off_points([isochrone[[0, 1, self._engine.m_ini_idx]]], [max_mass], 0)
        # to_col, to_mag = to["to_col"][0], to["to_mag"][0]

        # lh.cmd_overlap_turnoff_box(
        #     self.cluster_mag,
        #     self.cluster_colors[0],
        #     synth_clust[0],
        #     synth_clust[1],
        #     to_mag,
        #     to_col,
        #     to_box_mag,
        #     to_box_col,
        # )

        return D, D_std

    def derive_properties(  # noqa: DOC503, RUF100
        self,
        model: "Sampler | dict[str, float]",
        model_std: dict[str, float] | None = None,
        N_models: int = 200,
        color_idx: int = 0,
        isochs_young_path: str | None = None,
        turn_off: Sequence[float] | None = None,
        radec_c: tuple[float, float] | None = None,
        rho_amb: float | None = None,
        galaxy_potential: dict[str, float] | None = None,
        disruption: dict[str, float] | None = None,
        return_arrays: bool = False,
    ) -> dict:
        r"""Derive the per-star and the cluster properties of the observed cluster,
        from synthetic clusters sampled around a given solution.

        The solution can be given in two ways, which set how the ``N_models`` sets of
        parameters are sampled:

        - ``derive_properties(sampler)``: the results of a fit, given as the
          :py:class:`asteca.Sampler` object after its
          :py:meth:`run() <asteca.Sampler.run>` method was called. The sets are drawn
          from its posterior samples, which keeps the correlations between the
          parameters. Those that were not fitted keep the values used in the fit
        - ``derive_properties(model, model_std)``: values from another source (e.g.:
          the literature), given as two dictionaries. Each parameter is sampled
          independently from a normal distribution with mean and STDDEV given by
          ``model`` and ``model_std``, truncated to its valid range: the isochrones'
          ranges for ``met, loga``, ``>=0`` for ``bf_min, bf_amp, Av, DR, dm``, and
          ``>0`` for ``Rv``. Do not use the statistics of a fit this way: without the
          correlations the intervals of the cluster properties are usually too wide

        A synthetic cluster is generated for each set, and all the properties below are
        estimated from the same synthetic clusters. The random values of this method are
        drawn from a generator created from the ``seed`` attribute at each call: calls
        with the same arguments return the same values, and setting a new ``seed`` takes
        effect in the next call. The random values used to generate the synthetic
        clusters (set by :py:meth:`calibrate`) are shared by all of them, so the spread
        of the properties reflects the uncertainty in the fundamental parameters, not
        that of the random realization. If all the parameters are fixed (``model_std``
        empty or all zeros) and the turn-off point is not given or has STDDEVs equal to
        zero, the synthetic clusters would be identical: a single one is generated
        (with a warning), and no uncertainties are estimated.

        Per-star properties (``stars`` key of the returned dictionary), one array per
        property with a value for each observed star:

        - Primary mass (``mass_single``), and secondary mass (``mass_binar``) if
          binary systems were generated
        - Mass assuming the star is a blue straggler (``mass_bss``), from the
          isochrones with ``log(age)<=7`` and the metallicity closest to that of each
          synthetic cluster, with absorptions drawn from its differential reddening
          model (``Av + f * DR``)
        - Probabilities of being a single system, a binary system, or a blue
          straggler (``single_prob, binar_prob, bss_prob``; these add up to ``1``):
          the fractions of the synthetic clusters that classify the star as each.
          In each synthetic cluster the star is a blue straggler if it is in its BSS
          region (see below), otherwise a binary system if its closest synthetic star
          is a binary system, and a single system otherwise

        Cluster properties (``cluster`` key of the returned dictionary):

        - ``binar_fr``: total binary fraction: the fraction of the observed stars
          classified as binary systems by each sampled synthetic cluster (matched to
          a binary system and outside of its BSS region). Its spread includes the
          uncertainty in the fundamental parameters. It mostly reflects the binary
          fraction of the models, set by ``bf_min, bf_amp``: it is a measurement only
          if these parameters were fitted (see :ref:`cluster_bfr_bss`)
        - ``N_bss``: number of blue stragglers: the number of observed stars in the
          BSS region of each sampled synthetic cluster. Its spread includes the
          uncertainty in the fundamental parameters, which move the BSS region
        - ``M_init, M_actual, M_obs, M_phot, M_evol, M_dyn``: initial, actual,
          observed, photometric, evolutionary and dynamical masses, where
          ``M_actual = M_obs + M_phot`` and ``M_init = M_actual + M_evol + M_dyn``

        Each cluster property is given as its ``(median, 16th, 84th)`` percentiles
        across the sampled synthetic clusters (integers for ``N_bss``: the closest
        values of the models). With ``return_arrays=True`` the per-model values are
        returned instead.

        The BSS region of each sampled synthetic cluster contains the stars brighter
        than its turn-off point and bluer than its turn-off color shifted by ``-0.05``
        (to detach the region from the isochrone). The turn-off point is located on
        the isochrone moved to the absorption ``Av + f_5 * DR``, where ``f_5`` is the
        5th percentile of the differential reddening fractions of the
        ``DR_distribution`` model, i.e.: at the blue edge of the bulk of the stars
        instead of the bluest edge (``DR=0``). This color limit is capped at the
        bluest edge (5th percentile) of the observed colors around the turn-off
        magnitude, so that the region never extends into the observed main sequence.
        If ``turn_off`` is given, the turn-off points are instead sampled from a
        normal distribution around it (one per synthetic cluster), and used as given
        (no color shift or cap). The turn-off points used (before the color shift)
        are stored in the ``turn_off_points`` attribute, a dictionary with the keys
        ``color_idx, to_col, to_mag, manual`` (one ``to_col, to_mag`` value per
        synthetic cluster).

        The initial, evolutionary and dynamical masses require the ambient density
        ``rho_amb``. If it is not given, it is estimated using the cluster's position
        ``radec_c`` and a model for the Galaxy's potential. If ``radec_c`` is not given
        either, the median ``(ra, dec)`` of the observed cluster stored by
        :py:meth:`calibrate` are used. If no coordinates are available these three
        masses are ``nan`` and a warning is shown.

        Stars with no valid photometry are assigned ``nan`` values and excluded from
        the cluster properties.

        :param model: :py:class:`asteca.Sampler` object with the results of a fit of
            this object, or dictionary with the values for the fundamental parameters.
            Parameters not included in the dictionary take the default values of the
            object
        :type model: Sampler | dict[str, float]
        :param model_std: Dictionary with the standard deviations for the fundamental
            parameters in the ``model`` dictionary. Parameters not included are fixed.
            Required if ``model`` is a dictionary, and not used with a
            :py:class:`asteca.Sampler` object
        :type model_std: dict[str, float] | None
        :param N_models: Number of sampled models (a single one if all the parameters
            are fixed, see above)
        :type N_models: int
        :param color_idx: Index of the color used to locate the turn-off point (and
            the BSS region). If two colors are defined, set to ``0`` to use the first
            color, or ``1`` to use the second color. Defaults to ``0``.
        :type color_idx: int
        :param isochs_young_path: Path to the file or folder with the isochrones used
            to estimate the ``mass_bss`` values, only required if the main isochrones
            do not contain ``log(age)<=7``. They must contain these ages, and be
            generated by the same service and for the same photometric system as the
            main isochrones (they are loaded with the same ``isochs_model``, ``mag``
            and ``color`` arguments). They are loaded in the first call and kept for
            later calls with the same path. If given, these isochrones are used instead
            of the main ones, even if the latter contain ``log(age)<=7``. If ``None``,
            the main isochrones are used and the ``mass_bss`` values are ``nan`` if they
            do not contain these ages
        :type isochs_young_path: str | None
        :param turn_off: Manual turn-off point that defines the BSS region, given as
            ``(color, magnitude, stddev_color, stddev_magnitude)`` in the color
            selected by ``color_idx``. If ``None``, the turn-off point of each
            sampled synthetic cluster is estimated from its isochrone
        :type turn_off: Sequence[float] | None
        :param radec_c: Center coordinates in ``(RA, DEC)``
        :type radec_c: tuple[float, float] | None
        :param rho_amb: Ambient density [:math:`M_{\odot}\,pc^{-3}`]. If ``None``, it
            is estimated using the cluster's position and a model for the Galaxy's
            potential
        :type rho_amb: float | None
        :param galaxy_potential: Parameters of the Galaxy's potential used to estimate
            the ambient density. Keys not given take their default values:
            ``M_B=2.5e10`` [:math:`M_{\odot}`] and ``r_B=0.5e3`` [pc] (bulge mass and
            characteristic radius), ``M_D=7.5e10`` [:math:`M_{\odot}`], ``a=5.4e3``
            [pc] and ``b=0.3e3`` [pc] (disc mass, scale radius and scaleheight), from
            `Haghi et al. 2015 <https://doi.org/10.1093/mnras/stv827>`__, Table 1;
            ``M_s=1.87e11`` [:math:`M_{\odot}`] and ``r_s=15.19e3`` [pc] (dark matter
            halo mass and scale radius), from `Sanderson et al. 2017
            <https://iopscience.iop.org/article/10.3847/1538-4357/aa5eb4>`__, Table 1
        :type galaxy_potential: dict[str, float] | None
        :param disruption: Parameters of the cluster's disruption. Keys not given take
            their default values: ``C_env=810e6`` [yr] (constant related to the
            disruption time, from `Lamers, Gieles & Zwart 2005
            <https://www.aanda.org/articles/aa/abs/2005/01/aa1476/aa1476.html>`__),
            ``gamma=0.62`` (constant related to the disruption time, from
            `Boutloukos & Lamers 2003
            <https://academic.oup.com/mnras/article/338/3/717/1458721>`__), and
            ``epsilon=0.08`` (eccentricity of the orbit, from `Angelo et al. (2023)
            <https://doi.org/10.1093/mnras/stad1038>`__)
        :type disruption: dict[str, float] | None
        :param return_arrays: If ``True``, return the per-model values of the
            cluster properties instead of their percentiles (arrays of length one if
            all the parameters are fixed)
        :type return_arrays: bool

        :raises ValueError:
            - If the `calibrate()` method was not previously called
            - If ``model`` contains unknown parameters or invalid values (as the
              parameters of :py:meth:`generate`) or more than one value per
              parameter, or ``model_std`` contains unknown parameters or values that
              are not finite and ``>=0``
            - If ``model`` is a dictionary and ``model_std`` is not given, or if it is
              a :py:class:`asteca.Sampler` object and ``model_std`` is given
            - If the :py:class:`asteca.Sampler` object was not run, or if this object
              was calibrated again or its differential reddening model changed after
              the fit
            - If ``color_idx`` is not ``0``, or ``1`` with a second color defined
            - If ``turn_off`` does not contain four values or has negative STDDEVs,
              or ``galaxy_potential`` or ``disruption`` contain unknown keys
            - If ``rho_amb`` is not a finite value larger than zero
            - If the isochrones in ``isochs_young_path`` contain no isochrones with
              ``log(age)<=7``
            - If all the synthetic arrays generated are empty
        :raises FileNotFoundError: If no files are found in ``isochs_young_path``

        :return: Dictionary with the keys ``stars`` (dictionary of per-star arrays:
            ``star_id`` if the :py:class:`Cluster` object contains it, ``mass_single,
            mass_single_std, mass_binar, mass_binar_std, mass_bss, mass_bss_std,
            single_prob, binar_prob, bss_prob``) and ``cluster`` (dictionary with the
            keys ``binar_fr, N_bss, M_init, M_actual, M_obs, M_phot, M_evol,
            M_dyn``)
        :rtype: dict
        """
        obs = self._require_calibrated()

        from .modules.synthetic import cluster_mass as cm
        from .modules.synthetic import stellar_stats as sst

        # Random values of this call, from the object's seed (reproducible, and
        # independent of earlier calls)
        rng = np.random.default_rng(self.seed)
        sampled = self._sample_models(rng, model, model_std, N_models)

        # Check the rest of the arguments before generating the synthetic clusters
        self._check_color_idx(color_idx)
        if turn_off is not None:
            if len(turn_off) != 4:
                raise ValueError(
                    "'turn_off' must contain four values: (color, magnitude, "
                    + "stddev_color, stddev_magnitude)"
                )
            if turn_off[2] < 0 or turn_off[3] < 0:
                raise ValueError("The STDDEVs in 'turn_off' must be >= 0")

        # With all the parameters fixed (and a fixed turn-off point, if given) the
        # synthetic clusters are identical, as the random values are shared by all of
        # them: a single one is generated
        if (
            model_std is not None
            and not any(model_std.values())
            and (turn_off is None or not any(turn_off[2:]))
        ):
            warn(
                "All the parameters are fixed: a single synthetic cluster is "
                + "generated, and no uncertainties are estimated (STDDEVs are 0 "
                + "except for 'mass_bss_std', probabilities are 0 or 1)",
                stacklevel=2,
            )
            sampled = sampled[:1]

        if rho_amb is not None and not (np.isfinite(rho_amb) and rho_amb > 0):
            raise ValueError(f"'rho_amb' must be a finite value > 0, got {rho_amb}")
        gal_pot = cm.merge_defaults(
            "galaxy_potential", cm.GALAXY_POTENTIAL, galaxy_potential
        )
        disrup = cm.merge_defaults("disruption", cm.DISRUPTION, disruption)
        isochs_young = self._young_isochs(isochs_young_path)

        # The isochrone with DR=0 is the bluest edge of the synthetic cluster. The
        # turn-off points are located on the isochrone moved to the absorption
        # 'Av + f_to * DR' instead (the blue edge of the bulk of the stars), where
        # 'f_to' is a percentile of the differential reddening fractions. Not used
        # if the turn-off point is given
        #
        # Percentile of the differential reddening fractions 'f' (A = Av + f * DR) at
        # which the turn-off points are located. The DR=0 isochrone is the bluest edge
        # of the synthetic cluster, which for large DR values lies far to the blue of
        # the bulk of the stars (e.g.: 'foreground' model, where
        # f ~ N(0.5, 1/6)) and the BSS region misses most BSSs
        TO_DR_PERCENTILE = 5
        f_to = 0.0
        if turn_off is None:
            f_to = float(
                np.percentile(
                    self._engine.rand_floats["dr_frac"][self.DR_distribution],
                    TO_DR_PERCENTILE,
                )
            )

        # Generate the synthetic clusters and isochrones of the sampled models. Models
        # that result in empty synthetic clusters are discarded
        models, synthcls, isoch_tracks, max_masses = [], [], [], []
        mass_infos = []
        for smodel in sampled:
            mass_info = {}
            isoch_arr, synth_arr = self._synth_one(
                smodel, isoch_flag=True, isoch_dr_frac=f_to, mass_info=mass_info
            )
            if not synth_arr.any():
                continue
            models.append(smodel)
            synthcls.append(synth_arr)
            mass_infos.append(mass_info)
            # Magnitude, color and initial mass of the isochrone, and maximum mass of
            # the synthetic cluster, used to locate the turn-off point
            isoch_tracks.append(isoch_arr[[0, color_idx + 1, self._engine.m_ini_idx]])
            max_masses.append(synth_arr[self._engine.m_ini_idx].max())

        N_models_non_empty = len(models)
        if N_models_non_empty == 0:
            raise ValueError("All sampled models produced empty synthetic clusters.")
        N_empty = len(sampled) - N_models_non_empty
        if N_empty > 0:
            warn(f"Empty synthetic arrays generated: {N_empty}")
        self._print(f"N_models       : {N_models_non_empty}", 1)

        if turn_off is None:
            turn_off_points = sst.turn_off_points(isoch_tracks, max_masses, color_idx)
        else:
            turn_off_points = sst.turn_off_points_from_user(
                rng, turn_off, N_models_non_empty, color_idx
            )
        self.turn_off_points = turn_off_points

        stars, is_binar, in_bss, valid = sst.per_star_properties(
            obs.mag,
            obs.e_mag,
            obs.colors,
            obs.e_colors,
            self._engine.m_ini_idx,
            synthcls,
            turn_off_points,
            isochs_young,
            models,
            self.ext_law,
            self._engine.ext_coefs,
            self._engine.rand_floats["dr_frac"][self.DR_distribution],
        )
        # Add ID column if it exists
        if obs.star_id is not None:
            stars = {"star_id": obs.star_id, **stars}
        N_nan = int((~valid).sum())
        if N_nan > 0:
            self._print("", 0)
            warn(
                f"N={N_nan} stars found with no valid photometric data. "
                + "These will be assigned 'nan' values for masses and "
                + "probabilities"
            )

        # Binary fraction and number of BSSs of each sampled model, from the stars
        # with valid photometry: the fraction of the observed stars classified as
        # binary systems by it (matched to a binary system and outside of its BSS
        # region), and the number of observed stars in its BSS region, as the
        # 'binar_prob' and 'bss_prob' values. Computed per model, so that their
        # spread includes the uncertainty in the fundamental parameters, which all
        # the stars of a model share
        N_valid = int(valid.sum())
        binar_fr = is_binar[:, valid].sum(axis=1) / N_valid
        N_bss = in_bss[:, valid].sum(axis=1)

        # Use the position of the observed cluster if no ambient density or
        # coordinates are given
        if (
            rho_amb is None
            and radec_c is None
            and obs.ra is not None
            and obs.dec is not None
        ):
            # The RA values are measured relative to their circular mean before
            # taking the median, so that clusters crossing RA=0 are handled
            ra = np.asarray(obs.ra, dtype=float)
            ra_rad = np.deg2rad(ra)
            ra_ref = np.rad2deg(
                np.arctan2(np.nanmean(np.sin(ra_rad)), np.nanmean(np.cos(ra_rad)))
            )
            ra_off = (ra - ra_ref + 180.0) % 360.0 - 180.0
            radec_c = (
                float((ra_ref + np.nanmedian(ra_off)) % 360.0),
                float(np.nanmedian(obs.dec)),
            )
            self._print(
                "\nUsing ambient density estimated from observed cluster (ra, dec)", 1
            )
        masses = cm.cluster_masses(
            models,
            synthcls,
            mass_infos,
            self._engine.m_ini_idx,
            self.z_to_FeH,
            radec_c,
            rho_amb,
            gal_pot,
            disrup,
        )

        cluster = {"binar_fr": binar_fr, "N_bss": N_bss, **masses}
        if not return_arrays:
            # The percentiles of the number of BSSs are integers (the closest values
            # of the models)
            cluster = {
                k: tuple(
                    int(_) for _ in np.percentile(v, (50, 16, 84), method="nearest")
                )
                if k == "N_bss"
                else tuple(float(_) for _ in np.percentile(v, (50, 16, 84)))
                for k, v in cluster.items()
            }

        self._print("\nCluster properties estimated", 1)

        return {"stars": stars, "cluster": cluster}

    def _sample_models(
        self,
        rng: np.random.Generator,
        model: "Sampler | dict[str, float]",
        model_std: dict[str, float] | None,
        N_models: int,
    ) -> list[dict[str, float]]:
        """Sets of parameters used by :py:meth:`derive_properties`, which describes the
        two ways of sampling them.

        :param rng: Random number generator
        :type rng: np.random.Generator
        :param model: Results of a fit, or values of the parameters
        :type model: Sampler | dict[str, float]
        :param model_std: STDDEVs of the parameters in the ``model`` dictionary
        :type model_std: dict[str, float] | None
        :param N_models: Number of sets
        :type N_models: int

        :raises ValueError: If ``model`` or ``model_std`` are not valid, see
            :py:meth:`derive_properties`

        :return: Values of all the parameters of each set, in random order
        :rtype: list[dict[str, float]]
        """
        from .modules.synthetic import precompute as pre
        from .modules.synthetic.engine import FULL_PARAMS
        from .sampler import Sampler

        if isinstance(model, Sampler):
            if model_std is not None:
                raise ValueError("'model_std' is not used with a Sampler object")
            # The synthetic clusters must be generated as those of the fit
            if model._obs is not self._obs or model._engine is not self._engine:
                raise ValueError(
                    "The Sampler object was not created from this Synthetic object, or "
                    + "this object was calibrated again afterwards: create and run a "
                    + "new Sampler object"
                )
            sampled = model._posterior_models(rng, N_models)
            if self.DR_distribution != model.DR_distribution:
                raise ValueError(
                    "The differential reddening model of this object changed from "
                    + f"'{model.DR_distribution}' to '{self.DR_distribution}' since the "
                    + "fit. Restore it to derive the properties of the cluster"
                )
            self._print("\nGenerate synthetic models from the posterior", 1)
            return sampled

        # The means pass the same checks as the parameters of generate(), and the
        # STDDEVs must be finite values >= 0
        if len(self._engine.validate_params(model)) != 1:
            raise ValueError("A single value is required for each parameter in 'model'")
        if model_std is None:
            raise ValueError("'model_std' is required if 'model' is a dictionary")
        unknown = model_std.keys() - set(FULL_PARAMS)
        if unknown:
            raise ValueError(
                f"Parameter(s) {sorted(unknown)} in 'model_std' not recognized"
            )
        bad_std = [k for k, v in model_std.items() if not (np.isfinite(v) and v >= 0)]
        if bad_std:
            raise ValueError(
                f"The STDDEVs in 'model_std' must be finite values >= 0: {bad_std}"
            )

        # Fill in the default values. New dictionaries are created so that the ones
        # passed by the user are not modified
        model = self.def_params | model
        model_std = {k: 0 for k in self.def_params} | model_std
        self._print("\nGenerate synthetic models", 1)
        self._print("par            : mean +/ STDDEV", 2)
        for k in ("met", "loga", "bf_min", "bf_amp", "Rv", "DR", "Av", "dm"):
            self._print(
                f"{k:<15}: {round(model[k], 4)} +/- {round(model_std[k], 4)}", 2
            )
        return pre.sample_params(
            rng, model, model_std, self._engine.sampling_ranges, N_models
        )

    def get_isochrone(
        self, fit_params: dict, color_idx: int = 0, full_track: bool = False
    ) -> np.ndarray:
        """Generate an isochrone for plotting.

        The isochrone is generated using the fundamental parameter values given in
        the ``fit_params`` dictionary (defined as in :py:meth:`generate`): it is
        interpolated in metallicity and age, shifted by the distance modulus ``dm``,
        and moved by the extinction ``Av`` (and ``Rv``) with no differential
        reddening. ``DR`` is ignored, so the isochrone marks the least extincted edge
        of the synthetic cluster. It contains only single systems.

        A ``ValueError`` is raised in the same cases as :py:meth:`generate` (e.g.:
        parameters outside of their valid ranges), and if ``color_idx`` is not ``0``,
        or ``1`` with a second color defined.

        See :ref:`ref_basic_generation` for more details.

        :param fit_params: Dictionary with the values for the fundamental parameters.
            Parameters not included take the default values defined in the
            ``def_params`` argument of the :py:class:`Synthetic` object
        :type fit_params: dict
        :param color_idx: Index of the color to return. If ``0`` (default), the
            first color. If ``1``, the second color (only if ``color2`` was
            defined)
        :type color_idx: int
        :param full_track: If ``True``, return the full isochrone (i.e.: do not apply
            the maximum mass cut)
        :type full_track: bool

        :return: Array of shape ``(2, N_points)`` with the magnitude (first row) and
            the selected color (second row) of the isochrone
        :rtype: np.ndarray
        """
        self._check_color_idx(color_idx)

        # Number of stars of the synthetic cluster used for the maximum
        # mass cut. Only used if the object was not calibrated; after calling
        # calibrate() the number of observed stars (with valid photometry)
        # is used and this argument is ignored
        N_stars = 1000
        # Generate displaced isochrone and full synthetic CMD array
        isochrone, full_arr = self._synth_one(fit_params, N_stars, isoch_flag=True)

        if full_track:
            # Return the full track without applying the max mass filter
            return np.array(isochrone)[[0, color_idx + 1]]

        if full_arr.size == 0:
            # No synthetic stars were generated (e.g.: all the isochrone is below
            # the maximum magnitude), the max mass filter can not be applied
            warn(
                "The synthetic cluster generated with these parameters is empty, "
                + "returning the full isochrone",
                stacklevel=2,
            )
            return np.array(isochrone)[[0, color_idx + 1]]

        # Extract magnitude and mass from the isochrone and the full synthetic cluster
        isoch_mag, isoch_mass = isochrone[0], isochrone[self._engine.m_ini_idx]
        mag_full, mass_full = full_arr[0], full_arr[self._engine.m_ini_idx]
        full_mag_min = mag_full.min()

        # Select the max mass for the isochrone that results in a minimum difference
        # between the minimum magnitude of the isochrone and the minimum magnitude of
        # the full synthetic cluster
        best_diff = np.inf
        best_max_mass_isoch = None
        for p in np.arange(95, 100.5, 0.5):
            max_mass_isoch = np.percentile(mass_full, p)
            msk = isoch_mass < max_mass_isoch
            if not np.any(msk):
                continue
            isoch_mag_min = isoch_mag[msk].min()
            diff = abs(isoch_mag_min - full_mag_min)
            if diff < best_diff:
                best_diff = diff
                best_max_mass_isoch = max_mass_isoch

        # Apply max mass filter to isochrone
        if best_max_mass_isoch is None:
            # No isochrone points below any of the mass percentiles: keep them all
            msk = np.full(isoch_mass.size, True)
        else:
            msk = isoch_mass < best_max_mass_isoch
        # Generate proper array for plotting
        isochrone = np.array([isoch_mag, isochrone[color_idx + 1]])[:, msk]

        return isochrone

    def _young_isochs(
        self, path: str | None
    ) -> tuple[np.ndarray, np.ndarray, int] | None:
        """Isochrones with ``log(age)<=7`` used to estimate the BSS masses in
        :py:meth:`derive_properties`: those in the main isochrones or, if ``path`` is
        given, those loaded from it with the same model and filters. The latter are
        kept for later calls with the same path, and loaded without the second color:
        the BSS masses are estimated from the magnitude and the first color only

        :param path: Path to the file or folder with the young isochrones, or ``None``
            to use the main isochrones
        :type path: str | None

        :raises ValueError: If there are no isochrones with ``log(age)<=7`` in
            ``path``

        :return: Metallicities (in the units of the main isochrones), isochrones, and
            index of their initial mass, see :py:func:`stellar_stats.bss_masses`.
            ``None`` if there are no main isochrones with ``log(age)<=7``
        :rtype: tuple[np.ndarray, np.ndarray, int] | None
        """
        if path is None:
            # The ages are sorted: this is a view, the isochrones are not copied
            N_young = int(np.sum(self.met_age_dict["loga"] <= 7))
            if N_young == 0:
                return None
            tracks = self._engine.theor_tracks[:, :N_young]
            return self.met_age_dict["met"], tracks, self._engine.m_ini_idx

        if self._young_cache is not None and self._young_cache[0] == path:
            return self._young_cache[1]

        from .modules import isochrone_loader

        tracks, _, met_age_dict, _ = isochrone_loader.load(
            self.isochs_model,
            path,
            self.mag,
            self.color,
            None,
            self._column_names,
            self.parsec_rm_stages,
        )
        young = met_age_dict["loga"] <= 7
        if not young.any():
            raise ValueError(
                f"No isochrones with log(ages)<=7 found in 'isochs_young_path': {path}"
            )
        mets = met_age_dict["met"]
        if self.z_to_FeH is not None:
            mets = isochrone_loader.z_to_feh(mets, self.z_to_FeH)
        # Initial mass: the row after the magnitude and the color
        self._young_cache = (path, (mets, tracks[:, young], 2))
        return self._young_cache[1]

    def _rand_floats(self, N_stars: int, calibrated: bool = True) -> dict:
        """Random values used to generate synthetic clusters of ``N_stars`` stars,
        drawn from the object's seed (see :py:func:`precompute.draw_rand_floats`).

        With a magnitude cut (``calibrated=True``) candidates fainter than it are
        discarded, and enough values are drawn for extreme cases (see
        :py:func:`precompute.n_candidates`). Without it every candidate is kept, and
        ``1.5 * N_stars + 10`` values (more than the first pool of candidates, see
        :py:func:`generate.initial_pool_size`) are always enough

        :param N_stars: Number of synthetic stars
        :type N_stars: int
        :param calibrated: If ``True``, the synthetic clusters have a magnitude cut
        :type calibrated: bool

        :return: Random values
        :rtype: dict
        """
        from .modules.synthetic import precompute as pre

        N_z, N_a, _, N_isoch = self._engine.theor_tracks.shape
        if calibrated:
            N_cand = pre.n_candidates(N_stars, N_isoch)
        else:
            # The random values (including the windows of each IMF node) depend on
            # this number, so it must not change
            N_cand = max(int(N_stars) + int(N_stars) // 2 + 10, N_isoch)
        return pre.draw_rand_floats(self.seed, N_cand, N_z * N_a)

    def _sized_engine(self, N_stars: int) -> SynthEngine:
        """Engine used to generate synthetic clusters: the calibrated one, or one
        with random values sized for ``N_stars`` stars (no magnitude cut, no errors)
        if the object was not calibrated (the last one is kept)

        :param N_stars: Number of synthetic stars if the object was not calibrated
        :type N_stars: int

        :return: Engine
        :rtype: SynthEngine
        """
        if self._obs is not None:
            return self._engine
        N_stars = int(N_stars)
        if N_stars > N_STARS_WARN:
            warn(
                f"Generating N_stars={N_stars} synthetic stars requires about "
                + f"{N_stars * BYTES_PER_STAR / 1e9:.1f} GB of memory",
                stacklevel=3,
            )
        if self._engine_uncal is None or self._engine_uncal[0] != N_stars:
            engine = dataclasses.replace(
                self._engine,
                rand_floats=self._rand_floats(N_stars, calibrated=False),
                N_synth=N_stars,
            )
            self._engine_uncal = (N_stars, engine)
        return self._engine_uncal[1]

    def _require_calibrated(self) -> ObservedData:
        """Data of the observed cluster stored by :py:meth:`calibrate`

        :raises ValueError: If :py:meth:`calibrate` was not called

        :return: Observed cluster data
        :rtype: ObservedData
        """
        if self._obs is None:
            raise ValueError(
                "This method requires running the 'calibrate()' method first\n"
                + "with an observed 'Cluster' object"
            )
        return self._obs

    def _check_color_idx(self, color_idx: int) -> None:
        """Check that ``color_idx`` selects one of the defined colors: ``0``, or
        ``1`` if a second color is defined. Otherwise it would select a row of the
        synthetic clusters that is not a color (e.g.: the initial mass)

        :param color_idx: Index of the color
        :type color_idx: int

        :raises ValueError: If ``color_idx`` is not ``0``, or ``1`` with a second
            color defined
        """
        # Rows before the initial mass: magnitude and colors
        N_colors = self._engine.m_ini_idx - 1
        valid = isinstance(color_idx, (int, np.integer)) and not isinstance(
            color_idx, bool
        )
        if not valid or not 0 <= color_idx < N_colors:
            if N_colors == 1:
                mssg = "only '0' is valid, no second color is defined"
            else:
                mssg = "should be '0' (first color) or '1' (second color)"
            raise ValueError(f"'color_idx={color_idx!r}' not valid: {mssg}")

    def _synth_one(
        self,
        params: dict | None,
        N_stars: int = 100,
        isoch_flag: bool = False,
        show_errors: bool = False,
        isoch_dr_frac: float = 0.0,
        mass_info: dict | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Generate a synthetic cluster (and its isochrone) with
        :py:func:`generate.synth_one`, from the data stored in the object

        :param params: Dictionary with the values for the fundamental parameters. If
            ``None``, the default values are used
        :type params: dict | None
        :param N_stars: Number of synthetic stars if the object was not calibrated
        :type N_stars: int
        :param isoch_flag: If ``True``, also return the isochrone (with ``DR=0``)
        :type isoch_flag: bool
        :param show_errors: If ``True``, print the reason when an empty synthetic
            cluster is returned
        :type show_errors: bool
        :param isoch_dr_frac: Fraction ``f`` of the differential reddening applied to
            the returned isochrone (absorption ``Av + f * DR``; ``0`` for ``DR=0``).
            It does not affect the synthetic cluster
        :type isoch_dr_frac: float
        :param mass_info: If a dictionary is given, it is filled with the data
            required to estimate the total mass of the simulated cluster, see
            :py:func:`generate.synth_one`
        :type mass_info: dict | None

        :raises ValueError: If the parameters are not valid, or if more than one value
            is given for a parameter

        :return: Isochrone (empty if ``isoch_flag=False``) and synthetic cluster
        :rtype: tuple[np.ndarray, np.ndarray]
        """
        engine = self._sized_engine(N_stars)
        P = engine.validate_params(params)
        if P.shape[0] != 1:
            raise ValueError("A single value is required for each parameter")
        return engine.synth_one(
            P[0],
            self.DR_distribution,
            show_errors=show_errors,
            isoch_flag=isoch_flag,
            isoch_dr_frac=isoch_dr_frac,
            mass_info=mass_info,
        )
