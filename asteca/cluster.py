from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import pandas as pd

import numpy as np

from .modules.warn import warn


class Cluster:
    """Define a :py:class:`Cluster` object.

    This object contains the basic data required to load a group of observed stars
    that could represent a cluster or an entire field.

    Membership probabilities for the stars in the object can be estimated with the
    :py:meth:`membership_probabilities` method, and the most likely members selected with the
    :py:meth:`select_members` method.

    If the data is loaded from the UCC members file, a ``TypeError`` is raised if
    ``UCC_members_file`` is not a ``pandas.DataFrame`` or ``cluster_name`` is not a
    string.

    :param cluster_name: Name of the cluster, only required if the data is to be
        loaded from the UCC members file. If provided, the ``UCC_members_file`` argument
        must also be provided
    :type cluster_name: str | None
    :param UCC_members_file: Loaded UCC members .parquet file
    :type UCC_members_file: pd.DataFrame | None
    :param star_id: Array that contains per-star IDs
    :type star_id: np.ndarray | None
    :param ra: Array that contains the right ascension (RA)
    :type ra: np.ndarray | None
    :param dec: Array that contains the declination (DEC)
    :type dec: np.ndarray | None
    :param mag: Array that contains the magnitude
    :type mag: np.ndarray | None
    :param max_mag: Maximum magnitude to be considered for the cluster (stars with a
        ``nan`` magnitude are kept). Requires ``mag``
    :type max_mag: float | None
    :param max_mag_perc: Maximum magnitude percentile. Either this or ``max_mag`` (or
        both) must be None. Requires ``mag``
    :type max_mag_perc: float | None
    :param e_mag: Array that contains the magnitude's uncertainty
    :type e_mag: np.ndarray | None
    :param color: Array that contains the color
    :type color: np.ndarray | None
    :param e_color: Array that contains the color's uncertainty
    :type e_color: np.ndarray | None
    :param color2: Array that contains the second color
    :type color2: np.ndarray | None
    :param e_color2: Array that contains the second color's uncertainty
    :type e_color2: np.ndarray | None
    :param plx: Array that contains the parallax
    :type plx: np.ndarray | None
    :param e_plx: Array that contains the parallax uncertainty
    :type e_plx: np.ndarray | None
    :param pmra: Array that contains the RA proper motion
    :type pmra: np.ndarray | None
    :param e_pmra: Array that contains the RA proper motion's uncertainty
    :type e_pmra: np.ndarray | None
    :param pmde: Array that contains the DEC proper motion
    :type pmde: np.ndarray | None
    :param e_pmde: Array that contains the DEC proper motion's uncertainty
    :type e_pmde: np.ndarray | None
    :param probs: Array that contains the membership probabilities for each star. The
        :py:meth:`membership_probabilities` method stores here the estimated probabilities, but this
        attribute can be used to store membership probabilities estimated in other
        ways. The :py:meth:`select_members` method uses these values to select stars
        with probabilities above a given threshold.
    :type probs: np.ndarray | None
    :param verbose: Verbose level. A value of ``0`` hides all output
    :type verbose: int

    :raises ValueError: Raised if:

        - ``cluster_name`` is provided but ``UCC_members_file`` is not,
        - ``cluster_name`` is not found in ``UCC_members_file``,
        - both ``max_mag`` and ``max_mag_perc`` are provided, or one of them is
          provided without ``mag``,
        - ``color2`` is provided but ``color`` is not,
        - a data array is provided without its uncertainty, or with uncertainties
          that are not ``>0``, or an uncertainty is provided without its data array,
        - the data arrays (including the uncertainties) are not one-dimensional,
          have different lengths, or are empty,
        - no star has a magnitude below the maximum magnitude cut
    :raises TypeError: If ``UCC_members_file`` is not a ``pandas.DataFrame`` or
        ``cluster_name`` is not a string

    """

    def __init__(  # noqa: DOC503, RUF100
        self,
        cluster_name: str | None = None,
        UCC_members_file: pd.DataFrame | None = None,
        star_id: np.ndarray | None = None,
        ra: np.ndarray | None = None,
        dec: np.ndarray | None = None,
        mag: np.ndarray | None = None,
        max_mag: float | None = None,
        max_mag_perc: float | None = None,
        e_mag: np.ndarray | None = None,
        color: np.ndarray | None = None,
        e_color: np.ndarray | None = None,
        color2: np.ndarray | None = None,
        e_color2: np.ndarray | None = None,
        plx: np.ndarray | None = None,
        e_plx: np.ndarray | None = None,
        pmra: np.ndarray | None = None,
        e_pmra: np.ndarray | None = None,
        pmde: np.ndarray | None = None,
        e_pmde: np.ndarray | None = None,
        probs: np.ndarray | None = None,
        verbose: int = 1,
    ) -> None:
        self.cluster_name = cluster_name
        self.UCC_members_file = UCC_members_file
        self.star_id = star_id
        self.ra = ra
        self.dec = dec
        self.mag = mag
        self.max_mag = max_mag
        self.max_mag_perc = max_mag_perc
        self.e_mag = e_mag
        self.color = color
        self.e_color = e_color
        self.color2 = color2
        self.e_color2 = e_color2
        self.plx = plx
        self.pmra = pmra
        self.pmde = pmde
        self.e_plx = e_plx
        self.e_pmra = e_pmra
        self.e_pmde = e_pmde
        self.probs = probs
        # Seed of the fastMP algorithm used by the last membership_probabilities() call
        # (set by that method)
        self.fastmp_seed: int | None = None
        self.verbose = verbose

        # Detect generation of empty Cluster object
        none_attrs = [
            "cluster_name",
            "UCC_members_file",
            "star_id",
            "ra",
            "dec",
            "mag",
            "max_mag",
            "max_mag_perc",
            "e_mag",
            "color",
            "e_color",
            "color2",
            "e_color2",
            "plx",
            "e_plx",
            "pmra",
            "e_pmra",
            "pmde",
            "e_pmde",
            "probs",
        ]
        # Extract data from defined arrays
        all_none = True
        for attr in none_attrs:
            if getattr(self, attr) is not None:
                all_none = False
                break
        if all_none:
            self._print("\nEmpty Cluster object created", 1)
            return

        if self.cluster_name is not None and self.UCC_members_file is None:
            raise ValueError(
                "If a cluster name is provided, the 'UCC_members_file' must also be provided"
            )

        if self.max_mag is not None and self.max_mag_perc is not None:
            raise ValueError("Only one of 'max_mag' or 'max_mag_perc' can be provided")
        # The UCC members file always contains the magnitude
        if (
            (self.max_mag is not None or self.max_mag_perc is not None)
            and self.cluster_name is None
            and self.mag is None
        ):
            raise ValueError("'max_mag' and 'max_mag_perc' require the 'mag' array")

        if self.cluster_name is not None:
            self._print(f"\nInstantiating cluster '{self.cluster_name}'")
            cols_read, mag_lim = self._load_UCC_data()
        else:
            self._print("\nInstantiating cluster from data")
            cols_read, mag_lim = self._load_column_data()

        if not cols_read:
            raise ValueError("No column names defined for cluster")

        # Count the stars with non-finite (nan or inf) photometry
        nan_phot = self._count_nan_phot()
        self.N_nan_phot = nan_phot

        self._print(f"Columns read   : {', '.join(cols_read)}", 1)
        if mag_lim is not None:
            self._print(f"Max magnitude  : {mag_lim:.2f}", 1)
        self._print(f"N_stars        : {self.N_stars}", 1)
        if nan_phot > 0:
            self._print(f"N_nan_phot     : {self.N_nan_phot}", 1)

        self._print("Cluster object generated")

    def _print(self, mssg: str, level: int = 0) -> None:
        """Verbose print method"""
        if self.verbose > level:
            print(mssg)

    def _count_nan_phot(self) -> int:
        """Count the stars with a non-finite value (nan or inf) in any of the
        photometric arrays (a star with such values in several arrays is counted once).
        These are the stars excluded by :py:meth:`asteca.Synthetic.calibrate`"""
        msk = None
        for arr in (self.mag, self.color, self.color2):
            if arr is not None:
                bad_arr = ~np.isfinite(arr)
                msk = bad_arr if msk is None else msk | bad_arr
        if msk is None:
            return 0
        return int(msk.sum())

    def _load_UCC_data(self) -> tuple[list, float | None]:
        """Load cluster data from UCC members file

        The .parquet file is expected to be loaded externally to avoid loading every
        time a new :py:class:`Cluster <asteca.Cluster>` object is created.
        """
        if self.UCC_members_file is None:
            raise ValueError(
                "If a cluster name is provided, the 'UCC_members_file' must also be provided"
            )

        self._print("Loading data from 'UCC_members_file'")

        # Imported here so that 'import asteca' does not load pandas
        import pandas as pd

        if not isinstance(self.UCC_members_file, pd.DataFrame):
            raise TypeError("'UCC_members_file' must be a Pandas DataFrame")

        if not isinstance(self.cluster_name, str):
            raise TypeError("'cluster_name' must be a string")

        cluster_fname = (
            self.cluster_name.lower()
            .replace(" ", "")
            .replace("_", "")
            .replace("-", "")
            .replace(".", "")
            .replace("+", "p")
        )

        if cluster_fname not in self.UCC_members_file["name"].values:
            raise ValueError(
                f"Cluster name '{self.cluster_name}' not found in UCC file"
            )

        cluster_df = self.UCC_members_file[
            self.UCC_members_file["name"] == cluster_fname
        ]
        # String columns
        self.star_id = np.asarray(cluster_df["Source"], dtype=str)
        # Float columns
        col_map = {
            "ra": "RA_ICRS",
            "dec": "DE_ICRS",
            "mag": "Gmag",
            "e_mag": "e_Gmag",
            "color": "BP-RP",
            "e_color": "e_BP-RP",
            "plx": "Plx",
            "e_plx": "e_Plx",
            "pmra": "pmRA",
            "e_pmra": "e_pmRA",
            "pmde": "pmDE",
            "e_pmde": "e_pmDE",
            # Radial velocities (named to avoid confusion with the extinction 'Rv')
            "Rad_v": "RV",
            "e_Rad_v": "e_RV",
            "probs": "probs",
        }
        for attr, col in col_map.items():
            setattr(self, attr, np.asarray(cluster_df[col], dtype=float))

        cols_read = ["star_id"] + list(col_map)

        mag_lim, N_stars = self._max_mag_cut(cols_read, np.array(self.mag))

        self.N_stars = N_stars
        return cols_read, mag_lim

    def _load_column_data(self) -> tuple[list, float | None]:
        # Logical dependency
        if self.color is None and self.color2 is not None:
            raise ValueError("Argument 'color' must be defined if 'color2' is defined")

        # Value + uncertainty pairs
        pairs = [
            ("star_id", None),
            ("ra", None),
            ("dec", None),
            ("probs", None),
            ("mag", "e_mag"),
            ("color", "e_color"),
            ("color2", "e_color2"),
            ("plx", "e_plx"),
            ("pmra", "e_pmra"),
            ("pmde", "e_pmde"),
        ]

        # Extract data from defined arrays
        cols_read, shapes = [], {}
        for name, err_name in pairs:
            if getattr(self, name) is None:
                if err_name is not None and getattr(self, err_name) is not None:
                    raise ValueError(f"'{err_name}' was provided without '{name}'")
                continue
            if name == "star_id":
                arr = np.asarray(getattr(self, name), dtype=str)
            else:
                arr = np.asarray(getattr(self, name), dtype=float)
            setattr(self, name, arr)
            shapes[name] = arr.shape

            if err_name is not None:
                err = getattr(self, err_name)
                if err is None:
                    raise ValueError(f"{name} uncertainty is required")
                err_arr = np.asarray(err, dtype=float)
                if (err_arr <= 0).any():
                    raise ValueError(f"{name} uncertainties must be > 0")
                setattr(self, err_name, err_arr)
                shapes[err_name] = err_arr.shape
            cols_read += [name, err_name]

        # Drop None values from list
        cols_read = [col for col in cols_read if col is not None]

        if not shapes:
            raise ValueError("No data arrays provided")
        not_1d = [k for k, shape in shapes.items() if len(shape) != 1]
        if not_1d:
            raise ValueError(
                f"Data arrays must be one-dimensional: {', '.join(not_1d)}"
            )
        if len({shape[0] for shape in shapes.values()}) > 1:
            raise ValueError(
                "Data arrays have different lengths: "
                + ", ".join(f"{k}={shape[0]}" for k, shape in shapes.items())
            )
        if next(iter(shapes.values()))[0] == 0:
            raise ValueError("Arrays are empty")

        mag_lim, N_stars = None, len(getattr(self, cols_read[0]))
        if self.mag is not None:
            mag_lim, N_stars = self._max_mag_cut(cols_read, self.mag)

        self.N_stars = N_stars
        return cols_read, mag_lim

    def _max_mag_cut(
        self, cols_read: list, mag_arr: np.ndarray
    ) -> tuple[float | None, int]:
        """Apply the maximum magnitude cut (``max_mag`` or ``max_mag_perc``) to all the
        data arrays read. Stars with a ``nan`` magnitude are kept.

        :param cols_read: Names of the attributes (data arrays) to cut
        :type cols_read: list
        :param mag_arr: Array of magnitudes used to apply the cut
        :type mag_arr: np.ndarray

        :raises ValueError: If no star has a magnitude below the limit

        :return: Magnitude limit applied (``None`` if no cut is applied) and number of
            stars kept
        :rtype: tuple[float | None, int]
        """
        if self.max_mag is not None:
            mag_lim = self.max_mag
        elif self.max_mag_perc is not None:
            mag_lim = np.nanpercentile(mag_arr, self.max_mag_perc)
        else:
            return None, len(mag_arr)

        # Stars with no magnitude (nan) are kept: they are not fainter than the limit
        mask = ~(mag_arr > mag_lim)
        if not (mag_arr <= mag_lim).any():
            raise ValueError(
                f"No stars with magnitude <= {mag_lim} found in provided data"
            )
        for name in cols_read:
            arr = getattr(self, name)
            setattr(self, name, arr[mask])

        return mag_lim, int(mask.sum())

    def get_center(
        self,
        algo: str = "knn_5d",
        data_2d: str = "radec",
        radec_c: tuple[float, float] | None = None,
        pms_c: tuple[float, float] | None = None,
        plx_c: float | None = None,
    ) -> None:
        """Estimate center coordinates for the cluster

        Use the available data (ra, dec, pmra, pmde, plx) to estimate a cluster's
        center coordinates as the point(s) of maximum density. Algorithms:

        - ``knn_5d``: Estimates the 5-dimensional center values (in
          ``ra, dec, pmra, pmde, plx``), working in galactic coordinates
          ``(lon, lat)`` instead of ``(ra, dec)``. First, the proper motions center is
          estimated as the maximum of their 2D histogram, iteratively zoomed in (around
          ``pms_c`` if given, which is only used to guide the zoom). The stars used for
          it are those closest to the given ``radec_c`` and/or ``plx_c``; if neither is
          given and the frame contains more than 250 stars, the 500 stars closest to
          the median position of the frame are used, i.e.: the cluster is assumed to be
          near the center of the frame. Then the stars closest to the proper motions
          center and to the given ``radec_c`` and/or ``plx_c`` values are selected (10%
          of the stars, between 25 and 250). The center is the median position of the
          25 selected stars with the largest nearest-neighbor densities (estimated in
          ``lon, lat, pmra, pmde``, with ``k=25``).
        - ``kde_2d``: Estimates the 2-dimensional center values (either in ``(ra, dec)``
          or in ``(pmra, pmde)``; determined by the ``data_2d`` argument) using a
          Kernel Density Estimator (KDE).

        :param algo: Algorithm used to estimate center values, one of
            (``knn_5d``, ``kde_2d``)
        :type algo: str
        :param data_2d: String indicating the data to be used to estimate
            the center value, either: ``radec`` or ``pms``
        :type data_2d: str
        :param radec_c: Estimated initial value for the (RA, DEC) center, used by the
            ``knn_5d`` method
        :type radec_c: tuple[float, float] | None
        :param pms_c: Estimated initial value for the (pmRA, pmDE) center, used by the
            ``knn_5d`` method
        :type pms_c: tuple[float, float] | None
        :param plx_c: Estimated initial value for the plx center, used by the
            ``knn_5d`` method
        :type plx_c: float | None

        :raises ValueError: If required data is missing from the
            :py:class:`Cluster <asteca.Cluster>` object
        """
        from .modules import structure as st

        if algo == "knn_5d":
            if (
                self.ra is None
                or self.dec is None
                or self.pmra is None
                or self.pmde is None
                or self.plx is None
            ):
                raise ValueError(
                    "Algorithm 'knn_5d' requires (ra, dec, pmra, pmde, plx) data"
                )

            # To galactic coordinates (not optional, always use instead of equatorial)
            glon, glat = st.radec2lonlat(self.ra, self.dec)
            lonlat_c = None
            if radec_c is not None:
                lon, lat = st.radec2lonlat(radec_c[0], radec_c[1])
                lonlat_c = (lon, lat)

            x_c, y_c, pmra_c, pmde_c, plx_c = st.get_knn_5D_center(
                glon,
                glat,
                self.pmra,
                self.pmde,
                self.plx,
                xy_c=lonlat_c,
                vpd_c=pms_c,
                plx_c=plx_c,
            )
            ra_c, dec_c = st.lonlat2radec(x_c, y_c)

            self.radec_c = (ra_c, dec_c)
            self.pms_c = (pmra_c, pmde_c)
            self.plx_c = plx_c

            mssg = f"radec_c        : ({ra_c:.4f}, {dec_c:.4f})\n"
            mssg += f"pms_c          : ({pmra_c:.3f}, {pmde_c:.3f})\n"
            mssg += f"plx_c          : {plx_c:.3f}"

        elif algo == "kde_2d":
            if data_2d == "radec":
                if self.ra is None or self.dec is None:
                    raise ValueError("Data for (ra, dec) is required")
                c_str = "radec_c"
                x, y = self.ra, self.dec
            elif data_2d == "pms":
                if self.pmra is None or self.pmde is None:
                    raise ValueError("Data for (pmra, pmde) is required")
                c_str = "pms_c"
                x, y = self.pmra, self.pmde
            else:
                raise ValueError(
                    f"Argument data_2d='{data_2d}' not recognized. Should be one of "
                    + "('radec', 'pms')"
                )

            # Remove rows containing any NaNs
            array_2d = np.array([x, y])
            x, y = array_2d[:, ~np.isnan(array_2d).any(axis=0)]

            x_c, y_c = st.get_2D_center(x, y)

            if c_str == "radec_c":
                self.radec_c = (x_c, y_c)
            elif c_str == "pms_c":
                self.pms_c = (x_c, y_c)

            mssg = f"{c_str:<15}: ({x_c:.4f}, {y_c:.4f})"

        else:
            raise ValueError(f"Selected method '{algo}' not recognized")

        self._print("\nCenter coordinates found")
        self._print(mssg, 1)

    def _get_structure_params(
        self,
        algo: str = "members",
        fd: float = 0.0,
        rc_bounds: tuple[float, float] | None = None,
        rt_bounds: tuple[float, float] | None = None,
    ) -> None:
        """Estimate the cluster's field density and radius

        :param algo: Algorithm used to estimate the radius, one of (``members, king``)
        :type algo: str
        :param fd: Field density in number of stars per square degree, used by the
            ``king`` method
        :type fd: float
        :param rc_bounds: Tuple with the lower and upper bounds for the core radius
            in degrees, used by the ``king`` method
        :type rc_bounds: tuple[float, float] | None
        :param rt_bounds: Tuple with the lower and upper bounds for the tidal radius
            in degrees, used by the ``king`` method
        :type rt_bounds: tuple[float, float] | None

        :raises AttributeError: If required attributes are  missing from the
            :py:class:`Cluster <asteca.Cluster>` object
        :raises ValueError: If required attributes are missing or if ``algo``
            argument is not recognized
        """
        if hasattr(self, "radec_c") is False:
            raise ValueError("'radec_c' must be present as a 'cluster' attribute")
        if self.ra is None or self.dec is None:
            raise AttributeError("Arrays '(ra, dec)' must be not None")

        if algo not in ("members", "king"):
            raise ValueError(f"Unrecognized method '{algo}")

        from .modules import structure as st

        # (x, y) coordinates
        xv, yv = self.ra, self.dec
        xy_center = (self.radec_c[0], self.radec_c[1])

        # Convert (RA, DEC) to (lon, lat)
        xv_t = np.array(list(xv) + [xy_center[0]])
        yv_t = np.array(list(yv) + [xy_center[1]])
        xv_t, yv_t = st.radec2lonlat(xv_t, yv_t)
        # Extract center value
        xv, yv = xv_t[:-1], yv_t[:-1]
        xy_center = (xv_t[-1], yv_t[-1])

        if algo == "members":
            if hasattr(self, "ripley_idx_selected"):
                pass
            else:
                self.get_nmembers()

            dist_to_cent = np.linalg.norm(np.array([xv, yv]).T - xy_center, axis=1)
            radius = np.percentile(dist_to_cent[self.ripley_idx_selected], 95)
            max_r = 0.5 * max((xv.max() - xv.min()), (yv.max() - yv.min()))
            if radius > max_r * 0.95:
                self._print(
                    "\nWARNING: Estimated radius is too large compared to the field "
                    + "size. Adjusting it to half of the field's maximum dimension.",
                    -1,
                )
                radius = max_r * 0.5
            rad_large = radius * 1.05
            msk = (dist_to_cent > radius) & (dist_to_cent < rad_large)
            fdens_final = msk.sum() / (np.pi * (rad_large**2 - radius**2))

            self._print(f"Radius         : {radius:.2f} [deg]", 1)
            self._print(f"Field density  : {fdens_final:.0f} [N/deg^2]", 1)
            self.radius = radius
            self.field_density = fdens_final

        elif algo == "king":
            # amplitude_k, r_core_k, r_tidal_k, field_density_k = st.king_radius_LS(
            #     xv, yv, xy_center, A_bounds, rc_bounds, rt_bounds, fd
            # )
            r_core_k, r_tidal_k = st.king_radius_LS(
                xv, yv, xy_center, rc_bounds, rt_bounds, fd
            )

            self._print("\nKing parameters density estimated")
            # self._print(f"Amplitude      : {amplitude_k:.0f}", 1)
            self._print(f"Radius (core)  : {r_core_k:.2f} [deg]", 1)
            self._print(f"Radius (tidal) : {r_tidal_k:.2f} [deg]", 1)
            # self._print(f"Field density  : {field_density_k:.0f} [N/deg^2]", 1)
            # self.amplitude_k = amplitude_k
            self.r_core_k = r_core_k
            self.r_tidal_k = r_tidal_k
            # self.field_density_k = field_density_k

    def get_nmembers(
        self,
        algo: str = "ripley",
        eq_to_gal: bool = True,
        N_clust_min: int = 25,
        N_clust_max: int = 2000,
    ) -> None:
        """Estimate the number of members for the cluster. Algorithms:

        - ``ripley``: Originally introduced with the ``fastMP`` membership method
          in `Perren et al.
          (2023) <https://academic.oup.com/mnras/article/526/3/4107/7276628>`__.
          Requires ``(ra, dec, pmra, pmde, plx)`` and their center estimates
          (``radec_c, pms_c, plx_c``). For non-rectangular (e.g.: circular) frames,
          the stars outside of the largest rectangle inscribed in the frame are
          dropped, as required by Ripley's K-function (with a warning if more than
          25% of the stars are dropped).
        - ``density``: Simple algorithm that counts the number of stars within the
          cluster region (center+radius) and subtracts the expected number of field
          stars within that region. Requires the ``(ra, dec)`` center and the radius of
          the cluster to be defined.

        The estimate is limited to the ``[N_clust_min, N_clust_max]`` range: a value
        outside of it is replaced by the closest limit and a warning is shown. The
        result is stored in the ``N_cluster`` attribute.

        :param algo: Algorithm used to estimate the number of members, one of
            (``ripley, density``)
        :type algo: str
        :param eq_to_gal: Convert ``(ra, dec)`` to ``(lon, lat)``. Useful for clusters
            with large ``dec`` values to reduce the frame's distortion
        :type eq_to_gal: bool
        :param N_clust_min: Lower limit for the number of members: smaller estimates
            are replaced by this value (with a warning). Also used by the ``ripley``
            algorithm
        :type N_clust_min: int
        :param N_clust_max: Upper limit for the number of members: larger estimates
            are replaced by this value (with a warning). Also used by the ``ripley``
            algorithm
        :type N_clust_max: int

        :raises ValueError: If ``algo`` argument is not recognized, or if
            ``N_clust_min, N_clust_max`` are not ``1 <= N_clust_min <= N_clust_max``
        :raises AttributeError: If required attributes are  missing from the
            :py:class:`Cluster <asteca.Cluster>` object
        """
        from .modules import nmembers as nm
        from .modules import structure as st

        if algo not in ("ripley", "density"):
            raise ValueError(f"Selected method '{algo}' not recognized")
        if not 1 <= N_clust_min <= N_clust_max:
            raise ValueError(
                "Arguments must satisfy 1 <= N_clust_min <= N_clust_max, got "
                + f"N_clust_min={N_clust_min}, N_clust_max={N_clust_max}"
            )

        # Both methods require these
        if self.ra is None or self.dec is None:
            raise AttributeError(
                "The arguments (ra, dec) must be present as a 'cluster' attribute"
            )

        if hasattr(self, "radec_c") is False:
            raise AttributeError(
                "The argument 'radec_c' must be present as a 'cluster' attribute"
            )

        # (x, y) coordinates
        xv, yv = self.ra, self.dec
        xy_center = (self.radec_c[0], self.radec_c[1])
        # Convert (RA, DEC) to (lon, lat)
        if eq_to_gal is True:
            # Add center as last element
            xv_t = np.array(list(xv) + [xy_center[0]])
            yv_t = np.array(list(yv) + [xy_center[1]])
            # Convert
            xv_t, yv_t = st.radec2lonlat(xv_t, yv_t)
            # Extract center value
            xv, yv = xv_t[:-1], yv_t[:-1]
            xy_center = (xv_t[-1], yv_t[-1])

        if algo == "ripley":
            if (
                self.pmra is None
                or self.pmde is None
                or self.plx is None
                or hasattr(self, "pms_c") is False
                or hasattr(self, "plx_c") is False
            ):
                raise AttributeError(
                    "The arguments (pmra, pmde, plx, pms_c, plx_c) must be present "
                    + "as a 'cluster' attribute"
                )
            idx_selected = nm.ripley_nmembs(
                xv,
                yv,
                self.pmra,
                self.pmde,
                self.plx,
                xy_center,
                self.pms_c,
                self.plx_c,
                N_clust_min,
                N_clust_max,
            )
            # Stored for eventual use
            self.ripley_idx_selected = idx_selected
            # This is the value expected from this method
            N_cluster = len(idx_selected)

        elif algo == "density":
            if hasattr(self, "radius") is False:
                raise AttributeError(
                    "The argument 'radius' must be present as a 'cluster' attribute"
                )
            N_cluster = nm.density_nmembs(xv, yv, xy_center, self.radius)

        if N_cluster < N_clust_min:
            warn(f"The estimated number of cluster members is <{N_clust_min}")
            N_cluster = N_clust_min
        if N_cluster > N_clust_max:
            warn(f"The estimated number of cluster members is >{N_clust_max}")
            N_cluster = N_clust_max

        self.N_cluster = N_cluster
        self._print("\nNumber of members estimated")
        self._print(f"N_cluster      : {N_cluster}", 1)

    def membership_probabilities(
        self,
        fixed_centers: bool = True,
        N_runs: int = 1000,
        eq_to_gal: bool = True,
        seed: int | None = None,
        mag_correct: bool = False,
    ) -> None:
        """Assign membership probabilities.

        Estimate the probability of being a true cluster member for all observed
        stars using the **fastMP** algorithm, described in detail in the
        `article <https://academic.oup.com/mnras/article/526/3/4107/7276628>`__
        where we introduced the `Unified Cluster Catalogue (UCC) <https://ucc.ar/>`__.
        The following data dimensions are required: ``(pmRA, pmDE, plx)``; photometry
        is not employed (except for the magnitude if ``mag_correct=True``). Center
        estimates in ``(RA, DEC)``, as well as ``(pmRA, pmDE)`` and ``plx`` are
        required (see :py:meth:`get_center`), along with the number of members
        ``N_cluster`` (see :py:meth:`get_nmembers`). The estimated probabilities are
        stored in the ``probs`` attribute, overwriting any values already stored there
        (with a warning), and the seed used in the ``fastmp_seed`` attribute.

        :param fixed_centers: If ``True`` the center values (radec_c, pms_c, plx_c)
            stored in the object will be kept fixed throughout the process
        :type fixed_centers: bool
        :param N_runs: Maximum number of resamples
        :type N_runs: int
        :param eq_to_gal: Convert ``(RA, DEC)`` to ``(lon, lat)``. Useful for clusters
            with large ``DEC`` values to reduce the frame's distortion
        :type eq_to_gal: bool
        :param seed: Random seed. If ``None`` a random integer will be generated, used,
            printed (if ``verbose>1``) and stored in the ``fastmp_seed`` attribute, so
            that the run can be reproduced
        :type seed: int | None
        :param mag_correct: If ``True``, remove the bias towards stars with small
            uncertainties (i.e.: brighter stars). The probabilities are adjusted so that
            a ``P>=0.5`` cut follows the magnitude distribution of the members selected
            with no error resampling. Requires the ``mag`` attribute
        :type mag_correct: bool

        :raises AttributeError: If the object is missing a required attribute
        :raises ValueError: If the ``N_runs`` parameter is less than 10
        """
        self._print("\nRunning fastMP")

        # These two are checked separately to avoid type checking issues
        if self.ra is None or self.dec is None:
            raise AttributeError("Missing required 'cluster' attributes: (ra, dec)")
        required_attrs = (
            "pmra",
            "pmde",
            "plx",
            "e_pmra",
            "e_pmde",
            "e_plx",
            "radec_c",
            "pms_c",
            "plx_c",
            "N_cluster",
        )
        if mag_correct is True:
            required_attrs += ("mag",)
        missing = [attr for attr in required_attrs if getattr(self, attr, None) is None]
        if missing:
            raise AttributeError(
                f"Missing required 'cluster' attributes: {', '.join(missing)}"
            )

        if N_runs < 10:
            raise ValueError("Parameter 'N_runs' should be >= 10")

        if seed is None:
            seed = int(np.random.randint(0, 100_000))
        rng = np.random.default_rng(seed)

        from .modules import structure as st
        from .modules.fastmp import fastMP

        xv, yv = self.ra, self.dec
        xy_center = self.radec_c
        cent_str = "radec_c "
        # Convert (RA, DEC) to (lon, lat)
        if eq_to_gal is True:
            # Add center as last element
            xv_t = np.array(list(xv) + [xy_center[0]])
            yv_t = np.array(list(yv) + [xy_center[1]])
            # Convert
            xv_t, yv_t = st.radec2lonlat(xv_t, yv_t)
            # Extract center value
            xv, yv = xv_t[:-1], yv_t[:-1]
            xy_center = (xv_t[-1], yv_t[-1])
            cent_str = "lonlat_c"

        self._print("{}       : ({:.4f}, {:.4f})".format(cent_str, *xy_center), 1)
        self._print("pms_c          : ({:.3f}, {:.3f})".format(*self.pms_c), 1)
        self._print(f"plx_c          : {self.plx_c:.3f}", 1)
        self._print(f"fixed_centers  : {fixed_centers}", 1)
        self._print(f"N_cluster      : {self.N_cluster}", 1)
        self._print(f"N_resample     : {N_runs}", 1)
        self._print(f"Random seed    : {seed}", 1)

        # Generate input data array for fastMP
        X = np.array(
            [
                xv,
                yv,
                self.pmra,
                self.pmde,
                self.plx,
                self.e_pmra,
                self.e_pmde,
                self.e_plx,
            ]
        )
        out_mssg, probs = fastMP(
            rng,
            xy_center,
            self.pms_c,
            self.plx_c,
            self.N_cluster,
            fixed_centers,
            X,
            N_runs,
            self.mag if mag_correct is True else None,
        )

        self._print(out_mssg, 1)
        if self.probs is not None:
            warn("The existing values in the 'probs' attribute will be overwritten")
        self.probs = probs
        self.fastmp_seed = seed
        if mag_correct:
            self._print(
                "Probabilities stored in 'probs' attribute (magnitude corrected)", 1
            )
        else:
            self._print("Probabilities stored in 'probs' attribute", 1)

    def select_members(
        self, prob_min: float | None = None, N_prob_max: int | None = None
    ) -> Cluster:
        """Select members based on membership probabilities. This method returns a new
        :py:class:`Cluster <asteca.Cluster>` object that contains only the stars
        that meet the selection criteria, with its ``N_cluster`` attribute set to the
        number of selected stars. The original object (the observed field) is not
        modified.

        :param prob_min: Minimum probability threshold for membership selection. Stars
            with probabilities equal to or above this threshold will be selected as
            members. If neither ``prob_min`` nor ``N_prob_max`` is given,
            ``prob_min=0.5`` is used
        :type prob_min: float | None
        :param N_prob_max: Maximum number of members to select based on probability. The
            top ``N_prob_max`` stars with the highest probabilities will be selected as
            members (stars with ``nan`` probabilities are ranked last).
        :type N_prob_max: int | None

        :raises AttributeError: If the ``probs`` attribute is not defined
        :raises ValueError: Raised if:

            - both ``prob_min`` and ``N_prob_max`` are provided,
            - ``prob_min`` is not between 0 and 1,
            - no members are found with probability equal to or above ``prob_min``,
            - ``N_prob_max`` is not a positive integer, or is greater than the total
              number of stars

        :return: A new :py:class:`Cluster <asteca.Cluster>` object containing
            only the selected members
        :rtype: Cluster
        """
        if self.probs is None:
            raise AttributeError(
                "The 'probs' attribute is not defined in the 'cluster' object"
            )

        if prob_min is not None and N_prob_max is not None:
            raise ValueError(
                "Only one of 'prob_min' or 'N_prob_max' should be provided"
            )

        N_all = len(self.probs)

        # If only 'N_prob_max' is not None, use it
        if N_prob_max is not None:
            if isinstance(N_prob_max, bool) or not isinstance(
                N_prob_max, (int, np.integer)
            ):
                raise ValueError("'N_prob_max' must be a positive integer")
            if N_prob_max > N_all:
                raise ValueError(
                    f"'N_prob_max' ({N_prob_max}) cannot be greater than the total"
                    + f" number of stars ({N_all})"
                )
            if N_prob_max <= 0:
                raise ValueError("'N_prob_max' must be a positive integer")

            # Sort probabilities and select top N_prob_max ('nan' values ranked last)
            probs = np.where(np.isnan(self.probs), -np.inf, self.probs)
            sorted_indices = np.argsort(probs)[::-1]
            msk = np.zeros_like(self.probs, dtype=bool)
            msk[sorted_indices[:N_prob_max]] = True
            self._print(f"\nTop {N_prob_max} members selected based on probability")
        else:
            # If both are None, or only 'prob_min' is provided, use 'prob_min'
            if prob_min is None:
                prob_min = 0.5
            if not (0.0 <= prob_min <= 1.0):
                raise ValueError("'prob_min' should be between 0 and 1")
            msk = self.probs >= prob_min
            if not msk.any():
                raise ValueError(f"No members found with probability >= {prob_min}")
            self._print(f"\nMembers selected with probability >= {prob_min}")

        new_cluster = Cluster(verbose=0)

        # Apply msk to a copy of the attributes of this object. The indexes of the
        # members found by get_nmembers() refer to the stars of this object only
        for attr, arr in vars(self).items():
            if attr == "ripley_idx_selected":
                continue
            # Only apply mask to array attributes with the same length as N_stars
            if isinstance(arr, np.ndarray) and len(arr) == self.N_stars:
                setattr(new_cluster, attr, arr[msk])
            else:
                setattr(new_cluster, attr, arr)

        new_cluster.N_stars = int(msk.sum())
        new_cluster.N_cluster = new_cluster.N_stars
        # Count the non-finite values in the photometry of the selected stars only (the
        # value copied above is that of the full field)
        new_cluster.N_nan_phot = new_cluster._count_nan_phot()
        self._print("New Cluster object created", 1)
        self._print(f"N_cluster      : {new_cluster.N_cluster} (kept)", 1)
        self._print(f"Field stars    : {N_all - new_cluster.N_cluster} (removed)", 1)

        return new_cluster

    def to_csv(self, filename: str) -> None:
        """Save cluster data to a CSV file

        :param filename: Name of the CSV file to save the cluster data
        :type filename: str
        """
        # Imported here so that 'import asteca' does not load pandas
        import pandas as pd

        data_dict = {}
        # String column, not rounded
        if self.star_id is not None:
            data_dict["star_id"] = self.star_id
        for attr in [
            "ra",
            "dec",
            "mag",
            "e_mag",
            "color",
            "e_color",
            "color2",
            "e_color2",
            "plx",
            "e_plx",
            "pmra",
            "e_pmra",
            "pmde",
            "e_pmde",
            "Rad_v",
            "e_Rad_v",
            "probs",
        ]:
            # The radial velocities are only defined if the data was loaded from the
            # UCC members file
            arr = getattr(self, attr, None)
            if arr is not None:
                data_dict[attr] = np.round(arr, 5)

        df = pd.DataFrame(data_dict)
        df.to_csv(filename, index_label="index")
        self._print(f"\nCluster data saved to '{filename}'", 1)
