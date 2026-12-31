import warnings
from collections.abc import Sequence

import numpy as np
from scipy.spatial import KDTree

from .. import HAS_NUMBA as _HAS_NUMBA
from .. import njit
from ..warn import warn


def turn_off_points(
    isoch_tracks: list[np.ndarray],
    max_masses: list[float],
    color_idx: int,
    color_rise: float = 0.3,
) -> dict:
    """Turn-off points of the isochrones of the sampled synthetic clusters, used to
    define the BSS region.

    Each isochrone is cut at the maximum mass of its synthetic cluster and its points
    are ordered by initial mass. Starting from the lowest mass, the main sequence
    gets bluer with increasing mass until the turn-off, after which the color
    increases (subgiant and giant branches). The turn-off point is the bluest point
    before the color increases by more than ``color_rise``. If it never does (young
    isochrones), it is the bluest point of the whole isochrone.

    :param isoch_tracks: Magnitude, color and initial mass of each isochrone, arrays
        of shape ``(3, N_points)``
    :type isoch_tracks: list[np.ndarray]
    :param max_masses: Maximum initial mass of each synthetic cluster
    :type max_masses: list[float]
    :param color_idx: Index of the color used, stored in the returned dictionary
    :type color_idx: int
    :param color_rise: Color increase (mag) along the isochrone, after its bluest
        point, that marks the turn-off point (avoids stopping at small wiggles of the
        main sequence, such as the knee of the overshooting hook)
    :type color_rise: float

    :return: Dictionary with the keys ``color_idx, to_col, to_mag, manual``
        (``manual=False``). The turn-off point is ``(nan, nan)`` for an isochrone
        with no finite points below the maximum mass
    :rtype: dict
    """
    turn_off = {"color_idx": color_idx, "to_col": [], "to_mag": [], "manual": False}
    for track, max_mass in zip(isoch_tracks, max_masses):
        # Isochrone up to the maximum mass of the synthetic cluster, with finite
        # photometry, ordered by initial mass
        msk = (track[2] < max_mass) & np.isfinite(track[0]) & np.isfinite(track[1])
        mag, col, mass = track[:, msk]
        order = np.argsort(mass, kind="stable")
        mag, col = mag[order], col[order]

        to_col, to_mag = np.nan, np.nan
        if col.size > 0:
            # First point redder than the bluest previous point by more than
            # 'color_rise'
            rise = np.flatnonzero(col > np.minimum.accumulate(col) + color_rise)
            end = rise[0] if rise.size else col.size
            i_to = int(np.argmin(col[:end]))
            to_col, to_mag = float(col[i_to]), float(mag[i_to])

        turn_off["to_col"].append(to_col)
        turn_off["to_mag"].append(to_mag)

    return turn_off


def turn_off_points_from_user(
    rng: np.random.Generator,
    turn_off: Sequence[float],
    N_points: int,
    color_idx: int,
) -> dict:
    """Turn-off points sampled from a normal distribution around a turn-off point
    given by the user, used to define the BSS region instead of the points estimated
    by :py:func:`turn_off_points`

    :param rng: Random number generator
    :type rng: np.random.Generator
    :param turn_off: Turn-off point and its STDDEVs, ``(color, magnitude,
        stddev_color, stddev_magnitude)``
    :type turn_off: Sequence[float]
    :param N_points: Number of points to sample (one per synthetic cluster)
    :type N_points: int
    :param color_idx: Index of the color used, stored in the returned dictionary
    :type color_idx: int

    :return: Dictionary with the keys ``color_idx, to_col, to_mag, manual``
        (``manual=True``)
    :rtype: dict
    """
    col, mag, col_std, mag_std = turn_off
    return {
        "color_idx": color_idx,
        "to_col": list(rng.normal(col, col_std, N_points)),
        "to_mag": list(rng.normal(mag, mag_std, N_points)),
        "manual": True,
    }


def per_star_properties(
    cluster_mag: np.ndarray,
    cluster_e_mag: np.ndarray,
    cluster_colors: list,
    cluster_e_colors: list,
    m_ini_idx: int,
    synthcls: list[np.ndarray],
    turn_off_points: dict,
    isochs_young: tuple[np.ndarray, np.ndarray, int] | None,
    models: list[dict[str, float]],
    ext_law: str,
    ext_coefs: np.ndarray,
    dr_frac: np.ndarray,
) -> tuple[dict, np.ndarray, np.ndarray, np.ndarray]:
    """Per-star masses and probabilities of the observed stars, used by
    :py:meth:`asteca.Synthetic.derive_properties`

    :param cluster_mag: Magnitudes of the observed stars
    :type cluster_mag: np.ndarray
    :param cluster_e_mag: Magnitude uncertainties of the observed stars
    :type cluster_e_mag: np.ndarray
    :param cluster_colors: Colors of the observed stars, ``[color, color2]``
    :type cluster_colors: list
    :param cluster_e_colors: Color uncertainties of the observed stars
    :type cluster_e_colors: list
    :param m_ini_idx: Index of the initial mass in the synthetic clusters
    :type m_ini_idx: int
    :param synthcls: Synthetic clusters of the sampled models
    :type synthcls: list[np.ndarray]
    :param turn_off_points: Turn-off points of the synthetic clusters, see
        :py:func:`turn_off_points` and :py:func:`turn_off_points_from_user`
    :type turn_off_points: dict
    :param isochs_young: Metallicities, isochrones with ``log(age)<=7``, and index of
        their initial mass (see :py:func:`bss_masses`), or ``None``
    :type isochs_young: tuple[np.ndarray, np.ndarray, int] | None
    :param models: Parameters of each synthetic cluster in ``synthcls``
    :type models: list[dict[str, float]]
    :param ext_law: Extinction law
    :type ext_law: str
    :param ext_coefs: Extinction coefficients
    :type ext_coefs: np.ndarray
    :param dr_frac: Fractions of the differential reddening, used for the BSS
        masses (see :py:func:`bss_masses`)
    :type dr_frac: np.ndarray

    :return: Dictionary of per-star arrays, the masks of the observed stars
        classified as binary systems (matched to a binary system and outside of its
        BSS region) and as BSSs (in its BSS region) by each synthetic cluster, both
        with shape ``(N_models, N_stars)``, and the mask of the stars with valid
        photometry
    :rtype: tuple[dict, np.ndarray, np.ndarray, np.ndarray]
    """
    # Stellar masses
    m1_med, m1_std, m2_med, m2_std, nan_msk, m2_obs = stellar_masses(
        cluster_mag,
        cluster_e_mag,
        cluster_colors,
        cluster_e_colors,
        m_ini_idx,
        synthcls,
    )

    # Classify each star in each synthetic cluster: a BSS if it is in the BSS
    # region of that synthetic cluster, otherwise a binary system if its closest
    # synthetic star is a binary system, otherwise a single system. The synthetic
    # clusters contain no BSSs, so the match of a star in the BSS region says
    # nothing about its nature. Shapes: (N_models, N_stars)
    in_bss = bss_regions(cluster_mag, cluster_colors, turn_off_points)
    is_binar = np.isfinite(m2_obs) & ~in_bss
    # The probabilities are the fractions of the synthetic clusters in which the
    # star is assigned to each class, so they add up to 1
    bss_probs = in_bss.mean(axis=0)
    binar_probs = is_binar.mean(axis=0)
    single_probs = 1.0 - binar_probs - bss_probs

    N_cluster = len(cluster_mag)
    bss_mass_median, bss_mass_stddev = (
        np.full(N_cluster, np.nan),
        np.full(N_cluster, np.nan),
    )
    if isochs_young is not None:
        bss_mass_median, bss_mass_stddev = bss_masses(
            cluster_mag,
            cluster_colors[0],
            models,
            ext_law,
            ext_coefs,
            *isochs_young,
            dr_frac,
        )
    else:
        warn(
            "The isochrones loaded contain none with log(age)<=7, BSSs masses can not "
            + "be estimated. Use 'isochs_young_path' to provide them"
        )

    data = {
        "mass_single": m1_med,
        "mass_single_std": m1_std,
        "mass_binar": m2_med,
        "mass_binar_std": m2_std,
        "mass_bss": bss_mass_median,
        "mass_bss_std": bss_mass_stddev,
        "single_prob": single_probs,
        "binar_prob": binar_probs,
        "bss_prob": bss_probs,
    }

    # Assign all nans to stars with a photometric nan in any dimension
    for value in data.values():
        value[nan_msk] = np.nan

    return data, is_binar, in_bss, ~nan_msk


def stellar_masses(
    cluster_mag: np.ndarray,
    cluster_e_mag: np.ndarray,
    cluster_colors: list,
    cluster_e_colors: list,
    m_ini_idx: int,
    sampled_synthcls: list,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Assign primary and secondary synthetic masses to each observed star,
    for each sampled synthetic model.

    Photometric dimensions are normalized by representative observational
    uncertainties before performing the nearest-neighbour search.

    :param cluster_mag: Observed magnitude.
    :type cluster_mag: np.ndarray
    :param cluster_e_mag: Magnitude uncertainties.
    :type cluster_e_mag: np.ndarray
    :param cluster_colors: Observed colors.
    :type cluster_colors: list
    :param cluster_e_colors: Color uncertainties.
    :type cluster_e_colors: list
    :param m_ini_idx: Index of the initial mass column.
    :type m_ini_idx: int
    :param sampled_synthcls: Sampled synthetic cluster data.
    :type sampled_synthcls: list

    :return: Primary and secondary mass values (median + stddev), the mask of the
        stars with invalid (``nan``) photometry, and secondary masses assigned across
        all sampled models.
    :rtype: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]
    """

    # Extract observed photometry
    cl_colors = [cluster_colors[0]]
    cl_e_colors = [cluster_e_colors[0]]
    if cluster_colors[1] is not None:
        cl_colors.append(cluster_colors[1])
        cl_e_colors.append(cluster_e_colors[1])

    obs_phot = np.array([cluster_mag, *cl_colors])
    obs_e_phot = np.array([cluster_e_mag, *cl_e_colors])

    # Identify stars with invalid photometry (as in Synthetic.calibrate(); the
    # per-star uncertainties are not used to match the stars, only their median below)
    valid_msk = np.all(np.isfinite(obs_phot), axis=0)

    # Representative uncertainty for each photometric dimension, from the valid
    # uncertainties of the stars with valid photometry. Use the median to avoid a few
    # poorly measured stars dominating.
    e_ok = valid_msk & np.isfinite(obs_e_phot) & (obs_e_phot > 0.0)
    phot_scales = np.nanmedian(np.where(e_ok, obs_e_phot, np.nan), axis=1)
    # Protect against pathological cases.
    phot_scales[~np.isfinite(phot_scales) | (phot_scales <= 0.0)] = 1.0
    # Normalize observed photometry
    obs_phot = obs_phot / phot_scales[:, None]

    # Only query stars with valid photometry
    obs_phot_valid = obs_phot[:, valid_msk].T
    obs_cmd = None
    if _HAS_NUMBA and m_ini_idx == 2 and np.isfinite(obs_phot_valid).all():
        obs_cmd = np.ascontiguousarray(obs_phot_valid.T, dtype=float)

    # Assign primary and secondary masses for each sampled model
    m12_obs = []
    for isoch in sampled_synthcls:
        # Synthetic photometry
        isoch_phot = isoch[:m_ini_idx] / phot_scales[:, None]

        # Find photometrically closest synthetic stars
        if obs_cmd is not None and np.isfinite(isoch_phot).all():
            close_stars_idxs = closest_isoch_point(
                *obs_cmd, *isoch_phot, kdtree_ties=True
            )
        else:
            tree = KDTree(isoch_phot.T)
            _, close_stars_idxs = tree.query(obs_phot_valid, k=1)

        # Primary and secondary masses
        masses = isoch[m_ini_idx:, close_stars_idxs]

        # Restore the full observed-star array
        masses_full = np.full(
            (masses.shape[0], obs_phot.shape[1]),
            np.nan,
        )
        masses_full[:, valid_msk] = masses

        m12_obs.append(masses_full)

    # Shape:
    # (N_sampled_models, 2, N_observed_stars)
    m12_obs = np.asarray(m12_obs)

    # Extract primary and secondary masses
    m1_obs = m12_obs[:, 0, :]
    m2_obs = m12_obs[:, 1, :]

    # Primary mass values
    m1_med = np.median(m1_obs, axis=0)
    m1_std = np.std(m1_obs, axis=0)

    # Secondary mass values
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m2_med = np.nanmedian(m2_obs, axis=0)
        m2_std = np.nanstd(m2_obs, axis=0)

    # Secondary mass cannot exceed primary mass
    m2_med = np.minimum(m1_med, m2_med)

    # m2_obs is used to compute the binary probability per observed star
    return m1_med, m1_std, m2_med, m2_std, ~valid_msk, m2_obs


def bss_regions(
    cluster_mag: np.ndarray,
    cluster_colors: list[np.ndarray | None],
    turn_off_points: dict,
    col_offset: float = -0.05,
    percentile: float = 5,
    dmag_init: float = 0.25,
    dmag_step: float = 0.05,
    min_stars: int = 5,
) -> np.ndarray:
    """Identify the observed stars located in the blue straggler star (BSS) region
    of each sampled model, defined by its turn-off point.

    For each turn-off point ``(to_col, to_mag)``, the BSS region contains the stars
    bluer than ``to_col + col_offset`` and brighter than ``to_mag``. The color shift
    detaches the region from the isochrone. The color limit is capped at the
    ``percentile`` of the observed colors around ``to_mag``, so that the region never
    extends into the observed main sequence. If the turn-off points were given by the
    user (``turn_off_points["manual"]``), they are used as given: no color shift and
    no cap are applied.

    :param cluster_mag: Observed cluster magnitudes.
    :type cluster_mag: np.ndarray
    :param cluster_colors: Observed cluster colors.
    :type cluster_colors: list[np.ndarray | None]
    :param turn_off_points: Turn-off points of the sampled models, see
        :py:func:`turn_off_points` and :py:func:`turn_off_points_from_user`
    :type turn_off_points: dict
    :param col_offset: Offset applied to the turn-off color to detach the BSS region
        from the isochrone
    :type col_offset: float
    :param percentile: Percentile used to estimate the turn-off color from observed
        stars.
    :type percentile: float
    :param dmag_init: Initial half-width of the magnitude interval around the
        detected turn-off magnitude.
    :type dmag_init: float
    :param dmag_step: Increment applied to the magnitude interval half-width.
    :type dmag_step: float
    :param min_stars: Minimum number of stars required in the magnitude interval.
    :type min_stars: int

    :return: Boolean array with shape ``(N_models, N_stars)``, ``True`` for the stars
        in the BSS region of each model. Models with no turn-off point have no BSS
        region
    :rtype: np.ndarray
    """
    to_col = np.array(turn_off_points["to_col"])
    to_mag = np.array(turn_off_points["to_mag"])
    manual = turn_off_points.get("manual", False)
    cl_color = cluster_colors[turn_off_points["color_idx"]]

    in_bss = np.zeros((len(to_col), len(cluster_mag)), dtype=bool)

    # The magnitude range below can not contain more stars than those with a valid
    # magnitude. Cap the required number to avoid an infinite loop
    min_stars = min(min_stars, int(np.isfinite(cluster_mag).sum()))
    if min_stars == 0:
        # No stars with valid magnitudes, no BSS can be identified
        return in_bss

    for k, (to_c, to_m) in enumerate(zip(to_col, to_mag)):
        # No turn-off point for this model (see turn_off_points()): no BSS region.
        # A nan magnitude would also keep the loop below from ever finding stars
        if not (np.isfinite(to_c) and np.isfinite(to_m)):
            continue
        if manual:
            col_lim = to_c
        else:
            # Define a magnitude range around the identified turn-off magnitude.
            # Iteratively increase the magnitude range until at least `min_stars` are
            # found within it.
            dmag = dmag_init
            while True:
                mag_range = (cluster_mag > (to_m - dmag)) & (
                    cluster_mag < (to_m + dmag)
                )
                if mag_range.sum() >= min_stars:
                    break
                dmag += dmag_step

            # This approach is more robust to incorrect parameter values assigned to
            # the observed cluster
            to_col_cl = np.nanpercentile(cl_color[mag_range], percentile)
            col_lim = min(to_col_cl, to_c + col_offset)

        # Stars in the BSS region (False for nan photometry)
        in_bss[k] = (cl_color < col_lim) & (cluster_mag < to_m)

    return in_bss


def bss_masses(
    cluster_mag: np.ndarray,
    cluster_color: np.ndarray,
    models: list[dict[str, float]],
    ext_law: str,
    ext_coefs: np.ndarray,
    mets_young: np.ndarray,
    isochs_young: np.ndarray,
    mass_idx: int,
    dr_frac: np.ndarray,
    min_real_dr: int = 100,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Identify the masses of blue straggler stars (BSS) by finding the closest
    point on every young isochrone/model realization.

    Each realization is a young isochrone moved to the ``dm, Rv`` of a model and to
    the absorption ``Av + f_k * DR``, where ``f_k`` is the k-th fraction in
    ``dr_frac``. The extinction of each BSS is unknown, so this marginalizes over the
    differential reddening model: the STDDEV of the masses includes its spread. The
    models are assigned one isochrone each: the one with the metallicity closest to
    that of the model, cycling through the ages (or the models are cycled, if there
    are fewer models than ages). This gives the same masses as combining all the
    models with all the ages, at a fraction of the cost: the scatter depends on the
    number of models. With ``DR > 0`` there are at least ``min_real_dr``
    realizations.

    :param cluster_mag: Photometric magnitudes of the stars in the cluster.
    :type cluster_mag: np.ndarray
    :param cluster_color: Photometric colors of the stars in the cluster.
    :type cluster_color: np.ndarray
    :param models: Parameters of each sampled model, in random order.
    :type models: list[dict[str, float]]
    :param ext_law: Extinction law.
    :type ext_law: str
    :param ext_coefs: List of extinction coefficients.
    :type ext_coefs: np.ndarray
    :param mets_young: Metallicities of the young isochrones, in the same units as
        the ``met`` values in ``models``
    :type mets_young: np.ndarray
    :param isochs_young: Isochrones with ``log(age)<=7``, shape ``(Nm, Na, Nd, Ni)``:
        number of metallicities, number of ages, data dimensions (magnitude and first
        color in the first two), number of points
    :type isochs_young: np.ndarray
    :param mass_idx: Index of the initial mass in the data dimensions
    :type mass_idx: int
    :param dr_frac: Fractions ``f`` (in ``[0, 1]``) of the differential reddening,
        drawn from the ``DR_distribution`` model, one per realization (cycled if
        there are fewer)
    :type dr_frac: np.ndarray
    :param min_real_dr: Minimum number of realizations if any model has ``DR > 0``
        (e.g.: fixed parameters, a single model), so that enough fractions of the
        differential reddening are used
    :type min_real_dr: int

    :return: Median and STDDEVS of BSS mass estimated for each observed star.
    :rtype: tuple[np.ndarray, np.ndarray]
    """
    from . import generate as gen

    # Index of the metallicity closest to that of each model
    mets = np.array([model["met"] for model in models])
    met_idx = np.abs(mets_young - mets[:, None]).argmin(axis=1)
    N_models, N_ages = len(models), isochs_young.shape[1]

    n_stars = cluster_mag.size
    valid = np.isfinite(cluster_mag) & np.isfinite(cluster_color)
    star_mag = np.ascontiguousarray(cluster_mag[valid], dtype=float)
    star_color = np.ascontiguousarray(cluster_color[valid], dtype=float)

    # One column per isochrone/model realization, valid stars only.
    masses = []

    N_real = max(N_models, N_ages)
    if any(model["DR"] > 0 for model in models):
        N_real = max(N_real, min_real_dr)

    for i in range(N_real):
        model = models[i % N_models]
        isoch = isochs_young[met_idx[i % N_models], i % N_ages]
        # Move theoretical isochrone.
        isoch_moved = gen.apply_distance(
            # The list of indexes makes a copy, not overwritten in apply_distance()
            isoch[[0, 1, mass_idx]],
            model["dm"],
        )
        # Only the magnitude and first color are present in the
        # (magnitude, color, initial mass) array: drop the coefficients of
        # a second color, which would otherwise be applied to the mass row
        # A single absorption per realization (DR=0 in apply_extinction), so that
        # the isochrone is shifted, not scattered
        isoch = gen.apply_extinction(
            ext_law,
            ext_coefs[:2],
            np.array([]),
            model["Av"] + dr_frac[i % dr_frac.size] * model["DR"],
            0.0,
            model["Rv"],
            isoch_moved,
        )

        isoch_mag = np.asarray(isoch[0], dtype=float)
        isoch_color = np.asarray(isoch[1], dtype=float)
        isoch_mass = np.asarray(isoch[2])

        # Closest point on THIS isochrone for each star
        closest_idx = closest_isoch_point(star_mag, star_color, isoch_mag, isoch_color)
        masses.append(isoch_mass[closest_idx])

    # (N_valid_stars, N_realizations)
    mass_table = np.column_stack(masses)

    bss_mass_median = np.full(n_stars, np.nan)
    bss_mass_stddev = np.full(n_stars, np.nan)
    if np.isfinite(mass_table).all():
        # Fast path (the usual case): no NaN masses. Same results as the
        # nan-aware functions below, ~3x faster
        bss_mass_median[valid] = np.median(mass_table, axis=1)
        if mass_table.shape[1] > 1:
            bss_mass_stddev[valid] = np.std(mass_table, axis=1)
        return bss_mass_median, bss_mass_stddev

    # Extract medians and STDDEVs
    n_valid = np.sum(np.isfinite(mass_table), axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(mass_table, axis=1)
        std = np.nanstd(mass_table, axis=1)
    # 0 valid masses: median = NaN, stddev = NaN
    # 1 valid mass: median = that mass, stddev = NaN
    # ≥2 valid masses: median and stddev are calculated normally.
    med[n_valid == 0] = np.nan
    std[n_valid < 2] = np.nan
    bss_mass_median[valid] = med
    bss_mass_stddev[valid] = std

    return bss_mass_median, bss_mass_stddev


def closest_isoch_point(
    star_mag: np.ndarray,
    star_color: np.ndarray,
    isoch_mag: np.ndarray,
    isoch_color: np.ndarray,
    *,
    kdtree_ties: bool = False,
) -> np.ndarray:
    """Index of the closest isochrone point (Euclidean distance in the
    magnitude-color plane) for each star.

    Equivalent to ``np.argmin(d2, axis=1)`` with ``d2`` the full
    ``(N_stars, N_points)`` matrix of squared distances, without building it. With
    numba installed the isochrone is sorted by magnitude and, for each star, the scan
    moves outwards from the star's magnitude and stops once the magnitude difference
    alone exceeds the best distance found (ties resolved to the lowest index, as
    ``np.argmin``). Otherwise a KD-tree is used.

    :param star_mag: Magnitudes of the stars (all finite).
    :type star_mag: np.ndarray
    :param star_color: Colors of the stars (all finite).
    :type star_color: np.ndarray
    :param isoch_mag: Magnitudes of the isochrone points.
    :type isoch_mag: np.ndarray
    :param isoch_color: Colors of the isochrone points.
    :type isoch_color: np.ndarray
    :param kdtree_ties: Use the KD-tree if any nearest points are tied, to
        preserve the original mass assignments in ``stellar_masses``.
    :type kdtree_ties: bool

    :return: Index of the closest isochrone point for each star.
    :rtype: np.ndarray
    """
    if _HAS_NUMBA:
        order = np.argsort(isoch_mag, kind="stable")
        idx, tied = _closest_isoch_point_nb(
            star_mag,
            star_color,
            np.ascontiguousarray(isoch_mag[order]),
            np.ascontiguousarray(isoch_color[order]),
            order.astype(np.int64),
        )
        if not (kdtree_ties and tied):
            return idx

    tree = KDTree(np.column_stack((isoch_mag, isoch_color)))
    _, idx = tree.query(np.column_stack((star_mag, star_color)))
    return np.asarray(idx)


if _HAS_NUMBA:

    @njit(cache=True)
    def _closest_isoch_point_nb(star_mag, star_color, iso_mag_s, iso_col_s, iso_idx_s):
        """Pruned nearest-point search. ``iso_mag_s`` is sorted in increasing
        order and ``iso_idx_s`` holds the original index of each sorted point.
        Return the lowest index at the minimum squared distance for each star
        and whether any star has multiple nearest points."""
        n = star_mag.size
        Ni = iso_mag_s.size
        out = np.empty(n, np.int64)
        any_tie = False
        for i in range(n):
            m = star_mag[i]
            c = star_color[i]
            j = np.searchsorted(iso_mag_s, m)
            best = np.inf
            b = Ni
            tied = False
            # Brighter-to-fainter half: |m - mag| grows with k
            k = j
            while k < Ni:
                dm2 = (m - iso_mag_s[k]) ** 2
                if dm2 > best:
                    break
                d2 = dm2 + (c - iso_col_s[k]) ** 2
                if d2 < best:
                    best = d2
                    b = iso_idx_s[k]
                    tied = False
                elif d2 == best:
                    b = min(b, iso_idx_s[k])
                    tied = True
                k += 1
            # Other half: |m - mag| grows as k decreases
            k = j - 1
            while k >= 0:
                dm2 = (m - iso_mag_s[k]) ** 2
                if dm2 > best:
                    break
                d2 = dm2 + (c - iso_col_s[k]) ** 2
                if d2 < best:
                    best = d2
                    b = iso_idx_s[k]
                    tied = False
                elif d2 == best:
                    b = min(b, iso_idx_s[k])
                    tied = True
                k -= 1
            any_tie |= tied
            # All-NaN isochrone: fall back to index 0 (as np.argmin would)
            out[i] = b if b < Ni else 0
        return out, any_tie
