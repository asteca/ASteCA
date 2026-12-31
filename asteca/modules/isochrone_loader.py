import os

import numpy as np

from .warn import warn

# IMPORTANT: this dictionary contains fixed data required to read isochrones from
# each of the models. If this ever changes, this function will no longer work
#
# col_names: default column names for the initial mass, metallicity, and age
# comment_char: character used to indicate comments in the isochrone files
# idx_col_line: index of the line that contains the column names
# myr_to_log10: flag to indicate whether to convert Myr to log10
#
PHOT_SYSTS_DATA = {
    "PARSEC": {
        "col_names": {
            "eep_col": None,
            "mass_col": "Mini",
            "met_col": "Zini",
            "age_col": "logAge",
        },
        "comment_char": "#",
        "idx_col_line": -1,
        "parsec_stages_col": "label",  # column name for stages
        "max_mag": 50.0,  # The new files (July 2026) contain bad '999.999' values
    },
    "MIST": {
        "col_names": {
            "eep_col": "EEP",
            "mass_col": "initial_mass",
            "met_col": "Zinit",
            "age_col": "log10_isochrone_age_yr",
        },
        "comment_char": "#",
        "idx_col_line": -1,
    },
    "BASTI": {
        "col_names": {
            "eep_col": None,
            "mass_col": "M/Mo(ini)",
            "met_col": "Z =",
            "age_col": "Age (Myr) =",
        },
        "comment_char": "#",
        "idx_col_line": -2,
        "myr_to_log10": True,
    },
}

# Number of interpolation points per isochrone, for the isochrones with no EEPs
# (PARSEC, BASTI). Isochrones with EEPs (MIST) use one point per EEP instead
N_INTERP = 2000

# Steps in log(age) larger than this value in the isochrones grid trigger a warning
MAX_LOGA_STEP = 0.25


def load(
    model: str,
    isochs_path: str,
    magnitude: str,
    color: tuple,
    color2: tuple | None,
    column_names: dict | None,
    parsec_rm_stages: float,
) -> tuple[np.ndarray, list, dict, int]:
    """Load the theoretical isochrones and return processed data.

    :param model: The model must be one of the supported isochrone services (uppercase).
    :type model: str
    :param isochs_path: Path to the isochrone files.
    :type isochs_path: str
    :param magnitude: Magnitude filter to load.
    :type magnitude: str
    :param color: Tuple with the two filters to generate the first color.
    :type color: tuple
    :param color2: Tuple with the two filters to generate the second color,
        defaults to None
    :type color2: tuple | None
    :param column_names: Dictionary with the column names for the isochrones,
        defaults to None
    :type column_names: dict | None
    :param parsec_rm_stages: All stages with values equal or larger than this value
        will be removed from the PARSEC models
    :type parsec_rm_stages: float

    :return: Array of isochrones, individual filters for each color defined,
        dictionary with metallicities and ages, and number of files read.
    :rtype: tuple[np.ndarray, list, dict, int]
    """
    all_filters, eep_col, mass_col, met_col, age_col = get_columns(
        column_names, model, magnitude, color, color2
    )

    f_paths = extract_paths(isochs_path)

    # isochrones.shape = (N_photsyst, N_z, N_a, N_interp, N_cols)
    # met_age_arr.shape = (N_photsyst, N_z*N_a, 2)
    met_age_vals, isoch_arrays, systs = read(
        model,
        parsec_rm_stages,
        f_paths,
        all_filters,
        eep_col,
        mass_col,
        met_col,
        age_col,
    )

    # Every (met, age) point must be present in all the photometric systems
    met_age_vals, isoch_arrays = keep_common_systs(met_age_vals, isoch_arrays, systs)

    # The (met, age) grid must be rectangular
    met_age_vals, isoch_arrays = keep_common_ages(met_age_vals, isoch_arrays)

    met_age_sorted, isochs_sorted = sort_by_met_age(met_age_vals, isoch_arrays)

    # Interpolate the isochrones based on either mass or EEP distribution
    isochrones = interp_isochrones(mass_col, eep_col, met_age_sorted, isochs_sorted)

    isochrones, met_age_arr = merge_ps_massini_check(mass_col, isochrones)

    # Create dictionary of mets and ages
    all_m, all_a = np.array(met_age_arr).T
    # Discard duplicate values
    all_m = np.array(list(dict.fromkeys(all_m))).astype(float)
    all_a = np.array(list(dict.fromkeys(all_a))).astype(float)
    met_age_dict = {"met": all_m, "loga": all_a}

    loga = met_age_dict["loga"]
    if len(loga) > 1:
        loga_steps = loga[1:] - loga[:-1]
        i_max = int(np.argmax(loga_steps))
        if loga_steps[i_max] > MAX_LOGA_STEP:
            warn(
                "The isochrones grid has very large steps in log(age) (largest: "
                + f"{loga_steps[i_max]:.3f}, between {loga[i_max]:.3f} and "
                + f"{loga[i_max + 1]:.3f}). This can impact the proper generation of "
                + "synthetic clusters. Consider using a smaller step."
            )

    # theor_tracks.shape = (N_z, N_a, N_cols, N_interp)
    theor_tracks, color_filters = reshape_isochrones(
        magnitude, color, color2, mass_col, isochrones
    )

    return theor_tracks, color_filters, met_age_dict, len(f_paths)


def z_to_feh(met: np.ndarray, z_solar: float) -> np.ndarray:
    """Convert metallicity values from z to [Fe/H], rounding them to the smallest
    number of decimals (at least 4) that keeps them all distinct

    :param met: Metallicity values (z) of the isochrones
    :type met: np.ndarray
    :param z_solar: Solar metallicity (z) of the isochrones
    :type z_solar: float

    :return: Metallicity values as [Fe/H]
    :rtype: np.ndarray
    """
    feh = np.log10(met / z_solar)
    N_old = len(feh)
    round_n = 4
    while True:
        feh_r = np.round(feh, round_n)
        # If no duplicated values exist after rounding
        if len(set(feh_r)) == N_old:
            return feh_r
        round_n += 1


def get_columns(
    column_names: dict | None,
    model: str,
    magnitude: str,
    color: tuple,
    color2: tuple | None,
) -> tuple[list, str | None, str, str, str]:
    """Get the column names for the isochrones.

    :param column_names: Dictionary with the column names for the isochrones,
        defaults to None
    :type column_names: dict | None
    :param model: Isochrone model name.
    :type model: str
    :param magnitude: Magnitude filter to load.
    :type magnitude: str
    :param color: Tuple with the two filters to generate the first color.
    :type color: tuple
    :param color2: Tuple with the two filters to generate the second color,
        defaults to None
    :type color2: tuple | None

    :return: List of filters plus EEP, mass, metallicity, and age column names.
    :rtype: tuple[list, str | None, str, str, str]
    """
    if column_names is None:
        eep_col = PHOT_SYSTS_DATA[model]["col_names"]["eep_col"]
        mass_col = PHOT_SYSTS_DATA[model]["col_names"]["mass_col"]
        met_col = PHOT_SYSTS_DATA[model]["col_names"]["met_col"]
        age_col = PHOT_SYSTS_DATA[model]["col_names"]["age_col"]
    else:
        eep_col = column_names["eep_col"]
        mass_col = column_names["mass_col"]
        met_col = column_names["met_col"]
        age_col = column_names["age_col"]

    # Select columns to keep
    all_filters = [magnitude] + list(color)
    if color2 is not None:
        all_filters += list(color2)

    return all_filters, eep_col, mass_col, met_col, age_col


def extract_paths(isochs_path: str) -> list:
    """Extract isochrone files from `isochs_path`.

    :param isochs_path: Path to the isochrone files.
    :type isochs_path: str

    :raises FileNotFoundError: If no files are found in the isochrones path.

    :return: List of isochrone file paths.
    :rtype: list
    """
    # Check if path is to file or folder
    if os.path.isfile(isochs_path):
        f_paths = [isochs_path]
    else:
        f_paths = []
        # Iterate over files in directory, sorted so that the reading order does not
        # depend on the file system
        for path, folders, files in os.walk(isochs_path):
            # Skip hidden folders (and everything below them). Modifying 'folders' in
            # place stops os.walk from descending into them
            folders[:] = sorted(d for d in folders if not d.startswith("."))
            for filename in sorted(files):
                # Skip hidden files
                if not filename.startswith("."):
                    f_paths.append(os.path.join(path, filename))

        if len(f_paths) == 0:
            raise FileNotFoundError(
                f"No files found in isochrones path '{isochs_path}'"
            )

    return f_paths


def read(
    model: str,
    parsec_rm_stages: float,
    f_paths: list,
    all_filters: list,
    eep_col: str | None,
    mass_col: str,
    met_col: str,
    age_col: str,
) -> tuple[list[str], list[np.ndarray], list[tuple]]:
    """Read isochrone files and store them as numpy arrays along with its associated
    metallicity and age values, and the photometric system they belong to.

    Files that contain none of the requested filters are skipped (with a warning), so
    that a folder can also hold other photometric systems.

    :param model: Isochrone model name.
    :type model: str
    :param parsec_rm_stages: Remove stages from PARSEC models.
    :type parsec_rm_stages: float
    :param f_paths: List of isochrone file paths.
    :type f_paths: list
    :param all_filters: List of photometric magnitude  + color(s)
    :type all_filters: list
    :param eep_col: Column name for EEP
    :type eep_col: str | None
    :param mass_col: Column name for initial mass
    :type mass_col: str
    :param met_col: Metallicity column name.
    :type met_col: str
    :param age_col: Age column name.
    :type age_col: str

    :raises ValueError: If a requested filter is not present in any file.

    :return: First list contains the met and age values (as strings), second list
     contains the associated isochrones as numpy arrays, third list contains the
     photometric system of each isochrone (the sorted tuple of its requested filters)
    :rtype: tuple[list[str], list[np.ndarray], list[tuple]]
    """

    # MIST isochrones require 'eep_col'
    cols_keep = all_filters + [mass_col]
    if eep_col is not None:
        cols_keep += [eep_col]

    met_age_vals, isoch_arrays, systs, skipped = [], [], [], []
    for file_path in f_paths:
        # Extract columns names and full header
        col_names, full_header = get_header(model, file_path)
        # Requested filters present in this file (photometric system)
        filters_ps = [_ for _ in all_filters if _ in col_names]
        if not filters_ps:
            skipped.append(file_path)
            continue
        syst = tuple(sorted(filters_ps))
        # Columns to keep for this photometric system
        cols_keep_ps = list(set(col_names) & set(cols_keep))

        # Only read the columns used below. np.loadtxt is much faster than
        # np.genfromtxt (C parser) and returns the same structured array
        cols_read = set(cols_keep_ps) | {met_col, age_col}
        if model == "PARSEC":
            cols_read.add(PHOT_SYSTS_DATA[model]["parsec_stages_col"])
        cols_idx = sorted(col_names.index(c) for c in cols_read if c in col_names)

        # Load file
        data = np.loadtxt(
            file_path,
            comments=PHOT_SYSTS_DATA[model]["comment_char"],
            usecols=cols_idx,
            dtype=[(col_names[i], float) for i in cols_idx],
            encoding="utf-8",
            ndmin=1,
        )

        if model == "PARSEC":
            # Get unique metallicity values
            unique_mets = np.unique(data[met_col])
            for met_val in unique_mets:
                # Filter by metallicity
                met_mask = data[met_col] == met_val
                met_data = data[met_mask]

                # Get unique age values within this metallicity
                unique_ages = np.unique(met_data[age_col])
                for age_val in unique_ages:
                    # Filter by age
                    age_mask = met_data[age_col] == age_val
                    df = met_data[age_mask]

                    # Remove bad values in the filters of this photometric system
                    mag_msk = np.logical_and.reduce(
                        [
                            df[_filter] < PHOT_SYSTS_DATA[model]["max_mag"]
                            for _filter in filters_ps
                        ]
                    )
                    df = df[mag_msk]

                    # Remove all stages equal or larger than this value
                    df = df[
                        df[PHOT_SYSTS_DATA[model]["parsec_stages_col"]]
                        < parsec_rm_stages
                    ]

                    # Extract met, age values
                    met = str(df[met_col][0])
                    age = str(df[age_col][0])

                    # Store data
                    met_age_vals.append([met, age])
                    isoch_arrays.append(df[cols_keep_ps])
                    systs.append(syst)

        elif model == "MIST":
            met = get_MIST_z_val(met_col, full_header)

            # Get unique age values
            unique_ages = np.unique(data[age_col])
            for age_val in unique_ages:
                # Filter by age
                age_mask = data[age_col] == age_val
                df = data[age_mask]

                age = str(df[age_col][0])

                # Store data
                met_age_vals.append([met, age])
                isoch_arrays.append(df[cols_keep_ps])
                systs.append(syst)

        elif model == "BASTI":
            met, age = get_BASTI_z_a_val(full_header, met_col, age_col)

            # Store data
            met_age_vals.append([met, age])
            isoch_arrays.append(data[cols_keep_ps])
            systs.append(syst)

    missing = [_ for _ in all_filters if not any(_ in syst for syst in systs)]
    if missing:
        raise ValueError(f"Filter(s) {missing} not found in any isochrone file")
    if skipped:
        warn(
            f"{len(skipped)} file(s) contain none of the filters {all_filters} and "
            + f"were skipped, e.g.: '{skipped[0]}'"
        )

    return met_age_vals, isoch_arrays, systs


def get_header(model: str, file_path: str) -> tuple[list, list]:
    """Iterate through each line in the file to get the header.
    Extract the column names from the header.

    :param model: Name of the isochrones model used
    :type model: str
    :param file_path: Path to the isochrone file.
    :type file_path: str

    :return: List of column names and full header.
    :rtype: tuple[list, list]
    """
    # Extract full header
    with open(file_path, mode="r") as f_iso:
        full_header = []
        for line in f_iso:
            if not line.startswith(PHOT_SYSTS_DATA[model]["comment_char"]):
                break
            full_header.append(line)

    # Extract column names
    column_line = full_header[PHOT_SYSTS_DATA[model]["idx_col_line"]]
    column_names = column_line.replace(
        PHOT_SYSTS_DATA[model]["comment_char"], ""
    ).split()

    return column_names, full_header


def get_MIST_z_val(met_col: str, full_header: list) -> str:
    """Extract metallicity value for MIST files.

    :param met_col: Metallicity column name.
    :type met_col: str
    :param full_header: Full header of the isochrone file.
    :type full_header: list

    :raises ValueError: If the metallicity cannot be read from the header.

    :return: Metallicity value.
    :rtype: str
    """
    met = None
    for i, line in enumerate(full_header):
        line = line.replace(PHOT_SYSTS_DATA["MIST"]["comment_char"], "")
        if met_col in line:
            # Identify lines that contain the metallicity column
            z_header_cols = line.split()
            # Assume the metallicity value is in the next line
            next_line = full_header[i + 1].replace(
                PHOT_SYSTS_DATA["MIST"]["comment_char"], ""
            )
            z_header_vals = next_line.split()
            # Extract metallicity value as string
            met_idx = z_header_cols.index(met_col)
            met = z_header_vals[met_idx]
            break

    if met is None:
        raise ValueError("Could not read header from MIST isochrone")

    return met


def get_BASTI_z_a_val(full_header: list, met_col: str, age_col: str) -> tuple[str, str]:
    """Extract metallicity and age values for BASTI files.

    :param full_header: Full header of the isochrone file.
    :type full_header: list
    :param met_col: Metallicity column name.
    :type met_col: str
    :param age_col: Age column name.
    :type age_col: str

    :raises ValueError: If the metallicity or age cannot be read from the header.

    :return: Metallicity and age values.
    :rtype: tuple[str, str]
    """
    met, age = None, None
    for line in full_header:
        line = line.replace(PHOT_SYSTS_DATA["BASTI"]["comment_char"], "").strip()
        if met_col in line:
            # Assume both values exist in the same line
            met = line.split(met_col)[1].split()[0]
            age = line.split(age_col)[1].split()[0]

            # Basti ages are expressed in Myr, convert to log10
            if PHOT_SYSTS_DATA["BASTI"]["myr_to_log10"]:
                age = np.log10(float(age) * 1e6)
                # Back to (rounded) string
                age = str(round(age, 5))
            break

    if met is None or age is None:
        raise ValueError("Could not read header from Basti isochrone")

    return met, age


def keep_common_systs(
    met_age_vals: list,
    isoch_arrays: list[np.ndarray],
    systs: list[tuple],
) -> tuple[list, list]:
    """Keep only the (met, age) points present in all the photometric systems.

    The photometric systems are merged for each (met, age) point, which requires every
    system to contain that point (e.g.: files downloaded with different grids).

    :param met_age_vals: List of metallicity and ages
    :type met_age_vals: list
    :param isoch_arrays: List of isochrones as numpy arrays
    :type isoch_arrays: list[np.ndarray]
    :param systs: Photometric system of each isochrone
    :type systs: list[tuple]

    :raises ValueError: If no (met, age) point is shared by all the photometric systems.

    :return: Lists of met and age values, and isochrones, for the common points.
    :rtype: tuple[list, list]
    """
    pairs_per_syst: dict[tuple, set] = {}
    for met_age, syst in zip(met_age_vals, systs):
        pairs_per_syst.setdefault(syst, set()).add(tuple(met_age))
    if len(pairs_per_syst) == 1:
        return met_age_vals, isoch_arrays

    common = set.intersection(*pairs_per_syst.values())
    if not common:
        raise ValueError(
            "No (metallicity, age) point is present in all the photometric systems "
            + "of the isochrones"
        )

    N_drop = len(set.union(*pairs_per_syst.values())) - len(common)
    if N_drop > 0:
        mets = [float(_) for _, _a in common]
        ages = [float(_) for _m, _ in common]
        warn(
            f"{N_drop} (metallicity, age) points were discarded because they are not "
            + "present in all the photometric systems. The grid was reduced to "
            + f"met=[{min(mets):g}, {max(mets):g}], "
            + f"log(age)=[{min(ages):.3f}, {max(ages):.3f}]"
        )

    keep = [i for i, met_age in enumerate(met_age_vals) if tuple(met_age) in common]
    return [met_age_vals[i] for i in keep], [isoch_arrays[i] for i in keep]


def keep_common_ages(
    met_age_vals: list,
    isoch_arrays: list[np.ndarray],
) -> tuple[list, list]:
    """Keep only the ages present in all the metallicities.

    The isochrones are stored in a (met, age) grid, which requires all the
    metallicities to share the same ages. Some services (e.g.: BaSTI) provide a
    different maximum age for each metallicity.

    :param met_age_vals: List of metallicity and ages
    :type met_age_vals: list
    :param isoch_arrays: List of isochrones as numpy arrays
    :type isoch_arrays: list[np.ndarray]

    :raises ValueError: If no age is shared by all the metallicities.

    :return: Lists of met and age values, and isochrones, for the common ages.
    :rtype: tuple[list, list]
    """
    ages_per_met: dict[str, set] = {}
    for met, age in met_age_vals:
        ages_per_met.setdefault(met, set()).add(age)
    common_ages = set.intersection(*ages_per_met.values())

    # Count distinct (met, age) points: with several photometric systems each point
    # appears once per system
    N_points = len({tuple(_) for _ in met_age_vals})
    N_drop = N_points - len(common_ages) * len(ages_per_met)
    if N_drop == 0:
        return met_age_vals, isoch_arrays

    if not common_ages:
        raise ValueError(
            "No age is present in all the metallicities of the isochrones grid"
        )

    loga = [float(_) for _ in common_ages]
    loga_drop = sorted(
        float(_) for _ in set.union(*ages_per_met.values()) - common_ages
    )
    if len(loga_drop) <= 10:
        drop_str = "log(age)=" + ", ".join(f"{_:.3f}" for _ in loga_drop)
    else:
        drop_str = (
            f"{len(loga_drop)} ages in the range "
            + f"log(age)=[{loga_drop[0]:.3f}, {loga_drop[-1]:.3f}]"
        )
    warn(
        f"{N_drop} isochrones were discarded because their ages are not present "
        + f"in all the metallicities. Discarded: {drop_str}. The grid was reduced "
        + f"to {len(common_ages)} ages, in the range "
        + f"log(age)=[{min(loga):.3f}, {max(loga):.3f}]"
    )

    keep = [i for i, (_, age) in enumerate(met_age_vals) if age in common_ages]
    return [met_age_vals[i] for i in keep], [isoch_arrays[i] for i in keep]


def sort_by_met_age(
    met_age_vals: list,
    isoch_arrays: list[np.ndarray],
) -> tuple[list, list]:
    """
    Sort the isochrones by metallicity and age.

    :param met_age_vals: List of metallicity and ages
    :type met_age_vals: list
    :param isoch_arrays: List of isochrones as numpy arrays
    :type isoch_arrays: list[np.ndarray]

    :return: Lists with sorted met and age values, and sorted isochrones.
    :rtype: tuple[list, list]
    """
    # Convert the string elements to floats for sorting
    met_age_f = [(float(x), float(y)) for x, y in met_age_vals]

    # Get the indexes that sort the list by metallicities first and ages second
    sorted_indexes = sorted(
        range(len(met_age_f)), key=lambda i: (met_age_f[i][0], met_age_f[i][1])
    )
    # Sort metallicity and age values
    met_age_sorted = [met_age_vals[i] for i in sorted_indexes]
    # Sort data frames
    isochs_sorted = [isoch_arrays[i] for i in sorted_indexes]

    return met_age_sorted, isochs_sorted


def interp_isochrones(
    mass_col: str,
    eep_col: str | None,
    met_age_sorted: list,
    isochs_sorted: list[np.ndarray],
    mass_tol: float = 1e-6,
) -> dict:
    """
    Interpolate the isochrone data based on either mass or EEP distribution.

    Isochrones with no EEPs are interpolated on N_INTERP points in initial mass. The
    variables b1, ..., b5 determine how many of these points are assigned to five
    different mass intervals. The intention is to sample the high-mass end much more
    densely, because the upper isochrone changes more rapidly and contains crucial
    evolutionary phases where finer interpolation is useful.

    Isochrones with EEPs are interpolated on the global EEP grid (one point per EEP).

    :param mass_col: Column name for the initial mass.
    :type mass_col: str
    :param eep_col: Column name for the EEP.
    :type eep_col: str | None
    :param met_age_sorted: List of sorted metallicity and ages.
    :type met_age_sorted: list
    :param isochs_sorted: List of sorted isochrones as numpy arrays.
    :type isochs_sorted: list[np.ndarray]
    :param mass_tol: Masses that decrease by more than this value along an isochrone
        raise an error; smaller decreases (numerical noise) are clamped.
    :type mass_tol: float

    :raises ValueError: If the isochrone dtype does not contain column names.

    :return: Dictionary of interpolated isochrones.
    :rtype: dict
    """
    # Dummy value to avoid Pyright "possibly unbound" error
    eep_dist = []

    # Mass-based distribution parameters
    mass_fracs = np.array([0.25, 0.5, 0.75, 0.9], dtype=float)
    weights = np.array([0.5, 1, 1.5, 2, 5], dtype=float)
    percs = weights / weights.sum()
    b1, b2, b3, b4 = [int(N_INTERP * p) for p in percs[:4]]
    b5 = N_INTERP - (b1 + b2 + b3 + b4)

    if eep_col is not None:
        # EEP-based global distribution
        if not isochs_sorted:
            raise ValueError("Empty 'isochs_sorted'")

        # Determine the global min and max EEP values across all isochrones
        eep_min = int(min(np.min(isoch[eep_col]) for isoch in isochs_sorted))
        eep_max = int(max(np.max(isoch[eep_col]) for isoch in isochs_sorted))
        eep_dist = np.arange(eep_min, eep_max + 1)

    isochrones = {}
    for (met, age), isoch in zip(met_age_sorted, isochs_sorted):
        if isoch.dtype.names is None:
            raise ValueError(
                f"No 'names' found for isoch.dtype: (met, age)=({met}, {age})"
            )

        # Create nested dictionary structure for metallicity and age
        isochrones.setdefault(met, {}).setdefault(age, [])

        if eep_col is None:
            mass = isoch[mass_col]
            if np.any(np.diff(mass) < -mass_tol):
                raise ValueError(
                    f"Masses not monotonic in raw isochrone: (met, age)=({met}, {age})"
                )
            # Numerical noise below tol: clamp without reordering
            interp_col = np.maximum.accumulate(mass)

            # ---- Mass-based interpolation, skewed ----
            mmin = np.min(isoch[mass_col])
            mmax = np.max(isoch[mass_col])
            mstep1, mstep2, mstep3, mstep4 = mmax * mass_fracs
            m1 = np.linspace(mmin, mstep1, b1, endpoint=False)
            m2 = np.linspace(mstep1, mstep2, b2, endpoint=False)
            m3 = np.linspace(mstep2, mstep3, b3, endpoint=False)
            m4 = np.linspace(mstep3, mstep4, b4, endpoint=False)
            m5 = np.linspace(mstep4, mmax, b5)
            interp_dist = np.concatenate((m1, m2, m3, m4, m5))

            cols_keep = isoch.dtype.names

        else:
            # ---- EEP-based interpolation ----
            interp_dist = eep_dist
            interp_col = isoch[eep_col]
            cols_keep = tuple(c for c in isoch.dtype.names if c != eep_col)

        # ---- Interpolate columns ----
        isoch_interp: dict = {
            col: np.interp(interp_dist, interp_col, isoch[col]) for col in cols_keep
        }

        # Store the interpolated isochrone in the dictionary
        isochrones[met][age].append(isoch_interp)

    return isochrones


def merge_ps_massini_check(mass_col: str, isochrones: dict) -> tuple[list, list]:
    """Combine photometric systems, and check initial masses.

    1. Combine photometric systems if more than one was used.
    2. Check that initial masses are equal across all systems
    3. Check that all isochrones have the same number of values

    The isochrone parameter 'mass_col' is assumed to be equal across
    photometric systems, for a given metallicity and age. We check here that
    this is the case.

    :param mass_col: Name of the mass column.
    :type mass_col: str
    :param isochrones: Dictionary of isochrones.
    :type isochrones: dict

    :raises ValueError: If initial mass values differ across photometric systems or
        if there is a shape mismatch in the loaded isochrones

    :return: Ordered isochrones and metallicity-age array.
    :rtype: tuple[list, list]
    """
    # Process all isochrones, merging photometric systems if needed
    met_age_arr, isochrones_ordered = [], []
    for met_k, age_dict in isochrones.items():
        met_vals = []
        for age_k, age_list in age_dict.items():
            met_age_arr.append([met_k, age_k])

            df_age_0 = age_list[0]
            # Check masses if more than one photometric system was used
            if len(age_list) > 1:
                for df_age_X in age_list[1:]:
                    mass_diff = abs(df_age_0[mass_col] - df_age_X[mass_col]).sum()
                    if mass_diff > 0.001:
                        raise ValueError(
                            "\nMore than one photometric system was detected at "
                            f"(met={met_k}, age{age_k}) and the initial mass values "
                            "differ across them."
                        )
                    # Drop 'mass_col' column from this photometric system
                    del df_age_X[mass_col]
                    # Merge data frames and replace original one
                    df_age_0.update(df_age_X)

            met_vals.append(df_age_0)
        isochrones_ordered.append(met_vals)

    # Check for missing (metallicity, age) combinations. Uneven steps in the grid
    # are not checked: the grid values are located with np.searchsorted
    met_age = np.asarray(met_age_arr, dtype=float)
    met_vals = np.unique(met_age[:, 0])
    age_vals = np.unique(met_age[:, 1])
    present = np.zeros((len(met_vals), len(age_vals)), dtype=bool)
    present[
        np.searchsorted(met_vals, met_age[:, 0]),
        np.searchsorted(age_vals, met_age[:, 1]),
    ] = True
    N_missing = int((~present).sum())
    if N_missing:
        i, j = np.argwhere(~present)[0]
        warn(
            f"The (metallicity, age) isochrone grid is missing {N_missing} "
            + f"points, e.g.: (met={met_vals[i]:g}, age={age_vals[j]:g})"
        )

    # Check that all the (interpolated) isochrones have the same number of points
    Nvals = []
    for met in isochrones_ordered:
        for age in met:
            for arr in age.values():
                Nvals.append(arr.shape[0])

    if len(set(Nvals)) > 1:
        raise ValueError(
            "Shape mismatch in loaded isochrones. This usually means that an\n"
            + "incorrect number of ages and/or metallicities are stored in the\n"
            + "isochrone files."
        )

    return isochrones_ordered, met_age_arr


def reshape_isochrones(
    magnitude: str,
    color: tuple,
    color2: tuple | None,
    mass_col: str,
    isochrones: list,
) -> tuple[np.ndarray, list]:
    """Reshape the isochrones array.

    isochrones.shape = Nz, Na, Ni, Nd
    Nz: number of metallicities
    Na: number of log(age)s
    Ni: number of interpolated values
    Nd: number of data columns --> mini + mag + 2 * colors (one mag per color)

    Return list structured as:

    theor_tracks = [m1, m2, .., mN]
    mX = [age1, age2, ..., ageM]
    ageX = [f, c1, c2,.., Mini, fb, c1b, c2b,.., Minib]

    where:
    N     : number of metallicities in grid
    M     : number of ages in grid
    f     : magnitude
    cX    : colors
    Mini  : initial mass

    # These columns are added later by the synthetic class:
    fb    : binary magnitude --
    cXb   : binary colors     |
    Minib : binary masses -----

    theor_tracks.shape = (Nz, Na, Nd, Ni)
    Nz: number of metallicities
    Na: number of log(age)s
    Nd: number of data columns
    Ni: number of interpolated values

    :param magnitude: Magnitude filter to load.
    :type magnitude: str
    :param color: Tuple with the two filters to generate the first color.
    :type color: tuple
    :param color2: Tuple with the two filters to generate the second color,
        defaults to None
    :type color2: tuple | None
    :param mass_col: Name of the initial mass column.
    :type mass_col: str
    :param isochrones: List of isochrones.
    :type isochrones: list

    :return: Reshaped isochrones array and list of color filters.
    :rtype: tuple[np.ndarray, list]
    """

    # Notice that Ni and Nd are inverted here compared to the shape of the final
    # 'theor_tracks' array
    Nz = len(isochrones)
    Na = len(isochrones[0])
    Ni = isochrones[0][0][magnitude].shape[0]

    all_colors = [color]
    if color2 is not None:
        all_colors.append(color2)
    N_colors = len(all_colors)

    # Array that will store all the interpolated tracks. The '2' makes room for the
    # magnitude and first color which are required. Adding 'N_colors' to that value
    # makes room for an optional second color, and the initial mass column.
    theor_tracks = np.zeros([Nz, Na, (2 + N_colors), Ni])

    # Store the magnitudes to generate the colors separately. Used only by the
    # binarity process
    color_filters = []

    for i, met in enumerate(isochrones):
        met_lst = []
        for j, df_age in enumerate(met):
            # Store magnitude
            theor_tracks[i][j][0] = df_age[magnitude]
            # Store colors
            cols_dict = {}
            for k, color_filts in enumerate(all_colors):
                f1 = df_age[color_filts[0]]
                f2 = df_age[color_filts[1]]
                # Store color. The '1' makes room for the magnitude that goes first.
                theor_tracks[i][j][1 + k] = f1 - f2

                # Individual filters for colors, used for binarity
                cols_dict[color_filts[0]] = f1
                cols_dict[color_filts[1]] = f2

            met_lst.append(cols_dict)

            # Add initial mass column to the end of the array
            theor_tracks[i][j][2 + N_colors - 1] = df_age[mass_col]
        color_filters.append(met_lst)

    return theor_tracks, color_filters
