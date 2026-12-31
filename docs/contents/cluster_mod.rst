.. _cluster_module:

Cluster module
##############

The :py:class:`asteca.Cluster` class is used to load data from an observed cluster or
field of stars. The sections below explain three different cases:

- :ref:`ucc_members`, load members from the UCC
- :ref:`load_field`, load a field of stars and apply the internal method to estimate its
  members
- :ref:`members_other`, load members selected by another method

.. note::
    The UCC is the `Unified Cluster Catalog`_, the largest open clusters catalogue in
    the literature.



.. _ucc_members:

UCC members
===========

The user can generate an :py:class:`asteca.Cluster` object directly
from the UCC's members data file. This file is called ``UCC_members.parquet``
and can be downloaded from the UCC's `Zenodo repository`_. The data contained in this
file comes from the `Gaia DR3`_ mission plus a membership probability assigned to each
star.

The user simply passes the selected cluster's name along with the already loaded
``UCC_members.parquet`` file to :py:class:`asteca.Cluster`, as follows:

.. code-block:: python

    import asteca
    import pandas as pd

    # Load the UCC's members data file
    UCC_members = pd.read_parquet("UCC_members.parquet")

    # Define the cluster's name (case insensitive; spaces, dashes, etc are ignored)
    cl_name = "blanco 1"

    # Create a Cluster object from the UCC's members data file
    my_members = asteca.Cluster(
        cluster_name=cl_name,
        UCC_members_file=UCC_members
    )

Loading a cluster's data from the UCC's members file stores as attributes of
the resulting ``my_members`` object all the available Gaia data for that
cluster. This includes the six dimensions of its phase space vector
(positions and velocities) as well as its photometry in the Gaia bands, and the
membership probability values for each star. The Gaia data stored in these attributes
can be accessed with:

.. code-block:: python

    # IDs and membership probabilities
    my_members.star_id   # Star identifiers (Source column of the UCC members file)
    my_members.probs     # Membership probabilities

    # Positions and velocities
    my_members.ra        # Right Ascension
    my_members.dec       # Declination
    my_members.plx       # Parallax
    my_members.pmra      # Proper motion in Right Ascension
    my_members.pmde      # Proper motion in Declination
    my_members.Rad_v     # Radial velocity

    # Gaia photometry
    my_members.mag       # G magnitude
    my_members.color     # BP-RP color

    # Uncertainties for the above quantities (except ra and dec)
    my_members.e_mag     # Error in G magnitude
    my_members.e_color   # Error in BP-RP color
    my_members.e_plx     # Error in parallax
    my_members.e_pmra    # Error in proper motion in Right Ascension
    my_members.e_pmde    # Error in proper motion in Declination
    my_members.e_Rad_v   # Error in radial velocity
    
The probabilities stored in the ``probs`` attribute are the only non Gaia data stored in
the object (see the `UCC FAQ entry`_).


.. _Gaia DR3: https://www.cosmos.esa.int/web/gaia/dr3
.. _UCC FAQ entry: https://ucc.ar/faq/#how-are-member-stars-selected







.. _load_field:

Load field data
===============

An observed field contains cluster members along with the surrounding field stars.
To generate a :py:class:`asteca.Cluster` object the user must load the file as:

.. code-block:: python

    import pandas as pd
    import asteca

    # Load the data file as a pandas DataFrame
    df = pd.read_csv("my_data_file.csv")

    # Create a Cluster object using the columns in the loaded data file
    my_field = asteca.Cluster(
        ra=df["RA_ICRS"],
        dec=df["DE_ICRS"],
        mag=df["Gmag"],
        e_mag=df["e_Gmag"],
        color=df["BP-RP"],
        e_color=df["e_BP-RP"],
        pmra=df["pmRA"],
        pmde=df["pmDE"],
        plx=df["Plx"],
        e_pmra=df["e_pmRA"],
        e_pmde=df["e_pmDE"],
        e_plx=df["e_Plx"],
    )

.. note::
    Loading the file as a `pandas.DataFrame`_  is optional, you can also pass ``numpy``
    arrays or lists/tuples for each of the data dimensions.

All the data arguments are optional, but the ones given **must** have the same length 
(i.e.: the same number of stars).
Every data dimension except ``(ra, dec)``, ``star_id`` and ``probs`` requires its
uncertainty (``e_mag, e_color, e_color2, e_plx, e_pmra, e_pmde``)

Other arguments that can be passed when creating the object are:

- ``star_id``: per-star identifiers (e.g.: Gaia DR3 ``Source`` column)
- ``max_mag`` or ``max_mag_perc`` (only one of them): the stars fainter than the given
  magnitude, or than the given percentile of the magnitude distribution, are removed
  when the object is created (requires ``mag``)
- ``color2, e_color2``: a second color and its uncertainty
- ``probs``: per-star membership probabilities estimated by other means (see
  :ref:`members_other`)

See :py:class:`asteca.Cluster` for a full list of the arguments that can be passed when
creating the object.

To separate the members from the field stars in the loaded field, we must first estimate
the cluster's center coordinates (see :ref:`structure`; the radius is currently set by
the user), and its approximate number of members (see :ref:`nmembers`).
With these values in place, we can apply the membership method to estimate the
membership probabilities (see :ref:`membership_module`). These steps are described
below.



.. _pandas.DataFrame: https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html






.. _structure:

Center and radius estimation
----------------------------

The simplest structural analysis and usually the first one to be required, is the
cluster's center estimation. **ASteCA** provides the
:py:meth:`asteca.Cluster.get_center` method to perform this estimation.

There are currently two algorithms available for center estimation. The default method
is called ``knn_5d`` and it requires that your :py:class:`asteca.Cluster` object contains
the five dimensions of data: ``(ra, dec, pmra, pmde, plx)``. The other algorithm is
called ``kde_2d`` and it requires either ``(ra, dec)`` or ``(pmra, pmde)`` 2D data,
depending on the center values you want to estimate. Calling either method is as
easy as:

.. code-block:: python

    # Will apply the default `knn_5d` algorithm on `(ra, dec, pmra, pmde, plx)` data
    my_field.get_center()

    # Will apply the `kde_2d` algorithm on `(ra, dec)` data
    my_field.get_center('kde_2d')

    # Will apply the `kde_2d` algorithm on `(pmra, pmde)` data
    my_field.get_center('kde_2d', data_2d='pms')

The estimated values will be stored as attributes of the ``my_field`` object which can
be accessed as:

.. code-block:: python

    my_field.radec_c  # (ra, dec) center coordinates
    my_field.pms_c    # proper motions center coordinates
    my_field.plx_c    # parallax center value

These attributes can also be manually set if necessary, for example:

.. code-block:: python

    my_field.radec_c = (127.3, -3.7)

.. important::

    A method to estimate the cluster's radius will be added in future versions.
    In the meantime you can manually add the attribute with:

    .. code-block:: python

        my_field.radius = 0.1

    where the value is always assumed to be in **units of degrees**.

See the :ref:`structure_ntbk` tutorial for a step-by-step example of how to estimate the
cluster's center, and to set its radius.



.. _nmembers:

Number of members
-----------------

Estimating the number of members for a given cluster is a crucial previous step before
the membership analysis. Currently **ASteCA** integrates two algorithms to perform this
estimation, as shown in :py:meth:`asteca.Cluster.get_nmembers`.

The default algorithm is called ``ripley``. It was originally introduced along with
the ``fastMP`` membership method
in `Perren et al. (2023) <https://academic.oup.com/mnras/article/526/3/4107/7276628>`__.
It requires ``(ra, dec, pmra, pmde, plx)`` data and their center estimates
(``radec_c, pms_c, plx_c``). Ripley's K-function assumes a rectangular frame: if the
frame is not rectangular (e.g.: circular), the stars outside of the largest rectangle
inscribed in it are dropped by this algorithm (~36% for a circular frame), and a
warning is shown if more than 25% of the stars are dropped. Dropped stars can not be
counted as members.

The other algorithm is called ``density`` and it is a simple algorithm that counts the
number of stars within the cluster region (center+radius) and subtracts the expected
number of field stars within that region. It requires the ``(ra, dec)`` center and the
radius of the cluster to be defined.

Again, the methods can be accessed from the ``my_field`` object as:

.. code-block:: python

    # Will apply the default `ripley` algorithm on `(ra, dec, pmra, pmde, plx)` data
    # This assumes that the `get_center()` method was already applied or the
    # (radec_c, pms_c, plx_c) center values were stored as attributes by the user
    my_field.get_nmembers()

    # Will apply the `density` algorithm on `(ra, dec)` data. This also assumes that
    # the `get_center()` method was applied, and it also requires a `radius`
    # attribute to be set in the `my_field` object
    my_field.radius = 0.1
    my_field.get_nmembers('density')

The estimate is limited to the range given by the ``N_clust_min, N_clust_max``
arguments (``25`` and ``2000`` by default): a value outside of it is replaced by the
closest limit, with a warning. E.g.: for a very rich cluster

.. code-block:: python

    my_field.get_nmembers(N_clust_max=5000)

The estimated value will be stored as an attribute of the ``my_field`` object which can
be accessed as:

.. code-block:: python

    my_field.N_cluster

If the estimated number is not a proper representation of the believed number of members
for this cluster, the user can easily modify this attribute manually with:

.. code-block:: python

    my_field.N_cluster = 300

See the :ref:`membership_module` section for more details on the membership estimation
process, and the :ref:`membership_ntbk` tutorial for an example of how this value is
used to estimate the cluster's true members.




.. _membership_module:

Membership
----------

The membership probabilities for all the stars in a given observed field can be
estimated with the :py:meth:`membership_probabilities()
<asteca.Cluster.membership_probabilities>` method.

This method applies the **fastMP** algorithm, described in detail in the
`article <https://academic.oup.com/mnras/article/526/3/4107/7276628>`__
where the `Unified Cluster Catalogue (UCC) <https://ucc.ar/>`__ was introduced. It
requires sky positions, proper motions and parallaxes stored in the
:py:class:`Cluster <asteca.Cluster>` object, along with approximate center values
``radec_c, pms_c, plx_c`` (see :ref:`structure`), and the estimated number of members
``N_cluster`` (see :ref:`nmembers`). Photometric data is not employed to
estimate the probabilities, but the magnitude can be used to correct them (see
:ref:`mag_correct`).

The user can then obtain the membership probabilities for all the stars in the field
with:

.. code-block:: python

    # Estimate the membership probabilities
    my_field.membership_probabilities()

The resulting per-star membership probabilities array is stored in the ``probs``
attribute of the ``my_field`` object.

Following the obtention of the membership probabilities, the next step is to apply a
selection criterion to filter out likely non-members. This can be
achieved using the :py:meth:`select_members() <asteca.Cluster.select_members>` method,
which allows users to retain only those stars that meet specific membership probability
thresholds or to limit the number of accepted members based on their probabilities.

This operation returns a new :py:class:`Cluster <asteca.Cluster>` object
that contains only the selected stars:

.. code-block:: python

    # Apply membership selection method
    my_cluster = my_field.select_members()

All the per-star arrays of ``my_cluster`` (such as coordinates, magnitudes, and
kinematic data) contain only the accepted subset of most probable members. The
``my_field`` object is not modified, so the selection can be repeated with different
criteria.

By default, stars with probabilities equal to or above ``0.5`` are selected.
Use the ``prob_min`` argument to change this threshold, or ``N_prob_max`` to keep
instead the ``N_prob_max`` stars with the largest probabilities (only one of the two
can be given):

.. code-block:: python

    # Keep the stars with probabilities equal to or above 0.7
    my_cluster = my_field.select_members(prob_min=0.7)

    # Keep the 200 stars with the largest probabilities
    my_cluster = my_field.select_members(N_prob_max=200)

A step-by-step example is shown in the :ref:`membership_ntbk` tutorial.





.. _mag_correct:

Magnitude correction
~~~~~~~~~~~~~~~~~~~~

Since the :py:meth:`membership_probabilities()
<asteca.Cluster.membership_probabilities>` method resamples the data using their
uncertainties, it favors stars with small uncertainties (i.e.: brighter stars).
With ``mag_correct=True`` the probabilities are adjusted so that a ``P>=0.5`` selection
follows the magnitude distribution of the members selected with no resampling. This
requires the ``mag`` attribute:

.. code-block:: python

    # Estimate the membership probabilities with the magnitude correction
    my_field.membership_probabilities(mag_correct=True)

The figure below shows the effect of ``mag_correct=True`` on the Gaia DR3 field
(``G<20``) around `Kronberger 31 <https://ucc.ar/_clusters/kronberger31/>`__, a distant
cluster with not many members in the UCC.
The CMDs show the ``P>=0.5`` members colored by their probabilities
over the field stars (grey), without (left) and with (right) the correction. Without
the correction fewer stars reach ``P>=0.5``, and almost none of them are fainter than
``G=18.5``, where the uncertainties are largest. With the correction more stars
reach ``P>=0.5`` with many faint stars promoted (just above ``P=0.5``) and a few
brighter ones demoted, recovering the magnitude distribution of the members
selected through no uncertainties resampling.

.. figure:: ../_static/mag_correct.webp
    :align: center










.. _members_other:

Members obtained through another process
========================================

If the members were selected with a method external to **ASteCA**, the user can
simply create the object with their own data:

.. code-block:: python

    # Load the members data file as a pandas DataFrame
    df = pd.read_csv("my_members_file.csv")

    # Create a Cluster object with the members data and their probabilities
    my_cluster = asteca.Cluster(
        ra=df["RA_ICRS"],
        dec=df["DE_ICRS"],
        mag=df["Gmag"],
        e_mag=df["e_Gmag"],
        color=df["BP-RP"],
        e_color=df["e_BP-RP"],
        probs=df["my_probs"],
    )

The probabilities are only used by the
:py:meth:`select_members() <asteca.Cluster.select_members>` method, as shown in
:ref:`membership_module`.

.. note::
    Running the
    :py:meth:`membership_probabilities() <asteca.Cluster.membership_probabilities>`
    method on an object with probabilities already stored in its ``probs`` attribute
    will overwrite them with the new values.




.. _Zenodo repository : https://doi.org/10.5281/zenodo.8250523
.. _Unified Cluster Catalog: https://ucc.ar


