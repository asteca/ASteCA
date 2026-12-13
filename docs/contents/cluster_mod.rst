.. _cluster_module:

Cluster module
##############

The :py:class:`asteca.Cluster` class in **ASteCA** generates an object with
data for either an observed cluster (i.e.: a data file that contains only true
cluster members, see :ref:`load_cluster`) or an observed field (i.e.: a data file that
contains not just the cluster members but also the surrounding field stars, see
:ref:`load_field`).

Given a data file ``my_data_file.csv`` containing either a cluster or field data, the user
can generate a :py:class:`asteca.Cluster` object as follows:

.. code-block:: python

    import pandas as pd
    import asteca

    # Load the data file as a pandas DataFrame
    df = pd.read_csv("my_data_file.csv")

    # Create a Cluster object using the columns in the loaded data file
    my_field = asteca.Cluster(
        ra=df["RA_ICRS"],
        dec=df["DE_ICRS"],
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

All the data arguments are optional, but the ones given must have the same length.
Every data dimension except ``(ra, dec)``, ``star_id`` and ``probs`` requires its
uncertainty (``e_mag, e_color, e_color2, e_plx, e_pmra, e_pmde``). Other arguments that
can be passed when creating the object are:

- ``color2, e_color2``: a second color and its uncertainty (requires ``color``)
- ``star_id``: per-star identifiers. They are kept when the
  members are selected (see :ref:`membership_module`) and returned by
  :py:meth:`asteca.Synthetic.cluster_properties`
- ``probs``: per-star membership probabilities estimated by other means (see
  :ref:`members_other`). They are only read by
  :py:meth:`asteca.Cluster.select_members`, which uses them to select the members
- ``max_mag`` or ``max_mag_perc`` (only one of them): the stars fainter than the given
  magnitude, or than the given percentile of the magnitude distribution, are removed
  when the object is created (requires ``mag``). Stars with no magnitude value
  (``nan``) are kept

At any point, the user can employ the :py:meth:`asteca.Cluster.to_csv` method to save
the data stored in the :py:class:`asteca.Cluster` object to a CSV file. This is
helpful, for example, to access the probabilities estimated by the
:py:meth:`asteca.Cluster.membership_probabilities` method.

.. _pandas.DataFrame: https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html




.. _load_cluster:

Load cluster data
=================

A cluster's data contains only the stars that are believed to be its members, selected
beforehand: either by some process external to **ASteCA** (see :ref:`members_other`),
or by the UCC catalogue (see :ref:`ucc_members`). A :py:class:`asteca.Cluster` object
created from these data does not require the field analysis described in
:ref:`load_field`.

If the data include membership probabilities, these can be stored in the ``probs``
attribute and used to select the most probable members with the
:py:meth:`asteca.Cluster.select_members` method, as shown below.



.. _members_other:

Members obtained through another process
----------------------------------------

If the members were selected with a method external to **ASteCA**, the user can
create the object with their data as shown at the top of this page. If the method also
gave per-star membership probabilities, these can be passed with the ``probs``
argument:

.. code-block:: python

    # Load the members data file as a pandas DataFrame
    df = pd.read_csv("my_members_file.csv")

    # Create a Cluster object with the members data and their probabilities
    my_members = asteca.Cluster(
        ra=df["RA_ICRS"],
        dec=df["DE_ICRS"],
        mag=df["Gmag"],
        e_mag=df["e_Gmag"],
        color=df["BP-RP"],
        e_color=df["e_BP-RP"],
        probs=df["my_probs"],
    )

The probabilities are only used by the :py:meth:`asteca.Cluster.select_members` method,
which returns a new :py:class:`Cluster <asteca.Cluster>` object containing only the
stars with probabilities equal to or above a given threshold (``prob_min``, ``0.5`` by
default), or the ``N_prob_max`` stars with the largest probabilities:

.. code-block:: python

    # Keep the stars with probabilities equal to or above 0.7
    my_cluster = my_members.select_members(prob_min=0.7)

    # Keep the 200 stars with the largest probabilities
    my_cluster = my_members.select_members(N_prob_max=200)

The ``my_members`` object is not modified, so the selection can be repeated with
different criteria. See the :ref:`membership_module` section for more details on this
method.

.. note::
    Running the :py:meth:`asteca.Cluster.membership_probabilities` method on an object with probabilities
    already stored in its ``probs`` attribute overwrites them.



.. _ucc_members:

Loading UCC members data
------------------------

.. note::
    The UCC is the `Unified Cluster Catalog`_, the largest open clusters catalogue in
    the literature.


The user can also generate an :py:class:`asteca.Cluster` object directly
from the UCC's members data file. This file is called ``UCC_members.parquet``
and can be downloaded from the UCC's `Zenodo repository`_.

Once the file with the UCC members is downloaded, the user can pass
the cluster's name along with the already loaded ``UCC_members.parquet`` file to
:py:class:`asteca.Cluster`, as follows:

.. code-block:: python

    # Load the UCC's members data file
    UCC_members = pd.read_parquet("UCC_members.parquet")

    # Define the cluster's name (case insensitive; spaces, dashes, etc are ignored)
    cl_name = "blanco 1"

    # Create a Cluster object from the UCC's members data file
    my_members = asteca.Cluster(
        cluster_name=cl_name,
        UCC_members_file=UCC_members
    )

Loading a cluster's data from the UCC's members data file stores as attributes of
the resulting :py:class:`asteca.Cluster` object all the available data for that
cluster. This includes the six dimensions of its phase space vector:
``(RA_ICRS, DE_ICRS, Plx, e_Plx, pmRA, e_pmRA, pmDE, e_pmDE, RV, e_RV)``
as well as its photometry in the Gaia bands ``(Gmag, e_Gmag, BP-RP, e_BP-RP)``
(along with their associated errors), and the membership probability values for each
star ``(probs)``. These attributes can be accessed as:

.. code-block:: python

    my_members.ra      # Right Ascension
    my_members.dec     # Declination
    ...
    my_members.mag     # Gaia G magnitude
    my_members.e_mag   # Error in Gaia G magnitude
    my_members.probs   # Membership probabilities

The radial velocities ``(RV, e_RV)`` are stored as the ``Rad_v`` and ``eRad_v``
attributes to avoid confusion with the extinction parameter ``Rv``,
and the star identifiers (``Source`` column of the file) as the ``star_id`` attribute.

As with the members obtained through another process, the UCC probabilities stored in
the ``probs`` attribute can be used to select the most probable members with the
:py:meth:`asteca.Cluster.select_members` method:

.. code-block:: python

    # Keep the UCC members with probabilities equal to or above 0.7
    my_cluster = my_members.select_members(prob_min=0.7)


.. _Zenodo repository : https://doi.org/10.5281/zenodo.8250523
.. _Unified Cluster Catalog: https://ucc.ar




.. _load_field:

Load field data
===============

A field's data contains the cluster members along with the surrounding field stars.
The ``my_field`` object created at the top of this page is assumed here to be such a
field. Identifying the cluster's members requires estimating its center coordinates
(see :ref:`structure`; the radius is currently set by the user), its number of members
(see :ref:`nmembers`), and the membership probabilities of all the stars in the field
(see :ref:`membership_module`). These steps are described below, in the order in which
they are applied.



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
estimated with the :py:meth:`asteca.Cluster.membership_probabilities` method.

The :py:meth:`membership_probabilities <asteca.Cluster.membership_probabilities>` method
applies the **fastMP** algorithm, described in detail in the
`article <https://academic.oup.com/mnras/article/526/3/4107/7276628>`__
where the `Unified Cluster Catalogue (UCC) <https://ucc.ar/>`__ was introduced. The
method requires proper motions, and parallax data dimensions stored in the
:py:class:`Cluster <asteca.Cluster>` object, along with the center values
``radec_c, pms_c, plx_c`` (see :ref:`structure`). Photometric data is not employed to
estimate the probabilities, but the magnitude can be used to correct them (see
:ref:`mag_correct`).

To use this method we need to estimate the cluster's number of members as described in
the :ref:`nmembers` section. With the ``N_cluster`` attribute in place in a
:py:class:`Cluster <asteca.Cluster>` object, here called ``my_field``, you can
apply the :py:meth:`membership_probabilities <asteca.Cluster.membership_probabilities>` method as follows:


.. code-block:: python

    # Estimate the membership probabilities (fastMP algorithm)
    my_field.membership_probabilities()

The resulting per-star membership probabilities array is stored in the ``probs`` attribute
of the ``my_field`` object. Any values already stored in this attribute (e.g., passed
when the object was created, or loaded from the UCC members file) are overwritten.

Following the obtention of the membership probabilities, the next step is to apply a
selection criterion to filter out likely non-members from the dataset. This can be
achieved using the :py:meth:`asteca.Cluster.select_members` method, which allows
users to retain only those stars that meet specific membership probability thresholds or
to limit the number of accepted members based on their probabilities.

This operation returns a new :py:class:`Cluster <asteca.Cluster>` object
that contains only the selected stars:

.. code-block:: python

    # Apply membership selection method
    my_cluster = my_field.select_members()

All the per-star arrays of ``my_cluster`` (such as coordinates, magnitudes, and
kinematic data) contain only the accepted subset of most probable members. The
``my_field`` object is not modified, so the selection can be repeated with different
criteria. By default, stars with probabilities equal to or above ``0.5`` are selected.
Use the ``prob_min`` argument to change this threshold, or ``N_prob_max`` to keep
instead the ``N_prob_max`` stars with the largest probabilities (only one of the two
can be given).

A step-by-step example is shown in the :ref:`membership_ntbk` tutorial.



.. _mag_correct:

Magnitude correction
~~~~~~~~~~~~~~~~~~~~

Since the :py:meth:`membership_probabilities <asteca.Cluster.membership_probabilities>` method resamples the data using
their uncertainties, it favors stars with small uncertainties (i.e.: brighter stars).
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
