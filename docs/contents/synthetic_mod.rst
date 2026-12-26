.. _synthetic_module:

Synthetic module
################

The :py:class:`asteca.Synthetic` class generates synthetic stellar clusters from
theoretical isochrones. The basic workflow is:

1. :ref:`ref_create_synth`
2. :ref:`ref_generate_synth`
3. :ref:`synthetic_fit`

For the assumptions behind the simulations and derived quantities, see
:ref:`synthetic_models`.




.. _ref_create_synth:

Create the object
*****************

Create the object once and reuse it for different sets of parameters or observed
clusters. This example loads PARSEC isochrones for Gaia photometry:

.. code-block:: python

    import asteca

    synthcl = asteca.Synthetic(
        isochs_model="PARSEC",
        isochs_path="isochrones/",
        mag="Gmag",
        color=("G_BPmag", "G_RPmag"),
        magnitude_effl=6390.7,
        color_effl=(5182.58, 7825.08),
        seed=457304,
    )

The first four arguments to :py:class:`asteca.Synthetic` are required:

* ``isochs_model`` identifies the :ref:`service <isochrone_models>` that produced the
  files
* ``isochs_path`` points to the file or a directory with the isochrones. If it is a
  directory, **ASteCA** reads all files in the directory and its subdirectories. You can
  combine
  `photometric systems <https://en.wikipedia.org/wiki/Photometric_system>`__
  from the same service. Only metallicity and age pairs common to all systems
  are kept
* ``mag`` and ``color`` specify column names in the files. The color is the first
  filter minus the second (e.g.: ``("G_BPmag", "G_RPmag")`` means
  :math:`G_{\rm BP}-G_{\rm RP}`)


The effective wavelengths of the filters (``magnitude_effl, color_effl``) are required
for the default :ref:`extinction law <extinction_law>`, ``CCMO``. They are given in
Ångström (Å) and the ``color_effl`` values must be in the same order as the filter
names given in ``color``. You can obtain the effective wavelengths values from the
`CMD service <http://stev.oapd.inaf.it/cgi-bin/cmd>`_,
`pyphot <https://mfouesneau.github.io/pyphot/libcontent.html>`_ or the
`Filter Profile Service <http://svo2.cab.inta-csic.es/theory/fps/>`_.
If you use the ``ext_law="GAIADR3"`` extinction law (Gaia DR3 data only), both
wavelength arguments are ignored and can be omitted.

A description of all the extra optional arguments can be seen in the API documentation
of the class :py:meth:`asteca.Synthetic`.






.. _ref_generate_synth:

Generate synthetic clusters
***************************

Each synthetic cluster has eight fundamental parameters. You can supply any subset
in a dictionary. Missing values come from ``synthcl.def_params``, which you can set
when creating the object, e.g. ``def_params={"dm": 10.0, "Av": 0.5}``. The built-in
defaults are given below.

.. list-table::
    :header-rows: 1

    * - Parameter
      - Meaning
      - Default
    * - ``met``
      - Metallicity :math:`Z` or :math:`[\mathrm{Fe/H}]`
      - ``0.0152`` or ``0.0``, respectively
    * - ``loga``
      - Logarithmic age :math:`\log_{10}(t/\mathrm{yr})`
      - ``8.0``
    * - ``bf_min``
      - Binary fraction in the low-mass limit
      - ``0.09``
    * - ``bf_amp``
      - Amplitude of the mass dependence of the binary fraction
      - ``0.94``
    * - ``dm``
      - Distance modulus [mag]
      - ``9.0``
    * - ``Av``
      - Minimum visual extinction [mag]
      - ``0.2``
    * - ``DR``
      - Range of differential reddening in visual extinction [mag]
      - ``0.0``
    * - ``Rv``
      - Ratio of total to selective extinction
      - ``3.1``


The ``bf_min`` and ``bf_amp`` parameters set the :ref:`probability of binarity
<multiplicity_fraction>` as a function of primary mass. Set both to zero to
generate only single stars. Each star receives an extinction between ``Av`` and
``Av + DR`` (see :ref:`dr_models`). The ratio ``Rv`` must be positive and affects only
the ``CCMO`` :ref:`extinction law <extinction_law>`.

The following sections show three ways to use the synthetic cluster generator:

* :ref:`Basic generation <ref_basic_generation>` generate synthetic clusters
  for a chosen set of fundamental parameters and number of stars.
* :ref:`Work with an observed cluster <synthetic_observed>` to match
  its star count, magnitude limit and photometric uncertainties. You can then
  fit the cluster, check the fit and :ref:`estimate stellar and cluster properties
  <post_process_parameters>`.
* :ref:`Generate in batches <ref_generate_batch>` to produce multiple clusters
  with different parameters in one call.




.. _ref_basic_generation:

Basic generation
================

To generate a synthetic cluster, call :py:meth:`asteca.Synthetic.generate` with a
parameter dictionary and the desired number of stars (``N_stars=100`` by default).
This example generates three clusters with different ages, distances and extinctions:

.. code-block:: python

    # The parameters for three synthetic clusters
    params_list = [
        {"met": 0.0152, "loga": 7.5, "dm": 8.0, "Av": 0.1, "DR": 0.0},
        {"met": 0.0152, "loga": 8.5, "dm": 9.0, "Av": 0.5, "DR": 0.5},
        {"met": 0.025, "loga": 9.5, "dm": 10.0, "Av": 1.0, "DR": 0.0},
    ]

    # Generate the clusters and store them in a list
    synth_arrs = []
    for params in params_list:
        synth_arrs.append(synthcl.generate(params, N_stars=1000))

    # Unpack the first cluster's data into separate arrays
    mag, color, mass_single, mass_binar = synth_arrs[0]

Each column represents one stellar system. The rows contain the magnitude, the
color or colors, and the primary and secondary masses in :math:`M_\odot`. The
secondary mass is ``NaN`` for single stars. With two colors, the second color
occupies the third row, before the masses. 

Pass the same ``params`` dictionary to :py:meth:`asteca.Synthetic.get_isochrone`
to overlay the single-star sequence on each CMD.

.. code-block:: python

    isochs = [synthcl.get_isochrone(params) for params in params_list]

The isochrone is interpolated in metallicity and age, shifted by ``dm`` and reddened at
``Av``. For ``DR > 0`` it traces the least extincted edge of the cluster.
See :ref:`synth_ntbk` and :ref:`paramfit_gof_ntbk` for plotting examples.

The resulting CMDs, with the synthetic clusters and their isochrones, are shown below.
The object is not calibrated, so there is no magnitude cut and no photometric
uncertainties are added. In the middle panel, ``DR=0.5`` spreads the stars to the red
of the isochrone.

.. figure:: ../_static/synthplot.webp
    :width: 100%
    :align: center




.. _synthetic_observed:

Work with an observed cluster
=============================

Given an observed :py:class:`asteca.Cluster` object (here ``my_cluster``, see
:ref:`cluster_module`), the first step is to calibrate the synthetic cluster generator
to the observed cluster.
This is done with the :py:meth:`asteca.Synthetic.calibrate` method:

.. code-block:: python

    synthcl.calibrate(my_cluster)
    synth_arr = synthcl.generate(params_list[0])

**ASteCA** uses the observed stars loaded in ``my_cluster`` to set the faint magnitude
limit, the target number of systems and the distribution of photometric uncertainties.
It also builds the observed Hess diagram for :py:class:`asteca.Sampler`.

After calibration, each synthetic cluster contains up to as many stars as the observed
cluster has with valid photometry, both for single clusters and for
:ref:`batches <ref_generate_batch>`. The ``N_stars`` argument is ignored, and a
warning is shown if it is given. If a model places all its stars below the faint
magnitude limit, the result is an empty array.

In the example above, the :py:meth:`asteca.Synthetic.generate` method produces a
synthetic cluster ``synth_arr`` that is statistically comparable to the observed one,
using the parameters stored in the ``params_list[0]`` dictionary.

The figure below shows three examples, each generated after calibrating the ``synthcl``
object with the ``my_cluster`` object of a real open cluster (members taken from the
`UCC <https://ucc.ar>`__). The parameters are the posterior medians fitted
with :py:class:`asteca.Sampler`:

.. list-table::
    :header-rows: 1

    * - Cluster
      - :math:`[\mathrm{Fe/H}]`
      - ``loga``
      - ``dm``
      - ``Av``
      - ``DR``
    * - NGC 2243
      - -0.426
      - 9.526
      - 13.063
      - 0.215
      - 0.0
    * - Collinder 261
      - -0.193
      - 9.801
      - 12.133
      - 0.548
      - 1.197
    * - NGC 2682
      - 0.029
      - 9.562
      - 9.669
      - 0.087
      - 0.0

Each synthetic cluster (blue) matches the number of observed stars with valid
photometry (grey), the faint limit and the observed uncertainties.
The orange line is the isochrone; for Collinder 261 (``DR=1.197``) it marks the least
extincted edge of the cluster. The stars bluer
than the turnoff of NGC 2682 are blue stragglers, which are not part of the synthetic
model (see :ref:`bss_identification`).

.. figure:: ../_static/synth_observed.webp
    :width: 100%
    :align: center





.. _ref_generate_batch:

Generate in batches
===================

If any parameter is a one-dimensional array or sequence,
:py:meth:`asteca.Synthetic.generate` returns a list of arrays, one per model.
For example, ``{"dm": 8.0}`` produces a single array, while ``{"dm": [8.0]}``
produces a list containing that array.

You can vary any combination of parameters. Values at the same index define
one model, so all varying parameters must have the same length. Scalars and
one-element arrays or sequences are shared across models.

To reproduce the three clusters in :ref:`ref_basic_generation` with a single
call, run this example **before** calling :py:meth:`asteca.Synthetic.calibrate`.

.. code-block:: python

    batch_params = {
        "met": [0.0152, 0.0152, 0.025],
        "loga": [7.5, 8.5, 9.5],
        "dm": [8.0, 9.0, 10.0],
        "Av": [0.1, 0.5, 1.0],
        "DR": [0.0, 0.5, 0.0],
    }
    synth_list = synthcl.generate(batch_params, N_stars=1000)

Each array in ``synth_list`` is identical to the corresponding array in
``synth_arrs``, so both approaches produce the CMDs shown in the figure above.
Batch generation works the same way after :ref:`calibration <synthetic_observed>`,
with the number of stars then set by the observed cluster.

``N_stars`` must be a single integer shared by all models in the batch; a list or
array raises a ``TypeError``. To generate clusters with different numbers of stars,
call ``generate()`` once per model (see :ref:`ref_basic_generation`).


.. important::

  With `Numba`_ installed, a single compiled call generates the batch on one thread.
  This reduces Python overhead, particularly for small clusters. **Without Numba,
  batching offers no speedup over a loop.**






.. _synthetic_fit:

Fit fundamental parameters
**************************

To estimate an observed cluster's fundamental parameter, pass the calibrated
``synthcl`` object along with a dictionary of priors for the parameters you want to fit
to :py:class:`asteca.Sampler`. For example, the following uniform priors fit four
parameters and leave the others at their ``synthcl.def_params`` values.

.. code-block:: python

    # Fit four parameters with uniform priors
    priors = {
        "met": (0.01, 0.02),
        "loga": (7.0, 9.5),
        "dm": (8.0, 10.5),
        "Av": (0.0, 2.0),
    }

    # Instantiate the sampler with the synthetic cluster generator and the priors
    sampler = asteca.Sampler(synthcl, priors)

    # Run the sampler and get the summary of the posterior samples
    sampler.run()
    summ = sampler.summary()

See the :ref:`sampler_module` guide and the :ref:`paramfit_sampler_ntbk` notebook for
details.



.. _post_process_parameters:

Estimate stellar and cluster properties
=======================================

Given a fitted :py:class:`asteca.Sampler` object, you can estimate stellar and cluster
properties via the
:py:meth:`Synthetic.derive_properties()<asteca.Synthetic.derive_properties>` method.
This method derives properties from the estimated fundamental parameters for the
observed cluster. After a fit (see :ref:`synthetic_fit`), pass the ``sampler`` object:

.. code-block:: python

    # Given a fitted sampler, derive stellar and cluster properties
    props = synthcl.derive_properties(sampler)

    # Unpack the stellar and cluster properties
    stellar_data = props["stars"]
    cluster_data = props["cluster"]

For estimates from another source (e.g. the literature), pass the fundamental
parameters in ``params`` and their standard deviations in ``params_std``.
Parameters omitted from ``params`` take their default values. Those omitted from
``params_std`` are held fixed.

.. code-block:: python

    # Estimate properties from a literature model
    params = {"loga": 8.5, "dm": 10.2, "Av": 0.6}
    params_std = {"loga": 0.1, "dm": 0.1, "Av": 0.05}
    props = synthcl.derive_properties(params, params_std)

In both cases the method generates ``N_models`` synthetic clusters and uses them to
estimate stellar and cluster properties. All the synthetic clusters share the random
values set by :py:meth:`calibrate() <asteca.Synthetic.calibrate>`, so the spread of
the properties reflects the uncertainty in the fundamental parameters, not that of the
random realization. If ``params_std`` is empty or all zeros and the turn-off
point has no supplied uncertainty, the method generates just one cluster and
issues a warning. The result has two entries.

- ``props["stars"]`` contains arrays of stellar properties for each observed star
  (see :ref:`stellar_data`)
- ``props["cluster"]`` contains summaries of :ref:`cluster_data` by default, or
  one array per property with ``return_arrays=True``

See :ref:`post_process_ntbk` for a worked example.

.. important::

    With a ``sampler`` object the sets are drawn from its posterior samples, and the
    calibration and ``DR_distribution`` must be those of the fit. With dictionaries each
    parameter is drawn independently from a normal distribution truncated to its valid
    range. Do not pass the posterior medians and standard deviations this way: this
    discards the posterior correlations (e.g. between ``Av`` and ``DR``) and any narrower
    prior limits, so many of the sampled models do not fit the cluster.




.. _stellar_data:

Stellar properties
------------------

The arrays in the ``props["stars"]`` dictionary follow the original rows of observed
stars. These arrays are:

* ``star_id``: identifiers of the observed stars, if supplied.
* ``mass_single``: mass of a single star or the primary of a binary.
* ``mass_binar``: secondary mass (``NaN`` if the star is never matched
  to a binary).
* ``mass_bss``: mass estimate assuming that the star is a blue straggler star.
  See :ref:`bss_identification`.
* ``single_prob``, ``binar_prob`` and ``bss_prob`` are the fractions of retained
  models that classify the star as single, binary or BSS. They sum to one for
  each star.

Each mass is reported as a median in :math:`M_\odot` with its standard deviation in the
corresponding ``_std`` array, e.g. ``mass_single_std``.
Stars with incomplete photometry receive ``NaN`` for masses and probabilities.

The figure below shows these properties for the members of NGC 2682. The parameters were
fixed at the posterior medians listed in :ref:`synthetic_observed`. Each star is
assigned its most probable class, and the circle sizes are proportional to its mass:
``mass_single`` for single systems, ``mass_single + mass_binar`` for binary systems, and
``mass_bss`` for BSSs.

.. figure:: ../_static/stellar_props.webp
    :width: 60%
    :align: center



.. _cluster_data:

Cluster properties
------------------

By default, each entry in the ``props["cluster"]`` dictionary contains the median, 16th
and 84th percentiles, in that order, across the retained models.

* ``binar_fr`` and ``N_bss``: the :ref:`binary fraction and number of BSSs
  <cluster_bfr_bss>` for the observed cluster.
* ``M_obs`` and ``M_phot``: total masses of the observable and unobserved
  systems, respectively.
* ``M_evol`` and ``M_dyn``: masses lost through stellar evolution
  and dynamical effects, respectively.
* ``M_actual``: present-day mass of the cluster (equals ``M_obs + M_phot``).
* ``M_init``: total initial mass (equals ``M_actual + M_evol + M_dyn``).

All :ref:`cluster masses <cluster_mass>` are in :math:`M_\odot`. The mass
identities hold for each model. The separately computed medians need not add up.

The figure below shows an example of the mass budget of an open cluster (NGC 2682). The
actual mass :math:`M_a` holds about 17% of the initial mass :math:`M_i`, and the
observed members only about 10%: most of the initial mass was lost, more of it
through dynamical effects than through stellar evolution.

.. figure:: ../_static/cluster_masses.webp
    :width: 100%
    :align: center






.. _synthetic_models:

Astrophysical models
********************

The models below are selected when :ref:`creating the object <ref_create_synth>` and
apply to every synthetic cluster it generates. Unlike the :ref:`fundamental parameters
<ref_generate_synth>`, they are not fitted.

.. list-table::
    :header-rows: 1

    * - Argument
      - Meaning
      - Options
      - Default
    * - ``isochs_model``
      - Service that produced the :ref:`isochrones <isochrone_models>`
      - ``PARSEC``, ``MIST``, ``BASTI``
      - Required
    * - ``IMF_name``
      - :ref:`Initial mass function <synthetic_imf>` of single and primary stars
      - ``salpeter_1955``, ``kroupa_2001``, ``chabrier_2014``
      - ``chabrier_2014``
    * - ``gamma``
      - :ref:`Mass-ratio distribution <mass_ratio_distribution>` of binary systems
      - ``D&K``, ``fisher_stepped``, ``fisher_peaked``, ``raghavan``, or a float
        ``> -1``
      - ``D&K``
    * - ``ext_law``
      - :ref:`Extinction law <extinction_law>` that converts :math:`A_V` to
        extinction in the filters
      - ``CCMO``, ``GAIADR3``
      - ``CCMO``
    * - ``DR_distribution``
      - :ref:`Distribution of the differential reddening <dr_models>` among stars
      - ``foreground``, ``internal``
      - ``foreground``

``DR_distribution`` is the exception: it can be changed after the object is created
(see :ref:`dr_models`).


.. _isochrone_models:

Isochrone models
================

Theoretical isochrones contain the luminosity and temperature of stars of different
masses at a given age and metallicity.

The ``isochs_model`` argument (see :ref:`ref_create_synth`) selects the isochrone
service that produced the files. Currently, **ASteCA** supports three services. They
differ in how they store metallicity and age:

- `PARSEC <http://stev.oapd.inaf.it/cgi-bin/cmd_3.7>`_ can store multiple
  metallicities and ages per file
- `MIST <https://waps.cfa.harvard.edu/MIST/>`_ stores multiple ages at one metallicity
- `BASTI <http://basti-iac.oa-abruzzo.inaf.it/isocs.html>`_ stores one metallicity
  and age per file

The figure compares the three models at solar metallicity in the Gaia EDR3 photometric
system. The largest differences occur at the low-mass end.

.. figure:: ../_static/isoch_models.webp
    :align: center


.. _synthetic_imf:

Initial mass function
=====================

An `initial mass function`_ (IMF) describes the distribution of stellar masses at birth.
These are used to draw the masses of single stars and the primary stars of binaries.
The secondary masses are drawn from a mass-ratio distribution (see
:ref:`mass_ratio_distribution`).

The ``IMF_name`` argument selects the IMF from which stellar masses are drawn. The
current options are:

- ``salpeter_1955`` (`Salpeter 1955`_),
- ``kroupa_2001`` (`Kroupa 2001`_), and 
- ``chabrier_2014`` (`Chabrier et al. 2014`_; the default)

.. figure:: ../_static/IMFs.webp
    :align: center

To request another IMF or report a problem loading isochrones, please open an
`issue <https://github.com/asteca/ASteCA/issues/new>`_.




Binary systems
==============

**ASteCA** models binary systems following an equation that relates the probability of
binarity to the stellar mass, as shown below. Two parameters in this equation determine
the final binary population: ``bf_min`` and ``bf_amp`` which are responsible for
setting the probability that a system is binary.
For those systems, the fixed ``gamma`` parameter controls the distribution of companion
masses (see :ref:`mass_ratio_distribution`).


.. _multiplicity_fraction:

Multiplicity fraction
---------------------

For a primary mass :math:`m_1` in solar masses, the probability of generating
a binary system is

.. math::

    P_b(m_1) = b_{\min} + b_{\rm amp} \frac{m_1}{1.4+m_1}

(clipped at unity) The probability rises from ``bf_min`` in the low-mass
limit to ``bf_min + bf_amp`` in the high-mass limit. It reaches
``bf_min + bf_amp / 2`` at :math:`m_1=1.4\,M_\odot`.

The defaults ``bf_min=0.09`` and ``bf_amp=0.94`` approximate the mass-dependent
multiplicity fraction presented in
`Offner et al. (2023, Fig 1 and Table 1)`_, seen as a dashed line in the figure
below. Their fraction includes higher-order multiples, which **ASteCA** models as
binaries.

.. figure:: ../_static/binar_distr.webp
    :scale: 35%
    :align: center

You can fit either or both parameters, or fix them at other values.
For instance, ``[bf_min=0.5, bf_amp=0.0]`` give every system a 50%
probability of being binary regardless of primary mass, while setting ``[bf_min=0.0,
bf_amp=0.0]`` produces only single stars.

See :ref:`cluster_bfr_bss` for the binary fraction inferred
for an observed cluster.


.. _mass_ratio_distribution:

Mass-ratio distribution
-----------------------

For each binary system, **ASteCA** draws the ratio of secondary to primary mass,
:math:`q=m_2/m_1 \leq 1`, from the distribution shown below which depends on a single
parameter called ``gamma`` (fixed when creating the object):

.. math::

    f(q) \propto q^{\gamma(m_1)}

The default value is ``gamma="D&K"`` which makes the exponent depend on primary mass
(:math:`m_1`), following `Duchene & Kraus (2013, Table 1 and Fig. 3)`_.
The other options are independent of the primary mass. These are the two
distributions of `Fisher et al. (2005, Table 3)`_ (``gamma="fisher_stepped"`` and
``gamma="fisher_peaked"``) and the distribution of
`Raghavan et al. (2010, Fig. 16, left)`_ (``gamma="raghavan"``).

The figure below shows the four options.

.. figure:: ../_static/qdist_mass.webp
    :align: center

The Duchene & Kraus distribution (top row) increases steadily towards :math:`q=1`, as
most of the primary masses drawn from the IMF are below :math:`0.6\,M_{\odot}`, where
its exponent is largest. The Raghavan distribution (top row) is closer to uniform
except for its peak at :math:`q\approx1`.
The Fisher distributions (bottom row) favor :math:`q` values close to unity (i.e.:
secondary masses that are similar to the primary masses)

The user can also select a numeric value ``gamma > -1``, which will be used as an
exponent in the power-law function :math:`f(q) \propto q^{\gamma}`. The figure below
shows this distribution for three ``gamma`` values:

.. figure:: ../_static/qdist_unif.webp
    :align: center

Here ``gamma=0`` means a uniform distribution, ``gamma=-0.25`` favors low-mass
companions, and ``gamma=2`` favors high-mass companions.







.. _extinction_law:

Extinction law
==============

The ratio of total to selective extinction :math:`R_V` relates visual extinction
to the color excess through

.. math::

    R_V = A_V / E(B-V)

The extinction law converts the visual extinction of each star to extinction
in the selected filters. The ``ext_law`` argument selects one of two laws.

- ``CCMO`` (default) uses the model by `Cardelli, Clayton & Mathis (1989)`_ with
  updated near-UV coefficients from `O'Donnell (1994)`_. The implementation was
  adapted from an `IDL Astronomy User's Library`_ script. It requires the
  :ref:`effective wavelengths <ref_create_synth>` of the filters.
- ``GAIADR3`` uses the color-dependent main-sequence coefficients from
  `Gaia's (E)DR3`_ for :math:`G` and :math:`G_{\rm BP}-G_{\rm RP}`.
  It requires no effective wavelengths and supports only this one color.

.. important::

    ``Rv`` can be fitted only with the ``CCMO`` law.
    The ``GAIADR3`` coefficients assume a single extinction curve
    (:math:`R_V \simeq 3.1`) and the value of ``Rv`` has thus no effect with this law.

The figure below shows a comparison of the extinction laws implemented in **ASteCA**.
Left panel: the ``CCMO`` law showing the normalized extinction curve
:math:`A(\lambda)/A_V` as a function of inverse wavelength for different values of
:math:`R_V`.
Right panel: ``GAIADR3`` color-dependent extinction law for main-sequence stars,
applicable only to Gaia mission photometry, showing the variation of :math:`A_G/A_V`
with intrinsic :math:`BP-RP` color for different extinction values. The grey regions are
outside the range where the coefficients were fitted (:math:`-0.06<(BP-RP)_0<2.5`):
the solid lines show the (clamped) values used by **ASteCA**, the dotted lines the
extrapolated polynomials.

.. figure:: ../_static/ext_law.webp
    :align: center

There are dedicated packages like `dustapprox`_, `dust_extinction`_ or `extinction`_
that can handle the extinction coefficients generation. If you want to use a
different extinction model, please drop me an `email <mailto:gabrielperren@gmail.com>`_.


.. _dr_models:

Differential reddening
======================

The ``DR_distribution`` model determines how the differential reddening parameter
:math:`DR` affects the variable extinction among stars. It is related to the general
absorption :math:`A_V` and the absorption of a given star  :math:`A_i`, as:

.. math::

   A_i = A_V + f_i\, DR, \qquad 0 \le f_i \le 1

where :math:`f_i` is a per-star random fraction. Defined this way, :math:`A_V` is the
**minimum** or **blue edge**
absorption in the cluster and :math:`A_V + DR` is the maximum. Every star has
:math:`A_V \le A_i \le A_V + DR`.

The ``foreground, internal`` models differ only in how :math:`f_i` is distributed. That
distribution models the geometry of the dust, which in turn sets what :math:`DR` means
physically. The figure below shows the geometry of the two models.

.. figure:: ../_static/dr_models_geometry.webp
    :align: center


``internal``: the stars are mixed with dust inside the cluster, behind a uniform
foreground screen (usually in young clusters that still contain gas and dust).
The screen adds :math:`A_V` to every member, and the
cluster is a sphere of radius :math:`R` filled with dust of uniform density, with the
stars distributed uniformly through it. :math:`DR` is the absorption through the
centre of the cluster, from front to back, so a star with a path :math:`\ell_i` of
dust in front of it has :math:`f_i = \ell_i / 2R`. For stars uniformly distributed in
the sphere this gives

.. math::

   p(f) = \frac{3}{2}\left(1 - f^2\right), \qquad 0 \le f \le 1

which is sampled exactly from a uniform random number :math:`u \sim \mathcal{U}(0, 1)`
as :math:`f = 2 \sin\left(\arcsin(u) / 3\right)`.

.. raw:: html

   <details class="derivation">
   <summary><i>Derivation of p(f) and of the sampling formula</i></summary>

Seen side-on, a line of sight at a projected distance :math:`\rho` from the centre of
the cluster crosses the sphere along a *chord*, the segment of the line that lies inside
the sphere. From the right triangle formed by :math:`\rho`, half the chord :math:`h`
and the radius :math:`R`, the length of the chord is

.. math::

   2h = 2\sqrt{R^2 - \rho^2}

which goes from :math:`2R` (the full diameter) through the centre (:math:`\rho = 0`)
to zero at the edge of the cluster (:math:`\rho = R`).

.. figure:: ../_static/dr_internal_chord.webp
    :align: center

A star at a depth :math:`\ell` behind the front surface of the cluster, measured along
its line of sight, can only lie on a line of sight whose chord is at least :math:`\ell`
long:

.. math::

   2\sqrt{R^2 - \rho^2} \ge \ell
   \quad \Longleftrightarrow \quad
   \rho^2 \le R^2 - \ell^2/4

Seen face-on, these lines of sight fill a disk centred on the cluster, of radius
:math:`\sqrt{R^2 - \ell^2/4}` and area :math:`\pi(R^2 - \ell^2/4)`. The disk covers the
whole cluster at :math:`\ell = 0`, and shrinks to its central line of sight at
:math:`\ell = 2R`. The stars are distributed uniformly in the volume, so along each
line of sight they are distributed uniformly in depth. The layer of the cluster between
the depths :math:`\ell` and :math:`\ell + d\ell` has then a volume
:math:`\pi(R^2 - \ell^2/4)\,d\ell`, and a number of stars proportional to it. With
:math:`\ell = 2Rf` this gives :math:`p(f) \propto 1 - f^2`, and normalizing
(:math:`\int_0^1 (1 - f^2)\,df = 2/3`):

.. math::

   p(f) = \frac{3}{2}\left(1 - f^2\right)

The most probable value is :math:`f = 0`: the stars just behind the front surface,
present on every line of sight and reddened only by the foreground screen, set a sharp
blue edge at :math:`A_V`. The probability drops to zero at :math:`f = 1`, which is only
reached at the back of the cluster on its central line of sight, so very few stars are
close to the maximum absorption :math:`A_V + DR`. The mean of the distribution is
:math:`\bar{f} = 3/8` (see :ref:`mean_extinction`) and its standard deviation
:math:`\sqrt{19/320} \approx 0.24`.

To sample :math:`f` (inverse transform sampling), its cumulative distribution

.. math::

   F(f) = \int_0^f \frac{3}{2}\left(1 - t^2\right) dt = \frac{3f - f^3}{2}

is set equal to a uniform random number :math:`u`, which gives the cubic equation
:math:`f^3 - 3f + 2u = 0`. The substitution :math:`f = 2\sin\theta` together with the
identity :math:`\sin 3\theta = 3\sin\theta - 4\sin^3\theta` turns it into
:math:`\sin 3\theta = u`, so that

.. math::

   f = 2 \sin\left(\arcsin(u) / 3\right)

For :math:`u \in [0, 1]` this gives :math:`\theta \in [0, \pi/6]` and
:math:`f \in [0, 1]` (the other two roots of the cubic fall outside of this range). The
sampling is exact, with no rejection step or tabulated values, and requires a single
uniform random number per star.

.. raw:: html

   </details>
   <br>

``foreground``: the cluster contains no dust, and each star takes the absorption of a
patchy foreground screen along its own line of sight. The model samples the
distribution of extinctions without modeling spatial correlations. It uses a
normal distribution truncated at :math:`\pm 3\sigma`, between :math:`A_V` and
:math:`A_V + DR`:

.. math::

   f \sim \mathcal{N}\!\left(\mu=\tfrac{1}{2},\, \sigma=\tfrac{1}{6}\right),
   \quad \text{truncated to } [0, 1]

which is sampled through the inverse cumulative distribution of the normal.

Each synthetic star draws its own :math:`f`. The figure below shows the two
distributions of :math:`f` (left), the absorption they
produce for :math:`A_V=0.5` and :math:`DR=1` (middle, shaded range
:math:`[A_V, A_V+DR]`), and both models with the same mean and standard
deviation (right, see :ref:`mean_extinction`).

.. figure:: ../_static/dr_models_distr.webp
    :align: center

In the CMDs shown below, the blue edge of the ``internal`` sequence follows the
isochrone at :math:`A_V` and spreads redwards from there up to the maximum
(:math:`A_V + DR`) absorption. The ``foreground`` stars gather around the isochrone at
:math:`A_V + DR/2`, and few of them come close to either limit.

.. figure:: ../_static/dr_models_cmd.webp
    :align: center





.. _bss_identification:

Blue straggler identification
=============================

The
:py:meth:`Synthetic.derive_properties() <asteca.Synthetic.derive_properties>`
method identifies blue straggler candidates (BSS) in the CMD. By default,
a star must be brighter than the turn-off magnitude and bluer than the color
limit shown below.

.. math::

    m < m_{\rm TO}, \qquad
    c < \min\left(c_{\rm obs,5},\, c_{\rm TO} - 0.05\,\mathrm{mag}\right).

Here :math:`c_{\rm obs,5}` is the fifth percentile of observed colors near
:math:`m_{\rm TO}` (keeps the region from extending into the observed
main sequence). The ``0.05`` color offset separates the region from the
isochrone.

The turn-off point :math:`(c_{\rm TO}, m_{\rm TO})` is measured on
the isochrone at :math:`A_V + f_5\,DR`, where :math:`f_5` is the fifth
percentile of the sampled :ref:`differential reddening fractions <dr_models>`.
This places the turn-off near the blue edge of the bulk of the stars.
The fraction of retained models in which a star falls in the BSS region, shown in the
figure below, gives its ``bss_prob``.

.. figure:: ../_static/bss_region.webp
    :scale: 50%
    :align: center

To supply a manual turn-off point, set
``turn_off=(color, magnitude, stddev_color, stddev_magnitude)``. In this case
each model uses the sampled turn-off color directly as the color limit, without
the percentile cut or the 0.05 mag offset.

Given their position in the CMD, BSSs masses (``mass_bss``) must be estimated using
**young** isochrones. **ASteCA** uses the isochrones of the
main grid with :math:`\log_{10}(t/\mathrm{yr}) \leq 7`. If the main grid does not
contain these ages, the user must supply a file or directory of young
(:math:`\log_{10}(t/\mathrm{yr}) \leq 7`) isochrones via the ``isochs_young_path``
argument (same service and photometric system as for the main grid). If no young
isochrones are available, the BSS masses can not be estimated and ``mass_bss`` is
``NaN`` for all stars.





.. _cluster_bfr_bss:

Cluster binary fraction and BSS count
=====================================

The fraction of observed systems classified as binary (``binar_fr``) and the
number classified as BSSs (``N_bss``) are estimated from the stellar properties
(see :ref:`cluster_data`). Only stars with complete photometry enter
these calculations. A star in the BSS region is excluded from the binary count.

All stars in a model share its fundamental parameters, so the spread across
models reflects uncertainty in those parameters. The **mean** of the model
binary fractions equals the mean of the stellar ``binar_prob`` values. The
**mean** BSS count equals the sum of the stellar ``bss_prob`` values. These
identities need not hold for the medians returned by default.

.. important::

    The inferred binary fraction depends strongly on the assumed
    :ref:`multiplicity_fraction`. When ``bf_min`` and ``bf_amp`` are fixed
    ``binar_fr`` largely reflects that assumption and provides little independent
    information.


.. _cluster_mass:

Cluster mass estimation
=======================

The
:py:meth:`Synthetic.derive_properties() <asteca.Synthetic.derive_properties>`
method estimates
the present-day mass from the simulated population. It uses the age,
metallicity and ambient density ``rho_amb`` to estimate the initial mass and the losses
due to stellar evolution and dissolution. The user can alternatively supply a value for
the ``rho_amb`` parameter, as well as modify the Galactic potential
and disruption via the  ``galaxy_potential`` and ``disruption`` parameters.


**Initial mass**

The total initial mass of a cluster, :math:`M_{i}`, is the mass of the cluster at the
moment of its formation. It can thus be split into several parts:

.. math::
    :label: eq_Mi1

    M_{i} = M_{a} + \Delta M_{evol}(t) + \Delta M_{dyn}(t)

where :math:`M_{a}` is the actual mass, and :math:`\Delta M_{evol}(t)` &
:math:`\Delta M_{dyn}(t)` are the masses **lost** via stellar evolution and
dynamical effects (or *dissolution*), respectively.


**Actual mass**

The actual mass, :math:`M_{a}`, is the mass of the cluster at the present time.
It can be represented as:

.. math::
    :label: eq_Mia

    M_{a} = M_{obs} + M_{phot}

where :math:`M_{obs}` is the observed mass and :math:`M_{phot}` is the mass unobserved
due to photometric effects (i.e: the stars fainter than the maximum observed
magnitude).

The difference between :math:`M_{i}` and :math:`M_{a}` is the mass lost via stellar
evolution and dynamical effects, which are the two main processes that cause the mass of
a cluster to decrease over time.


**Observed mass**

The observed mass, :math:`M_{obs}`, is estimated from the observable synthetic
systems. Before any correction for the number of generated systems,

.. math::

    M_{obs} = \sum_{i}^{N} \left(m_{1,i} + m_{2,i}\right)

where :math:`N` is the number of generated systems and :math:`m_{1,i}` and
:math:`m_{2,i}` are their primary and secondary masses. Single stars contribute
zero secondary mass to this sum.


**Photometric mass**

The synthetic cluster is the observable part of a larger simulated cluster. Its stars
are drawn from the IMF restricted to the mass range of the isochrone points brighter
than the maximum magnitude, and those that remain brighter than it after the binarity,
extinction and differential reddening are kept. The photometric mass :math:`M_{phot}`
is the mass of the members of the simulated cluster that are not observed:

* the drawn stars that were not kept (fainter than the maximum magnitude), and
* the stars of the IMF outside of that mass range that they represent and that are
  still alive (i.e.: below the maximum mass of the isochrone), obtained by
  integrating the IMF, plus the expected mass of their binary companions.

If fewer stars than observed could be generated, both :math:`M_{obs}` and :math:`M_
{phot}` are scaled by the ratio of the number of observed stars to the number of
generated stars.


**Evolutionary mass loss**

The mass lost via stellar evolution, :math:`\Delta M_{evol}(t)`, is due to the fact that
stars lose mass as they evolve.


**Dynamical mass loss**

The mass lost via dynamical effects, :math:`\Delta M_{dyn}(t)`, is due to the fact that
stars can be ejected from the cluster due to interactions with other stars or with the
tidal field of the Galaxy.


.. raw:: html

   <details class="derivation">
   <summary><i>Derivation of the initial mass and mass losses</i></summary>

The :math:`M_{obs}` and :math:`M_{phot}` values are obtained directly from the
synthetic clusters generated by :py:meth:`asteca.Synthetic.derive_properties`. The
:math:`M_{a}` value is then obtained via Eq. :eq:`eq_Mia`.

Following `Lamers et al. (2005)
<https://www.aanda.org/articles/aa/abs/2005/37/aa2241-04/aa2241-04.html>`_ Eq. 7,
the initial mass can be estimated via:

.. math::
    :label: eq_Mi2

    M_i \simeq \left\{ M_a^{\gamma} + \frac{\gamma t}{t_0} \right\}^{1/\gamma} \mu_{\text{evol}}(Z, t)^{-1}

where :math:`M_{a}` is the actual mass, :math:`t` is the cluster's age,
:math:`\mu_{\text{evol}}(Z, t)` is the "*fraction of the initial mass of the cluster that
would have remained at age t, if stellar evolution would have been the only mass
loss mechanism*", :math:`{\gamma}` is a constant, and :math:`t_{0}` is "*a constant that
depends on the tidal field of the particular galaxy in which the cluster moves and on
the ellipticity of its orbit*".

The :math:`\gamma` constant is usually set to 0.62 (`Boutloukos & Lamers 2003
<https://academic.oup.com/mnras/article/338/3/717/1458721>`_) and the
:math:`\mu_{\text{evol}}(Z, t)` parameter can be estimated using a 3rd degree polynomial
as shown in
`Lamers, Baumgardt & Gieles (2010) <http://adsabs.harvard.edu/abs/2010MNRAS.409..305L>`_,
Table B2. That table covers :math:`0.0004 \leq Z \leq 0.02`. **ASteCA**
interpolates its coefficients linearly in :math:`\log_{10} Z` and uses the
nearest tabulated metallicity outside this range. This affects
:math:`M_{i}`, :math:`\Delta M_{evol}` and :math:`\Delta M_{dyn}`.

That polynomial fits the remaining mass fraction :math:`\mu` of stars *plus* stellar
remnants. In their Eq. 1, the fraction of each type of remnant ejected from the
cluster by its kick velocity is subtracted from it:

.. math::

    \mu_{\text{evol}} = \mu - f_{kick}^{BH} \mu_{BH} - f_{kick}^{NS} \mu_{NS} -
    f_{kick}^{WD} \mu_{WD}

where :math:`\mu_{BH}`, :math:`\mu_{NS}` and :math:`\mu_{WD}` are the mass fractions
(relative to :math:`M_i`) of black holes, neutron stars and white dwarfs.
**ASteCA** uses :math:`f_{kick}^{BH} = f_{kick}^{NS} = f_{kick}^{WD} = 0`, i.e.: all
remnants are assumed to be retained in the cluster (as in the BM03 models of
Lamers, Baumgardt & Gieles 2010, Appendix A1), and thus
:math:`\mu_{\text{evol}} = \mu`.

The dissolution parameter :math:`t_0` of a cluster is the hypothetical dissolution
time-scale of a cluster of 1 :math:`M_{\odot}` and is related to the disruption time
:math:`t_{dis}` (defined as the time when 5% of the initial number of stars remain in
the cluster; `Baumgardt & Makino 2003 <https://academic.oup.com/mnras/article/340/1/227/1126410>`_) via:

.. math::

    t_{dis} = t_{0} M_i^{\gamma}

Furthermore, :math:`t_0` is expected to depend on the ambient density
:math:`\rho_{amb}` at the location of the clusters in the Galaxy as:

.. math::

    t_{0} = C_{env} (1-\epsilon) 10^{-4\gamma} \rho_{amb}^{-1/2}

where :math:`C_{env}` is a constant set to 810 Myr (`Lamers, Gieles & Portegies Zwart 2005
<https://www.aanda.org/articles/aa/abs/2005/01/aa1476/aa1476.html>`_),
:math:`\epsilon` is the eccentricity of the orbit, and :math:`\rho_{amb}` is the ambient
density which depends on the adopted gravitational potential field.

Following `Angelo et al. (2023)
<https://ui.adsabs.harvard.edu/abs/2023MNRAS.522..956A/abstract>`_, **ASteCA** uses by
default :math:`\epsilon=0.08` and estimates :math:`\rho_{amb}` as:

.. math::

    \rho_{\text{amb}} = \frac{1}{4\pi G} \nabla^2 \left[ \phi_B(r) + \phi_D(\rho, z) + \phi_H(r) \right]

where :math:`\phi_B(r),\, \phi_D(\rho, z),\, \phi_H(r)` are the bulge, disc and halo
potentials, respectively (see Eqs 8, 9 and 10 of the Angelo et al. article to see how
these are modeled). The user can also use a custom :math:`\rho_{\text{amb}}` value,
bypassing this estimation.

Plugging these values into Eq :eq:`eq_Mi2`, we can obtain an estimate of :math:`M_{i}`.


With :math:`M_{i}` estimated, we can then obtain :math:`M_{evol}` through the
:math:`\mu_{\text{evol}}(Z, t)` parameter as:

.. math::

    \Delta M_{evol}(t) = M_{i}  \times [1 - \mu_{\text{evol}}(Z, t)]

Finally, the last remaining mass is the dynamical mass (mass lost via dynamical
effects) which we estimate simply inverting Eq :eq:`eq_Mi1` as:

.. math::

    \Delta M_{dyn}(t) = M_{i} - M_{a} - \Delta M_{evol}(t)

.. raw:: html

   </details>


.. _numba: https://numba.pydata.org/
.. _initial mass function: https://en.wikipedia.org/wiki/Initial_mass_function
.. _Cardelli, Clayton & Mathis (1989): https://ui.adsabs.harvard.edu/abs/1989ApJ...345..245C
.. _O'Donnell (1994): https://ui.adsabs.harvard.edu/abs/1994ApJ...422..158O
.. _Gaia's (E)DR3: https://www.cosmos.esa.int/web/gaia/edr3-extinction-law
.. _dustapprox: https://mfouesneau.github.io/dustapprox/
.. _dust_extinction: https://dust-extinction.readthedocs.io/
.. _extinction: https://extinction.readthedocs.io/en/latest/
.. _IDL Astronomy User's Library: https://github.com/wlandsman/IDLAstro
.. _Salpeter 1955: https://ui.adsabs.harvard.edu/abs/1955ApJ...121..161S
.. _Kroupa 2001: https://ui.adsabs.harvard.edu/abs/2001MNRAS.322..231K/
.. _Chabrier et al. 2014: https://ui.adsabs.harvard.edu/abs/2014ApJ...796...75C
.. _Duchene & Kraus (2013, Table 1 and Fig. 3): https://doi.org/10.1146/annurev-astro-081710-102602
.. _Fisher et al. (2005, Table 3): https://doi.org/10.1111/j.1365-2966.2005.09193.x
.. _Raghavan et al. (2010, Fig. 16, left): https://doi.org/10.1088/0067-0049/190/1/1
.. _Offner et al. (2023, Fig 1 and Table 1):
   https://ui.adsabs.harvard.edu/abs/2023ASPC..534..275O
