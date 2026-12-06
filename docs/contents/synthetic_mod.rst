.. _synthetic_module:

Synthetic module
################

The :py:class:`asteca.Synthetic` class allows generating synthetic clusters from:

1. A :py:class:`asteca.Isochrones` object
2. A dictionary of fundamental parameters
3. A :py:class:`asteca.Cluster` object (optional)

The handling of a :py:class:`asteca.Synthetic` object is explained in detail in the sub-sections
that follow.


.. _ref_defining:

Defining the object
*******************

To instantiate a :py:class:`asteca.Synthetic` object you need to pass the
:obj:`isochs` object previously generated, as explained in the
:ref:`isochrones_module` section.

.. code-block:: python

    # Synthetic clusters object
    synthcl = asteca.Synthetic(isochs)

This will perform the required initial processing of the theoretical isochrones
loaded in the :obj:`isochs` object to define a :obj:`synthcl` object. The processing
involves tabulating an `initial mass function`_ (IMF), setting the distributions for 
the binary systems' mass ratio, defining the extinction law, and selecting the
differential reddening model.

The basic example above uses the default values for these processes, but
they can be modified by the user at this stage via their arguments. These arguments
are (see :py:class:`asteca.Synthetic`):

.. code-block:: console

    def_params       : Default values for the fundamental parameters
    seed             : Random seed
    IMF_name         : Initial mass function
    gamma            : Distribution for the mass ratio of the binary systems
    ext_law          : Extinction law
    DR_distribution  : Model for the differential reddening


The ``def_params`` argument is explained in :ref:`ref_generating`. The ``seed``
argument fixes the random values used to generate the synthetic clusters (IMF masses,
binary systems, differential reddening, photometric uncertainties), so that the same
parameters always produce the same synthetic cluster for a given
:py:class:`asteca.Synthetic` object. If it is not given, a random seed is used.
The remaining arguments are explained in more detail in the following sub-sections.




Initial mass function
=====================

The ``IMF_name`` argument selects the IMF from which the masses of the synthetic
stars are drawn. It must be one of those available in :py:class:`asteca.Synthetic`,
i.e. `Salpeter (1955)`_, `Kroupa (2001)`_, or
`Chabrier et al. (2014)`_ (the default value). Their distributions are shown in the
figure below:

.. figure:: ../_static/IMFs.webp
    :align: center


If you need to use a different IMF, please drop me an
`email <mailto:gabrielperren@gmail.com>`_ or open an
`issue <https://github.com/asteca/ASteCA/issues/new>`_ in the code's repository.





Binary systems
==============

The ``gamma`` argument (:math:`\gamma`) defines the distribution of the mass ratio for
the binary systems. The mass ratio is the ratio of secondary masses (:math:`m_2`)
to primary masses (:math:`m_1`) in binary systems, written as
:math:`q=m_2/m_1\,(\leq 1)`. As with the IMF, the :math:`q` distribution is fixed, not
fitted, to improve the performance. The :math:`q` distribution is usually defined
as a power-law, where ``gamma`` or :math:`\gamma` is the exponent or power:

.. math::

    f(q) \approx q^{\gamma(m_1)}

Here, :math:`f(q)` is the distribution of :math:`q` (the mass-ratio) where 
:math:`\gamma(m_1)` means that the value of :math:`\gamma` depends on the primary mass
of the system (this dependence is only true for the `Duchene & Kraus (2013)`_
distribution, see below).

The default selection is ``gamma=D&K``, with ``D&K`` meaning the primary mass-dependent
distribution by `Duchene & Kraus (2013)`_ (see their Table 1 and Figure 3). Their
exponents are given for ranges of primary masses: :math:`\gamma=4.2` below
:math:`0.1\,M_{\odot}`, :math:`0.4` for :math:`0.1-0.6\,M_{\odot}`, :math:`0.3` for
:math:`0.6-1.4\,M_{\odot}`, :math:`-0.5` for :math:`1.4-6.5\,M_{\odot}`, and :math:`0`
(uniform) above :math:`6.5\,M_{\odot}`. To avoid the jumps in the mass ratios (and in
the photometry of the binary systems) of an exponent that changes abruptly at the limits
of these ranges, ASteCA places each value at the center of its range in
:math:`\log_{10}(m_1)` (at :math:`0.1\,M_{\odot}` for the lowest range):
:math:`0.1, 0.245, 0.917, 3.02` and :math:`10.2\,M_{\odot}`, and interpolates
:math:`\gamma` linearly in :math:`\log_{10}(m_1)` between them (it is constant below the
first and above the last). The exponent then differs from the tabulated value inside
each range, e.g.: :math:`\gamma\approx2.5` for :math:`m_1=0.15\,M_{\odot}`.
The user can also select between the two distributions by `Fisher et al. (2005)`_ (stepped
``gamma=fisher_stepped`` and peaked ``gamma=fisher_peaked``, see their Table 3)
and `Raghavan et al. (2010)`_ (``gamma=raghavan``, see their Fig 16, left).
The figure below shows them, with the primary masses of the ``D&K`` distribution drawn
from the default IMF (``chabrier_2014``).

.. figure:: ../_static/qdist_mass.webp
    :align: center

The Fisher distributions (top row) favor :math:`q` values close to unity (i.e.:
secondary masses that are similar to the primary masses), the Raghavan distribution
(bottom row) is closer to uniform except for its peak at :math:`q\approx1`, and the
Duchene & Kraus distribution (bottom row) increases steadily towards :math:`q=1`, as
most of the primary masses drawn from the IMF are below :math:`0.6\,M_{\odot}`, where
its exponent is largest.

The user can also select a float value for ``gamma``, which will be used as an
exponent in the power-law function :math:`f(q) \approx q^{\gamma}`. The figure below
shows this distribution for three ``gamma`` (:math:`\gamma`) values, where ``gamma=0``
means a uniform distribution.

.. figure:: ../_static/qdist_unif.webp
    :align: center

Only the Duchene & Kraus distribution is primary-mass dependent. The Fisher and Raghavan
distributions, as well as the distributions set by the user via a float value for
``gamma``, are independent of mass values.

Each binary system of a synthetic cluster gets its own mass ratio, drawn from the
selected distribution given its primary mass.



.. _extinction_law:

Extinction law
==============

An extinction law is required to transform the extinction of the photometric system
used for the observed data (the same system used for the isochrones), into the standard
total visual absorption parameter :math:`A_V`. This is defined by the
``ext_law`` argument as one of either ``CCMO`` (default) or ``GAIADR3``:

- ``CCMO``: corresponds to the model by `Cardelli, Clayton & Mathis (1989)`_, with
  updated coefficients for near-UV from `O'Donnell (1994)`_. The implementation was
  adapted from an `IDL Astronomy User's Library`_ script.
- ``GAIADR3``: `Gaia's (E)DR3`_, color-dependent law (main sequence), only applicable
  to Gaia's photometry. If this law is selected, **ASteCA** assumes that the magnitude
  and first color used are Gaia's :math:`G` and :math:`BP-RP` respectively.

To load the :py:class:`asteca.Synthetic` object with the ``GAIADR3`` extinction
law, simply select it when instantiating the object:

.. code-block:: python

    # Synthetic clusters object
    synthcl = asteca.Synthetic(isochs, ext_law="GAIADR3")

While the ``CCMO`` law requires defining the effective lambdas for each filter
in the photometric system when defining the :py:class:`asteca.Isochrones` object
(see :ref:`isochrones_module`), the ``GAIADR3`` law does not require this data
as the extinction coefficients are already defined for Gaia's photometry.

.. important::

    While ``CCMO`` allows different ratio of total to selective extinction :math:`R_V`
    values (which means this parameter can even be fitted), the coefficients of
    ``GAIADR3`` were derived from a single extinction curve (:math:`R_V\approx 3.1`).
    Hence the ``Rv`` parameter has **no effect** when this law is used: it should be
    kept fixed, since fitting it would just return its prior. A warning is shown if the
    :py:class:`asteca.Synthetic` object is created with this law and a default
    ``Rv`` value different from ``3.1``. Please read the online documentation and its
    accompanying articles to learn more about this law's limitations.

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

The ``DR_distribution`` argument selects the model used for the differential
reddening (assuming :math:`DR>0`, see Section :ref:`ref_generating`). It accepts one
of two string values: ``foreground`` (the default) or ``internal``. The model can be
changed at any time by setting the ``DR_distribution`` attribute of the object,
without re-creating or re-calibrating it. It is used by all the methods that generate
synthetic clusters and by :py:class:`asteca.Sampler`, so the fit and the properties
derived from it always use the same model. For example, to
fit the same observed cluster with both models:

.. code-block:: python

    for model in ("foreground", "internal"):
        synthcl.DR_distribution = model
        sampler = asteca.Sampler(synthcl, priors)
        sampler.run()

Both models assign to each star :math:`i` the absorption

.. math::

   A_i = A_V + f_i\, DR, \qquad 0 \le f_i \le 1

where :math:`A_V` and :math:`DR` are the fitted parameters and :math:`f_i` is a per-star
random fraction. Defined this way, :math:`A_V` is the **minimum** or **blue edge**
absorption in the cluster and :math:`A_V + DR` the maximum. Every star has
:math:`A_V \le A_i \le A_V + DR`.

The models differ only in how :math:`f_i` is distributed. That distribution models
the geometry of the dust, which in turn sets what :math:`DR` means physically.
The figure below shows the geometry of the two models.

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
patchy foreground screen along its own line of sight (stars close together on the sky
get the same absorption, whatever their depth). The absorption of the screen follows a
normal distribution truncated at :math:`\pm 3\sigma`, between :math:`A_V` and
:math:`A_V + DR`:

.. math::

   f \sim \mathcal{N}\!\left(\tfrac{1}{2},\, \tfrac{1}{6}\right),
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


.. _initial mass function: https://en.wikipedia.org/wiki/Initial_mass_function
.. _Cardelli, Clayton & Mathis (1989): https://ui.adsabs.harvard.edu/abs/1989ApJ...345..245C
.. _O'Donnell (1994): https://ui.adsabs.harvard.edu/abs/1994ApJ...422..158O
.. _Gaia's (E)DR3: https://www.cosmos.esa.int/web/gaia/edr3-extinction-law
.. _dustapprox: https://mfouesneau.github.io/dustapprox/
.. _dust_extinction: https://dust-extinction.readthedocs.io/
.. _extinction: https://extinction.readthedocs.io/en/latest/
.. _IDL Astronomy User's Library: https://github.com/wlandsman/IDLAstro
.. _Salpeter (1955): https://ui.adsabs.harvard.edu/abs/1955ApJ...121..161S
.. _Kroupa (2001): https://ui.adsabs.harvard.edu/abs/2001MNRAS.322..231K/
.. _Chabrier et al. (2014): https://ui.adsabs.harvard.edu/abs/2014ApJ...796...75C
.. _Duchene & Kraus (2013): https://doi.org/10.1146/annurev-astro-081710-102602
.. _Fisher et al. (2005): https://doi.org/10.1111/j.1365-2966.2005.09193.x
.. _Raghavan et al. (2010): https://doi.org/10.1088/0067-0049/190/1/1





.. _ref_calibrating:

Calibrating
***********

The calibration process is applied after instantiating a :class:`asteca.Synthetic`
object, named here :obj:`synthcl` as described in the previous section. This process
is aimed at collecting data from an observed cluster loaded in
a :py:class:`asteca.Cluster` object (which we name here :obj:`my_cluster`, see
:ref:`cluster_module`).

The calibration is performed via the :py:meth:`asteca.Synthetic.calibrate` method:

.. code-block:: python

    # Synthetic cluster calibration
    synthcl.calibrate(my_cluster)


This will extract the following information from the observed cluster:

- Maximum observed photometric magnitude
- Number of observed stars with valid photometry (i.e.: excluding stars with ``nan``
  values in any of the magnitude or colors)
- Distribution of photometric uncertainties
- Hess diagram of the observed cluster, used by the likelihood of
  :py:class:`asteca.Sampler` (see :ref:`ref_binning`)

After the calibration, every synthetic cluster generated by
:py:meth:`asteca.Synthetic.generate` contains up to the same number of stars as
the observed cluster (with valid photometry), and the ``N_stars`` argument of that method
is ignored.

The algorithm employed by **ASteCA** is to simply transport the observed uncertainty
values in magnitude and color(s) to the generated synthetic stars. This way no
approximation to the distribution of photometric uncertainties is required.

This process is optional. The user can generate synthetic clusters
via the :py:meth:`asteca.Synthetic.generate` method (see :ref:`ref_generating`)
without calibrating the :obj:`synthcl` object. In this case, the synthetic
clusters will be generated with a given number of stars (which the user can select),
the maximum photometric magnitude allowed by the loaded isochrones, and no photometric
uncertainties added.

The following section explains how the synthetic clusters are generated, with or
without calibration.




.. _ref_generating:

Generating
**********

To generate synthetic clusters the user is required to pass a dictionary with
fundamental parameters to the :py:meth:`asteca.Synthetic.generate` method.
**ASteCA** currently requires eight parameters, related to the following intrinsic and
extrinsic cluster characteristics:

- :ref:`intrinsic_parameters`: metallicity (``met``), age (``loga``), and binarity
  (``alpha, beta``)
- :ref:`extrinsic_parameters`: distance modulus (``dm``) and extinction related parameters
  (extinction ``Av``, differential reddening ``DR``, ratio of total to selective
  extinction ``Rv``)

These eight parameters are described in more depth in the following sub-sections.
**ASteCA** also allows estimating a cluster's total mass as well as the member stars'
masses and binary and blue straggler probabilities. This process is optional and
requires both fundamental parameters and their STDDEVS; see
:ref:`post_process_parameters` for more details.

An example of the dictionary of parameters used for the generation of a synthetic
cluster is shown below, fed to a previously defined :obj:`synthcl` object:

.. code-block:: python

    # Fundamental parameters dictionary
    params = {
        "met": 0.0152,
        "loga": 8.0,
        "alpha": 0.0,
        "beta": 1.0,
        "Rv": 3.1,
        "DR": 0.0,
        "Av": 0.1,
        "dm": 8,
    }
    # Generate synthetic cluster.
    synth_clust = synthcl.generate(params, N_stars=2000)

which produces a synthetic CMD similar to the one shown below. Since the 
:obj:`synthcl` object was not calibrated against an observed cluster, no photometric
uncertainties have been added, and the maximum observed magnitude is the maximum allowed
by the loaded isochrones:

.. figure:: ../_static/synthplot.webp
    :scale: 35%
    :align: center


The returned ``synth_clust`` variable holds a ``numpy`` array with the synthetic
cluster data. The notebook :ref:`synth_ntbk` contains more information and examples
on how to generate and process synthetic clusters with **ASteCA**.


.. important::

    The :py:class:`asteca.Synthetic` class includes a ``def_params`` argument with
    a dictionary of default values for all the fundamental parameters. This means
    that the user could call ``synthcl.generate()`` with no ``params`` dictionary,
    and the method will still generate a synthetic cluster. This also allows the
    user to pass a ``params`` dictionary with only a few parameters
    (e.g.: ``params={"met": 0.02, "dm": 12.7}``), and the remaining parameters will
    inherit the default values. More details in :ref:`synth_ntbk`.



.. _intrinsic_parameters:

Intrinsic parameters
====================

The intrinsic parameters required to generate a synthetic stellar cluster are:
metallicity (``met``), age (``loga``), and total fraction of binary systems (controlled
by two parameters: ``alpha, beta``).

The metallicity can be modeled either as ``z`` or (logarithmic) ``FeH`` as
explained in the section :ref:`isochrones_module`. The age is always
modeled as the logarithmic age. The valid ranges for the metallicity and the logarithmic
age are inherited from the theoretical isochrone(s) loaded in the
:py:class:`asteca.Isochrones` object.

The fraction of binary systems in a synthetic cluster is determined by **ASteCA**
through  the ``alpha, beta`` parameters in the equation:

.. math::

    P_b(m_1) = \alpha + \beta \times \frac{m_1}{(1.4+m_1)}

where :math:`P_b(m_1)` is the probability that a star of (primary) mass :math:`m_1` is
part of a binary system. This equation comes from fitting the multiplicity fraction
presented in `Offner et al. (2023)`_ (see their Fig. 1 and Table 1). The multiplicity
fraction values in this work are primary mass dependent, meaning that larger masses
have much larger probabilities of being part of a binary (or higher order) system than
low mass stars.

The values ``alpha=0.09, beta=0.94`` produce a very reasonable fit to this multiplicity
fraction distribution:

.. figure:: ../_static/binar_distr.webp
    :scale: 35%
    :align: center

These are thus suggested as fixed values for the ``alpha, beta`` parameters. The user
can of course choose to fit either or both of them, or fix them to different values. For
example, fixing ``alpha=0.5, beta=0.0`` would produce a synthetic cluster with
approximately 50% of binary systems, distributed uniformly across masses 
(i.e.: not primary mass dependent).


.. _Offner et al. (2023): https://ui.adsabs.harvard.edu/abs/2023ASPC..534..275O



.. _extrinsic_parameters:

Extrinsic parameters
====================

The four extrinsic parameters are related to two external processes affecting stellar
clusters: their distance and the extinction associated with their line of sight. The
distance is quantified through the distance modulus (``dm``). The three remaining
parameters are linked to the extinction process: the extinction ``Av``, the ratio of
total to selective extinction ``Rv``, and the differential reddening ``DR``. If
``DR=0``, ``Av`` is the total extinction of all the cluster stars; if ``DR>0``, it is
the minimum extinction, and each star has an extinction between ``Av`` and ``Av+DR`` 
(see :ref:`dr_models`). The first two are related through the equation:

.. math::

    A_V = R_V \times E_{B-V}

The ``Rv`` parameter is only used by the ``CCMO`` extinction law; it has no effect when
the ``GAIADR3`` law is selected (see :ref:`extinction_law`).

Finally, the differential reddening parameter ``DR`` adds random scatter to the
absorption of the cluster stars. Each star receives an absorption between ``Av`` (the
minimum) and ``Av + DR`` (the maximum), distributed according to the model selected
with the ``DR_distribution`` argument of the :py:class:`asteca.Synthetic` object 
(:ref:`dr_models` for details).



.. _ref_generating_batch:

Generating in batches
=====================

Many synthetic clusters can be generated at once with the
:py:meth:`asteca.Synthetic.generate` method and the ``batch=True`` argument. It returns
a list with one synthetic cluster per set of parameters.

The parameters are passed as a dictionary with an array of values for each parameter,
all with the same length (the number of models). A single value is shared by all the
models, and the parameters not included take the default values of the
:obj:`synthcl` object, as in :py:meth:`asteca.Synthetic.generate`. For example, to
generate three synthetic clusters that only differ in their distance modulus:

.. code-block:: python

    params = {"met": 0.0152, "loga": 8.0, "Av": 0.1, "dm": [7.5, 8.0, 8.5]}
    synth_list = synthcl.generate(params, N_stars=2000, batch=True)

With `numba`_ installed, the whole batch is generated in a single compiled call, which
removes the Python overhead of generating each model separately (the gain is largest
for clusters with few stars). The batch is always generated in a single
thread.

.. important::

    **Without numba there is no speedup**: :py:meth:`asteca.Synthetic.generate` is
    called for each model, which is equivalent to (and as fast as) calling it in a
    loop. The code works the same in both cases.

The :py:class:`asteca.Sampler` class goes one step further: it generates the synthetic
clusters and evaluates their log-likelihoods in the same compiled call, optionally in
parallel threads, without returning the synthetic clusters (see
:ref:`sampler_module`). To fit the parameters with your own likelihood or sampler
instead, using batches generated with this method, see :ref:`own_lkl_sampler`.

.. _numba: https://numba.pydata.org/



.. _ref_get_isochrone:

Isochrone for plotting
======================

The theoretical isochrone associated to a synthetic cluster can be obtained with the
:py:meth:`asteca.Synthetic.get_isochrone` method, using the same dictionary of
fundamental parameters (the parameters not included take the default values of the
:obj:`synthcl` object, as in :py:meth:`asteca.Synthetic.generate`):

.. code-block:: python

    isoch_arr = synthcl.get_isochrone(params)

The ``isoch_arr`` array has shape ``(2, N)``. The first row is the magnitude and the
second row the color; ``N`` is the number of isochrone points kept after the maximum
magnitude cut. If the :obj:`synthcl` object was calibrated (see :ref:`ref_calibrating`),
the isochrone inherits the maximum magnitude of the observed cluster.

The isochrone is interpolated in metallicity and age, shifted by the distance modulus
``dm``, and moved by the extinction ``Av``. The method has two other arguments:

- ``color_idx``: ``0`` (default) returns the first color, ``1`` returns the second
  color (only if the :py:class:`asteca.Isochrones` object was defined with
  ``color2``)
- ``full_track``: if ``True``, return the full isochrone with no maximum mass cut

See the :ref:`synth_ntbk` and :ref:`paramfit_gof_ntbk` notebooks for examples.



.. _post_process_parameters:

Post-process parameters
***********************

**ASteCA** is able to estimate extra cluster and stellar parameters, assuming that
proper fundamental parameters have been obtained for the observed cluster.
All of them are obtained with the :py:meth:`asteca.Synthetic.cluster_properties`
method.

This method requires two dictionaries as input arguments: a ``model`` , which
contains fundamental parameters assigned to the observed cluster (however obtained), and
a ``model_std``, which contains the standard deviations
associated to each parameter in ``model``. These can be taken directly from the
:py:meth:`asteca.Sampler.summary` of a fit. Using these two dictionaries, the method generates synthetic clusters sampled from a normal distribution centered on
the ``model`` values with STDDEVs taken from the ``model_std`` values.

From these synthetic clusters the method estimates, for each observed star 
(see :ref:`stellar_data`):

- Its mass(es) assuming it is a single system, a binary system, and a BSS
- Its probability of being either of those systems

and for the cluster (see :ref:`cluster_data`):

- The total binary fraction and total number of BSS (:ref:`cluster_bfr_bss`)
- The initial, actual, and lost masses (:ref:`cluster_mass`)

The per-star values are stored under the ``stars`` key of the returned dictionary,
and the cluster values under the ``cluster`` key, e.g.:

.. code-block:: python

    # Estimate per-star and cluster properties
    props = synthcl.cluster_properties(model, model_std)

    # Per-star data
    stellar_data = props["stars"]

    # Cluster data
    cluster_data = props["cluster"]

The :ref:`post_process_ntbk` tutorial contains examples on how to perform these analyses.
The following sub-sections explain in more detail the methods used to estimate these parameters.






.. _stellar_data:

Stellar data
============

The ``stellar_data`` dictionary contains the following columns (keys):

- ``star_id``: IDs of the observed stars, only included if the observed
  :py:class:`asteca.Cluster` object contains them
- ``mass_single``: mass of the star [:math:`M_{\odot}`] if it is a single system, or
  of its primary star if it is a binary system
- ``mass_single_std``: STDDEV of ``mass_single``
- ``mass_binar``: mass of the secondary star [:math:`M_{\odot}`] if the star is a
  binary system. ``NaN`` if it is never matched to a binary system
- ``mass_binar_std``: STDDEV of ``mass_binar``
- ``mass_bss``: mass of the star [:math:`M_{\odot}`] if it is a BSS. ``NaN`` if
  ``isochs_young`` is not given
- ``mass_bss_std``: STDDEV of ``mass_bss``
- ``single_prob``: probability of being a single system
- ``binar_prob``: probability of being a binary system
- ``bss_prob``: probability of being a BSS

Stars with no valid photometry are assigned ``NaN`` values.

The :py:meth:`asteca.Synthetic.cluster_properties` method first generates ``N_models``
synthetic clusters sampled from the ``model`` and ``model_std`` dictionaries. 
For each observed star the method finds the closest synthetic star in each of
these synthetic clusters, as well as the closest point on each young isochrone, if
given.

.. note::

    BSSs are not described by the synthetic clusters: they behave as younger, more
    massive stars. To estimate the ``mass_bss`` values, an :py:class:`asteca.Isochrones`
    object (same photometric system and ``log(age)<=7``) must be passed to
    :py:meth:`asteca.Synthetic.cluster_properties` via its ``isochs_young`` argument.
    If ``isochs_young`` is not provided, all ``mass_bss`` values are stored as ``NaN``.
    A description of how BSSs are identified is given in the section
    :ref:`bss_identification`.

A given observed star ``i`` will thus be assigned three arrays of masses of ``N_models``
length each:

.. code-block:: python

    observed_star_i = {
        m1_array: [0.5, 1.01, 0.32, ...],  # N_models estimates for the primary mass
        m2_array: [0.15, 0.69, NaN, ...],  # N_models estimates for the secondary mass
        m3_array: [1.46, NaN, 2.79, ...],  # N_models estimates for the BSS mass
    }

where:

- ``m1_array``: primary mass values of the closest synthetic stars to
  ``observed_star_i`` in each of the ``N_models`` synthetic clusters,
- ``m2_array``: secondary mass values of those same synthetic stars. If a given closest
  synthetic star is a single system, then the secondary mass value assigned
  will be ``NaN``.
- ``m3_array``: BSS mass values of the closest points on the young isochrones to
  ``observed_star_i`` (``Nan`` if ``isochs_young`` was not provided).

By taking the median and the STDDEV of these arrays we obtain an estimate of the
masses as well as their uncertainties for each observed star, i.e.:

.. code-block:: python

    observed_star_i = {
        mass_single: 0.73, mass_single_std: 0.09,
        mass_binar: 0.32,  mass_binar_std: 0.01,
        mass_bss: 2.68,    mass_bss_std: 0.21,
    }

(the total mass of the observed star, if considered to be binary, can be estimated
as ``m_tot = mass_single + mass_binar``).

The probabilities are obtained by
classifying the star in each synthetic cluster, and counting the number of synthetic
clusters that assign it to each class. In a given synthetic cluster the star is:

- a BSS, if it falls in the BSS region of that synthetic cluster (see
  :ref:`bss_identification`),
- otherwise a binary system, if its closest synthetic star is a binary system,
- otherwise a single system.

The ``bss_prob``, ``binar_prob`` and ``single_prob`` values are the fractions of the
synthetic clusters that assign the star to each of these classes, and thus add up to
``1``.

The estimation of the total binary fraction and number of BSSs in the cluster is
described in :ref:`cluster_bfr_bss`.






.. _bss_identification:

Blue stragglers
---------------

The BSS region of the CMD is defined as the region above the cluster's turn-off
point and bluer than the main sequence. In **ASteCA** this region is defined by a
single point: it contains the stars that are both bluer and brighter than

.. code-block:: python

    bss_point = [min(to_col_obs, to_col - 0.05), to_mag]

where the turn-off point ``(to_col, to_mag)`` is estimated by ASteCA for each of the
synthetic clusters sampled by :py:meth:`asteca.Synthetic.cluster_properties`, and
shifted slightly in color to detach the region from the isochrone.

The ``bss_prob`` value of each observed star is the fraction of sampled
synthetic clusters for which the star falls inside the BSS region, shown in the
figure below.

.. figure:: ../_static/bss_region.webp
    :scale: 50%
    :align: center

The turn-off point can also be manually set via the ``turn_off`` argument of
:py:meth:`asteca.Synthetic.cluster_properties`, as
``(color, magnitude, stddev_color, stddev_magnitude)``. In this case one point per
sampled synthetic cluster is drawn from a normal distribution with these means and
STDDEVs, and each one is used as given to define the BSS region.








.. _cluster_data:

Cluster data
============

The ``cluster_data`` dictionary contains the following columns (keys). The first two are
related to the binary fraction and number of BSSs in the cluster (see
:ref:`cluster_bfr_bss`):

- ``binar_fr``: total binary fraction (fraction of the observed stars
  classified as binary systems)
- ``N_bss``: total number of BSSs (number of observed stars found in the BSS region)

the remaining keys describe the cluster's mass (all use [:math:`M_{\odot}`] units,
see :ref:`cluster_mass`):

- ``M_obs``: observed mass (sum of the masses of the observed stars)
- ``M_phot``: photometric mass (mass of the faint members that are not observed)
- ``M_actual``: actual (present day) mass (``= M_obs + M_phot``)
- ``M_init``: initial mass of the cluster
- ``M_evol``: mass lost via stellar evolution
- ``M_dyn``: mass lost via dynamical effects (dissolution)

Each value is given as its ``(median, 16th, 84th)`` percentiles across the sampled
synthetic clusters (integers for ``N_bss``: the closest values of the synthetic
clusters).



.. _cluster_bfr_bss:

Cluster binary fraction and BSSs
--------------------------------

**Binary fraction**

The generation of synthetic binary systems is handled through the
``alpha, beta`` parameters as explained in :ref:`intrinsic_parameters`.
These parameters can be fixed to given values (e.g.:
``alpha=0.09, beta=0.94`` to mimic the Offner et al. (2023) multiplicity fraction
distribution), or they can be fitted, to obtain values that more closely match the
observed cluster's binary system distribution.

There is thus no *total binary fraction* parameter used when generating synthetic
clusters. This value is estimated by the
:py:meth:`asteca.Synthetic.cluster_properties` method using the same classification
of the observed stars that gives their probabilities (see :ref:`stellar_data`).
Each sampled synthetic cluster classifies an observed star as a binary system if its
closest synthetic star is a binary system and it is outside of the BSS region of that
synthetic cluster. The binary fraction of a sampled synthetic cluster is then the
fraction of the observed stars that it classifies as binary
systems. Stars in the BSS region are not counted as binary systems, so that the most
probable BSSs do not inflate the binary fraction.

The ``binar_fr`` value is given as the ``(median, 16th, 84th)`` percentiles of these
per-model fractions. Since all the stars of a sampled synthetic cluster share the same
fundamental parameters, its spread includes their uncertainty. The mean of the
per-model fractions is equal to the mean of the ``binar_prob`` values of the observed
stars.

.. important::

    The binary fraction mostly reflects the binary fraction of the models, which
    ``alpha`` and ``beta`` set. If these parameters are fixed rather than fitted,
    ``binar_fr`` largely repeats that assumption. It is a real measurement only when
    both parameters are fitted.

**Blue stragglers**

The total number of BSSs in the cluster is returned as ``N_bss``. For each sampled
synthetic cluster, it is the number of observed stars that
fall in its BSS region (see :ref:`bss_identification`). The ``N_bss`` value is given
as the ``(median, 16th, 84th)`` percentiles of these per-model numbers, as integers
(the closest values of the sampled synthetic clusters). Its spread includes the
uncertainty in the fundamental parameters, which move the turn-off point and thus the
BSS region. The mean of the per-model numbers is equal to the sum of the ``bss_prob``
values of the observed stars.





.. _cluster_mass:

Cluster mass
------------

**ASteCA** is able to estimate different masses for an observed cluster via the
:py:meth:`asteca.Synthetic.cluster_properties` method. This method uses the position
of the observed cluster, as well as the sampled synthetic clusters, to estimate the
initial mass of
the cluster, the actual mass, and the mass lost via stellar evolution and dynamical
effects.

The initial mass is the mass of the cluster at the moment of its formation, while the
actual mass is the mass of the cluster at the present time. The difference between these
two masses is the mass lost via stellar evolution and dynamical effects, which are the
two main processes that cause the mass of a cluster to decrease over time. The mass lost
via stellar evolution is due to the fact that stars lose mass as they evolve, while the
mass lost via dynamical effects is due to the fact that stars can be ejected from the
cluster due to interactions with other stars or with the tidal field of the Galaxy.

The total initial mass of a cluster, :math:`M_{i}`, can thus be split in
several parts, as follows:

.. math::
    :label: eq_Mi1

    M_{i} = M_{a} + \Delta M_{evol}(t) + \Delta M_{dyn}(t)

where :math:`M_{a}` is the actual mass, and :math:`\Delta M_{evol}(t)` & 
:math:`\Delta M_{dyn}(t)` are the masses **lost** via stellar evolution and
dynamical effects (or *dissolution*), respectively. The actual mass :math:`M_{a}` can be
further split as:

.. math::

    M_{a} = M_{obs} + M_{phot}

where :math:`M_{obs}` is the observed mass and :math:`M_{phot}` is the mass unobserved
due to photometric effects (i.e: the stars fainter than the maximum observed
magnitude). Both are obtained from the synthetic cluster generated for each model. The
observed mass :math:`M_{obs}` is the sum of the masses of its stars:

.. math::

    M_{obs} = \sum_{i}^{N} \left(m_{1,i} + m_{2,i}\right)

where :math:`N` is the number of stars in the synthetic cluster (equal to the number
of observed stars), and :math:`m_{1,i}` and :math:`m_{2,i}` are the primary and
secondary masses of each star (:math:`m_{2,i}=0` for single stars).

The synthetic cluster is the observable part of a larger simulated cluster. Its stars
are drawn from the IMF restricted to the mass range of the isochrone points brighter
than the maximum magnitude, and those that remain brighter than it after the binarity,
extinction and differential reddening are kept. The photometric mass :math:`M_{phot}`
is the mass of the members of the simulated cluster that are not observed:

* the drawn stars that were not kept (fainter than the maximum magnitude), and
* the stars of the IMF outside of that mass range that they represent and that are
  still alive (i.e.: below the maximum mass of the isochrone), obtained by
  integrating the IMF,

plus the expected mass of their binary companions. If fewer stars than observed could
be generated, both :math:`M_{obs}` and :math:`M_{phot}` are scaled by the ratio of
the number of observed stars to the number of generated stars.


Following `Lamers et al. (2005)
<https://www.aanda.org/articles/aa/abs/2005/37/aa2241-04/aa2241-04.html>`_ Eq. 7,
the initial mass can be estimated via:

.. math::
    :label: eq_Mi2

    M_i \simeq \left\{ M_a^{\gamma} + \frac{\gamma t}{t_0} \right\}^{1/\gamma} \mu_{\text
    {evol}}(Z, t)^{-1}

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
Table B2.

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
With this value we can then obtain :math:`M_{evol}` through the
:math:`\mu_{\text{evol}}(Z, t)` parameter as:

.. math::

    \Delta M_{evol}(t) = M_{i}  \times [1 - \mu_{\text{evol}}(Z, t)]

Finally, the last remaining mass is the dynamical mass (mass lost via dynamical
effects) which we estimate simply using Eq :eq:`eq_Mi1` as:

.. math::

    \Delta M_{dyn}(t) = M_{i} - M_{a} - \Delta M_{evol}(t)

These masses are computed for each of the ``N_models`` synthetic clusters generated
by :py:meth:`asteca.Synthetic.cluster_properties`, whose fundamental parameters are
sampled from the ``model`` and ``model_std`` dictionaries. The resulting distributions
thus take the uncertainties in the fundamental parameters into account. By default the
method returns their ``(median, 16th, 84th)`` percentiles; the full distributions are
returned with ``return_arrays=True``. The observed, photometric and actual masses do not
depend on the cluster's position; if neither the ambient density (``rho_amb``) nor the
cluster's coordinates are available, the initial, evolutionary and dynamical masses are
``NaN``. The parameters of the Galaxy's potential and of the cluster's disruption can be
changed via the ``galaxy_potential`` and ``disruption`` arguments.





.. _cmd_overlap:

Goodness of fit
***************

The likelihood used by :py:class:`asteca.Sampler` (see :ref:`plr`) compares synthetic
clusters for the *same* observed cluster, but its value can not be compared across
clusters: even a perfect model gives :math:`d>0`, by an amount that depends on the
number of stars and on the binning. To assess whether a synthetic cluster (e.g.: the
one generated with the best fit parameters) is a good representation of the observed
cluster, use the :py:meth:`asteca.Synthetic.cmd_overlap` method:

.. code-block:: python

    D, D_std = synthcl.cmd_overlap(best_fit_params)

It generates the synthetic cluster with ``synthcl.generate(best_fit_params)``, compares
it with the observed cluster used to calibrate the :obj:`synthcl` object (see
:ref:`ref_calibrating`), and returns:

.. math::

    D = 1 - \frac{2\,K_{os}}{K_{oo} + K_{ss}}

where :math:`K_{os}` is the mean of a Gaussian kernel over all the pairs of observed
and synthetic stars, and :math:`K_{oo}` and :math:`K_{ss}` are its means over the pairs
of *distinct* observed stars and of distinct synthetic stars. For two stars separated by
:math:`(\Delta G, \Delta C)` in magnitude and color the kernel is:

.. math::

    k = \exp\left[-\frac{1}{4}\left(\frac{\Delta G^2}{h_G^2} +
    \frac{\Delta C^2}{h_C^2}\right)\right]

with :math:`h_G=0.3` and :math:`h_C=0.075` mag by default. :math:`D` is the squared
difference between the observed and synthetic CMD densities, both smoothed with the
kernel widths, normalized so that :math:`D=0` means the same distribution and
:math:`D=1` means no overlap. ``D_std`` is the approximate standard deviation of
:math:`D` for a correct model (a synthetic cluster drawn from the same distribution as
the observed one), i.e.: the size of the fluctuations expected by chance. It decreases
with the number of stars (e.g.: ~0.1 for 50 stars).

.. figure:: ../_static/cmd_overlap.webp
    :align: center

The left and center panels show the observed cluster of the :ref:`paramfit_gof_ntbk`
notebook with the synthetic clusters generated with its fitted parameters, and with a
distance modulus larger by 0.5 mag. The ellipse shows the kernel widths, i.e.: the
scale at which the two CMDs are compared. The right panel shows :math:`D` versus the
distance modulus offset for the full observed cluster, and for random subsamples of 50
and 200 of its stars (mean and standard deviation of 30 subsamples each). Its minimum
is slightly above ``0`` as no model is a perfect description of a real cluster.

As the kernel widths are fixed and stars are never compared with themselves, :math:`D`
can be compared across clusters with any number of stars: a correct model gives
:math:`D=0` on average, and a given mismatch gives on average the same :math:`D` (the
three curves of the right panel overlap). Only the fluctuations grow for fewer stars.
These can make :math:`D` negative, which simply means a match within the noise: the
values are not clipped to ``0``, as this would bias them upwards for small clusters.

In tests with simulated clusters :math:`D\leq 0.25` was found to be a reasonable
general threshold for a good fit (a stricter one can be used for clusters with many
stars). A warning is shown when :math:`D>0.25` and :math:`D>3\,D_{std}`, i.e.: when the
value is also too large to be a chance fluctuation of a correct model.

Notes:

- The same kernel widths must be used for all the clusters whose :math:`D` values are
  compared
- :math:`D` is dominated by the most populated regions of the CMD: sparse field
  contaminants barely affect it, but neither do mismatches in sparse regions (e.g.: a
  turn-off or a few giants)
- Both clusters must contain at least ``10`` stars (with valid photometry, for the
  observed one), otherwise a ``ValueError`` is raised
- For large clusters (more than ~550 observed and synthetic stars) the sums over the
  pairs of stars are computed on a grid, which is much faster (e.g.: ~20 ms instead of
  ~600 ms for 4,000 stars) and gives the same values within 0.1 ``D_std``
