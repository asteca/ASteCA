.. _sampler_module:

Sampler module
##############

The :py:class:`asteca.Sampler` class estimates the fundamental parameters of an
observed cluster. It takes a calibrated :py:class:`asteca.Synthetic` object, which
generates the synthetic clusters, compares them to the observed cluster with the
:ref:`plr` (see :ref:`sampler_lkl`), and samples the posterior distribution of the
parameters given their priors (see :ref:`sampler_priors`).

The method is a Sequential Monte Carlo (SMC) sampler adapted from the `pocoMC`_
package (see :ref:`sampler_method`). No extra packages are required.

The likelihood is fixed: it is the one the sampler was tested with (the
``temperature="auto"`` rule was calibrated with a previous version of its binning, see
:ref:`sampler_temperature`). To use a different likelihood or distance, or a
different sampler, see :ref:`own_lkl_sampler`.


Defining and running the sampler
================================

The fitted parameters and their priors are given as a dictionary. A ``(min, max)``
value is a uniform prior (see :ref:`sampler_priors` for other distributions). The
parameters not included keep the default values of the ``synthcl`` object:

.. code-block:: python

    # Calibrate the Synthetic object with the observed cluster
    synthcl.calibrate(my_cluster)

    priors = {
        "met": (0.01, 0.02),
        "loga": (7.0, 9.5),
        "dm": (8.0, 10.5),
        "Av": (0.0, 2.0),
    }
    sampler = asteca.Sampler(synthcl, priors)
    sampler.run()

The run ends when the particles sample the posterior and the posterior samples
contain the equivalent of at least ``n_total`` independent distinct points (``256`` by
default, see :ref:`sampler_stop`). Calling :py:meth:`asteca.Sampler.run` again
with a larger ``n_total`` continues the run. The ``n_effective`` and ``n_active``
arguments set the number of particles (``256`` and ``128`` by default). In our tests
(100 simulated and 50 real clusters, with ``n_total=512``) these values took a little
more than half the time of twice as many particles, with the same accuracy and
uncertainties, while halving them again made the uncertainties too small.

The ``max_time`` argument of :py:meth:`asteca.Sampler.run` sets a maximum run time in
seconds, checked between iterations. A run stopped by it sets the ``timed_out``
attribute to ``True`` and issues a warning (a strong one if the particles did not yet
sample the posterior, as the posterior samples are then reweighted from a tempered
distribution and can be strongly biased). Calling :py:meth:`asteca.Sampler.run` again
continues the run, with a new time budget. As the number of iterations depends on the
speed of the machine, a run stopped by ``max_time`` is not reproducible with the same
seed.

The sampler inherits the ``seed`` of the ``synthcl`` object, which also fixes the
random sampling of its synthetic clusters, so setting that seed is enough to make the
results reproducible.


.. _sampler_priors:

Priors
------

Each prior is either the ``(min, max)`` limits of a uniform distribution, or
``(dist, min, max)``: a frozen continuous distribution of `scipy.stats`_ truncated to
``[min, max]``. The truncated distribution is renormalized to its probability mass in
that range, so that the evidence (``logz``) is correct, and the initial particles are
drawn from it with its inverse CDF. Both forms can be mixed:

.. code-block:: python

    from scipy import stats

    priors = {
        "loga": (6.0, 10.1),
        "dm": (11.2, 11.6),
        "Av": (0.0, 5.0),
        # [Fe/H] (isochrones loaded with 'z_to_FeH') from a radial gradient
        "met": (stats.norm(loc=-0.06 * (R_GC - 8.2), scale=0.15), -1.0, 0.5),
        # Half-normal prior that favors small differential reddening values
        "DR": (stats.norm(loc=0.0, scale=1.0), 0.0, 5.0),
    }
    sampler = asteca.Sampler(synthcl, priors)

The limits are always required, also for distributions with an unbounded support
(e.g.: ``stats.norm``): they must be finite and valid values of the parameter (within
the isochrones' ranges for ``met`` and ``loga``, non negative for ``Av`` and ``DR``,
etc.), exactly as for the uniform priors, since every value proposed by the sampler
must be a valid synthetic cluster. If the support of the distribution is narrower
than ``[min, max]`` (e.g.: ``stats.beta``), its support is used. A distribution with
no probability mass in ``[min, max]`` raises an error.

Results are identical for the same seed with a ``(min, max)`` prior and with
``(stats.uniform(min, max - min), min, max)``. The density of each distribution is
evaluated in every MCMC step: in our tests a normal prior on ``met`` and ``DR``
took ~2-5% of the run time (~1% for uniform priors), more than compensated by the
narrower posteriors, which needed fewer likelihood evaluations.


Faster runs
-----------

The particles are evaluated in batches. With `numba <https://numba.pydata.org/>`__
installed, the synthetic clusters of a batch and their log-likelihoods are obtained in
a single compiled call, which removes the Python overhead of each model (the gain is
largest for clusters with few stars). The results are the same, except that the
log-likelihoods differ by about ``1e-13`` without numba (the lnGamma function is
evaluated with scipy instead of the C library): the samples are in practice the same,
and their weights equal to that precision.

.. important::

    **Without numba there is no speedup**: the synthetic clusters are generated and
    evaluated one at a time. The code works the same in both cases.

The models of each batch are also distributed among numba's threads: each thread
generates the synthetic clusters of its models and evaluates their log-likelihoods,
which also speeds up clusters with many stars, where the cost of each model is
dominated by the actual computation. The number of threads is set with the
``n_threads`` argument (ignored if numba is not installed). By default
(``n_threads=None``) numba's own setting is used, which is one thread per logical CPU
unless changed with the ``NUMBA_NUM_THREADS`` environment variable (set before
importing ``asteca``) or with ``numba.set_num_threads()``; ``n_threads`` can not be
larger than ``NUMBA_NUM_THREADS``. With ``n_threads=1`` the models are evaluated
serially. On CPUs with simultaneous multithreading (hyper-threading), using one thread
per physical core instead (e.g.: ``n_threads=4`` on a 4-core, 8-thread CPU) can be
faster.

.. code-block:: python

    # Evaluate the models in four threads
    sampler = asteca.Sampler(synthcl, priors, n_threads=4)

If several fits are run at the same time, give each one a fraction of the CPU cores
so that they do not compete for them. Each thread needs several models per batch to
be used efficiently, so ``n_active`` (the size of the batches) should be larger than
the number of threads.


.. _sampler_summary:

Results
=======

The :py:meth:`asteca.Sampler.summary` method returns the median, mean, main mode,
standard deviation, and 16th and 84th percentiles of each fitted parameter, as
dictionaries that can be passed directly to other methods. It also returns the same
statistics for the mean extinction of the cluster stars (``A_mean``, see
:ref:`mean_extinction`), and a ``diagnostics`` dictionary for the run:

- ``ess_unique``: effective sample size (ESS) of the distinct importance weighted
  posterior samples, i.e.: the number of independent samples they are equivalent to.
  Identical samples are merged first: resampling and rejected MCMC moves produce
  copies of the same point, which would otherwise count as independent samples.
  The run continues until it reaches the ``n_total`` value passed to
  :py:meth:`asteca.Sampler.run` (``256`` by default, see :ref:`sampler_stop`)

See :py:meth:`asteca.Sampler.summary` for the interpretation of each value.

A warning is issued for each parameter whose posterior piles up against a limit of
its prior (more than ``10%`` of the posterior within ``1%`` of the width of the prior
from it): the prior is probably too narrow, and the statistics of that parameter are
truncated. Limits at the lowest valid value of a parameter (e.g.: ``Av=0`` or
``DR=0``) are not checked, as a posterior piled up there is expected (e.g.: a cluster
with little extinction). At the limits of the isochrone grid (``met, loga``) the
warning says that the solution may lie outside the grid.

The ``mode`` is the maximum of a kernel density estimate of the 1D posterior (reflected
at the prior limits). A warning is issued for each parameter whose posterior has a
second mode (e.g.: a young and an old solution): a secondary peak of the density,
separated from a higher one by a valley below ``50%`` of its height, whose basin (the
part of the density between the lowest points that separate it from higher peaks)
holds more than ``20%`` of the posterior. A warning is also issued if the density at
the median is less than ``40%`` of that at the mode: the median then falls between
separate modes, or on a flat tail far from the peak. In both cases the median, mean
and percentiles do not describe a single solution. Inspect
the posterior of that parameter (e.g.: with a corner plot of
:py:meth:`asteca.Sampler.posterior`) before using them. A moderately skewed posterior,
where the mode, median and mean differ, does not trigger it (e.g.: the density at the
median of an exponential distribution is ``50%`` of that at its mode); only a strongly
skewed one, with a long flat tail, can.

.. code-block:: python

    summ = sampler.summary()
    print(summ["median"], summ["std"], summ["diagnostics"]["ess_unique"])

    # Per-star and cluster properties from the fitted solution
    props = synthcl.cluster_properties(summ["median"], summ["std"])

The posterior samples are returned by :py:meth:`asteca.Sampler.posterior`, with their
importance weights, or resampled to equally weighted samples with ``resample=True``
(e.g.: for a corner plot). The columns follow the order of the ``priors`` dictionary,
stored in the ``names`` attribute.

After a run, the object also stores the best solution found (``best_params``) and its
distance (``best_dist``, see :ref:`plr`), the number of iterations (``n_iter``) and
likelihood calls (``n_calls``), the log-evidence estimate (``logz``), which can be
used to compare models fitted to the same observed cluster, and whether the run was
stopped by ``max_time`` (``timed_out``). The effective sample size
of the posterior samples is returned by :py:meth:`asteca.Sampler.summary`.

The distance ``best_dist`` can not be compared across observed clusters. To assess
whether the fitted synthetic cluster is a good representation of the observed one,
the goodness of fit :math:`D` of :py:meth:`asteca.Synthetic.cmd_overlap` (see
:ref:`cmd_overlap`) is computed at the end of each run for the synthetic cluster
generated with the posterior medians, with a warning if the fit is poor. It is stored
in the ``D`` and ``D_std`` attributes and returned in the ``diagnostics`` of
:py:meth:`asteca.Sampler.summary`. Call :py:meth:`asteca.Synthetic.cmd_overlap`
directly for other parameters (e.g.: ``best_params``) or kernel widths.

See the :ref:`paramfit_sampler_ntbk` tutorial for a complete example.


.. _mean_extinction:

Mean extinction
---------------

When the differential reddening ``DR`` is fitted, ``Av`` is the *minimum* extinction
of the cluster stars and ``Av + DR`` the maximum (see :ref:`dr_models`). The observed
CMD constrains the mean extinction of the stars much better than its split into
``Av`` and ``DR``: a ``DR`` that is too large is compensated by an ``Av`` that is too
low, so the posteriors of both parameters are anti-correlated. In our tests, fitting
``DR`` to simulated clusters generated with ``DR=0`` gave a spurious ``DR`` of about
``0.2`` (larger for clusters with few stars) and an ``Av`` about ``0.1`` mag too low,
while the mean extinction was unbiased.

The mean extinction of the stars is:

.. math::

    \langle A\rangle = A_V + \bar{f}\,DR

where :math:`\bar{f}` is the mean fraction of ``DR`` received by the stars, which
depends on the differential reddening model: ``0.5`` for ``foreground`` and ``0.375``
for ``internal`` (the means of the distributions of the fractions :math:`f` described
in :ref:`dr_models`). When ``DR`` is fitted, this is
a more robust value to report than ``Av``.

Its statistics are returned by :py:meth:`asteca.Sampler.summary` in the ``A_mean``
key (``median, mean, mode, std, p16, p84``), using the differential reddening model
of the run:

.. code-block:: python

    summ = sampler.summary()
    A = summ["A_mean"]
    print(f"<A> = {A['median']:.2f} (+{A['p84'] - A['median']:.2f} / -{A['median'] - A['p16']:.2f})")

The value is obtained for each posterior sample, and its statistics from those values.
Combining the percentiles of ``Av`` and ``DR`` instead gives a wrong (too wide)
interval, because the two parameters are anti-correlated. If ``Av`` or ``DR`` were not
fitted their default values are used, so :math:`\langle A\rangle` is equal to ``Av``
if ``DR`` was fixed to ``0`` (the default).


.. _cmd_overlap:

Goodness of fit
===============

What it is
----------

The goodness of fit is measured by the CMD overlap :math:`D` between the observed
cluster and a synthetic cluster:

.. math::

    D = 1 - \frac{2\,K_{os}}{K_{oo} + K_{ss}}

where :math:`K_{os}` is the mean of a Gaussian kernel over all the pairs of observed
and synthetic stars, and :math:`K_{oo}` and :math:`K_{ss}` are its means over the pairs
of *distinct* observed stars and of distinct synthetic stars. For two stars separated by
:math:`(\Delta M, \Delta C)` in magnitude and color the kernel is:

.. math::

    k = \exp\left[-\frac{1}{4}\left(\frac{\Delta M^2}{h_M^2} +
    \frac{\Delta C^2}{h_C^2}\right)\right]

where :math:`h_M` and :math:`h_C` are the kernel widths. :math:`D` is the squared
difference between the observed and synthetic CMD densities, both smoothed with the
kernel, normalized so that :math:`D=0` means the same distribution and :math:`D=1`
means no overlap.

:math:`D` is returned together with :math:`D_{std}`, the approximate standard deviation
of :math:`D` for a correct model (a synthetic cluster drawn from the same distribution
as the observed one), i.e.: the size of the fluctuations expected by chance.

Why it is needed
----------------

The likelihood distance :math:`d` minimized by :py:class:`asteca.Sampler` (see
:ref:`plr`) tells *which* synthetic cluster best matches the observed one, but not
*whether* that best match is a good one:

- :math:`d` is a relative measure: it only ranks models for the *same* observed
  cluster. Even a perfect model gives :math:`d>0`, by an amount that depends on the
  number of stars and on the binning, so no value of :math:`d` separates good from bad
  fits, and its values can not be compared across clusters.
- The sampler always returns a best fit and a posterior, even when no model describes
  the observed cluster (e.g.: the isochrones or the extinction law are not adequate for
  it, or the member list is strongly contaminated). The likelihood gives no sign of
  this.

:math:`D` is instead an absolute measure: its values can be compared across clusters
and against a fixed threshold.

How to use its values
---------------------

As the kernel widths are fixed and stars are never compared with themselves, :math:`D`
can be compared across clusters with any number of stars: a correct model gives
:math:`D=0` on average, and a given mismatch gives on average the same :math:`D`. Only
the fluctuations, measured by :math:`D_{std}`, grow for fewer stars. These can make
:math:`D` negative, which simply means a match within the noise: the values are not
clipped to ``0``, as this would bias them upwards for small clusters.

The two values answer different questions: :math:`D` tells how large the mismatch is,
and :math:`D_{std}` tells whether a value that large could be due to chance. In tests
with simulated clusters :math:`D\leq 0.25` was found to be a reasonable general
threshold for a good fit (a stricter one can be used for clusters with many stars). A
fit is considered poor, and a warning is shown, when :math:`D>0.25` **and**
:math:`D>3\,D_{std}`, i.e.: when the value is above the good fit threshold and also too
large to be a chance fluctuation of a correct model. The second condition prevents
false alarms for clusters with few stars, where a correct model can give large values
of :math:`D` by chance.

The kernel widths set the scale at which the CMDs are compared, so the same values must
be used for all the clusters whose :math:`D` values are compared. :math:`D` is
dominated by the most populated regions of the CMD: sparse field contaminants barely
affect it, but neither do mismatches in sparse regions (e.g.: a turn-off or a few
giants).

Example
-------

.. figure:: ../_static/cmd_overlap.webp
    :align: center

The image shows an observed cluster (blue circles) and two synthetic clusters (orange
circles) generated with its fitted parameters, and with a distance modulus larger by 0.5
mag (left and center plots, respectively). The right panel shows :math:`D` versus the
distance modulus offset from the fitted value, for the same observed cluster (the
vertical dotted line marks the offset of the center panel). Its minimum is slightly
above ``0`` as no model is a perfect description of a real cluster.

.. note::

    :py:meth:`asteca.Sampler.run` estimates :math:`D` and :math:`D_{std}`
    automatically at the end of every fit, for the synthetic cluster generated with the
    posterior medians. They are stored in the ``D`` and ``D_std`` attributes of the
    :py:class:`asteca.Sampler` object, and in the ``diagnostics`` returned by
    :py:meth:`asteca.Sampler.summary`.

    To assess any other synthetic cluster (e.g.: the one generated with the best fit
    parameters), use the :py:meth:`asteca.Synthetic.cmd_overlap` method:

    .. code-block:: python

        D, D_std = synthcl.cmd_overlap(best_fit_params)

    It generates the synthetic cluster with ``best_fit_params`` and compares it with
    the observed cluster used to calibrate the :obj:`synthcl` object (see
    :ref:`ref_calibrating`).



.. _own_lkl_sampler:

Using your own likelihood and sampler
=====================================

The :py:class:`asteca.Sampler` class uses a fixed likelihood (see :ref:`plr`). To use
a different likelihood or distance, or a sampler of your own choosing (see this list
of Python-based `MCMC and ABC packages`_), generate the synthetic clusters with
:py:meth:`asteca.Synthetic.generate` (with ``batch=True`` for samplers that evaluate
many models at once) and compare them with the observed
cluster in any way you see fit. For example:

.. code-block:: python

    synthcl.calibrate(my_cluster)
    names = ["loga", "dm", "Av"]

    def my_log_likelihood(x):
        # 'x' is an array of shape (N_models, N_params)
        synth_list = synthcl.generate(dict(zip(names, x.T)), batch=True)
        return np.array([my_lkl(my_cluster, synth) for synth in synth_list])

where ``my_lkl()`` is the user's function comparing the observed cluster with a
synthetic cluster, whose first rows are ``[mag, color, (color2)]`` (see
:ref:`ref_generating`). See the :ref:`paramfit_ntbk` notebook for a complete example
using a simple user-defined distance and the `pyABC`_ package, and the
:ref:`paramfit_emcee_ntbk` notebook for a user-defined likelihood and the `emcee`_
package.


Technical details
=================

This section describes the internals of the sampler and of its likelihood. It is
not needed to run a fit.


.. _sampler_method:

Method
------

The method is Sequential Monte Carlo (SMC), which moves a set of particles from the
prior to the posterior by slowly increasing the weight given to the likelihood, with
persistent sampling (`Karamanis & Seljak 2025`_): the particles of all the iterations
are combined with importance weights. The implementation is adapted from the
`pocoMC`_ package (`Karamanis et al. 2022a`_, `2022b`_), keeping only the parts used
here: bounded priors, persistent sampling, and MCMC moves whose proposals use a
Student-t distribution fitted to the particles in each iteration. The normalizing flow
of pocoMC, i.e.: the preconditioning of Preconditioned Monte Carlo, is not included (on
a CPU it is slow to train, and it gave the same results for this problem), so this is
not Preconditioned Monte Carlo but the SMC sampler that pocoMC runs with
``precondition=False``, with three changes: a different MCMC proposal, which fixes a
bug of pocoMC's Student-t fit and explores separate modes better, and two changes that
keep the posterior from resting on a few points copied many times: a minimum number of
MCMC steps in each iteration (see :ref:`sampler_moves` for both), and a stopping rule
that counts only distinct points (see :ref:`sampler_stop`).

The cloud-in-cell binning of the likelihood (see :ref:`ref_binning`), the minimum
number of MCMC steps and the stopping rule were selected with fits of 50 random UCC
clusters: compared with an integer binning (one bin per star) and with the MCMC move
and the stopping rule of pocoMC, they take about 1.25 times the total run time, and
every run has at least ~250 distinct posterior points, against a median of ~120 (and
as few as 8) before. These tests used pocoMC's MCMC proposal; the current one (see
:ref:`sampler_moves`) takes about 0.8 times its run time.


.. _sampler_temperature:

Temperature
-----------

The log-likelihood (see :ref:`sampler_lkl`) is divided by the ``temperature``. A value
of ``1`` gives the posterior of the Poisson likelihood ratio, while
values larger than ``1`` widen the posterior by a factor of about
``sqrt(temperature)``. The synthetic clusters are only an approximation of a real
cluster, and for clusters with many members a ``temperature`` of ``1`` gives
uncertainties that are too small: sources of uncertainty that are not included in the
likelihood, such as the random sampling of the synthetic clusters or the mismatch
between the models and the observed data, dominate in this case. For clusters with
few members, on the other hand, values larger than ``1`` give uncertainties that are
too large and worse fits.

With ``temperature="auto"`` (the default) the value is selected from the number
:math:`N` of stars in the observed cluster with valid photometry (the ``N_stars_obs``
value shown by :py:meth:`asteca.Synthetic.calibrate`, which is also the number of stars
of the synthetic clusters):

============================  ===============
:math:`N`                     ``temperature``
============================  ===============
:math:`N \leq 150`            1
:math:`150 < N \leq 400`      2
:math:`N > 400`               4
============================  ===============

If a second color is defined these values are doubled. The likelihood adds one Hess
diagram per color, and since both diagrams share the magnitude its range doubles: with
the values above the posteriors would be too narrow. With the doubled values the fits
of simulated clusters recover the coverage obtained with a single color, while an
independent second color (e.g.: ``U-B`` added to ``B-V``) still reduces the errors in
``loga, dm, met`` by about half.

If at most two parameters are fitted and :math:`N \leq 150`, the values are also
doubled. The rule was calibrated fitting about five parameters (``loga, dm, Av, met,
DR``), whose correlations (e.g.: of the age with the distance, the extinction and the
metallicity) widen the posterior of each one. When only one or two of them are fitted
and the rest are fixed, even at their correct values, the posterior of the age is
about half as wide while its errors are the same: for simulated clusters with
:math:`N \leq 150` its 16th-84th percentile range contained the true age for only
about 50% of them (about 83% when fitting five parameters). With twice the temperature
this rose to 65-69%, without changing the errors. With three or more fitted parameters,
or with more than ``150`` stars, no change was needed.

This is a **heuristic rule**, not derived from first principles: it was calibrated on
simulated clusters and checked on a set of real clusters, with the previous integer
binning of the likelihood (one bin per star), where the 16th-84th percentile range
contained the true values for about 83% of the simulated clusters with more than
``150`` stars. With the current cloud-in-cell binning (see :ref:`ref_binning`) the same
values give somewhat wider intervals (about 90%), i.e.: the uncertainties are
conservative. Halving the temperatures for more than ``150`` stars recovered the
previous coverage on two of three sets of simulated clusters, but fell to about 70% on
the third, so the values were kept.


.. _sampler_moves:

MCMC move
---------

In each iteration the sampler resamples ``n_active`` particles and moves them with
MCMC steps whose proposals use a Student-t distribution (3 degrees of freedom) fitted
to the particles, with location ``mu`` and scale matrix ``S`` (in the unbounded space
of the probit transform of the priors). At each step each particle makes,
independently:

- with probability 0.75, a preconditioned Crank-Nicolson (pCN) step: the proposal
  ``mu + sqrt(1 - sigma^2) (u - mu) + sigma sqrt(s) L z`` (``u``: current point,
  ``L L^T = S``, ``z`` standard normal, ``sigma`` the step size) is reversible with
  respect to the normal distribution ``N(mu, s S)``, with a random scale
  ``s ~ InvGamma(3/2, 3/2)`` drawn for each particle and step, so that the steps
  follow the heavy tails of the Student-t
- with probability 0.25, a small random-walk step ``u + 0.2 L z``, which moves
  particles where the pCN steps are rejected: those steps are often close to
  independent draws from the Student-t (``sigma`` near its maximum of 0.99), and a
  particle in a narrow posterior mode can stay at the same point for many steps

Each kind of step is a valid Metropolis-Hastings step for the posterior, and the choice
between them does not depend on the current point, so the move is valid; the fitted
Student-t only changes how efficiently the posterior is explored.

pocoMC uses t-preconditioned Crank-Nicolson (t-pCN) steps instead, with a scale ``s``
that depends on the position of each particle and with the degrees of freedom fitted
too. Its fit always returns infinite degrees of freedom (a numerical bug), so all its
steps are Gaussian pCN steps. On 250 UCC clusters, the current move gives the same
posteriors with 0.76 times the likelihood calls and fewer copies of stuck points
(the most repeated point has a median of 6 copies, against 14), and finds separate
posterior modes more often: e.g. the young, better fitting solution of Kronberger 25
is found with 8 of 8 seeds, against 4 of 8. Fixing the degrees of freedom to 3 in
pocoMC's t-pCN steps made a few percent of the fits much slower, with particles stuck
for many iterations.

As in pocoMC, the particles are moved until their mean log-posterior stops increasing,
adapting the step size towards an acceptance rate of 0.234 along the way. Here the
log-posterior is the tempered one, i.e. the log-likelihood times the current inverse
temperature plus the log-prior, the log-density in parameter space of the
distribution sampled by the moves (pocoMC does not
multiply the log-likelihood by the inverse temperature; both are the same once the
particles sample the posterior, and with uniform priors). Unlike pocoMC, the move does not end before a
minimum number of steps, set from the mean acceptance rate of the steps so far so that
a particle with that rate has a 5% probability of never being moved. The minimum is
applied up to three times pocoMC's maximum number of steps; if the acceptance rate of
the last iteration is so low that this probability is still above 10% there,
:py:meth:`asteca.Sampler.run` issues a warning.

A particle whose steps are all rejected stays at its starting point, which is then
stored again as a new posterior sample. The likelihood is rough (the isochrone nodes,
the random sampling of the synthetic stars), so the acceptance rate is low (about
0.25), and the plateau of pocoMC's rule is often reached after only 3-7 steps: a
quarter to a third of the particles would never be moved. The posterior would then
contain many exact copies of a few points, and its effective sample size (which counts
each copy as an independent sample) would overstate the number of distinct points. The
minimum number of steps leaves about twice as many distinct points.

Like the plateau rule and the adaptation of the step size, the minimum number of steps
is set from averages over all the moved particles (each of them contributes
``1/n_active`` of the average), and the same number of steps is applied to all of
them. This is the usual adaptive SMC approach, which converges as the number of
particles grows. We also tested a move that tunes the step size and the number of
steps on a separate, discarded set of particles (exactly invariant in each iteration):
it gave the same results at about 1.5 times the run time.


.. _sampler_stop:

Stopping rule
-------------

The run ends once the particles sample the posterior (the inverse temperature of the
likelihood reaches ``1``) and the effective sample size (ESS) of the distinct points of
the importance weighted samples of all the iterations, i.e.: after summing the weights
of identical samples (the ``ess_unique`` diagnostic), is at least ``n_total`` (``256`` by default). More iterations
are run until it is reached, at most ``40`` per call to :py:meth:`asteca.Sampler.run`
(a warning is issued if that limit is reached first). pocoMC uses the ESS of the
weights instead, which counts the copies of the same point as independent samples.

Only the time at which the run ends changes: the moves and the weights of the samples
are the same, and the iterations shared by two runs that differ only in their
stopping rule are identical. Like pocoMC's rule, it depends on the samples obtained so
far, which is the usual way of ending an SMC or MCMC run and does not bias the results
beyond the noise of a finite sample.

With pocoMC's rule and ``n_total=512``, a test with 20 UCC clusters gave about 140
distinct points in the median run (as few as 15), so ``256`` distinct points are more
than those runs usually had. In a test with 50 random UCC clusters (N=22-4191), the
distinct-points rule removed the posterior points with more than 10% of the weight
(up to 9 of the 50 clusters had one with pocoMC's rule) without changing the medians
(by at most ~0.02 of the half-width of the 68% interval) or the widths of the
intervals, and every run reached ~250 distinct points. Most runs end at the same
iteration as with pocoMC's rule: the extra iterations go to the few runs whose
posterior rests on a few points (up to ~4 times their run time).


.. _sampler_lkl:

Likelihood
----------

The likelihood compares the observed and synthetic clusters through their Hess diagrams
(the color-magnitude diagram split into cells). The observed cluster and its Hess
diagram are obtained when the ``synthcl`` object is calibrated with
:py:meth:`asteca.Synthetic.calibrate`.


.. _ref_binning:

Binning
~~~~~~~

The cells are defined from the observed photometry when the ``synthcl`` object is
calibrated. The number of bins in magnitude and in each color is set from Knuth's rule
(see `Choosing Histogram Bins
<https://docs.astropy.org/en/stable/visualization/histogram.html>`_ in the astropy
documentation): twice the number of bin edges it returns. The bins have equal widths
and span the observed range of each dimension.

Knuth's rule alone is too coarse for a CMD. On mock clusters, twice its number of bins
reduced the errors of the fitted parameters by ~13% for all numbers of stars (~25% for
the age), with narrower posteriors that still cover the true values (see
:ref:`sampler_temperature`); three or four times its number of bins were worse, as
with ~1 star per occupied cell the likelihood follows the random draws of the
synthetic clusters. Bins of different widths (equal number of stars per bin,
Bayesian blocks, color bins scaled with the photometric errors) were no better than
equal-width bins with the same number of bins.

The stars are counted in the cells with cloud-in-cell binning, for both the observed
and the synthetic clusters: each star is split among the four cells whose centers
surround it, with bilinear weights (the fraction of a cell-sized square centered on
the star that falls on each cell). The counts are real numbers that change
continuously with the positions of the stars, so the likelihood has no steps from the
binning (with integer counts, as in previous versions, it changes in steps as the
synthetic stars cross the edges of the cells). The same weights are applied to the
observed cluster: smoothing only the synthetic clusters would compare two diagrams
with different resolutions, which biases the differential reddening.

A smoother likelihood is easier to sample (see :ref:`sampler_moves`): compared with
integer counts, the fits need about 25% fewer likelihood calls, and the results change
less with the random seed. The posteriors are about 10-20% wider. Other sources of
steps in the likelihood remain: the age and metallicity nodes of the isochrones, and
the stars that cross the maximum magnitude.


.. _plr:

Poisson likelihood ratio
~~~~~~~~~~~~~~~~~~~~~~~~

This is the Poisson likelihood ratio as defined in `Tremmel et al (2013)`_. Starting
from Eq 10 with :math:`v_{i,j}=1` (i.e.: equal volumes for all cells), we have:

.. math::

    p(d|\theta) = \prod_i^B \frac{\Gamma(n_i+m_i+\frac{1}{2})}
    {2^{n_i+m_i+\frac{1}{2}} n_i!\Gamma(m_i+\frac{1}{2})}

where :math:`n_i` and :math:`m_i` are the number of observed and synthetic stars in
bin :math:`i`, respectively, and :math:`B` is the total number of bins. These are the
(real valued) cloud-in-cell counts (see :ref:`ref_binning`), and only the terms that
depend on :math:`m_i` (below) are used, which are defined for real values.
Applying the logarithm:

.. math::

    \log(p) = \sum_i^B \left[\log\Gamma(n_i+m_i+\frac{1}{2})
    - (m_i+n_i+\frac{1}{2})\log2 -\log n_i!
    - \log \Gamma(m_i+\frac{1}{2}) \right]

re-arranging:

.. math::

    \log(p) = \sum_i^B \left[\log\Gamma(n_i+m_i+\frac{1}{2})-
    \log \Gamma(m_i+\frac{1}{2}) \right]
    - (M+N+\frac{1}{2}B) \log 2 - \sum_i^B \log n_i!

employing the :math:`LogGamma()` function;

.. math::

    \log(p) = \sum_i^B \left[LogGamma(n_i+m_i+\frac{1}{2}) - LogGamma(m_i+\frac{1}{2}) \right] - \\ (N+\frac{1}{2}B) \log 2 - \sum_i^B \log n_i! -M  \log 2

.. note::

    The :math:`LogGamma()` function is used instead of the :math:`\Gamma()`
    function because it is numerically more stable, especially when
    dealing with large numbers. This is implemented in `scipy.special.gammaln`_.


We can discard the second and third terms as they depend on :math:`N` and :math:`B`
only (i.e.: the number of stars in observed cluster and the number of bins), and hence
do not change for different synthetic data.

The last term depends on :math:`M`, the total number of synthetic stars. Once the
:py:class:`asteca.Synthetic` object is calibrated, every synthetic cluster generated
by :py:meth:`asteca.Synthetic.generate` contains the same number of stars as the
observed cluster (with valid photometry), i.e.: :math:`M=N`, and this term is
(nearly) a constant that can also be discarded. Strictly, :math:`M` is the number of
synthetic stars inside the Hess diagram, which is smaller than :math:`N` when some
synthetic stars fall outside of the range of the observed CMD; including this term was
tested and does not change the results.

.. important::

    A synthetic cluster can contain fewer stars than the observed one
    (:math:`M<N`) only if fewer than 1 in 20 of its candidate stars remain brighter
    than the maximum observed magnitude after their extinction (see
    :ref:`synthetic_module`), e.g.: with an extremely large differential reddening.

Finally, discarding the last three terms, we have the expression for the Poisson
likelihood ratio:

.. math::

    \log(p)\approx \sum_i^B \left[LogGamma(n_i+m_i+\frac{1}{2}) - LogGamma(m_i+\frac{1}{2}) \right]


This likelihood is normalized and inverted into a distance, so that an exact match
gives ``0`` and no overlap gives ``1``:

.. math::

    d = \frac{\log(p)_{max} - \log(p)}{\log(p)_{max} - \log(p)_{min}}

where :math:`\log(p)_{max}` is the value obtained comparing the observed cluster with
itself (:math:`m_i=n_i`), and :math:`\log(p)_{min}` is the value obtained when no
synthetic star falls in any of the bins occupied by observed stars (:math:`m_i=0`).
Hence :math:`d=0` means an exact match, and :math:`d=1` means that the synthetic and
observed clusters do not overlap at all in the CMD. As the sum is not maximized exactly
at :math:`m_i=n_i` when the counts are small, a synthetic cluster can occasionally give
a slightly negative distance (e.g.: ``-0.004``). This puts the end points of the
distance on the same scale for all clusters, but the values in between are still not
comparable across clusters: the distance obtained for a correct model depends on the
number of stars and on the binning (see :ref:`cmd_overlap`).

When the synthetic and observed clusters do not overlap at all, the likelihood takes
the same value regardless of where the synthetic stars are located in the CMD. To
break this tie, which can stall the parameter fit when most models sampled from the
priors have no overlap (e.g.: for small clusters), the distance for these models is
set to:

.. math::

    d = 1 + \left(\frac{\tilde{G}_{obs} - \tilde{G}_{syn}}{\Delta G}\right)^2 +
    \left(\frac{\tilde{C}_{obs} - \tilde{C}_{syn}}{\Delta C}\right)^2

where :math:`\tilde{G}` and :math:`\tilde{C}` are the median magnitude and (first)
color of the observed and synthetic clusters, and :math:`\Delta G` and :math:`\Delta C`
are the widths of the magnitude and (first) color ranges of the observed Hess diagram. The latter
put both dimensions on the same scale, so that the magnitude (which usually spans a
much larger range) does not dominate over the color. Hence any synthetic cluster with
some overlap (:math:`d<1`) is always considered better than any synthetic cluster with
no overlap (:math:`d\geq 1`), and the latter are pulled towards the region of the
CMD where the observed cluster is located.

Synthetic clusters with no stars (e.g.: parameters that place the whole isochrone below
the maximum magnitude of the observed cluster) are assigned a fixed distance of
:math:`d=10`, so that they are always considered worse than synthetic clusters with
stars (unless these have medians several Hess diagram widths away from the observed
cluster).

:py:meth:`asteca.Sampler.run` warns if more than half of the likelihood evaluations
used synthetic clusters with no overlap (:math:`d\geq 1`): most of the prior volume
can not reproduce the observed cluster, and narrower priors would make the run faster.
On ~3500 UCC clusters, with priors set from their parallaxes and from extinction maps,
the median fraction was 0.2% and the largest 32%.

The log-likelihood used by the sampler is the one that corresponds to this distance,
relative to its maximum value and divided by the ``temperature`` :math:`T`:

.. math::

    \log L = -d\,\frac{\log(p)_{max} - \log(p)_{min}}{T}

so that ``0`` is again (nearly) the best value. For synthetic clusters that overlap the
observed one this is simply :math:`(\log(p) - \log(p)_{max})/T`.


.. _pocoMC: https://pocomc.readthedocs.io/
.. _scipy.stats: https://docs.scipy.org/doc/scipy/reference/stats.html
.. _Karamanis et al. 2022a: https://ui.adsabs.harvard.edu/abs/2022MNRAS.516.1644K
.. _2022b: https://arxiv.org/abs/2207.05660
.. _Karamanis & Seljak 2025: https://arxiv.org/abs/2407.20722
.. _Tremmel et al (2013): https://ui.adsabs.harvard.edu/abs/2013ApJ...766...19T/abstract
.. _scipy.special.gammaln: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gammaln.html
.. _MCMC and ABC packages: https://gabriel-p.github.io/pythonMCMC/
.. _pyABC: https://pyabc.readthedocs.io/
.. _emcee: https://emcee.readthedocs.io/
