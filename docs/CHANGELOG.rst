:orphan:

.. _changelog:


Changelog
#########


`[v0.8.0] <https://github.com/asteca/asteca/releases/tag/v0.8.0>`__ - 2026-12-XX
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

This is a very large update, with many breaking changes and bug fixes, hence the
jump to 0.8.0. Results are not identical to previous versions for the same ``seed``.

**Performance**

- ``numba`` (optional) is used if installed, to compile the most demanding functions
  (new ``numba`` and ``all`` extras: ``pip install "asteca[all]"``). Results are
  identical with and without it for a given ``seed``, except for the
  log-likelihoods of ``Sampler``, which differ by ~1e-13 (rounding of the lnGamma
  function). Compared to v0.7.0:

  - Synthetic clusters: ~2-5X faster with ``numba`` (up to ~1.3X more in
    batches). Without it, ~15-20% slower when ``DR>0`` (differential
    reddening drawn per star, see below)
  - Likelihood: ~5-9X faster with ``numba``, same speed without it
  - With or without ``numba``: ``Synthetic`` instantiation and calibration ~4-10X
    faster, isochrone loading ~7X, ``Cluster.membership_probabilities()`` ~30%

- ``Synthetic.generate()`` detects batches automatically. Passing a 1D array
  or sequence for any parameter returns a list of clusters, even for one model.
  Scalar inputs return a single array. Remove the ``batch`` argument from
  existing calls and pass ``show_errors`` by keyword.
- ``Synthetic.generate()`` shows a warning if ``N_stars`` is given after
  ``calibrate()``, since it is ignored (the observed cluster sets the number of
  stars). Its default is now ``None``, which still generates 100 stars if the object
  was not calibrated.

**Fitting**

- New ``Sampler`` class: Sequential Monte Carlo with persistent sampling (adapted
  from pocoMC, no extra packages required), evaluated in batches and, with
  ``numba``, in parallel threads (``n_threads``; by default numba's setting, one
  thread per logical CPU). ``temperature="auto"`` (the default) sets the likelihood
  temperature from the number of members (with valid photometry), the number of
  colors, and the number of fitted parameters (doubled for at most two fitted
  parameters and up to 150 members). ``summary()``
  returns the median, mean, main mode, STDDEV and 16th/84th percentiles of each
  parameter (with a warning when the posterior has a second mode, which gives the
  weight and the medians of all the parameters in both solutions, or when the median
  falls between separate modes), the mean extinction
  ``A_mean = Av + f_mean * DR`` (better constrained than ``Av`` and ``DR``), the ESS
  of the distinct posterior samples (``ess_unique``), the goodness of fit of the
  posterior medians (``D``, ``D_std``), and the best solution found (``best_params``). After ``run()`` the sampler stores ``n_iter``, ``n_calls``,
  ``logz``, ``timed_out`` and ``DR_distribution``. It warns when a posterior piles up against a prior limit that is not
  the lowest valid value of the parameter (e.g.: ``Av=0``), or against the limits of
  the isochrone grid.
  The ``seed`` is inherited from ``Synthetic``, so fits are reproducible.
  Priors are uniform ``(min, max)`` limits or ``(dist, min, max)``: a frozen
  ``scipy.stats`` distribution truncated to ``[min, max]``
- The ``Likelihood`` class was removed (**breaking change**). The Poisson likelihood
  ratio is built into ``Sampler``, with the observed Hess diagram set by
  ``Synthetic.calibrate()`` (twice the number of bin edges from Knuth's rule, which gives
  ~13% smaller errors on mock clusters); the ``likelihood`` and ``bin_method`` arguments
  were removed. A normalized distance of ``1`` or more means no overlap, and the CMD penalty
  only applies to models with no overlap, which fixes stalled fits of small
  clusters. Other likelihoods or samplers can use ``Synthetic.generate()``
- The new ``Synthetic.goodness_of_fit()`` method measures CMD overlap across
  clusters of different sizes and warns about poor fits. ``Sampler.run()``
  computes it for the posterior medians at the end of each run (``D`` and ``D_std``
  returned by ``summary()``)
- With respect to pocoMC's sampler, ``Sampler`` keeps the posterior from resting on a
  few points copied many times (with pocoMC's settings, a median of ~120 distinct
  points in 50 UCC clusters, as few as 8, while the ESS counted each copy as
  independent). In those tests every run had at least ~250 distinct points, at ~1.25X
  the total run time (1.06X for the median cluster):

  - The likelihood bins the observed and synthetic Hess diagrams with cloud-in-cell
    weights (each star split among its four nearest bins) instead of integer counts,
    so it changes continuously with the parameters: ~25% fewer likelihood calls,
    results that change less with the seed, and ~10-20% wider posteriors
  - The MCMC move of each iteration takes a minimum number of steps, set from the
    acceptance rate, so that few particles remain at their starting point.
    With ``verbose=2`` or higher, ``unmoved`` shows the fraction that stayed at their
    starting parameter values. ``run()`` warns if the last move reached its hard
    step limit and this fraction exceeded 10%
  - The run ends when the ESS of the distinct posterior points reaches ``n_total``,
    with at most 40 iterations with the particles sampling the posterior per call
    to ``run()`` and a warning if that is not enough. ``Sampler.run()`` uses ``n_total=256`` by default.
    At most 200 iterations before the particles sample the posterior are run per
    call (a normal fit takes ~15-25), with a warning if they do not reach it
- The MCMC proposal of ``Sampler`` differs from pocoMC's t-pCN steps, whose
  Student-t fit always returned infinite degrees of freedom (a numerical bug), so
  that all the steps were Gaussian. The Student-t is fitted with 3 degrees of
  freedom, and each particle makes either a pCN step with a random scale drawn from
  the Student-t's scale mixture (probability 0.75) or a small random-walk step
  (0.25). On 250 UCC clusters it gives the same posteriors with 0.76X the likelihood
  calls (0.80X the time), and finds separate modes more often (e.g. the young
  solution of Kronberger 25 with 8/8 seeds, against 4/8). The MCMC moves end once
  the mean log-density of the target stops increasing, tempered and in the
  transformed space where the moves work, i.e. with the log-Jacobian of the
  transform (pocoMC: untempered, in parameter space; without the Jacobian the moves
  ended too early close to a prior limit, which biased the means towards the
  interior of the prior and the log-evidence low by ~0.1 in tests with known
  posteriors). ``posterior()`` and ``summary()`` use all the samples with a non-zero
  weight (pocoMC discards those with the smallest weights while keeping 99% of the
  ESS: the tails, which made the posteriors of the same tests 1-4% narrower; on UCC
  clusters <1%). The sampler core checks for NaN or ``+inf`` log-likelihoods and degenerate
  Student-t fits (a singular or ill-conditioned scale matrix, e.g. from collinear
  points, gets a small diagonal jitter). Prior draws with a zero likelihood are kept in the initial sample
  (pocoMC replaces them, which biases the evidence), with an informative error if
  too few of them have a non-zero likelihood, and a warning if the likelihood is zero
  on most of the prior. The dynamic target ESS never drops below 1 (pocoMC's can
  reach 0). The stored particle history is read-only, the progress callback gets a
  copy of the current particles, ``n_effective``, ``n_active`` and ``n_total`` must
  be whole numbers, and ``n_active`` must be larger than the number of fitted
  parameters

- New ``max_time`` argument of ``Sampler.run()``: maximum run time in seconds,
  checked between iterations. A stopped run sets ``timed_out=True``, warns (strongly
  if the particles did not yet sample the posterior), and can be continued by calling
  ``run()`` again

**Synthetic clusters**

- The four ``Synthetic`` methods that accept fundamental parameters now use
  ``params`` (**breaking change** for keyword calls). In ``get_isochrone()``, replace
  ``fit_params=`` with ``params=``. In ``derive_properties()``, replace ``model=`` and
  ``model_std=`` with ``params=`` and ``params_std=``, respectively. Positional calls
  are unchanged.
- The ``Isochrones`` class was merged into ``Synthetic`` (**breaking change**): the
  isochrones are loaded by ``Synthetic``, whose first arguments are those of
  ``Isochrones`` (``model`` renamed to ``isochs_model``), e.g.:
  ``Synthetic(isochs_model="parsec", isochs_path=..., mag=..., color=..., ...)``.
  All the arguments after ``color`` must be given by name. The ``zmin, zmax, amin,
  amax, met_age_dict`` attributes are now attributes of ``Synthetic``. The loaded
  isochrones are no longer kept twice in memory (~160 MB less for the UCC grid)
- New differential reddening models, set with the ``DR_distribution`` attribute
  (changeable at any time): ``foreground`` (default) and ``internal``. The absorption
  of each star is ``Av + f * DR`` with ``f`` in ``[0, 1]``, so ``Av`` is now the
  minimum absorption. The ``uniform`` and ``normal`` models were removed (**breaking
  change**): their clipping at zero produced spurious unreddened stars
- The differential reddening and the binary mass ratios are drawn per synthetic star
  instead of per isochrone point. This removes the streaks in the synthetic CMDs, the
  ~18% too narrow absorption spread (which biased ``DR`` and ``loga``), the jagged
  binary sequence, and binary photometry that did not match the secondary masses (up
  to ~0.3 mag). The ``D&K`` ``gamma`` exponents are interpolated in mass instead of
  jumping at the limits of their ranges
- The masses are drawn for each model from the IMF restricted to the observable mass
  range, instead of from a fixed IMF sample, so synthetic clusters no longer run out
  of stars (this biased old or distant clusters, e.g.: ``ngc6791`` fitted with
  ``loga=9.5`` instead of ``9.9``). The ``max_mass`` argument was removed (**breaking
  change**); memory drops from ``>=0.5 GB`` to ``~60 MB``
- The binary fraction parameters ``alpha, beta`` were renamed to ``bf_min, bf_amp``
  (**breaking change**): ``bf_min`` is the binary fraction of the lowest masses and
  ``bf_amp`` its rise towards high masses. Same equation and default values
  (``0.09, 0.94``)
- The ``N_points`` argument of ``Isochrones`` was removed (**breaking change**):
  PARSEC and BASTI isochrones always use 2000 points, as before. Grids whose
  metallicities do not share the same ages (e.g.: BaSTI) can now be loaded, with more
  checks and warnings
- The ``column_names`` argument of ``Isochrones`` was removed (**breaking change**):
  the column names of each isochrone service are defined internally

**Cluster properties**

- ``Synthetic.get_models()``, ``stellar_parameters()`` and ``cluster_masses()`` were
  merged into ``Synthetic.derive_properties()`` (**breaking change**), which returns
  the per-star (``stars`` key) and cluster (``cluster`` key) values. Masses are given
  as ``(median, 16th, 84th)`` percentiles; new total binary fraction (``binar_fr``)
  and number of BSSs (``N_bss``). Parameters are sampled from normal distributions
  truncated to their valid ranges or, if a ``Sampler`` object is given instead of the
  parameters, drawn from its posterior, which keeps the correlations between them.
  Without coordinates or an explicit ``rho_amb``, ``M_init, M_evol, M_dyn`` are
  ``nan`` (with a warning) instead of raising an error
- Per-star values: ``m1, m2`` (and ``_std``) renamed to ``mass_single, mass_binar``
  (**breaking change**); new ``single_prob`` and BSS masses ``mass_bss``, from the
  isochrones with ``log(age)<=7`` and the metallicity closest to that of each sampled
  model (``isochs_young_path`` argument: path to these isochrones, only required if
  the main ones do not contain these ages). The three probabilities are the fractions of the
  sampled models that classify the star as a BSS (in their BSS region), a binary or
  a single system, so they add up to ``1``, and the masses take the photometric
  uncertainties into account. The BSS masses use the same sampled models as the rest
  of the properties (one young isochrone per model), which reduces their scatter
  between seeds (from ~7% to ~1%)
- BSS region: new turn-off finder (the previous one stopped ~1 mag too faint for
  ``log(age)`` 7-9.5), located on the isochrone at ``Av + f_5 * DR`` instead of
  ``DR=0`` (e.g.: trumpler5: 14 -> 42 BSSs), and defined by a single point. A manual
  ``turn_off`` can be given; the points used are stored in ``turn_off_points``
- ``M_actual`` is the exact present-day mass of the simulated cluster, instead of an
  extrapolation (differences of -4% to +6%). The ``mu_ev`` polynomials are
  interpolated in ``log10(Z)`` instead of using the closest metallicity
- If no parameter varies (``params_std`` empty or all zeros, and no ``turn_off`` or
  one with zero STDDEVs), ``derive_properties()`` generates a single synthetic cluster
  and shows a warning: the ``N_models`` clusters would be identical, since they share
  the random values of ``calibrate()``. No uncertainties are estimated in this case
  (except ``mass_bss_std``), and with ``return_arrays=True`` the arrays have length 1

**Other changes**

- Stricter validation (``ValueError``): negative ``bf_min, bf_amp, Av, DR, dm``,
  ``Rv<=0``, ``nan`` values, unknown parameter names (also in the ``Sampler`` priors
  and in ``derive_properties()``, whose STDDEVs must be finite and ``>=0``),
  invalid ``color_idx`` or ``rho_amb``, ``Sampler`` priors narrower than ``1e-8``
  times the largest absolute value of their limits (effectively fixed parameters). ``Synthetic(def_params=...)`` can now include
  only some of the parameters
- With the isochrones loaded as ``[Fe/H]`` (``Synthetic(z_to_FeH=...)``) the default
  metallicity of ``Synthetic`` is ``met=0.0`` (solar), instead of the ``z`` value
  ``0.0152`` read as ``[Fe/H]=0.0152``
- The internal data of ``Synthetic`` was moved out of its attributes (**breaking
  change** for code that reads them). A failed ``calibrate()`` leaves the object
  unchanged, and it counts only the stars with valid photometry
- The ``Membership`` class was removed (**breaking change**): its ``fastmp()`` and
  ``select_members()`` methods are now methods of ``Cluster``, with ``fastmp()``
  renamed to ``membership_probabilities()`` (it still runs the fastMP algorithm),
  i.e.: ``my_field.membership_probabilities()`` instead of
  ``my_field.membership.fastmp()`` (or ``asteca.Membership(my_field).fastmp()``)
- The ``Membership.bayesian()`` method and its ``bayesian_da`` module were removed
  (**breaking change**); use ``Cluster.membership_probabilities()``
- ``Cluster.membership_probabilities()``: new ``mag_correct`` argument, to remove the
  bias towards bright stars
- ``Cluster``: new ``star_id`` argument; UCC radial velocities renamed to
  ``Rad_v, e_Rad_v`` (**breaking change**); both are saved by ``to_csv()``. The
  ``N_clust_min, N_clust_max`` arguments moved from ``Cluster`` to
  ``Cluster.get_nmembers()``, the only method that uses them (**breaking change**)
- ``pandas`` and ``pyarrow`` are now required dependencies, and ``fast-histogram`` is
  no longer used
- The documentation moved to https://asteca.github.io/
- New ``show_errors`` argument of ``Synthetic.generate()``; warning for ``GAIADR3``
  with ``Rv`` different from ``3.1``; shorter warning messages
- New tutorials cover fitting with ``Sampler``, fitting with pyABC and emcee,
  and comparing the goodness of fit of all three solutions

**Fixes**

The entries that refer to ``get_models()``, ``stellar_parameters()`` and
``cluster_masses()`` describe bugs of these methods, now merged into
``Synthetic.derive_properties()``.

- ``Synthetic.derive_properties()`` could hang if the turn-off point of a sampled
  model could not be located (no isochrone points below its maximum mass); that model
  now has no BSS region
- ``Synthetic.get_models()`` ignored the differential reddening (affecting
  ``stellar_parameters()`` and ``cluster_masses()``)
- The fastMP algorithm (``Cluster.membership_probabilities()``) used the same random
  draw for ``pmRA, pmDE, plx`` (~4% too many stars with ``P>=0.5``)
- BSS masses were overestimated with two colors and the ``CCMO`` extinction law
- BSS masses ignored the differential reddening (young isochrones at the minimum
  absorption ``Av``), which biased them low by ~0.07 dex per mag of ``DR``
  (``foreground``; ~0.05 dex for ``internal``) on mocks. Each realization now uses an
  absorption ``Av + f * DR``, with ``f`` drawn from the ``DR_distribution`` model
  (at least 100 realizations if ``DR>0``), so ``mass_bss_std`` includes the
  extinction spread (1-sigma coverage ~0.67 on mocks, previously ~0)
- ``Cluster.get_nmembers()`` overestimated the number of members for non-rectangular
  (e.g.: circular) frames with the ``ripley`` algorithm, as Ripley's K-function made
  field stars look clustered. Stars outside of the largest rectangle inscribed in the
  frame are now dropped (with a warning if more than 25% of them are)
- Secondaries below the isochrone's minimum mass received the photometry of its
  lowest mass star; the ``fisher_stepped, fisher_peaked, raghavan`` distributions
  only produced the bin values of ``q`` (including ``q=0`` and ``q=1``)
- ``cluster_masses()`` returned the median of ``M_actual`` as its uncertainty;
  ``mu_ev`` exceeded ``1`` for young metal poor clusters; the ambient density center
  was wrong for clusters crossing ``RA=0``; ``scipy`` domain error for grids with a
  single metallicity or age
- ``stellar_parameters()`` never returned with fewer than 5 valid stars;
  ``get_isochrone()`` failed for empty synthetic clusters; ``get_models()`` modified
  the ``model_std`` dictionary; PARSEC ``stage=9`` points were not removed; the check
  for isochrones with different numbers of points never raised an error
- ``Isochrones``: PARSEC files of different photometric systems could not be combined
  (``no field of name ...`` error). The (metallicity, age) points not present in all
  the photometric systems are now dropped (with a warning), files with none of the
  requested filters are skipped (with a warning), and a filter not found in any file
  raises an error. Files inside hidden folders were loaded (except at the first
  level), and ``isochs_path="."`` skipped the files at the top level




`[v0.7.0] <https://github.com/asteca/asteca/releases/tag/v0.7.0>`__ - 2026-07-29
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Added ``to_csv()`` method to ``Cluster`` class to export cluster data to a CSV file
- Several ``ruff`` linting fixes to the codebase




`[v0.6.9] <https://github.com/asteca/asteca/releases/tag/v0.6.9>`__ - 2026-05-28
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- The methods in the ``Membership`` class can be applied from the ``Cluster`` class
- Added the ``Membership.select_members()`` method to filter a ``Cluster`` object
  by membership probabilities





`[v0.6.8] <https://github.com/asteca/asteca/releases/tag/v0.6.8>`__ - 2026-05-23
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Improved performance of ``Synthetic.generate() + Likelihood.get()`` by ~15%:
   - Improved performance of ``Likelihood.get()`` by ~50%
   - Modified (z, loga) interpolation (from inverse weight to bilinear) and improved
     performance of ``zaWAverage()`` by ~30%
   - Slight performance improvement of ``GAIADR3`` extinction law
- Allow calling ``Synthetic.generate()`` with no dictionary of parameters (empty default)



`[v0.6.7] <https://github.com/asteca/asteca/releases/tag/v0.6.7>`__ - 2026-05-13
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Improved performance of ``Synthetic.generate()`` method by ~12%
- Read extra columns from UCC members file (Rv, e_Rv, probs)
- Fixed a bug with the ``properModel()`` function and the ``(met, age)`` values at
  the lower edges. Also added range checking
- Changed ``parsec_rm_stage_9`` flag in ``Isochrones`` class to ``parsec_rm_stages``
- Added a mask to filter out bad values (``999.999``) from PARSEC new isochrones
- Added ``max_mag_perc`` to filter by magnitude percentile in ``Cluster`` class



`[v0.6.6] <https://github.com/asteca/asteca/releases/tag/v0.6.6>`__ - 2026-04-25
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Remove ``pandas`` dependency



`[v0.6.5] <https://github.com/asteca/asteca/releases/tag/v0.6.5>`__ - 2026-04-24
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Method ``stellar_masses()`` is now ``stellar_parameters()``
- Added blue straggler probability estimation to ``stellar_parameters()``
- Removed ``binary_fraction()`` Monte Carlo method, not required


[v0.6.4] - 2026-04-24
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

Bad build (missing ``pandas`` dependency)



`[v0.6.3] <https://github.com/asteca/asteca/releases/tag/v0.6.3>`__ - 2026-02-18
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Improved performance by ~22%
   - Synthetic module: improved ``generate()`` performance by ~20%
   - Likelihood module: improved ``tremmel()`` performance by ~30%

- Cluster module:
   - Added arguments to allow loading a cluster's data from the `UCC members file <https://doi.org/10.5281/zenodo.8250523>`__ (.parquet)
   - Added ``max_mag`` attribute to apply a maximum magnitude cut

- Changed ``magnitude`` attribute to ``mag`` (Cluster, Isochrone, Synthetic classes)



`[v0.6.2] <https://github.com/asteca/asteca/releases/tag/v0.6.2>`__ - 2026-02-14
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Likelihood module:
   - Better ``tremmel`` likelihood, now it zooms in to the solution faster
   - Replaced ``loggamma`` with ``gammaln`` from ``scipy.special`` since values are always
     real (no change in performance)

- Membership module:
   - Moved ``first_filter()`` out of `fastMP` to be used also by the Ripley members
     estimator
   - Changed default value for ``fixed_centers`` in ``fastMP()`` to ``True``
   - Removed iterative IQR normalization in ``fastMP()``; it caused issues for some OCs
     that ended up looking stretched out in the LON/LAT axis

- Cluster module:
   - Make ``(RA, DEC)`` optional when defining a cluster object; request the center
     coordinates in the ``synthetic.cluster_masses()`` method
   - New ``N_clust_max=2000`` (down from ``5000``)
   - Added a ``local_dens_clean()`` function to the Ripley estimator of members for better
     performance



`[v0.6.1] <https://github.com/asteca/asteca/releases/tag/v0.6.1>`__ - 2025-04-28
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Isochrones module:
   - Fixed improper MIST isochrone generation (https://github.com/asteca/ASteCA/issues/569) via EEP (Equivalent Evolutionary Point) interpolation
   - Changed to per-isochrone mass based interpolation for other services

- Documentation & Code Structure:
   - Fixed LaTeX rendering issues
   - Added umami tracker (https://github.com/asteca/ASteCA/issues/571)



`[v0.6.0] <https://github.com/asteca/asteca/releases/tag/v0.6.0>`__ - 2025-04-15
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Downgraded the versions of almost all the required packages to play nice with
  Google Colab (again)
- Faster import of ``asteca``, using lazy imports in classes
  (https://github.com/asteca/ASteCA/issues/564); removed the ``plot`` class,
  removed ``pandas`` and ``matplotlib`` as dependencies
- Allow generating synthetic clusters without calibrating an observed cluster
  (https://github.com/asteca/ASteCA/issues/565>)
- Remove ``fix_params`` parameter from ``synthetic.calibrate()``
- Major changes to the documentation
- Small performance improvements in the generation of synthetic cluster
  (zaWAverage function)



`[v0.5.9] <https://github.com/asteca/asteca/releases/tag/v0.5.9>`__ - 2025-01-24
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Fix issue with BASTI isochrones that would store ages out of order
- Upgrade versions, Google Colab will most likely not work due to running older
  versions of Python and the required packages.
- Remove new version checker https://github.com/asteca/ASteCA/issues/560
- Many type hints added to the codebase



`[v0.5.8] <https://github.com/asteca/asteca/releases/tag/v0.5.8>`__ - 2024-08-09
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Downgraded the versions of almost all the required packages to play nice with
  Google Colab
- Fix ``AttributeError: ptp was removed from the ndarray class in NumPy 2.0. Use
  np.ptp(arr, ...) instead.`` for newer versions of `numpy`
- Allow ``isochrones`` to load single files, not just paths to folders
- Added an update notifier to ``__init__.py`` (added ``requests`` as requirement)



`[v0.5.7] <https://github.com/asteca/asteca/releases/tag/v0.5.7>`__ - 2024-07-31
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Faster (and cleaner) ``asteca.membership.Membership.fastmp`` and
  ``asteca.membership.Membership.bayesian``
- Change the normalization constant used in ``fastmp`` (from 2*median to IQR)
- Add ``kde_2d`` method to ``asteca.cluster.Cluster.get_center``
- Fix ``knn_5d`` method to better handle large frames
- Minor fixes to center and total masses estimation



`[v0.5.6] <https://github.com/asteca/asteca/releases/tag/v0.5.6>`__ - 2024-06-25
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Simpler error distribution function
- Convert `dataclass` to `class` (simpler API documentation)



`[v0.5.5] <https://github.com/asteca/asteca/releases/tag/v0.5.5>`__ - 2024-06-21
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Add ``asteca.membership.Membership.bayesian`` method decontamination algorithm
- Move plot functions to its own module
- Removed ``masses_binary_probs`` method from the
  ``asteca.synthetic.Synthetic`` class
  and added the methods: ``asteca.synthetic.Synthetic.get_models``,
  ``asteca.synthetic.Synthetic.stellar_masses``,
  ``asteca.synthetic.Synthetic.binary_fraction``,
  ``asteca.synthetic.Synthetic.cluster_masses``, to estimate individual masses,
  total binarity fraction, and total masses
- Added the ``asteca.cluster.Cluster.get_nmembers`` method to estimate the
  number of members for a cluster embedded in a field.



`[v0.5.4] <https://github.com/asteca/asteca/releases/tag/v0.5.4>`__ - 2024-05-26
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Fix small issue with documentation in v0.5.3



`[v0.5.3] <https://github.com/asteca/asteca/releases/tag/v0.5.3>`__ - 2024-05-26
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Added the ``asteca.membership.Membership.fastmp`` method
- Added the ``asteca.cluster.Cluster.get_center`` method



`[v0.5.2] <https://github.com/asteca/asteca/releases/tag/v0.5.2>`__ - 2024-05-07
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Re-wrote isochrones reading module.
- Added `Gaia (E)DR3 extinction law <https://www.cosmos.esa.int/web/gaia/edr3-extinction-law>`_.
  See :ref:`synthetic_module`.
- Downgrade requirements to ``python=3.10`` to allow running in default Google Colab
- Fixed wrong masses and binary probabilities being assigned to stars with missing
  photometric data
- Fixed bug in ``likelihood`` when two colors were defined
- Move ``z_to_FeH`` argument from ``synthetic`` to ``isochrones``
- Remove ``min_max()`` method from ``synthetic``, values are now shown when
  instantiating an ``isochrones`` class
- Allow plotting two colors in ``cluster`` and ``synthetic`` plotting modules



`[v0.5.1] <https://github.com/asteca/asteca/releases/tag/v0.5.1>`__ - 2024-04-19
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Skip hidden files when reading isochrones (https://github.com/asteca/ASteCA/issues/551)



`[v0.5.0] <https://github.com/asteca/asteca/releases/tag/v0.5.0>`__ - 2024-04-18
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

Major update. **ASteCA** is now a proper Python package that can be installed with
`pip install asteca`. Some of the most important changes are:

- Added support for MIST and Basti isochrones, in addition to PARSEC
- No longer depends on `ptemcee <https://github.com/willvousden/ptemcee>`_, now the
  user can employ any package to perform the parameter inference
- Updated binary systems generation
- Removed structural analysis function (for now at least)


[v0.4.4-0.4.9]
++++++++++++++

These version numbers were skipped due to the major changes introduced in version
``0.5.0``.



`[v0.4.3] <https://github.com/asteca/asteca/releases/tag/v0.4.3>`__ - 2022-06-01
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

This is a large update mostly on the synthetic cluster generation process. Two
extra free fundamental parameters are added: differential reddening and the
ratio of total to selective absorption.

- Fit Av instead of E(B-V) (`544 <https://github.com/asteca/ASteCA/issues/544>`__)
- Clean up before releasing 0.4.3 (`541 <https://github.com/asteca/ASteCA/issues/541>`__)
- Change the 'completeness' function (`540 <https://github.com/asteca/ASteCA/issues/540>`__)
- Structural analysis consumes too much memory for large fields (`539 <https://github.com/asteca/ASteCA/issues/539>`__)
- Remove mass parameter (`538 <https://github.com/asteca/ASteCA/issues/538>`__)
- Use pandas to read cluster data (`537 <https://github.com/asteca/ASteCA/issues/537>`__)
- Remove complete/incomplete codebase + simplify get_data() (`533 <https://github.com/asteca/ASteCA/issues/533>`__)
- Change several input parameters (`532 <https://github.com/asteca/ASteCA/issues/532>`__)
- Fix King profile fit (`529 <https://github.com/asteca/ASteCA/issues/529>`__)
- Add a flag to turn completeness on/off (`528 <https://github.com/asteca/ASteCA/issues/528>`__)
- Make the lower mass limits input parameters (`526 <https://github.com/asteca/ASteCA/issues/526>`__)
- Remove (RA, DE) transformation, RV mentions, trim frame, error rejection (`524 <https://github.com/asteca/ASteCA/issues/524>`__)
- Optimal radius estimation fails for some clusters (`521 <https://github.com/asteca/ASteCA/issues/521>`__)
- Gap in the synthetic cluster (`519 <https://github.com/asteca/ASteCA/issues/519>`__)
- DA 'read' mode: read from column (match with pyUPMASK) (`518 <https://github.com/asteca/ASteCA/issues/518>`__)
- Simplify Bayesian parallax inference (`516 <https://github.com/asteca/ASteCA/issues/516>`__)
- Per cluster fundamental parameters range (`514 <https://github.com/asteca/ASteCA/issues/514>`__)
- Revise default parallax offset following eDR3 release (`501 <https://github.com/asteca/ASteCA/issues/501>`__)
- Generalize mass-ratio distribution for binaries using a power law (`496 <https://github.com/asteca/ASteCA/issues/496>`__)
- Output of cluster memberships is very slow for large clusters (`437 <https://github.com/asteca/ASteCA/issues/437>`__)
- Generate finding chart plot (`210 <https://github.com/asteca/ASteCA/issues/210>`__)
- Probability density for binary assignment (`198 <https://github.com/asteca/ASteCA/issues/198>`__)
- Differential reddening (`174 <https://github.com/asteca/ASteCA/issues/174>`__)
- Make extinction parameter Rv a free parameter (`170 <https://github.com/asteca/ASteCA/issues/170>`__)



`[v0.4.2] <https://github.com/asteca/asteca/releases/tag/v0.4.2>`__ - 2021-05-10
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

- Fixed two issues: don't read hidden files from the ``input/`` folder, remove
  forgotten parameter that was removed in the previous release.


`[v0.4.1] <https://github.com/asteca/asteca/releases/tag/v0.4.1>`__ - 2021-05-05
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Fixed estimated optimal radius that was too large
   (`513 <https://github.com/asteca/ASteCA/issues/513>`__)
-  Deprecate pixel coordinate support
   (`509 <https://github.com/asteca/ASteCA/issues/509>`__)
-  Coordinates density map shows artifact in corners
   (`511 <https://github.com/asteca/ASteCA/issues/511>`__)
-  Split A-D test into one test per feature
   (`477 <https://github.com/asteca/ASteCA/issues/477>`__)


`[v0.4.0] <https://github.com/asteca/asteca/releases/tag/v0.4.0>`__ - 2021-05-03
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Compensate cluster’s mass for binaries masses?
   (`488 <https://github.com/asteca/ASteCA/issues/488>`__)
-  Estimate individual per-star masses
   (`484 <https://github.com/asteca/ASteCA/issues/484>`__)
-  Improve performance of synth cluster generation (3)
   (`506 <https://github.com/asteca/ASteCA/issues/506>`__)
-  Simplify isochrones download/handling
   (`497 <https://github.com/asteca/ASteCA/issues/497>`__)
-  Add CS 37 COLIBRI track + deprecate old versions 10 & 11 of PARSEC
   (`495 <https://github.com/asteca/ASteCA/issues/495>`__)
-  Optimal radius too large for some clusters
   (`510 <https://github.com/asteca/ASteCA/issues/510>`__)
-  Project equatorial coordinates before processing
   (`237 <https://github.com/asteca/ASteCA/issues/237>`__)
-  Add eccentricity parameter to KP fit?
   (`480 <https://github.com/asteca/ASteCA/issues/480>`__)
-  Finish working on enhanced King profile fitting
   (`456 <https://github.com/asteca/ASteCA/issues/456>`__)
-  Remove KDE_stds and mp_flag parameters
   (`500 <https://github.com/asteca/ASteCA/issues/500>`__)
-  Simplify input of structure parameters
   (`512 <https://github.com/asteca/ASteCA/issues/512>`__)
-  Deprecate all likelihoods except Tremmel
   (`507 <https://github.com/asteca/ASteCA/issues/507>`__)
-  Interpolate IMF masses into the isochrones, not the other way around
   (`503 <https://github.com/asteca/ASteCA/issues/503>`__)
-  Add minimum binary mass ratio to fundamental parameters?
   (`504 <https://github.com/asteca/ASteCA/issues/504>`__)
-  Deprecate Anderson-Darling test
   (`499 <https://github.com/asteca/ASteCA/issues/499>`__)
-  Deprecate “Read mode”
   (`498 <https://github.com/asteca/ASteCA/issues/498>`__)
-  Add IMF and PMF curves obtention
   (`96 <https://github.com/asteca/ASteCA/issues/96>`__)
-  Convert pixel coordinates to RA & DEC
   (`203 <https://github.com/asteca/ASteCA/issues/203>`__)
-  Add ZAMS to CMD final plot
   (`160 <https://github.com/asteca/ASteCA/issues/160>`__)
-  Add semi_input.dat checking to checker
   (`214 <https://github.com/asteca/ASteCA/issues/214>`__)
-  Add weighted spatial density map
   (`167 <https://github.com/asteca/ASteCA/issues/167>`__)
-  Generate output CMD-CCD plots for the mean+median+mode
   (`479 <https://github.com/asteca/ASteCA/issues/479>`__)
-  Exact circle area using geometry instead of Monte Carlo
   (`446 <https://github.com/asteca/ASteCA/issues/446>`__)
-  Use the maximum number of members in the optimal radius?
   (`494 <https://github.com/asteca/ASteCA/issues/494>`__)
-  Add 1-sigma region to King profile
   (`478 <https://github.com/asteca/ASteCA/issues/478>`__)
-  Turn off MP coloring in D2 plots for binned likelihoods
   (`473 <https://github.com/asteca/ASteCA/issues/473>`__)


`[v0.3.1] <https://github.com/asteca/asteca/releases/tag/v0.3.1>`__ - 2020-06-19
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

Only the ``ptemcee`` method is kept, all others are now deprecated.

-  Corrected an error in the ``CMD_systs.dat`` file
   (`468 <https://github.com/asteca/ASteCA/issues/468>`__)
-  `Fixed
   path <https://github.com/asteca/ASteCA/commit/3ab2b30d3d107972734112e7f0bd8ce12709ebdc>`__
   for ``CMD_systs.dat``, now works in Windows (and Mac?)
-  Control (some) plotting parameters through custom style and allow the
   selection of one of the supported styles
   (`464 <https://github.com/asteca/ASteCA/issues/464>`__)
-  Dump the results of the fundamental parameters analysis to file
   (`467 <https://github.com/asteca/ASteCA/issues/467>`__)
-  Closed several issues related to the deprecated bootstrap(+GA), brute
   force, and emcee methods
   (`265 <https://github.com/asteca/ASteCA/issues/265>`__,
   `280 <https://github.com/asteca/ASteCA/issues/280>`__,
   `284 <https://github.com/asteca/ASteCA/issues/284>`__,
   `324 <https://github.com/asteca/ASteCA/issues/324>`__,
   `341 <https://github.com/asteca/ASteCA/issues/341>`__,
   `347 <https://github.com/asteca/ASteCA/issues/347>`__,
   `418 <https://github.com/asteca/ASteCA/issues/418>`__,
   `442 <https://github.com/asteca/ASteCA/issues/442>`__,
   `447 <https://github.com/asteca/ASteCA/issues/447>`__)
-  Split D1 plots (MCMC convergence diagnostics plots & values)
   (`389 <https://github.com/asteca/ASteCA/issues/389>`__)
-  Explore Zeus as a possible addition to the best fit process
   (`457 <https://github.com/asteca/ASteCA/issues/457>`__)
-  Add mode, median to King’s profile plot
   (`470 <https://github.com/asteca/ASteCA/issues/470>`__)
-  Make “trim frame” option per cluster
   (`474 <https://github.com/asteca/ASteCA/issues/474>`__)
-  Closed due to old or not applicable
   (`209 <https://github.com/asteca/ASteCA/issues/209>`__,
   `293 <https://github.com/asteca/ASteCA/issues/293>`__,
   `399 <https://github.com/asteca/ASteCA/issues/399>`__)


`[v0.3.0] <https://github.com/asteca/asteca/releases/tag/v0.3.0>`__ - 2020-04-22
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

Massive changes introduced in this new version. Python 2.7.x is no
longer supported.

-  Port to Python 3
   (`243 <https://github.com/asteca/ASteCA/issues/243>`__)
-  Upgrade to ``emcee`` v3.0.2
   (`423 <https://github.com/asteca/ASteCA/issues/423>`__)
-  Add ``emcee`` to the best fit process
   (`193 <https://github.com/asteca/ASteCA/issues/193>`__)
-  Upgraded to ``astropy`` v0.0.4
-  Remove (z,a) steps
   (`413 <https://github.com/asteca/ASteCA/issues/413>`__)
-  Bug fix: binary probabilities should not be averaged by
   ``zaWAverage``
   (`462 <https://github.com/asteca/ASteCA/issues/462>`__)
-  Add Tremmel’s implementation of the PLR
   (`447 <https://github.com/asteca/ASteCA/issues/447>`__)
-  Improve performance of synthetic cluster generation
   (`445 <https://github.com/asteca/ASteCA/issues/445>`__)
-  Fix Tolstoy likelihood accounting for uncertainties twice
   (`406 <https://github.com/asteca/ASteCA/issues/406>`__)
-  Add option to apply ’pmRA*cos(DE)’ correction
   (`452 <https://github.com/asteca/ASteCA/issues/452>`__)
-  Added ``optm`` method to local removal of stars
   (`432 <https://github.com/asteca/ASteCA/issues/432>`__)
-  Added ``manual`` binning method to likelihood block
   (`325 <https://github.com/asteca/ASteCA/issues/325>`__)
-  New radius estimating method and many improvements to structural
   functions (RDP, field dens, radius)
   (`454 <https://github.com/asteca/ASteCA/issues/454>`__,
   `449 <https://github.com/asteca/ASteCA/issues/449>`__,
   `346 <https://github.com/asteca/ASteCA/issues/346>`__,
   `378 <https://github.com/asteca/ASteCA/issues/378>`__)
-  Added maximum likelihood method for fitting King profiles
   (`268 <https://github.com/asteca/ASteCA/issues/268>`__,
   `298 <https://github.com/asteca/ASteCA/issues/298>`__)
-  Allow seeding the synthetic cluster generation process
   (`196 <https://github.com/asteca/ASteCA/issues/196>`__)
-  Add stopping condition to the plotting line
   (`443 <https://github.com/asteca/ASteCA/issues/443>`__)
-  Add Nsigma region to the best fit synthetic cluster
   (`460 <https://github.com/asteca/ASteCA/issues/460>`__)
-  Fix small bug in radii arrows
   (`182 <https://github.com/asteca/ASteCA/issues/182>`__)


`[v0.2.7] <https://github.com/asteca/asteca/releases/tag/v0.2.7>`__ - 2019-10-03
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Use inverse transform sampling to sample the IMF
   (`434 <https://github.com/asteca/ASteCA/issues/434>`__)
-  Interpolation of (z,a) values uses wrong m_ini index
   (`440 <https://github.com/asteca/ASteCA/issues/439>`__)
-  Interpolation of isochrone fails when (z,a) are both fixed
   (`439 <https://github.com/asteca/ASteCA/issues/440>`__)
-  Mass ‘alignment’ in zaInterp() gives poor result
   (`441 <https://github.com/asteca/ASteCA/issues/441>`__)
-  Select the N_mass_interp number automatically
   (`438 <https://github.com/asteca/ASteCA/issues/438>`__)


`[v0.2.6] <https://github.com/asteca/asteca/releases/tag/v0.2.6>`__ - 2019-09-19
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Fix normalization in Bayesian DA
   (`426 <https://github.com/asteca/ASteCA/issues/426>`__)
-  Fix function to detect X11 that fails in Mac OS (Windows too?)
   (`428 <https://github.com/asteca/ASteCA/issues/428>`__)
-  Merge ``semi_input.dat`` file into ``params_input.dat`` and copy
   input file as output
   (`427 <https://github.com/asteca/ASteCA/issues/427>`__)
-  Remove modes (`429 <https://github.com/asteca/ASteCA/issues/429>`__)
-  Use one photometric systems file instead of two identical ones
   (`421 <https://github.com/asteca/ASteCA/issues/421>`__)
-  Fix Ext/Imm operator causing spurious points in the GA
   (`424 <https://github.com/asteca/ASteCA/issues/424>`__)


`[v0.2.5] <https://github.com/asteca/asteca/releases/tag/v0.2.5>`__ - 2019-08-07
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Added the ``ptemcee`` method, and deprecated (for now) the BF
   (`367 <https://github.com/asteca/ASteCA/issues/367>`__)
-  Accept a CMD/CCD from mixed photometric systems
   (`228 <https://github.com/asteca/ASteCA/issues/228>`__,
   `229 <https://github.com/asteca/ASteCA/issues/229>`__)
-  Add support for the new set of isochrones PARSEC+COLIBRI
   (`322 <https://github.com/asteca/ASteCA/issues/322>`__)
-  Output all information obtained from the bootstrap
   (`279 <https://github.com/asteca/ASteCA/issues/279>`__)
-  Mask stars with photometry outside of reasonable range
   (`414 <https://github.com/asteca/ASteCA/issues/414>`__)
-  Add proper motions, parallax, and radial velocity support to Bayesian
   DA (`220 <https://github.com/asteca/ASteCA/issues/220>`__)
-  Use stars with no complete data in the Bayesian equation
   (`377 <https://github.com/asteca/ASteCA/issues/377>`__).
-  Add dimensional `weights to Bayesian
   DA <https://github.com/asteca/ASteCA/commit/d8a2ba99f6d36cbfb9e09efe08e1f590eb156743>`__.
-  Use all positions for structural functions
   (`107 <https://github.com/asteca/ASteCA/issues/107>`__).
-  Make the bootstrap the actual method (instead of GA)
   (`64 <https://github.com/asteca/ASteCA/issues/64>`__)
-  Make the GA work with floats instead of a grid
   (`412 <https://github.com/asteca/ASteCA/issues/412>`__)
-  Plot the incomplete dataset with MPs information
   (`411 <https://github.com/asteca/ASteCA/issues/411>`__)
-  Use a total number of masses, not a step value
   (`410 <https://github.com/asteca/ASteCA/issues/410>`__)
-  Use stars after error rejection for LF & completeness
   (`390 <https://github.com/asteca/ASteCA/issues/390>`__)
-  Switch to astropy’s read module
   (`327 <https://github.com/asteca/ASteCA/issues/327>`__) and allow
   `reading columns by
   name <https://github.com/asteca/ASteCA/commit/08d2c04ab5a5307aba3d19762bbb7f64df4f1aae>`__.
-  Update check for `installed
   packages <https://github.com/asteca/ASteCA/commit/bb885f9cc9acc311d57e312ac6c4623ec7ff235b>`__
   (newer ``pip`` threw an error).
-  Added a 2D cluster vs field KDE comparison, and the A-D test
   (`255 <https://github.com/asteca/ASteCA/issues/255>`__,
   `356 <https://github.com/asteca/ASteCA/issues/356>`__)
-  Added MAP, median and mode to output parameters.
-  Added R2 normality estimator to distributions
   (`401 <https://github.com/asteca/ASteCA/issues/401>`__)
-  Deprecated `KDE p-value
   function <https://github.com/asteca/ASteCA/commit/f218148e1f2a7abff591816c2271a7c6e2dc61ac>`__.
-  Deprecated ``trim_frame``, and ``manual`` `mode in photometric error
   rejection <https://github.com/asteca/ASteCA/commit/783975b22b8773c4ab08b3f1588e616cd3c858b2>`__.
-  Deprecated `integrated magnitude
   function <https://github.com/asteca/ASteCA/commit/1130c905e82048053267d3fcba41a967a88f77a2>`__.
-  Store input parameters as .json for each cluster
   (`126 <https://github.com/asteca/ASteCA/issues/126>`__)
-  Don’t read hidden files from the ‘isochrones’ folder
   (`403 <https://github.com/asteca/ASteCA/issues/403>`__)
-  Use KDE instead of Gaussian filters
   (`379 <https://github.com/asteca/ASteCA/issues/379>`__)
-  Split C2 plot into C2 and C3


`[v0.2.4] <https://github.com/asteca/asteca/releases/tag/v0.2.4>`__ - 2018-03-16
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Extend support for up to two colors.
-  Improved performance
   (`#357 <https://github.com/asteca/ASteCA/issues/357>`__):

   -  Make mass sampling optional
      (`#373 <https://github.com/asteca/ASteCA/issues/373>`__)
   -  Move binarity assignment outside of the synthetic cluster
      generation.
   -  Move isochrone sorting outside of the synthetic cluster
      generation.
   -  Move random floats for photometric errors outside of the synthetic
      cluster generation.
   -  Move random floats for completeness outside of the synthetic
      cluster generation. Code is now ~3.3X faster


`[v0.2.3] <https://github.com/asteca/asteca/releases/tag/v0.2.3>`__ - 2017-09-23
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Improved performance of synthetic cluster generation
   (`#227 <https://github.com/asteca/ASteCA/issues/227>`__). Code is now
   ~4X faster.
-  Fix excessive use of memory by Rbf interpolation
   (`#350 <https://github.com/asteca/ASteCA/issues/350>`__)
-  Use equal bin widths in LF and completeness function
   (`#300 <https://github.com/asteca/ASteCA/issues/300>`__)
-  Faster star separation by errors
   (`#351 <https://github.com/asteca/ASteCA/issues/351>`__)
-  Generalize Bayesian DA to N-dimensions, fix statistical issues,
   improve performance
   (`#352 <https://github.com/asteca/ASteCA/issues/352>`__)


`[v0.2.2] <https://github.com/asteca/asteca/releases/tag/v0.2.2>`__ - 2017-08-29
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Add weights to binned likelihood
   (`#216 <https://github.com/asteca/ASteCA/issues/216>`__)
-  Fix `bug in progress
   bar <https://github.com/asteca/ASteCA/commit/65d1f89bd0992120c8401c80ef976ba3c3803c38>`__.
-  Identify binaries in `plotted HR
   diagram <https://github.com/asteca/ASteCA/commit/7c650fb9b65090ea54064d385aa28087b3008c80>`__.
-  Modify the information presented by the `2-parameters density
   plots <https://github.com/asteca/ASteCA/commit/ec38070b4bb2c6d48d50c2bbd265f15bcc6347ee>`__.
   Takes care of `#71 <https://github.com/asteca/ASteCA/issues/71>`__.
-  Smarter empty field region around cluster region
   (`#345 <https://github.com/asteca/ASteCA/issues/345>`__).
-  Detect stars with duplicate IDs in data file
   (`#212 <https://github.com/asteca/ASteCA/issues/212>`__).


`[v0.2.1] <https://github.com/asteca/asteca/releases/tag/v0.2.1>`__ - 2017-08-11
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Fix issue with ‘tolstoy’ likelihood estimation
   (`#340 <https://github.com/asteca/ASteCA/issues/340>`__)
-  Fix a couple of issues with the error curve fitting
   (`#338 <https://github.com/asteca/ASteCA/issues/338>`__)
-  Add ‘fixed’ MPs algorithm (useful when no field region is available)
   (`#326 <https://github.com/asteca/ASteCA/issues/326>`__)
-  Fix crash when obtaining error curve
   (`#256 <https://github.com/asteca/ASteCA/issues/256>`__)


`[v0.2.0] <https://github.com/asteca/asteca/releases/tag/v0.2.0>`__ - 2017-08-07
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Generalized code to accept an arbitrary CMD in any *single*
   photometric system supported by the `CMD
   service <http://stev.oapd.inaf.it/cgi-bin/cmd>`__
   (`#24 <https://github.com/asteca/ASteCA/issues/24>`__).
-  Identify binary systems in synthetic clusters
   (`#199 <https://github.com/asteca/ASteCA/issues/199>`__).
-  Plots are now produced per blocks, instead of all together at the end
   (`#271 <https://github.com/asteca/ASteCA/issues/271>`__)
-  Switch dependency requirement from astroML to astropy
   (`#303 <https://github.com/asteca/ASteCA/issues/303>`__).
-  Remove unused error rejection modes
   (`#331 <https://github.com/asteca/ASteCA/issues/331>`__)
-  Simplify params_input.dat file
   (`#217 <https://github.com/asteca/ASteCA/issues/217>`__)
-  Check that all metallicity files contain the same number of age
   values (`#218 <https://github.com/asteca/ASteCA/issues/218>`__)
-  Add density maps analysis for center function
   (`#164 <https://github.com/asteca/ASteCA/issues/164>`__)
-  Remove weight added to the observed cluster CMD’s histogram
   (`#308 <https://github.com/asteca/ASteCA/issues/308>`__)
-  Fix bad parameter rounding
   (`#248 <https://github.com/asteca/ASteCA/issues/248>`__)
-  Add ‘max mag’ cut for synthetic clusters
   (`#302 <https://github.com/asteca/ASteCA/issues/302>`__,
   `#264 <https://github.com/asteca/ASteCA/issues/264>`__)
-  Simplify installation steps
   (`#88 <https://github.com/asteca/ASteCA/issues/88>`__,
   `#315 <https://github.com/asteca/ASteCA/issues/315>`__)
-  Plot results of brute force minimization
   (`#100 <https://github.com/asteca/ASteCA/issues/100>`__)
-  Make extinction parameter Rv a manual input parameter
   (`#314 <https://github.com/asteca/ASteCA/issues/314>`__)
-  Use numpy’s binning methods
   (`#317 <https://github.com/asteca/ASteCA/issues/317>`__)
-  Modify RDP limit
   (`#294 <https://github.com/asteca/ASteCA/issues/294>`__)
-  Store extra data from theoretical isochrones
   (`#201 <https://github.com/asteca/ASteCA/issues/201>`__)


`[v0.1.9.5] <https://github.com/asteca/asteca/releases/tag/v0.1.9.5>`__ - 2016-08-07
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Remove forgotten print line.
-  Print relevant information when data con not be read
   (`#262 <https://github.com/asteca/asteca/issues/262>`__).
-  Fix bad range issue
   (`#226 <https://github.com/asteca/asteca/issues/226>`__).


`[v0.1.9.4] <https://github.com/asteca/asteca/releases/tag/v0.1.9.4>`__ - 2016-07-25
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Add support for five tracks from the CMD service
   (`#276 <https://github.com/asteca/ASteCA/issues/276>`__).
-  Read metallicity files with underscores instead of decimal dots
   (`#277 <https://github.com/asteca/ASteCA/issues/277>`__).
-  Several important structural changes
   (`#273 <https://github.com/asteca/asteca/issues/273>`__): add
   ``first_run`` check, re-arrange and re-name modules, and move almost
   every part of the code into the ``packages/`` folder.


`[v0.1.9.3] <https://github.com/asteca/asteca/releases/tag/v0.1.9.3>`__ - 2016-05-25
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Add support for CMD in the `HST/ACS WFC photometric
   system <http://www.stsci.edu/hst/acs>`__ (requested by Daniel
   Arbelaez).


`[v0.1.9.2] <https://github.com/asteca/asteca/releases/tag/v0.1.9.2>`__ - 2016-04-17
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Add support for three CMDs in the `Strömgren photometric
   system <https://en.wikipedia.org/wiki/Str%C3%B6mgren_photometric_system>`__
   (requested by J. Hughes Clark).
-  Change likelihood density plots to `scatter
   plots <https://github.com/asteca/ASteCA/commit/6bac8749ba9b6b8c0fbaa2b226cca272e110e1cf>`__
   which show more information.
-  Add extra condition for DA break: minimum 10% of the runs `must have
   passed <https://github.com/asteca/ASteCA/commit/7095c0cd043804cce25d27a9e16650ecf8a2f7a5>`__.
-  Fix bug with `‘mag’
   mode <https://github.com/asteca/ASteCA/commit/272ed205d4beaaa8d3a10b2c664550140e238053>`__
   in ‘Reduced membership’, wouldn’t run if the Bayesian DA was skipped.
-  Fix minor bug
   (`#241 <https://github.com/asteca/asteca/issues/241>`__) when
   `printing KP results to
   screen <https://github.com/asteca/ASteCA/commit/62ffe4dad93fd5291900c08aa05af9e1c1cee5f2>`__.


`[v0.1.9.1] <https://github.com/asteca/asteca/releases/tag/v0.1.9.1>`__ - 2015-08-25
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Fixed rounding of errors that returned 0. values if error was larger
   than value (`#213 <https://github.com/asteca/asteca/issues/213>`__).
-  Check if ``pip`` module is installed + search for installed packages
   `globally, not
   locally <https://github.com/asteca/ASteCA/commit/3d04bb5247e001cf033a3df47e9f89e21c9dd2e5>`__.
-  Catch `badly
   formatted <https://github.com/asteca/ASteCA/commit/11ed705d9b23730ef8752d4553139c45700c0074>`__
   input data file.
-  Restructure `King radii
   obtention <https://github.com/asteca/ASteCA/commit/4d201b76edace038d6651b7c43ac997728de1c82>`__.
-  `Correctly plot
   stars <https://github.com/asteca/ASteCA/commit/c3ccc376a5d46415ae45b9f2e4572be50b75847d>`__
   in cluster region, not used in best fit function.


`[v0.1.9] <https://github.com/asteca/asteca/releases/tag/v0.1.9>`__ - 2015-06-18
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

(**Warning**: this release breaks compatibility with the previous
version of the ``params_input.dat`` & ``semi_input.dat`` files)

-  Models (ie: isochrone + extinction +distance modulus + mass
   distribution + binarity) are now evaluated *each time the GA selects
   them as a solution*, thus a new mass distribution is generated
   (`#186 <https://github.com/asteca/asteca/issues/186>`__). This has a
   performance cost, but provides higher accuracy in the best model
   assignment process since a single model can now be evaluated with a
   slightly different mass distribution several times (only with GA,
   *Brute Force* method will only process a model once).
-  Added an *exit switch* to the decontamination algorithm. It will stop
   iterations if the MPs converged to 0.1% tolerance values for all the
   stars in the cluster region (compared to the previous iteration).
   This speeds up the function considerably
   (`#185 <https://github.com/asteca/asteca/issues/185>`__).
-  The upper mass value in the IMF can now be `modified via the input
   parameters
   file <https://github.com/asteca/asteca/commit/4b1a897d69cf85b1c0263d738cf2132d9924eb9c>`__.
-  Code can now read ``params_input_XX.dat`` files when `using lazy
   parallelization <https://github.com/asteca/asteca/commit/f2508355d8136c2d5a6216093e6f9eda02bd99c1>`__.
-  Number of field regions `can now be set
   individually <https://github.com/asteca/ASteCA/commit/dc4c9223b0ec0a02904e30025eec50dfdc13637d>`__
   via the ``semi_input.dat`` file.
-  `Added ‘bb’ binning
   method <https://github.com/asteca/ASteCA/commit/d35c5611708d249e730bef77b0ee14226cce14de>`__
   based on `Bonnato & Bica
   (2007) <http://adsabs.harvard.edu/abs/2007MNRAS.377.1301B>`__. Sets
   bin widths of 0.25 and 0.5 for colors and magnitudes respectively.
-  Fixed bug in ``manual`` mode when `displaying
   errors <https://github.com/asteca/asteca/commit/2e4b1d8f8a084e78bc56d52df494a796a6909de6>`__.
-  Fixed bug when narrow frames were plotted
   (`#168 <https://github.com/asteca/asteca/issues/168>`__).
-  Moved text box outside of synthetic cluster’s plot to improve its
   visibility (`#205 <https://github.com/asteca/asteca/issues/205>`__).
-  Closed `#13 <https://github.com/asteca/asteca/issues/13>`__. Saha’s W
   likelihood needs the number of model points to be fixed, which
   prevents it from being used when the mass varies. There’s nothing to
   be gained by adding this function.
-  Caveat dragged from version
   `0.1.2 <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__ is
   `resolved <https://github.com/asteca/ASteCA/commit/ff3b240ec3d1b2339ce51cf262e71810a33b6517>`__.


`[v0.1.8] <https://github.com/asteca/asteca/releases/tag/v0.1.8>`__ - 2015-04-09
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

(**Warning**: this release breaks compatibility with the previous
version of the ``params_input.dat`` file)

-  Added ``local`` and ``mp_05`` methods to the selection of which stars
   to use in the best fit cluster parameter assignation process
   (`#180 <https://github.com/asteca/asteca/issues/180>`__,
   `#183 <https://github.com/asteca/asteca/issues/183>`__).
-  Added an *automatic update checker* function that notifies the user
   if an updated version of ``ASteCA`` is available for download
   (`#179 <https://github.com/asteca/asteca/issues/179>`__).
-  Added grid lines over the photometric diagrams of the observed and
   synthetic cluster, showing the binning made by the method selected in
   each case (`#131 <https://github.com/asteca/asteca/issues/131>`__).
-  Best fit synthetic cluster found is now saved to file
   (`#154 <https://github.com/asteca/asteca/issues/154>`__).
-  Correctly obtain approximate number of members (``n_memb``) and
   contamination index (``CI``) when the cluster radius extends beyond
   the RDP, thus making the field star density value (``field_dens``)
   unreliable (`#111 <https://github.com/asteca/asteca/issues/111>`__).
-  Added ``f10`` flag to alert when the ``memb_par`` value is greater
   than +-0.33, which means that there are twice as many estimated true
   members in either method
   (`#175 <https://github.com/asteca/asteca/issues/175>`__).
-  Improved ``top_tiers`` plotting and saved file
   (`#184 <https://github.com/asteca/asteca/issues/184>`__).

**Caveats**

-  Same as version
   `0.1.2 <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__.


`[v0.1.7] <https://github.com/asteca/asteca/releases/tag/v0.1.7>`__ - 2015-03-26
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

(**Warning**: this release breaks compatibility with the previous
version of the ``params_input.dat`` file)

-  Re-write ``lowexp`` `error rejection
   method <https://github.com/asteca/asteca/commit/6b2857aefa2878ee5aba245a7fbf9cc1f423820b>`__,
   now uses *prediction bands* instead of *confidence intervals*.
-  Force ``matplotlib``\ ’s backend to make the code `work in
   servers <https://github.com/asteca/asteca/commit/197af6439baabd3e9db4039775aba721d84047a2>`__.
-  Fixed ``eyefit`` method for `error
   rejection <https://github.com/asteca/asteca/commit/d92be0c8e398739fba562d59ba35b11eeac9a9a0>`__.
   It changed after fixing
   `#169 <https://github.com/asteca/asteca/issues/169>`__.
-  Added `SDSS
   CMDs <https://github.com/asteca/asteca/commit/2324a70f402ddbe9fdde203c3745f93b6d6dc545>`__
   ``g vs (u-g)`` & ``g vs (g-r)``, at the request of Tjibaria Pijloo
   (Department of Astrophysics, Radboud University Nijmegen).
-  Fixed bug in binarity generation for the CMDs of the form
   ``X vs (X-Y)``
   (`#181 <https://github.com/asteca/asteca/issues/181>`__).
-  Smarter selection of stars to be used by the best fit function,
   improvements in several plots
   (`#171 <https://github.com/asteca/asteca/issues/171>`__,
   `#172 <https://github.com/asteca/asteca/issues/172>`__).
-  Best fit function can now accept a *minimum magnitude* value instead
   of just a *minimum probability* value
   (`#115 <https://github.com/asteca/asteca/issues/115>`__).
-  Added a ``memb_par`` parameter to compare the number of approximate
   cluster members obtained via the structural analysis and via the
   decontamination algorithm
   (`#162 <https://github.com/asteca/asteca/issues/162>`__).
-  Code is now able to correctly read the names of files with `more than
   one dot in it’s
   name <https://github.com/asteca/asteca/commit/c0358ed9526b835bfeeddf75804002ad51c69610>`__.
-  Fixed bad `alphabetical
   ordering <https://github.com/asteca/asteca/commit/b6ca2a2df8b7e614dc9beb38e99400e3b69208bf>`__
   of input cluster files.
-  Better limits for photometric diagram
   (`#173 <https://github.com/asteca/asteca/issues/173>`__).
-  Fixed ``DeprecationWarning``
   `issue <https://github.com/asteca/asteca/commit/97d77f1d7f36adf6af6398a2f4a5b944598fda8f>`__.
-  Invert x axis when `RA cords are
   used <https://github.com/asteca/asteca/commit/e99da37a398c446d71c59c43f4547434d0c9f7e7>`__
   (improved
   `here <https://github.com/asteca/asteca/commit/aeb7d7d097eb40289d2bb4c83adf433567bb28d0>`__).
-  Several fixes and improvements made to plotted diagrams
   (`5c7dc7f <https://github.com/asteca/asteca/commit/5c7dc7f9f348bf2bedb3eb86daf7decbbf83df33>`__;
   `1642349 <https://github.com/asteca/asteca/commit/16423496d22bb843294189fd121a0ed8a0c6e783>`__;
   `b57028c <https://github.com/asteca/asteca/commit/b57028c93259afbf3cbebc905c482349fcb6ef7a>`__;
   `240178a <https://github.com/asteca/asteca/commit/240178a3c797910d6a807a41a8dd6c2f94d82cfb>`__;
   `9ec0ab8 <https://github.com/asteca/asteca/commit/9ec0ab8c3d966e0dbe19c6b5cff65e1cb381c939>`__;
   `fef14c4 <https://github.com/asteca/asteca/commit/fef14c476b88bc9f82bcd39e96cee222a0628cdd>`__;
   `db0df2a <https://github.com/asteca/asteca/commit/db0df2adc8d9821ab5122ba6b6482557627a779e>`__;
   `575ebe7 <https://github.com/asteca/asteca/commit/575ebe7de64c1c4da04eb7c18dfab4b8bd1b2751>`__;
   `#177 <https://github.com/asteca/asteca/issues/177>`__;
   `#178 <https://github.com/asteca/asteca/issues/178>`__).


**Caveats**

-  Same as version
   `0.1.2 <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__.


`[v0.1.61] <https://github.com/asteca/asteca/releases/tag/v0.1.61>`__ - 2015-03-04
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Added `“lazy
   parallelization” <https://github.com/asteca/asteca/commit/b536c84c2ad085bbe8ff10a0b6535618ae1ba09a>`__
   ability. Now the user can run as many instances of the code as needed
   simply by creating extra ``asteca_xx.py`` and ``input_xx`` folders
   where ``xx`` are integers of the form: 01, 02,…, 99.
-  `Reposition <https://github.com/asteca/asteca/commit/e7dec4b75a62ff397ee62cb322345f6b17b74ff6>`__
   several text boxes in output images, newer versions of ``matplotlib``
   moved them from the previous position.
-  Fix `bad
   import <https://github.com/asteca/asteca/commit/9bed2166e9cc36faa7077c79c436c50e40801820>`__
   of ``rpy2`` package, positioned incorrectly in two functions.
-  Fix ``DeprecationWarning`` showing when ``exp_function`` was used
   (`#169 <https://github.com/asteca/asteca/issues/169>`__).


**Caveats**

-  Same as version
   `0.1.2 <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__.


`[v0.1.5] <https://github.com/asteca/asteca/releases/tag/v0.1.5>`__ - 2015-03-03
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

(**Warning**: this release breaks compatibility with the previous
version of the ``params_input.dat`` file)

-  Improved radius assignment algorithm
   (`#146 <https://github.com/asteca/asteca/issues/146>`__).
-  Detect cropped cluster region and use correct area when generating
   field regions
   (`#139 <https://github.com/asteca/asteca/issues/139>`__,
   `#157 <https://github.com/asteca/asteca/issues/157>`__).
-  Fixed bug that crashed the code when top tiers synthetic clusters
   with no stars were plotted
   (`#147 <https://github.com/asteca/asteca/issues/147>`__). Added
   minimum total mass of 10Mo.
-  Fixed bug where KDE p-values for field vs field comparison were
   artificially increased by comparing a field region with itself
   (`#138 <https://github.com/asteca/asteca/issues/138>`__).
-  Obtain KDE p-value even if one field region is defined
   (`#114 <https://github.com/asteca/asteca/issues/114>`__).
-  Fixed small bug that prevented integrated magnitude curves from being
   plotted (`#145 <https://github.com/asteca/asteca/issues/145>`__).
-  Fixed several smaller bugs and issues
   (`#110 <https://github.com/asteca/asteca/issues/110>`__,
   `#150 <https://github.com/asteca/asteca/issues/150>`__,
   `#140 <https://github.com/asteca/asteca/issues/140>`__,
   `#142 <https://github.com/asteca/asteca/issues/142>`__,
   `#141 <https://github.com/asteca/asteca/issues/141>`__,
   `#149 <https://github.com/asteca/asteca/issues/149>`__,
   `#95 <https://github.com/asteca/asteca/issues/95>`__,
   `#148 <https://github.com/asteca/asteca/issues/148>`__,
   `#136 <https://github.com/asteca/asteca/issues/136>`__,
   `#163 <https://github.com/asteca/asteca/issues/163>`__,
   `#143 <https://github.com/asteca/asteca/issues/143>`__).


**Caveats**

-  Same as version
   `0.1.2 <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__.


`[v0.1.4] <https://github.com/asteca/asteca/releases/tag/v0.1.4>`__ - 2014-12-18
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Improved plotting of crowded fields
   (`#62 <https://github.com/asteca/asteca/issues/62>`__).
-  Function to generate image is now more stable
   (`#112 <https://github.com/asteca/asteca/issues/112>`__). Re-arranged
   plots in output image.
-  Add *Top tiers* models output
   (`#130 <https://github.com/asteca/asteca/issues/130>`__).
-  Fixed small bug in KDE p-values function
   (`#134 <https://github.com/asteca/asteca/issues/134>`__).
-  Minor re-arrangement with semi-input data.


**Caveats**

-  Same as version
   `0.1.2 <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__.


`[v0.1.3] <https://github.com/asteca/asteca/releases/tag/v0.1.3>`__ - 2014-12-10
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Accept arrays of non-equispaced parameter values instead of only
   equispaced ranges
   (`#121 <https://github.com/asteca/asteca/issues/121>`__).
-  Added support for log-normal `Chabrier
   (2001) <http://adsabs.harvard.edu/abs/2001ApJ...554.1274C>`__ IMF.
-  More precise encoding/decoding in genetic algorithm.
-  Functions separated into sections
   (`#125 <https://github.com/asteca/asteca/issues/125>`__).
-  Input parameters set as global variables
   (`#132 <https://github.com/asteca/asteca/issues/132>`__).


**Caveats**

-  Same as version
   `0.1.2 <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__.


`[v0.1.2] <https://github.com/asteca/asteca/releases/tag/v0.1.2>`__ - 2014-12-01
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Likelihood method now supports `Dolphin
   (2002) <http://adsabs.harvard.edu/abs/2002MNRAS.332...91D>`__
   *Poisson likelihood ratio* function.
-  Closed `#120 <https://github.com/asteca/asteca/issues/120>`__,
   `#101 <https://github.com/asteca/asteca/issues/101>`__,
   `#129 <https://github.com/asteca/asteca/issues/129>`__,
   `#124 <https://github.com/asteca/asteca/issues/124>`__,
   `#102 <https://github.com/asteca/asteca/issues/102>`__.
-  Minor `position
   fix <https://github.com/asteca/asteca/commit/00538bda879009bae0a4e7565b124c8939c75d0f>`__
   for synthetic cluster text box in output plot.
-  Brute force algorithm now returns `correct
   errors <https://github.com/asteca/asteca/commit/afe30cbdff561a90986a638c55a4b7247fd0bc53>`__.
-  Some fixes for when unique values in the input parameter ranges are
   used
   (`[1] <https://github.com/asteca/asteca/commit/7cc383d799f2af5c1f1f8a6dcfc80e639461f02d>`__,
   `[2] <https://github.com/asteca/asteca/commit/c6505025d4c3b6147a2913fad648dc18c125376b>`__).
-  Replaced deprecated `compiler
   package <https://github.com/asteca/asteca/commit/f9e8c5edba5f5ca8cc33ec1afb4d137f7167e8df>`__
   used to flatten list.


**Caveats**

-  Still not sure why *tolstoy* likelihood is biased towards high masses
   :confused:


`[v0.1.1] <https://github.com/asteca/asteca/releases/tag/v0.1.1>`__ - 2014-11-07
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

*More stable release.*

-  Closed `#113 <https://github.com/asteca/asteca/issues/113>`__,
   `#116 <https://github.com/asteca/asteca/issues/116>`__.
-  Minor
   `change <https://github.com/asteca/asteca/commit/3cffb4faa0c1dc6956aae2217c73afb4f392e53d>`__
   to error function.
-  Closed *Known issues* from previous version.


**Caveats**

-  Same as previous version.


`[v0.1.0] <https://github.com/asteca/asteca/releases/tag/v0.1.0>`__ - 2014-10-08
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

*First semi-stable buggy release*

-  Closed `#72 <https://github.com/asteca/asteca/issues/72>`__,
   `#99 <https://github.com/asteca/asteca/issues/99>`__,
   `#37 <https://github.com/asteca/asteca/issues/37>`__.
-  Changed the way the IMF was
   `sampled <https://github.com/Gabriel-p/asteca/commit/0671e74c52fbecde6bcbb1afb1c2624875156e57>`__,
   now it should be faster and more precise.
-  Some speed improvements (moved things around mainly).
-  Binary fraction is now a free parameter.

**Known issues**

-  **Serious bug**: if the DA is set to run but the *Best fit method*
   isn’t, the final plot can’t be produced since the ``syn_cl_err``
   function isn’t used
   (`fixed <https://github.com/Gabriel-p/asteca/commit/3e806bd0af5d7fcd7c8f2940716df880f4c1b67d>`__
   in next release).
-  Forgotten ``print`` prints out mass values every time the E/I
   operator is applied
   (`fixed <https://github.com/Gabriel-p/asteca/commit/8b313ef60fddccc41fd6fb7b9746f75f3e867d39>`__
   in next release).
-  If the number of points (``n_left``) in the radius finding function
   is smaller than 4, a very small radius is likely to be selected.
   `Fixed <https://github.com/Gabriel-p/asteca/commit/c247fd7fa4cca4d6bb341263434a4a43a4778efd>`__
   in next release.


**Caveats**

-  The total initial mass can be set as a free parameter but the
   likelihood function will select always synthetic clusters of high
   mass. Thus it is advised to leave this parameter fixed to 1000 solar
   masses.
-  The binary fraction found is not stored in the output data file.
-  Some density map plots for mass and binary fraction are missing.



`[v4.0.0-beta] <https://github.com/asteca/asteca/releases/tag/v4.0.0-beta>`__ - 2014-09-23
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Closed `#85 <https://github.com/asteca/asteca/issues/85>`__,
   `#70 <https://github.com/asteca/asteca/issues/70>`__,
   `#43 <https://github.com/asteca/asteca/issues/43>`__,
   `#86 <https://github.com/asteca/asteca/issues/86>`__.
-  Metallicity and age now take steps in the GA.
-  Add
   `checker <https://github.com/asteca/ASteCA/blob/v4.0.0-beta/functions/checker.py>`__
   function to make sure certain parameters are set correctly before
   running.
-  Number of points in ``get_radius`` increased 20% –> 25% of `the
   RDP <https://github.com/Gabriel-p/asteca/commit/a2e9b8f16111d5adafe66fed1eb64ed8bc03997b>`__.



`[v3.0.0-beta] <https://github.com/asteca/asteca/releases/tag/v3.0.0-beta>`__ - 2014-09-16
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Closed: `#89 <https://github.com/asteca/asteca/issues/89>`__,
   `#77 <https://github.com/asteca/asteca/issues/77>`__,
   `#80 <https://github.com/asteca/asteca/issues/80>`__.
-  The ``params_input.dat`` and ``semi_input.dat`` files are now located
   at the top level next to ``asteca.py``.
-  Cluster’s photometric files are not longer required to be stored
   inside a sub-folder to be picked-up by the code.



`[v2.0.1-beta] <https://github.com/asteca/asteca/releases/tag/v2.0.1-beta>`__ - 2014-09-15
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Correct version number.



`[v2.0.0-beta] <https://github.com/asteca/asteca/releases/tag/v2.0.0-beta>`__ - 2014-09-11
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

-  Closed issues: `#15 <https://github.com/asteca/asteca/issues/15>`__,
   `#73 <https://github.com/asteca/asteca/issues/73>`__,
   `#53 <https://github.com/asteca/asteca/issues/53>`__,
   `#24 <https://github.com/asteca/asteca/issues/24>`__,
   `#75 <https://github.com/asteca/asteca/issues/75>`__,
   `#79 <https://github.com/asteca/asteca/issues/79>`__,
   `#81 <https://github.com/asteca/asteca/issues/81>`__,
   `#59 <https://github.com/asteca/asteca/issues/59>`__,
   `#83 <https://github.com/asteca/asteca/issues/83>`__,
   `#78 <https://github.com/asteca/asteca/issues/78>`__,
   `#69 <https://github.com/asteca/asteca/issues/69>`__,
   `#74 <https://github.com/asteca/asteca/issues/74>`__.
-  Changed name of package (OCAAT –> ASteCA).
-  Added separate function to handle the spatial 2D histogram.
-  Changes to ``get_center`` function (now hopefully simpler)
-  Added UBVI support for *V vs (U-V)*.
-  Added 2MASS CMD support for *J vs (J-H)*, *H vs (J-H)* and *K vs
   (H-K)*.
-  Improve field star regions integrated magnitudes curve averaging.
-  Simplify process of adding a new CMD.
-  Added details on how the integrated magnitude calculation is done in
   the manual.
-  Lots of minor edits/corrections.



`[v1.0.0-beta] <https://github.com/asteca/asteca/releases/tag/v1.0.0-beta>`__ - 2014-08-24
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

*First beta release*

Version used (with some small changes) in the `original
article <http://www.aanda.org/articles/aa/abs/2015/04/aa24946-14/aa24946-14.html>`__.
