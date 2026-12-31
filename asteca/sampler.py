from typing import Any

import numpy as np

from .modules import HAS_NUMBA
from .modules.synthetic.engine import FULL_PARAMS
from .synthetic import Synthetic

# Temperature used with temperature="auto", as (max N, temperature) pairs: the first
# pair with N <= max N applies, where N is the number of stars in the observed
# cluster. The values were calibrated on mock clusters so that the 16th-84th
# percentiles cover the true values ~68% of the time (or somewhat more). A temperature
# above 1 accounts for the mismatch between the model and the data, and for the random
# sampling of the synthetic clusters, which otherwise give too narrow posteriors for
# large clusters; for small clusters it degrades the fit.
# With more than one color these values are multiplied by the number of colors: the
# likelihood adds one Hess diagram per color, all of them sharing the magnitude, so
# without the factor the posteriors are too narrow.
AUTO_TEMPERATURES = ((150, 1.0), (400, 2.0), (np.inf, 4.0))
# The values above assume a typical fit of ~5 parameters, whose correlations (e.g.:
# age with distance, extinction and metallicity) widen the marginal posteriors. With
# fewer fitted parameters the posteriors are narrower while the errors stay the same,
# which matters for small clusters: if at most AUTO_FEW_PARAMS_MAX parameters are
# fitted and N <= AUTO_FEW_PARAMS_N, the temperature is multiplied by
# AUTO_FEW_PARAMS_FACTOR
AUTO_FEW_PARAMS_MAX = 2
AUTO_FEW_PARAMS_N = 150
AUTO_FEW_PARAMS_FACTOR = 2.0
# run() warns if more than this fraction of the likelihood evaluations used synthetic
# clusters that do not overlap the observed one: most of the prior volume can not
# reproduce the cluster. With priors that are reasonable for the cluster the fraction
# is usually a few percent at most
NO_OVERLAP_WARN = 0.5
# Warn only when the last MCMC move reaches its hard step limit and leaves more
# than this fraction unmoved. Different acceptance rates across particles can
# routinely produce larger fractions even when the run reaches its ESS target.
UNMOVED_WARN = 0.1
# Minimum width of a prior, relative to the largest absolute value of its limits. A
# double has ~1e16 distinct values per unit of relative change, so this leaves
# ~1e8 of them in the prior range; narrower ranges hold so few values that the
# parameter is effectively fixed
MIN_PRIOR_WIDTH = 1e-8


class Sampler:
    """Estimate an observed cluster's fundamental parameters with Sequential Monte Carlo.

    See the :ref:`sampler_module` guide for examples, the sampling algorithm
    and the likelihood. Call :py:meth:`run` to fit the cluster, then use
    :py:meth:`summary` or :py:meth:`posterior` to retrieve the results.

    :param synthcl: A :py:class:`asteca.Synthetic` object calibrated with the
        observed cluster. The sampler inherits its seed and default parameter
        values at creation and its differential reddening model at the first
        call to :py:meth:`run`.
    :type synthcl: Synthetic
    :param priors: Map each fitted parameter to ``(min, max)`` for a uniform prior
        or ``(dist, min, max)`` for a truncated, frozen continuous ``scipy.stats``
        distribution. Omitted parameters stay fixed at their defaults.
        See :ref:`sampler_priors` for examples.
    :type priors: dict[str, tuple]
    :param temperature: Positive divisor of the log pseudo-likelihood or
        ``"auto"`` for :ref:`automatic selection <sampler_temperature>`.
    :type temperature: float | str
    :param n_effective: Target effective sample size used to choose the next
        inverse temperature.
    :type n_effective: int
    :param n_active: Number of particles moved by MCMC per iteration.
        Must exceed the number of fitted parameters and be at most ``n_effective``.
    :type n_active: int
    :param n_threads: Threads per batch, from ``1`` to ``NUMBA_NUM_THREADS``.
        ``None`` uses Numba's current setting. Ignored without Numba.
    :type n_threads: int | None
    :param verbose: Verbosity level. Set to ``0`` to suppress progress messages.
    :type verbose: int

    :raises ValueError: If ``synthcl`` is uncalibrated, the priors are empty,
        invalid or include an inactive parameter, or a sampler setting is invalid.
    """

    def __init__(  # noqa: DOC502, RUF100
        self,
        synthcl: Synthetic,
        priors: dict[str, tuple],
        temperature: float | str = "auto",
        n_effective: int = 256,
        n_active: int = 128,
        n_threads: int | None = None,
        verbose: int = 1,
    ) -> None:
        self.synthcl = synthcl
        # Fixed at the first call to run(), including a time-limited warm-up.
        self._DR_distribution: str | None = None
        self._run_temperature: float | None = None
        from .modules.smc import _as_count

        self.n_effective = _as_count("n_effective", n_effective, 1)
        self.n_active = _as_count("n_active", n_active, 1)
        self.n_threads = n_threads
        # The seed is inherited from the Synthetic object
        self.seed = int(synthcl.seed)
        self.verbose = verbose

        from .modules.prior import Prior
        from .modules.smc import PersistentSMC

        self.names = list(priors)
        # Priors, and their (min, max) limits (for the truncated distributions,
        # intersected with their support)
        self._prior = Prior(self.names, [priors[k] for k in self.names])
        self.bounds = self._prior.bounds
        # Generates the synthetic clusters and evaluates their log-likelihoods
        self._engine = synthcl._engine
        self._check_args(temperature)

        # Preserve the legacy stream for 32-bit seeds. For larger seeds, MT19937
        # uses SeedSequence to initialize its state from all the seed bits.
        seed = self.seed if self.seed < 2**32 else np.random.MT19937(self.seed)
        self.rng = np.random.RandomState(seed)

        # Best solution found during the run (largest log-likelihood), returned by
        # summary()
        self._best_lnl = -np.inf
        self._best_params: dict[str, float] = {}
        # Goodness of fit of the posterior medians, set by run() and returned by
        # summary()
        self._D = np.nan
        self._D_std = np.nan
        # Number of log-likelihood evaluations, and of those whose synthetic cluster
        # does not overlap the observed one, used by run() (NO_OVERLAP_WARN)
        self._n_lnl = 0
        self._n_lnl_no_overlap = 0

        self._smc = PersistentSMC(
            self._log_lkl_batch,
            self._prior,
            self.n_effective,
            self.n_active,
            self.rng,
            callback=self._progress if self.verbose > 1 else None,
        )

        self._print("\nSampler object generated")
        self._print(f"Fitted params  : {self.names}", 1)
        self._print(f"Temperature    : {self.temperature:g}", 1)
        self._print(f"n_effective    : {self.n_effective}", 1)
        self._print(f"n_active       : {self.n_active}", 1)
        self._print(f"Threads        : {self._n_threads_str()}", 1)
        self._print(f"Random seed    : {self.seed}", 1)

    @property
    def DR_distribution(self) -> str | None:
        """Differential reddening model of the fit, or ``None`` before the first run."""
        return self._DR_distribution

    def _n_threads_str(self) -> str:
        """Number of threads used to evaluate each batch, for the verbose output"""
        if not HAS_NUMBA:
            return "1 (numba not installed)"
        if self.n_threads is not None:
            return str(self.n_threads)
        import numba

        return f"{numba.get_num_threads()} (numba's setting)"

    def _print(self, mssg: str, level: int = 0) -> None:
        """Verbose print method"""
        if self.verbose > level:
            print(mssg)

    def _check_args(self, temperature: float | str) -> None:
        """Validate the input arguments, and set the ``temperature``, ``_obs``,
        ``_lkl``, ``_P_default`` and ``_P_cols`` attributes"""
        obs = self.synthcl._require_calibrated()
        # Observed cluster and its likelihood. A later call to 'synthcl.calibrate()'
        # does not affect these objects
        self._obs = obs
        self._lkl = obs.lkl

        if len(self.names) == 0:
            raise ValueError("At least one parameter must be included in 'priors'")
        for k, (pmin, pmax) in zip(self.names, self.bounds):
            if not (np.isfinite(pmin) and np.isfinite(pmax) and pmin < pmax):
                raise ValueError(f"Prior of '{k}' must be finite and with min < max")
            # A range of a few floating-point steps holds only a few distinct values:
            # the parameter is effectively fixed, and its samples are duplicated
            if pmax - pmin < MIN_PRIOR_WIDTH * max(abs(pmin), abs(pmax)):
                raise ValueError(
                    f"Prior of '{k}' is too narrow (max - min = {pmax - pmin:.3g}, "
                    + f"less than {MIN_PRIOR_WIDTH:g} times the largest absolute "
                    + "limit): to fix it, remove it from 'priors' and set its value "
                    + "in the 'def_params' of the 'synthcl' object"
                )
        # The limits of the priors must be valid values of the parameters: they are
        # checked as those of the synthetic clusters (unknown names, isochrones'
        # ranges, negative values, Rv > 0). As all the priors are bounded by these
        # limits, this makes all the values that the sampler can propose valid
        try:
            corners = self._engine.validate_params(dict(zip(self.names, self.bounds)))
        except ValueError as err:
            raise ValueError(f"Invalid 'priors': {err}") from None

        # Each corner includes the fixed defaults as well as the prior limits.
        low, high = (dict(zip(FULL_PARAMS, row)) for row in corners)
        if "Rv" in self.names:
            if self._engine.ext_law == "GAIADR3":
                raise ValueError(
                    "Invalid 'priors': cannot fit 'Rv' with GAIADR3, which ignores it"
                )
            if high["Av"] == high["DR"] == 0:
                raise ValueError(
                    "Invalid 'priors': cannot fit 'Rv' when Av and DR are both fixed "
                    + "at zero"
                )
        for name in ("met", "loga"):
            if name in self.names and len(self._engine.met_age_dict[name]) == 1:
                raise ValueError(
                    f"Invalid 'priors': cannot fit '{name}' with a single grid value"
                )
        if low["bf_min"] >= 1:
            for name in ("bf_min", "bf_amp"):
                if name in self.names:
                    raise ValueError(
                        f"Invalid 'priors': cannot fit '{name}' when bf_min is "
                        + "always >= 1"
                    )

        # Parameters of the models evaluated by _log_lkl_batch(): the default values, with
        # the sampled ones in the columns of the fitted parameters
        self._P_default = corners[0]
        self._P_cols = [FULL_PARAMS.index(k) for k in self.names]

        if isinstance(temperature, str):
            if temperature != "auto":
                raise ValueError(
                    "'temperature' must be a positive number or 'auto', got "
                    + f"'{temperature}'"
                )
            # Number of observed stars with valid photometry (the number of stars of
            # the synthetic clusters), as in the calibration of AUTO_TEMPERATURES
            N = self._engine.N_synth
            # One Hess diagram per color in the likelihood, see AUTO_TEMPERATURES
            N_colors = sum(c is not None for c in obs.colors)
            temperature = N_colors * next(t for n, t in AUTO_TEMPERATURES if N <= n)
            # Few fitted parameters and few stars, see AUTO_FEW_PARAMS_FACTOR
            if len(self.names) <= AUTO_FEW_PARAMS_MAX and N <= AUTO_FEW_PARAMS_N:
                temperature *= AUTO_FEW_PARAMS_FACTOR
        self.temperature = self._validate_temperature(temperature)
        if self.n_active < 2 or self.n_effective < self.n_active:
            raise ValueError("Must have 'n_effective' >= 'n_active' >= 2")

        # 'n_threads' is only used with numba installed. It is validated here, so
        # that an invalid value is reported before the run starts
        n_threads = self.n_threads
        if HAS_NUMBA and n_threads is not None:
            import numba

            if (
                isinstance(n_threads, bool)
                or not isinstance(n_threads, (int, np.integer))
                or n_threads < 1
            ):
                raise ValueError(
                    f"'n_threads' must be a positive integer, got {n_threads!r}"
                )
            # NUMBA_NUM_THREADS is set dynamically in numba.config (unknown to type
            # checkers)
            max_threads = numba.config.NUMBA_NUM_THREADS  # pyright: ignore[reportPrivateImportUsage, reportAttributeAccessIssue]
            if n_threads > max_threads:
                raise ValueError(
                    f"'n_threads={n_threads}' can not be larger than "
                    + f"NUMBA_NUM_THREADS={max_threads}"
                )

    @staticmethod
    def _validate_temperature(temperature: float, allow_auto: bool = True) -> float:
        """Validated numeric temperature. ``allow_auto`` only sets the error message:
        'auto' is resolved to a number at sampler creation, so it is not a valid
        value of the ``temperature`` attribute checked by :py:meth:`run`"""
        if (
            isinstance(temperature, (bool, np.bool_))
            or not isinstance(temperature, (int, float, np.integer, np.floating))
            or not (np.isfinite(temperature) and temperature > 0)
        ):
            if allow_auto:
                raise ValueError(
                    "'temperature' must be a finite number larger than 0 or 'auto', "
                    + f"got {temperature!r}"
                )
            raise ValueError(
                "The 'temperature' attribute must be a finite number larger than 0, "
                + f"got {temperature!r}. 'auto' is only resolved when the Sampler is "
                + "created"
            )
        return float(temperature)

    def _log_lkl_batch(self, params_arr: np.ndarray) -> np.ndarray:
        """Vectorized log-likelihood, ``params_arr`` has shape
        ``(n_particles, n_dim)``"""
        # The sampler only proposes values inside the priors, which are all valid
        # (see _check_args()), so they are not validated again
        P = np.tile(self._P_default, (len(params_arr), 1))
        P[:, self._P_cols] = params_arr
        # Differential reddening model of this run, set by run()
        assert self.DR_distribution is not None
        assert self._run_temperature is not None
        lnl = self._engine.log_lkl_batch(
            P,
            self.DR_distribution,
            self._lkl,
            self._run_temperature,
            self.n_threads,
        )
        lnl = np.asarray(lnl, dtype=float)
        # The log-likelihood is finite by construction (models with no overlap get a
        # 'no match' distance, see likelihood.Tremmel.log_lkl()): NaN or +inf values
        # are a bug, not a zero likelihood
        bad = np.isnan(lnl) | np.isposinf(lnl)
        if np.any(bad):
            i = int(np.argmax(bad))
            raise ValueError(
                f"The log-likelihood is {lnl[i]} for the parameters "
                + f"{dict(zip(self.names, map(float, params_arr[i])))}"
            )
        # Normalized distances 'd' (see likelihood.Tremmel.log_lkl()): 'd >= 1'
        # if no synthetic star falls in any bin of the observed Hess diagram, or
        # if the synthetic cluster is empty ('d = 10'). The small tolerance absorbs
        # the rounding of the conversion
        dist = self._lkl.distance(lnl, self._run_temperature)
        self._n_lnl += lnl.size
        self._n_lnl_no_overlap += int(np.sum(dist >= 1.0 - 1e-9))

        i = int(np.argmax(lnl))
        if lnl[i] > self._best_lnl:
            self._best_lnl = float(lnl[i])
            self._best_params = dict(zip(self.names, map(float, params_arr[i])))
        return lnl

    def _progress(self, particles: dict) -> None:
        """Print the progress of the run"""
        print(
            f"iter {particles['iter']:>3d} | beta {particles['beta']:.4f} | "
            + f"ESS {particles['ess']:>6.0f} | calls {particles['calls']:>7d} | "
            + f"accept {particles['accept']:.3f} | steps {particles['steps']:>3d}"
            + f" | unmoved {particles['unmoved']:.1%}"
        )

    def run(self, n_total: int = 256, max_time: float | None = None) -> None:
        """Start or continue sampling the posterior.

        The target is to reach the posterior with ``ess_unique >= n_total``.
        See :ref:`sampler_stop` for the iteration limits and early stopping warnings.

        Call this method again to resume or increase ``n_total``. Each call gets
        a fresh time budget. A timeout sets ``timed_out=True`` for that call and
        can affect reproducibility even with a fixed seed.

        Use :py:meth:`posterior` or :py:meth:`summary` to retrieve the results.
        See :ref:`sampler_summary` for the run attributes and their interpretation.

        :param n_total: Target effective sample size of distinct posterior
            samples. Must be a positive integer.
        :type n_total: int
        :param max_time: Positive time budget in seconds, or ``None`` or ``inf``
            for no limit. The initial prior draws and any iteration in progress
            always finish, so the budget may be exceeded.
        :type max_time: float | None

        :raises ValueError: If either argument is invalid or the likelihood
            temperature or differential reddening model changed since the first call.
        """
        from .modules.smc import _as_count

        n_total = _as_count("n_total", n_total, 1)
        if max_time is not None:
            if isinstance(max_time, bool) or not isinstance(
                max_time, (int, float, np.integer, np.floating)
            ):
                raise ValueError(
                    f"'max_time' must be None or a positive number, got {max_time!r}"
                )
            if not max_time > 0:
                raise ValueError(f"'max_time' must be larger than 0, got {max_time}")
            max_time = float(max_time)

        # The model can not change within a run (the samples of all the iterations
        # are combined)
        temperature = self._validate_temperature(self.temperature, allow_auto=False)
        if self._run_temperature is None:
            self._run_temperature = temperature
            self._DR_distribution = self.synthcl.DR_distribution
        elif temperature != self._run_temperature:
            raise ValueError(
                "The likelihood temperature changed since this run started. Restore "
                + f"temperature={self._run_temperature:g} or create a new Sampler object"
            )
        elif self.synthcl.DR_distribution != self.DR_distribution:
            raise ValueError(
                "The differential reddening model of the 'synthcl' object changed "
                + f"from '{self.DR_distribution}' to "
                + f"'{self.synthcl.DR_distribution}' since this run started. Restore "
                + "it to continue the run, or create a new Sampler object"
            )

        self._print("\nRunning sampler...", 1)
        self._print(f"Diff reddening : {self.DR_distribution}", 1)
        self._smc.run(n_total, max_time)

        self.timed_out = bool(self._smc.timed_out)
        self.n_calls = int(self._smc.calls)
        self.n_iter = int(self._smc.t)
        self.logz = float(self._smc.logz)
        # Normalized distance of the best solution, from 0 (exact match) to 1 (no
        # overlap), see likelihood.Tremmel.log_lkl()
        best_dist = float(self._lkl.distance(self._best_lnl, self._run_temperature))

        self._print(f"Iterations     : {self.n_iter}", 1)
        self._print(f"Likelihood calls: {self.n_calls}", 1)
        if self.verbose > 1:
            from .modules.posterior_stats import ess_unique

            # Effective sample size of the distinct posterior samples, see summary()
            samples, weights = self.posterior()
            self._print(f"ESS (distinct) : {ess_unique(samples, weights):.0f}", 1)
        self._print(f"Best distance  : {best_dist:.3f}", 1)
        if self._smc.capped:
            from .modules.smc import ANNEAL_MAX_ITERS, DISTINCT_MAX_ITERS
            from .modules.warn import warn

            beta = float(self._smc.current["beta"])
            if 1.0 - beta >= 1e-4:
                warn(
                    f"The run reached the limit of {ANNEAL_MAX_ITERS} iterations "
                    + "before the particles sampled the posterior (inverse "
                    + f"temperature {beta:.4f} < 1). The posterior samples are "
                    + "reweighted from a tempered distribution and can be strongly "
                    + "biased: call run() again to continue the run"
                )
            else:
                warn(
                    "The ESS of the distinct posterior samples "
                    + f"({self._smc.distinct_ess():.0f}) did not reach "
                    + f"n_total={n_total} after {DISTINCT_MAX_ITERS} iterations at "
                    + "the posterior: the particles are rarely moved to new points. "
                    + "The statistics rest on fewer distinct samples than requested"
                )
        if self.timed_out:
            from .modules.warn import warn

            beta = float(self._smc.current["beta"])
            if 1.0 - beta >= 1e-4:
                warn(
                    f"The run reached max_time={max_time:g} s before the particles "
                    + f"sampled the posterior (inverse temperature {beta:.4f} < 1). "
                    + "The posterior samples are reweighted from a tempered "
                    + "distribution and can be strongly biased: increase 'max_time', "
                    + "or call run() again to continue the run"
                )
            else:
                warn(
                    f"The run reached max_time={max_time:g} s before the ESS of the "
                    + f"distinct posterior samples ({self._smc.distinct_ess():.0f}) "
                    + f"reached n_total={n_total}. The statistics rest on fewer "
                    + "distinct samples than requested: call run() again to continue "
                    + "the run"
                )
        if self._smc.n_ess_jumps > 0:
            from .modules.warn import warn

            warn(
                "The likelihood is zero (synthetic clusters that could not be "
                + "generated) on most of the prior: "
                + f"{self._smc.n_ess_jumps} iteration(s) could not reach the target "
                + "ESS. The logz estimate is unreliable and parts of the posterior "
                + "may be missing"
            )
        no_overlap_frac = self._n_lnl_no_overlap / max(self._n_lnl, 1)
        if no_overlap_frac > NO_OVERLAP_WARN:
            from .modules.warn import warn

            warn(
                f"{100 * no_overlap_frac:.0f}% of the likelihood evaluations used "
                + "synthetic clusters that do not overlap the observed one: most of "
                + "the prior volume can not reproduce the cluster. Narrower priors "
                + "would make the run faster"
            )
        # Fraction of the particles left at their starting point by the MCMC move of
        # the last iteration (0 if the run ended after the initial prior draws)
        unmoved = float(self._smc.current["unmoved"])
        steps = int(self._smc.current["steps"])
        if steps >= self._smc.n_cap_steps and unmoved > UNMOVED_WARN:
            from .modules.warn import warn

            accept = float(self._smc.current["accept"])
            n_act = self._smc.n_active
            warn(
                f"The last MCMC move reached the limit of {steps} steps and left "
                + f"{round(unmoved * n_act)} of {n_act} particles ({unmoved:.1%}) "
                + f"at their starting point (mean acceptance probability {accept:.1%}). "
                + "Check 'ess_unique' in summary() for the effective sample size "
                + "of distinct points across all iterations"
            )

        # Goodness of fit of the posterior medians, see Synthetic.goodness_of_fit()
        self._D, self._D_std = self._cmd_overlap()
        if np.isfinite(self._D):
            self._print(f"CMD overlap D  : {self._D:.3f} (D_std={self._D_std:.3f})", 1)
        self._print("Sampler run completed")

    def _cmd_overlap(self) -> tuple[float, float]:
        """CMD overlap ``(D, D_std)`` of the synthetic cluster generated with the
        posterior medians (the same values as the ``median`` of :py:meth:`summary`),
        see :py:meth:`asteca.Synthetic.goodness_of_fit`

        :return: ``(D, D_std)``, or ``(nan, nan)`` (with a warning) if the ``synthcl``
            object was calibrated again after this object was created, or if
            :py:meth:`asteca.Synthetic.goodness_of_fit` can not compute them
        :rtype: tuple[float, float]
        """
        from .modules.warn import warn

        # The observed cluster and the synthetic clusters must be those of the fit
        if (
            self.synthcl._obs is not self._obs
            or self.synthcl._engine is not self._engine
        ):
            warn(
                "The 'synthcl' object was calibrated again after this Sampler was "
                + "created: the CMD overlap D of the posterior medians is not "
                + "computed (nan)"
            )
            return np.nan, np.nan

        samples, weights = self.posterior()
        median = np.percentile(
            samples, 50, axis=0, weights=weights, method="inverted_cdf"
        )
        try:
            # Use the same fixed values as _log_lkl_batch() even if the
            # Synthetic object's defaults have changed since sampler creation.
            params = self._P_default.copy()
            params[self._P_cols] = median
            D, D_std = self.synthcl.goodness_of_fit(
                dict(zip(FULL_PARAMS, map(float, params)))
            )
        except ValueError as err:
            warn(
                f"The CMD overlap D of the posterior medians is not computed (nan): {err}"
            )
            return np.nan, np.nan
        return float(D), float(D_std)

    def posterior(self, resample: bool = False) -> tuple[np.ndarray, np.ndarray]:
        """Posterior samples, after :py:meth:`run`.

        The samples of all the iterations are combined with importance weights
        (persistent sampling); those with a zero weight are discarded.

        :param resample: If ``True``, return equally weighted samples (resampled
            with replacement according to their importance weights). The resampling
            uses its own random generator, set from the ``seed``: repeated calls
            return the same samples, and a run continued afterwards is not affected
        :type resample: bool

        :return: ``(samples, weights)``, where ``samples`` has shape
            ``(N, n_params)`` with the columns in the order of the ``priors``
            dictionary (stored in the ``names`` attribute), and ``weights`` are the
            normalized importance weights (all equal to ``1/N`` if ``resample=True``)
        :rtype: tuple[np.ndarray, np.ndarray]

        :raises ValueError: If the sampler has not been run
        """
        if self._smc.warmup:
            raise ValueError("The sampler must be run first, see the 'run()' method")
        samples, weights, _ = self._smc.posterior(
            resample, np.random.default_rng(self.seed)
        )
        return samples, weights

    def summary(self) -> dict[str, Any]:  # noqa: DOC502, RUF100
        """Summarize the weighted posterior samples after :py:meth:`run`.

        Statistics use the original importance weights without resampling.
        Percentiles use the inverse weighted empirical CDF. See
        :ref:`sampler_summary` for examples and interpretation.

        :return: A dictionary with the following entries.

            - ``median``, ``mean``, ``mode``, ``std``, ``p16`` and ``p84`` each map
              fitted parameter names to the corresponding marginal statistic.
            - ``A_mean`` contains the same six statistics for the
              :ref:`mean extinction <mean_extinction>`.
            - ``ess_unique`` is the :ref:`effective sample size <sampler_stop>`
              after combining the weights of identical samples.
            - ``D`` and ``D_std`` give the :ref:`goodness_of_fit` at the posterior
              medians and its estimated scatter for a correct model. Both are
              ``nan`` if the calculation failed.
            - ``best_params`` maps fitted parameter names to the values of the
              highest-likelihood model evaluated during the run.
        :rtype: dict[str, Any]

        :raises ValueError: If the sampler has not been run.
        """
        from .modules import posterior_stats as ps
        from .modules.synthetic.precompute import DR_MEAN_FRAC

        samples, weights = self.posterior()

        stats = ps.weighted_stats(samples, weights, self.bounds)
        mode_keys = ("gap", "split", "split_lo", "split_hi", "split_depth")
        mode_stats = {k: stats.pop(k) for k in mode_keys}
        summ: dict[str, Any] = {
            stat: dict(zip(self.names, map(float, vals)))
            for stat, vals in stats.items()
        }
        ps.warn_mode_gaps(
            self.names, samples, weights, mode_stats, summ["median"], summ["mode"]
        )
        # Posterior piled up against a limit of its prior. The valid ranges of the
        # parameters (the isochrone grid for met, loga) tell which limits are checked
        edge_low, edge_high = ps.edge_fractions(samples, weights, self.bounds)
        valid_lo, valid_hi = self._engine._bounds
        valid = np.array(
            [
                [valid_lo[FULL_PARAMS.index(k)], valid_hi[FULL_PARAMS.index(k)]]
                for k in self.names
            ]
        )
        ps.warn_edges(self.names, edge_low, edge_high, self.bounds, valid)

        def par_samples(par: str) -> np.ndarray:
            """Posterior samples of a parameter, or its fixed value if not fitted"""
            if par in self.names:
                return samples[:, self.names.index(par)]
            return np.full(len(samples), self._P_default[FULL_PARAMS.index(par)])

        # Mean extinction of the stars, obtained for each sample (Av and DR are
        # anti-correlated, so combining their statistics would give a too wide
        # interval). The model of the run is used
        assert self.DR_distribution is not None
        f_mean = DR_MEAN_FRAC[self.DR_distribution]
        A_mean = par_samples("Av") + f_mean * par_samples("DR")
        A_stats = ps.weighted_stats(
            A_mean[:, None], weights, np.array([[-np.inf, np.inf]])
        )
        for k in mode_keys:
            A_stats.pop(k)
        summ["A_mean"] = {stat: float(vals[0]) for stat, vals in A_stats.items()}

        summ["ess_unique"] = ps.ess_unique(samples, weights)
        summ["D"] = self._D
        summ["D_std"] = self._D_std
        summ["best_params"] = dict(self._best_params)
        return summ

    def _posterior_models(
        self, rng: np.random.Generator, N_models: int
    ) -> list[dict[str, float]]:
        """Sets of parameters drawn from the posterior samples, used by
        :py:meth:`asteca.Synthetic.derive_properties`. The parameters that were not
        fitted keep the values used in the fit.

        :param rng: Random number generator
        :type rng: np.random.Generator
        :param N_models: Number of sets
        :type N_models: int

        :return: Values of all the parameters of each set, in random order
        :rtype: list[dict[str, float]]
        """
        samples, _ = self.posterior(resample=True)
        N = len(samples)
        P = np.tile(self._P_default, (N_models, 1))
        P[:, self._P_cols] = samples[rng.choice(N, N_models, replace=N < N_models)]
        return [dict(zip(FULL_PARAMS, p)) for p in P.tolist()]
