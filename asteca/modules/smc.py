"""Sequential Monte Carlo core used by :py:class:`asteca.Sampler`: adaptive
tempering with persistent sampling and Student-t preconditioned MCMC moves.

This module is adapted from pocoMC v1.2.6 (https://github.com/minaskar/pocomc),
Copyright 2022-Now Minas Karamanis (https://github.com/minaskar) and contributors,
distributed under the GNU General Public License v3 (GPL-3.0).

Only the parts of pocoMC used by ASteCA are kept: bounded priors (uniform, or
``scipy.stats`` distributions truncated to finite limits, see
:py:class:`asteca.modules.prior.Prior`) mapped to an unbounded space with a probit
transform and a diagonal affine scaling, persistent sampling (importance weights that
combine the particles of all the iterations), the choice of the next inverse
temperature by bisection on the effective sample size (ESS) with the dynamic
adjustment of the target ESS, multinomial resampling, and MCMC moves whose
proposals use a Student-t fitted to the particles in each iteration. The normalizing flow (and thus PyTorch),
i.e.: the preconditioning that gives Preconditioned Monte Carlo (PMC) its name, the
evidence estimation with the flow, the blobs, the checkpointing and the
multiprocessing pools are not included. Hence this is not PMC but the Sequential
Monte Carlo sampler that pocoMC runs with ``precondition=False``, with the four
changes below (and the same results otherwise).

Changes with respect to pocoMC's algorithm:

- MCMC proposal: pocoMC fits a Student-t to the particles (EM, ``fit_mvstud``) for
  its t-preconditioned Crank-Nicolson (t-pCN) steps, which draw the scale of each
  walker's step conditional on its position. That fit always returns ``nu = inf``
  (it tests the sign of the score of ``nu`` at ``nu = 1e300``, where it is zero), so
  all the steps are Gaussian pCN steps. Here the Student-t is fitted with
  ``nu = T_NU`` fixed (:py:func:`fit_mvt_fixed_nu`), with the standard EM M-step (the
  new location first, then the scale matrix around it; pocoMC uses the previous
  location for the scale matrix) and a convergence test on both the location and the
  scale matrix (pocoMC tests only ``nu``). At each step each walker makes,
  independently, one of two moves:

  - with probability ``1 - LOCAL_PROB``, a Gaussian pCN step reversible with respect
    to ``N(mu, s * S)`` (``mu, S``: location and scale matrix of the Student-t), with
    ``s ~ InvGamma(nu / 2, nu / 2)`` drawn independently of the walker's position.
    Over ``s`` these steps have the heavy tails of the Student-t, with no
    position-dependent scale (with pocoMC's t-pCN and ``nu = 3``, a few percent of
    the fits were much slower, with walkers stuck for many iterations);
  - with probability ``LOCAL_PROB``, a random-walk Metropolis step
    ``u' = u + LOCAL_SCALE * L z`` (``L L^T = S``, ``z`` standard normal), which
    frees the walkers stuck where the pCN steps are rejected (the pCN step size is
    often near its maximum of ``0.99``, i.e.: close to independence proposals).

  Each step is a valid Metropolis-Hastings kernel for the tempered posterior, and the
  choice between them does not depend on the state, so the move is valid; the
  fitted Student-t only changes its efficiency.
- MCMC move: as in pocoMC, all the walkers are moved until their mean log-posterior
  stops increasing, with the step size adapted along the way. Here that is
  ``beta * logl + logp + logdetj``, the log-density (up to a constant) of the
  distribution the moves sample, in the transformed space where they work
  (``logdetj`` is the log-Jacobian of the transform); pocoMC monitors ``logl + logp``
  at all inverse temperatures, i.e. in parameter space and untempered. Without
  ``beta`` the quantity is not that of the target for ``beta < 1``, and without
  ``logdetj`` the move ended too early when the posterior is close to a prior limit,
  where the Jacobian changes quickly: the walkers had not reached the target, which
  biased the means towards the interior of the prior and the log-evidence low (by
  ~0.1, see the validation below). The move does not end
  before a minimum number of steps, after which a walker with the mean acceptance rate
  of the steps so far would have stayed at its starting point with probability
  :py:data:`UNMOVED_TARGET`. With a rough likelihood the plateau is reached after a
  few steps, and without this minimum a large fraction of the walkers is never moved:
  their starting points are stored again (duplicated samples). Like the plateau rule
  and the step size adaptation, this condition depends on all the walkers through an
  average (population-adaptive SMC, see the validation below).
- Stopping rule: once the inverse temperature reaches ``1``, the run continues until
  the ESS of the importance weighted particles of all the iterations, after summing
  the weights of identical points (i.e.: of the distinct points), is at least
  ``n_total``, with at most :py:data:`DISTINCT_MAX_ITERS` iterations at ``beta=1``
  per call to :py:meth:`PersistentSMC.run`. pocoMC uses the ESS of the weights, which
  counts copies of the same point as independent samples. At most
  :py:data:`ANNEAL_MAX_ITERS` iterations with ``beta < 1`` are run per call (pocoMC
  has no limit); reaching either limit sets ``capped``. Optionally, the run also
  ends at the first iteration boundary after a maximum wall-clock time.
- Posterior: all the samples with a non-zero importance weight are returned
  (:py:meth:`PersistentSMC.posterior`). pocoMC first discards those with the smallest
  weights while keeping 99% of the ESS (:py:func:`trim_weights`): this drops 25-65% of
  the samples but only ~0.5% of the weight, all of it in the tails, so the standard
  deviations of the posterior came out 1-4% too small and the outer percentiles too
  close to the median (see the validation below). The trimming is kept inside each
  iteration, where it only selects the particles used for the Student-t fit and the
  resampling.

Changes with respect to pocoMC's code, which do not change ASteCA's results:

- :py:func:`trim_weights` (discards the samples with negligible importance weights
  in each iteration) obtains the ESS of all the candidate
  thresholds at once from the cumulative sums of the sorted weights, instead of
  computing them one at a time with a ``np.percentile()`` call over all the weights
  for each of the (up to 1000) candidates. The selected threshold is then checked
  with pocoMC's computation, so the kept samples and weights are identical. In
  pocoMC this function dominated the run time of the sampler itself (excluding the
  likelihood).
- The Student-t fit checks that its input is a 2-D array of finite values, and the
  Cholesky factor of the fitted scale matrix falls back to adding a small diagonal
  jitter (:py:func:`chol_with_jitter`) when the matrix is not numerically positive
  definite. pocoMC has neither: such inputs give an error (or invalid values)
  there.
- Prior draws with a zero likelihood (``logl = -inf``) are kept in the initial
  sample, with ``L^0 = 1`` at ``beta = 0`` (:py:func:`_tempered_logl`), and get a zero
  weight at ``beta > 0``. pocoMC replaces them with copies of the draws with finite
  likelihoods, which biases the prior sample and the evidence. If the likelihood is
  zero on most of the prior, too few draws may fall where it is not: an error is
  raised if the next inverse temperature cannot reach the target ESS and no more
  than ``n_dim`` distinct samples have a finite log-likelihood (the Student-t fit
  would be degenerate). With more of them the run continues, and the iterations
  whose bisection could not reach the target ESS are counted in ``n_ess_jumps``. In
  that case the evidence is unreliable (it rests on the few prior draws with a
  non-zero likelihood), the dynamic target ESS can grow by orders of magnitude, and
  regions of non-zero likelihood where no prior draw fell may never be found.
  ASteCA's likelihood is always finite, so this never happens in its fits.
- Guards against inputs that pocoMC does not handle (they are never triggered in
  ASteCA's fits, where :py:class:`asteca.Sampler` maps non-finite log-likelihoods to
  ``-inf``): a log-likelihood with a shape other than ``(n,)`` or with NaN or
  ``+inf`` values raises an error, the Student-t fit
  requires more points than dimensions and adds a diagonal jitter to a singular
  scale matrix inside its EM iterations, the Cholesky factorization rejects
  non-symmetric or non-finite input and non-finite output (and averages the matrix
  with its transpose, removing rounding asymmetries) and adds the jitter also to a
  matrix with a condition number above ``1 / EIG_RATIO_MIN`` (e.g.: collinear
  points), systematic resampling never selects a zero-weight sample, the step size of the pCN steps has a floor
  (:py:data:`SIGMA_MIN`) instead of pocoMC's reflection of negative values with
  ``abs()``, and the bisection of the next inverse temperature stops after
  :py:data:`BISECT_MAX_ITER` iterations (it only fails to converge if the ESS jumps
  as a function of beta, i.e. with zero likelihoods, see above). The stored
  particle history and the weights are read-only, the callback receives a copy of
  the current particles (dictionary and arrays: changing them does not change the
  sampler's state), ``n_active > n_dim``, ``n_effective >= 1`` and ``n_total >= 1``
  must be whole numbers, ``max_time`` must be ``None`` or a number ``> 0`` (a NaN
  would disable it), and the dynamic target ESS is never below ``1`` (pocoMC's
  can reach ``0``, which makes the bisection jump to ``beta=1``).

Not changed: in the inverse probit transform (:py:meth:`Reparameterize.inverse`),
``erf`` rounds to exactly ``+/-1`` beyond ~8.2 (upper side) and ~8.4 (lower side)
standard deviations of the scaled prior samples, so such points map exactly onto the
prior limits while the log-Jacobian keeps its analytic value. This is left as it is:
there the log-Jacobian is below ``-34``, so with a uniform prior the density of the
target in the transformed space is ``~e^-34`` of its value at the center, and a
proposal there is only accepted if the log-likelihood grows by ~34 within the last
few tenths of a standard deviation, which ASteCA's likelihood does not do. A point on
a prior limit is also valid (finite prior density and likelihood), and
``scipy.special.ndtr`` saturates at the same values, so it would not help.

Validation: each MCMC step is a valid Metropolis-Hastings kernel, but the moves are
adapted from averages over the walkers (the Student-t fit, the step size, the
number of steps), so a move is not a fixed kernel. Beskos et al. (2016) prove the
consistency (law of large numbers and central limit theorem, as the number of
particles grows) of adaptive SMC whose kernel parameters and tempering are set from
the particles; the number of steps set during the move is the same kind of
population adaptation, but it is not covered by their assumptions.

The unit tests (``tests/test_smc_core.py``) check the probit transform and its
log-Jacobian, that the MCMC step leaves exact tempered targets invariant (each
proposal alone, ``beta < 1``, a non-uniform prior, a peak near a prior limit), and
the persistent weights and evidence against a slow reference implementation; they
fail if the Jacobian, the prior or the tempering is dropped from, or the pCN term is
changed in, the acceptance ratio. ``helpers/bench_tnu/validate_smc.py`` runs the
sampler (default settings, ``n_total=256``, 90 seeds) on nine problems whose
posterior and evidence are known: Gaussians in 1 to 5 dimensions (correlation 0.9,
condition number 1000, peaks one standard deviation from the prior limits), a
Student-t likelihood, two separate modes, a truncated normal prior, and two stress
cases with a zero likelihood on half and on 97.5% of the prior. Each is also run
with a fixed number of MCMC steps per move, to isolate the adaptive number of steps.
The mean errors of the means, standard deviations, correlations, quantiles and mode
weights are below 0.03 posterior standard deviations (1% for the standard
deviations), and 4 of the 369 values outside the stress cases differ from zero by
more than 3 standard errors (~1 expected by chance). The log-evidence is unbiased
with the fixed number of steps, and 0.01-0.05 low with the adaptive one (a
significant difference only with all the problems combined), small next to its
seed-to-seed scatter of 0.06-0.35. Before the two changes that came out of these tests
(no trimming of the posterior, ``logdetj`` in the plateau test, see above), 24 of
the values were flagged (30 seeds): standard deviations 1-4% low, and near a prior
limit the means biased towards the interior and the log-evidence ~0.1 low. On 250
UCC clusters the two changes do not change the results beyond the sampler noise,
with the same number of likelihood calls. These are evidence, not a proof.

References:

- Karamanis et al. (2022), MNRAS, 516, 1644: "Accelerating astronomical and
  cosmological inference with preconditioned Monte Carlo"
  https://academic.oup.com/mnras/article/516/2/1644/6670808
- Karamanis et al. (2022), JOSS, 7, 79: "pocoMC: A Python package for
  accelerated Bayesian inference in astronomy and cosmology"
  https://joss.theoj.org/papers/10.21105/joss.04634
- Karamanis & Seljak (2025), Stat. Comput., 35, 144: "Persistent sampling: enhancing
  the efficiency of sequential Monte Carlo"
  https://link.springer.com/article/10.1007/s11222-025-10682-y

- Beskos et al. (2016), Ann. Appl. Probab., 26, 1111: "On the convergence of
  adaptive sequential Monte Carlo methods"
  https://doi.org/10.1214/15-AAP1113
"""

import time
from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np
from scipy import special

if TYPE_CHECKING:
    from .prior import Prior

SQRTEPS = float(np.sqrt(np.finfo(np.float64).eps))

# Target probability that a walker with the mean acceptance rate is never moved, used
# to set the minimum number of steps of the MCMC moves (see the module's docstring)
UNMOVED_TARGET = 0.05
# Maximum number of iterations at beta=1 per call to run(), while the ESS of the
# distinct points is below n_total
DISTINCT_MAX_ITERS = 40
# Maximum number of iterations with beta < 1 per call to run(). ASteCA's fits take
# ~15-25 (a sparse support of the likelihood can take ~50, see the module's docstring)
ANNEAL_MAX_ITERS = 200
# Keys of the arrays of the moved walkers
_STATE_KEYS = ("u", "x", "logdetj", "logl", "logp")
# MCMC move (see the module's docstring): degrees of freedom of the Student-t fitted to
# the particles, and maximum number of iterations and tolerance of its EM fit
T_NU = 3.0
T_FIT_MAX_ITER = 20
T_FIT_TOL = 1e-4
# Probability that a walker makes a local random-walk step instead of a pCN step, and
# the size of that step in units of the fitted Student-t scale
LOCAL_PROB = 0.25
LOCAL_SCALE = 0.2
# Smallest step size of the pCN steps (pocoMC reflects negative values with abs())
SIGMA_MIN = 1e-3
# Maximum number of bisection iterations in the choice of the next inverse temperature
BISECT_MAX_ITER = 100
# Smallest ratio of the smallest to the largest eigenvalue of an accepted scale matrix
# (condition number below 1e10): a numerically singular matrix can still have a
# Cholesky factor, but its solves fail or lose all precision
EIG_RATIO_MIN = 1e-10


class PersistentSMC:
    """Sequential Monte Carlo sampler with adaptive tempering, persistent sampling,
    and Student-t preconditioned MCMC moves (pocoMC without the normalizing flow
    preconditioning; see the module's docstring).

    :param log_like: Vectorized log-likelihood, takes an array of shape
        ``(n_particles, n_dim)`` and returns an array of shape ``(n_particles,)``
    :type log_like: Callable[[np.ndarray], np.ndarray]
    :param prior: Priors of the parameters (see :py:class:`Prior`), with finite
        limits (validated by :py:class:`asteca.Sampler`). ``log_like`` is only called
        with points inside these limits
    :type prior: Prior
    :param n_effective: Target ESS used to select the next inverse temperature
    :type n_effective: int
    :param n_active: Number of particles moved with MCMC in each iteration
    :type n_active: int
    :param rng: Random number generator. A legacy ``RandomState`` is used so that the
        stream of random numbers is the same as pocoMC's for the same seed
    :type rng: np.random.RandomState
    :param dynamic: Adjust the target ESS based on the number of unique particles
    :type dynamic: bool
    :param callback: Function called at the end of each iteration with the dictionary
        of the current particles (used to print the progress). It receives a copy of
        the dictionary and of its arrays, so it can not change the state of the
        sampler. After the
        warm-up, ``weights`` are those of the weighted particles of all the
        iterations before the resampling, not of the resampled ``x``
    :type callback: Callable[[dict], None] | None
    """

    def __init__(
        self,
        log_like: Callable[[np.ndarray], np.ndarray],
        prior: "Prior",
        n_effective: int,
        n_active: int,
        rng: np.random.RandomState,
        dynamic: bool = True,
        callback: Callable[[dict], None] | None = None,
    ) -> None:
        # Number of iterations at beta=1 before the current call to run(), and whether
        # that call ended at DISTINCT_MAX_ITERS
        self._n_b1_start = 0
        self.capped = False
        # Deadline of the current call to run() (a time.perf_counter() value, or
        # None), and whether that call ended because the deadline was reached
        self._deadline: float | None = None
        self.timed_out = False
        self.log_like = log_like
        self.rng = rng
        self.callback = callback

        # Priors, and their limits
        self.prior = prior
        self.bounds = prior.bounds
        self.low, self.high = self.bounds.T
        self.n_dim = len(self.bounds)

        self.n_active = _as_count("n_active", n_active, 1)
        self.n_effective = _as_count("n_effective", n_effective, 1)
        # The Student-t fit needs more points than dimensions
        if self.n_active <= self.n_dim:
            raise ValueError(
                f"n_active ({self.n_active}) must be larger than the number of "
                f"parameters ({self.n_dim})"
            )
        # Number of iterations whose bisection did not reach the target ESS (only
        # with zero likelihoods, see _reweight())
        self.n_ess_jumps = 0
        # Number of iterations with beta < 1 in the current call to run()
        self._n_anneal_call = 0
        # Number of MCMC steps after the logP plateau, and maximum number of steps.
        # pocoMC uses n_dim // 2, which is 0 for a single parameter: every move would
        # then end after one step, and the minimum number of steps would never apply
        self.n_steps = max(1, int(self.n_dim // 2))
        self.n_max_steps = 10 * self.n_steps
        # Hard limit on the number of steps of the moves, whose minimum number of steps
        # can exceed n_max_steps
        self.n_cap_steps = 3 * self.n_max_steps
        # Number of prior samples drawn in the warm-up
        self.n_prior = int(
            2 * max(self.n_effective // self.n_active, 1) * self.n_active
        )

        # Dynamic ESS: keep the original ratio of unique active to effective particles
        self.dynamic = dynamic
        self.dynamic_ratio = (
            unique_sample_size(np.ones(self.n_effective), k=self.n_active)
            / self.n_active
        )

        # Step size of the pCN steps
        self.proposal_scale = 2.38 / self.n_dim**0.5

        # Probit + affine reparameterization (fitted on the prior samples)
        self.scaler = Reparameterize(self.low, self.high)
        # Multivariate Student-t fitted to the particles in the unbounded space
        self.geometry = Geometry(rng)

        self.particles = Particles()
        self.current = {}
        self.t = 0
        self.calls = 0
        self.warmup = True
        self.logz: float

    # ---------------------------------------------------------------------------
    # Prior
    # ---------------------------------------------------------------------------
    def log_prior(self, x: np.ndarray) -> np.ndarray:
        """Log-density of the priors (``-inf`` outside the limits)"""
        return self.prior.logpdf(x)

    def sample_prior(self, size: int) -> np.ndarray:
        """Samples of the priors, of shape ``(size, n_dim)``"""
        return self.prior.rvs(size, self.rng)

    # ---------------------------------------------------------------------------
    # Main loop
    # ---------------------------------------------------------------------------
    def run(self, n_total: int, max_time: float | None = None) -> None:
        """Run the sampler until the inverse temperature reaches ``1`` and the
        ESS of the distinct points of the persistent (importance weighted) samples is
        at least ``n_total`` (see the module's docstring). Calling it again with a
        larger ``n_total`` continues the run.

        If ``max_time`` (seconds) is given, the run also ends at the first iteration
        boundary after that time has elapsed since the start of this call (the warm-up
        and the iteration in progress are completed), with ``timed_out`` set. Calling
        it again continues the run, with a new time budget. ``max_time=inf`` means no
        limit, as ``None``.

        At most :py:data:`ANNEAL_MAX_ITERS` iterations with ``beta < 1`` and
        :py:data:`DISTINCT_MAX_ITERS` at ``beta=1`` are run per call; reaching either
        limit ends the run with ``capped`` set.

        :raises ValueError: If ``n_total`` is not a whole number >= 1, or
            ``max_time`` is not ``None`` or a number > 0
        """
        self.n_total = _as_count("n_total", n_total, 1)
        if max_time is not None:
            if isinstance(max_time, bool) or not isinstance(
                max_time, (int, float, np.integer, np.floating)
            ):
                raise ValueError(f"max_time must be None or a number, got {max_time!r}")
            # Also rejects NaN, which would disable the time limit
            if not max_time > 0:
                raise ValueError(f"max_time must be > 0, got {max_time}")
        self._n_anneal_call = 0
        self._n_b1_start = self._n_iters_beta1()
        self.capped = False
        self.timed_out = False
        self._deadline = None if max_time is None else time.perf_counter() + max_time

        if self.warmup:
            self._warmup()

        while self._should_continue():
            self._reweight()
            self._train()
            self._resample()
            self._mutate()
            self.particles.update(self.current)
            if 1.0 - self.current["beta"] >= 1e-4:
                self._n_anneal_call += 1
            self._callback()

        _, self.logz = self.particles.compute_logw_and_logz(1.0)

    def _warmup(self) -> None:
        """Draw the initial particles from the prior, in batches of ``n_active``"""
        prior_samples = self.sample_prior(self.n_prior)
        self.scaler.fit(prior_samples)

        # The prior draws are kept as they are, including those with a zero
        # likelihood (logl = -inf): they are part of the prior sample (beta = 0), and
        # get a zero importance weight at any beta > 0. pocoMC replaces them with
        # copies of draws with finite likelihoods, which biases the prior sample
        # and the evidence
        any_finite = False
        for i in range(self.n_prior // self.n_active):
            x = prior_samples[i * self.n_active : (i + 1) * self.n_active]
            u = self.scaler.forward(x)
            logdetj = self.scaler.inverse(u)[1]
            logp = self.log_prior(x)
            logl = _check_logl(self.log_like(x), len(x))
            self.calls += self.n_active
            any_finite = any_finite or bool(np.any(np.isfinite(logl)))

            self.current = {
                "u": u,
                "x": x,
                "logl": logl,
                "logp": logp,
                "logdetj": logdetj,
                "iter": self.t,
                "calls": self.calls,
                "steps": 1,
                "efficiency": 1.0,
                "ess": self.n_effective,
                "accept": 1.0,
                "beta": 0.0,
                "logz": 0.0,
            }
            self.particles.update(self.current)
            self._callback()
            self.t += 1

        if not any_finite:
            raise ValueError("The log-likelihood is -inf at all the prior samples")
        self.warmup = False

    def _callback(self) -> None:
        """Call the callback (if any) with a copy of the current particles, so that
        it can not change the state of the sampler"""
        if self.callback is not None:
            self.callback(
                {
                    k: v.copy() if isinstance(v, np.ndarray) else v
                    for k, v in self.current.items()
                }
            )

    def _should_continue(self) -> bool:
        """True while the termination criterion is not satisfied and the deadline (if
        any) has not been reached"""
        if 1.0 - self.current["beta"] >= 1e-4:
            if self._n_anneal_call >= ANNEAL_MAX_ITERS:
                # The particles did not reach beta=1 within the limit
                self.capped = True
                return False
            cont = True
        elif self.distinct_ess() >= self.n_total:
            return False
        elif self._n_iters_beta1() - self._n_b1_start >= DISTINCT_MAX_ITERS:
            # n_total not reached after the maximum number of iterations at beta=1
            self.capped = True
            return False
        else:
            cont = True
        if (
            cont
            and self._deadline is not None
            and time.perf_counter() >= self._deadline
        ):
            self.timed_out = True
            return False
        return cont

    def _n_iters_beta1(self) -> int:
        """Number of stored iterations at inverse temperature 1"""
        beta = self.particles.get("beta")
        return int(np.sum(beta >= 1.0 - 1e-4)) if len(beta) else 0

    def distinct_ess(self) -> float:
        """ESS of the importance weights (at ``beta=1``) of the particles of all the
        iterations, after summing the weights of identical points"""
        logw, _ = self.particles.compute_logw_and_logz(1.0)
        weights = np.exp(logw - np.max(logw))
        _, inv = np.unique(
            self.particles.get("x", flat=True), axis=0, return_inverse=True
        )
        return effective_sample_size(np.bincount(inv.ravel(), weights))

    def _reweight(self) -> None:
        """Select the next inverse temperature (bisection on the ESS of the
        persistent weights), and get the weighted particles of all iterations"""
        self.t += 1
        beta_prev = float(self.particles.get("beta", index=-1))
        beta_max = 1.0
        beta_min = beta_prev

        def weights_and_ess(beta):
            logw, _ = self.particles.compute_logw_and_logz(beta)
            weights = np.exp(logw - np.max(logw))
            return weights, effective_sample_size(weights)

        _, ess_prev = weights_and_ess(beta_prev)
        _, ess_max = weights_and_ess(beta_max)

        if ess_prev <= self.n_effective:
            beta, ess_est = beta_prev, ess_prev
            logz = self.particles.get("logz", index=-1)
        elif ess_max >= self.n_effective:
            beta, ess_est = beta_max, ess_max
            _, logz = self.particles.compute_logw_and_logz(beta)
        else:
            # Capped: past ~60 iterations the midpoint no longer changes
            converged = False
            for _ in range(BISECT_MAX_ITER):
                beta = (beta_max + beta_min) * 0.5
                _, ess_est = weights_and_ess(beta)
                if (
                    np.abs(ess_est - self.n_effective) < 0.01 * self.n_effective
                    or beta == 1.0
                ):
                    converged = True
                    break
                elif ess_est < self.n_effective:
                    beta_max = beta
                else:
                    beta_min = beta
            if not converged:
                # Only possible if the ESS jumps as a function of beta: samples with
                # a zero likelihood (logl = -inf) lose their weight at any beta > 0
                self._check_n_finite()
                self.n_ess_jumps += 1
            _, logz = self.particles.compute_logw_and_logz(beta)

        logw, _ = self.particles.compute_logw_and_logz(beta)
        weights = np.exp(logw - np.max(logw))
        weights /= np.sum(weights)

        if self.dynamic:
            # Adjust the target ESS based on the expected number of unique particles
            n_unique_active = unique_sample_size(weights, k=self.n_active)
            # Never below 1: pocoMC's update can reach 0, and the bisection then
            # jumps to beta=1
            if n_unique_active < self.n_active * (0.95 * self.dynamic_ratio):
                self.n_effective = max(
                    1, int(self.n_active / n_unique_active * self.n_effective)
                )
            elif n_unique_active > self.n_active * min(1.05 * self.dynamic_ratio, 1.0):
                self.n_effective = max(
                    1, int(n_unique_active / self.n_active * self.n_effective)
                )

        idx, weights = trim_weights(np.arange(len(weights)), weights)
        weights.setflags(write=False)
        for key in ("u", "x", "logdetj", "logl", "logp"):
            self.current[key] = self.particles.get(key, flat=True)[idx]
        self.current["logz"] = logz
        self.current["beta"] = beta
        self.current["weights"] = weights
        self.current["ess"] = ess_est
        self.current["iter"] = self.t

    def _check_n_finite(self) -> None:
        """Raise an error if no more than ``n_dim`` distinct stored samples have a
        finite log-likelihood, too few to fit the Student-t proposal"""
        msk = np.isfinite(self.particles.get("logl", flat=True))
        x = self.particles.get("x", flat=True)[msk]
        n_distinct = len(np.unique(x, axis=0))
        if n_distinct <= self.n_dim:
            raise ValueError(
                f"Only {n_distinct} distinct samples have a non-zero likelihood "
                "(logl > -inf), too few to fit the proposal: increase n_effective "
                "or narrow the priors"
            )

    def _train(self) -> None:
        """Fit the Student-t distribution used by the MCMC proposals"""
        self.geometry.fit(self.current["u"], weights=self.current["weights"])

    def _resample(self) -> None:
        """Multinomial resampling of ``n_active`` particles"""
        weights = self.current["weights"]
        idx = self.rng.choice(
            np.arange(len(weights)), size=self.n_active, replace=True, p=weights
        )
        for key in ("u", "x", "logdetj", "logl", "logp"):
            self.current[key] = self.current[key][idx]

    def _mutate(self) -> None:
        """Move the particles with MCMC steps"""
        results = self._move()
        for key in ("u", "x", "logdetj", "logl", "logp"):
            self.current[key] = results[key]
        self.current["efficiency"] = results["efficiency"] / (2.38 / self.n_dim**0.5)
        self.current["steps"] = results["steps"]
        self.current["accept"] = results["accept"]
        self.calls += results["calls"]
        self.current["calls"] = self.calls
        self.proposal_scale = results["proposal_scale"]

    def _move(self) -> dict:
        """MCMC move in the unbounded space, with proposals from the Student-t
        fitted to the particles (see the module's docstring)"""
        cur = self.current
        beta = cur["beta"]
        geo = self.geometry
        kernel = (beta, geo.t_mean, geo.t_inv, geo.t_chol, geo.t_nu)
        sigma = min(self.proposal_scale, 0.99)
        # Walkers that are moved
        state = {k: cur[k].copy() for k in _STATE_KEYS}

        n_steps, sigma, accept, n_calls = self._move_adaptive(state, kernel, sigma)

        return {
            **state,
            "efficiency": sigma,
            "accept": accept,
            "steps": n_steps,
            "calls": n_calls,
            "proposal_scale": sigma,
        }

    def _move_adaptive(
        self, state: dict, kernel: tuple, sigma: float
    ) -> tuple[int, float, float, int]:
        """Adaptive MCMC move of the walkers in ``state`` (updated in place): the
        step size is adapted towards an acceptance rate of 0.234 (with a floor of
        :py:data:`SIGMA_MIN`), and the move ends once the mean log-density of the
        target in the transformed space, ``beta * logl + logp + logdetj``
        (:py:func:`_plateau_stat`), has not increased for long enough, or after
        ``n_max_steps`` steps (pocoMC), but not before the minimum number of steps of
        :py:func:`_min_steps` for the mean acceptance rate of the steps so far (up to
        ``n_cap_steps`` steps).

        :param state: Walkers (``u, x, logdetj, logl, logp`` arrays), updated in place
        :type state: dict
        :param kernel: ``(beta, mu, inv_scale, chol_scale, nu)``, see :py:meth:`_mcmc_step`
        :type kernel: tuple
        :param sigma: Initial step size
        :type sigma: float

        :return: Number of steps, final step size, mean acceptance rate of the steps
            of the move, and number of likelihood calls
        :rtype: tuple[int, float, float, int]
        """
        beta = kernel[0]
        n_dim = state["x"].shape[1]
        n_calls = 0
        alpha_means = []
        logp2_val = _plateau_stat(state, beta)
        cnt, i, plateau = 0, 0, False
        while True:
            i += 1
            alpha, calls = self._mcmc_step(state, kernel, sigma)
            n_calls += calls
            alpha_means.append(float(np.mean(alpha)))

            # Adapt the scale towards an acceptance rate of 0.234 (diminishing
            # adaptation), between SIGMA_MIN and min(2.38 / sqrt(dim), 0.99)
            sigma = np.maximum(
                np.minimum(
                    sigma + 1 / (i + 1) ** 0.75 * (np.mean(alpha) - 0.234),
                    np.minimum(2.38 / n_dim**0.5, 0.99),
                ),
                SIGMA_MIN,
            )

            # Stop once the mean log-density of the target in the transformed space
            # has not increased for long enough
            logp2_val_new = _plateau_stat(state, beta)
            if logp2_val_new > logp2_val:
                cnt = 0
                logp2_val = logp2_val_new
            else:
                cnt += 1
                if cnt >= self.n_steps * ((2.38 / n_dim**0.5) / sigma) ** 2.0:
                    plateau = True

            # Minimum number of steps for the mean acceptance rate so far
            if (plateau or i >= self.n_max_steps) and i >= _min_steps(
                float(np.mean(alpha_means)), UNMOVED_TARGET
            ):
                break
            if i >= self.n_cap_steps:
                break

        return i, float(sigma), float(np.mean(alpha_means)), n_calls

    def _mcmc_step(
        self, state: dict, kernel: tuple, sigma: float
    ) -> tuple[np.ndarray, int]:
        """One MCMC step of all the walkers in ``state`` (updated in place): each
        walker makes, independently, a local random-walk Metropolis step (probability
        :py:data:`LOCAL_PROB`) or a scale-mixture pCN step (see the module's
        docstring).

        :param state: Walkers (``u, x, logdetj, logl, logp`` arrays), updated in place
        :type state: dict
        :param kernel: Inverse temperature, and location, inverse and Cholesky factor
            of the scale matrix, and degrees of freedom of the fitted Student-t
        :type kernel: tuple
        :param sigma: Step size of the pCN steps
        :type sigma: float

        :return: Acceptance probabilities, and number of likelihood calls
        :rtype: tuple[np.ndarray, int]
        """
        beta, mu, inv_scale, chol_scale, nu = kernel
        u, x = state["u"], state["x"]
        logdetj, logl, logp = state["logdetj"], state["logl"], state["logp"]
        n_walkers, n_dim = x.shape

        diff = u - mu
        # Mahalanobis distances of the current points
        maha = np.einsum("ij,jk,ik->i", diff, inv_scale, diff)
        # Scale of each walker's pCN step, s ~ InvGamma(nu/2, nu/2), drawn
        # independently of its position
        s = 1.0 / self.rng.gamma(nu / 2, 2.0 / nu, size=n_walkers)
        z = self.rng.randn(n_walkers, n_dim) @ chol_scale.T
        # pCN proposals, reversible with respect to N(mu, s * scale)
        u_prime = mu + (1.0 - sigma**2) ** 0.5 * diff + sigma * np.sqrt(s)[:, None] * z
        # Walkers that make a local random-walk step instead (symmetric proposal)
        loc = self.rng.rand(n_walkers) < LOCAL_PROB
        u_prime[loc] = u[loc] + LOCAL_SCALE * z[loc]

        # Transform to the parameter space
        x_prime, logdetj_prime = self.scaler.inverse(u_prime)

        finite_msk = np.isfinite(logdetj_prime) & np.isfinite(x_prime).all(axis=1)
        logp_prime = np.full(n_walkers, -np.inf)
        logp_prime[finite_msk] = self.log_prior(x_prime[finite_msk])
        finite_msk &= np.isfinite(logp_prime)

        logl_prime = np.full(n_walkers, -np.inf)
        n_calls = int(np.sum(finite_msk))
        if n_calls > 0:
            logl_prime[finite_msk] = _check_logl(
                self.log_like(x_prime[finite_msk]), n_calls
            )

        # Metropolis-Hastings acceptance. pCN steps: ratio of the reference densities
        # N(mu, s * scale) at the current and proposed points; random-walk steps: none
        diff_prime = u_prime - mu
        maha_prime = np.einsum("ij,jk,ik->i", diff_prime, inv_scale, diff_prime)
        lref = (maha_prime - maha) / (2.0 * s)
        lref[loc] = 0.0
        with np.errstate(invalid="ignore", over="ignore"):
            alpha = np.minimum(
                1.0,
                np.exp(
                    ((logl_prime - logl) * beta if beta > 0 else 0.0)
                    + logp_prime
                    - logp
                    + logdetj_prime
                    - logdetj
                    + lref
                ),
            )
        alpha[np.isnan(alpha)] = 0.0

        msk = self.rng.rand(n_walkers) < alpha
        u[msk] = u_prime[msk]
        x[msk] = x_prime[msk]
        logdetj[msk] = logdetj_prime[msk]
        logl[msk] = logl_prime[msk]
        logp[msk] = logp_prime[msk]
        return alpha, n_calls

    # ---------------------------------------------------------------------------
    # Results
    # ---------------------------------------------------------------------------
    def posterior(
        self, resample: bool = False, rng: np.random.Generator | None = None
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Posterior samples from all the iterations (persistent sampling).

        :param resample: If ``True``, return equally weighted samples (multinomial
            resampling of the importance weighted samples)
        :type resample: bool
        :param rng: Random number generator used for the resampling, separate from
            the one of the run so that resampling does not change a continued run.
            Required if ``resample=True``
        :type rng: np.random.Generator | None

        :raises ValueError: If ``resample=True`` and no ``rng`` is given

        :return: ``(samples, weights, logl)``; ``weights`` are all equal to
            ``1/N`` if ``resample=True``
        :rtype: tuple[np.ndarray, np.ndarray, np.ndarray]
        """
        samples = self.particles.get("x", flat=True)
        logl = self.particles.get("logl", flat=True)
        logw, _ = self.particles.compute_logw_and_logz(1.0)
        # All the samples with a non-zero weight, without trim_weights(): the
        # samples with the smallest weights are in the tails, and discarding them
        # makes the posterior narrower (see the validation in the module docstring)
        weights = np.exp(logw)
        keep = weights > 0.0
        samples, logl, weights = samples[keep], logl[keep], weights[keep]
        weights /= np.sum(weights)

        if resample:
            if rng is None:
                raise ValueError("A random number generator is required to resample")
            idx_r = rng.choice(
                np.arange(len(weights)), size=len(samples), replace=True, p=weights
            )
            N = len(samples)
            return samples[idx_r], np.full(N, 1.0 / N), logl[idx_r]

        return samples, weights, logl


class Particles:
    """Store the particles of all the iterations (persistent sampling)"""

    keys = (
        "u",
        "x",
        "logdetj",
        "logl",
        "logp",
        "iter",
        "logz",
        "calls",
        "steps",
        "efficiency",
        "ess",
        "accept",
        "beta",
    )

    def __init__(self) -> None:
        self.past = {k: [] for k in self.keys}

    def update(self, data: dict) -> None:
        """Store the values of ``data``. The arrays are stored without a copy and
        made read-only, so the history cannot be changed through them (e.g.: by the
        callback)"""
        for key in self.keys:
            if key in data:
                if isinstance(data[key], np.ndarray):
                    data[key].setflags(write=False)
                self.past[key].append(data[key])

    def get(self, key: str, index: int | None = None, flat: bool = False):
        if index is not None:
            return self.past[key][index]
        if flat:
            return np.concatenate(self.past[key])
        return np.asarray(self.past[key])

    def compute_logw_and_logz(
        self, beta_final: float = 1.0
    ) -> tuple[np.ndarray, float]:
        """Normalized log importance weights of all the particles at the inverse
        temperature ``beta_final``, and the log-evidence estimate.

        The particles of iteration ``i`` are treated as samples of the mixture of all
        the tempered posteriors ``L^beta_i * prior / Z_i`` (persistent sampling).
        ``L^0 = 1`` also where ``L = 0`` (see :py:func:`_tempered_logl`).
        """
        logz = self.get("logz")
        logl = self.get("logl")
        beta = self.get("beta")

        A = _tempered_logl(logl, beta_final)
        # _tempered_logl(logl[None], beta[:, None, None]), with the beta == 0
        # iterations zeroed by rows (faster than a masked pass over the whole array)
        with np.errstate(invalid="ignore"):
            b = logl[None, :, :] * beta[:, None, None]
        b[beta == 0] = 0.0
        b -= logz[:, None, None]
        B = np.logaddexp.reduce(b, axis=0) - np.log(len(beta))
        logw = np.concatenate(A - B)
        logz_new = np.logaddexp.reduce(logw) - np.log(len(logw))
        logw -= np.logaddexp.reduce(logw)
        return logw, float(logz_new)


class Reparameterize:
    """Map the bounded parameters to an unbounded space (probit transform),
    followed by a diagonal affine scaling learned from the prior samples"""

    def __init__(self, low: np.ndarray, high: np.ndarray) -> None:
        self.low = low
        self.high = high
        self.width = high - low
        self.mu: np.ndarray
        self.sigma: np.ndarray

    def fit(self, x: np.ndarray) -> None:
        u = self._forward(x)
        self.mu = np.mean(u, axis=0)
        self.sigma = np.std(u, axis=0)

    def forward(self, x: np.ndarray) -> np.ndarray:
        return (self._forward(x) - self.mu) / self.sigma

    def inverse(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the parameters and the log-determinant of the Jacobian"""
        v = self.mu + self.sigma * u
        log_det_J = np.sum(np.log(self.sigma)) * np.ones(len(u))
        p = (special.erf(v / np.sqrt(2.0)) + 1.0) / 2.0
        x = p * self.width + self.low
        J = np.log(self.width) + (-(v**2.0) / 2.0) - np.log(np.sqrt(2.0 * np.pi))
        return x, log_det_J + np.sum(J, axis=1)

    def _forward(self, x: np.ndarray) -> np.ndarray:
        if np.any(x < self.low) or np.any(x > self.high):
            raise ValueError("Input outside of the prior limits")
        p = np.clip((x - self.low) / self.width, 1e-13, 1.0 - 1e-13)
        return np.sqrt(2.0) * special.erfinv(2.0 * p - 1.0)


class Geometry:
    """Multivariate Student-t with ``T_NU`` degrees of freedom fitted to the
    (resampled) weighted particles: location ``t_mean``, scale matrix ``t_scale``
    (the covariance is ``nu / (nu - 2)`` times the scale matrix), its inverse
    ``t_inv`` and its Cholesky factor ``t_chol``."""

    def __init__(self, rng: np.random.RandomState) -> None:
        self.rng = rng
        self.t_mean: np.ndarray
        self.t_scale: np.ndarray
        self.t_inv: np.ndarray
        self.t_chol: np.ndarray
        self.t_nu: float

    def fit(self, theta: np.ndarray, weights: np.ndarray) -> None:
        idx = systematic_resample(len(theta), weights, self.rng)
        self.t_mean, scale = fit_mvt_fixed_nu(
            theta[idx], T_NU, T_FIT_MAX_ITER, T_FIT_TOL
        )
        self.t_scale, self.t_chol = chol_with_jitter(scale)
        self.t_inv = np.linalg.inv(self.t_scale)
        self.t_nu = T_NU


def fit_mvt_fixed_nu(
    data: np.ndarray, nu: float, max_iter: int, tol: float
) -> tuple[np.ndarray, np.ndarray]:
    """EM fit of the location and scale matrix of a multivariate Student-t with
    ``nu`` degrees of freedom.

    The fit starts from the median and the sample covariance (with a small diagonal
    inflation) and stops after ``max_iter`` iterations, or once the relative change
    of the scale matrix (Frobenius norm) and the change of the location (in units of
    the scale matrix) are both below ``tol``.

    :param data: Points, shape ``(n, dim)``
    :type data: np.ndarray
    :param nu: Degrees of freedom (fixed)
    :type nu: float
    :param max_iter: Maximum number of EM iterations
    :type max_iter: int
    :param tol: Convergence tolerance
    :type tol: float

    A scale matrix that is singular or has a condition number above
    ``1 / EIG_RATIO_MIN`` (e.g.: collinear points) gets a small diagonal jitter
    (:py:func:`chol_with_jitter`) before it is used in a solve, instead of raising an
    error.

    :raises ValueError: If ``data`` is not a 2-D array of finite values with more
        points than dimensions, or all its points are identical

    :return: Location, and scale matrix
    :rtype: tuple[np.ndarray, np.ndarray]
    """
    data = np.asarray(data, dtype=float)
    if data.ndim != 2:
        raise ValueError(f"data must be a 2-D array (n, dim), got shape {data.shape}")
    if not np.all(np.isfinite(data)):
        raise ValueError("data contains non-finite values")
    n, dim = data.shape
    if n <= dim:
        raise ValueError(
            f"data must have more points than dimensions, got {n} <= {dim}"
        )
    if np.all(data == data[0]):
        raise ValueError("all the points in data are identical")

    mu = np.median(data, 0)
    S = np.cov(data.T) * (n - 1) / n + np.diag(np.var(data, 0)) / n
    S = chol_with_jitter(S)[0]
    for _ in range(max_iter):
        # E-step: weights of the points from the current location and scale
        diff = data - mu
        delta = np.sum(diff * np.linalg.solve(S, diff.T).T, 1)
        w = (nu + dim) / (nu + delta)
        # M-step: new location, then the scale matrix around it
        mu_new = (w @ data) / np.sum(w)
        diff = data - mu_new
        S_new = (w[:, None] * diff).T @ diff / n
        # Same result as chol_with_jitter(S_new)[0], without its input checks (the
        # data are finite and the product is symmetric up to rounding) unless the
        # matrix is not well-conditioned. Symmetrizing a symmetric matrix is exact
        S_new = 0.5 * (S_new + S_new.T)
        if not _well_conditioned(S_new):
            S_new = chol_with_jitter(S_new)[0]

        d_mu = mu_new - mu
        d_mu = np.sqrt(d_mu @ np.linalg.solve(S_new, d_mu))
        d_S = np.linalg.norm(S_new - S) / np.linalg.norm(S)
        mu, S = mu_new, S_new
        if d_mu < tol and d_S < tol:
            break
    return mu, S


def chol_with_jitter(
    matrix: np.ndarray, n_tries: int = 5
) -> tuple[np.ndarray, np.ndarray]:
    """Cholesky factor of a symmetric matrix, after averaging it with its transpose
    (so the returned matrix, its inverse and its factor describe the same matrix,
    not only its lower triangle). If the factorization fails, or the matrix has a
    condition number above ``1 / EIG_RATIO_MIN`` (a numerically singular matrix can
    still have a Cholesky factor), a diagonal jitter is added, starting at
    ``1e-10 * trace / dim`` and growing by a factor of 10 at each of up to
    ``n_tries`` tries.

    :param matrix: Symmetric matrix
    :type matrix: np.ndarray
    :param n_tries: Maximum number of jittered tries
    :type n_tries: int

    :raises ValueError: If ``matrix`` is not a square, symmetric (to a relative
        tolerance of ``1e-8``) 2-D array of finite values, or its factor is not
        finite
    :raises np.linalg.LinAlgError: If the matrix is not positive definite (or not
        well-conditioned) and has a zero trace, or after the last try

    :return: The symmetrized matrix that was factorized (with the jitter, if any),
        and its lower Cholesky factor
    :rtype: tuple[np.ndarray, np.ndarray]
    """
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"matrix must be square, got shape {matrix.shape}")
    if not np.all(np.isfinite(matrix)):
        raise ValueError("matrix contains non-finite values")
    # Only the lower triangle is factorized. Fitted scale matrices are symmetric to
    # within ~1e-16 (rounding), well below this tolerance
    if np.max(np.abs(matrix - matrix.T)) > 1e-8 * np.max(np.abs(matrix)):
        raise ValueError("matrix is not symmetric")
    matrix = 0.5 * (matrix + matrix.T)

    def factor(m):
        chol = np.linalg.cholesky(m)
        if not np.all(np.isfinite(chol)):
            raise ValueError("Cholesky factor contains non-finite values")
        # A numerically singular matrix can have a Cholesky factor
        if not _well_conditioned(m):
            raise np.linalg.LinAlgError("Ill-conditioned matrix")
        return m, chol

    try:
        return factor(matrix)
    except np.linalg.LinAlgError:
        pass
    dim = len(matrix)
    scale = abs(float(np.trace(matrix))) / dim
    if not scale > 0.0:
        raise np.linalg.LinAlgError("Zero trace: no scale for the jitter")
    jitter = 1e-10 * scale
    for _ in range(n_tries):
        try:
            return factor(matrix + jitter * np.eye(dim))
        except np.linalg.LinAlgError:
            jitter *= 10.0
    raise np.linalg.LinAlgError(
        f"Scale matrix not positive definite after {n_tries} jittered tries"
    )


def _well_conditioned(matrix: np.ndarray) -> bool:
    """True if the symmetric ``matrix`` is positive definite with a condition
    number below ``1 / EIG_RATIO_MIN`` (its smallest eigenvalue is larger than
    ``EIG_RATIO_MIN`` times the largest)"""
    eig = np.linalg.eigvalsh(matrix)
    return bool(eig[0] > EIG_RATIO_MIN * eig[-1])


def _as_count(name: str, value, minimum: int) -> int:
    """Return ``value`` as an ``int`` after checking that it is a whole number (an
    integer, or a float with no fractional part; not a bool) of at least ``minimum``

    :raises ValueError: If it is not
    """
    is_number = not isinstance(value, (bool, np.bool_)) and isinstance(
        value, (int, float, np.integer, np.floating)
    )
    if not (is_number and np.isfinite(value) and float(value).is_integer()):
        raise ValueError(f"{name} must be a whole number, got {value!r}")
    if int(value) < minimum:
        raise ValueError(f"{name} must be >= {minimum}, got {value!r}")
    return int(value)


def _check_logl(logl: np.ndarray, n: int) -> np.ndarray:
    """Return ``logl`` as a float array after checking that it has shape ``(n,)``
    and no NaN or ``+inf`` values (``-inf``, a zero likelihood, is allowed)

    :raises ValueError: If ``logl`` does not have shape ``(n,)`` or has NaN or
        ``+inf`` values
    """
    logl = np.asarray(logl, dtype=float)
    if logl.shape != (n,):
        raise ValueError(
            f"The log-likelihood must return shape ({n},), got {logl.shape}"
        )
    if np.any(np.isnan(logl) | np.isposinf(logl)):
        raise ValueError("The log-likelihood returned NaN or +inf values")
    return logl


def _tempered_logl(logl: np.ndarray, beta) -> np.ndarray:
    """``beta * logl``, equal to ``0`` where ``beta == 0`` also for ``logl = -inf``
    (``L^0 = 1`` for a zero likelihood; ``0 * -inf`` would give NaN)"""
    # Scalar beta (every call but the weights of compute_logw_and_logz): no mask
    if np.ndim(beta) == 0:
        if beta == 0:
            return np.zeros_like(logl, dtype=float)
        return logl * beta
    with np.errstate(invalid="ignore"):
        out = logl * beta
    np.copyto(out, 0.0, where=np.equal(beta, 0))
    return out


def _plateau_stat(state: dict, beta: float) -> float:
    """Mean over the walkers of the log-density (up to a constant) of the tempered
    target in the transformed space, ``beta * logl + logp + logdetj``, which the
    plateau test of :py:meth:`PersistentSMC._move_adaptive` monitors"""
    return float(
        np.mean(_tempered_logl(state["logl"], beta) + state["logp"] + state["logdetj"])
    )


def _min_steps(accept: float, target: float) -> int:
    """Number of steps after which a walker with acceptance probability ``accept``
    per step has stayed at its starting point with probability ``target``:
    ``ceil(log(target) / log(1 - accept))``, with ``accept`` clipped to
    ``[0.001, 0.999]``"""
    a = min(max(accept, 1e-3), 0.999)
    return int(np.ceil(np.log(target) / np.log(1.0 - a)))


def trim_weights(
    samples: np.ndarray, weights: np.ndarray, ess: float = 0.99, bins: int = 1000
) -> tuple[np.ndarray, np.ndarray]:
    """Discard the samples with the smallest weights while keeping a fraction
    ``ess`` of the ESS. Returns the kept samples and their normalized weights.

    The threshold is the largest of the ``bins`` percentiles of the weights (from the
    99th down to the 0th) whose kept samples (``weights >= threshold``) retain the
    fraction ``ess`` of the ESS, as in pocoMC. pocoMC tests the percentiles one at a
    time, each with its own ``np.percentile()`` call over all the weights, which
    dominated the run time of the sampler. Here the ESS of all the candidates is
    obtained at once from the cumulative sums of the sorted weights, and the
    selected percentile is then checked with pocoMC's exact computation, so that the
    result is identical. Since the samples are added from the largest weight down,
    and each added weight is not larger than the mean (weighted by the weights) of
    those already kept, the ESS can only grow as the threshold decreases: the first
    percentile (from the top) that passes the test is the boundary.
    """
    weights = weights / np.sum(weights)
    ess_total = 1.0 / np.sum(weights**2.0)
    percentiles = np.linspace(0, 99, bins)

    def trimmed(i: int) -> tuple[np.ndarray, np.ndarray, bool]:
        """pocoMC's computation for the i-th percentile"""
        threshold = np.percentile(weights, percentiles[i])
        mask = weights >= threshold
        weights_trimmed = weights[mask]
        weights_trimmed /= np.sum(weights_trimmed)
        ess_trimmed = 1.0 / np.sum(weights_trimmed**2.0)
        return mask, weights_trimmed, bool(ess_trimmed / ess_total >= ess)

    # ESS ratio of every candidate threshold, from the cumulative sums of the weights
    # sorted in decreasing order
    w_asc = np.sort(weights)
    w_desc = w_asc[::-1]
    c1 = np.cumsum(w_desc)
    c2 = np.cumsum(w_desc**2.0)
    # Number of weights >= each threshold (always >= 1)
    n_kept = len(weights) - np.searchsorted(
        w_asc, np.percentile(weights, percentiles), side="left"
    )
    ratio = (c1[n_kept - 1] ** 2 / c2[n_kept - 1]) / ess_total
    # Largest percentile that keeps the required ESS (the 0th keeps all the samples)
    passing = np.flatnonzero(ratio >= ess)
    i = int(passing[-1]) if passing.size else 0

    # Check with the exact computation, moving down (or up) if the cumulative sums
    # put the boundary one percentile off due to rounding
    mask, weights_trimmed, ok = trimmed(i)
    while not ok and i > 0:
        i -= 1
        mask, weights_trimmed, ok = trimmed(i)
    while i < bins - 1:
        mask_up, weights_up, ok_up = trimmed(i + 1)
        if not ok_up:
            break
        i, mask, weights_trimmed = i + 1, mask_up, weights_up

    return samples[mask], weights_trimmed


def effective_sample_size(weights: np.ndarray) -> float:
    """Kish effective sample size of (unnormalized) weights, ``sum(w)**2 /
    sum(w**2)``"""
    weights = weights / np.sum(weights)
    return float(1.0 / np.sum(weights**2.0))


def unique_sample_size(weights: np.ndarray, k: int | None = None) -> float:
    """Expected number of unique samples when ``k`` samples are drawn"""
    if k is None:
        k = len(weights)
    weights = weights / np.sum(weights)
    return float(np.sum(1.0 - (1.0 - weights) ** k))


def systematic_resample(
    size: int, weights: np.ndarray, rng: np.random.RandomState
) -> np.ndarray:
    """Indexes of a systematic resampling of ``size`` samples"""
    if abs(np.sum(weights) - 1.0) > SQRTEPS:
        weights = np.asarray(weights) / np.sum(weights)
    positions = (rng.random_sample() + np.arange(size)) / size
    cumulative_sum = np.cumsum(weights)
    # Sample i covers [cumsum[i-1], cumsum[i]): a position equal to a cumulative sum
    # goes to the next sample, so a zero-weight sample is never selected
    idx = np.searchsorted(cumulative_sum, positions, side="right")
    return np.minimum(idx, len(weights) - 1)
