.. _paramfit_section:

Parameters fit
##############

**ASteCA** includes its own sampler, which estimates the fundamental parameters using a
built-in likelihood. The synthetic clusters can also be combined with a likelihood (or
distance) and a sampler of the user's choosing (see :ref:`own_lkl_sampler`).
The following tutorials show both options.

.. toctree::
   :titlesonly:

   notebooks/paramfit_sampler

This notebook uses the :py:class:`asteca.Sampler` class (see :ref:`sampler_module`),
with the likelihood built into **ASteCA** (see :ref:`sampler_lkl`). This is the
recommended option.

The next tutorial fits the same cluster with a user-defined distance in `pyABC`_
and a user-defined likelihood in `emcee`_. Both examples use the same priors and
CMD bins and report the parameter medians and standard deviations.

.. toctree::
   :titlesonly:

   notebooks/paramfit_pyabc_emcee

Finally, the notebook:

.. toctree::
   :titlesonly:

   notebooks/paramfit_gof

shows how to assess the goodness of fit of the synthetic cluster generated with the
fitted parameters via its CMD overlap with the observed cluster (see
:ref:`goodness_of_fit`).




.. _pyABC: https://pyabc.readthedocs.io/
.. _emcee: https://emcee.readthedocs.io/
