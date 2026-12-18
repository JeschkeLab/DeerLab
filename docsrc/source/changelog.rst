.. _changelog:

.. |feature| image:: https://img.shields.io/badge/Feature-28A744
    :alt: feature
.. |efficiency| image:: https://img.shields.io/badge/Efficiency-15A2B8
    :alt: efficiency
.. |enhancement| image:: https://img.shields.io/badge/Enhancement-5356E1
    :alt: enhancement
.. |fix| image:: https://img.shields.io/badge/Fix-DC3545
    :alt: fix
.. |api| image:: https://img.shields.io/badge/Api-C79502
    :alt: api


--------------
Release Notes
--------------

.. rubric:: Legend

- |feature| : Features something new which could not be done before
- |efficiency| : A change which improves the performance or memory usage.
- |enhancement| : An improvement to a previously existing feature.
- |fix| : Something which was not working as expected or leading to errors has been fixed.
- |api| : This will require changes in your scripts or code.


Unreleased
------------------------------------------
- |api| : Removed Python 3.9 support. DeerLab now requires Python 3.10 to 3.14.
- |api| : DeerLab now requires ``joblib>=1.5``. Older versions fail to start parallel workers on Python 3.14.
- |efficiency| : ``fit``, ``snlls``, ``bootstrap_analysis`` and ``profile_analysis`` now limit the number of BLAS threads (1 by default) while they run. With the OpenBLAS library that ships with the pip versions of NumPy and SciPy (e.g. on Windows), typical fits ran 2-4 times slower with OpenBLAS' default of one thread per core. The new ``set_num_threads`` sets the limit, or disables it with ``set_num_threads(None)``, also for parallel bootstrap and profile workers. The limit never raises the thread count, so a lower count set with ``OMP_NUM_THREADS`` or a similar environment variable is kept. Adds ``threadpoolctl>=3.8`` as a dependency.
- |efficiency| |api| : The default solver for non-negative linear parameters (e.g. distance distributions) is now ``nnlsSolver='scipy'`` (new function ``scipynnls``), the Lawson–Hanson solver of ``scipy.optimize.nnls`` applied to the Cholesky factor of the normal equations. It is an exact active-set solver: its distributions match the exact solution to about 1e-8, where the previous default ``'cvx'`` (``cvxopt``'s interior-point solver) deviated by up to 1e-2. Fits can therefore change slightly. Pass ``nnlsSolver='cvx'`` for the previous behaviour. A second new solver, ``nnlsSolver='daqp'`` (new function ``daqpnnls``), uses the dual active-set solver of the optional ``daqp`` package (``pip install daqp``) and is the fastest of the available solvers. Unknown ``nnlsSolver`` names now raise a ``ValueError``.
- |api| : ``cvxopt`` and ``quadprog`` are no longer installed with DeerLab. With the new default solver, DeerLab needs no solver package beyond SciPy. The optional solvers are installed as groups: ``pip install "deerlab[all-solvers]"`` (recommended) installs ``quadprog``, ``cvxopt`` and ``daqp``, and ``deerlab[qp]``, ``deerlab[cvxopt]`` and ``deerlab[daqp]`` install one each. ``nnlsSolver='qp'`` and ``nnlsSolver='cvx'`` require their package. See the installation guide.
- |efficiency| : ``fit`` now skips the uncertainty quantification of the bootstrap samples, whose results it does not use.
- |efficiency| : ``fit`` now optimizes the non-linear parameters with the exact variable-projection Jacobian (Golub and Pereyra), computed from the model alone, instead of finite differences of the residuals, each of which solved the linear problem. This takes 2-8 times fewer residual evaluations and makes such fits 1.1-1.3 times faster in the benchmarks (with the same NNLS solver), with results equal within numerical precision of the optimization. Parametric models use it too, as their amplitudes are kept above the amplitude floor (below), with results equal within the tolerance of the optimization. Their fits are only slightly faster (by 0-10% in tests), as their few linear parameters are cheap to solve for. Parametric models whose amplitudes can reach zero (with regularization), fits with penalties and ``snlls`` keep the finite differences: a component with zero amplitude has a zero exact Jacobian for its shape parameters and could not be switched back on.
- |efficiency| : ``profile_analysis`` now skips the uncertainty quantification of the fits along the profiles, and starts each of these fits from the solution at the neighbouring grid point. Profiles are computed in two chains per parameter, walking up and down from the fitted value, which run in parallel with ``cores>1``. Profiling is 1.4 times faster in the benchmarks with the same NNLS solver, and 2 times faster with the new default solver on Windows.
- |api| : ``profile_analysis`` starts the fit at each grid point from the solution at the neighbouring grid point, instead of from the fitted values. Profiles of parametric models are unchanged; profiles of non-parametric models can change slightly where the objective function is not smooth (by up to a few percent, at points far outside the confidence intervals in tests). The profiles no longer depend on the number of cores. ``profile_analysis`` also no longer freezes and unfreezes the parameters of the input model, and no longer runs a bootstrap analysis at each grid point when ``bootstrap`` is passed.
- |api| : With ``reg='auto'``, ``fit`` now decides whether to regularize non-parametric models once, from the condition number at the start values, and keeps that decision for the penalty-weight search, the bootstrap samples and the profile points of ``profile_analysis``. Previously each bootstrap sample and profile point re-evaluated it at its own start values (the fitted values). For dipolar models the condition number is far above the threshold, so the results do not change.
- |fix| : ``fit(..., uq=False)`` no longer raises an error. It skips the uncertainty quantification and returns void uncertainties.
- |fix| : ``snlls`` and ``fit`` now return the linear parameters at the returned non-linear parameters, instead of those at the last evaluation of the optimizer (which differed by about 1e-6 relative). With ``multistart``, the final evaluation now uses the regularization parameter of the best start instead of that of the last one.
- |efficiency| : The selection of the regularization parameter (``selregparam``, and ``fit`` and ``snlls`` with regularization) no longer forms the N×N influence (hat) matrix of the N data points at each evaluation. The selection criteria are computed from matrices of the size of the number of linear parameters instead, with identical results up to rounding. This makes regularized fits up to a third faster with OpenBLAS (e.g. on Windows), and fits of long traces (N = 2000) about 3 times faster.
- |efficiency| : ``snlls`` and ``fit`` solve non-negative linear problems with one or two parameters (e.g. the scale and amplitudes of parametric distributions such as ``dd_gauss`` or ``dd_gauss2``) in closed form instead of calling the NNLS solver. Such fits are about 1.5 times faster. The result is exact, so it can differ from before within the tolerance of the NNLS solver. Linear parameters with lower bounds other than zero and no upper bounds (e.g. the amplitude lower bound below) are now solved by the NNLS solvers too, shifted by their lower bounds, instead of by bounded-variable least squares.
- |api| : Packaging moved from ``setup.py`` to ``pyproject.toml``. ``python setup.py install`` and ``python setup.py develop`` no longer work; use ``python -m pip install .`` or ``python -m pip install -e .`` instead.
- |api| : ``pytest`` and ``setuptools`` are no longer installed as runtime dependencies. Install the test tools with ``python -m pip install -e . --group test`` and the documentation tools with ``python -m pip install -e . --group docs`` (requires pip 25.1 or newer).
- |enhancement| : Removed the undeclared dependency on ``pyparsing`` for formatting tables.
- |fix| : With ``reg='auto'``, ``fit`` no longer regularizes models with only scalar linear parameters, such as the amplitudes of parametric multi-component distributions (e.g. ``dd_gauss2``, ``dd_gauss3``), unless ``regop`` or a value of ``regparam`` is given. Regularization was switched on because the condition number of the amplitudes' design matrix, evaluated at the start values, exceeded 10. For two amplitudes it had no effect on the fit but ran a regularization-parameter search at every iteration (such fits are now about twice as fast, with identical results). For three or more amplitudes it penalized the second difference of the amplitudes, which has no physical meaning, with an arbitrary regularization parameter. Fits with three or more components can therefore change: some recover the distribution better, but others can now converge to a worse local minimum, e.g. with one component moved outside the distance range. Use ``multistart`` (or ``reg=True`` for the previous behaviour) if a fit converges poorly (`#534 <https://github.com/JeschkeLab/DeerLab/issues/534>`_).
- |enhancement| : ``dipolarmodel`` now bounds the location parameters of a parametric distance distribution (``mean``, ``center``, ``location`` and ``mode`` of the built-in models) to the range of ``r``, instead of 1-20 nm. Tighter bounds set on the distribution model are kept. A component centered outside ``r`` contributes little or nothing to the signal, so the fit could not bring it back. Together with the amplitude lower bound below, 30 instead of 7 of 32 noise realizations of simulated three-Gaussian data now recover the distribution, and 30 instead of 16 for two Gaussians in a signal with two dipolar pathways. ``r`` should cover the whole distribution, so extend it if a component lies near its ends; a start value set outside the new bounds now raises an error (`#541 <https://github.com/JeschkeLab/DeerLab/issues/541>`_, `#542 <https://github.com/JeschkeLab/DeerLab/issues/542>`_).
- |enhancement| : In fits without regularization, ``fit`` now keeps every non-negative amplitude above 5% of the total amplitude, estimated from the start values (e.g. the amplitudes of ``dd_gauss2`` and ``dd_gauss3``). Before, a component whose amplitude reached zero during the fit could not be switched back on, because the fit no longer depended on its mean and width: the fit then stopped with fewer components than the model has. See the entry above for how many more fits recover the distribution. A warning is issued if an amplitude ends at this lower bound. Fits of models with more components than the data support can change, since the extra components can no longer vanish (`#542 <https://github.com/JeschkeLab/DeerLab/issues/542>`_).
- |fix| : The goodness-of-fit statistic ``R2`` is ``nan`` for a constant fit (e.g. all amplitudes zero), instead of raising a divide-by-zero warning.
- |fix| : ``snlls`` no longer regularizes the linear problem when the regularization operator has no rows (e.g. the default operator for fewer than three linear parameters) (`#534 <https://github.com/JeschkeLab/DeerLab/issues/534>`_).
- |fix| : A singular or numerically singular linear problem (e.g. with a zero column of the design matrix) no longer makes the selection of the regularization parameter fail with ``LinAlgError: Singular matrix`` or give a spurious result, and no longer makes an unconstrained linear fit fail. The pseudoinverse (least-squares solution) is used instead (`#534 <https://github.com/JeschkeLab/DeerLab/issues/534>`_).
- |api| : Removed the ``upgrade_mkl.py`` script for installing MKL-linked NumPy, SciPy and CVXOPT on Windows. It relied on the Gohlke repository of Windows binaries, which is no longer maintained.
- |fix| : ``fit`` no longer appends parameters (e.g. ``scale``) to the signature of the input model on every call.
- |fix| : Setting a scalar attribute on a vector parameter (e.g. ``model.P.set(lb=0)``) no longer makes ``fit`` fail, and ``getmetadata`` no longer fails on models with vector parameters such as non-parametric dipolar models.
- |fix| : ``link`` no longer links the wrong parameter when two parameters have identical attributes.
- |fix| : ``Model.rename_parameter`` now updates the parameter's ``name``, the model signature and the background model of a dipolar model, and raises an error instead of overwriting an existing parameter in either model.
- |fix| : ``link`` now raises an error instead of overwriting an existing parameter with the new name, and raises a ``KeyError`` (instead of an ``AttributeError``) for a parameter the model does not have.
- |fix| : ``link`` no longer drops the linked parameter from the model signature when its new name is one of the linked parameters (e.g. ``link(model, a=['a','b'])``).
- |fix| : ``link`` now works on dipolar models for parameters that are not part of the background model (e.g. linking the widths of a two-Gaussian distance distribution). Linked background parameters are linked in the background model too.
- |fix| : Removed a debug printout when calling a model with an unknown keyword argument.
- |fix| : ``relate`` now removes the related parameter from the model signature, instead of the parameters its function takes. Before, the signature listed the wrong parameters, and ``merge(..., addweights=True)`` failed on related models.
- |fix| : ``merge`` and ``lincombine`` now keep the normalization of each linear parameter. Before, it could be assigned to another linear parameter of the same model, depending on their names, and it was dropped with ``addweights=True``.
- |fix| : ``fit`` now assigns each parameter its own bounds in the uncertainty estimates of models with normalized linear parameters. Before, fitting a model whose last linear parameter was a normalized scalar failed, and bootstrapped confidence intervals could be clipped by the bounds of another parameter. The uncertainty of a normalized parameter now uses its bounds divided by the normalization factor, so its confidence intervals are no longer clipped by the bounds of the unnormalized parameter.
- |api| : Model parameters are now always ordered with the non-linear parameters first, then the linear ones, each in the order they were added. This only changes models where ``addnonlinear`` is called after ``addlinear``: their positional call order, ``signature`` and ``getmetadata`` now list the added non-linear parameter before the linear ones.
- |api| : ``Model.signature``, ``Nparam``, ``Nnonlin`` and ``Nlin`` are now read-only and always computed from the model's parameters. Model parameters can no longer be replaced by assignment (e.g. ``model.mean = 3``); use ``model.mean.set(...)``.
- |api| : ``Parameter.linear`` is now a single boolean, also for vector parameters, and cannot be changed. The ``par0``, ``lb``, ``ub``, ``frozen`` and ``value`` attributes of vector parameters are always arrays with one element per vector element; assigning an array of another length raises an error. The ``Parameter`` constructor takes a ``size`` argument instead of ``parent`` and ``idx``.
- |api| : Replaced ``Model.from_dict``, which always failed, with ``Model.set_parameters_from_dict``, which applies saved parameter settings to a model. ``Model.to_dict`` now also stores the frozen values and parameter descriptions. ``json_loads`` and ``load`` raise an explanatory error for models, because the model function cannot be restored from a file.
- |api| : Deprecated the internal ``Parameter.idx``, ``Model.nonlinmodel``, ``Model._parameter_list``, ``Model._constantsInfo``, ``Model._getvector``, ``Model._getfitvector``, ``Model._vecsort``, ``Model._split_linear`` and ``Model._merge_linear``. They still work but issue a ``DeprecationWarning``, and will be removed in a future release.
- |fix| : ``link`` no longer gives wrong model responses when the first of the linked parameters comes after another one in the model (e.g. ``link(dd_gauss2, mean=['mean2','mean1'])``). It now raises an error when linking linear and non-linear parameters, or parameters of different sizes.
- |fix| : ``dipolarpenalty`` now passes the parameters of parametric distance distributions to the distribution model in the right order. Before, they were passed in alphabetical order.
- |fix| : ``fit`` now applies each of several penalties. Before, all penalty terms were computed by the last penalty.
- |fix| : ``fit`` now accepts constants of different lengths (e.g. the distance axes of a merged model with datasets of different lengths).
- |fix| : ``relate`` now also relates the background parameters of a dipolar model in its background model. Before, fitting a dipolar model with a related background parameter (e.g. ``lam2``) failed.
- |fix| : ``dipolarmodel`` and ``dipolarbackgroundmodel`` now accept background models whose modulation depth ``lam`` is not their last parameter. Before, the background parameters were passed in the wrong order or the model failed.
- |feature| : Linked and related parameters are now recorded. ``Parameter.linked`` lists the parameters linked into a parameter (e.g. ``link(dd_gauss2, std=['std1','std2']).std.linked`` is ``('std1','std2')``), ``Model.relations`` gives the function and arguments of each related parameter, and ``Model.original_values`` computes the values of all the original parameters from the values of the model parameters. Printing a model lists its linked and related parameters. The names of the original parameters stay reserved: no parameter can be added, renamed or linked under them, except a linked parameter taking one of its own original names.
- |efficiency| : Calling a merged model now evaluates each of its submodels once instead of twice (e.g. in ``FitResult.evaluate`` and ``FitResult.propagate``).
- |fix| : A copy of a dipolar model now has its own background model. Before, renaming a parameter in the copy also renamed it in the background model of the original.
- |api| : Assigning a model to the background model of a dipolar model (``Vmodel.Bmodel = ...``) replaces it, and later renames and links apply to the new one. Assigning ``None`` removes it, after which ``fit`` no longer computes ``bg``. Other values raise a ``TypeError``.
- |efficiency| : Moment-based uncertainties are propagated as covariance factors of rank at most the number of fitted parameters. Model responses (e.g. ``modelUncert``, ``bgUncert``, ``FitResult.propagate``) no longer build and diagonalize a dense covariance matrix of the size of the output. ``UQResult.covmat`` is computed only when accessed, and is then read-only: assign a new matrix to ``covmat`` instead of editing it in place. Assigning ``covmat`` now also updates ``std``, the confidence intervals and ``propagate``.
- |fix| : The moment-based covariance between the non-linear and linear parameters of ``fit`` and ``snlls`` was missing a factor of the linear-parameter scale. This mostly affects uncertainties propagated to quantities that depend on both kinds of parameters, such as the fitted signal (``modelUncert``), which change and no longer depend on the units of the linear parameters. Uncertainties of the parameters themselves (e.g. ``PUncert``, ``modUncert``) and of background functions are unchanged.
- |fix| : ``fit`` and ``snlls`` no longer return a zero moment-based uncertainty for a model with a single linear parameter, such as the ``scale`` of a parametric ``dipolarmodel``.
- |fix| : The moment-based covariance of the linear parameters in ``fit`` and ``snlls`` missed the contribution of the non-linear parameters, because it was computed with the non-linear Jacobian of the variable-projection residual (with the linear parameters re-solved at each step). It is now computed at fixed linear parameters. This changes the uncertainties of the linear parameters (e.g. ``PUncert``, ``P_scaleUncert``, ``scaleUncert``) and of model responses (``modelUncert``), which now include the uncertainty of the non-linear parameters. The uncertainties of the non-linear parameters are unchanged, apart from small differences where non-negativity constraints are active (:issue:`537`).
- |fix| : ``snlls`` no longer fails when linear parameters are frozen (``lin_frozen``) together with regularization (:issue:`533`).
- |fix| : The moment-based uncertainties of ``snlls`` with frozen non-linear parameters are no longer computed with the design matrix at the wrong parameter values. Frozen parameters are also left out of the covariance of the other parameters, instead of being treated as free.
- |fix| : The ``rgcv`` criterion in ``selregparam`` now uses trace(H·H) instead of the sum of the squared diagonal elements of the hat matrix H, which changes the selected regularization parameter (:issue:`533`).
- |fix| : The ``gml`` criterion in ``selregparam`` is now accurate at small and large regularization parameters. Before, it could be off by more than a factor of two at small values (:issue:`533`).
- |fix| : ``UQResult.join`` no longer fails for moment-based uncertainties, and raises an error for profile-based ones, which cannot be joined (:issue:`538`).
- |fix| : Corrected the model printed by the ``relate`` example of the modeling guide (:issue:`526`).

Release ``v1.2`` - June 2026
------------------------------------------
- |feature| : ``modelUncert`` is now returned in the ``FitResult`` object
- |feature| : Added new saving and loading options for ``FitResult`` and ``UQResult`` objects, using ``save`` and ``load`` functions.
- |feature| : Added new automatic calculation of background function with ``dipolarbackgroundmodel`` function. Added ``FitResult.bg`` and ``FitResult.bgUncert`` attributes to store the fitted background function and its uncertainty, when possible.
- |feature| : Added multi-core parallelization to the ``profile_analysis`` function via the ``cores`` argument.
- |feature| : Added a new ``show_config`` function to display details about how DeerLab is configured in the current system.
- |fix| : Fixes issues with bootstrap uncertainties
- |api| : N bootstrap samples no longer produces N+1 samples
- |enhancement| : Support Python 3.13 and 3.14
- |fix| : All Gaussian models now normalize to 1
- |fix| : Fixed bug in ``ex_fitting_5pdeer_pathways`` so scales are now correct on the pathways. 
- |api| : Models are now deepcopied on import to avoid issues with users modifying the built-in models. 
- |fix| : Fixes bug where some parameters frozen before the ``dl.dipolarmodel`` function were not frozen in the resulting model.

Release ``v1.1.4`` - September 2024
------------------------------------------
- |enhancement| : Expanded ``sophegrid`` to allow for closed phi integral. (:pr:`482`)
- |api| : Removed Python 3.8 support and requires Numpy 2.0

Release ``v1.1.3`` - July 2024
------------------------------------------
- |fix| : Removes unnecessary files from the docs
- |efficiency| : Improves the performance of the ``dipolarkernel`` function by 10-30% (:pr:`473`), by caching the interpolation of the effective dipolar evolution time vector.
- |api| : Removes the ``candidates`` input from ``selregparam`` and integrates its function into ``regparamrange``.
- |fix| : Adds support for Numpy 2.0
- |fix| : Add support for Python 3.12


Release ``v1.1.2`` - November 2023
------------------------------------------
- |fix| : Fixes an issue with ``sophegrid`` (:pr:`463`).
- |fix| : Fixes an error in the normalization of the Rice models (:pr:`459`).
- |fix| : Removes the broken three spin example (:pr:`427`).
- |fix| : Fixes an error in the linear solver for linearly constrained not non-negative problems.

Release ``v1.1.1`` - August 2023
------------------------------------------
- |fix| : Fixes an error in the ``FitResult.evaluate`` function. (:pr:`454`)


Release ``v1.1.0`` - August 2023
------------------------------------------
- |api| : The definition of the dipolar time axis for RIDME has changed to match the one for 4-pulse DEER (:pr:`436`).

- |feature| : The doc theme has moved to furo (:pr:`432`).

- |fix| : Fixes errors in documentation (:pr:`429`).
  
  * Changes the file name of figures ``modelling*.png`` to ``modeling*.png`` to keep all spelling consistent with American English.
  * Adds a missing ``)`` in ``fitting_guide``
  * Corrects the time axis in ``echo_crossing`` example.
  * Corrects plotting in ``ex_simulate_basic_4pdeer`` example.

- |fix| : Fixes errors in tests (:pr:`429`).
  
  * The test ``test_algorithms`` had an incorrect search range.

- |fix| : Fixes an error in the general Gaussian distribution model (:pr:`435`).
  
- |fix| : Removes the default font from the ``fit`` function due to conflicts on some systems (:pr:`429`).
  
- |api| : Methods of the ``FitResult`` class are now defined with the class (:pr:`440`).
  
  * ``FitResult`` class now in file ``fitresult.py``
  * ``fit`` function now in file ``fit.py``

- |enhancement| : Added a RIDME example (:pr:`438`).

- |fix| : Masked data points are no-longer included in gof statistics in ``FitResult.plot()``.



Release ``v1.0.1`` - March 2023
------------------------------------------
- |fix| : Fixes some minor bugs in the documentation. 
  
  * The file modelling_guide.rst is renamed to modeling_guide.rst to keep spelling consistency. 
  * The "Simulating a two-pathway 5-pulse DEER signal" and "Simulating a three-pathway 4-pulse DEER signal" examples now run correctly.
  
- |fix| : Fixes issues with CVXOPT in tests. 

  * The testing will now use quadprog as the default solver. To account for the change tested values are now generated using the grid method

- |fix| : Updates GitHub actions to use latest packages.
- |api| : Hardcodes out Python 3.11 support. This will remain until quadprog is fixed.
- |api| : Removes hard-wired RNG seeding

Release ``v1.0.0`` - December 2022
------------------------------------------

- |feature| Introduces multi-spin dipolar EPR spectroscopy models (:pr:`385`). 

  * Implements multi-spin models in ``dipolarmodel`` by taking into account all possible two-spin and three-spin interaction pathways in a multi-spin system. Add a new optional argument ``spins`` to specify the number of spins in a molecule. From that number and the ``npathways`` or ``experiment`` arguments, ``dipolarmodel`` automatically constructs the full set of multi-spin pathways (including permutations) within the pair-wise pathway factorization approximation. Adds a new keyword argument ``triangles``, required for ``spins>3`` to specify triads of indices of interspin vectors that are connected forming a triangle (must be specified by the user since it defines the geometry of the spins system).  
  * Adds a new argument ``specperm`` to ``dipolarmodel``, to enable/disable the assumption of spectral permutability of the multi-spin system.  This option allows to account for multi-spin system with chemically or spectrally different spin-1/2 centers. 
  * Adds and changes the optional argument ``nKnots`` in ``dipolarkernel`` and ``dipolarmodel`` to ``gridsize``. Changing the specification from knots to grid points allows a finer control of the computation costs due to the highly non-linear scaling of grid points with number of knots in a spherical grid.
  * Implements a new utility function ``sophegrid`` to generate SOPHE grids based on a port of the EasySpin ``sphgrid`` function. 
  * The multi-spin models in ``dipolarmodel`` have at the moment a hard-coded unimodal normal multi-variate distance distribution at its core. This could be adapted in the future to be modular to specify multi-modal distributions and other multi-variate basis functions. 


- |feature| Implements different parametrization strategies for dipolar EPR models (:pr:`409`). Implements a new optional argument ``parametrization`` for ``dipolarmodel``, which specifies the parametrization strategy of the dipolar pathway refocusing times. Can be one of the following:
              
  * ``'reftimes'`` - Each refocusing time is represented individually as a parameter. The current behavior.
  * ``'delays'`` - The pulse delays are introduced as parameters from which the refocusing times are computed
  * ``'shift'`` - A time shift is introduced as a parameter to represent the variability of the refocusing times from their theoretical values.  


- |feature| Expands the toolset for asserting the goodness-of-fit of model estimates robustly (:pr:`388`). 

  * Adds new option ``gof`` to ``FitResult.plot()`` method to add plots to aid goodness-of-fit assessment. Besides the plot of the data and the model fit, now adds a plot of the residuals with its mean and noise level estimates shown as lines, a plot of the normalized residual histogram compared to the standard normal distribution, and a plot of the autocorrelation in the data along the confidence region expected from white noise.
  * Adds a new quantity, ``Residual autocorr.`` to the results summary. The value of this quantity is computed as ``abs(2 - dDW)``, where ``dDW`` is the Durbin–Watson statistic. It allows a quick assessment of the autocorrelation in the fit residuals. This quantity is also returned by the ``fit`` function as  ``FitResult.stats['autocorr']``
  * Remove the AIC quantity specified for each dataset from the fit's summary. 
  * Add a new automatic system that colorizes the ``chi2red`` and ``Residual autocorr.`` values depending on their severity, indicating a wrong estimate. Yellow coloring alerts the user of potential failures and red of confidently wrong estimates.


- |efficiency| |fix| Implements a new NNLS solver function ``qpnnls`` that uses the Goldfarb/Idnani dual algorithm implemented in the ``quadprog`` package (:pr:`390`). The resulting NNLS solver is more efficient than the current implementation with ``cvxopt`` without sacrificing any accuracy. Since NNLS problem-solving is the bottleneck of most applications of DeerLab, it results in a significant improvement in speed when analyzing any models with linear parameters. Since it substitutes ``cvxopt`` as the default solver engine, it removes the hard dependency on the ``cvxopt`` package and its issues related to the Apple M1 chip (:issue:`407`). 

- |efficiency| Implements a new, more efficient evaluation of multi-pathway dipolar models to greatly enhance the performance of dipolar EPR spectroscopy analyses (:pr:`393`). Combined with the new NNLS solver, the analysis time of, e.g., 4-pulse and 5-pulse DEER multi-pathway models, has been reduced on average about 70-80%.   

- |enhancement| Improves the interface and definition of dipolar pathways in ``dipolarmodel`` (:pr:`396`).   

  * Labels the parameters of the different dipolar pathways included in ``dipolarmodel`` via the ``experiment`` argument based on the pathway label numbers rather than numerically by order of specification.
  * Harmonizes the pathway ordering of the ``ex_rev5pdeer`` and ``ex_fwd5pdeer`` models according to published literature.
  * Adds new figures to the ``ex_`` model functions to show the table of dipolar pathways along a schematic illustration of their intramolecular contributions. Improved the docstrings of the ``ex_`` models in general.

- |enhancement| |fix| Improves and expands the documentation (:pr:`397`, :pr:`408`).

  * Adds multiple new examples, fixes errors in existing ones.
  * Fixes several graphical bugs in the website. 
  * Thoroughly documents all public and private functions in the code. 
  * Adds release instructions for maintainers. 
  * Adds a ``Publications`` page to the documentation linking to all literature for concepts introduced by DeerLab.   

- |api| Removes the subpackage ``deerlab.utils`` and makes its functions part of the main package for simpler maintenance (:pr:`408`). Removes multiple unused private functions.

.. rubric:: ``fit``

- |enhancement| The function now returns a full uncertainty quantification for the normalization factor of any model parameter with a normalization condition (:pr:`372`).
- |efficiency| |api| Removes the automatic computation of the ``modelUncert`` output containing the propagated uncertainty estimate of the model's response (:pr:`401`). This significantly speeds up the runtime of the function by disabling the automatic propagation of uncertainty to the model's response which could take from several seconds to several minutes in complex models (:issue:`391`).


.. rubric:: ``dipolarkernel``

- |feature| Implements multi-spin dipolar pathways up to three-spin interactions (:pr:`385`). The function takes now a list of distance vectors ``[r1,r2,...,rQ]`` for multi-spin kernels. 
- |feature| Expands the function to be able to account for arbitrary experimental time coordinates (:pr:`385`). Now a list of time vectors ``[t1,t2,...,tD]`` can be specified to construct a D-dimensional dipolar kernel.
- |enhancement| : Refactors most code in the function (:pr:`385`). The code should now be more logically ordered using mathematical symbols for clearer equations. 
- |api| Introduces a new and clearer syntax for defining dipolar pathways (:pr:`385`). Now, instead of specifying a list of pathways, where each pathway is a list of values (being the amplitude, refocusing time, and harmonic in that order), now pathways are specified as a list of dictionaries, e.g. ``pathways = [{'amp':0.5, 'reftime':0, 'harmonic':1}]``.
- |feature| |efficiency| Adds a new optional argument ``tinterp`` to construct a dipolar kernel for a pathway and interpolate other pathways from that one (:pr:`393`). 

.. rubric:: ``dipolarbackground``

- |feature| Implements multi-spin dipolar pathways up to three-spin interactions (:pr:`385`).
- |feature| Expands the function to be able to account for arbitrary experimental time coordinates (:pr:`385`). Now a list of time vectors ``[t1,t2,...,tD]`` can be specified to construct a D-dimensional dipolar background function.
- |api| Introduces the same new syntax for defining dipolar pathways as in ``dipolarkernel`` (:pr:`385`).


.. rubric:: ``correctphase``

- Adds a new optional argument ``offset`` to enable a numerical optimization of the phase while accounting for a non-zero imaginary component offset (:issue:`392`, :pr:`395`).

.. rubric:: ``snlls``

- Adds an optional argument ``modeluq`` to enable /disable the model uncertainty propagation (:pr:`401`).

Release ``v0.14.5`` - December 2022
------------------------------------------

- |fix| The distribution of DeerLab through Anaconda and its ``conda`` manager has been deprecated as of this release (:pr:`400`). 
- |fix| Fix errors in the background function plots used in the examples showing 4-pulse DEER analyses. 

.. rubric:: ``fit``

- |fix| Expose the ``cores`` option of ``bootstrap_analysis`` to parallelize bootstrap analysis from the ``fit`` function (:pr:`387`).
- |fix| Correct behavior of masking during fitting (:pr:`394`). When using the ``mask`` option of the ``fit`` function, certain steps such as noise estimation and goodness-of-fit assessment were not taking into account the mask during the analysis.

.. rubric:: ``bootstrap_analysis``

- |fix| Fix error prompted when analyzing scalar variables (:pr:`402`).



Release ``v0.14.4`` - August 2022
------------------------------------------

- |feature| The experiment model functions such as ``ex_4pdeer`` now take an additional optional keyword argument ``pulselength`` to specify the longest durations of a pulse during an experiment. The value is then used to more accurately set the boundaries of refocusing time parameters in dipolar models (:pr:`368`). 
- |enhancement| The parameter table displayed when printing DeerLab models has been expanded to show the start values and the frozen values, if present (:pr:`369`).
- |fix| Added missing documentation for certain attributes of the ``UQResult`` objects related to the bootstrap and profile-likelihood methods (:pr:`360`).
- |fix| Behavior of the documentation on minimized browser windows and mobile phones (:pr:`365`).
- |fix| Multiple issues with the incorrect dark theming of the webpage (:pr:`359`) 

.. rubric:: ``fit``

- |fix| Added multiple missing optional keyword arguments to the documentation of the function (:pr:`367`).

.. rubric:: ``dd_randcoil``

- |fix| Fixed the erroneously switched descriptions of the model parameters (:pr:`361`).



Release ``v0.14.3`` - July 2022
------------------------------------------

- |api| Deprecated support for Python 3.6 and 3.7 (:pr:`353`). 
- |feature| Added multiple quality of life improvements to the modelling system (:pr:`354`). 

  * Add new method ``paramA.setas(paramB)`` for ``Parameter`` objects to copy the full metadata content from ``paramB`` into ``paramA``. 
  * Expand the ``FitResult`` summary to report on the regularization parameter and penalty weights when used in the analysis. 
  * Improve the report of incorrect attribute requests in ``FitResult`` objects and provide close matches as suggestions. 
  * Improve the report of errors during the evaluation of ``Model`` objects.  
  
- |fix| Fix bug in the ``fit`` function unfreezing all frozen model parameters upon fitting if any model parameter included a normalization constraint (:issue:`348`, :pr:`352`).
- |fix| Corrected two minor mathematical errors in the physical background models ``bg_homfractal`` and ``bg_homfractal_phase`` (:pr:`351`). 
- |fix| Fixed display of the online documentation in browsers with an enabled dark theme that made certain menus and text sections unreadable (:issue:`349`, :pr:`350`). The documentation will now default to a light theme even for dark themed browser. 


Release ``v0.14.2`` - June 2022
------------------------------------------

- |feature| |efficiency| (Windows-systems only) Removed the unorthodox default installation procedure of DeerLab based on the installation of Numpy and related packages linked against MKL via the Gohlke repository (:issue:`322`, :pr:`330`).

  * As a result the default performance of DeerLab can be affected in some Windows systems. To link the Numpy and related packages against MKL as in previous versions, an automated script ``upgrade_mkl.py`` is provided with the package.
  * Fixes the error appearing during installation if the ``git`` command was not installed or available in the system (:issue:`326`). 
  * Allows the distribution of DeerLab as wheels. 

- |feature| Implemented better options for automated and user-supplied noise estimates to improve bootstrapping approaches (:pr:`334`, :pr:`343`).
- |fix| Avoid the installation of (potentially unstable) pre-release versions of Numpy in systems with fresh Python installations (:pr:`336`).
- |fix| Improved the robustness of several function against non-numerical values due to division-by-zero errors (:pr:`335`).
- |fix| Corrected the behavior of regularization parameter selection with L-curve methods (:pr:`340`). Fixes the ``lc`` method in ``selregparam`` which was seeking the optimal regularization parameter by minimizing curvature rather than by maximizing it. Prevents failure of the L-curve methods due to the appearance of non-numeric values when evaluating too large regularization parameter values.
- |fix| Fixes the error when specifying a limited excitation bandwidth in ``dipolarmodel`` via the ``excbandwidth`` argument (:pr:`342`). 
- |fix| Fixes the navigation menu on the documentation that appeared empty on mobile phones or for partially minimized windows on computers, impeding navigation through the documentation (:pr:`346`).
- |fix| Minor corrections to the documentation and examples.    

Release ``v0.14.1`` - June 2022
------------------------------------------

- |fix| Use Scipy's ``eigh`` instead of Numpy's to avoid convergence error ``numpy.linalg.LinAlgError: Eigenvalues did not converge`` during model uncertainty propagation (:issue:`310`, :pr:`311`).
- |fix| Refactored the code to avoid the use of ``lambda`` and nested functions. This enables pickling DeerLab's objects with Python's ``pickle`` module without errors (:pr:`312`).
- |feature| Added two new utility functions ``store_pickle`` and ``read_pickle`` that implement pickling with the ``dill`` package to be more robust against potential ``lambda`` functions defined by the users in scripts (:pr:`312`).
- |fix| Fixed minor bug when printing fit results with many model parameters being frozen. The print command would return an error message (:pr:`329`).
- |fix| Fixed bug when propagating bootstrapped uncertainty in presence of round-off errors (:pr:`325`). 
- |fix| |enhancement| Multiple minor improvements and corrections in the documentation.


Release ``v0.14.0`` - April 2022
------------------------------------------

.. rubric:: Overall changes

- |feature| |api| Complete overhaul of the DeerLab modeling and fitting interface. Check the new documentation for help and details. (:pr:`218`, :pr:`223`, :pr:`228`, :pr:`237`, :pr:`225`, :pr:`243`). 
  
  * A new modeling system has been introduced. DeerLab main interface runs on a new ``Model`` object class. Models implement and provide the distinction between linear and non-linear parameters.
  * Model parameters are no longer (solely) identified by their indexing inside a parameter vector, but are referenced by name. This avoids the need for a user to recall the ordering of the parameters. This is now all handled internally. For example, before ``paramA = parameters[idxA]`` is now ``model.paramA``.   
  * Any model parameter is accessible from the model object and its boundaries, start values and other properties can be easily modified. For example, to change the lower boundary of a parameter: ``model.paramA.lb = 0``.  
  * A new general ``fit`` function that fits arbitrary ``Model`` objects to single or multiple datasets has been implemented. The function automatically handles the selection of solvers to optimally fit the data to the model. 
  * Implemented a new function ``link`` to link model parameters (setting equality constraints in models). 
  * Implemented a new function ``merge`` to create a model returning more than one response (allowing the creation of global models). 
  * Implemented a new function ``relate`` to define functional relationships between model parameters.
  * Implemented a new function ``lincombine`` to create a model whose response is a linear combination of the inputs' model responses. 
  * Model parameters can now be frozen (set to a constant value and ignored during optimization) in the ``Model`` object and on the back-end ``snlls`` solver. For examples, to fix a parameter to a certain value: ``model.paramA.freeze(0.5)``.
  * Arbitrary normalization conditions can be imposed to the linear parameters.
  * Bootstrapping can now be requested directly from the ``fit`` function via the ``bootstrap`` keyword argument. The function will then return the bootstrap uncertainty quantification of all model parameters and of the model's response instead of the covariance-based uncertainty.
  * Implemented a new function ``dipolarmodel``, which generates models based on the dipolar EPR multi-pathway theoretical model. 
  * Added new examples, adapted existing ones, and removed unneeded examples. 
  * Add many new tests and removed tests related to deprecated functionality. 
  * All the built-in parametric models are now pre-compiled ``Model`` objects instead of just functions.
  * The function ``fitmodel`` has been deprecated and removed. The original has been substituted (and greatly expanded) by the new    ``dipolarmodel`` and ``fit`` functions. 
  * The function ``fitmultimodel`` has been deprecated and removed. The original functionality can be easily scripted with the new modeling system. An example has been added, describing how to script the same functionality. 

- |feature| Introduced the profile-likelihood methodology both for uncertainty quantification based on likelihood-confidence intervals, and for identifiability analysis (:pr:`222`).

  * Added a new function ``profile_analysis`` to calculate the objective function profiles from model object parameters.
  * Implemented a new uncertainty quantification ``UQResult`` object type ``'profile'`` for results obtained from profile_analysis.
- |feature| Implemented a system to specify arbitrary penalty functions to be included in the non-linear part of the objective function during optimization. The penalties can be custom-defined and constructed into a ``Penalty`` object that can be passed to the ``fit`` function. Outer optimization of the penalty weights can also be included based on certain information-based criteria (:pr:`197`, :pr:`218`, :pr:`225`). 

  * Implemented a new object ``Penalty`` that includes the penalty function, weight parameter (and its boundaries), and the selection functional for optimization.
  * Adds new outer optimization options for the penalty weights, based on hard-coded model selection functionals. For now, the ICC, AIC, AICc, and BIC functionals are available.
  * Implemented a new function ``dipolarpenalty`` that generates dipolar-EPR-specific penalties, e.g. to induce compactness and/or smoothness.
- |feature| Implemented masking of datasets during optimization (:pr:`250`).
- |feature| Added a ``verbose`` option to display progress of the fit routines (:pr:`250`).
- |feature| Added support for analyzing and fitting complex-valued models and data (:issue:`127`, :pr:`218`).
- |feature| Orientation selection in dipolar signals can now be simulated for arbitrary orientation weights distributions via the ``orisel`` keyword argument in the new ``dipolarmodel`` or the ``dipolarkernel`` functions (:pr:`183`, :pr:`203`). 
- |feature| Re-purposed the ``ex_`` models. Each of these function represents a specific dipolar EPR experiment. These now take the experimental time delays as input, and return a new ``ExperimentInfo`` object. This can be passed to ``dipolarmodel`` via the optional keyword argument ``experiment`` to refine the boundaries and start values of the dipolar pathway refocusing times and amplitudes based on the experimental setup (:pr:`225`). 
- |enhancement| Overhaul of the DeerLab documentation website (:pr:`235`).

  * Full HTML/CSS overhaul. The new web design based on the PyData theme has a clearer design, with more readable pages and code blocks.
  * Deprecates the use of the RTD theme. This removes the hard constraint of using Sphinx 1.8.0. Now the documentation builds with the latest Sphinx release.
  * Add a user-guide for the new modeling and fitting system.
  * Re-organize all of the website content.
  * Improved the dipolar EPR starting guide, and adapted it to the new system.
  * Fixed some minor errors in the examples.
  * Redesigned all examples towards the use of actual experimental data files in BES3T format. Examples can now be taken and easily adapted by users to their experiment data files (:pr:`304`).
- |enhancement| Added the functionality to print a ``FitResult`` object to display a summary of the fit goodness-of-fit statistics and a table of all estimated parameters and their uncertainties (:pr:`234`). 
- |enhancement| Added a new keyword argument ``regparamrange`` to ``snlls`` and ``fit`` to specify the search range of the optimal regularization parameter (:pr:`225`).
- |enhancement| Noise levels of the datasets can be optionally specified in all functions taking datasets (:pr:`213`).
- |enhancement| Added the option to include or exclude the edges of vector in ``regoperator`` via a new keyword argument ``includeedges`` (:pr:`204`). The default for all functions in DeerLab has been set to ``includeedges=False`` (:issue:`205`, :pr:`230`).  
- |enhancement| Generalized the regularization operator. Related functions no longer take ``regorder`` (regularization operator order) as an argument. Instead they now take ``regop`` (the full regularization operator) as an argument (:pr:`216`).
- |enhancement| Generalized the regularized linear least-squares functionality. Now it can handle arbitrary bounds on linear parameters and adapts the linear LSQ solver back end accordingly (:pr:`216`).
- |efficiency| Improved performance of post-optimization model evaluation/propagation for large datasets (:issue:`200`, :pr:`238`).  
- |efficiency| Implemented (adaptable) memory limits for potentially memory-intense functions (:issue:`201`, :pr:`239`). 
- |api| The function ``correctscale`` has been deprecated (:pr:`293`). Its limited functionality is included in the now broader functionality provided by the new modeling and fitting system.
- |api| The functions ``fitregmodel`` and ``fitparamodel`` have been deprecated and their core functionality merged into ``snlls``. The ``snlls`` function now handles any kind of least-squares problem and automatically employs optimal combinations of solvers to find the solution to the problems (:pr:`218`). 
- |api| Renamed the function ``bootan`` to ``bootstrap_analysis`` (:pr:`227`).
- |api| Deprecated TV and Huber regularization. Accordingly the keyword arguments ``regtype``, ``huberparameter`` have been removed throughout (:pr:`216`).
- |api| Deprecated the ``nnlsbpp`` NNLS solver (:pr:`231`).
- |api| Deprecated the ``regparamrange`` function (:pr:`232`). It depended on home-written code for the GSVD, which (as shown in previous issues) was prone to LAPACK backend problems and other bugs. This function was still a derelict from DeerAnalysis methodology.
- |api| The function ``time2dist`` has been renamed to ``distancerange`` (:issue:`273`, :pr:`274`).
- |api| The convergence control arguments of the fit functions have now been renamed for consistency with the ``least_squares`` function of the SciPy package (:pr:`296`).
- |api| Changed the name of the parameter ``width`` to ``std`` in the ``dd_gauss``, ``dd_gauss2``, ``dd_gauss3``, and ``dd_skewgauss`` models (:issue:`278`, :pr:`280`).
- |fix| When using the ``multistart`` keyword argument, no longer includes the parameter boundaries in the set of multiple start values (:pr:`218`). 
- |fix| Fixed error (manifesting as ``nan`` values in the confidence intervals) caused by a division-by-zero in the covariance matrix estimation (:pr:`218`).
- |fix| Fix encoding error during installation (:pr:`252`). This error could disrupt the installation in OS with default encoding different from CP-1252.
- |fix| Implement a new function to ensure that estimated Jacobians are positive semi-definite matrices. This fixes the appearance of warnings and bugs when calculating confidence intervals (:pr:`216`).
- |fix| Corrected the scale invariance behavior of the covariance-based uncertainty estimates (:pr:`218`).
- |fix| Fixed multiple ``numpy.VisibleDeprecationWarning`` and ``RunTime`` warnings (:issue:`207`, :pr:`212`).
- |fix| Corrected the math in the documentation of some distance distribution models (:pr:`215`).
- |fix| Corrected the behavior of dataset weights. These are no longer normalized at runtime and kept as specified by the users (:issue:`248`, :pr:`250`).
- |fix| While testing, now skips a unit test if an error with the Tk backend of Matplotlib occurs (:pr:`211`).
- |fix| Fix multiple bugs and errors related to the new modeling and fitting system (:pr:`226`, :issue:`233`, :pr:`235`, :issue:`241`, :pr:`242`, :issue:`244`, :pr:`245`, :pr:`246`, :pr:`249`).
- |fix| Correct behavior of multistart optimization for one-sided parameter boundaries (:pr:`252`).
- |fix| Fix bug when globally fitting multiple datasets. The global weights were not being manipulated correctly in the estimation of the linear parameters leading to incorrect results (:pr:`302`)

.. rubric:: ``bootstrap_analysis``

- |efficiency| Added a new keyword argument ``memorylimit`` to specify the maximal memory used by the bootstrap analysis (by default 8GB). If the total analysis is expected to exceed the memory limit, the function will abort the execution (:issue:`200`, :pr:`238`).

.. rubric:: ``dipolarkernel``

- |feature| Added a new option ``complex`` to request the complex-valued dipolar kernel to simulate the out-of-phase contributions to the dipolar signals (:pr:`258`).
- |efficiency| Added a new keyword argument ``memorylimit`` to specify the maximal memory used by the dipolar kernel (by default 8GB). If the dipolar kernel is expected to exceed the memory limit, the function will abort the execution (:issue:`200`, :pr:`238`).
- |fix| Prompts error if wrong method is selected when specifying a limited excitation bandwidth (:issue:`181`, :pr:`183`). 

.. rubric:: ``bg_models``

- |feature| Implemented the time-dependent phase shifts for all the built-in physical background models, namely ``bg_hom3d_phase``, ``bg_hom3dex_phase``, and ``bg_homfractal_phase`` (:pr:`258`).
- |enhancement| Changed the implementation of ``bg_hom3dex`` (:pr:`258`). This avoids the use of tabulated pre-calculated values. Accordingly the utility functions ``calculate_exvolume_redfactor`` and ``load_exvolume_redfactor`` have been removed.
- |fix| Improved the implementation and behavior of the ``bg_homfractal`` model (:pr:`258`).

.. rubric:: ``diststats``

- |fix| Fixed the behavior when dealing with distributions with arbitrary integral values

.. rubric:: ``selregparam``

- |enhancement| Implemented a general LSQ solver as backend to adapt to different regularized optimization problem structures.
- |enhancement| Generalized the linear least-squares solver. (:pr:`216`).
- |enhancement| In the ``brent`` mode, the search range is no longer selected from the min/max of ``regparamrange`` output, but from a new keyword argument ``searchrange`` set by default to ``[1e-8,1e2]``. The default values were chosen as the statistical means of Monte-Carlo simulations of the min/max values of ``regparamrange``'s output for typical 4-pulse DEER kernels (:pr:`232`).
- |enhancement|  In the ``grid`` mode, the grid-values are passed by the pre-existing keyword argument ``candidates``. By default, if not specified, a grid will be generated from the ``searchrange`` argument (:pr:`232`).

.. rubric:: ``UQResult``

- |fix| Ensures non-negativity of estimated parameter uncertainty probability density functions.
- |enhancement| Improve the behavior of ``UQresult.propagate()`` for bootstrapped uncertainty results. Now, instead of propagating bootstrapped uncertainty via the estimated covariance matrix, the uncertainty is propagated by bootstrapping from the bootstrapped uncertainty distributions (:pr:`218`). 
- |fix| Fix behavior of the bootstrap median (:pr:`254`).
- |fix| Suppress multiple ``DeprecationWarning`` warnings during uncertainty calculations (:pr:`255`).
- |fix| Fix error prompt when requesting private methods such as ``__deepcopy__`` (:issue:`301`, :pr:`303`).

.. rubric:: ``correctphase``

- |fix| Implement a fully vectorized analytical solution, resulting in a 30-150x speedup (:pr:`256`, :pr:`279`). 
- |api| Eliminate the ``phase='posrealint'`` and ``phase='negrealint'`` options (:pr:`279`).

.. rubric:: ``deerload``

- |fix| Raise warning instead of exception when parsing lines without key-value pairs (:pr:`256`). This avoids errors when trying to load BES3T files with PulseSPEL scripts edited in different operating systems.

.. rubric:: ``whitegaussnoise``

- |api| Renamed the argument ``level`` to ``std`` for clarity (:pr:`276`).
- |api| Make the argument ``std`` a required positional argument and no longer provide a default value (:pr:`276`).

Release ``v0.13.2`` - July 2021
------------------------------------------

.. rubric:: Overall changes

- |fix| Fixed an error appearing during installation in Windows systems. If during installation a  ``python`` executable alias was not created, the call to the ``pipwin`` manager returned an error and the installation failed to download and install Numpy, SciPy and CVXOpt (:pr:`187`).
- |fix| Fixed the rendering of certain code-blocks in the documentation examples which were appearing as plain text (:issue:`179`, :pr:`184`). 
- |fix| Fixed the execution and rendering of the model examples in the documentation (:issue:`189`, :pr:`190`). 
- |fix| Fixed a bug in ``snlls`` where one of the linear least-squares solvers can return results that violate the boundary conditions due to float-point round-off errors (:issue:`177`, :pr:`188`).


Release ``v0.13.1`` - May 2021
------------------------------------------

.. rubric:: Overall changes

- |fix| Fixed the behavior of global weights throughout DeerLab fit functions. The keyword argument ``weights`` was not having any or the expected effect in the results in some fit functions. Also fixes the behavior of built-in plots for global fits (:issue:`168`, :pr:`171`). 
- |enhancement| Optimize default weights in global fitting according to the datasets noise levels (:issue:`169`, :pr:`174`).
- |fix| Fixed a bug in ``snlls`` that was causing the confidence intervals in ``snlls``, ``fitmodel`` and ``fitmultimodel`` to vanish for large signal scales (:issue:`165`, :pr:`166`). 

.. rubric:: ``deerload`` 

- |fix| Corrected a bug that happened in certain BES3T Bruker spectrometer files, when there are entries under the ``MANIPULATION HISTORY LAYER`` section at the end of the descriptor file. Also fixed the reading of ``.XGF`` partner files (:pr:`164`). 

.. rubric:: ``snlls``

- |enhancement| The keyword argument ``extrapenalty`` now requires a function that takes both non-linear and linear parameters. Corrected the name of the keyword in the documentation (:pr:`175`). 

.. rubric:: ``fitparamodel``

- |fix| Fixed the scaling of the output ``FitResult.model`` and ``FitResult.modelUncert`` (:pr:`173`).

.. rubric:: ``ex_pseudotitration_parameter_free``:

- |fix| Removed ``Ctot`` from second order term in the ``chemicalequilibrium`` polynomial (:pr:`163`).

------------------------------------------

Release ``v0.13.0`` - April 2021
------------------------------------------

.. rubric:: Overall changes

- |feature| DeerLab is now distributed via the Anaconda repository and can be installed with the ``conda`` package manager (:issue:`12`, :pr:`157`). The installation instructions have been expanded to describe the Anaconda installation (:pr:`155`).
- |feature| DeerLab now supports Python 3.9.
- |enhancement| The function ``fitsignal`` has been re-named to ``fitmodel`` for correctness and consistency with other functions (:pr:`102`).
- |feature| Added new experiment models for RIDME on systems with one to seven harmonic pathways (S=1/2 to S=7/2) to include all higher harmonics (overtones) (:pr:`79`). 
- |enhancement| Bootstrapping is now embedded into ``fitmodel`` to automatically bootstrap all output quantities without the need to write additional script lines (:issue:`55`). In ``fitmodel`` a new option ``uq`` allows to switch between covariance or bootstrapping uncertainty quantification (:pr:`88`). 
- |feature| The function ``fitmodel`` now returns ``Vmod`` and ``Vunmod``, the modulated and unmodulated contributions to the fitted dipolar signal, respectively, along their uncertainties as additional outputs (:pr:`78`).
- |feature| Implemented several initialization strategies in ``fitmultimodel`` for multi-model components (:pr:`67`). Three different new strategies ``'spread'``, ``'split'`` and ``'merge'`` will initialize the parameter values of the N-component fit based on the results of the N-1/N+1 component fit to improve quality of results and speed.  
- |feature| Added contribution guidelines to the documentation and automated list of DeerLab contributors. 
- |feature| The function ``snlls`` now accepts additional custom penalties to include in the optimization (:issue:`76`, :pr:`112`).
- |feature| All fit functions now return the fit of the data along its uncertainty automatically as part of the ``FitResult`` object(:issue:`130`, :pr:`134`).
- |feature| Implemented a new method ``UQResult.join()`` to merge multiple uncertainty quantification objects (:pr:`154`). This permits error propagation from multiple uncertainty sources to a common function.
- |efficiency| The performance of all fit functions has been considerably accelerated by removing call overheads in built-in DeerLab models (:issue:`100`, :pr:`101`, :pr:`143`).
- |fix| Improved robustness of the installation from PyPI (:pr:`65`):
- |fix| The installer no longer assumes the alias ``pip`` to be setup on the system. 
- |fix| The installation will now handle cases when system-wide privileges are not available (:issue:`52`).
- |fix| Improved robustness of the installation in Windows systems to avoid missing DLL errors (:issue:`64`).
- |fix| The installer will now get the latest Numpy/Scipy releases in Windows systems available at the `Gohlke repository <https://www.lfd.uci.edu/~gohlke/pythonlibs/>`_. 
- |fix| Adapted piece of code leading to a ``VisibleDeprecationWarning`` visible during execution of certain DeerLab functions.
- |enhancement| Improved interface of built-in plots in ``FitResult.plot()``. The method now returns a Matplotlib figure object (``matplotlib.figure.Figure``) instead of an axes object (``matplotlib.axes._subplots.AxesSubplot``) which can be modified more freely to adjust graphical elements (:issue:`85`). The method now takes an optional keyword ``FitResult.plot(show=True/False)`` to enable/disable rendering of the graphics upon calling the method (:pr:`87`).
- |fix| The fit objective values returned in ``FitResult.cost`` are now correct (previous versions had an erroneous 1/2 factor) (:issue:`80`). The value is now returned as a scalar value instead of a single-element list (:issue:`81`).
- |enhancement| Removed the re-normalization conventions ``K(t=0,r)=1`` and ``B(t=0)=1`` and associated options ``renormalize`` and ``renormpaths`` in the ``dipolarkernel`` and ``dipolarbackground`` functions (:pr:`99`) to avoid identifiability issues between dipolar pathway amplitudes and signal scales during fitting (:issue:`76`). 
- |enhancement| The fit convergence criteria ``tol`` (objective function tolerance) and ``maxiter`` (iteration limit) are now exposed as keyword argument in all fit functions (:issue:`111`, :pr:`112`). 
- |enhancement| Multiple improvements and corrections to the documentation (:pr:`95`, :pr:`96`, :pr:`104`, :pr:`106`, :pr:`107`, :pr:`115`, :pr:`122`)
- |fix| Corrections in the metadata of multiple ``dd_models``. The key ``Parameters`` of some models contained the wrong names.
- |enhancement| The metadata of the built-in models is now accessible and manipulable via function attributes (e.g. ``dd_gauss.parameters``) rather than through a returned dictionary (e.g. ``dd_gauss()['Parameters']``) (:pr:`143`).
- |enhancement| The keyword argument to request uncertainty quantification has been unified across all fitting functions. It is now ``uq`` (:pr:`120`).
- |api| The ``UncertQuant`` class has been renamed into ``UQResult`` (:pr:`123`).
- |enhancement| Uncertainty quantification is now tested numerically against an external package (``lmfit``) to ensure quality and accuracy (:pr:`121`).
- |enhancement| Expanded the collection of examples in the documentation, and improved existing ones (:pr:`144`, :pr:`148`, :pr:`153`).

.. rubric:: ``deerload`` 

- |fix| Fixed behavior of the function when loading certain 2D-datasets in the BES3T format (:issue:`82`, :pr:`83`).
- |fix| In 2D-datasets, the abscissas are now returned as a list of abscissas instead of a single 2D-matrix (:pr:`83`). 

.. rubric:: ``fitmodel``

- |fix| Corrected the scaling behavior of all outputs related to components of the dipolar signal to match the scaling of the original experimental data (:pr:`78`). 
- |enhancement| The built-in plot method ``FitResult.plot()`` now plots the unmodulated component fit as well with its uncertainty (:pr:`78`).
- |enhancement| When plotting bootstrapped results with ``FitResult.plot()``, the fit is substituted with the median of the bootstrapped distribution (:pr:`148`).
- |enhancement| Extended information included in the verbose summary (:pr:`78`). 
- |enhancement| Simplified the interface for defining initial values and boundaries of parameters in ``fitsignal`` (:pr:`71`). Now instead of defining, e.g., ``fitsignal(..., lb = [[],[50],[0.2, 0.5]])`` one can define the individual values/boundaries ``fitsignal(..., bg_lb = 50, ex_lb = [0.2,0.5])`` by using the new keywords. 
- |api| Removed the keyword argument ``uqanalysis=True/False``. The uncertainty quantification can now be disabled via the new keyword ``uq=None`` (:pr:`98`).
- |fix| Corrected the behavior of built-in start values when manually specifying boundaries (:pr:`73`). If the built-in start values are outside of the user-specified boundaries the program will now automatically set the start values in the middle of the boundaries to avoid errors (:issue:`72`).
- |enhancement| Implemented the constraint ``Lam0+sum(lam)<=1`` to ensure the structural-identifiability of ``Lam0`` and ``V0`` during SNLLS optimization of experiment models with more than one modulated dipolar pathway (i.e. does not affect ``ex_4pdeer``) (:issue:`76`, :pr:`108`).
- |enhancement| The function now accepts any sequence input (lists, arrays, tuples, etc.) instead of just lists (:pr:`152`). 
- |api| Removed the optional keyword argument ``regtype`` (:pr:`137`).
- |fix| Fixed a bug in the scaling of the distance distribution uncertainty quantification (:pr:`148`).

.. rubric:: ``fitregmodel``

- |fix| Corrected the behavior of the uncertainty quantification when disabling the non-negativity constraint (:pr:`121`).

.. rubric:: ``fitparamodel`` 

- |fix| Made ``par0`` a positional argument instead of an optional keyword (:issue:`70`) to avoid errors when not defined (:issue:`69`).
- |api| Keyword argument ``rescale`` has been renamed to ``fitscale`` (:issue:`128`, :pr:`129`).

.. rubric:: ``snlls``

- |fix| Corrected bug that was leading to the smoothness penalty being accounted for twice in the least-squares residual during optimization (:issue:`103`).
- |enhancement| Now returns the uncertainty quantification of linear and nonlinear parts as separate objects ``nonlinUncert`` and ``linUncert`` (:pr:`108`).
- |enhancement| Improved the covariance-based uncertainty analysis by including correlations between linear and non-linear parameters(:pr:`108`).
- |fix| Improved the behavior of signal scale determination (:pr:`108`).
- |fix| Enabled prescaling of the data to avoid scaling issues during uncertainty quantification (:issue:`132`, :pr:`133`).
- |fix| Corrected the behavior of the uncertainty quantification when disabling the regularization penalty (:pr:`121`).

.. rubric:: ``diststats`` 

- |fix| Now compatible with non-uniformly defined distance distributions (:issue:`92`, :pr:`94`).
- |fix| Added internal validation step to avoid non-sensical results when confounding the syntax (:pr:`91`).

.. rubric:: ``dipolarkernel`` 

- |enhancement| Now allows defining pathways without unmodulated components.
- |fix| All optional keyword arguments can only be passed as named and not positional arguments (:pr:`138`). 
- |api| The keyword ``pathways`` now only takes lists of pathways and not modulation depth parameters. A new separate keyword ``mod`` takes the modulation depth parameter for the simplified 4-pulse DEER kernel (:issue:`118`, :pr:`138`).
- |api| Renamed the background argument keyword ``B`` into ``bg`` (:pr:`138`).

.. rubric:: ``regparamrange``

- |fix| Implemented new CSD algorithm to avoid LAPACK library crashes encountered when using multiple DeerLab functions calling ``regparamrange`` internally (:pr:`68`).

.. rubric:: ``correctphase`` 

- |feature| Implement new keyword ``phase`` to select the criterion for optimizing the phase for correction (:issue:`114`, :pr:`131`).
- |api| Deprecated imaginary offset fitting (:pr:`131`). 
- |api| Deprecated manual phase correction. Manual correction can be done by the user and is now described in the beginner's guide (:pr:`131`). 

----------------------------------------

Release ``v0.12.2`` - October 2020
------------------------------------------

.. rubric::  Overall changes

- |fix| Fit functions using the ``multistart`` option are now fully deterministic. The functions were using a random generator to define the different start points, this is now deterministic. 

- |enhancement| Documentation UI has been re-designed for a more comfortable reading. Minor errors and outdated information have been corrected throughout. Expanded reference documentation of several functions for better understanding. 


.. rubric:: ``regparamrange``

- |fix| The exception handling introduced in the previous release was still too specific. The function kept crashing due to SVD non-convergence errors during the GSVD. This has been fixed and the error will not lead to a crash. (:issue:`42`).   

.. rubric:: ``dd_skewgauss``

- |fix| Corrected an error in the implementation that was leading to wrong distributions (:issue:`61`).  

.. rubric:: ``dd_models``, ``ex_models``

-  |enhancement| Adapted numerical boundaries and start values of some built-in models to reflect better the physical reality. Affected models: ``dd_skewgauss``, ``dd_triangle``, ``dd_gengauss``, ``ex_5pdeer``, ``ex_ovl4pdeer``. 

----------------------------------------

Release ``v0.12.1`` - October 2020
------------------------------------------

.. rubric::  Overall changes

- |efficiency| The calculation of the Jacobian for covariance-based uncertainty analysis has been simplified providing a significant boost in performance for all fit functions (:pr:`55`). 

- |fix| The Jacobian computation is more robust, now taking into consideration parameter boundaries (:pr:`58`). This solves errors such as the ones reported in (:issue:`50`).

- |fix| Broken examples in the documentation have been corrected (:pr:`57`).

- |enhancement| When requesting attributes or method of a UncertQuant object under disabled uncertainty analysis (``uqanalysis=False``) now it will prompt an explanatory error instead of just crashing (:issue:`56`). 

.. rubric:: ``fitsignal``

- |fix| Corrected the behavior of the scaling output (``fit.scale``). Now all fitted dipolar signals (``fit.V``) have the same scaling as the input signal (:issue:`53`). 

.. rubric::  ``regparamrange``

- |fix| Relaxed the exception handling to catch errors occurring under certain conditions. The function seems to crash due to LAPACK or SVD non-convergence errors during the GSVD, now these are caught and the alpha-range is estimated using simple SVD as an approximation. This function might be deprecated in a future release (:issue:`42`).   

----------------------------------------


Release ``v0.12.0`` - October 2020
------------------------------------------

.. rubric::  Overall changes

- |feature| Added new function ``diststats`` to calculate different statistical quantities of the distance distribution and their corresponding uncertainties (:pr:`37`).

- |feature| Introduced the option ``cores`` to ``bootan`` parallelize the bootstrapping using multiple CPUs (:pr:`35`). 

- |enhancement| The regularization operator matrices ``regoperator`` now include the edges of the distribution (:pr:`38`). Now the smoothness penalty is imposed on the distribution edges avoiding the accumulation of distribution mass at the edges of ``r``. 

- |enhancement| The interface for defining dipolar pathways has been simplified (:pr:`41`). For example, a signal with two dipolar pathways had to be defined as ``pathways = [[Lam0,np.nan], [lam1,T0]]``. Now the unmodulated pathway must be defined by its amplitude and does not accept the use of ``np.nan``, e.g. ``pathways = [Lam0, [lam1,T0]]``.

- |api| The project version control has been switched from the Git-flow to the GitHub-flow design. The default branch has been switched from ``master`` to ``main``, which is now always production-ready. All new contributions are merged into ``main`` exclusively by pull requests.

- |enhancement| The dependency on the ``lambda`` parameter has been removed from all phenomenological background models, and kept only for physical models (:pr:`43`). Their interface with ``dipolarbackground`` and ``dipolarkernel`` have been updated accordingly. 
 
.. rubric::  ``bg_homfractal`` 

-  |fix| Corrected behavior of the model. For ``d=3`` the model returned wrong values, and for ``d~=3`` the model resulted in an error.

.. rubric::  ``UncertQuant``

- |fix| Fixed bug when propagating uncertainty to scalar functions.

.. rubric::  ``deerload``

- |fix| Fixed UTF-8 error when loading certain spectrometer files in MacOS (:pr:`30`)

.. rubric::  ``fitsignal``

- |fix| The fitted scale of the signal is now properly calculated when fitting fully parametric signals. 
- |fix| Fixed error occurring when fitting a dipolar evolution function with a non-parametric distribution.

.. rubric::  ``selregparam``

- |fix| Fixed bug occurring when requesting the ``lc`` or ``lr`` selection methods.

.. rubric::  ``regparamrange``

- |fix| A BLAS/LAPACK error occurring under certain conditions in MacOS and Ubuntu is now handled to avoid a crash. 

----------------------------------------


Release ``v0.11.0`` - September 2020
------------------------------------------

.. rubric::  Overall changes

* |enhancement| All Gauss models (``dd_gauss``,etc.) now use the standard deviation ``sigma`` instead of the FWHM as the width parameter for consistency with other method such as Rice distributions (:pr:`19`).

* |fix| All hard-wired random seeds have been removed. 

* |feature| A new method ``plot()`` has been added to the ``FitResult`` class returned by all fit functions. This will create a basic plot of the fit results (:pr:`7`).

.. rubric::  ``snlls``

- |api| Renamed option ``penalty`` as ``reg`` and improved its interface (:pr:`13`).
- |enhancement| The regularization parameter of the optimal solution is returned now (:pr:`20`).

.. rubric::  ``whitegaussnoise``

- |enhancement| Added a ``seed`` option to select static noise realizations.

.. rubric::  ``correctzerotime`` 

- |fix| Fixed bug when zero-time is at start/end of array (:pr:`24`).
- |fix| Function no longer rescales the experimental data passed on to the function. 

.. rubric::  ``fitsignal``  

- |enhancement| The regularization parameter of the optimal solution is returned now (:pr:`20`).
- |fix| Bug fixed when fitting dipolar evolution functions (no background and no experiment models) with a parametric distance distribution. 

.. rubric::  ``fitmultimodel``

- |enhancement| Start points are now spread over constrained parameter space grid instead of being randomly initiated (:pr:`22`).

.. rubric::  ``deerload`` 

- |fix| Now returns the time axis in microseconds instead of nanoseconds (:pr:`21`).
- |fix| The bug appearing when loading certain BES3T files has been fixed (:pr:`14`).

.. rubric::  ``fitregmodel``

- |enhancement| Now returns the fitted dipolar signal in the ``FitResult`` output

.. rubric::  ``correctscale``

- |fix| The parameter fit ranges have been adjusted.


----------------------------------------

Release ``v0.10.0`` - August 2020
--------------------------------------

As of this version, DeerLab is based on Python in contrast to older versions based on MATLAB found `here <https://github.com/JeschkeLab/DeerLab-Matlab>`_.

.. rubric:: Overall changes

- |api| The following functions have been deprecated due to limited usability or due to functionality overlap with other DeerLab functions: ``aptkernel``, ``backgroundstart``, ``fitbackground``, ``paramodel``, and ``time2freq``. 

- |feature| All fit functions now return a single ``FitResult`` output which will contain all results. 

- |feature| All functions are now compatible with non-uniformly increasing distance axes. 

- |feature| All fit functions are completely agnostic with respect of the absolute values of the signal amplitude. This is automatically fitted by all function and returned as part of the results.

- |feature| Uncertainty quantification for all fit functions is returned as a ``UncertQuant`` object from which confidence intervals, parameter distributions, etc. can be generated generalizing the uncertainty interface for all DeerLab. Uncertainty can now be propagated to arbitrary functions.

.. rubric:: ``fitparamodel``

- |enhancement| The functionality has been streamlined. Function now fits arbitrary parametric models using non-linear least-squares without consideration of whether it is a time-domain or distance-domain model. The models no longer need to take two inputs (axis+parameters) and now only take the parameters as input. 

.. rubric:: ``fitregmodel``

- |fix| Goodness-of-fit estimators are now computed using the proper estimation the degrees of freedom.

.. rubric:: ``fitmultimodel``

- |fix| Added internal measures to avoid situations where one or several components are suppressed by fitting zero-amplitudes making the method more stable. 

.. rubric:: ``uqst``

- |fix| The uncertainty distributions of the parameters are now returned as properly normalized probability density functions.

.. rubric:: ``fftspec``

- |fix| Frequency axis construction has been corrected.

.. rubric:: ``regoperator``

- |feature| Now calculates the numerically exact finite-difference matrix using Fornberg's method.

.. rubric:: ``correctphase``

- |feature| Now can handle 2D-datasets.


