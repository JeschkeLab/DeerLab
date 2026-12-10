# profile_analysis.py - Likelihood/Objective function

import numpy as np
from scipy.stats import chi2 
from deerlab.fit import _prepare_fit, _run_fit, _sample_uq
from deerlab import noiselevel,UQResult
from deerlab.utils import _ProgressParallel
import warnings 
from joblib import delayed
from deerlab.blasthreads import limit_blas_threads, parallel_worker

@limit_blas_threads
def profile_analysis(model,y, *args, parameters='all', grids=None, samples=50, noiselvl=None, verbose=False, cores=1, **kargs):
    r""" 
    Profile likelihood analysis for uncertainty quantification

    This function performs a profile likelihood analysis to estimate the uncertainty 
    of non-linear model parameters. The profile likelihood is defined as the maximum
    likelihood of a model given a fixed value of the parameter of interest. This 
    function allows to specify the model parameters to profile, the number of samples
    to use to estimate the profile function, and the noise level of the datasets.

    Parameters
    ----------
    model : :ref:`Model`
        Model object describing the data. All non-linear model parameters are profiled by default.

    y : array_like or list of array_like
        Experimental dataset(s).

    args : positional arguments
        Any other positional arguments to be passed to the ``fit`` function. See the 
        documentation of the ``fit`` function for further details. 

    parameters : string or list thereof
        Model parameters to profile. If set to ``'all'`` all non-linear parameters in the model are analyzed. 

    samples : integer scalar
        Number of points to take to estimate the profile function. Ignored if ``grids`` is specified.

    grids : dict of array_like
        Grids of values on which to evaluate the profile for each parameter. Must be a dictionary of 
        grids with keys corresponding to the names of the model parameters to be profiled. Overrides the ``samples`` argument.

    noiselvl : float, optional
        Noise level(s) of the datasets. If set to ``None`` it is determined automatically.

    verbose : boolean, optional
        Specifies whether to print the progress of the bootstrap analysis on the 
        command window, the default is false.

    cores : scalar, optional
        Number of CPU cores/processes for parallel computing. If ``cores=1`` no parallel 
        computing is used. If ``cores=-1`` all available CPUs are used. The default is 
        one core (no parallelization).

    kargs : keyword-argument pairs
        Any other keyword-argument pairs to be passed to the ``fit`` function. See the 
        documentation of the ``fit`` function for further details. 

    Returns
    -------
    profuq : dict of :ref:`UQResult`
        Dictionary containing the profile uncertainty quantification for each profiled non-linear model parameter. 
        The respective parameter's results can be accessed via the model parameter name. 

    Notes
    -----
    The fits along each profile start from the grid point closest to the fitted value and walk
    outwards, each fit starting from the solution of the previous grid point. This follows the
    valley of the objective function and takes fewer iterations than starting each fit anew.
    """

    if noiselvl is None: 
        noiselvl = noiselevel(y)

    # Set up the fit once: the full fit and the fits along the profiles are all solves of the same problem
    if verbose:
        print(f'Profile analysis routine started.')
        print(f'Performing full model fit...')
    bootstrap = kargs.pop('bootstrap',0)
    bootcores = kargs.pop('bootcores',1)
    setup = _prepare_fit(model, y, *args, **kargs)
    fitresult = _run_fit(setup, bootstrap=bootstrap, bootcores=bootcores)

    # Prepare the statistical threshold function
    threshold_inputs = {'Npoints': len(fitresult.residuals), 'cost': fitresult.cost}

    if parameters=='all':
        parameters = sorted(model._params)
    elif not isinstance(parameters,list):
        parameters = [parameters]

    # Grids of the profiled parameters
    profile_grids = {}
    for parameter in parameters:

        if np.any(getattr(model,parameter).linear):
            if verbose:
                print(f"Skipping linear parameter '{parameter}'.")
            continue 

        if getattr(model, parameter).frozen:
            if verbose:
                print(f"Skipping frozen parameter '{parameter}'.")
            continue

        # Construct the values of the model parameter to profile
        if grids is None: 
            start = np.maximum(getattr(model, parameter).lb, getattr(fitresult,parameter)-10*getattr(fitresult,f'{parameter}Uncert').std)
            stop  = np.minimum(getattr(model, parameter).ub, getattr(fitresult,parameter)+10*getattr(fitresult,f'{parameter}Uncert').std)
            profile_grids[parameter] = np.linspace(start,stop,samples)
        else:
            profile_grids[parameter] = grids[parameter]

    # Each profile is computed along two chains of grid points, walking up and down from the point
    # closest to the fitted value. The chains are independent, such that they can run in parallel
    # and the result does not depend on the number of cores.
    chains = []
    for parameter,grid in profile_grids.items():
        closest = np.argmin(np.abs(np.squeeze(grid) - getattr(fitresult,parameter)))
        chains.append((parameter, np.arange(closest,len(grid))))
        if closest>0:
            chains.append((parameter, np.arange(closest-1,-1,-1)))

    # Only the costs of the fits along the profiles are used
    uq = _sample_uq(setup.penalties)

    def profile_chain(parameter, indices):
        "Profile objective function at the grid points of a chain, starting from the solution of the full fit"
        grid = profile_grids[parameter]
        nonlin_frozen = setup.nonlinfrozen.copy()
        state = setup.state
        costs = []
        for index in indices:
            # Freeze the profiled parameter at the grid value and optimize the rest
            nonlin_frozen[setup.layout[parameter]] = grid[index]
            setup.solve_settings.update(state=state, nonlin_frozen=nonlin_frozen, uq=uq)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fitresult_ = setup.fitfcn(setup.y)
            state = fitresult_._state
            costs.append(fitresult_.cost)
        return costs

    if verbose and len(profile_grids)>0:
        print(f"Profiling model parameters: {', '.join(profile_grids)}")
    costs = _ProgressParallel(n_jobs=cores,total=len(chains),use_tqdm=verbose)(delayed(parallel_worker(profile_chain,cores))(*chain) for chain in chains)

    # Assemble the profiles
    profiles = {parameter: np.zeros(len(grid)) for parameter,grid in profile_grids.items()}
    for (parameter,indices),chain_costs in zip(chains,costs):
        profiles[parameter][indices] = chain_costs

    uqresults = {}
    for parameter in parameters:
        if parameter not in profile_grids:
            uqresults[parameter] = None
            continue
        profile = {'x':np.squeeze(profile_grids[parameter]),'y':list(profiles[parameter])}
        uqresults[parameter] = UQResult('profile', data=getattr(fitresult,parameter), profiles=profile, threshold_inputs=threshold_inputs, noiselvl=noiselvl)
        uqresults[parameter].profile = uqresults[parameter].profile[0]

    return uqresults
#===============================================================================
