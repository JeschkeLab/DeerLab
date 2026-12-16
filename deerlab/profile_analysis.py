# profile_analysis.py - Likelihood/Objective function

import numpy as np
from scipy.stats import chi2 
from deerlab import fit
from deerlab import noiselevel,UQResult
from deerlab.utils import _ProgressParallel
import warnings 
from tqdm import tqdm
from joblib import delayed
from deerlab.blasthreads import limit_blas_threads

@limit_blas_threads
def profile_analysis(model,y, *args, parameters='all', grids=None, samples=50, noiselvl=None, verbose=False, cores=1, multistart=1, seed=None, **kargs):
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
        one core (no parallelization). Also used for the multistart runs of the full model fit.

    multistart : int scalar or dict, optional
        Multistart of the full model fit, as in ``fit``. Only the full fit runs several starts: the fits along
        the profiles start from its fitted values. The default is ``1`` (a single start).

    seed : int, optional
        Seed of the multistart start points, as in ``fit``.

    kargs : keyword-argument pairs
        Any other keyword-argument pairs to be passed to the ``fit`` function. See the 
        documentation of the ``fit`` function for further details. 

    Returns
    -------
    profuq : dict of :ref:`UQResult`
        Dictionary containing the profile uncertainty quantification for each profiled non-linear model parameter. 
        The respective parameter's results can be accessed via the model parameter name. 
    """

    if noiselvl is None: 
        noiselvl = noiselevel(y)

    # Optimize the whole model to fit the data
    if verbose:
        print(f'Profile analysis routine started.')
        print(f'Performing full model fit...')
    # Only the full fit runs several starts: the fits along the profiles start from its solution
    multistart_options = {} if np.ndim(multistart)==0 and multistart<=1 else dict(multistart=multistart,seed=seed,cores=cores)
    fitresult = fit(model, y, *args, **multistart_options, **kargs)

    # Prepare the statistical threshold function
    threshold_inputs = {'Npoints': len(fitresult.residuals), 'cost': fitresult.cost}

    if parameters=='all':
        parameters = sorted(model._params)
    elif not isinstance(parameters,list):
        parameters = [parameters]

    # Warm start: start the fits along the profiles at the fitted values of the free non-linear
    # parameters, which takes fewer iterations. The original start values are restored at the end.
    par0_original = {}
    if 'par0' not in kargs:
        for name in model._order():
            param = model._params[name]
            if not param.linear and not np.all(param.frozen):
                par0_original[name] = param.par0
                param.par0 = getattr(fitresult,name)
    try:
        uqresults = _profile_parameters(model, y, args, kargs, parameters, fitresult, threshold_inputs, noiselvl, samples, grids, verbose, cores)
    finally:
        for name,value in par0_original.items():
            getattr(model,name).par0 = value
    return uqresults
#===============================================================================

def _profile_parameters(model, y, args, kargs, parameters, fitresult, threshold_inputs, noiselvl, samples, grids, verbose, cores):
    "Profile each of the requested parameters (see ``profile_analysis``)"

    # Loop over all parameters in the model
    uqresults = {}
    for parameter in parameters:

        if np.any(getattr(model,parameter).linear):
            if verbose:
                print(f"Skipping linear parameter '{parameter}'.")
            uqresults[parameter] = None
            continue 

        if getattr(model, parameter).frozen:
            if verbose:
                print(f"Skipping frozen parameter '{parameter}'.")
            uqresults[parameter] = None
            continue

        # Construct the values of the model parameter to profile
        if grids is None: 
            start = np.maximum(getattr(model, parameter).lb, getattr(fitresult,parameter)-10*getattr(fitresult,f'{parameter}Uncert').std)
            stop  = np.minimum(getattr(model, parameter).ub, getattr(fitresult,parameter)+10*getattr(fitresult,f'{parameter}Uncert').std)
            grid = np.linspace(start,stop,samples)
        else:
            grid = grids[parameter]

        if verbose:
            tqdm.write(f"Profiling model parameter '{parameter}':",end='')

        # Calculate the profile objective function for the parameter
        def profile_sample(value):
            # Freeze the model parameter at current value
            getattr(model, parameter).freeze(value)

            # Optimize the rest
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fitresult_ = fit(model, y, *args, **kargs)
            cost = fitresult_.cost
            # Unfreeze the parameter
            getattr(model, parameter).unfreeze()
            return cost
        
        profile = _ProgressParallel(n_jobs=cores,total=len(grid),use_tqdm=verbose)(delayed(profile_sample)(value) for value in grid)

        profile = {'x':np.squeeze(grid),'y':profile}
        uqresults[parameter] = UQResult('profile', data=getattr(fitresult,parameter), profiles=profile, threshold_inputs=threshold_inputs, noiselvl=noiselvl)
        uqresults[parameter].profile = uqresults[parameter].profile[0]
        
    return uqresults
