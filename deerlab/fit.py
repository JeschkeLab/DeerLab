import numpy as np
from deerlab.solvers import snlls
from deerlab.fitresult import FitResult
from deerlab.utils import formatted_table, parse_multidatasets, multistarts
from deerlab.bootstrap_analysis import bootstrap_analysis
from deerlab.blasthreads import limit_blas_threads
from deerlab.classes import UQResult
from sys import stdout
import warnings

from deerlab.model import Model
from copy import copy
#--------------------------------------------------------------------------

def _outerOptimization(fitfcn,penalty_objects,sigma):
    """
    (Private function)

    A method to optimize the fit of a model with penalties.

    This method returns a function that can be used to evaluate the fit of a model with penalties. It takes in the following arguments:

    fitfcn : callable
    The function to be optimized, which takes in a set of parameters and returns a scalar value representing the fit of the model.

    penalty_objects : list of Penalty objects
    A list of penalty objects that define the penalty functions to be applied to the fit function. The list can have up to three penalty objects.

    sigma : numpy.ndarray
    The vector of observation uncertainties to be used in the penalty functions.
    Returns

    fitfcn_ : callable
    A function that can be used to evaluate the fit of a model with penalties. This function takes in a set of parameters and returns a scalar value representing the fit of the model.
    """
    # If there are no penalties
    if len(penalty_objects)==0:
        fitfcn_ = lambda y: fitfcn(y,[None])

    # Otherwise, prepare to solve multiobjective problem 
    elif len(penalty_objects)==3:
        thirdfcn = lambda y,*param: penalty_objects[2].optimize(lambda weight: fitfcn(y,[*param,weight]),y,sigma)[1]
        secondfcn = lambda y,*param: penalty_objects[1].optimize(lambda weight: fitfcn(y,[*param,weight,thirdfcn(y,*param,weight)]),y,sigma)[1]
        fitfcn_ = lambda y: penalty_objects[0].optimize(lambda weight: fitfcn(y,[weight,secondfcn(y,weight),thirdfcn(y,weight,secondfcn(weight))]),y,sigma)[0]

    elif len(penalty_objects)==2:
        secondfcn = lambda y,*param: penalty_objects[1].optimize(lambda weight: fitfcn(y,[*param,weight]),y,sigma)[1]
        fitfcn_ = lambda y: penalty_objects[0].optimize(lambda weight: fitfcn(y,[weight,secondfcn(y,weight)]),y,sigma)[0]

    elif len(penalty_objects)==1:
        fitfcn_ = lambda y: penalty_objects[0].optimize(lambda weight: fitfcn(y,[weight]),y,sigma)[0]
    else: 
        raise RuntimeError('The fit() function can only handle up to three penalties.')

    return fitfcn_

#--------------------------------------------------------------------------
def _print_fitresults(fitresult,model):
    """
    (Private function)

    Construct summary table of fit results to print
    
    This helper method takes the output of a model fit and constructs a
    summary table of the goodness-of-fit statistics, along with the 
    hyperparameters of the model (if any). The method is intended to be used
    to print the results of the model fit.
    
    Parameters
    ----------
    fitresult : ``FitResult`` object
        Result of a model fit.
        
    model : ``Model`` object
        Model object instance used for the fit.
        
    Returns
    -------
    table_string : str
        A string containing the summary table of the fit results.
    """

    #-----------------------------------------------------
    def colortxt(str, color, spaces, is_tty=stdout.isatty()):
        """
        (Private function)

        Helper method that applies ANSI codes to add colors to the text
        in a terminal. 

        Parameters
        ----------
        str : str 
            The string to be colored.
        color : str
            The color to be applied to the text. It can be 'red', 'yellow', or 'white'.
        spaces : int
            The number of spaces to add to the beginning and end of the string.
        is_tty : bool
            A boolean value indicating whether the output is a terminal or not.
            If it is not a terminal, the method simply returns the string without
            applying any coloring.

        Returns
        -------
        colored_str : str
            Colored string.
        """
        if color=='red': color = '\033[91m'
        if color=='yellow': color = '\033[93m'
        if color=='white': color = ''
        if is_tty:
            return str
        else: 
            return f"{color}" +" "*spaces + f"{str}"+" "*spaces + "\033[00m" 
    #-----------------------------------------------------

    # Start printout string
    string = ''
    # Get number of models in the fit
    modelfits = fitresult.model
    if not isinstance(modelfits,list):
        modelfits = [modelfits]
    Ndatasets = len(modelfits)

    # Construct table of goodness-of-fit statistics
    table = []
    table.append([f'Dataset','Noise level','Reduced 𝛘2','Residual autocorr.','RMSD']) # Header
    alignment = ['^','^','^','^','^'] # Tab alignment
    stats = np.atleast_1d(fitresult.stats)
    noiselevels = np.atleast_1d(fitresult.noiselvl)
    for n in range(Ndatasets):
        noiselvl = noiselevels[n]
        chi2red = stats[n]['chi2red']
        rmsd = stats[n]['rmsd']
        autocorr = stats[n]['autocorr']
        # Use colored text to warn of very poor fits
        autocorrcolor = lambda str: colortxt(str,'white',7)
        if autocorr>0.5 and autocorr<1:
            # Relatively acceptable autocorrelations (yellow)
            autocorrcolor = lambda str: colortxt(str,'yellow',7)
        elif autocorr>1:
            # Worrisome autocorrelations (red)
            autocorrcolor = lambda str: colortxt(str,'red',7)
        chicolor = lambda str: colortxt(str,'white',3)
        # Standard deviation of reduced 𝛘2 statistic's uncertainty (Gaussian limit)
        chi2red_sigma = np.sqrt(2/len(modelfits[n]))*3 
        if abs(1-chi2red)>3*chi2red_sigma and abs(1-chi2red)<6*chi2red_sigma:
            # Poor case (yellow), 𝛘2 exceeds thrice the expected uncertainty 
            chicolor = lambda str: colortxt(str,'yellow',3)
        elif abs(1-chi2red)>6*chi2red_sigma:
            # Horrible case (red), 𝛘2 exceeds six times the expected uncertainty 
            chicolor = lambda str: colortxt(str,'red',3)
        # Convert numbers to well-formatted strings
        noiselvl,chi2red,autocorr,rmsd = [f'{var:.3f}' if var<1e3 or var>1e-3 else f'{var:.2e}' for var in [noiselvl,chi2red,autocorr,rmsd]] 
        table.append([f'#{1+n}',noiselvl,chicolor(chi2red),autocorrcolor(autocorr),rmsd])
    # Add auto-formatted table string
    string += 'Goodness-of-fit: \n'
    string += formatted_table(table,alignment) + '\n'

    # Construct table of model hyperparameters
    hasregularization = fitresult.regparam!=0
    haspenalties = fitresult.penweights
    if hasregularization or haspenalties:
        string += 'Model hyperparameters: \n'
        tags,values,alignment = [],[],[]
        # If regularization was used, add regularization parameter
        if hasregularization:
            alignment.append('^')
            tags.append('Regularization parameter')      
            regparam = fitresult.regparam
            if regparam is None: regparam = 0  
            values.append(regparam) 
        # If additional penalties were used, add their weights
        if haspenalties:
            for n,penweight in enumerate(fitresult.penweights):
                alignment.append('^')
                tags.append(f'Penalty weight #{n+1}')        
                values.append(penweight) 
        # Format the values
        values = [f'{var:.3f}' if var<1e3 and var>1e-3 else f'{var:.2e}' for var in values] 
        table = [tags,values] 
        # Add to the table
        string += formatted_table(table,alignment) + '\n'

    # Construct table of model parameters fits
    table = []
    table.append([f'Parameter','Value','95%-Confidence interval','Unit','Description']) # Header
    alignment = ['<','<','<','^','<'] # Alignment
    for param in model._order():
        if model._params[param].size==1:
            if np.any(getattr(model,param).frozen): 
                # If parameter is frozen, print just the value
                value = getattr(model,param).value
                try:
                    if isinstance(value, (list, tuple, np.ndarray)): value = value[0]
                except: pass
                value = f'{value:.3f}' if abs(value)<1e3 and abs(value)>1e-3 else f'{value:.2e}'
                ci = '(frozen)'
            else:
                # If parameter is scalar, report values and CIs
                value = getattr(fitresult,param)
                if getattr(fitresult,param+'Uncert').type == 'void':
                    ci = ''
                else:
                    ci_lower,ci_upper = getattr(fitresult,param+'Uncert').ci(95)
                    value,ci_lower,ci_upper = [f'{var:.3f}' if abs(var)<1e3 and abs(var)>1e-3 else f'{var:.2e}' for var in [value,ci_lower,ci_upper]]
                    ci = f'({ci_lower},{ci_upper})'
        else:
            # If parameter is vectorial, print just dots
            value = '...'
            ci = '(...,...)'
        unit = str(getattr(model,param).unit)
        description = str(getattr(model,param).description)
        table.append([f'{param}',value,ci,unit,description])
    # Add auto-formatted table string
    string += 'Model parameters: \n'
    string += formatted_table(table,alignment)
    string += '\n'
    return string
#--------------------------------------------------------------------------

def _insert_snlls_optionals_docstrings():
    """
    (Private decorator)
    
    A decorator that takes a function ``func` as input and replaces the 
    string ``'snlls_keyargs_docstrings'`` in the function's docstring with
    the optional keyword arguments documentation for the ``snlls.py`` 
    function. This is done by splitting the ``snlls.py`` docstring into 
    paragraphs, filtering out paragraphs that are already included in the
    outer function's docstring, and concatenating the remaining paragraphs.
    The resulting string is then inserted into ``func``'s docstring and 
    the modified function is returned. This allows for the optional keyword
    arguments documentation to be easily updated in the docstring of any 
    function that uses the ``snlls.py`` function.
    """
    # Get the documentation for the optional keyword arguments in snlls.py also used by fit()
    text = snlls.__doc__
    text = text.split('\n\n')
    # Exclude arguments already set by the outer function
    exclude = ['lb','ub','lbl','ubl','subsets','lin_frozen','nonlin_frozen','regparam','reg','regparamrange', 'extrapenalty', 'multistart', 'cores', 'seed']
    paragraphs = [s for s in text if not any(e in s for e in exclude)]
    # Concatenate the arguments
    snlls_keyargs_docs = ''
    for paragraph in paragraphs: 
        # Only keep optional keyword arguments
        if 'optional' in paragraph:
            snlls_keyargs_docs += paragraph + '\n' 

    def decorator(func):
        func.__doc__ = func.__doc__.replace('snlls_keyargs_docstrings',snlls_keyargs_docs)
        return func
    return decorator

#==============================================================================================
def _nonlinear_names(model):
# ===========================================================================================
    "Names of the elements of the non-linear parameter vector (``name[i]`` for the elements of a vector parameter)."
    layout = model._layout()
    names = [None]*model.Nnonlin
    for name in model._order():
        if not model._params[name].linear:
            positions = range(model.Nnonlin)[layout[name]]
            for i,position in enumerate(positions):
                names[position] = name if len(positions)==1 else f'{name}[{i}]'
    return names
# ===========================================================================================

def _multistart_starts(model,constants,multistart,par0,lb,ub,frozen,seed):
    """
    (Private function)

    Start points of a multistart fit, one row per start, the first row being ``par0``, or ``None``
    for a single start. ``multistart`` is a number of starts, or a dictionary with either ``starts``
    and ``parameters`` (Latin hypercube sample of the named parameters) or ``grids`` (full grid of
    the given values of the named parameters). Unselected parameters stay at ``par0``.

    Positions on the distance axis (e.g. a mean distance) are sampled only within the range of the
    distance axis r: a distribution feature outside r adds nothing to the signal, and a fit started
    there can stall. The bounds of the fit are not changed.
    """
    if multistart is None:
        return None
    if isinstance(multistart,dict):
        unknown = set(multistart) - {'starts','parameters','grids'}
        if unknown:
            raise KeyError(f"Unknown multistart option(s) {sorted(unknown)}. Use 'starts' and 'parameters', or 'grids'.")
        grids = multistart.get('grids')
        if grids is not None and ('starts' in multistart or 'parameters' in multistart):
            raise ValueError("Multistart 'grids' cannot be combined with 'starts' or 'parameters'.")
        nstarts = multistart.get('starts',1)
        parameters = list(grids.keys()) if grids is not None else multistart.get('parameters','all')
    elif np.ndim(multistart)==0:
        nstarts, parameters, grids = multistart, 'all', None
    else:
        raise TypeError("multistart must be a number of starts or a dictionary.")
    if grids is None and nstarts<=1:
        return None

    # Non-linear parameters to vary and their positions in the non-linear parameter vector
    layout = model._layout()
    nonlinear = [name for name in model._order() if not model._params[name].linear]
    if isinstance(parameters,str) and parameters=='all':
        names, explicit = [name for name in nonlinear if not np.any(model._params[name].frozen)], False
        # Dipolar models: only the parameters of the distance distribution. Random start values of the
        # experiment and background parameters (reftime, mod, conc, ...) lead to unphysical minima.
        roles = [getattr(model._params[name],'_dipolar_role',None) for name in names]
        if any(role is not None for role in roles):
            names = [name for name,role in zip(names,roles) if role=='distribution']
            if len(names)==0:
                raise ValueError("The distance distribution of this model has no free non-linear parameters to vary. "
                                 "Name the parameters to vary in multistart, e.g. multistart={'starts':10,'parameters':['mod']}.")
    else:
        names, explicit = ([parameters] if isinstance(parameters,str) else list(parameters)), True
        for name in names:
            if name not in model._params:
                raise KeyError(f"The model has no parameter '{name}'.")
            if model._params[name].linear:
                raise ValueError(f"The linear parameter '{name}' cannot be selected for multistart: linear parameters are solved exactly for each start.")
            if np.any(model._params[name].frozen):
                raise ValueError(f"The frozen parameter '{name}' cannot be selected for multistart.")

    # Sampling range: the bounds, narrowed to the range of the distance axis for distance positions
    lb_sample, ub_sample = np.array(lb,dtype=float), np.array(ub,dtype=float)
    r = getattr(model,'r',None)
    for (constant_name,_),constant in zip(model._constants,constants):
        if constant_name=='r':
            r = constant
    if r is not None and np.size(r)>1:
        for name in nonlinear:
            if getattr(model._params[name],'_distance_position',False):
                position = layout[name]
                lower = np.maximum(lb_sample[position],np.min(r))
                upper = np.minimum(ub_sample[position],np.max(r))
                if np.all(lower<upper):
                    lb_sample[position], ub_sample[position] = lower, upper

    par0 = np.array(par0,dtype=float)
    if grids is not None:
        select, values = [], []
        for name in names:
            if model._params[name].size>1:
                raise ValueError(f"A multistart grid cannot be given for the vector parameter '{name}'.")
            grid = np.atleast_1d(np.asarray(grids[name],dtype=float))
            if np.any(grid<lb[layout[name].start]) or np.any(grid>ub[layout[name].start]):
                raise ValueError(f"The multistart grid of '{name}' is outside of its bounds.")
            select.append(layout[name].start)
            values.append(grid)
        return multistarts(None,par0,lb_sample,ub_sample,select=select,grids=values)

    select = np.concatenate([np.arange(layout[name].start,layout[name].stop) for name in names]).astype(int) if names else np.array([],dtype=int)
    finite = np.isfinite(lb_sample[select]) & np.isfinite(ub_sample[select])
    if explicit and not np.all(finite):
        unbounded = [name for name in names if not np.all(np.isfinite(lb_sample[layout[name]]) & np.isfinite(ub_sample[layout[name]]))]
        raise ValueError(f"The multistart parameter(s) {unbounded} have an infinite bound. Set finite bounds or give a grid.")
    return multistarts(int(nstarts),par0,lb_sample,ub_sample,select=select[finite],seed=seed)
#==============================================================================================

#==============================================================================================
@limit_blas_threads
@_insert_snlls_optionals_docstrings()
def fit(model_, y, *constants, par0=None, penalties=None, bootstrap=0, noiselvl=None, mask=None, weights=None,
                regparam='aic',reg='auto',regparamrange=None, multistart=1, cores=1, seed=None, bootcores=None, **kwargs):
    r"""
    Fit the model(s) to the dataset(s)

    Fit the input model to the data ``y`` via one of the three following approaches: 
    
    - Non-linear least-squares 
    - Regularized linear-least-squares 
    - Separable non-linear least-squares 

    The most appropiate solver is chosen automatically based on the model structure. 

    Parameters
    ----------
    model : :ref:`Model`
        Model object. 

    y : array_like 
        Data to be fitted. 

    par0 : array_like, optional 
        Value at which to initialize the parameter at the start of a fit routine. 
        Must be specified if not defined in the model. Otherwise, it overrides the definition in the model. 

    penalties: callable or list thereof, optional
        Custom penalty function(s) to impose upon the solution. A single penalty must be specified as a callable function. 
        Multiple penalties can be specified as a list of callable functons. Each function must take two inputs, a vector of non-linear parameters
        and a vector of linear parameters, and return a vector to be added to the residual vector (``pen = fcn(pnonlin,plin)``).  
        The square of the penalty is computed internally.

    bootstrap : scalar, optional,
        Bootstrap samples for uncertainty quantification. If ``bootstrap>0``, the uncertainty quantification will be 
        performed via the boostrapping method with based on the number of samples specified as the argument.
    
    multistart : int scalar or dict, optional
        Multi-start search for the global minimum. The fit is run from several start points of the non-linear
        parameters, and the best fit is returned. The first start point is always ``par0``, so a multistart fit is
        never worse than a single fit. Linear parameters are not sampled: they are solved exactly for each start.

        * an integer ``n`` - ``n`` start points, the others drawn as a Latin hypercube sample of all unfrozen
          non-linear parameters with finite bounds. For dipolar models (see ``dipolarmodel``), only the parameters of
          the distance distribution are varied: random start values of experiment and background parameters, such as
          ``reftime``, ``mod`` or ``conc``, mostly lead to unphysical minima and slow fits.
        * ``{'starts': n, 'parameters': names}`` - as above, varying only the named parameter(s) (a name, a list of
          names, or ``'all'``, the default as above). The other parameters stay at their start values.
        * ``{'grids': {name: values, ...}}`` - the start points are ``par0`` plus the full grid of the given values.

        Parameters that place a distance distribution on the distance axis (e.g. ``mean``, ``center``, ``location``)
        are sampled only within the range of the distance axis ``r``. The runs after the first stop after 20 times the
        function evaluations of the first (at least 200). A run that fails with an error is skipped with a
        warning. With penalties, all starts are run at the first penalty weight, and the other weights start from the
        start point of the best run. Cannot be combined with ``bootstrap``. The results of all runs are returned in
        ``multistart``. The default is ``1`` (a single start).

    cores : scalar, optional
        Number of CPU cores/processes for running the multistart fits or the bootstrap samples in parallel. If
        ``cores=1`` no parallel computing is used. If ``cores=-1`` all available CPUs are used. The default is one
        core (no parallelization).

    seed : int scalar, optional
        Seed of the random numbers: the multistart start points and the bootstrap samples. By default, the
        multistart start points use a fixed seed, and the bootstrap samples use NumPy's global random generator
        (``np.random.seed``).

    bootcores : scalar, optional
        Deprecated: use ``cores``.

    reg : boolean or string, optional
        Determines the use of regularization on the solution of the linear problem.
        
        * ``'auto'`` - Regularize if the problem is ill-conditioned and the model has a vector of linear parameters (e.g. a non-parametric distance distribution). Models with only scalar linear parameters (e.g. the amplitudes of parametric distributions) are regularized only if ``regop`` or a value of ``regparam`` is given.
        * ``True`` - Forces regularization regardless of the condition number
        * ``False`` - Disables regularization regardless of the condition number

        The default regularization operator (second-order differences) has no rows for fewer than three linear parameters. It then penalizes nothing, so even ``reg=True`` gives no regularization unless ``regop`` is given.

        The default is ``'auto'``.

    regparam : string or float scalar, optional
        Method for the automatic selection of the optimal regularization parameter:

        * ``'lr'`` - L-curve minimum-radius method (LR)
        * ``'lc'`` - L-curve maximum-curvature method (LC)
        * ``'cv'`` - Cross validation (CV)
        * ``'gcv'`` - Generalized Cross Validation (GCV)
        * ``'rgcv'`` - Robust Generalized Cross Validation (rGCV)
        * ``'srgcv'`` - Strong Robust Generalized Cross Validation (srGCV)
        * ``'aic'`` - Akaike information criterion (AIC)
        * ``'bic'`` - Bayesian information criterion (BIC)
        * ``'aicc'`` - Corrected Akaike information criterion (AICC)
        * ``'rm'`` - Residual method (RM)
        * ``'ee'`` - Extrapolated Error (EE)
        * ``'ncp'`` - Normalized Cumulative Periodogram (NCP)
        * ``'gml'`` - Generalized Maximum Likelihood (GML)
        * ``'mcl'`` - Mallows' C_L (MCL)
        
        The regularization parameter can be manually specified by passing a scalar value
        instead of a string. The default ``'aic'``.

    regparamrange : array_like, optional 
        Search range for the optimization of the regularization parameter. Must be specified as a list ``[regparam_lb, regparam_ub]`` 
        with the lower/upper boundaries of the regularization parameter. The default range is ``[1e-8, 1e3]``. 

    regop : 2D array_like, optional
        Regularization operator matrix, the default is the second-order differential operator.

    alphareopt : float scalar, optional
        Parameter change threshold for reoptimizing the regularization parameter (relative for parameters with magnitude above 1, absolute below)
        when using a selection method, the default is ``1e-3``.

    nnlsSolver : string, optional
        Solver used to solve a non-negative least-squares problem (if applicable):

        * ``'qp'`` - Optimization of the NNLS problem using the ``quadprog`` package. Only Python <= 3.10.
        * ``'cvx'`` - Optimization of the NNLS problem using the ``cvxopt`` package.
        * ``'fnnls'`` - Optimization using the fast NNLS algorithm.
        
        The default is ``'cvx'``.

    snlls_keyargs_docstrings

    Returns
    -------
    :ref:`FitResult` with the following fields defined:
    <parameter_name> : :ref:`Parameter`
        Fitted value of the <parameter_name> model parameter.
    <parameter_name>Uncert : :ref:`UQResult`
        Uncertainty quantification of the <parameter_name> model parameter.
    param : ndarray
        Fitted parameter vector ordered according to the model parameter indices.
    paramUncert : :ref:`UQResult`
        Uncertainty quantification of the parameter vector ordered according to the model parameter indices.
    paramlist : list
        List of the fitted parameter names ordered according to the model parameter indices.
    model : ndarray
        Fitted model response.   
    modelUncert : :ref:`UQResult`
        Uncertainty quantification of the fitted model response.
    regparam : scalar
        Regularization parameter value used for the regularization of the linear parameters.
    penweights : scalar or list thereof 
        Penalty weight value(s) used for the penalties specified through ``penalties``.
    stats : dict
        Goodness of fit statistical estimators

        * ``stats['chi2red']`` - Reduced \chi^2 test
        * ``stats['r2']`` - R^2 test
        * ``stats['rmsd']`` - Root-mean squared deviation (RMSD)
        * ``stats['aic']`` - Akaike information criterion
        * ``stats['aicc']`` - Corrected Akaike information criterion
        * ``stats['bic']`` - Bayesian information criterion
    cost : float
        Value of the cost function at the solution.
    noiselvl : ndarray
        Estimated or user-given noise standard deviations of the individual datasets.
    """

    if bootcores is not None:
        warnings.warn("The 'bootcores' argument is deprecated. Use 'cores' instead.", FutureWarning, stacklevel=3)
        if cores!=1 and cores!=bootcores:
            raise ValueError("Give 'cores' only: 'bootcores' is deprecated and has a different value.")
        cores = bootcores

    if not isinstance(model_,Model):
        raise TypeError('The input model must be a valid deerlab.Model object.')
    else:
        # Copy with its own parameters: parameters may be added below without changing the input model
        model = copy(model_)

    required = len(model._constants)
    if len(constants)!=required: 
        raise SyntaxError(f'The input model requires {required} constant(s) to be specified. Specify them via fit(model,y,*constants).')
    # Keep the constants as separate arrays: they can have different lengths
    constants = [np.atleast_1d(constant) for constant in constants]

    if model.Nlin==0:
        model.addlinear('scale',lb=-np.inf,ub=np.inf,description='Scaling factor')

    normalization = False
    normfactor_keys = []
    for key in model._order():
        param = model._params[key]
        if np.all(param.linear):
            if param.normalization is not None:
                normfactor_key = f'{key}_scale'
                normfactor_keys.append(normfactor_key)
                model.addnonlinear(normfactor_key,lb=-np.inf,ub=np.inf,par0=1,description=f'Normalization factor of {key}')
                getattr(model,normfactor_key).freeze(1)
                normalization = True

    # Get boundaries and conditions for the linear and nonlinear parameters
    # (the non-linear parameters come first in the parameter vector)
    def _split_linear(attribute):
        vector = model._vector(attribute)
        return vector[model.Nnonlin:], vector[:model.Nnonlin]
    ubl,ub = _split_linear('ub')
    lbl,lb = _split_linear('lb')
    frozenl,frozen = _split_linear('frozen')
    valuesl,values = _split_linear('value')

    # Check the initial conditions and whether they are defined
    if par0 is None:
        _,par0 = _split_linear('par0')
    if np.any(par0==None):
        raise RuntimeError(f"It appears some start values (par0) have not been specified. Either specify them in the model definition or using the keyword.")

    linfrozen = np.full(model.Nlin,None)
    linfrozen[frozenl] = valuesl[frozenl]
    nonlinfrozen = np.full(model.Nnonlin,None)
    nonlinfrozen[frozen] = values[frozen]

    if len(linfrozen)==0: linfrozen = [1]

    if type(y) is not list: y = [y]
    ysplit = y.copy()
    y, _, weights, mask, ysubsets, noiselvl = parse_multidatasets(y, None, weights, noiselvl, precondition=False, masks=mask)
    sigmas = np.concatenate([np.full_like(yset,sigma) for sigma,yset in zip(noiselvl,ysplit)])


    if model.Nlin==0 and model.Nnonlin==0:
        raise AssertionError(f'The model has no parameters to fit.')    

    # Indices of each parameter in the fitted parameter vector
    layout = model._layout()
    param_idx = [np.arange(position.start,position.stop) for position in layout.values()]  

    # If there are penalties in the model
    if penalties is not None:
        if not hasattr(penalties, '__iter__'): 
            penalties = [penalties]
        penaltyfcns = []
        for penalty in penalties:
            # Determine the indices of the subset of parameters the model depends on (scalar index for scalar parameters)
            subsets = [layout[param] if model._params[param].size>1 else layout[param].start for param in penalty.signature]
            # Adapt the signature of penaltyfcn for snlls (default arguments bind this penalty, not the last one)
            penaltyfcns.append(lambda pnonlin,plin,weight,penalty=penalty,subsets=subsets: penalty.penaltyfcn(weight,*[np.concatenate([pnonlin,plin])[subset] for subset in subsets]))

        # Prepare the penalties to input to snlls
        extrapenalties = lambda weights: [lambda nonlin,lin,penaltyfcn=penaltyfcn,weight=weight: penaltyfcn(nonlin,lin,weight) for penaltyfcn,weight in zip(penaltyfcns,weights)]
    else: 
        # If there are no penalties in the model
        penalties = []
        extrapenalties = lambda *_: None

    # With reg='auto', regularize only if there is a vector of linear parameters (non-parametric model) or the user gave a regularization parameter or operator
    nonparametric = any(model._params[key].linear and model._params[key].size>1 for key in model._order())
    requested = kwargs.get('regop') is not None or not isinstance(regparam,str)
    if isinstance(reg,str) and reg=='auto' and not nonparametric and not requested:
        reg = False

    # Multistart start points (None for a single start)
    starts = _multistart_starts(model,constants,multistart,par0,lb,ub,frozen,seed)
    if starts is not None and bootstrap>0:
        raise ValueError('Multistart cannot be combined with bootstrap: each bootstrap sample would rerun every start. '
                         'Run the multistart fit first, then bootstrap from its result, e.g. fit(model, y, par0=result.multistart.nonlin[result.multistart.best], bootstrap=...).')

    # Prepare the separable non-linear least-squares solver
    Amodel_fcn = lambda param: model._fcn(constants,param)
    # Start values of the non-linear parameters (replaced by the fitted values for the bootstrap samples)
    par0_fit = par0
    multistart_results = None
    def fitfcn(y,penweights):
        nonlocal par0_fit, starts, multistart_results
        result = snlls(y, Amodel_fcn, par0_fit, lb=lb, ub=ub, lbl=lbl, ubl=ubl, mask=mask, weights=weights,
                                                subsets=ysubsets, lin_frozen=linfrozen, nonlin_frozen=nonlinfrozen,
                                                regparam=regparam, reg=reg, regparamrange=regparamrange, noiselvl=noiselvl,
                                                extrapenalty=extrapenalties(penweights), modeluq=True,
                                                multistart=starts if starts is not None else 1, cores=cores, **kwargs)
        if starts is not None:
            # Only the first fit runs all starts. The later ones (other penalty weights) run a single start from
            # the start point of the best run: a cold fit from the same point for every weight, so that the
            # selection criterion of the penalty weight is not shifted by warm starts.
            multistart_results = result.multistart
            multistart_results['names'] = _nonlinear_names(model)
            par0_fit = multistart_results['par0'][multistart_results['best']]
            starts = None
        # Keep the penalty weights this fit was run with
        result._penweights = penweights
        return result

    # Prepare outer optimization of the penalty weights, if necessary
    fitfcn = _outerOptimization(fitfcn,penalties,sigmas)

    # Run the fitting algorithm 
    fitresults = fitfcn(y)
    # Penalty weights of the returned fit
    penweights = list(fitresults._penweights) if len(penalties)>0 else []

    # If requested, perform a bootstrap analysis
    if bootstrap>0:
        # Warm start: the resampled datasets are close to the original one, so start their fits
        # at the fitted non-linear parameters, which takes fewer iterations
        par0_fit = fitresults.nonlin
        def bootstrap_fcn(ysim):
            fit = fitfcn(np.concatenate(ysim))
            if not isinstance(fit.model,list): fit.model = [fit.model]
            return (fit.param,*fit.model)
        # Bootstrapped uncertainty quantification
        if not ('verbose' in kwargs): # Only show boostrap progress bar when verbose is set in kwargs.
            bootstrap_verbose = True
        else:
            bootstrap_verbose = False
            
        param_uq = bootstrap_analysis(bootstrap_fcn,ysplit,fitresults.model,samples=bootstrap-1,noiselvl=noiselvl,cores=cores,seed=seed, verbose=bootstrap_verbose)
        # Include information on the boundaries for better uncertainty estimates
        paramlb = model._vector('lb')
        paramub = model._vector('ub')
        fitresults.paramUncert = UQResult('bootstrap',data=param_uq[0].samples,lb=paramlb,ub=paramub)
        fitresults.param = fitresults.paramUncert.median

        # Get the uncertainty estimates for the model response
        modellb = [np.min(param_uq[n].samples,axis=0) for n in range(1,len(param_uq))]
        modelub = [np.max(param_uq[n].samples,axis=0) for n in range(1,len(param_uq))]
            
        fitresults.model = [param_uq[n].median for n in range(1,len(param_uq))]
        fitresults.modelUncert = [UQResult('bootstrap',data=param_uq[n].samples,lb=modellb[n-1],ub=modelub[n-1]) for n in range(1,len(param_uq))]
        if len(fitresults.model)==1: 
            fitresults.model = fitresults.model[0]
            fitresults.modelUncert = fitresults.modelUncert[0]
    # Get some basic information on the parameter vector
    keys = model._order()

    # Dictionary of parameter names and fitted values
    FitResult_param = {key : fitvalue if len(fitvalue)>1 else fitvalue[0] for key,fitvalue in zip(keys,[fitresults.param[idx] for idx in param_idx])}
    # Dictionary of parameter names and fit uncertainties
    FitResult_paramuq = {f'{key}Uncert': model._getparamuq(fitresults.paramUncert,idx) for key,idx in zip(keys,param_idx)}
    # Dictionary of other fit quantities of interest
    FitResult_dict = {key: getattr(fitresults,key) for key in ['y','mask','param','paramUncert','model','modelUncert','cost','plot','residuals','stats','regparam','regparam_stats','__plot_inputs']}
    _paramlist = keys

    # Enforce normalization of the linear parameters (if needed) for the final output
    FitResult_param_,FitResult_paramuq_ = FitResult_param.copy(),FitResult_paramuq.copy()
    if normalization:
        for key in keys:
            param = model._params[key]
            if key in normfactor_keys:
                param.unfreeze()
            if param.linear:
                if param.normalization is not None:
                    def _scale(x):
                        x = x + np.finfo(float).eps
                        return np.mean(x/param.normalization(x))
                    FitResult_param_[f'{key}_scale'] = _scale(FitResult_param_[key]) # Normalization factor
                    FitResult_param_[key] = param.normalization(FitResult_param_[key]) # Normalized value

                    FitResult_paramuq_[f'{key}_scaleUncert'] = FitResult_paramuq_[f'{key}Uncert'].propagate(_scale,samples=bootstrap)
                    # The normalized value is x/scale, so its bounds are the parameter bounds divided by the scale
                    # (swapped if the scale is negative). Bounds may be given as scalars for the whole vector parameter.
                    scale = FitResult_param_[f'{key}_scale']
                    param_shape = np.shape(np.atleast_1d(FitResult_param_[key]))
                    lb_scaled,ub_scaled = [np.broadcast_to(bound,param_shape)/scale for bound in (param.lb,param.ub)]
                    param_lb,param_ub = np.minimum(lb_scaled,ub_scaled),np.maximum(lb_scaled,ub_scaled)
                    FitResult_paramuq_[f'{key}Uncert'] = FitResult_paramuq_[f'{key}Uncert'].propagate(lambda x: x/scale, lb=param_lb, ub=param_ub,samples=bootstrap) # Normalization of the uncertainty
    if len(noiselvl)==1: 
        noiselvl = noiselvl[0]
    

    # Generate FitResult object from all the dictionaries
    fitresult = FitResult({**FitResult_param_,**FitResult_paramuq_, **FitResult_dict,'penweights':penweights,'noiselvl':noiselvl,'paramlist':_paramlist, '_param_idx':param_idx}) 
    # Results of all multistart runs (with penalties, those of the fit at the first penalty weight)
    if multistart_results is not None:
        fitresult['multistart'] = multistart_results

    # Add background if it is part of the model
    if hasattr(model,'Bmodel'):
        fitresult['bg'] = fitresult.evaluate(model.Bmodel,model.t)
        fitresult['bgUncert'] = fitresult.propagate(model.Bmodel,model.t, samples=bootstrap)

    fitresult._summary = _print_fitresults(fitresult,model)

    return fitresult
#==============================================================================================


