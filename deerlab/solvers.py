# solvers.py - Collection of least-squares solvers

# External dependencies
from dataclasses import dataclass
import numpy as np
import scipy.linalg
from scipy.optimize import least_squares, lsq_linear, nnls
# DeerLab dependencies
import deerlab as dl
from deerlab.classes import UQResult
from deerlab.fitresult import FitResult
from deerlab.blasthreads import limit_blas_threads
from deerlab.utils import multistarts, _hccm_factor, parse_multidatasets, goodness_of_fit, Jacobian
from deerlab.selregparam import _influence_quantities
import time

# Optional NNLS solver packages. cvxopt bundles its own BLAS library (e.g. OpenBLAS on Windows):
# importing it here, with deerlab, loads that library before any fit limits the BLAS threads,
# so that the limit also applies to it from the first fit on.
try:
    import cvxopt as cvx
except ImportError:
    cvx = None
try:
    from quadprog import solve_qp
except ImportError:
    solve_qp = None
try:
    import daqp
except ImportError:
    daqp = None


def timestamp():
# ===========================================================================================
    # Get the seconds since epoch
    secondsSinceEpoch = time.time()
    # Convert seconds since epoch to struct_time
    timeObj = time.localtime(secondsSinceEpoch)
    # get the current timestamp elements from struct_time object i.e.
    return '[%d-%d-%d %d:%d:%d]' % ( timeObj.tm_mday, timeObj.tm_mon, timeObj.tm_year, timeObj.tm_hour, timeObj.tm_min, timeObj.tm_sec)
# ===========================================================================================

# ===========================================================================================
def _check_bounds(lb,ub,par0=None,N=None):
    """
    Boundary conditions parsing and validation
    ==========================================

    Parses the input boundary conditions and determines whether they are correct.
    """
    if par0 is not None:
        N = len(par0)

    if lb is None:
        lb = np.full(N, -np.inf)
    if ub is None:
        ub = np.full(N, np.inf)
    lb, ub = np.atleast_1d(lb, ub)

    # Check that the boundaries are valid
    if par0 is not None:
        if len(lb) != len(par0) or len(ub) != len(par0):
            raise TypeError('The lower/upper bounds and start values must have the same number of elements')
                # Check that the non-linear start values are inside the box constraint
        if np.any(par0 > ub) or np.any(par0 < lb):
            raise ValueError('The start values are outside of the specified bounds.')
    if N is not None:
        if len(lb) != N or len(ub) != N:
            raise TypeError(f'The lower/upper bounds and start values must have {N} elements')
    if np.any(ub < lb):
        raise ValueError('The upper bounds cannot be larger than the lower bounds.')

    # Check if the nonlinear problem is bounded
    isbounded = (not np.all(np.isinf(lb))) or (not np.all(np.isinf(ub)))

    return lb,ub,isbounded
# ===========================================================================================

# ===========================================================================================
def _check_frozen(frozen,N=None,par0=None):
    """
    Frozen parameters parsing and validation 
    ========================================

    Parses the input frozen conditions and determines whether they are correct.
    """
    if par0 is not None:
        N = len(par0)

    if frozen is None: 
        frozen = np.full(N,False)
        xfrozen = np.full(N,None)
    else:
        frozen = np.atleast_1d(frozen.copy())
        xfrozen = frozen.copy()
        frozen[np.where(frozen!=None)[0]] = True
        frozen[np.where(frozen==None)[0]] = False
        frozen = frozen.astype(bool)
    return frozen,xfrozen
# ===========================================================================================


# ==============================================================================================
def _lsqcomponents(V, K, L=None, alpha=0, weights=None):
    """
    Linear least-squares components
    ===============================

    Calculate the components needed for the linear least-squares (LSQ) solvers. 
    """
    
    if weights is None:
        weights = np.ones_like(V)
    else:
        weights = np.atleast_1d(weights)
        
    # Compute components of the LSQ normal equations
    Kw = weights[:,np.newaxis]*K
    Vw = weights*V
    KtK = Kw.T@Kw
    KtV = Kw.T@Vw
    
    # No regularization term -> done
    if L is None:
        return KtK, KtV
    
    # Compute the regularization term
    regterm = L.T@L
    
    KtKreg = KtK + alpha**2*regterm
    
    return KtKreg, KtV
# ==============================================================================================


# ===========================================================================================
def _equilibrate(M):
    """
    Scale the normal-equations matrix M = AᵀA (+ α²LᵀL) to unit diagonal: returns D M D and the scaling d,
    with D = diag(d). This is the matrix of the problem with unit-norm columns of A, so its condition
    number does not depend on the units of the linear parameters.
    """
    d = np.sqrt(np.abs(np.diag(M)))
    d[d==0] = 1 # A zero column stays zero (and singular)
    d = 1/d
    return d[:,np.newaxis]*M*d, d
# ===========================================================================================

# ===========================================================================================
def _solve(M, b):
    """
    Solve the normal equations M x = b (b a vector or a matrix of right-hand sides).

    M = AᵀA (+ α²LᵀL) is symmetric positive semi-definite. It is scaled to unit diagonal (D M D) and
    Cholesky-factorized. If it is numerically singular, i.e. not positive definite or with a reciprocal
    condition number of D M D (LAPACK pocon) below the machine precision, the least-squares (minimum-norm)
    solution is returned instead, e.g. for a zero column of the design matrix.
    NaN or inf values in M propagate to x, so that the optimizer can step back from them.
    """
    if not np.all(np.isfinite(M)) or np.iscomplexobj(M):
        return np.linalg.solve(M, b)
    Ms, d = _equilibrate(M)
    D = d if np.ndim(b)==1 else d[:,np.newaxis]
    potrf, pocon, potrs = scipy.linalg.lapack.get_lapack_funcs(('potrf','pocon','potrs'), (Ms,))
    c, info = potrf(Ms, lower=False, clean=False)
    if info==0:
        rcond, _ = pocon(c, np.linalg.norm(Ms, 1))
    if info!=0 or not rcond >= np.finfo(float).eps:
        return D*np.linalg.lstsq(Ms, D*b, rcond=None)[0]
    x, _ = potrs(c, np.asfortranarray(D*b))
    return D*x
# ===========================================================================================

# ===========================================================================================
def _smallnnls(AtA, Atb):
    """
    Exact NNLS solution for one or two parameters
    =============================================

    Minimizes ``½xᵀ(AᵀA)x − xᵀ(Aᵀb)`` subject to ``x ≥ 0``, i.e. ``‖b − Ax‖²``, by checking the
    KKT conditions of each candidate active set (at most four for two parameters).
    """
    G = np.atleast_2d(AtA)
    h = np.atleast_1d(Atb)
    n = len(h)
    zero = np.zeros(n)
    if n == 1:
        return np.array([h[0]/G[0,0]]) if G[0,0] > 0 and h[0] > 0 else zero

    # Both parameters free: unconstrained minimizer, optimal if non-negative
    det = G[0,0]*G[1,1] - G[0,1]*G[1,0]
    if det > np.finfo(float).eps*G[0,0]*G[1,1]:
        x = np.array([G[1,1]*h[0] - G[0,1]*h[1], G[0,0]*h[1] - G[1,0]*h[0]])/det
        if np.all(x >= 0):
            return x

    # One parameter free, the other at zero: optimal if the gradient of the zero one is non-negative
    candidates = [zero]
    for i in range(2):
        x = zero.copy()
        if G[i,i] > 0 and h[i] > 0:
            x[i] = h[i]/G[i,i]
        j = 1 - i
        if G[j,i]*x[i] - h[j] >= 0:
            return x
        candidates.append(x)

    # Only reached through rounding errors: keep the candidate with the lowest objective
    objective = lambda x: 0.5*x@G@x - h@x
    return min(candidates, key=objective)
# ===========================================================================================

# ===========================================================================================
def _prepare_linear_lsq(A,lb,ub,reg,L,tol,maxiter,nnlsSolver):
    """
    Preparation of linear least-squares 
    ===================================

    Evaluates the conditions of the linear least-squares problem and determines:
    - whether regularization is required
    - the type of boundary constraints
    - optimal linear least-squares solver to use
    """
    Nlin = np.shape(A)[1]

    # Determine whether to use regularization penalty
    if reg == 'auto':
        illConditioned = np.linalg.cond(A) > 10
        includeRegularization  = illConditioned
    else:
        includeRegularization  = reg

    # Check if the nonlinear and linear problems are constrained
    linearConstrained = (not np.all(np.isinf(lb))) or (not np.all(np.isinf(ub)))
    # Check for lower bounds only on the linear solution (e.g. non-negativity)
    lowerBoundedOnly = (np.all(np.isfinite(lb))) and (np.all(np.isinf(ub)))

    # Use an arbitrary axis
    axis = np.arange(Nlin)
    if L is None and includeRegularization: 
        d = np.minimum(2,len(axis))
        L = dl.regoperator(axis,d)
    # An operator without rows (e.g. the default one for fewer than three linear parameters) penalizes nothing
    if includeRegularization and np.shape(L)[0]==0:
        includeRegularization, L = False, None


    # Prepare the linear solver
    # ----------------------------------------------------------
    if not linearConstrained:
        # Unconstrained linear LSQ
        linSolver = _solve
        parseResult = lambda result: result

    elif linearConstrained and not lowerBoundedOnly:
        # Constrained linear LSQ
        linSolver = lambda AtA, Aty: lsq_linear(AtA, Aty, bounds=(lb, ub), method='bvls')
        parseResult = lambda result: result.x

    elif linearConstrained and lowerBoundedOnly:
        # Non-negative or lower-bounded linear LSQ
        if nnlsSolver not in ('daqp','scipy','cvx','qp','fnnls'):
            raise ValueError(f"Unknown nnlsSolver '{nnlsSolver}'. Use 'daqp', 'scipy', 'cvx', 'qp' or 'fnnls'.")
        if Nlin <= 2:
            # One or two parameters (e.g. scale and amplitudes of parametric models): exact solution
            nnls = _smallnnls
        elif nnlsSolver == 'fnnls':
            nnls = lambda AtA, Aty: fnnls(AtA, Aty, tol=tol, maxiter=maxiter)
        elif nnlsSolver == 'cvx':
            nnls = lambda AtA, Aty: cvxnnls(AtA, Aty, tol=tol, maxiter=maxiter)
        elif nnlsSolver == 'qp':
            nnls = lambda AtA, Aty: qpnnls(AtA, Aty)
        elif nnlsSolver == 'daqp':
            nnls = lambda AtA, Aty: daqpnnls(AtA, Aty)
        elif nnlsSolver == 'scipy':
            nnls = lambda AtA, Aty: scipynnls(AtA, Aty)
        if np.all(lb == 0):
            linSolver = nnls
        else:
            # Lower bounds lb (e.g. the amplitude floor of fit): with x = lb + z, the problem is
            # non-negative in z, with the normal equations AtA z = Aty - AtA lb
            linSolver = lambda AtA, Aty: lb + nnls(AtA, Aty - AtA@lb)
        parseResult = lambda result: result
    
    # Ensure correct formatting and shield against float-point errors
    validateResult = lambda result: np.maximum(lb,np.minimum(ub,np.atleast_1d(result)))
    # ----------------------------------------------------------
    return axis, L, linSolver, parseResult, validateResult, includeRegularization
# ===========================================================================================

# ===========================================================================================
def _model_evaluation(ymodels,parfit,paruq,uq,modeluq,yjacobians=None):
    """
    Model evaluation
    ================

    Evaluates the model(s) response(s) at the fitted solution and propagates the uncertainty in the fit
    parameters to the model response. If given, ``yjacobians`` are functions returning the Jacobian of
    each model response, which is then used instead of finite differences.
    """
    modelfit, modelfituq = [],[]
    for n,ymodel in enumerate(ymodels):
        modelfit.append(ymodel(parfit))
        if uq and modeluq:
            jacobian = yjacobians[n]() if yjacobians is not None else None
            modelfituq.append(paruq.propagate(ymodel,jacobian=jacobian))
        else:
            modelfituq.append(UQResult('void'))
    return modelfit, modelfituq
# ===========================================================================================

# ===========================================================================================
def _goodness_of_fit_stats(ys,yfits,noiselvl,nParam,masks):
    """
    Evaluation of goodness-of-fit statistics
    ========================================

    Evaluates a series of statistical criteria for the goodness-of-fit of a list of dataset
    and returns a list of dictionaries with the statistics for each dataset.
    """
    stats = []
    for y,yfit,sigma,mask in zip(ys,yfits,noiselvl,masks):
        Ndof = len(y[mask]) - nParam
        stats.append(goodness_of_fit(y[mask], yfit[mask], Ndof, sigma))
    return stats 
# ===========================================================================================

def _penalty_augmentation(alpha,L,P,type):
# ===========================================================================================
    """ 
    LSQ residual and Jacobian augmentation
    =======================================

    Augments the residual and the Jacobian of a LSQ problem to include the
    regularization penalty. The residual and Jacobian contributions of the 
    specific regularization methods are analytically introduced. 
    """
    # Compute the regularization penalty augmentation for the residual and the Jacobian
    resreg = L@P
    Jreg = L

    # Include regularization parameter
    resreg = alpha*resreg
    Jreg = alpha*Jreg
    if type=='residual':
        return resreg
    if type=='Jacobian':
        return Jreg
# ===========================================================================================

# ===========================================================================================
def _unfrozen_subset(param,frozen,parfrozen):
    param,frozen,parfrozen = np.atleast_1d(param,frozen,parfrozen)
    param = param.tolist()
    # Account for frozen parameters
    param = np.atleast_1d([parfrozen[n] if frozen[n] else param.pop(0) for n in range(len(frozen))])
    return param
# ===========================================================================================

# ===========================================================================================
def _unfrozen_subset_inv(param,frozen):
    param,frozen = np.atleast_1d(param,frozen)
    # Account for frozen parameters
    return np.atleast_1d([param[n] for n in range(len(frozen)) if not frozen[n] ])
# ===========================================================================================


# ===========================================================================================
def _insertfrozen(parfit,parfrozen,frozen):
    _parfit = parfrozen.copy()
    _parfit[~frozen] = parfit
    return _parfit.astype(float)
# ===========================================================================================

# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================


@limit_blas_threads
def snlls(y, Amodel, par0=None, lb=None, ub=None, lbl=None, ubl=None, nnlsSolver='scipy', reg='auto', weights=None, verbose=0,
          regparam='aic', regparamrange=None, multistart=1, regop=None, alphareopt=1e-3, extrapenalty=None, subsets=None,
          ftol=1e-8, xtol=1e-8, max_nfev=1e8, lin_tol=1e-15, lin_maxiter=1e4, noiselvl=None, lin_frozen=None, mask=None,
          nonlin_frozen=None, uq=True, modeluq=False):
    r""" Separable non-linear least squares (SNLLS) solver

    Fits a linear set of parameters `\theta_\mathrm{lin}` and non-linear parameters `\theta_\mathrm{nonlin}`
    by solving the following general penalized separable non-linear least-squares problem: 

    .. math::

        & \quad\quad \min_{\theta_\mathrm{nonlin}} \left\{ \Vert y - A(\theta_\mathrm{nonlin})\theta_\mathrm{lin}(\theta_\mathrm{nonlin}) \Vert^2  + \mathcal{P}(\theta_\mathrm{nonlin},\theta_\mathrm{lin}) \right\} \\
        & \text{with} \\
        & \quad\quad \theta_\mathrm{lin}(\theta_\mathrm{nonlin}) = {\arg\!\min}_{\theta} \left\{ \Vert y - A(\theta_\mathrm{nonlin})\theta \Vert^2 +  \mathcal{R}(\theta) \right\} \\
        & \text{subject to} \\
        & \quad\quad \theta_\mathrm{lb} \leq \theta_\mathrm{nonlin} \leq \theta_\mathrm{ub} \quad\quad \theta_\mathrm{lbl} \leq \theta_\mathrm{lin} \leq \theta_\mathrm{ubl} 

    If the non-linear function `A(\theta_\mathrm{nonlin})` yields an ill-conditioned problem, the solver will include a regularization penalty `\mathcal{R}(\theta)` (Tikhonov by default) 
    with automated selection of the regularization parameter. Additional penalty terms `\mathcal{P}(\theta_\mathrm{nonlin},\theta_\mathrm{lin})` can be included if specified.

    Parameters
    ----------
    y : array_like or list of array_like
        Input dataset(s) to be fitted.
        
    Amodel : callable
        Function taking an array of non-linear parameters and
        returning a matrix array or a list thereof.

    par0 : array_like
        Start values of the non-linear parameters.

    lb : array_like, optional
        Lower bounds for the non-linear parameters, assumed unconstrained if not specified.

    ub : array_like, optional
        Upper bounds for the non-linear parameters, assumed unconstrained if not specified.

    lbl : array_like, optional
        Lower bounds for the linear parameters, assumed unconstrained if not specified.

    ubl : array_like, optional
        Upper bounds for the linear parameters, assumed unconstrained if not specified.

    reg : boolean or string, optional
        Determines the use of regularization on the solution of the linear problem.
        
        * ``'auto'`` - Automatic decision based on the condition number of the non-linear model ``Amodel``.
        * ``True`` - Forces regularization regardless of the condition number
        * ``False`` - Disables regularization regardless of the condition number
        
        The default is ``'auto'``. A regularization operator without rows (e.g. the default one for fewer
        than three linear parameters) penalizes nothing, so there is then no regularization.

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
        Search range for the optimization of the regularization parameter. Must be specified as a list ``[regparam_lb,regparam_ub]`` 
        with the lower/upper boundaries of the regularization parameter. 

    regop : 2D array_like, optional
        Regularization operator matrix, the default is the second-order differential operator.

    extrapenalty: callable or list thereof, optional
        Custom penalty function(s) to impose upon the solution. A single penalty must be specified as a callable function. 
        Multiple penalties can be specified as a list of callable functons. Each function must take two inputs, a vector of non-linear parameters
        and a vector of linear parameters, and return a vector to be added to the residual vector (``pen = fcn(pnonlin,plin)``).  
        The square of the penalty is computed internally.

    alphareopt : float scalar, optional
        Parameter change threshold for reoptimizing the regularization parameter (relative for parameters with magnitude above 1, absolute below)
        when using a selection method, the default is ``1e-3``.

    nnlsSolver : string, optional
        Solver used to solve a non-negative least-squares problem (if applicable):

        * ``'scipy'`` - Lawson–Hanson solver of ``scipy.optimize.nnls`` (see :func:`scipynnls`).
        * ``'daqp'`` - Dual active-set solver of the optional ``daqp`` package (see :func:`daqpnnls`).
        * ``'qp'`` - Goldfarb–Idnani dual solver of the ``quadprog`` package.
        * ``'cvx'`` - Interior-point solver of the ``cvxopt`` package (see :func:`cvxnnls`).
        * ``'fnnls'`` - Fast NNLS algorithm (see :func:`fnnls`).
        
        The default is ``'scipy'``.

    noiselvl : array_like, optional
        Noise standard deviation of the input signal(s), if not specified it is estimated automatically. 

    mask : arrau_like or list thereof, optional
        Array (or list of arrays) containing boolean (True/False) values defining a mask over one or multiple datasets.
        All dataset point with enabled mask values (True) will be acoounted for during the fitting procedure. All disabled
        values (False) will not be inlcuded. This does not affect model evaluation and uncertainty propagation.   

    weights : array_like, optional
        Array of weighting coefficients for the individual signals in global fitting.
        If not specified all datasets are weighted inversely proportional to their noise levels.

    multistart : int scalar, optional
        Number of starting points for global optimization, the default is ``1``.

    xtol : float scalar, optional
        Tolerance for termination by the change of the independent variables. Default is 1e-8. The optimization process is stopped when ``norm(dx) < xtol * (xtol + norm(x))``.
        If set to ``None``, the termination by this condition is disabled.

    ftol : float scalar, optional
        Tolerance for termination by the change of the cost function. Default is 1e-8. The optimization process is stopped when ``dF < ftol*F``, 
        and there was an adequate agreement between a local quadratic model and the true model in the last step.
        If set to ``None``, the termination by this condition is disabled.
        
    max_nfev : float scalar, optional
        Maximum number of function evaluations before the termination. the default is ``1e8``.

    lin_maxiter : float scalar, optional
        Linear solver maximal number of iterations, the default is ``1e4``.

    lin_tol : float scalar, optional
        Linear solver tolerance to decide when a value is defined as a zero, the default is ``1e-15``.

    nonlin_frozen : array_like 
        Values for non-linear parameters to be frozen during the optimization. If set to ``None`` a non-linear parameter 
        will be optimized, if set to a numerical value it will be fixed to it and ignored during the optimization.

    lin_frozen : array_like 
        Values for linear parameters to be frozen during the optimization. If set to ``None`` a linear parameter 
        will be optimized, if set to a numerical value it will be fixed to it and ignored during the optimization.

    uq : boolean, optional
        Enable/disable the uncertainty quantification analysis. Enabled by default.

    modeluq : boolean, optional
        Enable/disable the propagation of the parameter uncertainties to the model's response (can be computationally costly). Disabled by default

    subsets : array_like, optional 
        Vector of dataset subset indices, if the datasets are passed concatenated instead of a list.

    verbose : scalar integer, optional
        Level of verbosity during the analysis:

            * ``0`` : Work silently (default).
            * ``1`` : Display progress including the non-linear least-squares' solver termination report.
            * ``2`` : Display progress including the non-linear least-squares' solver iteration details.
        
        .. caution::

            The verbose output from the non-linear least-squares solver uses a different definition of the cost function than DeerLab.
            DeerLab uses the sum of squares of the residuals divided by the number of data points, whereas the non-linear least-squares solver uses the sum of squares of the residuals divided by 2.

    Returns
    -------
    :ref:`FitResult` with the following fields defined:
    nonlin : ndarray
        Fitted non-linear parameters.
    lin : ndarray
        Fitted linear parameters.
    param : ndarray
        Fitted full parameter set. 
    model : ndarray
        Fitted model.
    nonlinUncert : :ref:`UQResult`
        Uncertainty quantification of the non-linear parameter set.
    linUncert : :ref:`UQResult`
        Uncertainty quantification of the linear parameter set.
    paramUncert : :ref:`UQResult`
        Uncertainty quantification of the full parameter set.
    modelUncert : :ref:`UQResult`
        Uncertainty quantification of the fitted model. Only computed if ``modeluq=True``.
    regparam : scalar
        Regularization parameter value used for the regularization of the linear parameters.
    stats : dict
        Goodness of fit statistical estimators

        * ``stats['chi2red']`` - Reduced \chi^2 test
        * ``stats['r2']`` - R^2 test
        * ``stats['rmsd']`` - Root-mean squared deviation (RMSD)
        * ``stats['aic']`` - Akaike information criterion
        * ``stats['aicc']`` - Corrected Akaike information criterion
        * ``stats['bic']`` - Bayesian information criterion
        * ``stats['autocorr']`` - Autocorrelation based on Durbin–Watson statistic
    success : bool
        Whether or not the optimizer exited successfully.
    cost : float
        Value of the cost function at the solution.
    residuals : ndarray
        Vector of residuals at the solution.
    noiselvl : ndarray
        Estimated or user-given noise standard deviations.
    """

    uq = 'full' if (uq and modeluq) else ('param' if uq else 'none')
    problem = SNLLSProblem(y, Amodel, par0, lb=lb, ub=ub, lbl=lbl, ubl=ubl, nnlsSolver=nnlsSolver, reg=reg,
                           weights=weights, verbose=verbose, regparam=regparam, regparamrange=regparamrange,
                           multistart=multistart, regop=regop, alphareopt=alphareopt, extrapenalty=extrapenalty,
                           subsets=subsets, ftol=ftol, xtol=xtol, max_nfev=max_nfev, lin_tol=lin_tol,
                           lin_maxiter=lin_maxiter, noiselvl=noiselvl, lin_frozen=lin_frozen, mask=mask,
                           nonlin_frozen=nonlin_frozen)
    result, _ = problem.solve(uq=uq)
    return result
# ===========================================================================================


# ===========================================================================================
@dataclass
class SNLLSState:
    r"""
    Solver state at the solution of an SNLLS problem, to start further solves from.

    Currently, a solve started from a state only reuses ``nonlin`` as start values.

    Attributes
    ----------
    nonlin : ndarray
        Fitted non-linear parameters, including the frozen ones.
    lin : ndarray
        Fitted linear parameters.
    regparam : float scalar or None
        Regularization parameter at the solution.
    regparam_bracket : tuple or None
        Search interval of the regularization parameter. Not set yet.
    """
    nonlin: np.ndarray
    lin: np.ndarray
    regparam: float | None = None
    regparam_bracket: tuple | None = None
# ===========================================================================================

# Marks the arguments of SNLLSProblem.solve that default to the problem's set-up
_SETUP = object()

# ===========================================================================================
class SNLLSProblem:
    r"""
    Separable non-linear least-squares (SNLLS) problem, set up once and solved repeatedly.

    The set-up holds everything that depends only on the model and the data layout: the
    design-matrix model, the parameter bounds, the frozen linear parameters, and the linear
    solver and regularization settings. :meth:`solve` then fits datasets with that layout,
    optionally starting from the :class:`SNLLSState` of a previous solve. Repeated fits, such
    as bootstrap samples, profile points or penalty weights, thus skip the set-up.

    ``SNLLSProblem(y, Amodel, ...).solve()`` returns the same result as ``snlls(y, Amodel, ...)``.

    Parameters
    ----------
    y : array_like or list of array_like
        Dataset(s) defining the data layout. :meth:`solve` fits them by default.

    Amodel : callable
        Function taking an array of non-linear parameters and
        returning a matrix array or a list thereof.

    jacobian : string, optional
        Jacobian of the residuals used to optimize the non-linear parameters:

        * ``'2-point'`` - Finite differences of the residuals, each of which solves the linear problem (default).
        * ``'varpro'`` - Exact variable-projection Jacobian (Golub and Pereyra), from finite differences of
          the model alone. Much cheaper, but for models whose linear parameters switch components on and off
          (e.g. amplitudes of parametric distributions), a component switched off (amplitude at its bound)
          has exactly zero derivatives and cannot be recovered. Finite differences are used with ``extrapenalty``.

    Other parameters are those of :func:`snlls`, except ``uq`` and ``modeluq``, which are set per solve.
    """

    @limit_blas_threads
    def __init__(self, y, Amodel, par0=None, lb=None, ub=None, lbl=None, ubl=None, nnlsSolver='scipy', reg='auto',
                 weights=None, verbose=0, regparam='aic', regparamrange=None, multistart=1, regop=None,
                 alphareopt=1e-3, extrapenalty=None, subsets=None, ftol=1e-8, xtol=1e-8, max_nfev=1e8,
                 lin_tol=1e-15, lin_maxiter=1e4, noiselvl=None, lin_frozen=None, mask=None, nonlin_frozen=None,
                 jacobian='2-point'):

        if verbose>0:
            print(f'{timestamp()} Preparing the SNLLS analysis...')

        # Ensure that all arrays are numpy.nparray
        par0 = np.atleast_1d(par0)

        # Settings to parse the datasets passed to solve()
        self._data_settings = dict(weights=weights, noiselvl=noiselvl, masks=mask, subsets=subsets)

        # Parse multiple datsets and non-linear operators into a single concatenated vector/matrix
        y, Amodel, weights, mask, subsets, noiselvl = parse_multidatasets(y, Amodel, weights, noiselvl, masks=mask, subsets=subsets)

        if not callable(Amodel):
            Amatrix = Amodel.copy()
            Amodel = lambda _: Amatrix
            par0 = np.array([])

        if regparamrange is None:
            regparamrange = [1e-8,1e3]

        # Get info on the problem parameters and non-linear operator
        A0 = Amodel(par0)
        if len(np.shape(A0))!=2:
            Amodel_ = Amodel
            Amodel = lambda p: np.atleast_2d(Amodel_(p)).T
            A0 = Amodel(par0)

        if np.shape(A0)[0]!=np.shape(y)[0]:
            raise RuntimeError(f"The number of elements ({np.shape(A0)[0]}) in the model's output does not match the number of elements ({np.shape(y)[0]}) in the data.")
        self._Ny = np.shape(y)[0]

        # Complex-valued data and design matrices are fitted as stacked real and imaginary parts
        self._complexy = np.iscomplexobj(y)
        self._complexA = np.iscomplexobj(A0)
        Amodel__ = Amodel
        if self._complexA:
        # If the design matrix is complex-valued
            def Amodel(p):
                A = Amodel__(p)
                return np.concatenate([A.real,A.imag])
            A0 = np.concatenate([A0.real,A0.imag])
        elif self._complexy:
            # If the design matrix is not complex-valued, but the data is
            Amodel = lambda p: np.concatenate([Amodel__(p),np.zeros_like(A0)])
        self._data = (*self._split_complex(y, weights, mask, subsets), noiselvl)

        Nlin = np.shape(A0)[1]

        # Checks for bounds constraints
        # ----------------------------------------------------------
        lb,ub,nonLinearBounded = _check_bounds(lb,ub,par0=par0)
        lbl,ubl,_ = _check_bounds(lbl,ubl,N=Nlin)
        lin_frozen,lin_parfrozen = _check_frozen(lin_frozen,N=Nlin)
        Nlin_notfrozen = Nlin - np.sum(lin_frozen)

        # Prepare the optimal solver setup for the linear problem
        if Nlin_notfrozen>0:
            A0red = A0[:,~lin_frozen]
            _, L, linSolver, parseResult, validateResult, includeRegularization = _prepare_linear_lsq(A0red,lbl[~lin_frozen],ubl[~lin_frozen],reg,regop,lin_tol,lin_maxiter,nnlsSolver)
        else:
            L, linSolver, parseResult, validateResult = None, None, None, None
            includeRegularization = False

        # Store the set-up
        self._Amodel = Amodel
        self._par0 = par0
        self._lb, self._ub, self._nonLinearBounded = lb, ub, nonLinearBounded
        self._lbl, self._ubl = lbl, ubl
        self._lin_frozen, self._lin_parfrozen, self._Nlin_notfrozen = lin_frozen, lin_parfrozen, Nlin_notfrozen
        self._nonlin_frozen = nonlin_frozen
        self._extrapenalty = self._check_extrapenalty(extrapenalty)
        self._L, self._linSolver, self._parseResult, self._validateResult = L, linSolver, parseResult, validateResult
        self._includeRegularization = includeRegularization
        self._regparam, self._regparamrange, self._alphareopt = regparam, regparamrange, alphareopt
        self._multistart, self._ftol, self._xtol, self._max_nfev = multistart, ftol, xtol, max_nfev
        self._verbose = verbose
        if jacobian not in ('2-point','varpro'):
            raise ValueError("The keyword argument 'jacobian' must be '2-point' or 'varpro'.")
        self._jacobian = jacobian

        if verbose>0:
            print(f'{timestamp()} Preparations completed.')

    #===========================================================================
    @staticmethod
    def _check_extrapenalty(extrapenalty):
        "Validate the penalties and return them as an array, or None without penalties"
        if extrapenalty is None:
            return None
        extrapenalty = np.atleast_1d(extrapenalty)
        for penalty in extrapenalty:
            if not callable(penalty):
                raise TypeError("The keyword argument 'extrapenalty' must be a callable function or a list thereof.")
        return extrapenalty
    #===========================================================================

    #===========================================================================
    def _split_complex(self, y, weights, mask, subsets):
        "Stack the real and imaginary parts of complex-valued problems"
        imagsubsets = []
        if self._complexy:
            # If the data is complex-valued
            for subset in subsets:
                imagsubsets.append(subset + len(y))
            y = np.concatenate([y.real,y.imag])
            weights = np.concatenate([weights,weights])
            mask = np.concatenate([mask,mask])
        elif self._complexA:
            # If the design matrix is complex-valued, but the data is not
            y = np.concatenate([y,np.zeros_like(y)])
            weights = np.concatenate([weights,weights])
            mask = np.concatenate([mask,mask])
        return y, weights, mask, subsets, imagsubsets
    #===========================================================================

    #===========================================================================
    def _parse_data(self, y):
        "Parse dataset(s) with the layout of the problem"
        y, _, weights, mask, subsets, noiselvl = parse_multidatasets(y, None, **self._data_settings)
        if np.shape(y)[0]!=self._Ny:
            raise RuntimeError(f"The number of elements ({np.shape(y)[0]}) in the data does not match the number of elements ({self._Ny}) the problem was set up with.")
        if np.iscomplexobj(y)!=self._complexy:
            raise TypeError("The data must be complex-valued if and only if the data the problem was set up with is.")
        return (*self._split_complex(y, weights, mask, subsets), noiselvl)
    #===========================================================================

    #===========================================================================
    @limit_blas_threads
    def solve(self, y=None, par0=None, state=None, nonlin_frozen=_SETUP, extrapenalty=_SETUP, uq='param'):
        r"""
        Fit dataset(s) with the layout of the problem.

        Parameters
        ----------
        y : array_like or list of array_like, optional
            Dataset(s) to fit. If not specified, the dataset(s) the problem was set up with are fitted.

        par0 : array_like, optional
            Start values of the non-linear parameters. If not specified, the fitted values in ``state``
            are used, or else the start values the problem was set up with.

        state : :class:`SNLLSState`, optional
            State at the solution of a previous solve, to start from.

        nonlin_frozen : array_like or None, optional
            Values of the frozen non-linear parameters (``None`` for parameters to optimize).
            If not specified, those the problem was set up with are used.

        extrapenalty : callable or list thereof or None, optional
            Custom penalty function(s), see :func:`snlls`. If not specified, those the problem was set up with are used.

        uq : string, optional
            Uncertainty quantification:

            * ``'none'`` - No uncertainty quantification.
            * ``'param'`` - Uncertainty of the parameters (default).
            * ``'full'`` - Uncertainty of the parameters and of the model response(s).

        Returns
        -------
        result : :ref:`FitResult`
            Fit result, as returned by :func:`snlls`.

        state : :class:`SNLLSState`
            Solver state at the solution.
        """
        if uq not in ('none','param','full'):
            raise ValueError("The keyword argument 'uq' must be 'none', 'param' or 'full'.")
        modeluq = uq=='full'
        uq = uq!='none'
        verbose = self._verbose

        # Datasets
        if y is None:
            y, weights, mask, subsets, imagsubsets, noiselvl = self._data
        else:
            y, weights, mask, subsets, imagsubsets, noiselvl = self._parse_data(y)

        # Start values
        if par0 is None:
            par0 = state.nonlin if state is not None else self._par0
        par0 = np.atleast_1d(par0)

        # Set-up of the problem
        _Amodel = self._Amodel
        lb,ub,_ = _check_bounds(self._lb,self._ub,par0=par0)
        lbl,ubl = self._lbl,self._ubl
        lin_frozen,lin_parfrozen,Nlin_notfrozen = self._lin_frozen,self._lin_parfrozen,self._Nlin_notfrozen
        L,linSolver,parseResult,validateResult = self._L,self._linSolver,self._parseResult,self._validateResult
        includeRegularization = self._includeRegularization
        regparam,regparamrange,alphareopt = self._regparam,self._regparamrange,self._alphareopt
        extrapenalty = self._extrapenalty if extrapenalty is _SETUP else self._check_extrapenalty(extrapenalty)
        includeExtrapenalty = extrapenalty is not None
        if nonlin_frozen is _SETUP:
            nonlin_frozen = self._nonlin_frozen

        Nnonlin = len(par0)
        Nlin = len(lbl)

        nonlin_frozen,nonlin_parfrozen = _check_frozen(nonlin_frozen,par0=par0)
        Nnonlin_notfrozen = Nnonlin - np.sum(nonlin_frozen)

        lb_red,ub_red,par0_red = [var[~nonlin_frozen] for var in [lb,ub,par0]]

        # Redefine model to take just the unfrozen parameter subset
        Amodel = lambda param: _Amodel(_unfrozen_subset(param,nonlin_frozen,nonlin_parfrozen))

        if includeExtrapenalty:
            extrapenalty_ = [penalty for penalty in extrapenalty]
            # The default argument binds each penalty, not the last one
            extrapenalty = [lambda pnonlin, plin, penalty=penalty: penalty(_unfrozen_subset(pnonlin,nonlin_frozen,nonlin_parfrozen), plin) for penalty in extrapenalty_]

        # Pre-allocate nonlocal variables
        check = False
        regparam_prev = 0
        par_prev = [0]*len(par0_red)
        alpha = None
        xfit = np.zeros(Nlin)
        A_prev = None
        p_last = None


        def linear_problem(y,A,optimize_alpha,alpha):
        #===========================================================================
            """
            Linear problem
            ------------------
            Solves the linear subproblem of the SNLLS objective function via linear LSQ
            constrained, unconstrained, or regularized.
            """

            # If all linear parameters are frozen, do not optimize
            if Nlin_notfrozen==0:
                return lin_parfrozen.astype(float), None

            # Remove columns corresponding to frozen linear parameters
            Ared = A[:,~lin_frozen]
            # Frozen component of the model response
            yfrozen = (A[:,lin_frozen]@lin_parfrozen[lin_frozen]).astype(float)

            # Optimiza the regularization parameter only if needed


            if optimize_alpha:
                linsolver_result = lambda AtA, Aty: parseResult(linSolver(AtA, Aty))
                output = dl.selregparam((y-yfrozen)[mask], Ared[mask,:], linsolver_result, regparam,
                                            weights=weights[mask], regop=L, noiselvl=noiselvl,
                                            searchrange=regparamrange,full_output=True)
                alpha = output[0]
                alpha_stats['alphas_evaled'] = output[1]
                alpha_stats['functional'] = output[2]
                alpha_stats['residuals'] = output[3]
                alpha_stats['penalties'] = output[4]


            # Components for linear least-squares
            AtA, Aty = _lsqcomponents((y-yfrozen)[mask], Ared[mask,:], L, alpha, weights=weights[mask])

            # Solve the linear least-squares problem
            result = linSolver(AtA, Aty)
            result = parseResult(result)
            xfit = validateResult(result)

            # Insert back the frozen linear parameters
            xfit = _insertfrozen(xfit,lin_parfrozen,lin_frozen)

            return xfit, alpha

        #===========================================================================

        def linear_dof(A,alpha):
        #===========================================================================
            """
            Effective number of linear parameters
            -------------------------------------
            Trace of the hat matrix H = Aw (Aw^T Aw + alpha^2 L^T L)^-1 Aw^T of the (regularized)
            linear problem, with Aw the weighted design matrix. Computed as in the selection of the
            regularization parameter, which also handles a numerically singular Aw^T Aw + alpha^2 L^T L.
            Only needed at the solution, for the goodness-of-fit statistics.
            """
            if Nlin_notfrozen==0:
                return 0
            Ared = A[:,~lin_frozen]
            AtA, _ = _lsqcomponents(y[mask], Ared[mask,:], None, 0, weights=weights[mask])
            AtAreg = AtA + alpha**2*(L.T@L) if L is not None else AtA
            Aw = weights[mask,np.newaxis]*Ared[mask,:]
            Ndof = _influence_quantities(AtA, AtAreg, Aw)[0]
            return np.maximum(0,Ndof)
        #===========================================================================

        def ResidualsFcn(p):
        #===========================================================================
            """
            Residuals function
            ------------------
            Provides vector of residuals, which is the objective function for the
            non-linear least-squares solver.
            """

            nonlocal par_prev, check, regparam_prev, xfit, alpha, alpha_stats, A_prev, p_last

            # Non-linear model evaluation
            A = Amodel(p)
            A_prev = A
            p_last = None if p is None else np.array(p,dtype=float)

            # Check whether optimization of the regularization parameter is needed
            if includeRegularization :
                if type(regparam) is str:
                    if Nnonlin_notfrozen>0:
                        # If the parameter vector has not changed by much...
                        # (relative change for |p|>=1, absolute change below, as in the finite-difference steps of least_squares)
                        if check and np.all(np.abs(p - par_prev) <= alphareopt*np.maximum(np.abs(p),1)):
                            # ...use the alpha optimized in the previous iteration
                            optimize_alpha = False
                            alpha = regparam_prev
                        else:
                            # ...otherwise optimize with current settings
                            alpha = regparam
                            optimize_alpha = True
                            check = True
                    else:
                        alpha = regparam
                        optimize_alpha = True
                else:
                    # Fixed regularization parameter
                    alpha = regparam
                    optimize_alpha = False
                # Store current iteration data for next one
                par_prev = p
                regparam_prev = alpha
            else:
                # Non-linear operator without penalty
                optimize_alpha = False
                alpha = 0

            xfit,alpha = linear_problem(y,A,optimize_alpha,alpha)
            regparam_prev = alpha

            # Compute residual vector
            res = weights*(A@xfit - y)

            # Apply mask to residual
            res = res[mask]

            # Compute residual from user-defined penalties
            if includeExtrapenalty:
                for penalty in extrapenalty:
                    penres = penalty(p,xfit)
                    penres = np.atleast_1d(penres)
                    res = np.concatenate((res,penres))

            if includeRegularization:
                # Augmented residual (L acts on the unfrozen linear parameters only)
                res_reg = _penalty_augmentation(alpha, L, xfit[~lin_frozen],'residual')
                res = np.concatenate((res,res_reg))

            return res
        #===========================================================================

        def JacobianFcn(p):
        #===========================================================================
            """
            Variable-projection Jacobian
            ----------------------------
            Jacobian of the residual vector r(p) = At(p) x(p) - yt, with the augmented design matrix
            At = [W A; alpha L] and data yt = [W y; 0], where the linear parameters x(p) solve the
            linear problem. For the free linear parameters F (not frozen and not at a bound), x_F(p)
            is the least-squares solution with At_F, and the derivative of the residual with respect to
            the non-linear parameter p_j is (Golub and Pereyra [1], their Eq. 4.1):

                dr/dp_j = P (dAt/dp_j) x - At_F (At_F^T At_F)^-1 (dAt_F/dp_j)^T r

            with P = I - At_F (At_F^T At_F)^-1 At_F^T the projection onto the complement of the range of
            At_F, and dAt/dp_j = [W dA/dp_j; 0]. The first term (Kaufman's approximation) accounts for
            the change of x(p) to first order, the second for its dependence on the residual. Both are
            exact: this is the Jacobian of r(p), at fixed regularization parameter.

            The derivatives of A are computed by finite differences of the model alone, so no linear
            problem is solved.

            [1] G. Golub, V. Pereyra, SIAM J. Numer. Anal. 10 (1973) 413-432. The differentiation of
                pseudo-inverses and nonlinear least squares problems whose variables separate.
            """
            # Linear parameters, design matrix and residual at p
            if p_last is None or not np.array_equal(p,p_last):
                ResidualsFcn(p)
            A, x = A_prev, xfit
            res = (weights*(A@x - y))[mask]
            if Nlin_notfrozen==0:
                # All linear parameters frozen: r(p) = W(A(p)x - y) with constant x
                return Jacobian(lambda p_: (weights*(Amodel(p_)@x))[mask], p, lb_red, ub_red, f0=(weights*(A@x))[mask])

            # Free linear parameters: not frozen and not at a bound (an interior-point NNLS solution
            # leaves the active parameters at ~1e-12 of the largest one)
            xred = x[~lin_frozen]
            tol = 1e-8*np.max(np.abs(xred)) if np.any(xred!=0) else 0
            free = (xred > lbl[~lin_frozen] + tol) & (xred < ubl[~lin_frozen] - tol)
            nfree = np.sum(free)
            WA = lambda A_: (weights[:,np.newaxis]*A_)[mask]
            Aw = WA(A[:,~lin_frozen])[:,free]

            # Derivatives of W A(p) x and of (W A_F(p))^T r, at fixed x and r, from the same model evaluations
            def products(p_):
                WAp = WA(Amodel(p_))
                return np.concatenate((WAp@x, WAp[:,~lin_frozen][:,free].T@res))
            dproducts = Jacobian(products, p, lb_red, ub_red, f0=np.concatenate(((weights*(A@x))[mask], Aw.T@res)))
            D, V = dproducts[:-nfree or None], dproducts[len(dproducts)-nfree:]

            # Normal-equations matrix of the free linear parameters
            AtA = Aw.T@Aw
            if includeRegularization:
                LF = L[:,free]
                AtA = AtA + alpha**2*LF.T@LF
            # Both terms are At_F times the solution of an n_F-by-n_F system: At_F (C1 - C2) with
            # C1 = (At_F^T At_F)^-1 At_F^T [D; 0] and C2 = (At_F^T At_F)^-1 V
            C = _solve(AtA, Aw.T@D + V)
            J = D - Aw@C
            if includeRegularization:
                J = np.concatenate((J, -alpha*LF@C))
            return J
        #===========================================================================

        alpha_stats = {'alphas_evaled':[],'functional':[],'residuals':[],'penalties':[]}

        # -------------------------------------------------------------------
        #  Only linear parameters
        # -------------------------------------------------------------------
        if Nnonlin_notfrozen==0 and Nlin_notfrozen>0:

            if verbose>0:
                print(f'{timestamp()} Linear least-squares routine in progress...')

            if type(regparam) is str and includeRegularization:
                # Optimized regularization parameter
                alpha = regparam
                optimize_alpha = True
            else:
                # Fixed regularization parameter
                alpha = regparam
                optimize_alpha = False

            # Solve the linear LSQ problem
            linfit, alpha = linear_problem(y,Amodel(None),optimize_alpha,alpha)

            # Compute the residual
            res = ResidualsFcn(None)

            fvals = np.sum(res**2)
            nonlinfit = None

        # -------------------------------------------------------------------
        #  With non-linear parameters
        # -------------------------------------------------------------------
        elif Nnonlin_notfrozen>0:

            if verbose>0:
                print(f'{timestamp()} Non-linear least-squares routine in progress...')

            # Preprare multiple start global optimization if requested
            if self._multistart > 1 and not self._nonLinearBounded:
                raise TypeError('Multistart optimization cannot be used with unconstrained non-linear parameters.')
            multiStartPar0 = multistarts(self._multistart, par0_red, lb_red, ub_red)

            # Jacobian of the residuals. The variable-projection one requires x(p) to minimize the residuals,
            # which is not the case with custom penalties: finite differences of the residuals are used instead
            jacobian = JacobianFcn if self._jacobian=='varpro' and not includeExtrapenalty else '2-point'

            # Pre-allocate containers for multi-start run
            fvals, nonlinfits, linfits, sols = [],[],[],[]

            # Multi-start global optimization
            for par0 in multiStartPar0:

                # Run the non-linear solver
                sol = least_squares(ResidualsFcn, par0, jac=jacobian, bounds=(lb_red, ub_red), max_nfev=int(self._max_nfev), xtol=self._xtol, ftol=self._ftol, verbose=verbose)
                nonlinfits.append(sol.x)
                linfits.append(xfit)
                fvals.append(2*sol.cost) # least_squares uses 0.5*sum(residual**2)
                sols.append(sol)

            # Find global minimum from multiple runs
            globmin = np.argmin(fvals)
            linfit = linfits[globmin]
            nonlinfit = nonlinfits[globmin]
            fvals = np.min(fvals)

        # Insert frozen parameters back into the nonlinear parameter vector
        if nonlinfit is not None:
            par_prev = nonlinfit.copy()
        nonlinfit = _insertfrozen(nonlinfit,nonlin_parfrozen,nonlin_frozen)

        # Compute the fit residual
        _ResidualsFcn = lambda nonlinfit: ResidualsFcn(_unfrozen_subset_inv(nonlinfit,nonlin_frozen))
        res = _ResidualsFcn(nonlinfit)
        fvals = np.sum(res**2)/len(res)
        # Effective number of linear parameters at the solution
        Ndof_lin = linear_dof(A_prev,alpha)

        if verbose>0:
            print(f'{timestamp()} Least-squares routine finished.')

        # Uncertainty analysis
        #---------------------
        if uq:

            if verbose>0:
                print(f'{timestamp()} Uncertainty analysis in progress...')

            # Define the indices of the parameter subsets
            nonlin_subset = np.arange(0,Nnonlin)
            lin_subset = np.arange(Nnonlin,Nnonlin+Nlin)

            def uq_subset(uq_full,subset,subset_lb,subset_ub):
            #-----------------------------------------------------------------------------
                "Get the uncertainty quantification for a subset of parameters"

                subset_model = lambda x: x[subset]
                # The Jacobian of the selection is the selection matrix: no finite differences needed
                selection = np.eye(len(uq_full.mean))[subset]
                uq_subset = uq_full.propagate(subset_model,lb=subset_lb, ub=subset_ub, jacobian=selection)

                return uq_subset
            #-----------------------------------------------------------------------------

            def residuals_fixedlin(pnonlin):
                "Residual vector as a function of all non-linear parameters, at the fitted linear parameters"
                res = (weights*(_Amodel(pnonlin)@linfit - y))[mask]
                if includeExtrapenalty:
                    for penalty in extrapenalty_:
                        res = np.concatenate((res,np.atleast_1d(penalty(pnonlin,linfit))))
                if includeRegularization:
                    res = np.concatenate((res,_penalty_augmentation(alpha, L, linfit[~lin_frozen],'residual')))
                return res

            # Jacobian (non-linear part), at fixed linear parameters. The Gauss-Newton covariance from
            # J = [∂r/∂θ, ∂r/∂x] is then that of (θ,x). The Jacobian of the variable-projection residual,
            # with x re-solved at each θ, would give the covariance of (θ, x - (dx/dθ)θ) instead.
            Jnonlin = Jacobian(residuals_fixedlin,nonlinfit,lb,ub)
            # Jacobian (linear part). A single linear parameter has no trapezoid area, so its magnitude is used instead.
            scale = np.trapezoid(linfit,np.arange(Nlin)) if Nlin>1 else np.sum(np.abs(linfit))
            if scale==0 or not np.isfinite(scale):
                scale = 1
            Jlin = (weights[:,np.newaxis]*_Amodel(nonlinfit))[mask,:]
            if includeExtrapenalty:
                for penalty in extrapenalty_:
                    Jlin = np.concatenate((Jlin, Jacobian(lambda plin: penalty(nonlinfit,plin),linfit,lbl,ubl)))
            if includeRegularization:
                # L acts on the unfrozen linear parameters only
                Jreg = np.zeros((np.shape(L)[0],Nlin))
                Jreg[:,~lin_frozen] = alpha*L
                Jlin = np.concatenate((Jlin, Jreg))
            Jlin *= scale
            # Full Jacobian
            J = np.concatenate((Jnonlin,Jlin),axis=1)
            # Frozen parameters are not fitted: zero columns leave them out of the covariance of the others
            frozen = np.concatenate([nonlin_frozen,lin_frozen])
            J[:,frozen] = 0

            # Factor F of the heteroscedasticity consistent covariance matrix C = F Fᵀ
            covfactor = _hccm_factor(J, res)

            # Get combined parameter sets and boundaries
            parfit = np.concatenate((nonlinfit, linfit))
            lbs = np.concatenate((lb, lbl))
            ubs = np.concatenate((ub, ubl))

            # The linear columns of J were multiplied by scale, i.e. F holds the covariance of
            # linfit/scale: scaling their rows by scale scales the linear block by scale² and
            # the non-linear/linear cross-covariances by scale
            covfactor[lin_subset,:] *= scale

            # Frozen parameters have no uncertainty: zero rows give zero rows and columns of C
            covfactor[frozen,:] = 0

            # Construct the uncertainty quantification object
            paramuq = UQResult._from_covfactor(parfit, covfactor, lbs, ubs)

            # Split the uncertainty quantification of nonlinear/linear parts
            paramuq_nonlin = uq_subset(paramuq,nonlin_subset,lb,ub)
            paramuq_lin = uq_subset(paramuq,lin_subset,lbl,ubl)

        else:
            paramuq_nonlin = UQResult('void')
            paramuq_lin = UQResult('void')
            paramuq = UQResult('void')

        if verbose>0:
            print(f'{timestamp()} Uncertainty analysis completed.')
            print(f'{timestamp()} Model evaluation in progress...')

        # Get fitted signals and their uncertainty
        parfit = np.concatenate((nonlinfit, linfit))
        nonlin_idx = np.arange(len(nonlinfit))
        lin_idx = np.arange(len(nonlinfit),len(parfit))
        Amodel = _Amodel # Use the model with the full parameter set
        complexy = self._complexy
        def Asubset(n,pnonlin):
            "Design matrix of the n-th model response, y_n = Asubset(n,pnonlin)@plin"
            A = Amodel(pnonlin)
            An = A[subsets[n]]
            if complexy:
                An = An + 1j*A[imagsubsets[n]]
            return An
        def ymodel(n):
            return lambda p: Asubset(n,p[nonlin_idx])@p[lin_idx]
        def yjacobian(n):
            "Jacobian of the n-th model response: finite differences for the non-linear parameters, exact for the linear ones"
            def jacobian():
                if len(nonlin_idx)>0:
                    fcn = lambda pnonlin: Asubset(n,pnonlin)@linfit
                    if complexy:
                        Nreal = len(subsets[n])
                        def fcn_stacked(pnonlin):
                            yn = fcn(pnonlin)
                            return np.concatenate([yn.real,yn.imag])
                        Jstacked = Jacobian(fcn_stacked,nonlinfit,lb,ub)
                        Jnonlin = Jstacked[:Nreal] + 1j*Jstacked[Nreal:]
                    else:
                        Jnonlin = Jacobian(fcn,nonlinfit,lb,ub)
                else:
                    Jnonlin = np.zeros((len(subsets[n]),0))
                return np.concatenate([Jnonlin,Asubset(n,nonlinfit)],axis=1)
            return jacobian
        ymodels = [ymodel(n) for n in range(len(subsets))]
        yjacobians = [yjacobian(n) for n in range(len(subsets))]
        modelfit,modelfituq = _model_evaluation(ymodels,parfit,paramuq,uq,modeluq,yjacobians)

        # Make lists of data and fits
        ys = [y[subset] for subset in subsets]
        masks = [mask[subset] for subset in subsets]
        if complexy:
            ys = [ys[n] + 1j*y[imagsubset] for n,imagsubset in enumerate(imagsubsets)]
        yfits = modelfit.copy()
        yuq = modelfituq.copy()

        if verbose>0:
            print(f'{timestamp()} Model evaluation completed.')

        # Goodness-of-fit
        # ---------------
        Ndof = Nnonlin + Ndof_lin
        stats = _goodness_of_fit_stats(ys,yfits,noiselvl,Ndof,masks)

        # Prepare the plot function inputs
        plot_inputs=[ys,yfits,yuq,noiselvl,masks]

        if len(stats) == 1:
            stats = stats[0]
            modelfit = modelfit[0]
            modelfituq = modelfituq[0]

        result = FitResult(y=ys, mask=mask, nonlin=nonlinfit, lin=linfit, param=parfit, model=modelfit, nonlinUncert=paramuq_nonlin,
                        linUncert=paramuq_lin, paramUncert=paramuq, modelUncert=modelfituq, regparam=alpha,
                        stats=stats, cost=fvals, residuals=res, noiselvl=noiselvl, regparam_stats=alpha_stats, __plot_inputs=plot_inputs)
        state = SNLLSState(nonlin=nonlinfit.copy(), lin=linfit.copy(), regparam=alpha)
        return result, state
    #===========================================================================
# ===========================================================================================



# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================
# ===========================================================================================





def fnnls(AtA, Atb, tol=None, maxiter=None, verbose=False):
#=====================================================================================
    r"""
    Fast non-negative least-squares (NNLS) solver.

    Solves the problem 
    
    .. math:: \min \Vert b - Ax \Vert^2 
    
    where ``AtA`` `= A^TA` and ``Atb`` `= A^Tb` using the fast 
    non-negative least-squares (FNNLS) algorithm [1]_, [2]_.

    Parameters
    ----------
    AtA : matrix_like 
        Matrix `A^TA`
    Atb : array_like 
        Vector `A^Tb`
    tol : float scalar 
        Tolerance  used for deciding when elements of x are less than zero.
        The default is ``tol = max(shape(AtA))*norm(AtA,1)*eps``. 
    maxiter : integer scalar 
        Maximum number of iterations. The default is ``maxiter = 5*max(shape(AtA))``
    verbose : boolean
        If set to ``True``, display the iteration details during the optimization.

    Returns
    -------
    x : ndarray 
        Solution vector.

    References
    ----------
    .. [1] R. Bro, S. De Jong,
        A Fast Non-Negativity-Constrained Least Squares Algorithm
        Journal of Chemometrics 11 (1997) 393-401
        
    .. [2] Lawson and Hanson,
        Solving Least Squares Problems
        Prentice-Hall, 1974.

    """

    unsolvable = False
    count = 0

    # Use all-zero starting vector
    N = np.shape(AtA)[1]
    x = np.zeros(N)

    # Calculate tolerance and maxiter if not given.
    if tol is None:
        eps = np.finfo(float).eps
        tol = 10*eps*np.linalg.norm(AtA,1)*max(np.shape(AtA))
    if maxiter is None:
        maxiter = 5*N


    passive = x>0       # initial positive/passive set (points where constraint is not active)
    x[~passive] = 0
    w = Atb - AtA @ x     # negative gradient of error functional 0.5*||A*x-y||^2
    
    # Outer loop: Add variables to positive set if w indicates that fit can be improved.
    outIteration = 0
    maxIterations = 5*N    
    while np.any(w>tol) and np.any(~passive):
        outIteration += 1
        
        # Add the most promising variable (with largest w) to positive set.
        t = np.argmax(w)
        passive[t] = True
        
        # Solve unconstrained problem for new augmented positive set.
        # This gives a candidate solution with potentially new negative variables.
        x_ =np.zeros(N)
        if np.sum(passive)==1:
            x_[passive] = Atb[passive]/AtA[passive,passive]
        else:
            x_[passive] = np.linalg.solve(AtA[np.ix_(passive,passive)],Atb[passive])
        
        # Inner loop: Iteratively eliminate negative variables from candidate solution.
        iIteration = 0
        while any((x_<=tol) & passive) and iIteration<maxIterations:
            iIteration += 1
            
            # Calculate maximum feasible step size and do step.
            negative = (x_<=tol) & passive
            alpha = min(x[negative]/(x[negative]-x_[negative]))
            x += alpha*(x_-x)
            
            # Remove all negative variables from positive set.
            passive[x<tol] = False
            
            # Solve unconstrained problem for reduced positive set.
            x_ = np.zeros(N)
            if np.sum(passive)==1:
                x_[passive] = Atb[passive]/AtA[passive,passive]
            else:
                x_[passive] = np.linalg.solve(AtA[np.ix_(passive,passive)],Atb[passive])
            
        # Accept non-negative candidate solution and calculate w.
        if all(x == x_):
            count += 1
        else:
            count = 0
        if count > 5:
            unsolvable = True
            break
        x = x_
        
        w = Atb - AtA@x
        w[passive] = -np.inf
        if verbose:
            print(f'{outIteration:10.0f}{iIteration:15.0f}{max(w):20.4e}\n')

    if verbose:
        if unsolvable:
            print('Optimization stopped because the solution cannot be further changed. \n')
        elif any(~passive):
            print('Optimization stopped because the active set has been completely emptied. \n')
        elif w>tol:
            print(f'Optimization stopped because the gradient (w) is inferior than the tolerance value TolFun = {tol:.6e}. \n')
        else:
            print('Solution found. \n')
    
    return x

#=====================================================================================

def cvxnnls(AtA, Atb, tol=None, maxiter=None,x0=None):
#=====================================================================================
    r"""
    Non-negative least-squares (NNLS) via the CVXOPT package.

    Solves the problem 
    
    .. math:: \min \Vert b - Ax \Vert^2 
    
    where ``AtA`` `= A^TA` and ``Atb`` `= A^Tb` using the non-linear convex programming 
    tools from CVXOPT [1]_, [2]_.

    Parameters
    ----------
    AtA : matrix_like 
        Matrix `A^TA`
    Atb : array_like 
        Vector `A^Tb`
    tol : float scalar 
        Tolerance  used for deciding when elements of x are less than zero.
        The default is ``tol = max(shape(AtA))*norm(AtA,1)*eps``. 
    maxiter : integer scalar 
        Maximum number of iterations. The default is ``maxiter = 5*max(shape(AtA))``
    verbose : boolean
        If set to ``True``, display the iteration details during the optimization.
        
    Returns
    -------
    x : ndarray 
        Solution vector.

    References
    ----------
    .. [1] M. Andersen, J. Dahl, and L. Vandenberghen,
       CVXOPT, Python Software for Convex Optimization 
       http://cvxopt.org/
        
    .. [2] Rein, Lewe, Andrade, Kacprzak and Weber
        J. Magn. Reson., 295 (2018) 17–26.
        Global analysis of complex PELDOR time traces

    """
    if cvx is None:
        raise ModuleNotFoundError(
            'The cvxopt package is required for this function. '
            'Install it with "pip install cvxopt".')

    N = np.shape(AtA)[1]
    if tol is None:
        eps = np.finfo(float).eps
        tol = 10*eps*np.linalg.norm(AtA,1)*max(np.shape(AtA))
    if maxiter is None:
        maxiter = 5*N
    if x0 is None:
        x0 = np.zeros(N)

    cAtA = cvx.matrix(AtA)
    cAtb = -cvx.matrix(Atb)
       
    lb = cvx.matrix(np.zeros(N))
    I = -cvx.matrix(np.eye(N, N))
    
    # Set optimization stop criteria
    cvx.solvers.options['show_progress'] = False
    cvx.solvers.options['max_iters'] = maxiter
    cvx.solvers.options['abstol'] = tol
    cvx.solvers.options['reltol'] = tol
    try:
        P = cvx.solvers.qp(cAtA, cAtb, I, lb, initvals=cvx.matrix(x0))['x']
        P = np.squeeze(np.asarray(P))
    except: 
        P = x0
    return P
#=====================================================================================

#=====================================================================================
def qpnnls(AtA, Atb):
    r"""
    Non-negative least-squares (NNLS) via the quadprog package.

    Solves the problem 
    
    .. math:: \min \Vert b - Ax \Vert^2 
    
    where ``AtA`` `= A^TA` and ``Atb`` `= A^Tb`. 
    This routine uses the the Goldfarb/Idnani dual algorithm [1]_.

    Parameters
    ----------
    AtA : matrix_like 
        Matrix `A^TA`
    Atb : array_like 
        Vector `A^Tb`
        
    Returns
    -------
    x : ndarray 
        Solution vector.

    References
    ----------
    ... [1] D. Goldfarb and A. Idnani (1983). A numerically stable dual
            method for solving strictly convex quadratic programs.
            Mathematical Programming, 27, 1-33.

    """

    if solve_qp is None:
        raise ModuleNotFoundError(
            'The quadprog package is required for this function. '
            'Install it with "pip install quadprog".')

    N = np.shape(AtA)[1]
    I = np.eye(N)
    lb = np.zeros(N)
    meq = 0
    try: 
        # Solve the quadratic program
        x = solve_qp(AtA, Atb, I, lb, meq)[0]
    except:
        try:
            # If AtA matrix is not positive definite, find nearest one
            x = solve_qp(dl.utils.nearest_psd(AtA), Atb, I, lb, meq)[0]
        except:
            try:
                # For very rare cases
                x = cvxnnls(AtA, Atb)
            except:
                x = lb
    return x
#=====================================================================================

#=====================================================================================
def daqpnnls(AtA, Atb):
    r"""
    Non-negative least-squares (NNLS) via the DAQP package.

    Solves the problem

    .. math:: \min \Vert b - Ax \Vert^2 \quad \text{subject to} \quad x \geq 0

    where ``AtA`` `= A^TA` and ``Atb`` `= A^Tb`, as the quadratic program
    `\min \frac{1}{2} x^T A^TA x - (A^Tb)^T x` with simple bounds `x \geq 0`,
    using the dual active-set solver DAQP [1]_.
    If DAQP does not find the optimum (e.g. for a singular ``AtA``), the problem is
    solved with :func:`scipynnls` instead.

    Parameters
    ----------
    AtA : matrix_like
        Matrix `A^TA`
    Atb : array_like
        Vector `A^Tb`

    Returns
    -------
    x : ndarray
        Solution vector.

    References
    ----------
    .. [1] D. Arnström, A. Bemporad and D. Axehill (2022). A dual active-set solver for
           embedded quadratic programming using recursive LDLᵀ updates.
           IEEE Transactions on Automatic Control, 67(8), 4362-4369.
    """
    if daqp is None:
        raise ModuleNotFoundError(
            'The daqp package is required for this function. '
            'Install it with "pip install daqp".')

    AtA = np.ascontiguousarray(AtA, dtype=float)
    Atb = np.ascontiguousarray(Atb, dtype=float)
    N = len(Atb)
    # No general constraints (A is 0×N): the N bounds apply to x directly, 0 <= x <= inf
    x, _, exitflag, _ = daqp.solve(AtA, -Atb, np.zeros((0, N)), np.full(N, np.inf), np.zeros(N))
    if exitflag < 1:
        return scipynnls(AtA, Atb)
    # Clip round-off below zero (of order 1e-24)
    return np.maximum(x, 0)
#=====================================================================================

#=====================================================================================
def scipynnls(AtA, Atb):
    r"""
    Non-negative least-squares (NNLS) via SciPy's Lawson–Hanson solver.

    Solves the problem

    .. math:: \min \Vert b - Ax \Vert^2 \quad \text{subject to} \quad x \geq 0

    where ``AtA`` `= A^TA` and ``Atb`` `= A^Tb`. Only the normal equations are known, so the
    problem is rewritten as the equivalent NNLS problem `\min \Vert Rx - d \Vert^2` with
    `A^TA = R^TR` (Cholesky) and `d = R^{-T} A^Tb`, which has the same objective up to a
    constant. This is solved with ``scipy.optimize.nnls`` (Lawson–Hanson active-set
    algorithm [1]_).

    Parameters
    ----------
    AtA : matrix_like
        Matrix `A^TA`
    Atb : array_like
        Vector `A^Tb`

    Returns
    -------
    x : ndarray
        Solution vector.

    References
    ----------
    .. [1] C. L. Lawson and R. J. Hanson (1995). Solving Least Squares Problems.
           SIAM, Chapter 23.
    """
    AtA = np.asarray(AtA, dtype=float)
    Atb = np.asarray(Atb, dtype=float)
    # Scale to unit diagonal (x = D z, D > 0, so z >= 0 <=> x >= 0)
    G, s = _equilibrate(AtA)
    h = s*Atb
    try:
        R = scipy.linalg.cholesky(G, lower=False, check_finite=False)
        d = scipy.linalg.solve_triangular(R, h, trans='T', check_finite=False)
    except np.linalg.LinAlgError:
        # Singular AtA (e.g. a zero column of A, or no regularization): use the square root of
        # its positive eigenvalues, G = Rᵀ R with R = √Λ Vᵀ on the range of G
        w, V = np.linalg.eigh(G)
        keep = w > len(w)*np.finfo(float).eps*np.max(np.abs(w))
        sqw = np.sqrt(w[keep])
        R = sqw[:, np.newaxis]*V[:, keep].T
        d = (V[:, keep].T@h)/sqw
    try:
        z = nnls(R, d, maxiter=10*len(h))[0]
    except RuntimeError:
        # Iteration limit reached (very rare)
        return qpnnls(AtA, Atb)
    return s*z
#=====================================================================================
