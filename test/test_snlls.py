import importlib.util
import numpy as np
from deerlab import dipolarkernel,dd_gauss,snlls,whitegaussnoise
from deerlab.solvers import SNLLSProblem
from deerlab.utils import skip_on, assert_docstring
import pytest

# Fixtures
# ----------------------------------------------------------------------

r = np.linspace(1,8,80)
dr = np.mean(np.diff(r))
t = np.linspace(0,4,200)
mean = 3
std = 0.2
noiselvl = 0.001

nonlin_param = np.array([0.2]) 
nlpar0 = [0.3]
lb = [0]
ub = [1]
lin_param = dd_gauss(r,mean,std)
lbl = np.zeros_like(r)
ubl = np.full_like(r, np.inf)

@pytest.fixture(scope='module')
def mock_Amodel():
    return lambda lam: dipolarkernel(t,r,mod=lam)

@pytest.fixture(scope='module')
def mock_data(mock_Amodel):
    return mock_Amodel(nonlin_param)@lin_param + whitegaussnoise(t,noiselvl,seed=1,rescale=True)


x = np.linspace(0,7,100)
comp_par0 = [2*np.pi/5,4,0.2]
comp_lb = [-np.pi,1,0.05]
comp_ub = [np.pi,6,5]

@pytest.fixture(scope='module')
def complex_mock_Amodel():
    def _model(param):
        y = dd_gauss(x,param[0], param[1])
        y = y*np.exp(-1j*param[2])
        return y
    return _model

@pytest.fixture(scope='module')
def complex_mock_data(complex_mock_Amodel):
    return complex_mock_Amodel([np.pi/5, 3, 0.5])


mask_par0 = [4,0.2]
mask_lb = [1,0.05]
mask_ub = [6,5]
 
@pytest.fixture(scope='module')
def mock_simple_model():
    return lambda p: dd_gauss(x,*p)

@pytest.fixture(scope='module')
def mock_mask():
    mask = np.ones_like(x).astype(bool)   
    mask[(x>2.5) & (x<3.5)] = False 
    return mask 

@pytest.fixture(scope='module')
def mock_uncorrupted_data(mock_simple_model):
    return mock_simple_model([3, 0.5])  

@pytest.fixture(scope='module')
def mock_corrupted_data(mock_uncorrupted_data, mock_mask):
    data = mock_uncorrupted_data.copy()
    data[~mock_mask] = 0 
    return data + whitegaussnoise(x,noiselvl,seed=1)
# ----------------------------------------------------------------------


# =======================================================================
def test_SNLLS_fit(mock_data,mock_Amodel):
    "Check the solution of SNLLS fit problems"
    fit = snlls(mock_data, mock_Amodel,nlpar0,lb,ub,lbl,ubl,uq=False)
    assert np.all(abs(lin_param - fit.lin) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin) < 1e-1)
# =======================================================================

# =======================================================================
def test_SNLLS_global_fit(mock_data,mock_Amodel):
    "Check that the global SNLLS problem is solved correctly"
    fit = snlls([mock_data,mock_data],lambda p:[mock_Amodel(p[0]),mock_Amodel(p[1])],nlpar0+nlpar0,lb+lb,ub+ub,lbl,ubl, uq=False)
    assert np.all(abs(lin_param - fit.lin) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin[0]) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin[1]) < 1e-1)
# =======================================================================

# ======================================================================
def test_SNLLS_global_fit_with_weights(mock_data,mock_Amodel):
    "Check that the global weights in the global SNLLS fit properly work when specified"
    fit = snlls([mock_data,mock_data],lambda p: [mock_Amodel(p[0]),mock_Amodel(p[1])],nlpar0+nlpar0,lb+lb,ub+ub,lbl,ubl,uq=False,weights=[1,1e-10])
    assert np.all(abs(lin_param - fit.lin) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin[0]) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin[1]) < 1e-1)
    fit = snlls([mock_data,mock_data],lambda p: [mock_Amodel(p[0]),mock_Amodel(p[1])],nlpar0+nlpar0,lb+lb,ub+ub,lbl,ubl,uq=False,weights=[1e-10,1])
    assert np.all(abs(lin_param - fit.lin) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin[0]) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin[1]) < 1e-1)
# ======================================================================

# =======================================================================
@pytest.mark.parametrize('parameter',['lin','nonlin','model'])
def test_SNLLS_fit_confidence_intervals(mock_data,mock_Amodel,parameter):
    "Check that the SNLLS fit confidence intervals of the different quantities are correct"
    fit = snlls(mock_data, mock_Amodel, nlpar0,lb,ub,lbl,modeluq=True)
    pfit =  np.round(getattr(fit,parameter),6)
    p50lb,p50ub = np.round(getattr(fit,parameter+'Uncert').ci(50),6).T
    p95lb,p95ub = np.round(getattr(fit,parameter+'Uncert').ci(95),6).T
    if parameter == 'lin':
        bounds = [lbl,ubl]
    elif parameter == 'nonlin':
        bounds = [lb,ub]
    else: 
        bounds = [np.full_like(t, -np.inf), np.full_like(t, np.inf)]
    errors = []
    if not np.all(p95lb <= pfit) and not np.all(p50lb <= pfit):
        errors.append("Some fitted values are below the lower bound of the confidence intervals.")
    if not np.all(p95ub >= pfit) and not np.all(p50ub >= pfit):
        errors.append("Some fitted values are over the upper bound of the confidence intervals.")
    if not np.all(p95lb <= p50lb):
        errors.append("The 50%-CI has lower values than the 95%-CI")
    if not np.all(p95ub >= p50ub):
        errors.append("The 50%-CI has larger values than the 95%-CI")
    if not np.all(np.minimum(bounds[0],p95lb)==bounds[0]):
        errors.append("The lower bounds are not satisfied by the confidence intervals.")
    if not np.all(np.maximum(bounds[1],p95ub)==bounds[1]):
        errors.append("The upper bounds are not satisfied by the confidence intervals.")
    assert not errors, f"Errors occured:\n{chr(10).join(errors)}"
# =======================================================================

# ======================================================================
def test_SNLLS_fit_confidence_intervals_values():
    "Check that the values of the SNLLS fit confidence intervals are correct"
    np.random.seed(0)
    A0  = np.random.rand(300,2)
    A = lambda p: 1 - p[0] + A0**p[1]
    pnonlin = np.array([0.5,2])
    plin = np.array([0.75,5.5])
    y = A(pnonlin)@plin + 0.3*np.random.randn(300)
    # Reference confidence intervals (calculated using lmfit package, see #116)
    cov = [99.73,95.45,68.27]
    a_ci_ref = [[0.4636991758611843, 0.5411943256617782], 
                [0.47730341575508245, 0.5286896152296477], 
                [0.4905189733270308, 0.5161245529171482]]
    b_ci_ref = [[1.7876921926935445, 2.1089296764536907], 
                [1.8384482433779732, 2.0515346381926847], 
                [1.8899306688797555, 1.9961521871803736]]
    fit = snlls(y,A,[0.5,0.2],reg=False)
    a_ci = [fit.nonlinUncert.ci(cov[i])[0,:] for i in range(3)]
    b_ci = [fit.nonlinUncert.ci(cov[i])[1,:] for i in range(3)]
    ci_match = lambda ci,ci_ref,truth:np.max(abs(np.array(ci) - np.array(ci_ref)))/truth < 0.01
    assert ci_match(a_ci,a_ci_ref,pnonlin[0]) & ci_match(b_ci,b_ci_ref,pnonlin[1])
# ======================================================================

# ============================================================
def test_SNLLS_fit_confidence_intervals_upon_scaling(mock_data,mock_Amodel):
    "Check that the SNLLS fit confidence intervals are agnostic w.r.t. scaling"
    scale1, scale2 = 1, 1e5
    cis= []
    for scale in [scale1,scale2]:
        fit = snlls(mock_data*scale,mock_Amodel,nlpar0,lb,ub,lbl,ftol=1e-3)
        ci = fit.linUncert.ci(95)
        ci[ci==0] = 1e-16
        cis.append(ci)
    ci1,ci2 = cis
    assert np.all(abs(ci2/scale2 - ci1/scale1) < 1e-3)
# ============================================================

# ============================================================
def test_SNLLS_goodness_of_fit(mock_data,mock_Amodel):
    "Check the SNLLS goodness-of-fit statistics are correct"
    fit = snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,noiselvl=noiselvl, uq=False)
    assert abs(fit.stats['chi2red'] - 1) < 0.1
# ============================================================

# ============================================================
def test_SNLLS_goodness_of_fit_when_scaled(mock_data,mock_Amodel):
    "Check the SNLLS goodness-of-fit assesment is correct even with arbitrary scaling"
    scale = 1e5
    fit = snlls(scale*mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,noiselvl=scale*noiselvl, uq=False)
    assert abs(fit.stats['chi2red'] - 1) < 0.1
# ============================================================

# ============================================================
def test_SNLLS_input_shape_control(mock_data):
    "Check that the SNLLS function checks the size of the input and output"
    with pytest.raises(RuntimeError):
        snlls(mock_data,lambda _: np.zeros((len(t)+100, len(r))),nlpar0,lb,ub,lbl)
# ============================================================

# ======================================================================
@skip_on('_tkinter.TclError', reason="A problem with the Tk backend occured")
def test_plot(mock_data,mock_Amodel):
    "Check that the plot method works"
    fit = snlls(mock_data,mock_Amodel,par0=0.2,lb=0,ub=1,lbl=lbl,uq=False)
    fig = fit.plot()    
    assert str(fig.__class__)=="<class 'matplotlib.figure.Figure'>"
# ======================================================================

# ============================================================
def test_SNLLS_cost_value(mock_data,mock_Amodel):
    "Check that the SNLLS cost value is properly returned"
    fit = snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,uq=False)
    assert isinstance(fit.cost,float) and np.round(fit.cost/(np.sum(fit.residuals**2)/len(fit.residuals)),5)==1
#============================================================

# ======================================================================
def test_SNLLS_fit_with_extra_penalty(mock_data,mock_Amodel):
    "Check that an additional penalty can be passed correctly to the SNLLS functional"
    beta = 0.05
    compactness_penalty = lambda _,plin: beta*np.sqrt(plin*(r - np.trapezoid(plin*r,r))**2*dr)
    fit = snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,extrapenalty=compactness_penalty)
    assert np.all(abs(lin_param - fit.lin) < 1e-1) and np.all(abs(nonlin_param - fit.nonlin[0]) < 1e-1)
# ======================================================================

def test_SNLLS_fit_with_multiple_extra_penalties(mock_data,mock_Amodel):
# ======================================================================
    "Check that multiple additional penaltyies can be passed correctly to the SNLLS functional"
    beta = 0.05
    compactness_penalty = lambda _,plin: beta*np.sqrt(plin*(r - np.trapezoid(plin*r,r))**2*dr)
    fit = snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,extrapenalty=[compactness_penalty])
    R = 0.5
    radial_penalty = lambda pnonlin,_: 1/R**2*(np.linalg.norm((pnonlin-nonlin_param)/nonlin_param-R))**2
    fit_moved = snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,extrapenalty=[compactness_penalty,radial_penalty])
    assert np.linalg.norm(abs(lin_param - fit.lin)) < np.linalg.norm(abs(lin_param - fit_moved.lin))
# ======================================================================

def test_SNLLS_fit_with_complex_valued_model(complex_mock_data,complex_mock_Amodel):
# ======================================================================
    "Check that a complex-valued model can be fitted to complex-valued data with SNLLS"
    fitResult = snlls(complex_mock_data,complex_mock_Amodel,comp_par0,comp_lb,comp_ub)
    assert np.allclose(fitResult.model.real,complex_mock_data.real) and np.allclose(fitResult.model.imag, complex_mock_data.imag)
# ======================================================================

def test_SNLLS_uncertainty_with_complex_valued_model(complex_mock_data,complex_mock_Amodel):
# ======================================================================
    "Check the fit of a real-valued model to complex-valued data"
    complex_noisy_data = complex_mock_data + whitegaussnoise(x,0.01,seed=1) + 1j*whitegaussnoise(x,0.05,seed=2)
    fit = snlls(complex_noisy_data,complex_mock_Amodel,comp_par0,comp_lb,comp_ub,modeluq=True)
    ci_width = np.sum(fit.modelUncert.ci(95)[:,1] - fit.modelUncert.ci(95)[:,0])
    assert (ci_width.real < ci_width.imag).all()
# ======================================================================

def test_SNLSS_fit_with_masking(mock_uncorrupted_data,mock_corrupted_data,mock_mask, mock_simple_model):
# ======================================================================
    "Check that datapoints can be masked out"
    fit = snlls(mock_corrupted_data,mock_simple_model,mask_par0,mask_lb,mask_ub)
    fit_masked = snlls(mock_corrupted_data,mock_simple_model,mask_par0,mask_lb,mask_ub,mask=mock_mask)
    assert np.allclose(fit_masked.model,mock_uncorrupted_data,atol=1e-1) and not np.allclose(fit.model,mock_uncorrupted_data,atol=1e-1) 
# ======================================================================

def test_SNLLS_estimated_chi2red_when_masking(mock_corrupted_data,mock_mask, mock_simple_model):
# ======================================================================
    "Check that masking is accounted for by the goodness-of-fit"
    fit_masked = snlls(mock_corrupted_data, mock_simple_model,mask_par0,mask_lb,mask_ub,mask=mock_mask,noiselvl=noiselvl)
    fit = snlls(mock_corrupted_data, mock_simple_model,mask_par0,mask_lb,mask_ub,noiselvl=noiselvl)
    assert fit_masked.stats['chi2red']<fit.stats['chi2red'] and abs(fit_masked.stats['chi2red']-1)<0.3
# ======================================================================

# ======================================================================
def test_SNLLS_fit_with_frozen_parameters():
    "Check that linear and nonlinear parameters can be frozen during the optimization"
    def Amodel(p):
        mean1,mean2,std1,std2 = p
        return np.atleast_2d([dd_gauss(r,mean1,std1), dd_gauss(r,mean2,std2)]).T
    x = np.array([0.5,0.6])
    y = Amodel([3,5,0.2,0.3])@x
    nonlin_frozen = [None,5,None,None]
    lin_frozen = [0.5,None]
    fit = snlls(y,Amodel,par0=[3.2,5.2,0.2,0.3],lb=[0,0,0.01,0.01],ub=[10,10,5,5],lbl=[0,0])
    fit_frozen = snlls(y,Amodel,par0=[3.2,5.2,0.2,0.3],lb=[0,0,0.01,0.01],ub=[10,10,5,5],lbl=[0,0],
            nonlin_frozen=nonlin_frozen, lin_frozen=lin_frozen)
    assert np.allclose(fit_frozen.model,y,atol=1e-2) and np.allclose(fit_frozen.model,fit.model,atol=1e-2)
# ======================================================================

# ======================================================================
def test_SNLLS_with_frozen_parameters_Nparam():
    "Check that the correct number of linear and nonlinear parameters are return even when freezing"
    r = np.linspace(0,6,90)
    def Amodel(p):
        mean1,mean2,std1,std2 = p
        return np.atleast_2d([dd_gauss(r,mean1,std1), dd_gauss(r,mean2,std2)]).T
    x = np.array([0.5,0.6])
    y = Amodel([3,5,0.2,0.3])@x
    nonlin_frozen = [None,5,None,None]
    lin_frozen = [0.5,None]
    fit = snlls(y,Amodel,par0=[2,4,0.2,0.2],lb=[0,0,0.01,0.01],ub=[10,10,5,5],lbl=[0,0],
            nonlin_frozen=nonlin_frozen, lin_frozen=lin_frozen)
    fit_frozen = snlls(y,Amodel,par0=[2,4,0.2,0.2],lb=[0,0,0.01,0.01],ub=[10,10,5,5],lbl=[0,0])
    assert len(fit.nonlin)==4 and len(fit.lin)==2 and len(fit_frozen.nonlin)==4 and len(fit_frozen.lin)==2
# ======================================================================

# ======================================================================
def test_SNLLS_no_regularization_with_empty_operator():
    "Check that an ill-conditioned problem with fewer than three linear parameters is not regularized (the operator has no rows)"
    x = np.linspace(2,6,100)
    Amodel = lambda p: np.array([dd_gauss(x,p[0],0.4), dd_gauss(x,p[1],0.4)]).T
    y = Amodel([3.6,3.65])@np.array([0.5,0.5]) + whitegaussnoise(x,0.01,seed=1)
    # The decision to regularize is made at the start values
    assert np.linalg.cond(Amodel([3.58,3.63])) > 10
    fit = snlls(y,Amodel,[3.58,3.63],lb=[2,2],ub=[6,6],lbl=[0,0],uq=False)
    assert fit.regparam == 0
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('reg',['auto',True])
def test_SNLLS_linear_no_regularization_with_empty_operator(reg):
    "Check that a linear problem with fewer than three ill-conditioned linear parameters is fitted without regularization"
    x = np.linspace(2,6,100)
    A = np.array([dd_gauss(x,3.6,0.4), dd_gauss(x,3.65,0.4)]).T
    y = A@np.array([0.5,0.5]) + whitegaussnoise(x,0.01,seed=1)
    assert np.linalg.cond(A) > 10
    fit = snlls(y,A,lbl=[0,0],reg=reg,uq=False)
    assert fit.regparam == 0 and np.allclose(fit.model,y,atol=0.05)
# ======================================================================

# ======================================================================
def test_SNLLS_linear_singular():
    "Check that an unconstrained linear problem with a zero column of the design matrix is solved"
    x = np.linspace(2,6,100)
    A = np.column_stack([dd_gauss(x,3.6,0.4), np.zeros_like(x)])
    y = 0.5*A[:,0] + whitegaussnoise(x,0.01,seed=1)
    fit = snlls(y,A,reg=False,uq=False)
    assert np.all(np.isfinite(fit.lin)) and np.allclose(fit.model,y,atol=0.05)
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('reg',['auto',False])
def test_SNLLS_linear_parameters_different_scales(reg):
    "Check that linear parameters whose design-matrix columns differ in size by ~1e8 are all fitted"
    t = np.linspace(0,8000,400)
    Amodel = lambda p: np.column_stack([np.exp(-p[0]*t), t**2, np.ones_like(t)])
    y = Amodel([1e-3])@np.array([1, 1e-9, 0.2]) + whitegaussnoise(t,0.005,seed=1)
    fit = snlls(y,Amodel,[5e-4],lb=[0],ub=[1],reg=reg,uq=False)
    assert np.isclose(fit.nonlin[0],1e-3,rtol=0.01) and np.allclose(fit.lin[[0,2]],[1,0.2],rtol=0.01)
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('par0',[0.05,0.2,2])
def test_SNLLS_nan_at_trial_step(par0):
    "Check that a model returning NaN at a trial step of the optimizer does not abort the fit"
    x = np.linspace(0,5,200)
    # log(x+p) is NaN for p < 0, which the unbounded optimizer can try
    Amodel = lambda p: np.log(x + p[0])[:,np.newaxis]
    y = 2*np.log(x + 0.5) + whitegaussnoise(x,0.01,seed=1)
    fit = snlls(y,Amodel,[par0],uq=False)
    assert np.isclose(fit.nonlin[0],0.5,rtol=0.01) and np.isclose(fit.lin[0],2,rtol=0.01)
# ======================================================================

# ======================================================================
def test_docstring():
    "Check that the docstring includes all variables and keywords."
    assert_docstring(snlls)
# ======================================================================

# ======================================================================
def _assert_same_fit(fit1, fit2):
    "Assert that two SNLLS fit results are identical"
    for key in ['nonlin','lin','model','cost','regparam','residuals','noiselvl']:
        assert np.array_equal(np.asarray(fit1[key]), np.asarray(fit2[key])), key
    assert fit1.paramUncert.type==fit2.paramUncert.type
    if fit1.paramUncert.type!='void':
        assert np.array_equal(fit1.paramUncert.covmat, fit2.paramUncert.covmat)
# ======================================================================

# ======================================================================
def test_SNLLSProblem_solve_matches_snlls(mock_data,mock_Amodel):
    "Check that solving a set-up problem gives the same result as snlls"
    fit = snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl)
    result, state = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl).solve()
    _assert_same_fit(result, fit)
    assert np.array_equal(state.nonlin, fit.nonlin) and np.array_equal(state.lin, fit.lin)
    assert state.regparam==fit.regparam
# ======================================================================

# ======================================================================
def test_SNLLSProblem_repeated_solves(mock_data,mock_Amodel):
    "Check that repeated solves of the same problem do not affect each other"
    problem = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl)
    result1, _ = problem.solve()
    problem.solve(mock_data[::-1].copy())
    result2, _ = problem.solve()
    _assert_same_fit(result1, result2)
# ======================================================================

# ======================================================================
def test_SNLLSProblem_new_data(mock_data,mock_Amodel):
    "Check that a set-up problem fits new data like snlls, including the noise level estimate"
    ynew = mock_data + whitegaussnoise(t,0.01,seed=2)
    fit = snlls(ynew,mock_Amodel,nlpar0,lb,ub,lbl,ubl)
    result, _ = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl).solve(ynew)
    _assert_same_fit(result, fit)
# ======================================================================

# ======================================================================
def test_SNLLSProblem_state_warm_start(mock_data,mock_Amodel):
    "Check that a solve started from a state starts at its non-linear parameters"
    problem = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl)
    _, state = problem.solve(uq='none')
    ynew = mock_data + whitegaussnoise(t,0.01,seed=2)
    result, _ = problem.solve(ynew, state=state)
    fit = snlls(ynew,mock_Amodel,state.nonlin,lb,ub,lbl,ubl)
    _assert_same_fit(result, fit)
# ======================================================================

# ======================================================================
def test_SNLLSProblem_frozen_and_penalty_per_solve(mock_data,mock_Amodel):
    "Check that frozen non-linear parameters and penalties can be set per solve"
    problem = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl)
    frozen = np.array([0.25])
    result, _ = problem.solve(nonlin_frozen=frozen)
    _assert_same_fit(result, snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,nonlin_frozen=frozen))
    penalty = lambda pnonlin, plin: 1e-3*np.diff(plin)
    result, _ = problem.solve(extrapenalty=penalty)
    _assert_same_fit(result, snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,extrapenalty=penalty))
    # The set-up is unchanged
    result, _ = problem.solve()
    _assert_same_fit(result, snlls(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl))
# ======================================================================

# ======================================================================
def test_SNLLSProblem_uq_levels(mock_data,mock_Amodel):
    "Check the uncertainty quantification levels of a solve"
    problem = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl)
    result, _ = problem.solve(uq='none')
    assert result.paramUncert.type=='void' and result.modelUncert.type=='void'
    result, _ = problem.solve(uq='param')
    assert result.paramUncert.type=='moment' and result.modelUncert.type=='void'
    result, _ = problem.solve(uq='full')
    assert result.paramUncert.type=='moment' and result.modelUncert.type=='moment'
    with pytest.raises(ValueError):
        problem.solve(uq=True)
# ======================================================================

# ======================================================================
def test_SNLLSProblem_complex(complex_mock_data,complex_mock_Amodel):
    "Check that a set-up complex-valued problem gives the same result as snlls"
    fit = snlls(complex_mock_data,complex_mock_Amodel,comp_par0,comp_lb,comp_ub)
    result, _ = SNLLSProblem(complex_mock_data,complex_mock_Amodel,comp_par0,comp_lb,comp_ub).solve(complex_mock_data.copy())
    _assert_same_fit(result, fit)
# ======================================================================

# ======================================================================
def test_SNLLSProblem_varpro_jacobian(mock_data,mock_Amodel):
    "Check that the variable-projection Jacobian gives the same fit as finite differences"
    result_fd, _ = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl).solve()
    result_vp, _ = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,jacobian='varpro').solve()
    assert np.allclose(result_vp.nonlin,result_fd.nonlin,rtol=1e-3)
    assert np.allclose(result_vp.model,result_fd.model,atol=1e-3)
    assert abs(np.log10(result_vp.regparam/result_fd.regparam)) < 0.05
# ======================================================================

# ======================================================================
def test_SNLLSProblem_varpro_jacobian_with_penalty(mock_data,mock_Amodel):
    "Check that finite differences are used with custom penalties, also when the variable-projection Jacobian is requested"
    penalty = lambda pnonlin, plin: 1e-3*np.diff(plin)
    result_fd, _ = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,extrapenalty=penalty).solve()
    result_vp, _ = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,extrapenalty=penalty,jacobian='varpro').solve()
    _assert_same_fit(result_vp, result_fd)
# ======================================================================

# ======================================================================
def test_SNLLSProblem_invalid_jacobian(mock_data,mock_Amodel):
    "Check that an unknown Jacobian is rejected"
    with pytest.raises(ValueError):
        SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl,jacobian='exact')
# ======================================================================

# ======================================================================
def test_SNLLSProblem_wrong_data(mock_data,mock_Amodel,complex_mock_data,complex_mock_Amodel):
    "Check that data with a different layout than the set-up is rejected"
    problem = SNLLSProblem(mock_data,mock_Amodel,nlpar0,lb,ub,lbl,ubl)
    with pytest.raises(RuntimeError):
        problem.solve(mock_data[:-1])
    with pytest.raises(TypeError):
        problem.solve(mock_data+0j)
    problem = SNLLSProblem(complex_mock_data,complex_mock_Amodel,comp_par0,comp_lb,comp_ub)
    with pytest.raises(TypeError):
        problem.solve(complex_mock_data.real)
# ======================================================================

# ======================================================================
def test_model_uncertainty_invariant_to_linear_units():
    "Check that the model uncertainty does not depend on the units of the linear parameters"

    tt = np.linspace(0,5,150)
    Amodel = lambda p: np.column_stack([np.exp(-p[0]*tt), np.ones_like(tt)])
    y = Amodel([0.7])@np.array([2.0,0.3]) + whitegaussnoise(tt,0.02,seed=1)

    # Same model, with the linear parameters in units 100 times smaller
    c = 100
    fit1 = snlls(y, Amodel, par0=[0.5], lb=[0], ub=[5], reg=False, modeluq=True)
    fit2 = snlls(y, lambda p: Amodel(p)/c, par0=[0.5], lb=[0], ub=[5], reg=False, modeluq=True)

    assert np.allclose(fit1.model, fit2.model)
    assert np.allclose(fit1.modelUncert.std, fit2.modelUncert.std, rtol=1e-4)
    assert np.allclose(c*fit1.linUncert.std, fit2.linUncert.std, rtol=1e-4)
    # Cross-covariance of the non-linear and linear parameters scales with the linear units
    assert np.allclose(c*fit1.paramUncert.covmat[0,1:], fit2.paramUncert.covmat[0,1:], rtol=1e-4)
# ======================================================================

def test_single_linear_parameter_uncertainty():
    "Check that a single linear parameter gets a non-zero uncertainty that scales with its units"

    tt = np.linspace(0,5,150)
    Amodel = lambda p: np.exp(-p[0]*tt)[:,np.newaxis]
    y = 2.0*np.exp(-0.7*tt) + whitegaussnoise(tt,0.02,seed=1)

    c = 100
    fit1 = snlls(y, Amodel, par0=[0.5], lb=[0], ub=[5], reg=False)
    fit2 = snlls(y, lambda p: Amodel(p)/c, par0=[0.5], lb=[0], ub=[5], reg=False)

    assert fit1.linUncert.std[0] > 0
    assert np.allclose(c*fit1.linUncert.std, fit2.linUncert.std, rtol=1e-4)
    assert np.allclose(fit1.nonlinUncert.std, fit2.nonlinUncert.std, rtol=1e-4)
# ======================================================================

def test_covariance_gauss_newton():
    "Check that the parameter covariance is the sandwich covariance of the full Jacobian ∂r/∂(θ,x)"
    from deerlab.utils import hccm

    tt = np.linspace(0,5,150)
    Amodel = lambda p: np.column_stack([np.exp(-p[0]*tt), np.ones_like(tt)])
    y = Amodel([0.7])@np.array([2.0,0.3]) + whitegaussnoise(tt,0.02,seed=1)
    fit = snlls(y, Amodel, par0=[0.5], lb=[0], ub=[5], reg=False)

    k, x = fit.nonlin[0], fit.lin
    J = np.column_stack([-tt*np.exp(-k*tt)*x[0], Amodel([k])])
    covmat = hccm(J, Amodel([k])@x - y)

    assert np.allclose(fit.paramUncert.covmat, covmat, rtol=1e-3, atol=1e-12)
# ======================================================================

def test_frozen_nonlinear_uncertainty():
    "Check that freezing a non-linear parameter gives the uncertainty of the model without it"

    tt = np.linspace(0,5,150)
    Amodel = lambda p: np.column_stack([np.exp(-p[0]*tt), np.exp(-p[1]*tt)])
    y = Amodel([0.3,2.0])@np.array([1.0,1.0]) + whitegaussnoise(tt,0.01,seed=1)

    fit = snlls(y, Amodel, par0=[0.3,1.5], lb=[0,0], ub=[5,5], reg=False, nonlin_frozen=[0.3,None])
    reduced = snlls(y, lambda p: Amodel([0.3,p[0]]), par0=[1.5], lb=[0], ub=[5], reg=False)

    assert fit.nonlinUncert.std[0] == 0
    assert np.allclose(fit.nonlinUncert.std[1], reduced.nonlinUncert.std, rtol=1e-3)
    assert np.allclose(fit.linUncert.std, reduced.linUncert.std, rtol=1e-3)
# ======================================================================

def test_frozen_linear_with_regularization():
    "Check that frozen linear parameters can be combined with regularization"

    t = np.linspace(0,4,200)
    r = np.linspace(1,8,80)
    Amodel = lambda lam: dipolarkernel(t,r,mod=lam)
    y = Amodel(0.2)@dd_gauss(r,3,0.2) + whitegaussnoise(t,0.001,seed=1)
    frozen = np.where(r>6,0,None).astype(object)

    fit = snlls(y, Amodel, [0.3], [0], [1], lbl=np.zeros_like(r), lin_frozen=frozen)

    assert np.isclose(fit.nonlin[0], 0.2, atol=1e-2)
    assert np.all(fit.lin[r>6] == 0)
    assert np.all(fit.linUncert.std[r>6] == 0)
    assert np.all(fit.linUncert.std[r<=6] > 0)
# ======================================================================

def test_linear_dof_collinear_columns():
    "Check that numerically collinear columns of the design matrix count once in the degrees of freedom"

    rng = np.random.default_rng(1)
    A = rng.normal(size=(50,3))
    # Fourth column equal to the first one up to rounding
    Acol = np.column_stack([A, A[:,0]*(1+1e-12)])
    y = A@np.array([1,2,3]) + whitegaussnoise(np.arange(50),0.1,seed=1)

    fit = snlls(y, Acol, reg=False, noiselvl=0.1)
    reduced = snlls(y, A, reg=False, noiselvl=0.1)

    assert np.isclose(fit.stats['chi2red'], reduced.stats['chi2red'])
    assert np.isclose(fit.stats['aic'], reduced.stats['aic'])
# ======================================================================

# ======================================================================
def _nnls_reference(A, b):
    from scipy.optimize import nnls
    return nnls(A, b)[0]

def _small_nnls_cases():
    rng = np.random.default_rng(seed=1)
    cases = []
    for n in [1, 2]:
        for _ in range(200):
            A = rng.normal(size=(30, n))
            b = rng.normal(size=30)
            cases.append((A, b))
    # Degenerate: a vanishing column, collinear columns, and b orthogonal to the columns
    A = rng.normal(size=(30, 2))
    cases.append((np.column_stack([A[:,0], np.zeros(30)]), rng.normal(size=30)))
    cases.append((np.column_stack([A[:,0], 2*A[:,0]]), A[:,0]))
    cases.append((np.column_stack([A[:,0], 2*A[:,0]]), -A[:,0]))
    cases.append((np.zeros((30, 1)), rng.normal(size=30)))
    return cases

@pytest.mark.parametrize('case', range(len(_small_nnls_cases())))
def test_small_nnls_closed_form(case):
    "Check that the closed-form NNLS for one or two parameters matches the reference solution"
    from deerlab.solvers import _smallnnls
    A, b = _small_nnls_cases()[case]
    x = _smallnnls(A.T@A, A.T@b)
    xref = _nnls_reference(A, b)
    assert np.all(x >= 0)
    # Compare residuals (degenerate cases have several minimizers) and, if unique, the solution
    assert np.isclose(np.linalg.norm(A@x - b), np.linalg.norm(A@xref - b), rtol=1e-10, atol=1e-12)
    if np.linalg.matrix_rank(A) == A.shape[1]:
        assert np.allclose(x, xref, rtol=1e-8, atol=1e-10)
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('solver', ['scipy', pytest.param('daqp', marks=pytest.mark.skipif(importlib.util.find_spec('daqp') is None, reason='daqp is not installed')), 'cvx', 'qp', 'fnnls'])
def test_small_nnls_all_solvers(solver):
    "Check that fits with two linear parameters give the same result for every NNLS solver"
    rr = np.linspace(2,6,100)
    Pmodel = lambda p: np.column_stack([dd_gauss(rr,p[0],0.3), dd_gauss(rr,p[1],0.3)])
    K = dipolarkernel(t,rr)
    Amodel = lambda p: K@Pmodel(p)
    y = Amodel([3,4.5])@np.array([0.6,0.4]) + whitegaussnoise(t,0.01,seed=1)
    fit = snlls(y, Amodel, par0=[3.2,4.3], lb=[2,2], ub=[6,6], lbl=[0,0], nnlsSolver=solver, uq=False)
    assert np.allclose(fit.nonlin, [3,4.5], atol=0.05)
    assert np.allclose(fit.lin, [0.6,0.4], atol=0.05)
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('nlin', [2, 4])
@pytest.mark.parametrize('solver', ['scipy', pytest.param('daqp', marks=pytest.mark.skipif(importlib.util.find_spec('daqp') is None, reason='daqp is not installed')), 'cvx', 'qp', 'fnnls'])
def test_lower_bounded_linear_solve(solver, nlin):
    "Check that linear parameters with non-zero lower bounds are solved as shifted NNLS, as by BVLS"
    from deerlab.solvers import _prepare_linear_lsq
    from scipy.optimize import lsq_linear
    rng = np.random.default_rng(seed=1)
    A = rng.normal(size=(30, nlin))
    b = A@rng.normal(size=nlin) + 0.1*rng.normal(size=30)
    lb = np.full(nlin, 0.2)
    ub = np.full(nlin, np.inf)
    _, _, linSolver, parseResult, validateResult, _ = _prepare_linear_lsq(A, lb, ub, False, None, 1e-15, 5000, solver)
    x = validateResult(parseResult(linSolver(A.T@A, A.T@b)))
    xref = lsq_linear(A, b, bounds=(lb, ub), method='bvls').x
    assert np.all(x >= lb)
    assert np.any(np.isclose(xref, lb))
    assert np.allclose(x, xref, atol=1e-6)
# ======================================================================

# ======================================================================
def test_varpro_jacobian_no_free_linear(monkeypatch):
    "Check the variable-projection Jacobian when all linear parameters are at a bound"
    import deerlab.solvers as solvers
    Amodel = lambda lam: dipolarkernel(t,r,mod=lam)
    y = Amodel(0.3)@dd_gauss(r,3,0.2) + whitegaussnoise(t,0.01,seed=1)
    # The upper bound is far below the distribution: all linear parameters end at it
    ubl = np.full(len(r),1e-3)
    fit_fd = snlls(y,Amodel,[0.5],[0],[1],lbl=np.zeros(len(r)),ubl=ubl,reg=False,uq=False)
    # No linear solve without free parameters (LAPACK rejects empty matrices)
    solve = solvers._solve
    def checked_solve(M, b):
        assert np.size(M) > 0
        return solve(M, b)
    monkeypatch.setattr(solvers, '_solve', checked_solve)
    problem = SNLLSProblem(y,Amodel,[0.5],[0],[1],lbl=np.zeros(len(r)),ubl=ubl,reg=False,jacobian='varpro')
    fit_vp, _ = problem.solve(uq='none')
    assert np.all(fit_vp.lin == ubl)
    assert np.isclose(fit_vp.nonlin[0], fit_fd.nonlin[0], atol=1e-6)
# ======================================================================

# ======================================================================
def test_multistart_linear_parameters_at_solution(mock_data, mock_Amodel):
    "Check that with multistart, the linear parameters and residuals are those at the returned solution"
    fit = snlls(mock_data, mock_Amodel, [0.1], [0], [1], lbl=np.zeros(len(r)), multistart=3, weights=1, uq=False)
    N = len(mock_data)
    assert np.allclose(fit.residuals[:N], mock_Amodel(fit.nonlin[0])@fit.lin - mock_data, rtol=0, atol=1e-12)
# ======================================================================
