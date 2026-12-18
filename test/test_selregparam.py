
from deerlab.utils import assert_docstring
import numpy as np
import scipy.linalg
from deerlab import dipolarkernel, regoperator, selregparam, whitegaussnoise
from deerlab.dd_models import dd_gauss,dd_gauss2
from deerlab.utils import assert_docstring
from deerlab.solvers import cvxnnls
import pytest

# Fixtures 
# ------------------------------------------------------------------------
t = np.linspace(0,5,100)
r = np.linspace(2,5,80)

@pytest.fixture(scope='module')
def design_matrix():
    return dipolarkernel(t,r)
    
@pytest.fixture(scope='module')
def regularization_matrix():
    return regoperator(r,2,includeedges=True)

@pytest.fixture(scope='module')
def dataset(design_matrix):
    P = dd_gauss(r,3,0.16986436005760383)
    return design_matrix@P
# ------------------------------------------------------------------------

#=======================================================================
# References computed with DeerLab (1.0) grid method using quadprog
@pytest.mark.parametrize('criterion, log_reference', [
    ('aic', -8.37288),
    ('bic', -8.37288),
    ('aicc', -8.37288),
    ('cv', -8.37288),
    ('gcv', -8.37288),
    ('rgcv', -8.37288),
    ('srgcv', -8.16949),
    ('rm', -8.28318),
    ('ee', -8.37288),
    ('ncp', -9.18644),
    ('mcl', -8.37288),
    ('gml', -9.2670),
    ('lr', -8.37288),
    ('lc', -8.37288),
])
def test_selection_criteria_values(dataset, design_matrix, regularization_matrix, criterion,log_reference):
    "Check that the value returned by the selection criteria are correct"
    alpha = selregparam(dataset, design_matrix, cvxnnls, method=criterion, searchrange=[1e-10,1e-6], noiselvl=0, regop=regularization_matrix)
    assert abs(1-np.log10(alpha)/log_reference) < 0.25
#=======================================================================

#=======================================================================
def test_algorithms(dataset, design_matrix, regularization_matrix):
    "Check that the value returned by the the grid and Brent algorithms coincide"
    alpha_grid = selregparam(dataset,design_matrix,cvxnnls,method='aic',algorithm='grid',regop=regularization_matrix, searchrange=[1e-9,1e-5])
    alpha_brent = selregparam(dataset,design_matrix,cvxnnls,method='aic',algorithm='brent',regop=regularization_matrix, searchrange=[1e-9,1e-5])

    assert abs(1-alpha_grid/alpha_brent) < 0.2
#=======================================================================

#=======================================================================
def test_nonuniform_r(dataset):
    "Check the value returned when using a non-uniform distance axis"
    r = np.sqrt(np.linspace(1,7**2,200))
    K = dipolarkernel(t,r)
    L = regoperator(r,2)

    logalpha = np.log10(selregparam(dataset,K,cvxnnls,method='aic',regop=L))
    logalpharef = -4.3325

    assert abs(1 - logalpha/logalpharef) < 0.2 
#=======================================================================

#=======================================================================
@pytest.mark.parametrize('algorithm',['brent','grid'])
def test_full_output_behavior_with_algorithms(dataset,design_matrix,regularization_matrix,algorithm):
    "Check that the full output argument works using all algorithms"
    alpha,alphas_evaled,functional,residuals,penalties = selregparam(dataset,design_matrix,cvxnnls,method='aic',algorithm=algorithm,full_output=True,regop=regularization_matrix)

    errors = []
    if np.size(alpha)!=1:
        errors.append("alphaopt is not a scalar")
    if len(functional)!=len(alphas_evaled):
        errors.append("The number of elements of functional values and evaluated alphas are different.")
    if len(residuals)!=len(penalties):
        errors.append("The number of elements of evaluated residuals and penalties are different")
    if not alpha in alphas_evaled:
        errors.append("The optimal alpha is not part of the evaluated alphas")
    assert not errors, f"Errors occured:\n{chr(10).join(errors)}"
#=======================================================================

#=======================================================================
def test_unconstrained(dataset,design_matrix,regularization_matrix):
    "Check the algorithm works with unconstrained disributions"
    logalpha = np.log10(selregparam(dataset,design_matrix,np.linalg.solve,method='aic',regop=regularization_matrix))
    logalpharef = -8.87

    assert abs(1 - logalpha/logalpharef) < 0.1
#=======================================================================

#=======================================================================
def test_manual_candidates(dataset,design_matrix,regularization_matrix):
    "Check that the alpha-search range can be manually passed"
    alphas = np.logspace(-8,3,60,base=10)
    alpha_manual = np.log10(selregparam(dataset,design_matrix,cvxnnls,method='aic',searchrange=alphas,regop=regularization_matrix))
    alpha_auto = np.log10(selregparam(dataset,design_matrix,cvxnnls,method='aic',searchrange=(1e-8,1e-3), regop=regularization_matrix))

    assert abs(alpha_manual-alpha_auto)<1
#=======================================================================

#=======================================================================
def test_tikh_value(dataset,design_matrix,regularization_matrix):
    "Check that the value returned by Tikhonov regularization"
    alpha = selregparam(dataset + whitegaussnoise(t,0.01,seed=1),design_matrix,cvxnnls,method='aic',regop=regularization_matrix)
    loga = np.log10(alpha)
    logaref = -3.667  # Computed with DeerLab-Matlab (1.0.0)
    assert abs(1-loga/logaref) < 0.02 # less than 2% error
#=======================================================================

# ======================================================================
@pytest.mark.parametrize('scale',[0,1e-160])
def test_singular_normal_equations(dataset, design_matrix, scale):
    "Check that a (numerically) singular normal-equations matrix does not raise an error or give a spurious result"
    # Two (near-)zero columns: the normal-equations matrix is singular for any regularization parameter,
    # as the second-difference operator of three parameters does not penalize them
    A = np.column_stack([design_matrix@dd_gauss(r,3,0.2), scale*design_matrix@dd_gauss(r,4,0.2), np.zeros(len(t))])
    y = A[:,0] + whitegaussnoise(t,0.01,seed=1)
    L = regoperator(np.arange(3),2)
    alpha = selregparam(y, A, cvxnnls, method='aic', regop=L)
    alpha_zero = selregparam(y, A*[1,0,0], cvxnnls, method='aic', regop=L)
    assert np.isfinite(alpha) and np.isclose(alpha, alpha_zero, rtol=1e-3)
# ======================================================================

# ======================================================================
def test_docstring():
    "Check that the docstring includes all variables and keywords."
    assert_docstring(selregparam)
# ======================================================================

def test_rgcv_functional(dataset, design_matrix, regularization_matrix):
    "Check the rGCV functional against its definition with trace(H·H)"
    from deerlab.selregparam import _evalalpha
    from deerlab.solvers import _lsqcomponents
    y = dataset + whitegaussnoise(t,0.01,seed=1)
    A, L, alpha = design_matrix, regularization_matrix, 0.05
    solver = lambda AtA, Aty: np.linalg.solve(AtA, Aty)
    AtAreg, Aty = _lsqcomponents(y, A, L, alpha, np.ones_like(y))
    H = A@np.linalg.inv(AtAreg)@A.T
    N = len(y)
    reference = np.linalg.norm(A@solver(AtAreg,Aty) - y)**2/(1 - np.trace(H)/N)**2*(0.9 + 0.1*np.trace(H@H)/N)

    functional = _evalalpha(alpha, y, A, L, solver, 'rgcv', None, np.ones_like(y))[0]
    assert np.isclose(functional, reference)
# ======================================================================

@pytest.mark.parametrize('N, n, alpha', [(100, 80, 0.05), (50, 300, 1e-7)], ids=['N>n', 'N<n'])
@pytest.mark.parametrize('criterion', ['cv','gcv','rgcv','srgcv','aic','bic','aicc','rm','mcl'])
def test_hat_matrix_functionals(criterion, N, n, alpha):
    "Check the selection functionals against their definitions with the N×N hat matrix, for more and for fewer data points than linear parameters"
    from deerlab.selregparam import _evalalpha
    t, r = np.linspace(0,5,N), np.linspace(2,5,n)
    A, L, noiselvl = dipolarkernel(t,r), regoperator(r,2,includeedges=True), 0.01
    y = A@dd_gauss(r,3,0.2) + whitegaussnoise(t,noiselvl,seed=1)
    weights = np.linspace(0.5,2,N)
    wA = weights[:,np.newaxis]*A
    solver = lambda AtA, Aty: np.linalg.solve(AtA, Aty)
    # Reference without inverting AᵀA + α²LᵀL, which is ill-conditioned for N < n and small α:
    # with [wA; αL] = QR and Q₁ the first N rows of Q, H = Q₁Q₁ᵀ and pA = R⁻¹Q₁ᵀ
    Q, R = np.linalg.qr(np.vstack([wA, alpha*L]))
    pA = scipy.linalg.solve_triangular(R, Q[:N].T)
    H = Q[:N]@Q[:N].T
    res = weights*(A@pA@(weights*y) - y)
    RSS, trH = np.sum(res**2), np.trace(H)
    reference = {
        'cv': np.sum((res/(1 - np.diag(H)))**2),
        'gcv': RSS/(1 - trH/N)**2,
        'rgcv': RSS/(1 - trH/N)**2*(0.9 + 0.1*np.trace(H@H)/N),
        'srgcv': RSS/(1 - trH/N)**2*(0.8 + 0.2*np.trace(pA.T@pA)/N),
        'aic': N*np.log(RSS/N) + 2*trH,
        'bic': N*np.log(RSS/N) + np.log(N)*trH,
        'aicc': N*np.log(RSS/N) + 2*N/(N - trH - 1)*trH,
        'rm': RSS/np.linalg.norm(A.T@(np.eye(N) - H)),
        'mcl': RSS + 2*noiselvl**2*trH - 2*N*noiselvl**2,
    }[criterion]

    functional = _evalalpha(alpha, y, A, L, solver, criterion, noiselvl, weights)[0]
    assert np.isclose(functional, reference, rtol=1e-8)
# ======================================================================

def test_gml_functional():
    "Check the GML functional against the analytical eigenvalues of I - H"
    from deerlab.selregparam import _evalalpha
    # Orthonormal design matrix and diagonal penalty (with a null space): I - H has the eigenvalues
    # α²l²/(1 + α²l²) and N - n ones
    rng = np.random.default_rng(1)
    N, n, alpha = 60, 4, 1e-3
    A = np.linalg.qr(rng.standard_normal((N,n)))[0]
    l = np.array([0, 1, 10, 100])
    L = np.diag(l)
    y = A@np.ones(n) + 0.01*rng.standard_normal(N)
    solver = lambda AtA, Aty: np.linalg.solve(AtA, Aty)
    x = np.linalg.solve(np.eye(n) + alpha**2*L.T@L, A.T@y)
    eigs = np.concatenate([alpha**2*l**2/(1 + alpha**2*l**2), np.ones(N - n)])
    eigs = eigs[eigs >= 1e-9]
    reference = y@(y - A@x)/np.exp(np.mean(np.log(eigs)))

    functional = _evalalpha(alpha, y, A, L, solver, 'gml', None, np.ones(N))[0]
    assert np.isclose(functional, reference, rtol=1e-8)
# ======================================================================

# References computed in 50-digit arithmetic (mpmath) from the eigenvalues of I - H
@pytest.mark.parametrize('alpha, reference', [(1e-8, 0.0414755131158), (10, 0.333097947785)])
def test_gml_functional_dipolar(alpha, reference):
    "Check the GML functional of an ill-conditioned dipolar kernel at small and large regularization parameters"
    from deerlab.selregparam import _evalalpha
    t = np.linspace(0,4,120)
    r = np.linspace(1.5,6,40)
    A = dipolarkernel(t,r)
    L = regoperator(r,2)
    y = A@dd_gauss(r,3,0.3) + whitegaussnoise(t,0.01,seed=1)
    solver = lambda AtA, Aty: np.linalg.solve(AtA, Aty)

    functional = _evalalpha(alpha, y, A, L, solver, 'gml', None, np.ones_like(y))[0]
    assert np.isclose(functional, reference, rtol=1e-5)
# ======================================================================
