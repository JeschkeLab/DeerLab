import numpy as np
import pytest
import deerlab.solvers as solvers
from deerlab import dipolarkernel, regoperator, whitegaussnoise, snlls, scipynnls, daqpnnls
from deerlab.dd_models import dd_gauss2

try:
    import daqp
except ImportError:
    daqp = None
requires_daqp = pytest.mark.skipif(daqp is None, reason='daqp is not installed')

# Fixtures
# ------------------------------------------------------------
t = np.linspace(-0.2, 4, 250)

def regularized_problem(n, alpha, seed=1):
    "Regularized NNLS problem of a dipolar signal: AtA = KᵀK + α²LᵀL, Atb = Kᵀy"
    r = np.linspace(1.5, 6, n)
    K = dipolarkernel(t, r)
    L = regoperator(r, 2)
    P = dd_gauss2(r, 3, 0.3, 4.5, 0.4, 0.5, 0.5)
    y = K@P + whitegaussnoise(t, 0.01, seed=seed)
    return K.T@K + alpha**2*L.T@L, K.T@y

def reference(AtA, Atb):
    "Exact active-set solution (Goldfarb–Idnani)"
    return solvers.qpnnls(AtA, Atb)

def Perror(x, xref):
    "Maximal deviation relative to the maximum of the reference distribution"
    return np.max(np.abs(x - xref))/np.max(xref)

def objective(AtA, Atb, x):
    return 0.5*x@AtA@x - Atb@x

nnls_solvers = [scipynnls, pytest.param(daqpnnls, marks=requires_daqp)]
# ------------------------------------------------------------

# ======================================================================
@pytest.mark.parametrize('solver', nnls_solvers)
@pytest.mark.parametrize('n', [50, 150])
@pytest.mark.parametrize('alpha', [1e-3, 1e-1, 1])
def test_regularized_problem(solver, n, alpha):
    "Check that the solution matches the exact one, both in P and in the objective"
    AtA, Atb = regularized_problem(n, alpha)
    x, xref = solver(AtA, Atb), reference(AtA, Atb)
    assert np.all(x >= 0)
    assert Perror(x, xref) < 1e-5
    assert objective(AtA, Atb, x) <= objective(AtA, Atb, xref) + 1e-10*abs(objective(AtA, Atb, xref))
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('solver', nnls_solvers)
def test_singular_problem(solver):
    "Check that a singular problem (zero column, no regularization) is solved, matching scipynnls' objective"
    r = np.linspace(1.5, 6, 100)
    K = dipolarkernel(t, r)
    y = K@dd_gauss2(r, 3, 0.3, 4.5, 0.4, 0.5, 0.5) + whitegaussnoise(t, 0.01, seed=1)
    K[:, 5] = 0
    AtA, Atb = K.T@K, K.T@y
    x = solver(AtA, Atb)
    assert np.all(x >= 0) and np.all(np.isfinite(x))
    # The zero column does not affect the objective: compare to the problem without it
    keep = np.arange(len(r)) != 5
    xred = scipynnls(AtA[np.ix_(keep, keep)], Atb[keep])
    assert np.isclose(objective(AtA, Atb, x), objective(AtA[np.ix_(keep, keep)], Atb[keep], xred), rtol=1e-6)
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('solver', nnls_solvers)
def test_scale_invariance(solver):
    "Check that the solution scales with the units of the linear parameters"
    AtA, Atb = regularized_problem(100, 0.1)
    s = np.logspace(-3, 3, len(Atb))
    # x = s·z: the problem in z has the matrix S·AtA·S and the vector S·Atb
    z = solver(s[:, None]*AtA*s, s*Atb)
    x = solver(AtA, Atb)
    assert Perror(s*z, x) < 1e-5
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('solver', nnls_solvers)
def test_small_problems(solver):
    "Check the solution of one- and two-variable problems against their closed forms"
    assert np.allclose(solver(np.array([[2.]]), np.array([3.])), [1.5])
    assert np.allclose(solver(np.array([[2.]]), np.array([-1.])), [0])
    # Unconstrained optimum [2,-1] is infeasible; the optimum is on x2 = 0, x1 = 3/2
    AtA = np.array([[2., 1.], [1., 2.]])
    assert np.allclose(solver(AtA, AtA@[2., -1.]), [1.5, 0])
# ======================================================================

# ======================================================================
@requires_daqp
def test_daqp_fallback(monkeypatch):
    "Check that daqpnnls falls back on scipynnls if DAQP fails"
    AtA, Atb = regularized_problem(50, 0.1)
    n = len(Atb)
    monkeypatch.setattr(solvers.daqp, 'solve', lambda *args, **kwargs: (np.full(n, np.nan), np.nan, -1, {}))
    assert Perror(daqpnnls(AtA, Atb), reference(AtA, Atb)) < 1e-5
# ======================================================================

# ======================================================================
def test_scipy_iteration_limit(monkeypatch):
    "Check that scipynnls falls back on quadprog if the iteration limit is reached"
    AtA, Atb = regularized_problem(50, 0.1)
    def failing(*args, **kwargs):
        raise RuntimeError('Maximum number of iterations reached.')
    monkeypatch.setattr(solvers, 'nnls', failing)
    assert Perror(scipynnls(AtA, Atb), reference(AtA, Atb)) < 1e-5
# ======================================================================

# ======================================================================
def test_unknown_solver():
    "Check that an unknown NNLS solver name raises an error"
    K = dipolarkernel(t, np.linspace(2, 5, 50))
    with pytest.raises(ValueError, match='nnlsSolver'):
        snlls(K@np.ones(50), K, lbl=np.zeros(50), nnlsSolver='foo')
    # Also for unconstrained linear parameters, which use no NNLS solver
    with pytest.raises(ValueError, match='nnlsSolver'):
        snlls(K@np.ones(50), K, nnlsSolver='foo')
# ======================================================================

# ======================================================================
def test_default_solver():
    "Check that snlls uses scipynnls by default"
    r = np.linspace(2, 5, 50)
    K = dipolarkernel(t, r)
    y = K@dd_gauss2(r, 3, 0.3, 4.5, 0.4, 0.5, 0.5)
    default = snlls(y, K, lbl=np.zeros(50), regparam=0.1, uq=False)
    explicit = snlls(y, K, lbl=np.zeros(50), regparam=0.1, uq=False, nnlsSolver='scipy')
    assert np.array_equal(default.param, explicit.param)
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('solver', nnls_solvers)
@pytest.mark.parametrize('seed', range(5))
def test_zero_column(solver, seed):
    "Check that a zero column of the design matrix gives a zero parameter and the optimum of the others"
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(30, 6))
    A[:, 2] = 0
    b = rng.normal(size=30)
    x = solver(A.T@A, A.T@b)
    keep = np.arange(6) != 2
    assert x[2] == 0
    assert np.allclose(x[keep], reference(A[:, keep].T@A[:, keep], A[:, keep].T@b), atol=1e-8)
# ======================================================================

# ======================================================================
def test_scipy_iteration_limit_without_quadprog(monkeypatch):
    "Check that scipynnls solves the problem without quadprog if its iteration limit is reached"
    rng = np.random.default_rng(0)
    A = rng.normal(size=(30, 8))
    b = rng.normal(size=30)
    xref = reference(A.T@A, A.T@b)
    def nnls_limit(*args, **kwargs):
        raise RuntimeError('Maximum number of iterations reached.')
    monkeypatch.setattr(solvers, 'nnls', nnls_limit)
    monkeypatch.setattr(solvers, 'solve_qp', None)
    x = scipynnls(A.T@A, A.T@b)
    assert np.allclose(x, xref, atol=1e-8)
# ======================================================================
