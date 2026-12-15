"""
Benchmarks of the non-negative least-squares (NNLS) solvers on their own.

Each round solves the sequence of regularized problems of a regularization-parameter search,
AtA = KᵀK + α²LᵀL and Atb = Kᵀy, for 10 values of α, as `selregparam` does in every fit.
"""
import numpy as np
import pytest
import deerlab as dl
import deerlab.solvers as solvers
from deerlab.blasthreads import limit_blas_threads
from conftest import P_true, r_true, noiselvl, seed

alphas = np.logspace(-3, 1, 10)
# Solver: (function in deerlab.solvers, required package, tolerated P error)
# cvxopt's interior-point solution deviates by up to ~1e-2 at n = 400
nnls_solvers = {
    'scipy': ('scipynnls', None, 1e-3),
    'daqp': ('daqpnnls', 'daqp', 1e-3),
    'cvx': ('cvxnnls', 'cvxopt', 5e-2),
    'qp': ('qpnnls', 'quadprog', 0),
}


def regularized_problems(n):
    "Regularized NNLS problems of a 4pDEER signal with n distances, for all α"
    t = np.linspace(-0.1, 3, 250)  # μs
    r = np.linspace(1.5, 6.5, n)   # nm
    K = dl.dipolarkernel(t, r)
    L = dl.regoperator(r, 2)
    y = K@np.interp(r, r_true, P_true) + dl.whitegaussnoise(t, noiselvl, seed=seed)
    KtK, Kty, LtL = K.T@K, K.T@y, L.T@L
    return [(KtK + alpha**2*LtL, Kty) for alpha in alphas]


@pytest.mark.benchmark(group='nnls')
@pytest.mark.parametrize('n', [150, 400])
@pytest.mark.parametrize('solver', list(nnls_solvers))
def test_nnls(benchmark, solver, n):
    "NNLS solves of one regularization-parameter search (10 values of α)"
    function, package, tolerance = nnls_solvers[solver]
    if not hasattr(solvers, function):
        pytest.skip(f'This DeerLab version has no {function}')
    if package is not None:
        pytest.importorskip(package)
    solve = getattr(solvers, function)
    problems = regularized_problems(n)
    reference = [solvers.qpnnls(AtA, Atb) if solvers.solve_qp is not None else None for AtA, Atb in problems]

    # Under the BLAS thread limit that fits run with (cvxopt's own OpenBLAS is otherwise multi-threaded)
    @limit_blas_threads
    def search():
        return [solve(AtA, Atb) for AtA, Atb in problems]

    xs = benchmark.pedantic(search, rounds=10, iterations=1, warmup_rounds=1)

    # Check the distribution, not only the objective: maximal deviation from quadprog's exact solution
    for x, xref in zip(xs, reference):
        if xref is not None:
            assert np.max(np.abs(x - xref))/np.max(xref) <= tolerance
