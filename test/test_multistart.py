import numpy as np
import pytest
from deerlab.utils import multistarts
from deerlab import snlls, whitegaussnoise

# Fixtures
# ----------------------------------------------------------------------
x0 = np.array([4.0, 1.0, 5.0, 1.0])
lb = np.array([0.0, 0.1, 0.0, 0.1])
ub = np.array([10.0, 3.0, 10.0, 3.0])
# ----------------------------------------------------------------------


def test_shape_and_first_row():
# ======================================================================
    "Check the number of start points and that the first one is x0"
    starts = multistarts(8, x0, lb, ub)
    assert starts.shape == (8, 4)
    assert np.array_equal(starts[0], x0)
# ======================================================================


def test_single_start():
# ======================================================================
    "Check that a single start point is x0"
    starts = multistarts(1, x0, lb, ub)
    assert np.array_equal(starts, x0[np.newaxis,:])
# ======================================================================


def test_within_bounds():
# ======================================================================
    "Check that all start points are within the bounds"
    starts = multistarts(50, x0, lb, ub)
    assert np.all(starts >= lb) and np.all(starts <= ub)
# ======================================================================


def test_not_on_diagonal():
# ======================================================================
    "Check that the parameters do not move together along the box diagonal"
    starts = multistarts(10, x0, lb, ub)[1:]
    scaled = (starts - lb)/(ub - lb)
    assert not np.allclose(scaled[:,0], scaled[:,1])
# ======================================================================


def test_stratified_per_parameter():
# ======================================================================
    "Check that each parameter covers its range in strata (Latin hypercube)"
    n = 21
    starts = multistarts(n, x0, lb, ub)[1:]
    scaled = (starts - lb)/(ub - lb)
    for j in range(len(x0)):
        assert np.array_equal(np.sort(np.floor(scaled[:,j]*(n-1))), np.arange(n-1))
# ======================================================================


def test_reproducible():
# ======================================================================
    "Check that the same seed gives the same start points, and that the default is fixed"
    assert np.array_equal(multistarts(8, x0, lb, ub), multistarts(8, x0, lb, ub))
    assert np.array_equal(multistarts(8, x0, lb, ub, seed=3), multistarts(8, x0, lb, ub, seed=3))
    assert not np.array_equal(multistarts(8, x0, lb, ub, seed=3), multistarts(8, x0, lb, ub, seed=4))
# ======================================================================


def test_select_indices_and_mask():
# ======================================================================
    "Check that only the selected parameters vary"
    for select in [[0, 2], np.array([True, False, True, False])]:
        starts = multistarts(6, x0, lb, ub, select=select)
        assert np.all(starts[:,1] == x0[1]) and np.all(starts[:,3] == x0[3])
        assert len(np.unique(starts[:,0])) == 6
# ======================================================================


def test_default_select_skips_infinite_bounds():
# ======================================================================
    "Check that by default, parameters with an infinite bound stay at x0"
    ub_ = ub.copy(); ub_[1] = np.inf
    starts = multistarts(6, x0, lb, ub_)
    assert np.all(starts[:,1] == x0[1])
    assert np.all(np.isfinite(starts))
# ======================================================================


def test_selected_infinite_bound_error():
# ======================================================================
    "Check that selecting a parameter with an infinite bound and no grid is an error"
    ub_ = ub.copy(); ub_[1] = np.inf
    with pytest.raises(ValueError, match='infinite bound'):
        multistarts(6, x0, lb, ub_, select=[0, 1])
# ======================================================================


def test_no_bounded_parameter_error():
# ======================================================================
    "Check that multistart without any bounded parameter is an error"
    with pytest.raises(ValueError):
        multistarts(4, x0, np.full(4, -np.inf), np.full(4, np.inf))
# ======================================================================


def test_invalid_n():
# ======================================================================
    "Check that fewer than one start point is an error"
    with pytest.raises(ValueError):
        multistarts(0, x0, lb, ub)
# ======================================================================


def test_size_mismatch():
# ======================================================================
    "Check that incompatible bounds are an error"
    with pytest.raises(ValueError):
        multistarts(4, x0, lb[:3], ub)
# ======================================================================


def test_grids():
# ======================================================================
    "Check that grids give x0 plus the full grid of the selected parameters"
    starts = multistarts(None, x0, lb, ub, select=[0, 2], grids=[[2, 3, 4], [5, 6]])
    assert starts.shape == (1 + 3*2, 4)
    assert np.array_equal(starts[0], x0)
    assert {tuple(s) for s in starts[1:,[0, 2]]} == {(a, b) for a in [2, 3, 4] for b in [5, 6]}
    assert np.all(starts[:,1] == x0[1]) and np.all(starts[:,3] == x0[3])
# ======================================================================


def test_grids_infinite_bound():
# ======================================================================
    "Check that a grid is allowed for a parameter with an infinite bound"
    ub_ = ub.copy(); ub_[1] = np.inf
    starts = multistarts(None, x0, lb, ub_, select=[1], grids=[[0.5, 5, 50]])
    assert np.array_equal(starts[1:,1], [0.5, 5, 50])
# ======================================================================


def test_grids_combined_error():
# ======================================================================
    "Check that grids cannot be combined with a number of starts, and need one grid per selected parameter"
    with pytest.raises(ValueError):
        multistarts(4, x0, lb, ub, select=[0], grids=[[1, 2]])
    with pytest.raises(ValueError):
        multistarts(None, x0, lb, ub, select=[0, 1], grids=[[1, 2]])
# ======================================================================


# snlls
# ----------------------------------------------------------------------
# Two Gaussian basis functions with linear amplitudes. Starting at par0_local, a single fit ends
# in a local minimum with one broad component; four starts find the global minimum.
xaxis = np.linspace(0, 10, 200)
gauss = lambda m, s: np.exp(-0.5*((xaxis - m)/s)**2)
Amodel = lambda p: np.column_stack([gauss(p[0], p[1]), gauss(p[2], p[3])])
ydata = Amodel([3, 0.5, 6, 0.8])@np.array([1.0, 0.6]) + whitegaussnoise(xaxis, 0.02, seed=2)
par0_local = [8, 1, 9, 1]
snlls_options = dict(lb=lb, ub=ub, lbl=np.zeros(2), reg=False, uq=False)
cost_global, cost_local = 4.576e-4, 4.681e-2
# ----------------------------------------------------------------------


def test_snlls_multistart_global_minimum():
# ======================================================================
    "Check that multistart escapes the local minimum of a single fit"
    single = snlls(ydata, Amodel, par0_local, **snlls_options)
    multi = snlls(ydata, Amodel, par0_local, multistart=4, **snlls_options)
    assert np.isclose(single.cost, cost_local, rtol=1e-3)
    assert np.isclose(multi.cost, cost_global, rtol=1e-3)
    assert np.allclose(np.sort(multi.nonlin[[0, 2]]), [3, 6], atol=0.02)
# ======================================================================


def test_snlls_multistart_results():
# ======================================================================
    "Check the results of all starts"
    fit = snlls(ydata, Amodel, par0_local, multistart=5, **snlls_options)
    ms = fit.multistart
    assert ms['par0'].shape == (5, 4) and ms['nonlin'].shape == (5, 4) and ms['lin'].shape == (5, 2)
    assert len(ms['cost']) == len(ms['success']) == len(ms['message']) == len(ms['nfev']) == 5
    assert np.array_equal(ms['par0'][0], par0_local)
    assert ms['best'] == np.argmin(ms['cost'])
    assert np.allclose(ms['nonlin'][ms['best']], fit.nonlin)
    assert np.allclose(ms['lin'][ms['best']], fit.lin)
    assert np.isclose(ms['cost'][ms['best']], fit.cost)
# ======================================================================


def test_snlls_single_start_no_results():
# ======================================================================
    "Check that a single start returns no multistart results"
    fit = snlls(ydata, Amodel, par0_local, **snlls_options)
    assert 'multistart' not in fit
# ======================================================================


def test_snlls_multistart_explicit_starts():
# ======================================================================
    "Check that explicit start points are used as given"
    starts = np.array([par0_local, [2, 0.5, 7, 0.5]])
    fit = snlls(ydata, Amodel, par0_local, multistart=starts, **snlls_options)
    assert np.array_equal(fit.multistart['par0'], starts)
    assert np.isclose(fit.cost, cost_global, rtol=1e-3)
# ======================================================================


def test_snlls_multistart_explicit_starts_errors():
# ======================================================================
    "Check that start points of the wrong size or outside the bounds are an error"
    with pytest.raises(ValueError):
        snlls(ydata, Amodel, par0_local, multistart=np.ones((3, 3)), **snlls_options)
    with pytest.raises(ValueError):
        snlls(ydata, Amodel, par0_local, multistart=np.array([par0_local, [20, 1, 5, 1]]), **snlls_options)
# ======================================================================


def test_snlls_multistart_frozen():
# ======================================================================
    "Check that the start points of frozen parameters are their frozen values"
    frozen = np.array([None, None, None, 0.8])
    fit = snlls(ydata, Amodel, [8, 1, 9, 0.8], nonlin_frozen=frozen, multistart=4, **snlls_options)
    assert np.all(fit.multistart['par0'][:, 3] == 0.8)
    assert np.all(fit.multistart['nonlin'][:, 3] == 0.8)
# ======================================================================


def test_snlls_multistart_failed_start():
# ======================================================================
    "Check that a start that raises an error is skipped with a warning"
    def Amodel_failing(p):
        if p[0] > 5 and p[2] > 5:
            raise np.linalg.LinAlgError('Singular matrix')
        return Amodel(p)
    with pytest.warns(UserWarning, match='multistart runs failed'):
        fit = snlls(ydata, Amodel_failing, [2, 0.5, 4, 0.5], multistart=8, **snlls_options)
    ms = fit.multistart
    failed = np.isinf(ms['cost'])
    assert np.any(failed) and not np.all(failed)
    assert np.all(np.isnan(ms['nonlin'][failed]))
    assert np.all(~ms['success'][failed])
    assert np.isfinite(fit.cost)
# ======================================================================


def test_snlls_multistart_all_failed():
# ======================================================================
    "Check that an error is raised when all starts fail"
    def Amodel_failing(p):
        raise np.linalg.LinAlgError('Singular matrix')
    with pytest.raises(Exception):
        snlls(ydata, Amodel_failing, par0_local, multistart=3, **snlls_options)
# ======================================================================


def test_snlls_multistart_seed():
# ======================================================================
    "Check that the seed changes the start points, and that the default seed is fixed"
    fit1 = snlls(ydata, Amodel, par0_local, multistart=4, **snlls_options)
    fit2 = snlls(ydata, Amodel, par0_local, multistart=4, **snlls_options)
    fit3 = snlls(ydata, Amodel, par0_local, multistart=4, seed=7, **snlls_options)
    assert np.array_equal(fit1.multistart['par0'], fit2.multistart['par0'])
    assert not np.array_equal(fit1.multistart['par0'], fit3.multistart['par0'])
# ======================================================================


def test_snlls_multistart_cores():
# ======================================================================
    "Check that parallel starts give the same results as serial starts"
    serial = snlls(ydata, Amodel, par0_local, multistart=4, **snlls_options)
    parallel = snlls(ydata, Amodel, par0_local, multistart=4, cores=2, **snlls_options)
    assert np.allclose(serial.multistart['nonlin'], parallel.multistart['nonlin'])
    assert np.allclose(serial.multistart['cost'], parallel.multistart['cost'])
    assert np.allclose(serial.nonlin, parallel.nonlin) and np.allclose(serial.lin, parallel.lin)
# ======================================================================
