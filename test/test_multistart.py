import numpy as np
import pytest
from deerlab.utils import multistarts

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
    "Check that grids cannot be combined with a number of starts or with screening"
    with pytest.raises(ValueError):
        multistarts(4, x0, lb, ub, select=[0], grids=[[1, 2]])
    with pytest.raises(ValueError):
        multistarts(None, x0, lb, ub, select=[0], grids=[[1, 2]], screen=10)
    with pytest.raises(ValueError):
        multistarts(None, x0, lb, ub, select=[0, 1], grids=[[1, 2]])
# ======================================================================


def test_screening_keeps_lowest_cost():
# ======================================================================
    "Check that screening keeps the candidates with the lowest cost, in order"
    target = np.array([3.0, 0.5, 6.0, 0.8])
    cost = lambda x: np.sum(((x - target)/(ub - lb))**2)
    n, screen = 5, 10
    starts = multistarts(n, x0, lb, ub, screen=screen, cost=cost)
    assert starts.shape == (n, 4)
    assert np.array_equal(starts[0], x0)
    # Same candidates as the unscreened sample of the same size and seed
    candidates = multistarts((n-1)*screen + 1, x0, lb, ub)[1:]
    expected = candidates[np.argsort([cost(c) for c in candidates], kind='stable')[:n-1]]
    assert np.array_equal(starts[1:], expected)
# ======================================================================


def test_screening_failed_candidates():
# ======================================================================
    "Check that candidates whose cost raises or is not finite are ranked last"
    def cost(x):
        if x[0] < 5: raise np.linalg.LinAlgError('singular')
        if x[0] < 7: return np.nan
        return x[0]
    starts = multistarts(4, x0, lb, ub, screen=20, cost=cost)
    assert np.all(starts[1:,0] >= 7)
# ======================================================================


def test_screening_needs_cost():
# ======================================================================
    "Check that screening without a cost function is an error"
    with pytest.raises(ValueError):
        multistarts(4, x0, lb, ub, screen=10)
# ======================================================================
