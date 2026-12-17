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


# fit
# ----------------------------------------------------------------------
# Two-Gaussian distance distribution fitted directly. Starting with both means at the upper end of
# the distance axis, a single fit ends in a local minimum; four starts find the global minimum.
import deerlab as dl
from copy import deepcopy
raxis = np.linspace(2, 6, 200)
Pdata = dl.dd_gauss2(raxis, mean1=3, std1=0.2, mean2=4.5, std2=0.3, amp1=0.5, amp2=0.5) + whitegaussnoise(raxis, 0.02, seed=1)

def gauss2_local():
    "dd_gauss2 with start values in a local minimum"
    model = deepcopy(dl.dd_gauss2)
    model.mean1.set(par0=5.5)
    model.mean2.set(par0=5.8)
    return model
# ----------------------------------------------------------------------


def test_fit_multistart_global_minimum():
# ======================================================================
    "Check that fit with multistart escapes the local minimum of a single fit"
    single = dl.fit(gauss2_local(), Pdata, raxis)
    multi = dl.fit(gauss2_local(), Pdata, raxis, multistart=4)
    assert single.cost > 10*multi.cost
    assert np.isclose(multi.mean1, 3, atol=0.02) and np.isclose(multi.mean2, 4.5, atol=0.02)
    assert 'multistart' not in single
    assert multi.multistart['par0'].shape[0] == 4
    assert np.isclose(multi.multistart['cost'][multi.multistart['best']], multi.cost)
# ======================================================================


def test_fit_multistart_dict_starts():
# ======================================================================
    "Check that the dictionary form is equivalent to a number of starts"
    a = dl.fit(gauss2_local(), Pdata, raxis, multistart=4)
    b = dl.fit(gauss2_local(), Pdata, raxis, multistart={'starts': 4})
    assert np.array_equal(a.multistart['par0'], b.multistart['par0'])
# ======================================================================


def test_fit_multistart_parameters():
# ======================================================================
    "Check that only the selected parameters are varied"
    model = gauss2_local()
    layout = model._layout()
    for parameters in ['mean1', ['mean1', 'mean2']]:
        result = dl.fit(model, Pdata, raxis, multistart={'starts': 4, 'parameters': parameters})
        starts = result.multistart['par0']
        names = [parameters] if isinstance(parameters, str) else parameters
        for name in ['mean1', 'mean2', 'std1', 'std2']:
            column = starts[:, layout[name].start]
            assert (len(np.unique(column)) > 1) == (name in names)
# ======================================================================


def test_fit_multistart_distance_positions_within_r():
# ======================================================================
    "Check that the start points of distance positions are drawn within the distance axis, and others within their bounds"
    model = gauss2_local()
    layout = model._layout()
    result = dl.fit(model, Pdata, raxis, multistart=8)
    starts = result.multistart['par0'][1:]
    for name in ['mean1', 'mean2']:
        assert np.all((starts[:, layout[name].start] >= 2) & (starts[:, layout[name].start] <= 6))
    std = starts[:, layout['std1'].start]
    assert np.all((std >= model.std1.lb) & (std <= model.std1.ub))
# ======================================================================


def test_fit_multistart_grids():
# ======================================================================
    "Check that grids give par0 plus the full grid of the given values"
    model = gauss2_local()
    layout = model._layout()
    result = dl.fit(model, Pdata, raxis, multistart={'grids': {'mean1': [2.5, 3.5], 'mean2': [4, 5]}})
    starts = result.multistart['par0']
    assert starts.shape[0] == 1 + 4
    assert {tuple(s) for s in starts[1:, [layout['mean1'].start, layout['mean2'].start]]} == {(2.5, 4), (2.5, 5), (3.5, 4), (3.5, 5)}
    assert np.isclose(result.mean1, 3, atol=0.02)
# ======================================================================


def test_fit_multistart_errors():
# ======================================================================
    "Check the errors for invalid multistart options"
    model = gauss2_local()
    with pytest.raises(ValueError, match='linear'):
        dl.fit(model, Pdata, raxis, multistart={'starts': 3, 'parameters': 'amp1'})
    with pytest.raises(KeyError):
        dl.fit(model, Pdata, raxis, multistart={'starts': 3, 'parameters': 'nothing'})
    with pytest.raises(ValueError):
        dl.fit(model, Pdata, raxis, multistart={'starts': 3, 'grids': {'mean1': [3]}})
    with pytest.raises(KeyError):
        dl.fit(model, Pdata, raxis, multistart={'start': 3})
    with pytest.raises(ValueError, match='outside'):
        dl.fit(model, Pdata, raxis, multistart={'grids': {'mean1': [50]}})
    with pytest.raises(ValueError, match='bootstrap'):
        dl.fit(model, Pdata, raxis, multistart=3, bootstrap=5)
    frozen = gauss2_local()
    frozen.std1.freeze(0.2)
    with pytest.raises(ValueError, match='frozen'):
        dl.fit(frozen, Pdata, raxis, multistart={'starts': 3, 'parameters': 'std1'})
    unbounded = gauss2_local()
    unbounded.std1.set(ub=np.inf)
    with pytest.raises(ValueError, match='infinite'):
        dl.fit(unbounded, Pdata, raxis, multistart={'starts': 3, 'parameters': 'std1'})
    # A distance position with an infinite bound is sampled within the distance axis
    unbounded = gauss2_local()
    unbounded.mean1.set(ub=np.inf)
    result = dl.fit(unbounded, Pdata, raxis, multistart={'starts': 3, 'parameters': 'mean1'})
    assert np.all(result.multistart['par0'][1:, unbounded._layout()['mean1'].start] <= 6)
# ======================================================================


def test_fit_multistart_frozen_not_sampled():
# ======================================================================
    "Check that frozen parameters stay at their values in all start points"
    model = gauss2_local()
    model.std1.freeze(0.2)
    result = dl.fit(model, Pdata, raxis, multistart=4)
    assert np.all(result.multistart['par0'][:, model._layout()['std1'].start] == 0.2)
# ======================================================================


def test_fit_multistart_penalty():
# ======================================================================
    "Check that a fit with a penalty and multistart runs, and keeps the results of the starts"
    model = gauss2_local()
    penalty = dl.Penalty(lambda mean1, mean2: mean2 - mean1, 'icc', signature=['mean1', 'mean2'])
    result = dl.fit(model, Pdata, raxis, multistart=3, penalties=penalty)
    assert result.multistart['par0'].shape[0] == 3
    assert np.isfinite(result.cost)
# ======================================================================


def test_fit_bootcores_deprecated():
# ======================================================================
    "Check that bootcores warns, maps to cores, and conflicts with a different cores"
    model = dl.dd_gauss
    y = dl.dd_gauss(raxis, mean=3.5, std=0.3) + whitegaussnoise(raxis, 0.02, seed=1)
    with pytest.warns(FutureWarning, match='bootcores'):
        dl.fit(model, y, raxis, bootcores=1)
    with pytest.raises(ValueError):
        dl.fit(model, y, raxis, bootcores=2, cores=3)
# ======================================================================


def test_fit_bootstrap_seed():
# ======================================================================
    "Check that the seed makes the bootstrap samples reproducible"
    model = dl.dd_gauss
    y = dl.dd_gauss(raxis, mean=3.5, std=0.3) + whitegaussnoise(raxis, 0.02, seed=1)
    a = dl.fit(model, y, raxis, bootstrap=5, seed=3)
    b = dl.fit(model, y, raxis, bootstrap=5, seed=3)
    c = dl.fit(model, y, raxis, bootstrap=5, seed=4)
    assert np.array_equal(a.paramUncert.samples, b.paramUncert.samples)
    assert not np.array_equal(a.paramUncert.samples, c.paramUncert.samples)
# ======================================================================


# MultiStartResult
# ----------------------------------------------------------------------
def multistart_result(cost):
    "MultiStartResult of runs with the given costs"
    n = len(cost)
    return dl.MultiStartResult(par0=np.zeros((n, 2)), nonlin=np.arange(2*n, dtype=float).reshape(n, 2),
                               lin=np.zeros((n, 1)), cost=np.array(cost, dtype=float), success=np.isfinite(cost),
                               message=['']*n, nfev=np.ones(n, dtype=int), best=int(np.argmin(cost)), names=['a', 'b'])
# ----------------------------------------------------------------------


def test_multistartresult_basins():
# ======================================================================
    "Check that runs with the same cost form one minimum, sorted by cost, and that failed runs are left out"
    ms = multistart_result([2.0, 1.0, 1.0 + 1e-8, np.inf, 2.0])
    assert np.array_equal(ms.basin, [1, 0, 0, -1, 1])
    basins = ms.basins
    assert len(basins) == 2
    assert basins[0]['count'] == 2 and np.isclose(basins[0]['cost'], 1.0)
    assert np.array_equal(basins[0]['runs'], [1, 2]) and np.array_equal(basins[0]['nonlin'], [2, 3])
    assert basins[1]['count'] == 2 and np.array_equal(basins[1]['runs'], [0, 4])
# ======================================================================


def test_multistartresult_str():
# ======================================================================
    "Check the printed table and summary"
    text = str(multistart_result([2.0, 1.0, np.inf]))
    assert 'Minimum' in text and 'a' in text and 'b' in text
    assert text.endswith('3 runs, 2 converged, 1 failed, 2 distinct minima.')
# ======================================================================


def test_fit_multistartresult():
# ======================================================================
    "Check the multistart results of fit: parameter names, minima, printing and saving"
    fit = dl.fit(gauss2_local(), Pdata, raxis, multistart=4)
    ms = fit.multistart
    assert isinstance(ms, dl.MultiStartResult)
    assert ms.names == ['mean1', 'std1', 'mean2', 'std2']
    assert ms.basin[ms.best] == 0
    assert np.isclose(ms.basins[0]['cost'], fit.cost)
    assert 'mean1' in str(ms)
    loaded = dl.FitResult.from_dict(fit.to_dict())
    assert isinstance(loaded.multistart, dl.MultiStartResult)
    assert np.array_equal(loaded.multistart.basin, ms.basin)
# ======================================================================


def test_profile_analysis_multistart(monkeypatch):
# ======================================================================
    "Check that profile_analysis runs multistart for the full fit only, and profiles around its solution"
    import sys
    pa = sys.modules['deerlab.profile_analysis']
    calls = []
    def counting_fit(*args, **kwargs):
        calls.append(kwargs.get('multistart', 1))
        return dl.fit(*args, **kwargs)
    monkeypatch.setattr(pa, 'fit', counting_fit)
    model = gauss2_local()
    profile = dl.profile_analysis(model, Pdata, raxis, parameters='mean1', samples=5, multistart=4)
    assert calls[0] == 4 and all(multistart == 1 for multistart in calls[1:])
    assert len(calls) == 6
    assert np.isclose(profile['mean1'].mean, 3, atol=0.05)
    # The start values of the model are restored
    assert model.mean1.par0 == 5.5 and model.mean2.par0 == 5.8
# ======================================================================


def test_snlls_multistart_nfev_cap():
# ======================================================================
    "Check that the starts after the first stop after 20 times the evaluations of the first (at least 200)"
    fit = snlls(ydata, Amodel, par0_local, multistart=8, **snlls_options)
    ms = fit.multistart
    assert np.all(ms.nfev[1:] <= max(200, 20*ms.nfev[0]))
    capped = snlls(ydata, Amodel, par0_local, multistart=8, max_nfev=5, **snlls_options).multistart
    assert np.all(capped.nfev <= 5)
# ======================================================================


# Dipolar models
# ----------------------------------------------------------------------
tdip = np.linspace(0, 3, 100)
rdip = np.linspace(2, 6, 80)
Vdip_model = dl.dipolarmodel(tdip, rdip, Pmodel=dl.dd_gauss)
Vdip = Vdip_model(mod=0.4, reftime=0, conc=100, mean=3.5, std=0.3, scale=1) + whitegaussnoise(tdip, 0.01, seed=3)
# ----------------------------------------------------------------------


def test_fit_multistart_dipolar_default_distribution_only():
# ======================================================================
    "Check that multistart of a dipolar model varies only the distance distribution parameters by default"
    fit = dl.fit(Vdip_model, Vdip, multistart=4)
    ms = fit.multistart
    par0 = dict(zip(ms.names, ms.par0.T))
    for name in ['mod', 'reftime', 'conc']:
        assert np.all(par0[name] == par0[name][0])
    for name in ['mean', 'std']:
        assert len(np.unique(par0[name])) == 4
    # Named parameters are varied regardless of their role
    ms = dl.fit(Vdip_model, Vdip, multistart={'starts': 4, 'parameters': ['mod']}).multistart
    assert len(np.unique(ms.par0[:, ms.names.index('mod')])) == 4
# ======================================================================


def test_fit_multistart_dipolar_nonparametric():
# ======================================================================
    "Check that a non-parametric dipolar model needs the parameters to vary to be named"
    model = dl.dipolarmodel(tdip, rdip)
    with pytest.raises(ValueError, match='distance distribution'):
        dl.fit(model, Vdip, multistart=4)
    fit = dl.fit(model, Vdip, multistart={'starts': 3, 'parameters': ['mod']})
    assert fit.multistart.par0.shape[0] == 3
# ======================================================================


def test_fit_multistart_then_bootstrap():
# ======================================================================
    "Check the two-step workflow: multistart fit, then bootstrap from the best run"
    model = gauss2_local()
    result = dl.fit(model, Pdata, raxis, multistart=4)
    best = result.multistart.nonlin[result.multistart.best]
    boot = dl.fit(model, Pdata, raxis, par0=best, bootstrap=3)
    assert np.isclose(boot.mean1, 3, atol=0.05) and np.isclose(boot.mean2, 4.5, atol=0.05)
# ======================================================================
