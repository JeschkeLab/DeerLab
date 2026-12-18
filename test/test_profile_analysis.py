from numpy.random.mtrand import rand
from deerlab.classes import UQResult
import numpy as np 
from deerlab import profile_analysis, dd_gauss, whitegaussnoise, merge, link, Model
from deerlab.utils import assert_docstring
from copy import deepcopy
import pytest 

# Fixtures 
# ----------------------------------------------------------------------
x = np.linspace(2,6,300)
noiselvl = 0.1

@pytest.fixture(scope='module')
def model():
    def _model(mean,std):
        return dd_gauss(x,mean,std)
    mock_model = Model(_model)
    mock_model.mean.set(lb=dd_gauss.mean.lb,ub=dd_gauss.mean.ub,par0=dd_gauss.mean.par0)
    mock_model.std.set(lb=dd_gauss.std.lb,ub=dd_gauss.std.ub,par0=dd_gauss.std.par0)
    return mock_model 

@pytest.fixture(scope='module')
def mock_data(model):
    return model(mean=3,std=0.2) + whitegaussnoise(x,noiselvl,seed=1)
# ----------------------------------------------------------------------


def test_types(model, mock_data):
# ======================================================================
    "Check that the correct data types are returned"
    model.addlinear('scale',par0 = 1)
    profuq = profile_analysis(model,mock_data,samples=3,noiselvl=noiselvl)
    assert isinstance(profuq['mean'],UQResult) and profuq['scale'] is None and isinstance(profuq,dict)
# ======================================================================

# ======================================================================
def test_basics(model, mock_data):
    "Check the basic functionality of the profiling"
    profuq = profile_analysis(model,mock_data,samples=3,noiselvl=noiselvl)
    x,pdf = profuq['mean'].pardist()
    mean_mean = x[np.argmax(pdf)]
    x,pdf = profuq['std'].pardist()
    std_mean = x[np.argmax(pdf)]
    assert np.allclose([mean_mean,std_mean],[3,0.2],rtol=1e-2)
# ======================================================================

# ======================================================================
def test_confidence_intervals(model, mock_data):
    "Check that confidence intervals can be computed from the profiles and contain the true values"
    profuq = profile_analysis(model,mock_data,samples=10,noiselvl=noiselvl)
    for parameter,truth in [('mean',3),('std',0.2)]:
        ci = profuq[parameter].ci(95)
        assert np.shape(ci)==(2,) and ci[0] <= truth <= ci[1]
# ======================================================================

# ======================================================================
def test_globalmodel(model, mock_data):
    "Check the profiling works with multiple datasets"
    model = merge(model,model)
    model = link(model,
            mean=['mean_1','mean_2'],
            std=['std_1','std_2'])
    profuq = profile_analysis(model,[mock_data,mock_data],samples=3,noiselvl=noiselvl)
    x,pdf = profuq['mean'].pardist()
    mean_mean = x[np.argmax(pdf)]
    x,pdf = profuq['std'].pardist()
    width_mean = x[np.argmax(pdf)]
    assert np.allclose([mean_mean,width_mean],[3,0.2],rtol=1e-2)
# ======================================================================

# ======================================================================
def test_specific_parameters(model, mock_data):
    "Check that parameters can be specified via keywords"
    profuq = profile_analysis(model,mock_data,samples=3,noiselvl=noiselvl,parameters='mean')
    assert 'mean'in profuq.keys() and not 'std' in profuq.keys()
# ======================================================================

# ======================================================================
def test_grids(model, mock_data):
    "Check that grids can be specified"
    grid = {'mean':np.linspace(3,5,3)}
    profuq = profile_analysis(model,mock_data,parameters='mean',grids=grid,noiselvl=noiselvl)
    x = profuq['mean'].profile['x']
    assert np.allclose(x,grid['mean'])
# ======================================================================

# ======================================================================
def test_ncores(model, mock_data):
    "Check that the number of cores can be specified"
    from unittest.mock import patch
    from deerlab.utils import _ProgressParallel

    n_jobs_used = []

    class TrackingParallel(_ProgressParallel):
        def __init__(self, *args, **kwargs):
            n_jobs_used.append(kwargs.get('n_jobs'))
            super().__init__(*args, **kwargs)

    with patch('deerlab.profile_analysis._ProgressParallel', TrackingParallel):
        profile_analysis(model, mock_data, samples=5, noiselvl=noiselvl, cores=4)

    assert any(n == 4 for n in n_jobs_used)
# ======================================================================

# ======================================================================
def test_model_unchanged(model, mock_data):
    "Check that the profiling leaves the model unchanged"
    par0 = model.mean.par0
    profile_analysis(model,mock_data,samples=3,noiselvl=noiselvl)
    assert not model.mean.frozen and not model.std.frozen and model.mean.par0==par0
# ======================================================================

# ======================================================================
def test_cores_independent(model, mock_data):
    "Check that the profiles do not depend on the number of cores"
    profuq1 = profile_analysis(model,mock_data,samples=5,noiselvl=noiselvl,parameters='mean')
    profuq2 = profile_analysis(model,mock_data,samples=5,noiselvl=noiselvl,parameters='mean',cores=2)
    assert np.allclose(profuq1['mean'].profile['y'],profuq2['mean'].profile['y'],rtol=1e-8)
# ======================================================================

# ======================================================================
def test_profile_matches_fits(model, mock_data):
    "Check that the profile values are the costs of fits with the profiled parameter frozen at the grid values"
    from deerlab import fit
    grid = np.linspace(2.98,3.02,4)
    profuq = profile_analysis(model,mock_data,parameters='mean',grids={'mean':grid},noiselvl=noiselvl)
    costs = []
    for value in grid:
        model_ = deepcopy(model)
        model_.mean.freeze(value)
        costs.append(fit(model_,mock_data).cost)
    assert np.allclose(profuq['mean'].profile['y'],costs,rtol=1e-6)
# ======================================================================

# ======================================================================
def test_docstring():
    "Check that the docstring includes all variables and keywords."
    assert_docstring(profile_analysis)
# ======================================================================
