from contextlib import contextmanager
import numpy as np
import pytest
import threadpoolctl
import deerlab as dl
from deerlab import blasthreads
from deerlab.blasthreads import set_num_threads, get_num_threads, parallel_worker
from joblib import cpu_count

# Fixtures
# --------------------------------------------------------------------------
x = np.linspace(0,5,100)
def linear_model(param):
    return param[0] + param[1]*x
y = linear_model([1,3]) + dl.whitegaussnoise(x,0.01,seed=1)

@pytest.fixture(autouse=True)
def reset_threads():
    set_num_threads('auto')
    yield
    set_num_threads('auto')

@pytest.fixture
def limits(monkeypatch):
    "Record the thread limits set by DeerLab instead of applying them"
    calls = []
    @contextmanager
    def fake_limits(limits=None, user_api=None):
        calls.append((limits,user_api))
        yield
    monkeypatch.setattr(blasthreads,'threadpool_limits',fake_limits)
    return calls
# --------------------------------------------------------------------------

def test_default_cap():
# ======================================================================
    "Check that the default cap is 4 threads, or fewer on machines with fewer cores"
    assert get_num_threads() == max(1,min(4,cpu_count(only_physical_cores=True)))
# ======================================================================

def test_set_num_threads():
# ======================================================================
    "Check that the number of threads can be set, disabled and reset"
    set_num_threads(2)
    assert get_num_threads() == 2
    set_num_threads(None)
    assert get_num_threads() is None
    set_num_threads()
    assert get_num_threads() == max(1,min(4,cpu_count(only_physical_cores=True)))
# ======================================================================

@pytest.mark.parametrize('n',[0,-1,2.5,True,'four'])
def test_set_num_threads_invalid(n):
# ======================================================================
    "Check that invalid numbers of threads are rejected"
    with pytest.raises(ValueError):
        set_num_threads(n)
# ======================================================================

def test_snlls_limits_once(limits):
# ======================================================================
    "Check that snlls sets the BLAS thread limit exactly once"
    set_num_threads(3)
    dl.snlls(y,linear_model,[1,1])
    assert limits == [(3,'blas')]
# ======================================================================

def test_fit_nested_limits_once(limits):
# ======================================================================
    "Check that fit, which calls snlls, sets the BLAS thread limit only once"
    model = dl.Model(lambda a,b: linear_model([a,b]))
    model.a.set(par0=1, lb=-10, ub=10)
    model.b.set(par0=1, lb=-10, ub=10)
    set_num_threads(2)
    dl.fit(model,y)
    assert limits == [(2,'blas')]
# ======================================================================

def test_bootstrap_limits(limits):
# ======================================================================
    "Check that bootstrap_analysis sets the BLAS thread limit once in serial runs"
    fitresult = dl.snlls(y,linear_model,[1,1])
    fcn = lambda ysim: dl.snlls(ysim,linear_model,[1,1]).nonlin
    limits.clear()
    dl.bootstrap_analysis(fcn,y,fitresult.model,samples=3)
    assert limits == [(get_num_threads(),'blas')]
# ======================================================================

def test_no_limits_when_disabled(limits):
# ======================================================================
    "Check that set_num_threads(None) leaves the BLAS thread settings untouched"
    set_num_threads(None)
    dl.snlls(y,linear_model,[1,1])
    assert limits == []
# ======================================================================

def test_limits_restored():
# ======================================================================
    "Check that the caller's BLAS thread settings are restored after a fit"
    before = threadpoolctl.threadpool_info()
    set_num_threads(1)
    dl.snlls(y,linear_model,[1,1])
    assert threadpoolctl.threadpool_info() == before
# ======================================================================

def test_parallel_worker_shares_threads(limits):
# ======================================================================
    "Check that parallel workers share the physical cores without exceeding the cap"
    ncores = cpu_count(only_physical_cores=True)
    set_num_threads(4)
    for njobs in [2,3,ncores,2*ncores]:
        limits.clear()
        assert parallel_worker(lambda v: v+1, njobs)(1) == 2
        assert limits == [(max(1,min(4,ncores//njobs)),'blas')]
# ======================================================================

def test_parallel_worker_serial(limits):
# ======================================================================
    "Check that a single worker is run unchanged"
    fcn = lambda v: v
    assert parallel_worker(fcn,1) is fcn
# ======================================================================

def test_parallel_worker_nested(limits):
# ======================================================================
    "Check that a fit inside a parallel worker does not override the worker's limit"
    set_num_threads(4)
    worker = parallel_worker(lambda ysim: dl.snlls(ysim,linear_model,[1,1]).nonlin, 2)
    worker(y)
    assert len(limits) == 1
# ======================================================================

def test_parallel_bootstrap():
# ======================================================================
    "Check that a parallel bootstrap analysis runs with the worker thread limit"
    fitresult = dl.snlls(y,linear_model,[1,1])
    fcn = lambda ysim: dl.snlls(ysim,linear_model,[1,1]).nonlin
    uq = dl.bootstrap_analysis(fcn,y,fitresult.model,samples=4,cores=2)
    assert np.all(np.isfinite(uq.mean))
# ======================================================================
