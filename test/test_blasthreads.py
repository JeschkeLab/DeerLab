import importlib.util
import os
import subprocess
import sys
import threading
import numpy as np
import pytest
import threadpoolctl
import deerlab as dl
from deerlab import blasthreads
from deerlab.blasthreads import set_num_threads, get_num_threads, limit_blas_threads
from deerlab.utils import _ProgressParallel
from joblib import delayed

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

class FakeLimits(list):
    "Thread limits set by DeerLab, recorded instead of applied"
    current = 64  # BLAS threads in use before DeerLab limits them
    restored = 0  # number of times the original limits were restored

@pytest.fixture
def limits(monkeypatch):
    "Record the thread limits set by DeerLab instead of applying them"
    calls = FakeLimits()
    class FakeLimiter:
        def restore_original_limits(self):
            calls.restored += 1
    class FakeController:
        def select(self, **kwargs):
            return self
        def info(self):
            return [{'user_api':'blas', 'num_threads':calls.current}]
        def limit(self, limits=None, user_api=None):
            calls.append((limits,user_api))
            return FakeLimiter()
    monkeypatch.setattr(blasthreads,'ThreadpoolController',FakeController)
    return calls
# --------------------------------------------------------------------------

def test_default_cap():
# ======================================================================
    "Check that the default cap is 1 thread"
    assert get_num_threads() == 1
# ======================================================================

def test_set_num_threads():
# ======================================================================
    "Check that the number of threads can be set, disabled and reset"
    set_num_threads(2)
    assert get_num_threads() == 2
    set_num_threads(None)
    assert get_num_threads() is None
    set_num_threads()
    assert get_num_threads() == 1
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

def test_never_raises_lower_limit(limits):
# ======================================================================
    "Check that a lower thread count set by the user is not raised"
    limits.current = 2
    set_num_threads(4)
    dl.snlls(y,linear_model,[1,1])
    assert limits == [(2,'blas')]
# ======================================================================

def test_cap_below_env_var(limits, monkeypatch):
# ======================================================================
    "Check that the cap applies below a higher thread count set by an environment variable"
    monkeypatch.setenv('OMP_NUM_THREADS','8')
    limits.current = 8
    dl.snlls(y,linear_model,[1,1])
    assert limits == [(1,'blas')]
# ======================================================================

def test_concurrent_threads_share_limit(limits):
# ======================================================================
    "Check that fits running at the same time in several threads set and restore the limit once"
    nthreads = 4
    inside = threading.Barrier(nthreads)
    @limit_blas_threads
    def entry_point():
        inside.wait(timeout=10)  # all threads are inside before any returns
        return dl.snlls(y,linear_model,[1,1]).nonlin
    set_num_threads(2)
    threads = [threading.Thread(target=entry_point) for _ in range(nthreads)]
    for t in threads: t.start()
    for t in threads: t.join()
    assert limits == [(2,'blas')]
    assert limits.restored == 1
    assert blasthreads._active == 0
# ======================================================================

def _openblas_threads():
    return [lib['num_threads'] for lib in threadpoolctl.threadpool_info()
            if lib['internal_api']=='openblas' and lib.get('threading_layer')=='pthreads']

@pytest.mark.skipif(not _openblas_threads(), reason='needs OpenBLAS with its own thread pool')
def test_concurrent_threads_real_openblas():
# ======================================================================
    "Check the limit with real OpenBLAS when the first fit in and the last fit out run in different threads"
    before = _openblas_threads()
    a_in, b_in, a_done, release_a = (threading.Event() for _ in range(4))
    inside_b = []
    @limit_blas_threads
    def fit_a():
        a_in.set(); b_in.wait(timeout=10)
    @limit_blas_threads
    def fit_b():
        b_in.set(); a_done.wait(timeout=10)
        inside_b.append(_openblas_threads())
    def thread_a():
        fit_a(); a_done.set()
        release_a.wait(timeout=10)  # stays alive, like a thread pool or GUI thread
    ta = threading.Thread(target=thread_a)
    tb = threading.Thread(target=lambda: (a_in.wait(timeout=10), fit_b()))
    ta.start(); tb.start(); tb.join()
    after = _openblas_threads()
    release_a.set(); ta.join()
    assert inside_b == [[1]*len(before)]
    assert after == before
    dl.snlls(y,linear_model,[1,1])  # a later fit in the main thread still restores
    assert _openblas_threads() == before
# ======================================================================

def _run_fresh(script):
    "Run a script in a fresh Python process that imports this deerlab, and return its last line of output"
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None,[os.path.dirname(os.path.dirname(dl.__file__)), os.environ.get('PYTHONPATH')])))
    for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
        env.pop(var, None)
    out = subprocess.run([sys.executable,'-c',script], env=env, capture_output=True, text=True, check=True)
    return out.stdout.strip().splitlines()[-1]

@pytest.mark.skipif(importlib.util.find_spec('cvxopt') is None, reason='needs cvxopt')
def test_cvxopt_loaded_with_deerlab():
# ======================================================================
    "Check that importing deerlab loads cvxopt, so that its BLAS library is loaded before any fit limits the threads"
    assert _run_fresh("import sys, deerlab; print('cvxopt' in sys.modules)") == 'True'
# ======================================================================

def _cvxopt_openblas():
    "Whether cvxopt is installed and runs on its own OpenBLAS thread pool (e.g. the Windows and Linux wheels)"
    try:
        import cvxopt
    except ImportError:
        return False
    return any('cvxopt' in lib['filepath'] for lib in threadpoolctl.threadpool_info()
               if lib['internal_api']=='openblas' and lib['num_threads']>1)

@pytest.mark.skipif(not _cvxopt_openblas(), reason="needs cvxopt with its own multi-threaded OpenBLAS")
def test_first_fit_limits_cvxopt():
# ======================================================================
    "Check that the first fit in a fresh process already runs cvxopt's own OpenBLAS with the limit"
    script = """
import threadpoolctl, numpy as np, deerlab as dl, deerlab.solvers as solvers
seen = []
cvxnnls = solvers.cvxnnls
def probe(*args, **kwargs):
    seen.append([lib['num_threads'] for lib in threadpoolctl.threadpool_info() if 'cvxopt' in lib['filepath']])
    return cvxnnls(*args, **kwargs)
solvers.cvxnnls = probe
t = np.linspace(-0.1, 3, 100)
r = np.linspace(2, 5, 50)
Vmodel = dl.dipolarmodel(t, r, Bmodel=None, npathways=1)
V = Vmodel(mod=0.3, reftime=0, P=dl.dd_gauss(r, 3.5, 0.3)) + dl.whitegaussnoise(t, 0.02, seed=1)
dl.fit(Vmodel, V)
print(sorted({n for threads in seen for n in threads}))
"""
    assert _run_fresh(script) == '[1]'
# ======================================================================

def test_limit_restored_on_error(limits):
# ======================================================================
    "Check that the limit is restored when an entry point raises"
    @limit_blas_threads
    def failing():
        raise RuntimeError
    with pytest.raises(RuntimeError):
        failing()
    assert limits.restored == 1
    assert blasthreads._active == 0
# ======================================================================

def test_limits_restored():
# ======================================================================
    "Check that the caller's BLAS thread settings are restored after a fit"
    before = threadpoolctl.threadpool_info()
    set_num_threads(1)
    dl.snlls(y,linear_model,[1,1])
    assert threadpoolctl.threadpool_info() == before
# ======================================================================

@pytest.mark.parametrize('setting, expected',[('auto',1), (3,3), (None,None)])
def test_workers_get_caller_setting(setting, expected):
# ======================================================================
    "Check that joblib's worker processes run with the caller's thread setting"
    set_num_threads(setting)
    out = _ProgressParallel(n_jobs=2,use_tqdm=False)(delayed(get_num_threads)() for _ in range(2))
    assert out == [expected, expected]
# ======================================================================

def test_serial_run_keeps_caller_setting():
# ======================================================================
    "Check that a serial run leaves the caller's 'auto' setting as it is"
    _ProgressParallel(n_jobs=1,use_tqdm=False)(delayed(get_num_threads)() for _ in range(2))
    assert blasthreads._num_threads == 'auto'
# ======================================================================

def test_parallel_bootstrap():
# ======================================================================
    "Check that a parallel bootstrap analysis runs with the thread limit in its workers"
    fitresult = dl.snlls(y,linear_model,[1,1])
    fcn = lambda ysim: dl.snlls(ysim,linear_model,[1,1]).nonlin
    uq = dl.bootstrap_analysis(fcn,y,fitresult.model,samples=4,cores=2)
    assert np.all(np.isfinite(uq.mean))
# ======================================================================
