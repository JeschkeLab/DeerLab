# blasthreads.py - Control of the BLAS thread pool

# DeerLab uses openBLAS for linear algebra. 
# OpenBLAS is multithreaded and starts one thread per logical core by default. 
# For the small matrices used in DeerLab, this is slower than using a few threads, so 
# DeerLab limits the number of BLAS threads for its analysis entry points (fit, snlls, bootstrap_analysis, profile_analysis) 
# and restores the previous setting on exit.
# The number of threads can be set with ``set_num_threads`` and queried with ``get_num_threads``.

import threading
from functools import wraps, partial
from contextlib import contextmanager

from joblib import cpu_count, effective_n_jobs
from threadpoolctl import threadpool_limits

# Default cap on the number of BLAS threads. One thread was fastest for typical DeerLab
# problems with OpenBLAS on Intel/Windows; only large problems (e.g. 1500 time points,
# 400 distances) gained from more. After major changes this should be reprofiled.
_DEFAULT_MAX_THREADS = 1

_AUTO = 'auto'
_num_threads = _AUTO

# Nesting depth of the entry points in the current thread, so that only the
# outermost one sets the limit (e.g. fit calling snlls and bootstrap_analysis)
_state = threading.local()

def set_num_threads(n='auto'):
    r"""
    Set the number of BLAS threads used by DeerLab's analysis functions.

    ``fit``, ``snlls``, ``bootstrap_analysis`` and ``profile_analysis`` limit the number of
    threads of the BLAS library (e.g. OpenBLAS or MKL) while they run, and restore the
    previous setting when they return. Parallel workers (``cores>1`` or ``bootcores>1``)
    share the threads between them to avoid oversubscribing the CPU.

    Parameters
    ----------
    n : int, ``'auto'`` or None, optional
        Maximum number of BLAS threads.

        * ``'auto'`` : Use 1 thread (default). DeerLab's matrices are small, and more
          BLAS threads slow them down. Large problems can gain from a few more threads.
        * int : Use at most ``n`` threads.
        * ``None`` : Leave the BLAS thread settings untouched, e.g. to manage them yourself.

    Notes
    -----
    This has no effect when the BLAS library does not expose its thread pool, as with
    Apple Accelerate on macOS.
    """
    global _num_threads
    if n is not None and n != _AUTO:
        if isinstance(n, bool) or not isinstance(n, int) or n < 1:
            raise ValueError("The number of threads must be a positive integer, 'auto' or None.")
    _num_threads = n


def get_num_threads():
    r"""
    Return the maximum number of BLAS threads used by DeerLab's analysis functions.

    Returns
    -------
    n : int or None
        Maximum number of BLAS threads, or ``None`` if DeerLab leaves the BLAS thread settings untouched.
    """
    if _num_threads is None:
        return None
    if _num_threads == _AUTO:
        return _DEFAULT_MAX_THREADS
    return _num_threads


def _worker_num_threads(n_jobs):
    """BLAS threads for each of ``n_jobs`` parallel workers, or None to leave them untouched."""
    nthreads = get_num_threads()
    if nthreads is None:
        return None
    n_jobs = effective_n_jobs(n_jobs)
    return max(1, min(nthreads, cpu_count(only_physical_cores=True)//n_jobs))


@contextmanager
def _blas_thread_limit(nthreads):
    """Limit the BLAS threads to ``nthreads`` unless an enclosing entry point already did."""
    depth = getattr(_state, 'depth', 0)
    if depth > 0 or nthreads is None:
        yield
        return
    _state.depth = depth + 1
    try:
        with threadpool_limits(limits=nthreads, user_api='blas'):
            yield
    finally:
        _state.depth = depth


def limit_blas_threads(func):
    """Decorator: run an analysis entry point under the BLAS thread limit."""
    @wraps(func)
    def wrapper(*args, **kwargs):
        with _blas_thread_limit(get_num_threads()):
            return func(*args, **kwargs)
    return wrapper


def _run_worker(func, nthreads, *args, **kwargs):
    # Runs in a separate process, where no enclosing limit is active
    with threadpool_limits(limits=nthreads, user_api='blas'):
        depth = getattr(_state, 'depth', 0)
        _state.depth = depth + 1
        try:
            return func(*args, **kwargs)
        finally:
            _state.depth = depth


def parallel_worker(func, n_jobs):
    """Wrap a function run by ``n_jobs`` parallel workers to share the BLAS threads between them."""
    if effective_n_jobs(n_jobs) <= 1:
        return func
    nthreads = _worker_num_threads(n_jobs)
    if nthreads is None:
        return func
    # A partial of a module-level function, so that it pickles by reference
    return partial(_run_worker, func, nthreads)
