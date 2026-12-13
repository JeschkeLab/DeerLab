# blasthreads.py - Control of the BLAS thread pool

import threading
from functools import wraps, partial
from contextlib import contextmanager

from threadpoolctl import ThreadpoolController, OpenBLASController

# Default cap on the number of BLAS threads. 
_DEFAULT_MAX_THREADS = 1

_AUTO = 'auto'
_num_threads = _AUTO

_lock = threading.Lock()
_active = 0
_limiter = None

def set_num_threads(n='auto'):
    r"""
    Set the number of BLAS threads used by DeerLab's analysis functions.

    ``fit``, ``snlls``, ``bootstrap_analysis`` and ``profile_analysis`` limit the number of
    threads of the BLAS library (e.g. OpenBLAS or MKL) while they run, and restore the
    previous setting when they return.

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
    DeerLab only lowers the number of BLAS threads, and never raises it above the current
    setting. A lower number set through environment variables (e.g. ``OMP_NUM_THREADS``) or
    ``threadpoolctl`` is kept.

    The BLAS thread setting applies to the whole process. When analysis functions run at the
    same time in several threads, the first one to start sets the limit and the last one to
    return restores the previous setting.

    Parallel workers (``cores>1`` or ``bootcores>1``) use the same setting. They never use more
    threads than joblib gives each worker (the number of cores divided by the number of workers).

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
    return _DEFAULT_MAX_THREADS if _num_threads == _AUTO else _num_threads


def _release_openblas():
    """Let any Python thread change OpenBLAS's thread count.

    threadpoolctl lets only one Python thread (the first to change it) control OpenBLAS's
    process-wide thread pool, and ignores the others while it is alive. The entry point
    that sets the limit and the one that restores it can run in different threads.
    """
    OpenBLASController.clear_controlling_thread(force=True)


def _lower_blas_threads(nthreads):
    """Limit the BLAS threads to ``nthreads``, but never raise the current count.
    Returns the threadpoolctl limiter, whose ``restore_original_limits()`` undoes the limit."""
    blas = ThreadpoolController().select(user_api='blas')
    current = [lib['num_threads'] for lib in blas.info()]
    return blas.limit(limits=min([nthreads, *current]), user_api='blas')


@contextmanager
def _blas_thread_limit(nthreads):
    """Limit the BLAS threads to ``nthreads`` unless another running entry point already did."""
    global _active, _limiter
    with _lock:
        if _active == 0 and nthreads is not None:
            _release_openblas()
            _limiter = _lower_blas_threads(nthreads)
            _release_openblas()
        _active += 1
    try:
        yield
    finally:
        with _lock:
            _active -= 1
            if _active == 0 and _limiter is not None:
                _release_openblas()
                _limiter.restore_original_limits()
                _release_openblas()
                _limiter = None


def limit_blas_threads(func):
    """Decorator: run an analysis entry point under the BLAS thread limit."""
    @wraps(func)
    def wrapper(*args, **kwargs):
        with _blas_thread_limit(get_num_threads()):
            return func(*args, **kwargs)
    return wrapper


def _run_with_setting(setting, func, *args, **kwargs):
    # joblib worker processes start with the default setting
    set_num_threads(setting)
    return func(*args, **kwargs)


def with_caller_setting(func):
    """Wrap a task for a joblib worker so that it runs with the caller's thread setting."""
    # A partial of a module-level function, so that it pickles by reference
    return partial(_run_with_setting, _num_threads, func)
