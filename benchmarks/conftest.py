"""
Shared fixtures for the DeerLab benchmark suite.

All datasets are simulated with a fixed noise seed, such that every run
(and every branch being compared) analyzes exactly the same data.
"""
import numpy as np
import pytest
import deerlab as dl
import deerlab.dipolarkernel
from deerlab.utils import ovl

# Ground-truth bimodal distance distribution used by most benchmarks
r_true = np.linspace(1.5, 6.5, 300)  # nm
P_true = dl.dd_gauss2(r_true, mean1=3.2, std1=0.25, mean2=4.2, std2=0.35, amp1=0.6, amp2=0.4)
# Ground-truth unimodal distance distribution, for fits with a single-Gaussian model
P_true_unimodal = dl.dd_gauss(r_true, mean=3.5, std=0.3)

# Low enough that the two Gaussians 1 nm apart are resolvable at mod≈0.35; at 0.05
# Tikhonov blurs them together and no fit reaches the overlap thresholds below.
noiselvl = 0.02
seed = 1


def pytest_addoption(parser):
    parser.addoption('--nnls-solver', default=None,
                     help='NNLS solver for all fits that do not set one (e.g. scipy, daqp, cvx, qp)')


@pytest.fixture(autouse=True)
def nnls_solver(request, monkeypatch):
    "With --nnls-solver, pass that solver to every fit and profile analysis that does not choose one"
    solver = request.config.getoption('--nnls-solver')
    if solver is None:
        return
    for name in ('fit', 'profile_analysis'):
        def with_solver(*args, _analysis=getattr(dl, name), **kwargs):
            kwargs.setdefault('nnlsSolver', solver)
            return _analysis(*args, **kwargs)
        monkeypatch.setattr(dl, name, with_solver)


def clear_caches():
    """
    Clear DeerLab's memoized kernels, such that each benchmark round starts cold, as a fresh script would,
    and seed NumPy's global random generator, such that analyses that draw random numbers (e.g. the
    bootstrap resampling) are reproducible.
    """
    for obj in vars(deerlab.dipolarkernel).values():
        if callable(getattr(obj, 'cache_clear', None)):
            obj.cache_clear()
    np.random.seed(seed)


def run_cold(benchmark, func, rounds=5, warmup_rounds=1):
    """
    Benchmark ``func`` with the kernel caches cleared before every round.
    Returns the output of the last round.
    """
    return benchmark.pedantic(func, setup=clear_caches, rounds=rounds, iterations=1, warmup_rounds=warmup_rounds)


def overlap(r, P, Ptrue=P_true):
    "Overlap index between a fitted distribution and the ground truth"
    return ovl(P/np.trapezoid(P, r), np.interp(r, r_true, Ptrue))


def _simulate(t, r, experiment, spins=2, Ptrue=P_true, noise=noiselvl, **params):
    "Simulate a noisy signal with the non-parametric dipolar model of the given experiment"
    model = dl.dipolarmodel(t, r,spins=spins, experiment=experiment)
    P = np.interp(r, r_true, Ptrue)
    V = model(**params, P=P)
    V = V/np.max(V)
    return V + dl.whitegaussnoise(t, noise, seed=seed)


@pytest.fixture(scope='session')
def data_4pdeer():
    "Single-pathway 4-pulse DEER dataset"
    tau1, tau2 = 0.3, 4.0  # μs
    t = np.linspace(0.1, 3.8, 250)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1])
    truth = dict(mod=0.35, reftime=tau1, conc=30)
    V = _simulate(t, r, experiment, **truth)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2, truth=truth)

@pytest.fixture(scope='session')
def data_4pdeer_3pathways():
    "4-pulse DEER dataset with three dipolar pathways (refocusing at tau1, tau1+tau2 and 0)"
    tau1, tau2 = 0.3, 4.0  # μs
    t = np.linspace(0.1, 3.8, 250)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1, 2, 3])
    V = _simulate(t, r, experiment, lam1=0.35, reftime1=tau1, lam2=0.05, reftime2=tau1 + tau2,
                  lam3=0.05, reftime3=0, conc=30)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2)

@pytest.fixture(scope='session')
def data_4pdeer_complex():
    "Single-pathway 4-pulse DEER dataset, complex-valued with a receiver phase offset, as acquired in quadrature"
    tau1, tau2 = 0.3, 4.0  # μs
    t = np.linspace(0.1, 3.8, 250)  # μs
    r = np.linspace(2, 6, 150)  # nm
    phase = np.pi/5  # rad
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1])
    model = dl.dipolarmodel(t, r, experiment=experiment)
    V = model(mod=0.35, reftime=tau1, conc=30, P=np.interp(r, r_true, P_true))
    V = V/np.max(V)*np.exp(-1j*phase)
    # Independent noise on the real and imaginary channels
    V = V + dl.whitegaussnoise(t, noiselvl, seed=seed) + 1j*dl.whitegaussnoise(t, noiselvl, seed=seed + 1)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2, phase=phase)

@pytest.fixture(scope='session')
def data_4pdeer_long():
    "Single-pathway 4-pulse DEER dataset with a long evolution time"
    tau1, tau2 = 0.3, 6.0  # μs
    t = np.arange(0.1, 5.8, step=0.012)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1])
    V = _simulate(t, r, experiment, mod=0.35, reftime=tau1, conc=30)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2)

@pytest.fixture(scope='session')
def data_4pdeer_long_lownoise():
    """
    Single-pathway 4-pulse DEER dataset with a long evolution time and a quarter of the noise. For the two-Gaussian
    parametric fit: at the default noise its accuracy check sits on the edge between local minima, and tiny
    numerical differences (NNLS solver, platform) decide whether it passes.
    """
    tau1, tau2 = 0.3, 6.0  # μs
    t = np.arange(0.1, 5.8, step=0.012)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1])
    V = _simulate(t, r, experiment, noise=noiselvl/4, mod=0.35, reftime=tau1, conc=30)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2)

@pytest.fixture(scope='session')
def data_4pdeer_very_long():
    "Single-pathway 4-pulse DEER dataset with a very long evolution time: 2000 time points with an 8 ns step"
    tau1, tau2 = 0.3, 16.3  # μs
    t = 0.1 + 0.008*np.arange(2000)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1])
    V = _simulate(t, r, experiment, mod=0.35, reftime=tau1, conc=30)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2)

@pytest.fixture(scope='session')
def data_4pdeer_long_unimodal():
    "Single-pathway 4-pulse DEER dataset with a long evolution time and a unimodal distance distribution"
    tau1, tau2 = 0.3, 6.0  # μs
    t = np.arange(0.1, 5.8, step=0.012)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1])
    V = _simulate(t, r, experiment, Ptrue=P_true_unimodal, mod=0.35, reftime=tau1, conc=30)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2)

@pytest.fixture(scope='session')
def data_5pdeer():
    "Reverse 5-pulse DEER dataset with the main pathway and the 4pDEER-like pathway at t=tau2"
    tau1, tau2, tau3 = 3.9, 3.7, 0.3  # μs
    t = np.linspace(0.3, 6.5, 500)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_rev5pdeer(tau1, tau2, tau3, pathways=[1, 5])
    V = _simulate(t, r, experiment, lam1=0.4, reftime1=tau3, lam5=0.08, reftime5=tau2, conc=80)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2, tau3=tau3)

@pytest.fixture(scope='session')
def data_4pdeer_3spin():
    "Single-pathway 4-pulse DEER dataset for a 3-spin system"
    tau1, tau2 = 0.3, 4.0  # μs
    t = np.linspace(0.1, 3.8, 250)  # μs
    r = np.linspace(2, 6, 150)  # nm
    experiment = dl.ex_4pdeer(tau1, tau2, pathways=[1])
    V = _simulate(t, r, experiment, mod=0.35, reftime=tau1, conc=30,spins=3)
    return dict(t=t, r=r, V=V, tau1=tau1, tau2=tau2)