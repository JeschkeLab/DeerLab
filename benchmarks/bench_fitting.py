"""
Benchmarks of routine non-parametric and parametric fits of two-spin dipolar signals.
"""
import numpy as np
import pytest
import deerlab as dl
from conftest import run_cold, overlap, P_true_unimodal


def phased_dipolarmodel(t, r, experiment):
    """
    Complex-valued dipolar model: the non-parametric dipolar model of ``dipolarmodel``
    multiplied by exp(-i·phase), with the receiver phase as an extra non-linear parameter.
    """
    Vmodel = dl.dipolarmodel(t, r, experiment=experiment)
    nonlin = [str(name) for name in Vmodel._parameter_list(order='vector') if not np.any(getattr(Vmodel, name).linear)]

    def Vphased(*args):
        return Vmodel.nonlinmodel(*args[:-1])*np.exp(-1j*args[-1])

    model = dl.Model(Vphased, signature=nonlin + ['phase'])
    for name in nonlin:
        param = getattr(Vmodel, name)
        getattr(model, name).set(lb=param.lb, ub=param.ub, par0=param.par0, unit=param.unit, description=param.description)
    model.phase.set(lb=-np.pi/2, ub=np.pi/2, par0=0, unit='rad', description='Receiver phase')
    model.addlinear('P', vec=len(r), lb=0, normalization=lambda P: P/np.trapezoid(P, r))
    return model


# ======================================================================
@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway(benchmark, data_4pdeer):
    "4-pulse DEER, single pathway, Tikhonov regularization"
    d = data_4pdeer

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9

# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway_qp(benchmark, data_4pdeer):
    "4-pulse DEER, single pathway, Tikhonov regularization with quadprog as non-negative least-squares solver"
    d = data_4pdeer

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'],nnlsSolver='qp')

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway_cvx(benchmark, data_4pdeer):
    "4-pulse DEER, single pathway, Tikhonov regularization with cvxopt as non-negative least-squares solver"
    d = data_4pdeer

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'],nnlsSolver='cvx')

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway_daqp(benchmark, data_4pdeer):
    "4-pulse DEER, single pathway, Tikhonov regularization with DAQP as non-negative least-squares solver"
    d = data_4pdeer
    if not hasattr(dl, 'daqpnnls'):
        pytest.skip('This DeerLab version has no DAQP solver')
    pytest.importorskip('daqp')

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'],nnlsSolver='daqp')

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_3pathways(benchmark, data_4pdeer_3pathways):
    "4-pulse DEER, three dipolar pathways (pathway 3 refocuses at t=0), Tikhonov regularization"
    d = data_4pdeer_3pathways

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1, 2, 3])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_complex(benchmark, data_4pdeer_complex):
    "4-pulse DEER, single pathway, complex-valued data with the receiver phase fitted, Tikhonov regularization"
    d = data_4pdeer_complex

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = phased_dipolarmodel(d['t'], d['r'], experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
    assert abs(results.phase - d['phase']) < 0.05
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway_long(benchmark, data_4pdeer_long):
    "4-pulse DEER, single pathway, Tikhonov regularization, long evolution time"
    d = data_4pdeer_long

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway_very_long(benchmark, data_4pdeer_very_long):
    "4-pulse DEER, single pathway, Tikhonov regularization, very long evolution time (2000 time points, 8 ns step)"
    d = data_4pdeer_very_long

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    # Over 16 μs the selected regularization is stronger, which smooths P (overlap 0.89 on main)
    assert overlap(d['r'], results.P) > 0.85
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway_long_dd_gauss(benchmark, data_4pdeer_long_unimodal):
    "4-pulse DEER, single pathway, parametric single-Gaussian distribution, long evolution time"
    d = data_4pdeer_long_unimodal

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], Pmodel=dl.dd_gauss, experiment=experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    # A parametric fit has no results.P: evaluate the fitted distribution model instead
    assert overlap(d['r'], results.evaluate(dl.dd_gauss, d['r']), Ptrue=P_true_unimodal) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_single_pathway_long_dd_gauss2(benchmark, data_4pdeer_long_lownoise):
    "4-pulse DEER, single pathway, parametric two-Gaussian distribution, long evolution time"
    d = data_4pdeer_long_lownoise

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], Pmodel=dl.dd_gauss2, experiment=experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    # A parametric fit has no results.P: evaluate the fitted distribution model instead
    assert overlap(d['r'], results.evaluate(dl.dd_gauss2, d['r'])) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_global(benchmark, data_4pdeer, data_4pdeer_long):
    "4-pulse DEER, single pathway, Tikhonov regularization, global fit of two datasets"
    d1 = data_4pdeer
    d2 = data_4pdeer_long

    def analysis():
        experiment1 = dl.ex_4pdeer(d1['tau1'], d1['tau2'], pathways=[1])
        Vmodel1 = dl.dipolarmodel(d1['t'], d1['r'], experiment=experiment1)
        experiment2 = dl.ex_4pdeer(d2['tau1'], d2['tau2'], pathways=[1])
        Vmodel2 = dl.dipolarmodel(d2['t'], d2['r'], experiment=experiment2)
        GlobalModel = dl.merge(Vmodel1, Vmodel2)
        GlobalModel = dl.link(GlobalModel, conc=['conc_1', 'conc_2'], P=['P_1', 'P_2'])
        return dl.fit(GlobalModel, [d1['V'], d2['V']])

    results = run_cold(benchmark, analysis)

    assert overlap(d1['r'], results.P) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_5pdeer_multiple_pathways(benchmark, data_5pdeer):
    "Reverse 5-pulse DEER, two dipolar pathways, Tikhonov regularization"
    d = data_5pdeer

    def analysis():
        experiment = dl.ex_rev5pdeer(d['tau1'], d['tau2'], d['tau3'], pathways=[1, 5])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.fit(Vmodel, d['V'])

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
# ======================================================================

@pytest.mark.benchmark(group='fit')
def test_4pdeer_compactness(benchmark, data_4pdeer):
    "4-pulse DEER, single pathway, Tikhonov regularization with a compactness penalty"
    d = data_4pdeer

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        compactness = dl.dipolarpenalty(Pmodel=None, r=d['r'], type='compactness')
        return dl.fit(Vmodel, d['V'], penalties=compactness)

    results = run_cold(benchmark, analysis)

    assert overlap(d['r'], results.P) > 0.9
# ======================================================================
