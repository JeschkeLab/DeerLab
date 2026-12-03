"""
Benchmarks of bootstrapped uncertainty quantification of two-spin dipolar signals.
"""
import pytest
import deerlab as dl
from conftest import run_cold, overlap

nsamples = 20  # Bootstrap samples per analysis
nprofile = 10  # Profile grid points per non-linear parameter


def _bootstrap_analysis(d, cores):
    experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
    Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
    return dl.fit(Vmodel, d['V'], bootstrap=nsamples, bootcores=cores)


# ======================================================================
@pytest.mark.benchmark(group='bootstrap')
@pytest.mark.parametrize('cores', [1, 4], ids=['1core', '4cores'])
def test_4pdeer_bootstrap(benchmark, data_4pdeer, cores):
    "4-pulse DEER, single pathway, bootstrapped confidence intervals"
    d = data_4pdeer

    results = run_cold(benchmark, lambda: _bootstrap_analysis(d, cores), rounds=3)

    # results.P is the bootstrap median, which is smoother than a single fit
    assert overlap(d['r'], results.P) > 0.85
    Pci = results.PUncert.ci(95)
    assert (Pci[:, 0] <= results.P + 1e-8).all() and (Pci[:, 1] >= results.P - 1e-8).all()
    
# ======================================================================

@pytest.mark.benchmark(group='bootstrap')
def test_4pdeer_profile_analysis(benchmark, data_4pdeer):
    "4-pulse DEER, single pathway, profile likelihood confidence intervals of the non-linear parameters"
    d = data_4pdeer

    def analysis():
        experiment = dl.ex_4pdeer(d['tau1'], d['tau2'], pathways=[1])
        Vmodel = dl.dipolarmodel(d['t'], d['r'], experiment=experiment)
        return dl.profile_analysis(Vmodel, d['V'], samples=nprofile)

    results = run_cold(benchmark, analysis, rounds=3)

    # Each profile-likelihood 95% confidence interval contains the true value used in the simulation
    for parameter, truth in d['truth'].items():
        ci = results[parameter].ci(95)
        assert ci[0] <= truth <= ci[1], f'{parameter}: true value {truth} outside the 95% CI {ci}'
