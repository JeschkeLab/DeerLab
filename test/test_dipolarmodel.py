from deerlab.dipolarkernel import dipolarkernel
from deerlab.utils import ovl
import numpy as np
import warnings
from copy import deepcopy
from deerlab.model import Model, link, relate
from deerlab.fit import fit
from deerlab.dipolarmodel import ExperimentInfo,dipolarpenalty, dipolarmodel, ex_4pdeer, ex_3pdeer,ex_fwd5pdeer, ex_rev5pdeer, ex_sifter, ex_ridme, ex_dqc
from deerlab import dd_gauss,dd_gauss2,dd_gauss3,bg_hom3d,bg_exp,UQResult,whitegaussnoise
from deerlab.utils import assert_docstring
from pytest import fixture, raises 
import pytest

# ======================================================================
def test_type(): 
    "Check that the function returns a valid model type"

    model = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)

    assert isinstance(model,Model)
# ======================================================================

# ======================================================================
def test_Nparam_1(): 
    "Check that the function has the correct number of nonlinear parameters"

    model = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)

    assert model.Nnonlin==5 and model.Nlin==1 and model.Nparam==6
# ======================================================================

# ======================================================================
def test_Nparam_2(): 
    "Check that the function has the correct number of nonlinear parameters"

    model = dipolarmodel(t,r,dd_gauss2,bg_hom3d,npathways=2)

    assert model.Nnonlin==9 and model.Nlin==2 and model.Nparam==11
# ======================================================================

# ======================================================================
def test_preservation(): 
    "Check that the inputs models are not modified by the output model"

    model = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=2)
    model.mean.par0 = 15

    assert model.mean.par0==15 and dd_gauss.mean.par0!=15
# ======================================================================

# ======================================================================
def test_names(): 
    "Check that the model has correct parameter names"

    model = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    parameters = ['mean','std','conc','mod','reftime','scale']
    
    for param in parameters:
        assert hasattr(model,param)
# ======================================================================

# ======================================================================
def test_pathway_labelling(): 
    "Check that the model has correct parameter names"

    exp = ex_4pdeer(1,2,pathways=[1])
    model = dipolarmodel(t,r,dd_gauss,bg_hom3d,experiment=exp)
    parameters = ['mean','std','conc','mod','reftime','scale']
    
    for param in parameters:
        assert hasattr(model,'reftime') and not hasattr(model,'reftime1') and hasattr(model,'mod') and not hasattr(model,'lam1')
# ======================================================================

# ======================================================================
def test_pathway_labelling2(): 
    "Check that the model has correct parameter names"

    exp = ex_4pdeer(1,2,pathways=[1,2])
    model = dipolarmodel(t,r,dd_gauss,bg_hom3d,experiment=exp)
    parameters = ['mean','std','conc','mod','reftime','scale']
    
    for param in parameters:
        assert hasattr(model,'reftime1') and hasattr(model,'reftime2') and hasattr(model,'lam2') and hasattr(model,'lam2')
# ======================================================================

# ======================================================================
def test_pathway_labelling3(): 
    "Check that the model has correct parameter names"

    exp = ex_4pdeer(1,2,pathways=[2,4])
    model = dipolarmodel(t,r,dd_gauss,bg_hom3d,experiment=exp)
    parameters = ['mean','std','conc','mod','reftime','scale']
    
    for param in parameters:
        assert hasattr(model,'reftime2') and hasattr(model,'reftime4') and hasattr(model,'lam2') and hasattr(model,'lam4')
# ======================================================================

# Fixtures
# ----------------------------------------------------------------------
t = np.linspace(-0.5,5,100)
r = np.linspace(2,5,50)
@fixture(scope='module')
def Bfcn():
    return lambda t,lam: bg_hom3d(t,50,lam)
@fixture(scope='module')
def Bfcn_pheno():
    return lambda t,_: bg_exp(t,0.1)
@fixture(scope='module')
def Pr():
    return dd_gauss(r,3,0.2)
@fixture(scope='module')
def V1path(Pr,Bfcn):
    return 1e5*dipolarkernel(t,r,mod=0.3,bg=Bfcn)@Pr
@fixture(scope='module')
def V1path_noB(Pr): 
    return 1e5*dipolarkernel(t,r,mod=0.3)@Pr
@fixture(scope='module')
def V1path_phenoB(Pr,Bfcn_pheno): 
    return 1e5*dipolarkernel(t,r,mod=0.3,bg=Bfcn_pheno)@Pr 
@fixture(scope='module')
def V2path(Pr,Bfcn): 
    return 1e5*dipolarkernel(t,r,pathways=[{'amp':0.6},{'amp':0.3,'reftime':0},{'amp':0.1,'reftime':2}],bg=Bfcn)@Pr
@fixture(scope='module')
def V3path(Pr,Bfcn): 
    return 1e5*dipolarkernel(t,r,pathways=[{'amp':0.5},{'amp':0.3,'reftime':0},{'amp':0.1,'reftime':2},{'amp':0.1,'reftime':5}],bg=Bfcn)@Pr
# ----------------------------------------------------------------------

# ======================================================================
def test_call_positional(V1path): 
    "Check that the model called via positional arguments responds correctly"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    
    Vsim = Vmodel(0.3,0.0,50,3,0.2,1e5)

    assert np.allclose(Vsim,V1path)
# ======================================================================

# ======================================================================
def test_call_keywords(V1path): 
    "Check that the model called via keyword arguments responds correctly"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    
    Vsim = Vmodel(mod=0.3,reftime=0.0,conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V1path)
# ======================================================================

# ======================================================================
def test_phenomenological_Bmodel(V1path_phenoB): 
    "Check model generation of a dipolar signal with a phenomelogical background"

    Vmodel = dipolarmodel(t,r,dd_gauss,Bmodel=bg_exp,npathways=1)
    
    Vsim = Vmodel(mod=0.3,reftime=0.0,mean=3,std=0.2,decay=0.1,scale=1e5)

    assert np.allclose(Vsim,V1path_phenoB)
   
# ======================================================================

# ======================================================================
def test_no_Bmodel(V1path_noB): 
    "Check model generation of a dipolar signal without background"

    Vmodel = dipolarmodel(t,r,dd_gauss,None,npathways=1)
    
    Vsim = Vmodel(mod=0.3,reftime=0.0,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V1path_noB)
    assert not hasattr(Vmodel,'Bmodel')
# ======================================================================

# ======================================================================
def test_model_1pathways(V1path): 
    "Check that the model with one dipolar pathway is correct"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    
    Vsim = Vmodel(mod=0.3,reftime=0.0,conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V1path)
# ======================================================================

# ======================================================================
def test_model_1pathways_background(V1path): 
    "Check that the model with one dipolar pathway is correct"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    
    Vsim = Vmodel(mod=0.3,reftime=0.0,conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V1path)
    assert hasattr(Vmodel,'Bmodel') and Vmodel.Bmodel is not None
    assert isinstance(Vmodel.Bmodel,Model)
# ======================================================================

# ======================================================================
def test_model_2pathways(V2path): 
    "Check that the model with two dipolar pathways is correct"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=2)
    
    Vsim = Vmodel(lam1=0.3,reftime1=0.0,lam2=0.1,
                    reftime2=2,conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V2path)
# ======================================================================

# ======================================================================
def test_model_3pathways(V3path): 
    "Check that the model with three dipolar pathways is correct"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=3)
    
    Vsim = Vmodel(lam1=0.3,reftime1=0.0,
                lam2=0.1,reftime2=2, lam3=0.1, reftime3=5,
                conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V3path)
# ======================================================================


# ======================================================================
def test_fit_1pathways(V1path): 
    "Check that the model can be correctly fitted with one dipolar pathway"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    
    result = fit(Vmodel,V1path,ftol=1e-4)

    assert np.allclose(result.model,V1path)
    assert hasattr(result,'bg') and result.bg is not None and isinstance(result.bg,np.ndarray)
    assert hasattr(result,'bgUncert') and result.bgUncert is not None and isinstance(result.bgUncert,UQResult)
# ======================================================================

# ======================================================================
def test_fit_renamed_background_parameter(V1path): 
    "Check that a model with a renamed background parameter can be fitted"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    Vmodel.rename_parameter('conc','c')

    assert hasattr(Vmodel.Bmodel,'c') and not hasattr(Vmodel.Bmodel,'conc')
    result = fit(Vmodel,V1path,ftol=1e-4)

    assert np.allclose(result.model,V1path)
    assert np.allclose(result.bg,result.evaluate(Vmodel.Bmodel,t))
# ======================================================================

# ======================================================================
def test_rename_parameter_background_conflict():
    "Check that a rename that fails on the background model leaves both models unchanged"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    # A parameter of the background model that is not one of Vmodel
    Vmodel.Bmodel.addnonlinear('extra')
    signature = list(Vmodel.signature)

    with raises(KeyError):
        Vmodel.rename_parameter('reftime','extra')

    assert hasattr(Vmodel,'reftime') and hasattr(Vmodel.Bmodel,'reftime')
    assert not hasattr(Vmodel,'extra')
    assert Vmodel.signature == signature
# ======================================================================

# ======================================================================
def test_fit_linked_distribution_parameters(Bfcn):
    "Check that a model with linked distance distribution parameters can be fitted"

    # Two Gaussians of equal width
    P = dd_gauss2(r,3,0.3,4,0.3,0.5,0.5)
    V = 1e5*dipolarkernel(t,r,mod=0.3,bg=Bfcn)@P
    Vmodel = link(dipolarmodel(t,r,dd_gauss2,bg_hom3d,npathways=1),std=['std1','std2'])
    Vmodel.mean1.par0 = 3
    Vmodel.mean2.par0 = 4
    Vmodel.std.par0 = 0.3
    Vmodel.mod.par0 = 0.3

    assert sorted(Vmodel.Bmodel._params) == ['conc','mod','reftime']
    result = fit(Vmodel,V,ftol=1e-4)

    assert np.allclose(result.model,V)
    assert np.allclose(result.bg,result.evaluate(Vmodel.Bmodel,t))
# ======================================================================

# ======================================================================
def test_link_background_parameters():
    "Check that linking background parameters links them in the background model too"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=2)
    Vmodel = link(Vmodel,c=['conc'],t0=['reftime1','reftime2'],lam=['lam2','mean'])

    assert sorted(Vmodel.Bmodel._params) == ['c','lam','lam1','t0']
    assert set(sorted(Vmodel.Bmodel._params)) <= set(sorted(Vmodel._params))
# ======================================================================

# ======================================================================
def test_fit_2pathways(V2path):
    "Check that the model can be correctly fitted with two dipolar pathways"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=2)
    Vmodel.reftime1.freeze(0)
    Vmodel.reftime2.freeze(2)
    
    result = fit(Vmodel,V2path,ftol=1e-4)

    assert np.allclose(result.model,V2path)
# ======================================================================

# ======================================================================
def test_fit_3pathways(V3path): 
    "Check that the model can be correctly fitted with three dipolar pathways"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=3)
    Vmodel.reftime1.freeze(0)
    Vmodel.reftime2.freeze(2)
    Vmodel.reftime3.freeze(5)
    
    result = fit(Vmodel,V3path,ftol=1e-4)

    assert np.allclose(result.model,V3path)
# ======================================================================

# ======================================================================
def test_fit_nonparametric_scalar_bounds(V1path,Pr):
    "Check that a non-parametric model can be fitted with scalar bounds on the distribution"

    Vmodel = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    Vmodel.P.set(lb=0)
    assert len(Vmodel.getmetadata()['units'])==Vmodel.Nparam

    result = fit(Vmodel,V1path,ftol=1e-4)

    # ovl normalizes its inputs in place: pass a copy of the shared fixture
    assert ovl(result.P,Pr.copy())>0.9
    assert len(result.PUncert.ci(95))==len(r)
# ======================================================================

# ======================================================================
def test_freeze_fit_linear(V1path):
    "Check that the model can be correctly fitted with a frozen linear parameter"
    
    dd_model = dd_gauss
    dd_model.std.freeze(0.25)

    assert dd_model.std.frozen and dd_model.std.value == 0.25
    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    assert Vmodel.std.frozen and Vmodel.std.value == 0.25
    
    result = fit(Vmodel,V1path,ftol=1e-4)

    assert np.allclose(result.std,0.25)
# ======================================================================
# Fixtures
# ----------------------------------------------------------------------
@fixture(scope='module')
def V1harm(Pr,Bfcn):
    return 1e5*dipolarkernel(t,r,pathways=[{'amp':0.7},{'amp':0.3,'reftime':0,'harmonic':1}],bg=Bfcn)@Pr
@fixture(scope='module')
def V2harm(Pr,Bfcn): 
    return 1e5*dipolarkernel(t,r,pathways=[{'amp':0.6},{'amp':0.3,'reftime':0,'harmonic':1},{'amp':0.1,'reftime':2,'harmonic':2}],bg=Bfcn)@Pr
@fixture(scope='module')
def V3harm(Pr,Bfcn): 
    return 1e5*dipolarkernel(t,r,pathways=[{'amp':0.5},{'amp':0.3,'reftime':0,'harmonic':1},{'amp':0.1,'reftime':2,'harmonic':2},{'amp':0.1,'reftime':5,'harmonic':3}],bg=Bfcn)@Pr
# ----------------------------------------------------------------------


# ======================================================================
def test_model_1harmonics(V1harm): 
    "Check that the model with one harmonic is correct"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1,harmonics=1)
    
    Vsim = Vmodel(mod=0.3,reftime=0.0,conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V1harm)
# ======================================================================

# ======================================================================
def test_model_2harmonics(V2harm): 
    "Check that the model with two different harmonics is correct"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=2,harmonics=[1,2])
    
    Vsim = Vmodel(lam1=0.3,reftime1=0.0,lam2=0.1,
                    reftime2=2,conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V2harm)
# ======================================================================

# ======================================================================
def test_model_3harmonics(V3harm): 
    "Check that the model with three different harmonics is correct"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=3,harmonics=[1,2,3])
    
    Vsim = Vmodel(lam1=0.3,reftime1=0.0,
                lam2=0.1,reftime2=2, lam3=0.1, reftime3=5,
                conc=50,mean=3,std=0.2,scale=1e5)

    assert np.allclose(Vsim,V3harm)
# ======================================================================

# ======================================================================
def test_call_Pnonparametric(V1path): 
    "Check that the model with one dipolar pathway is correct"

    Vmodel = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    Vsim = Vmodel(mod=0.3,reftime=0.0,conc=50,P=1e5*dd_gauss(r,3,0.2))

    assert np.allclose(Vsim,V1path)
# ======================================================================

# ======================================================================
def test_fit_Pnonparametric(V1path,Pr): 
    "Check that the model with one dipolar pathway is correct"

    Vmodel = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    
    result = fit(Vmodel,V1path,ftol=1e-5)

    assert ovl(result.P,Pr)>0.975
# ======================================================================

# ======================================================================
def test_fit_Pnonparametric_normalization(V1path): 
    "Check that the model with one dipolar pathway is correct"

    Vmodel = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    
    result = fit(Vmodel,V1path,ftol=1e-5)

    assert np.isclose(np.trapezoid(result.P,r),1)
# ======================================================================

# ======================================================================
def test_fit_without_uq(V1path):
    "Check that a fit without uncertainty quantification returns the same values and void uncertainties"

    Vmodel = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    result = fit(Vmodel,V1path,ftol=1e-5)
    result_nouq = fit(Vmodel,V1path,ftol=1e-5,uq=False)

    assert np.array_equal(result_nouq.param,result.param) and np.array_equal(result_nouq.P,result.P)
    for uq in ['modUncert','PUncert','P_scaleUncert','bgUncert','modelUncert','paramUncert']:
        assert getattr(result_nouq,uq).type=='void'
    assert 'Model parameters' in str(result_nouq)
# ======================================================================

# ======================================================================
def test_fit_jacobian_choice(V1path): 
    "Check that fits use the variable-projection Jacobian, unless several amplitudes of a parametric model can reach zero"
    from deerlab.fit import _prepare_fit
    nonparametric = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    parametric = dipolarmodel(t,r,dd_gauss2,bg_hom3d,npathways=1)
    assert _prepare_fit(nonparametric,V1path).problem._jacobian == 'varpro'
    # Amplitudes held above the floor
    assert _prepare_fit(parametric,V1path).problem._jacobian == 'varpro'
    # No floor with regularization: the amplitudes can reach zero
    assert _prepare_fit(parametric,V1path,reg=True).problem._jacobian == '2-point'
# ======================================================================

# ======================================================================
def test_fit_parametric_not_regularized(V1path): 
    "Check that reg='auto' regularizes non-parametric models, but not parametric models with several amplitudes"
    Vmodel = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    assert fit(Vmodel,V1path,ftol=1e-5).regparam > 0
    for Pmodel in [dd_gauss2, dd_gauss3]:
        Vmodel = dipolarmodel(t,r,Pmodel,bg_hom3d,npathways=1)
        assert fit(Vmodel,V1path,ftol=1e-5).regparam == 0
    # The three-Gaussian fit recovers the distribution
    result = fit(Vmodel,V1path,ftol=1e-5)
    P = result.evaluate(dd_gauss3,r)
    assert ovl(P/np.trapezoid(P,r),dd_gauss(r,3,0.2)) > 0.95
    # Regularization can still be requested explicitly, or with a value of the regularization parameter
    assert fit(Vmodel,V1path,ftol=1e-5,reg=True).regparam > 0
    assert fit(Vmodel,V1path,ftol=1e-5,regparam=0.5).regparam == 0.5
# ======================================================================

# ======================================================================
def test_fit_parametric_zero_amplitude_column(): 
    "Check that a two-Gaussian fit does not fail when the design matrix of the amplitudes becomes singular (issue #534)"
    experiment = ex_4pdeer(0.3, 6.0, pathways=[1])
    P = dd_gauss2(r, mean1=3.2, std1=0.25, mean2=4.2, std2=0.35, amp1=0.6, amp2=0.4)
    V = dipolarmodel(t, r, experiment=experiment)(mod=0.35, reftime=0, conc=30, P=P) + whitegaussnoise(t, 0.01, seed=1)
    Vmodel = dipolarmodel(t, r, Pmodel=dd_gauss2, experiment=experiment)
    # The second Gaussian starts outside the distance range, so its amplitude column is exactly zero
    Vmodel.mean2.set(ub=20, par0=15)
    Vmodel.std2.set(par0=0.05)
    result = fit(Vmodel, V)
    assert np.isfinite(result.cost)
# ======================================================================

# Fixtures
# ----------------------------------------------------------------------
tdeer = np.linspace(-0.5,5,300)
tsifter = np.linspace(-2,4,300)
tridme = np.linspace(0,3,300)
tau1,tau2,tau3 = 1,2,3
@fixture(scope='module')
def V3pdeer(Pr,Bfcn): 
    return 1e5*dipolarkernel(tdeer,r,pathways=[{'amp':0.6},{'amp':0.3,'reftime':0},{'amp':0.1,'reftime':tau1}],bg=Bfcn)@Pr
@fixture(scope='module')
def V4pdeer(Pr,Bfcn): 
    return 1e5*dipolarkernel(tdeer,r,pathways=[{'amp':0.6},{'amp':0.3,'reftime':tau1},{'amp':0.1,'reftime':tau1+tau2}],bg=Bfcn)@Pr
@fixture(scope='module')
def Vfwd5pdeer(Pr,Bfcn): 
    return 1e5*dipolarkernel(tdeer,r,pathways=[{'amp':0.6},{'amp':0.3,'reftime':tau3},{'amp':0.1,'reftime':tau1}],bg=Bfcn)@Pr
@fixture(scope='module')
def Vrev5pdeer(Pr,Bfcn): 
    return 1e5*dipolarkernel(tdeer,r,pathways=[{'amp':0.6},{'amp':0.3,'reftime':tau3},{'amp':0.1,'reftime':tau2}],bg=Bfcn)@Pr
@fixture(scope='module')
def Vsifter(Pr,Bfcn): 
    return 1e5*dipolarkernel(tsifter,r,pathways=[{'amp':0.3},{'amp':0.5,'reftime':tau2-tau1,'harmonic':1},{'amp':0.1,'reftime':2*tau2,'harmonic':1/2},{'amp':0.1,'reftime':-2*tau1,'harmonic':1/2}],bg=Bfcn)@Pr
@fixture(scope='module')
def Vridme(Pr,Bfcn): 
    return 1e5*dipolarkernel(tridme,r,pathways=[{'amp':0.3},{'amp':0.5,'reftime':tau1},{'amp':0.1,'reftime':tau1+tau2},{'amp':0.1,'reftime':0}],bg=Bfcn)@Pr
# ----------------------------------------------------------------------

# ======================================================================
def test_ex_3pdeer_type(): 
    "Check the 3-pulse DEER experimental model."

    experiment = ex_3pdeer(tau1)

    assert isinstance(experiment,ExperimentInfo) 
# ======================================================================

# ======================================================================
def test_ex_3pdeer_fit(V3pdeer,Pr): 
    "Check the 3-pulse DEER experimental model."

    experiment = ex_3pdeer(tau1, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)
    result = fit(Vmodel,V3pdeer,ftol=1e-5)

    assert np.allclose(V3pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ======================================================================

# ======================================================================
def test_ex_4pdeer_type(): 
    "Check the 4-pulse DEER experimental model."

    experiment = ex_4pdeer(tau1,tau2)

    assert isinstance(experiment,ExperimentInfo) 
# ======================================================================

# ======================================================================
def test_ex_4pdeer_fit(V4pdeer,Pr): 
    "Check the 4-pulse DEER experimental model."

    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)
    result = fit(Vmodel,V4pdeer,ftol=1e-4)

    assert np.allclose(V4pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ======================================================================

# ======================================================================
def test_ex_4pdeer_pulselength(): 
    "Check the 4-pulse DEER experimental model."

    pulselength = 0.1
    experiment = ex_4pdeer(tau1,tau2, pathways=[1], pulselength=pulselength)
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)

    assert np.isclose(Vmodel.reftime.ub - Vmodel.reftime.lb,6*pulselength)
# ======================================================================

# ======================================================================
def test_ex_rev5pdeer_type(): 
    "Check the reverse 5-pulse DEER experimental model."

    experiment = ex_rev5pdeer(tau1,tau2,tau3)

    assert isinstance(experiment,ExperimentInfo) 
# ======================================================================

# ======================================================================
def test_ex_rev5pdeer_fit(Vrev5pdeer,Pr): 
    "Check the reverse 5-pulse DEER experimental model in fitting."

    experiment = ex_rev5pdeer(tau1,tau2,tau3, pathways=[1,5,3])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)
    result = fit(Vmodel,Vrev5pdeer,ftol=1e-4)

    assert np.allclose(Vrev5pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ======================================================================

# ======================================================================
def test_ex_rev5pdeer_pulselength(): 
    "Check the 5-pulse DEER experimental model."

    pulselength = 0.1
    experiment = ex_rev5pdeer(tau1,tau2,tau3, pathways=[1], pulselength=pulselength)
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)

    assert np.isclose(Vmodel.reftime.ub - Vmodel.reftime.lb,6*pulselength)
# ======================================================================

# ======================================================================
def test_ex_fwd5pdeer_type(): 
    "Check the forward 5-pulse DEER experimental model."

    experiment = ex_fwd5pdeer(tau1,tau2,tau3)

    assert isinstance(experiment,ExperimentInfo) 
# ======================================================================

# ======================================================================
def test_ex_fwd5pdeer_fit(Vfwd5pdeer,Pr): 
    "Check the forward 5-pulse DEER experimental model in fitting."

    experiment = ex_fwd5pdeer(tau1,tau2,tau3, pathways=[1,5,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)
    result = fit(Vmodel,Vfwd5pdeer,ftol=1e-4)

    assert np.allclose(Vfwd5pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ========
# ==============================================================

# ======================================================================
def test_ex_fwd5pdeer_pulselength(): 
    "Check the forward 5-pulse DEER experimental model."

    pulselength = 0.1
    experiment = ex_fwd5pdeer(tau1,tau2,tau3, pathways=[1], pulselength=pulselength)
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)

    assert np.isclose(Vmodel.reftime.ub - Vmodel.reftime.lb,6*pulselength)
# ======================================================================

# ======================================================================
def test_ex_sifter_type(): 
    "Check the SIFTER experimental model."

    experiment = ex_sifter(tau1,tau2)

    assert isinstance(experiment,ExperimentInfo) 
# ======================================================================

# ======================================================================
def test_ex_sifter_fit(Vsifter,Pr): 
    "Check the SIFTER experimental model in fitting."

    experiment = ex_sifter(tau1,tau2)
    Vmodel = dipolarmodel(tsifter,r,Bmodel=bg_hom3d,experiment=experiment)
    result = fit(Vmodel,Vsifter,ftol=1e-4)

    assert np.allclose(Vsifter,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ======================================================================

# ======================================================================
def test_ex_sifter_pulselength(): 
    "Check the SIFTER experimental model."

    pulselength = 0.1
    experiment = ex_sifter(tau1,tau2,pathways=[1], pulselength=pulselength)
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)

    assert np.isclose(Vmodel.reftime.ub - Vmodel.reftime.lb,6*pulselength)
# ======================================================================

# ======================================================================
def test_ex_ridme_type(): 
    "Check the RIDME experimental model."

    experiment = ex_ridme(tau1,tau2)

    assert isinstance(experiment,ExperimentInfo) 
# ======================================================================

# ======================================================================
def test_ex_ridme_fit(Vridme, Pr): 
    "Check the RIDME experimental model in fitting."

    experiment = ex_ridme(tau1, tau2, pathways=[1,2,3])
    Vmodel = dipolarmodel(tridme, r, Bmodel=bg_hom3d, experiment=experiment)
    result = fit(Vmodel, Vridme, ftol=1e-4)

    assert np.allclose(Vridme, result.model, rtol=1e-3) and ovl(result.P/1e5, Pr)>0.975
# ======================================================================

# ======================================================================
def test_ex_ridme_pulselength(): 
    "Check the RIDME experimental model."

    pulselength = 0.1
    experiment = ex_ridme(tau1,tau2,pathways=[1], pulselength=pulselength)
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment)

    assert np.isclose(Vmodel.reftime.ub - Vmodel.reftime.lb,6*pulselength)
# ======================================================================

# ======================================================================
def test_orisel(): 
    "Check that dipolar models with orientation selection work"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    Vmodelorisel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1,orisel=lambda theta: np.ones_like(theta),gridsize=5000)

    Vref = Vmodel(mean=3,std=0.2,mod=0.3,reftime=0,conc=200,scale=1e2)
    Vorisel = Vmodelorisel(mean=3,std=0.2,mod=0.3,reftime=0,conc=200,scale=1e2)

    assert np.allclose(Vref,Vorisel,rtol=1e-4)
# ======================================================================


# ======================================================================
def test_excitationbandwidth(): 
    "Check that dipolar models with limited excitation bandwidth work"

    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    Vmodelorisel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1,excbandwidth=1e8,gridsize=5000)

    Vref = Vmodel(mean=3,std=0.2,mod=0.3,reftime=0,conc=200,scale=1e2)
    Vorisel = Vmodelorisel(mean=3,std=0.2,mod=0.3,reftime=0,conc=200,scale=1e2)

    assert np.allclose(Vref,Vorisel,rtol=1e-4)
# ======================================================================

# ======================================================================
def test_twospin_modelstructure(): 
    "Check that the multi-spin model has the correct number of nonlinear parameters"

    model = dipolarmodel(t,Pmodel=dd_gauss,spins=2)

    assert model.Nnonlin==5 and model.Nlin==1 and model.Nparam==6
# ======================================================================

# ======================================================================
def test_threespin_modelstructure(): 
    "Check that the multi-spin model has the correct number of nonlinear parameters"

    model = dipolarmodel(t,spins=3,npathways=1)

    assert model.Nnonlin==13 and model.Nlin==1 and model.Nparam==14
# ======================================================================

# ======================================================================
def test_fourspin_modelstructure(): 
    "Check that the multi-spin model has the correct number of nonlinear parameters"

    triangles = [[0,1,5],[0,3,4],[1,2,4],[2,3,5]]

    model = dipolarmodel(t,spins=4,npathways=1,triangles=triangles)

    assert model.Nnonlin==31 and model.Nlin==1 and model.Nparam==32
# ======================================================================

# ======================================================================
def test_threespin_simulation(): 
    "Check that the multi-spin model runs fully without crashing"

    model = dipolarmodel(t,spins=3,npathways=1)
    
    Vsim = model(lam1=0.5, reftime1=0, lamu=0.7, conc=50, rmean1=3, rmean2=3.2, rmean3=2.8,
               chol11=0.3, chol22=0.2, chol33=0.3, chol21=0, chol31=0, chol32=0, scale=1)
    
    # Check that there are modulations
    assert not np.mean(np.diff(Vsim))>0.025
# ======================================================================

# ======================================================================
def test_fourspin_simulation(): 
    "Check that the multi-spin model runs fully without crashing"

    triangles = [[0,1,5],[0,3,4],[1,2,4],[2,3,5]]
    model = dipolarmodel(t,spins=4,npathways=1,triangles=triangles)
    Vsim = model(lam1=0.1, reftime1=0, lamu=0.3, conc=50, rmean1=3, rmean2=3, rmean3=4, rmean4=3.5, 
            rmean5=4.5, rmean6=4.5, chol11=0.2, chol22=0.2, chol33=0.2, chol44=0.2, chol55=0.2, chol66=0.2,
            chol21=0, chol31=0, chol41=0, chol51=0, chol61=0, chol32=0, chol42=0, chol52=0, chol62=0, 
            chol43=0, chol53=0, chol63=0, chol54=0, chol64=0, chol65=0, scale=1)
    
    # Check that there are modulations
    assert not np.mean(np.diff(Vsim))>0.025
# ======================================================================

# ======================================================================
def test_parametrization_reftimes_model(): 
    "Check that the parametrization leads to the correct model"

    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment, parametrization='reftimes')

    assert hasattr(Vmodel,'reftime1') and hasattr(Vmodel,'reftime2')
# ======================================================================

# ======================================================================
def test_parametrization_reftimes_fit(V4pdeer,Pr): 
    "Check that the parametrization leads to the correct analysis results"

    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment, parametrization='reftimes')
    result = fit(Vmodel,V4pdeer,ftol=1e-4)

    assert np.allclose(V4pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ======================================================================

# ======================================================================
def test_parametrization_delays_model(): 
    "Check that the parametrization leads to the correct model"

    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment, parametrization='delays')

    assert hasattr(Vmodel,'tau1') and hasattr(Vmodel,'tau2')
# ======================================================================

# ======================================================================
def test_parametrization_delays_fit(V4pdeer,Pr): 
    "Check that the parametrization leads to the correct analysis results"

    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment, parametrization='delays')
    result = fit(Vmodel,V4pdeer,ftol=1e-4)

    assert np.allclose(V4pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ======================================================================

# ======================================================================
def test_parametrization_shift_model(): 
    "Check that the parametrization leads to the correct model"

    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment, parametrization='shift')

    assert hasattr(Vmodel,'tshift')
# ======================================================================

# ======================================================================
def test_parametrization_shift_fit(V4pdeer,Pr): 
    "Check that the parametrization leads to the correct analysis results"

    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment, parametrization='shift')
    result = fit(Vmodel,V4pdeer,ftol=1e-4)

    assert np.allclose(V4pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
# ======================================================================

def test_docstring_dipolarmodel():
# ======================================================================
    "Check that the docstring includes all variables and keywords."
    assert_docstring(dipolarmodel)
# ======================================================================

def test_docstring_dipolarpenalty():
# ======================================================================
    "Check that the docstring includes all variables and keywords."
    assert_docstring(dipolarpenalty)
# ======================================================================

def test_docstring_ex_models():
# ======================================================================
    "Check that the docstring includes all variables and keywords."
    for model in [ex_3pdeer,ex_4pdeer,ex_fwd5pdeer,ex_rev5pdeer,ex_sifter,ex_ridme,ex_dqc]:
        assert_docstring(model)
# ======================================================================
# ======================================================================
def test_penalty_parametric_distribution_order():
    "Check that a penalty passes the parameters of a parametric distribution in the right order"
    from deerlab import regoperator
    penalty = dipolarpenalty(dd_gauss2, r, 'smoothness')
    values = {'mean1':3, 'std1':0.3, 'mean2':4.5, 'std2':0.4, 'amp1':0.4, 'amp2':0.6}
    ref = regoperator(r,2)@dd_gauss2(r,*[values[name] for name in dd_gauss2._order()])
    assert np.allclose(penalty.penaltyfcn(1,*[values[name] for name in penalty.signature]), ref)
# ======================================================================

# ======================================================================
def test_background_lam_not_last(V1path):
    "Check that a background model can take the modulation depth before its other parameters"
    Bmodel = Model(lambda t, lam, conc, k: bg_hom3d(t,conc,lam)*np.exp(-k*np.abs(t)), constants='t')
    Vmodel = dipolarmodel(t,r,dd_gauss,Bmodel,npathways=1)
    V = Vmodel(mean=3,std=0.2,conc=50,k=0,mod=0.3,reftime=0,scale=1e5)
    assert np.allclose(V,V1path)
    # The background model used for the fitted background
    ref = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1).Bmodel(t,conc=50,mod=0.3,reftime=0)
    assert np.allclose(Vmodel.Bmodel(t,conc=50,k=0,mod=0.3,reftime=0),ref)
# ======================================================================

# ======================================================================
def test_relate_background_parameters(V4pdeer,Pr):
    "Check that relating background parameters also relates them in the background model"
    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = relate(dipolarmodel(tdeer,r,Bmodel=bg_hom3d,experiment=experiment), lam2=lambda lam1: lam1/3)
    assert set(Vmodel.Bmodel._params) <= set(Vmodel._params)
    result = fit(Vmodel,V4pdeer,ftol=1e-4)
    assert np.allclose(V4pdeer,result.model,rtol=1e-3) and ovl(result.P/1e5,Pr)>0.975
    assert np.allclose(result.bg,result.evaluate(Vmodel.Bmodel,tdeer))

    # A background parameter related to a parameter of the distance distribution
    Vmodel = relate(dipolarmodel(tdeer,r,dd_gauss,bg_hom3d,experiment=experiment), conc=lambda mean: 50*mean/3)
    assert set(Vmodel.Bmodel._params) <= set(Vmodel._params)
    Bvalues = dict(lam1=0.3,lam2=0.1,reftime1=tau1,reftime2=tau1+tau2)
    ref = dipolarmodel(tdeer,r,dd_gauss,bg_hom3d,experiment=experiment).Bmodel(tdeer,conc=50,**Bvalues)
    assert np.allclose(Vmodel.Bmodel(tdeer,mean=3,**Bvalues),ref)
# ======================================================================

# ======================================================================
def test_copy_has_own_background_model():
    "Check that renaming a parameter in a copy of a dipolar model leaves the original's background model unchanged"
    from copy import copy
    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    newmodel = copy(Vmodel)
    newmodel.rename_parameter('reftime','tref')
    assert 'reftime' in Vmodel.Bmodel._params and 'tref' not in Vmodel.Bmodel._params
    assert 'tref' in newmodel.Bmodel._params
# ======================================================================

# ======================================================================
def test_assign_background_model():
    "Check that an assigned background model follows later renames and links of the dipolar model"
    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    replacement = Vmodel.Bmodel.copy()
    Vmodel.Bmodel = replacement
    assert Vmodel.Bmodel is replacement

    Vmodel.rename_parameter('reftime','tref')
    assert 'tref' in Vmodel.Bmodel._params and 'reftime' not in Vmodel.Bmodel._params
    Vlinked = link(Vmodel, c=['conc'])
    assert 'c' in Vlinked.Bmodel._params and 'conc' not in Vlinked.Bmodel._params

    # The renamed background model evaluates under the new names
    ref = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1).Bmodel(t,mod=0.3,reftime=0.5,conc=50)
    assert np.allclose(Vlinked.Bmodel(t,mod=0.3,tref=0.5,c=50),ref)
# ======================================================================

# ======================================================================
def test_assign_background_model_none():
    "Check that assigning None removes the background model, and that other values are rejected"
    Vmodel = dipolarmodel(t,r,dd_gauss,bg_hom3d,npathways=1)
    with raises(TypeError):
        Vmodel.Bmodel = 3
    assert isinstance(Vmodel.Bmodel,Model)
    Vmodel.Bmodel = None
    assert not hasattr(Vmodel,'Bmodel')
    Vmodel.rename_parameter('reftime','tref')
# ======================================================================

# ======================================================================
def test_link_records_linked_names_dipolar():
    "Check that linking parameters of a dipolar model records the linked names, also in the background model"
    experiment = ex_4pdeer(tau1,tau2, pathways=[1,2])
    Vmodel = link(dipolarmodel(tdeer,r,dd_gauss,bg_hom3d,experiment=experiment), lam=['lam1','lam2'])
    assert Vmodel.lam.linked == ('lam1','lam2')
    assert Vmodel.Bmodel.lam.linked == ('lam1','lam2')
# ======================================================================

# ======================================================================
def _bimodal_long_trace(scale=1):
    "Long two-Gaussian trace on which fits with qp or fnnls switched the second Gaussian off before the amplitude floor"
    t = np.arange(0.1, 5.8, step=0.012)
    r = np.linspace(2, 6, 150)
    experiment = ex_4pdeer(0.3, 6.0, pathways=[1])
    r_true = np.linspace(1.5, 6.5, 300)
    P = np.interp(r, r_true, dd_gauss2(r_true, mean1=3.2, std1=0.25, mean2=4.2, std2=0.35, amp1=0.6, amp2=0.4))
    V = dipolarmodel(t, r, experiment=experiment)(mod=0.35, reftime=0.3, conc=30, P=P)
    V = V/np.max(V) + whitegaussnoise(t, 0.02, seed=1)
    return t, r, experiment, P, scale*V

@pytest.mark.parametrize('nnlsSolver', ['qp', 'fnnls'])
def test_amplitude_floor_keeps_components(nnlsSolver):
    "Check that the lower bound on the amplitudes keeps both Gaussians of dd_gauss2 in the fit"
    t, r, experiment, P, V = _bimodal_long_trace()
    Vmodel = dipolarmodel(t, r, Pmodel=dd_gauss2, experiment=experiment)
    overlap = lambda result: ovl(result.evaluate(dd_gauss2, r)/np.trapezoid(result.evaluate(dd_gauss2, r), r), P/np.trapezoid(P, r))

    result = fit(Vmodel, V, nnlsSolver=nnlsSolver)
    assert min(result.amp1, result.amp2) > 0.1*max(result.amp1, result.amp2)
    assert overlap(result) > 0.9
# ======================================================================

# ======================================================================
def test_amplitude_floor_scale_invariant():
    "Check that the amplitude floor follows the scale of the data"
    t, r, experiment, _, V = _bimodal_long_trace()
    Vmodel = dipolarmodel(t, r, Pmodel=dd_gauss2, experiment=experiment)
    P1 = fit(Vmodel, V, nnlsSolver='qp').evaluate(dd_gauss2, r)
    P2 = fit(Vmodel, 1000*V, nnlsSolver='qp').evaluate(dd_gauss2, r)
    assert np.allclose(P2/np.trapezoid(P2, r), P1/np.trapezoid(P1, r), rtol=1e-4, atol=1e-6)
# ======================================================================

# ======================================================================
def test_amplitude_floor_warning():
    "Check that an amplitude ending at its lower bound gives a warning"
    x = np.linspace(0, 10, 100)
    # The second component is not in the data, which want a negative amplitude for it
    model = Model(lambda k: np.stack([np.exp(-k*x), x/10]).T)
    model.k.set(lb=0.01, ub=10, par0=1)
    model.addlinear('amp1', lb=0)
    model.addlinear('amp2', lb=0)
    y = np.exp(-0.5*x) - 0.05*x/10 + whitegaussnoise(x, 0.01, seed=1)
    with pytest.warns(UserWarning, match='amp2'):
        fit(model, y)
# ======================================================================

# ======================================================================
def test_amplitude_floor_inverted_data():
    "Check that data without a positive scale get no amplitude floor, and no warnings"
    t, r, experiment, _, V = _bimodal_long_trace()
    Vmodel = dipolarmodel(t, r, Pmodel=dd_gauss2, experiment=experiment)
    with warnings.catch_warnings():
        warnings.filterwarnings('error', message='The amplitude')
        warnings.filterwarnings('error', category=RuntimeWarning)
        result = fit(Vmodel, -V)
    assert result.amp1 >= 0 and result.amp2 >= 0
    # R² is undefined for the constant fit
    assert np.isnan(result.stats['R2'])
# ======================================================================

# ======================================================================
def test_location_bounds_follow_r():
    "Check that the location parameters of a parametric distribution are bounded to the distance axis"
    t = np.linspace(0, 3, 50)
    r = np.linspace(2, 6, 60)
    Vmodel = dipolarmodel(t, r, Pmodel=dd_gauss3)
    for name in ['mean1', 'mean2', 'mean3']:
        assert getattr(Vmodel, name).lb == 2 and getattr(Vmodel, name).ub == 6
    # Other parameters and the built-in model are unchanged
    assert Vmodel.std1.lb == dd_gauss3.std1.lb and Vmodel.std1.ub == dd_gauss3.std1.ub
    assert dd_gauss3.mean1.lb == 1 and dd_gauss3.mean1.ub == 20
# ======================================================================

# ======================================================================
def test_location_bounds_keep_tighter_bounds():
    "Check that tighter user bounds on a location parameter are kept, and start values move onto r"
    t = np.linspace(0, 3, 50)
    r = np.linspace(2, 3, 60)
    Pmodel = deepcopy(dd_gauss2)
    Pmodel.mean1.set(lb=2.2, ub=2.8)
    Vmodel = dipolarmodel(t, r, Pmodel=Pmodel)
    assert Vmodel.mean1.lb == 2.2 and Vmodel.mean1.ub == 2.8
    assert Vmodel.mean2.lb == 2 and Vmodel.mean2.ub == 3
    assert Vmodel.mean2.par0 == 3
# ======================================================================

# ======================================================================
def test_fit_rejects_snlls_settings(V1path):
    "Check that fit rejects the snlls arguments it sets itself"
    Vmodel = dipolarmodel(t,r,Bmodel=bg_hom3d,npathways=1)
    with raises(TypeError, match='extrapenalty'):
        fit(Vmodel,V1path,extrapenalty=lambda nonlin,lin: lin)
    with raises(TypeError, match='jacobian'):
        fit(Vmodel,V1path,jacobian='2-point')
# ======================================================================
