from collections import namedtuple
from deerlab.whitegaussnoise import whitegaussnoise
from deerlab.model import Model
from deerlab.fit import fit
import numpy as np 
import pytest
import os 
from deerlab.utils import store_pickle, read_pickle

# Fixtures 
# ----------------------------------------------------------------
x = np.linspace(0,10,80)

def gauss(axis,mean,std): 
    return np.exp(-(axis-mean)**2/std**2/2)
def gauss_fixed_axis(mean,std): 
    return gauss(x,mean,std)

def bigauss(axis,mean1,mean2,std1,std2,amp1,amp2):
    return amp1*gauss(axis,mean1,std1) + amp2*gauss(axis,mean2,std2)
def bigauss_fixed_axis(mean1,mean2,std1,std2,amp1,amp2):
    return bigauss(x,mean1,mean2,std1,std2,amp1,amp2)

def bigauss_design_matrix(axis,mean1,mean2,std1,std2):
    return np.atleast_2d([gauss(axis,mean1,std1), gauss(axis,mean2,std2)]).T
def bigauss_design_matrix_fixed_axis(mean1,mean2,std1,std2):
    return bigauss_design_matrix(x,mean1,mean2,std1,std2)

def identity_matrix(axis):
    return np.eye(len(axis))
def identity_matrix_fixed_axis():
    return identity_matrix(x)

def scaled_identity_matrix(axis,scale):
    return scale*np.eye(len(axis))
def scaled_identity_matrix_fixed_axis(scale):
    return scaled_identity_matrix(x,scale)

@pytest.fixture(scope='module')
def mock_x():
    return x

@pytest.fixture(scope='module')
def mock_data(mock_x):
    data = bigauss(mock_x,mean1=3,mean2=4,std1=0.5,std2=0.2,amp1=0.5,amp2=0.6)
    return data

@pytest.fixture(scope='module')
def mock_data_noise(mock_x):
    data = bigauss(mock_x,mean1=3,mean2=4,std1=0.5,std2=0.2,amp1=0.5,amp2=0.6)
    data += whitegaussnoise(mock_x,0.01,seed=1)
    return data

model_types = ['parametric','semiparametric','semiparametric_vec',
                'nonparametric','nonparametric_vec','nonparametric_vec_normalized']

def _generate_model(type,fixed_axis=False):
    if type=='parametric':
        if fixed_axis:
            model = Model(bigauss_fixed_axis)
        else:
            model = Model(bigauss,constants='axis')
        model.mean1.set(lb=0, ub=10, par0=2)
        model.mean2.set(lb=0, ub=10, par0=4)
        model.std1.set(lb=0.1, ub=5, par0=0.2)
        model.std2.set(lb=0.1, ub=5, par0=0.2)
        model.amp1.set(lb=0, ub=5, par0=1)
        model.amp2.set(lb=0, ub=5, par0=1)
    elif type=='semiparametric': 
        if fixed_axis:
            model = Model(bigauss_design_matrix_fixed_axis)
        else:
            model = Model(bigauss_design_matrix,constants='axis')
        model.mean1.set(lb=0, ub=10, par0=2)
        model.mean2.set(lb=0, ub=10, par0=4)
        model.std1.set(lb=0.1, ub=5, par0=0.2)
        model.std2.set(lb=0.1, ub=5, par0=0.2)
        model.addlinear('amp1',lb=0, ub=5)
        model.addlinear('amp2',lb=0, ub=5)
    elif type=='semiparametric_vec': 
        if fixed_axis:
            model = Model(bigauss_design_matrix_fixed_axis)
        else:
            model = Model(bigauss_design_matrix,constants='axis')
        model.mean1.set(lb=0, ub=10, par0=2)
        model.mean2.set(lb=0, ub=10, par0=4)
        model.std1.set(lb=0.01, ub=5, par0=0.2)
        model.std2.set(lb=0.01, ub=5, par0=0.2)
        model.addlinear('amps',lb=0, ub=5, vec=2)
    elif type=='nonparametric':
        if fixed_axis:
            model = Model(bigauss_design_matrix_fixed_axis(3,4,0.5,0.2))
        else:
            model = Model(lambda axis: bigauss_design_matrix(axis,3,4,0.5,0.2),constants='axis')        
        model.addlinear('amp1',lb=0)
        model.addlinear('amp2',lb=0)
    elif type=='nonparametric_vec': 
        if fixed_axis:
            model = Model(identity_matrix_fixed_axis)
        else:
            model = Model(identity_matrix,constants='axis')       
        model.addlinear('dist',lb=0,vec=len(x))
    elif type=='nonparametric_vec_normalized':
        if fixed_axis:
            model = Model(identity_matrix_fixed_axis)
        else:
            model = Model(identity_matrix,constants='axis')    
        model.addlinear('dist',lb=0,vec=len(x),normalization=lambda dist:dist/np.sum(dist))        
    return model
# ----------------------------------------------------------------

def test_construction_length():
# ================================================================
    "Check that the model is contructed correctly with the appropiate number of parameters"
    model = Model(gauss_fixed_axis)

    assert model.Nparam==2
# ================================================================

def test_construction_names():
# ================================================================
    "Check that the model is contructed correctly with the correct parameter names"
    model = Model(gauss_fixed_axis)

    assert 'mean' in model._params and 'std' in model._params
# ================================================================

def test_parameters_set():
# ================================================================
    "Check that attributes of the parameters are editable"
    model = Model(gauss_fixed_axis)
    model.mean.set(lb=0,ub=10)

    assert getattr(model.mean,'lb')==0 and getattr(model.mean,'ub')==10 
# ================================================================

def test_parameters_setas():
# ================================================================
    "Check that attributes can be set to that of another parameter"
    modelref = Model(gauss_fixed_axis)
    modelref.mean.set(lb=0,ub=10)

    model = Model(gauss_fixed_axis)
    model.mean.setas(modelref.mean)

    assert getattr(model.mean,'lb')==getattr(modelref.mean,'lb') and getattr(model.mean,'ub')==getattr(modelref.mean,'ub') 
# ================================================================

def test_call_keywords():
# ================================================================
    "Check that calling the model with parameter returns the correct response"
    model = Model(gauss_fixed_axis)
    response  = model(mean=3,std=0.5)
    reference = gauss_fixed_axis(mean=3,std=0.5)

    assert np.allclose(response,reference)
# ================================================================

def test_call_positional():
# ================================================================
    "Check that calling the model with parameter returns the correct response"
    model = Model(gauss_fixed_axis)
    response  = model(3,0.5)
    reference = gauss_fixed_axis(3,0.5)
    
    assert np.allclose(response,reference)
# ================================================================

def test_call_mixed():
# ================================================================
    "Check that calling the model with parameter returns the correct response"
    model = Model(gauss_fixed_axis)
    response  = model(3,std=0.5)
    reference = gauss_fixed_axis(3,0.5)

    assert np.allclose(response,reference)
# ================================================================


def test_addlinear_length():
# ================================================================
    "Check that the model is contructed correctly with the appropiate number of parameters"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('amp1',lb=0)
    model.addlinear('amp2',lb=0)

    assert model.Nparam==6
# ================================================================

def test_addlinear_names():
# ================================================================
    "Check that linear parameters can be properly added"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('amp1',lb=0)
    model.addlinear('amp2',lb=0)

    assert 'amp1' in model._params and 'amp2' in model._params
# ================================================================

def test_addlinear_set():
# ================================================================
    "Check that attributes of the linear parameters are editable"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('amp1')
    model.amp1.set(lb=0,ub=10)

    assert getattr(model.amp1,'lb')==0 and getattr(model.amp1,'ub')==10 
# ================================================================

def test_addlinear_normalization():
# ================================================================
    "Check that linear parameters can be properly added with a normalization function"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('amp1',lb=0, normalization=lambda x: 2*x)
    model.addlinear('amp2',lb=0, normalization=lambda x: 3*x)

    assert 'amp1' in model._params and 'amp2' in model._params
# ================================================================

def test_addlinear_call_keywords():
# ================================================================
    "Check that calling the model with parameters returns the correct response"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('amp1')
    model.addlinear('amp2')
    response = model(mean1=3,mean2=4,std1=0.2,std2=0.3,amp1=0.5,amp2=0.4)
    reference = bigauss_fixed_axis(mean1=3,mean2=4,std1=0.2,std2=0.3,amp1=0.5,amp2=0.4)

    assert np.allclose(response,reference)
# ================================================================


def test_addlinear_call_positional():
# ================================================================
    "Check that calling the model with parameters returns the correct response"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('amp1')
    model.addlinear('amp2')
    response = model(3,4,0.2,0.3,0.5,0.4)
    reference = bigauss_fixed_axis(3,4,0.2,0.3,0.5,0.4)

    assert np.allclose(response,reference)
# ================================================================

def test_addlinear_call_mixed():
# ================================================================
    "Check that calling the model with parameters returns the correct response"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('amp1')
    model.addlinear('amp2')
    response = model(3,4,0.2,std2=0.3,amp1=0.5,amp2=0.4)
    reference = bigauss_fixed_axis(3,4,0.2,std2=0.3,amp1=0.5,amp2=0.4)

    assert np.allclose(response,reference)
# ================================================================

# ================================================================
def test_addlinear_vector_length():
    "Check that linear parameters can be defined as vectors"
    model = Model(identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=100)

    assert model.Nparam==100
# ================================================================

# ================================================================
def test_addlinear_vector_names():
    "Check that linear parameters can be defined as vectors"
    model = Model(identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=100)

    assert 'gaussian' in model._params 
# ================================================================

def test_addlinear_vector_set():
# ================================================================
    "Check that attributes of the vector linear parameters are editable"
    model = Model(identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=100)
    model.gaussian.set(lb=np.zeros(100))

    assert np.allclose(getattr(model.gaussian,'lb'),np.zeros(100)) 
# ================================================================

def test_addlinear_vector_call_keywords():
# ================================================================
    "Check that calling the model with scalar and vector parameters returns the correct response"
    model = Model(identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=len(x))
    reference = bigauss_fixed_axis(mean1=3,mean2=4,std1=0.2,std2=0.3,amp1=0.5,amp2=0.4)
    response = model(gaussian=reference)

    assert np.allclose(response,reference)
# ================================================================

def test_addlinear_vector_call_positional():
# ================================================================
    "Check that calling the model with scalar and vector parameters returns the correct response"
    model = Model(identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=len(x))
    reference = bigauss_fixed_axis(3,4,0.2,0.3,0.5,0.4)
    response = model(reference)

    assert np.allclose(response,reference)
# ================================================================

def test_mixed_vector_length():
# ================================================================
    "Check the definition of scalar nonlinear parameters and vector linear parameters"
    model = Model(scaled_identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=100)

    assert model.Nparam==101
# ================================================================

def test_mixed_vector_names():
# ================================================================
    "Check the definition of scalar nonlinear parameters and vector linear parameters"
    model = Model(scaled_identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=100)

    assert 'gaussian' in model._params  and 'scale' in model._params 
# ================================================================

def test_mixed_vector_call_keywords():
# ================================================================
    "Check that calling the model with scalar and vector parameters returns the correct response"
    model = Model(scaled_identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=len(x))
    reference = 5*bigauss_fixed_axis(mean1=3,mean2=4,std1=0.2,std2=0.3,amp1=0.5,amp2=0.4)
    response = model(scale=5,gaussian=reference/5)

    assert np.allclose(response,reference)
# ================================================================

def test_mixed_vector_call_positional():
# ================================================================
    "Check that calling the model with scalar and vector parameters returns the correct response"
    model = Model(scaled_identity_matrix_fixed_axis)
    model.addlinear('gaussian', vec=len(x))
    reference = 5*bigauss_fixed_axis(3,4,0.2,0.3,0.5,0.4)
    response = model(5,reference/5)

    assert np.allclose(response,reference)
# ================================================================

def test_addnonlinear_length():
# ================================================================
    "Check that the model is contructed correctly with the appropiate number of parameters"
    model = Model(gauss_fixed_axis)
    model.addnonlinear('trivial1',lb=0)
    model.addnonlinear('trivial2',lb=0)

    assert model.Nparam==4
# ================================================================

def test_addnonlinear_names():
# ================================================================
    "Check that linear parameters can be properly added"
    model = Model(gauss_fixed_axis)
    model.addnonlinear('trivial1',lb=0)
    model.addnonlinear('trivial2',lb=0)

    assert hasattr(model,'trivial1') and hasattr(model,'trivial2')
# ================================================================

def test_addnonlinear_set():
# ================================================================
    "Check that attributes of the linear parameters are editable"
    model = Model(gauss_fixed_axis)
    model.addnonlinear('trivial1')
    model.trivial1.set(lb=0,ub=10)

    assert getattr(model.trivial1,'lb')==0 and getattr(model.trivial1,'ub')==10 
# ================================================================

def test_addnonlinear_call_keywords():
# ================================================================
    "Check that calling the model with parameters returns the correct response"
    model = Model(gauss_fixed_axis)
    model.addnonlinear('trivial1')
    model.addnonlinear('trivial2')
    response = model(mean=3,std=0.2,trivial1=1,trivial2=1)
    reference = gauss_fixed_axis(mean=3,std=0.2)

    assert np.allclose(response,reference)
# ================================================================

def test_addnonlinear_call_positional():
# ================================================================
    "Check that calling the model with parameters returns the correct response"
    model = Model(gauss_fixed_axis)
    model.addnonlinear('trivial1')
    model.addnonlinear('trivial2')
    response = model(3,0.2,1,1)
    reference = gauss_fixed_axis(3,0.2)

    assert np.allclose(response,reference)
# ================================================================

# ======================================================================
def test_preserve_original(mock_data): 
    "Check that the original model is not changed by the function"
    model = Model(gauss_fixed_axis)
    model.mean.par0 = 3
    model.std.par0 = 0.2
    
    _ = fit(model,mock_data)
    assert sorted(model._params) == ['mean','std']
# ======================================================================

# ======================================================================
def test_preserve_original_signature(mock_data):
    "Check that fitting does not change the signature of the original model"
    model = Model(gauss_fixed_axis)
    model.mean.par0 = 3
    model.std.par0 = 0.2

    _ = fit(model,mock_data)
    _ = fit(model,mock_data)
    assert model.signature == ['mean','std']
# ======================================================================

# ======================================================================
def test_vector_parameter_scalar_attributes():
    "Check that scalar attributes of a vector parameter apply to all its elements"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.mean1.set(par0=2, lb=0, ub=10)
    model.mean2.set(par0=6, lb=0, ub=10)
    model.std1.set(par0=0.5, lb=0.1, ub=5)
    model.std2.set(par0=0.5, lb=0.1, ub=5)
    model.addlinear('amp', vec=2, par0=1, unit='a.u.')
    model.amp.set(lb=0)
    meta = model.getmetadata()
    assert all(len(meta[key])==model.Nparam for key in ['lb','ub','par0','frozen','linear','values','units'])
    assert np.all(meta['units'][-2:]=='a.u.')

    data = bigauss_fixed_axis(3,5,0.5,0.3,0.4,0.6)
    result = fit(model,data)
    assert np.allclose(result.amp,[0.4,0.6],rtol=1e-2)
# ======================================================================

# ======================================================================
def test_to_dict_vector_parameter():
    "Check that to_dict keeps all elements of a vector parameter"
    model = Model(identity_matrix_fixed_axis)
    model.addlinear('P', vec=len(x), lb=0, unit='nm')
    params = model.to_dict()['parameters']
    assert [param['name'] for param in params] == ['P']
    assert len(params[0]['lb'])==len(x) and np.all(params[0]['lb']==0)
    assert params[0]['unit'] == 'nm'
# ======================================================================

# ======================================================================
def test_fit_normalized_parameter_array_bound(mock_data):
    "Check that a normalized scalar linear parameter can have a one-element bound"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.mean1.set(par0=3, lb=0, ub=10)
    model.mean2.set(par0=4, lb=0, ub=10)
    model.std1.set(par0=0.5, lb=0.1, ub=5)
    model.std2.set(par0=0.2, lb=0.1, ub=5)
    model.addlinear('amp1', lb=[0], normalization=lambda amp1: 2*amp1)
    model.addlinear('amp2', lb=0)
    result = fit(model,mock_data)
    assert np.isclose(result.amp1,2*0.5,rtol=1e-2)
# ======================================================================

# ======================================================================
def test_fit_normalized_single_linear_parameter(mock_data_noise):
    "Check the uncertainty of a model whose only linear parameter is normalized"
    model = Model(gauss_fixed_axis)
    model.mean.set(par0=3, lb=1, ub=8)
    model.std.set(par0=0.5, lb=0.1, ub=3)
    model.addlinear('amp', lb=0, normalization=lambda amp: 2*amp)
    data = gauss_fixed_axis(3,0.5)*0.5 + whitegaussnoise(x,0.01,seed=1)
    result = fit(model,data)
    assert np.isclose(result.amp,2*0.5,rtol=5e-2)
    # Each parameter's uncertainty carries its own bounds
    assert result.meanUncert.lb==1 and result.meanUncert.ub==8
    assert result.ampUncert.lb==0 and result.ampUncert.ub==np.inf
# ======================================================================

# ======================================================================
def test_fit_normalized_parameter_bounds_scaled():
    "Check that the uncertainty of a normalized parameter uses the bounds of the normalized value"
    model = Model(gauss_fixed_axis)
    model.mean.set(par0=3, lb=1, ub=8)
    model.std.set(par0=0.5, lb=0.1, ub=3)
    # The raw amplitude (0.5) is within its bounds, the normalized one (2.0) is above ub
    model.addlinear('amp', lb=0, ub=0.8, normalization=lambda amp: 4*amp)
    data = gauss_fixed_axis(3,0.5)*0.5 + whitegaussnoise(x,0.01,seed=1)
    result = fit(model,data)
    assert np.isclose(result.amp,4*0.5,rtol=5e-2)
    assert np.isclose(result.ampUncert.ub,4*0.8)
    # The confidence interval is not clipped at the raw upper bound
    ci = result.ampUncert.ci(95)
    assert np.all(ci > 0.8) and ci[0] <= result.amp <= ci[1]
# ======================================================================

# ======================================================================
def test_fit_bootstrap_bounds_order(mock_data_noise):
    "Check that the bootstrap bounds follow the order of the fitted parameter vector"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.mean1.set(par0=3, lb=0, ub=10)
    model.mean2.set(par0=4, lb=0, ub=10)
    model.std1.set(par0=0.5, lb=0.1, ub=5)
    model.std2.set(par0=0.2, lb=0.1, ub=5)
    model.addlinear('amp1', lb=0, ub=5, normalization=lambda amp1: 2*amp1)
    model.addlinear('amp2', lb=-1, ub=6)
    result = fit(model,mock_data_noise,bootstrap=3)
    # Fitted vector: non-linear parameters (incl. the normalization factor amp1_scale), then linear ones
    assert np.array_equal(result.paramUncert.lb, [0,0,0.1,0.1,-np.inf,0,-1])
    assert np.array_equal(result.paramUncert.ub, [10,10,5,5,np.inf,5,6])
# ======================================================================

# ======================================================================
def test_rename_parameter():
    "Check that renaming a parameter updates its name and the model signature"
    model = Model(gauss,constants='axis')
    model.rename_parameter('mean','center')
    assert sorted(model._params) == ['center','std']
    assert model.center.name == 'center'
    assert model.signature == ['axis','center','std']
# ======================================================================

# ======================================================================
def test_rename_parameter_existing():
    "Check that a parameter cannot be renamed to the name of another parameter"
    model = Model(gauss,constants='axis')
    with pytest.raises(KeyError):
        model.rename_parameter('mean','std')
    assert sorted(model._params) == ['mean','std']
# ======================================================================

def test_freeze():
# ================================================================
    "Check that a model parameter can be frozen to a fixed value"
    model = Model(gauss_fixed_axis)
    model.mean.freeze(3)

    assert model.mean.value==3 and model.mean.frozen==True
# ================================================================

def test_freeze_outofbounds():
# ================================================================
    "Check that a parameter cannot be frozen outside of the bounds"
    model = Model(gauss_fixed_axis)
    model.mean.set(lb=0,ub=10)
    with pytest.raises(ValueError):
        model.mean.freeze(-10)
# ================================================================

def test_freeze_vec_outofbounds():
# ================================================================
    "Check that a parameter cannot be frozen outside of the bounds"
    model = Model(bigauss_design_matrix_fixed_axis)
    model.addlinear('gaussian', vec=100, lb=0)
    with pytest.raises(ValueError):
        model.gaussian.freeze(np.full(100,-10))
# ================================================================

def test_unfreeze():
# ================================================================
    "Check that a model parameter can be frozen and then reversed"
    model = Model(gauss)
    model.mean.freeze(3)
    model.mean.unfreeze()

    assert model.mean.frozen==False and model.mean.value==None
# ================================================================

def test_model_with_constant_positional(): 
# ================================================================
    "Check that a model with axis can be defined and called"
    model = Model(gauss,constants='axis')

    x = np.linspace(0,10,300)
    reference = gauss(x,3,0.5)
    response = model(x,3,0.5)
        
    assert np.allclose(reference,response)
# ================================================================

def test_model_with_constant_keywords(): 
# ================================================================
    "Check that a model with axis can be defined and called via keywords"
    model = Model(gauss,constants='axis')

    x = np.linspace(0,10,300)
    reference = gauss(x,3,0.5)
    response = model(axis=x, mean=3, std=0.5)
        
    assert np.allclose(reference,response)
# ================================================================

def test_model_with_constant_mixed(): 
# ================================================================
    "Check that a model with axis can be defined and called via keywords"
    model = Model(gauss,constants='axis')

    x = np.linspace(0,10,300)
    reference = gauss(x,3,0.5)
    response = model(x, mean=3, std=0.5)
        
    assert np.allclose(reference,response)
# ================================================================

@pytest.mark.parametrize('model_type', model_types)
def test_fit_model(mock_data,model_type): 
# ================================================================
    "Check that a parametric model can be correctly fitted"
    model = _generate_model(model_type, fixed_axis=True)

    result = fit(model, mock_data)
    
    assert np.allclose(result.model, mock_data)
# ================================================================

@pytest.mark.parametrize('model_type, frozen_params', [
    ('parametric', [['mean1', 3],['mean2', 4]]),    
    ('semiparametric', [['amp1', 0.5],['amp2', 0.6]]),
    ('semiparametric', [['mean1', 3],['mean2', 4],['amp1', 0.5], ['amp2', 0.6]]),
])
def test_fit_model_with_frozen_parameters(mock_data, model_type, frozen_params): 
# ================================================================
    "Check that a parametric model can be correctly fitted"
    model = _generate_model(model_type, fixed_axis=True)

    for param,value in frozen_params:
        getattr(model,param).freeze(value)
    result = fit(model,mock_data)
    
    assert np.allclose(result.model,mock_data)
# ================================================================

@pytest.mark.parametrize('method', ['bootstrap','moment'])
@pytest.mark.parametrize('model_type', model_types)
def test_fit_model_confidence_intervals(mock_data,model_type,method): 
# ================================================================
    "Check the default confidence intervals of the fitted parameters"
    model = _generate_model(model_type, fixed_axis=True)

    if method=='bootstrap':
        results = fit(model,mock_data + whitegaussnoise(x,0.01,seed=1), bootstrap=100)
    else: 
        results = fit(model,mock_data + whitegaussnoise(x,0.01,seed=1))
    
    for param in sorted(model._params): 
        parfit = getattr(results,param)
        ci_lower,ci_upper = getattr(results,f'{param}Uncert').ci(95).T
        if getattr(results,f'{param}Uncert').type=='bootstrap':
            assert np.allclose(np.round(parfit,10),np.round(getattr(results,f'{param}Uncert').median,10), atol=1e-3)
        assert np.all(np.round(parfit,12)<=np.round(ci_upper,12)) and np.all(np.round(parfit,12)>=np.round(ci_lower,12)) 
# ================================================================

# ================================================================
@pytest.mark.parametrize('model_type', model_types)
def test_fit_model_with_constant(mock_data,mock_x,model_type): 
    "Check that a model can be correctly fitted while specifying its constant"

    model = _generate_model(model_type)
    results = fit(model,mock_data,mock_x,noiselvl=1e-10)
    
    assert np.allclose(results.model,mock_data)
# ================================================================

# ================================================================
@pytest.mark.parametrize('model_type', model_types)
def test_fit_evaluate_model(mock_data,mock_x,model_type): 
    "Check that models can be evaluated from fit results"

    model = _generate_model(model_type, fixed_axis=False)
    results = fit(model,mock_data,mock_x,noiselvl=1e-10)
    response = results.evaluate(model,mock_x)
    if hasattr(results,'scale'):
        response *= results.scale
    
    assert np.allclose(response,mock_data)

# ================================================================
@pytest.mark.parametrize('method', ['bootstrap','moment'])
@pytest.mark.parametrize('model_type', model_types)
def test_fit_modelUncert(mock_data_noise,mock_x,model_type,method): 
    "Check that the uncertainty of fit results can be calculated and is the uncertainty of the model is non zero for all but nonparametric models"
    model = _generate_model(model_type, fixed_axis=False)
    
    if method=='bootstrap':
        results = fit(model,mock_data_noise,mock_x, bootstrap=3)
    else: 
        results = fit(model,mock_data_noise,mock_x)

    assert hasattr(results,'modelUncert')
    ci_lower = results.modelUncert.ci(95)[:,0]
    ci_upper = results.modelUncert.ci(95)[:,1]
    assert np.less_equal(ci_lower,ci_upper).all()
    if model_type != 'nonparametric' and model_type != 'nonparametric_vec' and model_type != 'nonparametric_vec_normalized':
        assert np.all(np.round(ci_lower) <= np.round(results.model)) and np.less(ci_lower.sum(),results.model.sum())
        assert np.all(np.round(ci_upper,5) >= np.round(results.model,5)) and np.greater(ci_upper.sum(),results.model.sum())

# ================================================================

# ================================================================
@pytest.mark.parametrize('method', ['bootstrap','moment'])
@pytest.mark.parametrize('model_type', model_types)
def test_fit_propagate_through_model(mock_data,mock_x,model_type,method): 
    "Check that the uncertainty of fit results can be propagated through models"

    model = _generate_model(model_type, fixed_axis=False)
    
    if method=='bootstrap':
        results = fit(model,mock_data,mock_x, bootstrap=3)
    else: 
        results = fit(model,mock_data,mock_x)

    response_ci = results.propagate(model, mock_x, lb=np.zeros_like(mock_x)).ci(95)
    ci_lower = response_ci[:,0]
    ci_upper = response_ci[:,1]

    assert np.less_equal(ci_lower,ci_upper).all()
# ================================================================


@pytest.mark.parametrize('method', ['bootstrap','moment'])
@pytest.mark.parametrize('model_type', ['parametric'])
def test_fit_propagate_through_function(mock_data,mock_x,model_type,method):
    
    model = _generate_model(model_type, fixed_axis=False)
    
    if method=='bootstrap':
        results = fit(model,mock_data,mock_x, bootstrap=3)
    else: 
        results = fit(model,mock_data,mock_x)
    
    if model_type=='parametric':
        fun = lambda mean1,mean2,std1,std2,amp1,amp2: bigauss(mock_x,mean1,mean2,std1,std2,amp1,amp2)
        response_ci = results.propagate(fun, lb=np.zeros_like(mock_x)).ci(95)
    
    ci_lower = response_ci[:,0]
    ci_upper = response_ci[:,1]

    assert np.less_equal(ci_lower,ci_upper).all()

    

# ================================================================

def gauss_multiaxis(axis1,axis2,mean,std): 
    return np.exp(-(axis1-mean)**2/std**2/2)

def gauss2_multiaxis(axis1,axis2,mean1,mean2,std1,std2,amp1,amp2):
    return amp1*gauss(axis1,mean1,std1) + amp2*gauss(axis2,mean2,std2)

def test_model_with_multiple_constants(): 
# ================================================================
    "Check that a model with axis can be defined and called"
    model = Model(gauss_multiaxis,constants=['axis1','axis2'])

    x1 = np.linspace(0,5,300)
    x2 = np.linspace(5,10,300)
    reference = gauss_multiaxis(x1,x2,3,0.5)
    response = model(x1,x2,3,0.5)
        
    assert np.allclose(reference,response)
# ================================================================


def test_model_with_multiple_constants_fit(mock_data): 
# ================================================================
    "Check that a model with axis can be defined and called"
    model = Model(gauss2_multiaxis,constants=['axis1','axis2'])
    model.mean1.set(lb=0, ub=10, par0=2)
    model.mean2.set(lb=0, ub=10, par0=4)
    model.std1.set(lb=0.01, ub=5, par0=0.2)
    model.std2.set(lb=0.01, ub=5, par0=0.2)
    model.amp1.set(lb=0, ub=5, par0=1)
    model.amp2.set(lb=0, ub=5, par0=1)
    
    x1 = np.linspace(0,10,80)
    x2 = np.linspace(0,10,80)
    result = fit(model,mock_data,x1,x2)
    
    assert np.allclose(result.model,mock_data)        
# ================================================================

def test_model_constant_same_values_keywords(): 
# ================================================================
    "Check that a model with axis can be defined and called with same values as parameters"
    model = Model(gauss,constants='axis')

    reference = gauss(axis=3,mean=3,std=0.5)
    response = model(axis=3,mean=3,std=0.5)
        
    assert np.allclose(reference,response)
# ================================================================

def test_model_constant_same_values_positional(): 
# ================================================================
    "Check that a model with axis can be defined and called with same values as parameters"
    model = Model(gauss,constants='axis')

    reference = gauss(3,3,0.5)
    response = model(3,3,0.5)
        
    assert np.allclose(reference,response)
# ================================================================

# Fixtures 
# ---------------------------------------------------------------
@pytest.fixture(scope='module')
def complex_model():
    def _model(phase, center, std):
        y = gauss_fixed_axis(center, std)
        y = y*np.exp(-1j*phase)
        return y
    complex_model = Model(_model)
    complex_model.phase.set(par0=2*np.pi/5, lb=-np.pi, ub=np.pi)
    complex_model.center.set(par0=4, lb=1, ub=6)
    complex_model.std.set(par0=0.2, lb=0.05, ub=5)
    return complex_model 

@pytest.fixture(scope='module')
def complex_data(complex_model):
    return complex_model(phase=np.pi/5, center=3, std=0.5)     
# ---------------------------------------------------------------


def test_complex_model_complex_data(complex_model, complex_data):
# ======================================================================
    "Check the fit of a complex-valued model to complex-valued data"
    result = fit(complex_model, complex_data)

    assert np.allclose(result.model.real, complex_data.real) and np.allclose(result.model.imag, complex_data.imag)
# ======================================================================

def test_complex_model_real_data(complex_model, complex_data):
# ======================================================================
    "Check the fit of a complex-valued model to real-valued data"
    result = fit(complex_model, complex_data.real)

    assert np.allclose(result.model.real, complex_data.real) and np.allclose(result.model.imag, np.zeros_like(complex_data.real))
# ======================================================================

def test_real_model_complex_data(complex_model, complex_data):
# ======================================================================
    "Check the fit of a real-valued model to complex-valued data"
    complex_model.phase.freeze(0)
    result = fit(complex_model, complex_data.real + 1j*np.zeros_like(complex_data.imag))
    complex_model.phase.unfreeze()
    
    assert np.allclose(result.model.real, complex_data.real) and np.allclose(result.model.imag, np.zeros_like(complex_data.real))
# ======================================================================

def test_pickle_result(complex_model,complex_data):
# ======================================================================
    "Check that the fit results object can be pickled"

    result = fit(complex_model,complex_data)
    store_pickle(result,'pickled_results')
    try:
        pickled_result =read_pickle('pickled_results')
        os.remove("pickled_results.pkl") 
        assert np.allclose(pickled_result.model.real,complex_data.real) and np.allclose(pickled_result.model.imag,complex_data.imag)
    except Exception as exception:
        os.remove("pickled_results.pkl") 
        raise exception
# ======================================================================

def test_pickle_model(complex_model,complex_data):
# ======================================================================
    "Check that the model object can be pickled"

    store_pickle(complex_model,'pickled_model')
    try:
        pickled_model =read_pickle('pickled_model')
        result = fit(pickled_model,complex_data)
        os.remove("pickled_model.pkl") 
        assert np.allclose(result.model.real,complex_data.real) and np.allclose(result.model.imag,complex_data.imag)
    except Exception as exception:
        os.remove("pickled_model.pkl") 
        raise exception
# ======================================================================

# Fixtures
# ----------------------------------------------------------------------
@pytest.fixture(scope='module')
def mask(mock_x):
    # Construct mask 
    mask = np.ones_like(mock_x).astype(bool)   
    mask[(mock_x>3.8) & (mock_x<4.2)] = False 
    return mask 

@pytest.fixture(scope='module')
def mock_data_corrupted(mask,mock_data):
    corrupted_data = mock_data.copy()
    # Distort data outside of mask
    corrupted_data[~mask] = 0 
    return corrupted_data
# ----------------------------------------------------------------------

def test_fit_masking(mock_data_corrupted, mock_x, mock_data, mask): 
# ================================================================
    "Check that masking works"
    model = _generate_model('parametric', fixed_axis=False)

    results = fit(model, mock_data_corrupted,mock_x)
    results_masked = fit(model, mock_data_corrupted,mock_x,mask=mask)

    assert np.allclose(results_masked.model, mock_data) and not np.allclose(results.model, mock_data) 
# ================================================================

def test_masking_noiselvl(mock_data_corrupted, mock_x, mask):
# ======================================================================
    "Check that masking leads to correct noise level estimates"
    model = _generate_model('parametric', fixed_axis=False)

    noiselvl = 0.1
    noisy_data = mock_data_corrupted + whitegaussnoise(mock_x,noiselvl,seed=1)

    results = fit(model,noisy_data,mock_x)
    results_masked = fit(model,noisy_data,mock_x,mask=mask)

    assert results_masked.noiselvl!=results.noiselvl and abs(results_masked.noiselvl/noiselvl-1)<0.1
# ======================================================================

def test_masking_chi2red(mock_data_corrupted, mock_x, mask):
# ======================================================================
    "Check that masking is accounted for by the goodness-of-fit"
    model = _generate_model('parametric', fixed_axis=False)

    noiselvl = 0.02
    noisy_data = mock_data_corrupted + whitegaussnoise(x,noiselvl,seed=1)

    results = fit(model,noisy_data,mock_x, noiselvl=noiselvl)
    results_masked = fit(model,noisy_data,mock_x,mask=mask,noiselvl=noiselvl)

    assert results_masked.stats['chi2red']<results.stats['chi2red'] and abs(results_masked.stats['chi2red']-1)<0.2
# ======================================================================
# ======================================================================
# Parameter bookkeeping
# ======================================================================
from copy import copy, deepcopy
import pickle
from deerlab.model import Parameter, link, relate, merge, lincombine

def _assert_consistent(model):
    "Check that the signature, parameter order, sizes and layout of a model agree"
    order = model._order()
    constants = [name for name,_ in model._constants]
    assert [name for name in model.signature if name not in constants] == order
    assert sorted(order) == sorted(model._params)
    linear = [model._params[name].linear for name in order]
    assert linear == sorted(linear), 'non-linear parameters must come first'
    layout = model._layout()
    assert list(layout) == order
    assert sum(model._params[name].size for name in order) == model.Nparam
    assert model.Nparam == (layout[order[-1]].stop if order else 0)
    assert model.Nnonlin + model.Nlin == model.Nparam
    for name in order:
        if model._params[name].linear:
            assert layout[name].start >= model.Nnonlin
        else:
            assert layout[name].stop <= model.Nnonlin

def _bigauss_model():
    model = Model(bigauss_design_matrix,constants='axis')
    model.addlinear('amp',vec=2,lb=0,par0=1)
    return model

def test_consistent_after_operations():
    "Check that signature, order, sizes and layout agree after every model operation"
    model = _bigauss_model()
    _assert_consistent(model)
    model.addnonlinear('extra',par0=1)
    _assert_consistent(model)
    model.rename_parameter('extra','other')
    _assert_consistent(model)
    _assert_consistent(link(model,mean=['mean1','mean2']))
    _assert_consistent(relate(model,std1=lambda std2: std2))
    _assert_consistent(merge(model,_bigauss_model()))
    _assert_consistent(lincombine(model,_bigauss_model()))
    _assert_consistent(merge(model,_bigauss_model(),addweights=True))
# ======================================================================

# ======================================================================
def test_nonlinear_parameters_first():
    "Check that non-linear parameters added after linear ones still come first"
    model = Model(gauss,constants='axis')
    model.addlinear('amp',par0=1)
    model.addnonlinear('extra',par0=1)
    assert model._order() == ['mean','std','extra','amp']
    assert model.signature == ['axis','mean','std','extra','amp']
    assert np.allclose(model(x,3,0.5,7,2), 2*gauss(x,3,0.5))
    assert np.allclose(model(axis=x,amp=2,extra=7,std=0.5,mean=3), 2*gauss(x,3,0.5))
# ======================================================================

# ======================================================================
def test_fit_preserves_input_model():
    "Check that fitting adds no parameters to the input model and keeps its parameter objects"
    model = Model(gauss_fixed_axis)
    model.mean.set(par0=3,lb=0,ub=10)
    model.std.set(par0=0.5,lb=0.1,ub=5)
    params = dict(model._params)
    result = fit(model,gauss_fixed_axis(3,0.5))
    assert model._params == params and model.signature == ['mean','std']
    assert np.isclose(result.mean,3)
# ======================================================================

# ======================================================================
def test_copy_has_own_parameters():
    "Check that a copied model can be changed without changing the original"
    model = Model(gauss,constants='axis')
    model.mean.par0 = 3
    for newmodel in [copy(model),deepcopy(model),model.copy()]:
        newmodel.mean.par0 = 5
        newmodel.addnonlinear('extra')
        assert model.mean.par0 == 3 and 'extra' not in model._params
        assert np.allclose(newmodel(x,3,0.5,1), model(x,3,0.5))
# ======================================================================

# ======================================================================
def test_pickle_roundtrip():
    "Check that a model can be pickled and unpickled"
    model = _bigauss_model()
    model.mean1.par0 = 3
    newmodel = pickle.loads(pickle.dumps(model))
    assert newmodel.signature == model.signature and newmodel.mean1.par0 == 3
    assert np.allclose(newmodel(x,3,5,0.5,0.6,[1,2]), model(x,3,5,0.5,0.6,[1,2]))
# ======================================================================

# ======================================================================
def test_parameters_cannot_be_replaced():
    "Check that model parameters cannot be overwritten by assignment"
    model = Model(gauss,constants='axis')
    with pytest.raises(AttributeError):
        model.mean = 3
    assert isinstance(model.mean,Parameter)
# ======================================================================

# ======================================================================
def test_vector_parameter_attributes():
    "Check that element-wise attributes of vector parameters are broadcast and checked"
    model = Model(identity_matrix_fixed_axis)
    model.addlinear('P',vec=len(x))
    model.P.set(lb=0,par0=np.ones(len(x)))
    assert model.P.lb.shape == (len(x),) and np.all(model.P.lb==0)
    with pytest.raises(ValueError):
        model.P.set(ub=np.ones(3))
    model.P.freeze(0.5)
    assert np.all(model.P.frozen) and np.all(model.P.value==0.5)
    model.P.unfreeze()
    assert not np.any(model.P.frozen)
# ======================================================================

# ======================================================================
def test_linearity_is_fixed():
    "Check that the linearity of a parameter cannot be changed"
    model = Model(gauss,constants='axis')
    model.mean.set(linear=False)
    with pytest.raises(AttributeError):
        model.mean.set(linear=True)
# ======================================================================

# ======================================================================
def test_set_parameters_from_dict():
    "Check that parameter settings can be applied from a dictionary representation"
    model = _bigauss_model()
    model.mean1.set(lb=1,ub=8,par0=3,unit='nm',description='First mean')
    model.std2.freeze(0.4)
    model.amp.set(ub=5)
    settings = model.to_dict()

    newmodel = _bigauss_model()
    newmodel.set_parameters_from_dict(settings)
    for name in model._order():
        for attribute in ['lb','ub','par0','frozen','value','unit','description']:
            assert np.array_equal(getattr(newmodel._params[name],attribute),getattr(model._params[name],attribute))

    with pytest.raises(KeyError):
        Model(gauss,constants='axis').set_parameters_from_dict(settings)
# ======================================================================

# ======================================================================
def test_deprecated_internals():
    "Check that the deprecated internal interface warns and still works"
    model = _bigauss_model()
    model.addnonlinear('extra')
    with pytest.warns(DeprecationWarning):
        assert model._parameter_list() == ['amp','extra','mean1','mean2','std1','std2']
    with pytest.warns(DeprecationWarning):
        assert model._parameter_list(order='vector') == ['mean1','mean2','std1','std2','extra','amp']
    with pytest.warns(DeprecationWarning):
        assert model._constantsInfo == [{'argkey':'axis','argidx':0}]
    with pytest.warns(DeprecationWarning):
        assert np.allclose(model.nonlinmodel(x,3,5,0.5,0.6,1), bigauss_design_matrix(x,3,5,0.5,0.6))
    with pytest.warns(DeprecationWarning):
        assert model.mean2.idx == 1 and np.array_equal(model.amp.idx,[5,6])
    with pytest.warns(DeprecationWarning):
        assert np.array_equal(model._getvector('linear'),[False]*5+[True]*2)
    with pytest.warns(DeprecationWarning):
        lin,nonlin = model._split_linear(np.arange(7))
    assert np.array_equal(lin,[5,6]) and np.array_equal(nonlin,[0,1,2,3,4])
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('model_type', ['semiparametric_normalized','nonparametric_vec_normalized'])
def test_propagate_normalized_parameter(mock_data,mock_x,model_type):
    "Check that propagating through a model with a normalized linear parameter gives its fitted response"
    if model_type=='semiparametric_normalized':
        model = Model(bigauss_design_matrix,constants='axis')
        model.mean1.set(lb=0, ub=10, par0=2)
        model.mean2.set(lb=0, ub=10, par0=4)
        model.std1.set(lb=0.01, ub=5, par0=0.2)
        model.std2.set(lb=0.01, ub=5, par0=0.2)
        model.addlinear('amps',lb=0, ub=5, vec=2, normalization=lambda amps: amps/np.sum(amps))
    else:
        model = _generate_model(model_type)
    results = fit(model,mock_data,mock_x)
    response = results.evaluate(model,mock_x)
    assert np.allclose(results.propagate(model,mock_x).mean,response)
    assert np.allclose(response,results.model,atol=1e-6)
# ======================================================================

# ======================================================================
def test_parameter_named_like_metadata():
    "Check that parameters can take the names of the model's metadata attributes"
    model = Model(lambda axis, name, description: name*axis + description, constants='axis')
    _assert_consistent(model)
    assert isinstance(model.name,Parameter) and isinstance(model.description,Parameter)
    model.name.set(lb=0, ub=5, par0=1)
    model.description.set(lb=-5, ub=5, par0=0)
    assert np.allclose(model(x,name=2,description=1), 2*x+1)
    results = fit(model,2*x+1,x)
    assert np.allclose(results.model,2*x+1)

    model = Model(lambda axis, a: a*axis, constants='axis')
    model.rename_parameter('a','parents')
    assert isinstance(model.parents,Parameter)
    assert np.allclose(model(x,parents=3), 3*x)
# ======================================================================

# ======================================================================
def test_relate_signature():
    "Check that relate removes the related parameters from the signature and keeps their arguments"
    model = Model(bigauss_design_matrix,constants='axis')
    model.addnonlinear('midpoint',par0=4)
    related = relate(model,mean1=lambda midpoint: midpoint - 1, mean2=lambda midpoint: midpoint + 1)
    assert 'mean1' not in related.signature and 'mean2' not in related.signature
    assert 'midpoint' in related.signature
    related = relate(model,std1=lambda std2: 2*std2)
    assert 'std1' not in related.signature and 'std2' in related.signature
# ======================================================================
