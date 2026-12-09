import numpy as np
import deerlab as dl 
from deerlab.model import Model,merge
from deerlab.fit import fit
from deerlab.utils import store_pickle, read_pickle
import os
import pytest

# ======================================================================
def test_type(): 
    "Check that the function returns a valid model type"
    model1 = dl.dd_gauss
    model2 = dl.bg_hom3d

    model = merge(model1,model2)

    assert isinstance(model,Model)
# ======================================================================

# ======================================================================
def test_preserve_original(): 
    "Check that the original models are not changed by the function"
    model1 = dl.dd_gauss
    model2 = dl.bg_hom3d

    _ = merge(model1,model2)
    assert sorted(model1._params) == ['mean','std'] and sorted(model2._params) == ['conc','lam']
# ======================================================================

# ======================================================================
def test_twomodels_Nparam_nonlin(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss
    model2 = dl.dd_rice

    model = merge(model1,model2)
    assert model.Nnonlin == model1.Nnonlin + model2.Nnonlin
# ======================================================================

# ======================================================================
def test_twomodels_Nparam_lin(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss2
    model2 = dl.dd_gauss3

    model = merge(model1,model2)
    assert model.Nlin == model1.Nlin + model2.Nlin
# ======================================================================

# ======================================================================
def test_twomodels_Nparam(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss3
    model2 = dl.dd_gauss2

    model = merge(model1,model2)
    assert model.Nparam == model1.Nparam + model2.Nparam
# ======================================================================

# ======================================================================
def test_twomodels_Nparam_list(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss3
    model2 = dl.dd_gauss2

    model = merge(model1,model2)
    assert model.Nparam == len(sorted(model._params))
# ======================================================================

# ======================================================================
def test_twomodels_param_names(): 
    "Check that the merged model has the adjusted parameter names"
    model1 = dl.dd_gauss
    model2 = dl.dd_gauss

    model = merge(model1,model2)
    assert all([ str in sorted(model._params) for str in ['mean_1','mean_2','std_1','std_2'] ])
# ======================================================================

# ======================================================================
def test_twomodels_default_linear(): 
    """Check that the default linear scaling parameter is added if there 
    are no linear parameters on one of the models"""
    model1 = dl.dd_gauss2
    model2 = dl.dd_gauss

    model = merge(model1,model2)
    assert 'scale_2' in sorted(model._params)
# ======================================================================

# ======================================================================
def test_twomodels_addweights(): 
    "Check that that weights can be introduced properly"
    model1 = dl.dd_gauss
    model2 = dl.dd_gauss
    model = merge(model1,model2,addweights=True)
    x = np.linspace(0,10,400)
    ref1 = model1(x,3,0.2)
    ref2 = model2(x,4,0.5)

    response = model(r_1=x,r_2=x,mean_1=3,std_1=0.2,
                         mean_2=4,std_2=0.5,
                         scale_1=1,scale_2=1,
                         weight_1=1,weight_2=1)

    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2])])
# ======================================================================

# ======================================================================
def test_twomodels_call(): 
    "Check that that merge works correctly for two models"
    model1 = dl.dd_gauss
    model2 = dl.dd_rice
    model = merge(model1,model2)
    x = np.linspace(0,10,400)
    ref1 = model1(x,3,0.2)
    ref2 = model2(x,4,0.5)

    response = model(x,x,3,0.2,4,0.5,1,1)

    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2])])
# ======================================================================

# ======================================================================
def test_threemodels_Nparam_nonlin(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss2
    model2 = dl.dd_gauss2
    model3 = dl.dd_gauss3

    model = merge(model1,model2,model3)

    assert model.Nnonlin == model1.Nnonlin + model2.Nnonlin + model3.Nnonlin
# ======================================================================

# ======================================================================
def test_threemodels_Nparam_lin(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss2
    model2 = dl.dd_gauss2
    model3 = dl.dd_gauss3

    model = merge(model1,model2,model3)
    
    assert model.Nlin == model1.Nlin + model2.Nlin + model3.Nlin
# ======================================================================

# ======================================================================
def test_threemodels_Nparam(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss2
    model2 = dl.dd_gauss2
    model3 = dl.dd_gauss3

    model = merge(model1,model2,model3)

    assert model.Nparam == model1.Nparam + model2.Nparam + model3.Nparam
# ======================================================================

# ======================================================================
def test_threemodels_Nparam_list(): 
    "Check that the merged model has the right number of parameters"
    model1 = dl.dd_gauss2
    model2 = dl.dd_gauss2
    model3 = dl.dd_gauss3

    model = merge(model1,model2,model3)

    assert model.Nparam == len(sorted(model._params))
# ======================================================================

# ======================================================================
def test_threemodels_param_names(): 
    "Check that the merged model has the adjusted parameter names"
    model1 = dl.dd_gauss
    model2 = dl.dd_gauss
    model3 = dl.dd_gauss

    model = merge(model1,model2,model3)

    assert all([ str in sorted(model._params) for str in ['mean_1','mean_2','mean_3','std_1','std_2','std_3'] ])
# ======================================================================

# ======================================================================
def test_threemodels_default_linear(): 
    """Check that the default linear scaling parameter is added if there 
    are no linear parameters on one of the models"""
    model1 = dl.dd_gauss
    model2 = dl.dd_rice
    model3 = dl.dd_shell

    model = merge(model1,model2,model3)

    assert [scaleparam in sorted(model._params) for scaleparam in ['scale_1','scale_2','scale_3']]
# ======================================================================

# ======================================================================
def test_threemodels_addweights(): 
    "Check that that weights can be introduced properly"
    model1 = dl.dd_gauss
    model2 = dl.dd_gauss
    model = merge(model1,model2,addweights=True)
    x = np.linspace(0,10,400)
    ref1 = model1(x,3,0.2)
    ref2 = model2(x,4,0.5)

    response = model(r_1=x,r_2=x,mean_1=3,std_1=0.2,
                         mean_2=4,std_2=0.5,
                         scale_1=1,scale_2=1,
                         weight_1=1,weight_2=1)

    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2])])
# ======================================================================

# ======================================================================
def test_threemodels_call(): 
    "Check that that merge works correctly for three models"
    model1 = dl.dd_gauss
    model2 = dl.dd_rice
    model3 = dl.dd_shell
    model = merge(model1,model2,model3)
    x = np.linspace(0,10,400)
    ref1 = model1(x,3,0.2)
    ref2 = model2(x,4,0.5)
    ref3 = model3(x,2,0.1)

    response = model(x,x,x,3,0.2,4,0.5,2,0.1,1,1,1)

    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2,ref3])])
# ======================================================================

# ======================================================================
def test_fit_model(): 
    "Check that that merge works correctly for two models"
    model1 = dl.dd_gauss
    model2 = dl.dd_rice
    model = merge(model1,model2)
    x = np.linspace(0,10,400)
    truth = [model1(x,3,0.2),
             model2(x,4,0.5)]
    result = fit(model,truth,x,x,weights=[1,1])

    assert np.allclose(result.model[0],truth[0]) and np.allclose(result.model[1],truth[1])
# ======================================================================

model_vec = Model(lambda r: np.eye(len(r)),constants='r')
model_vec.addlinear('Pvec',vec=100,lb=0)

model_vec_normalized = Model(lambda r: np.eye(len(r)),constants='r')
model_vec_normalized.addlinear('Pvec',vec=100,lb=0,normalization = lambda Pvec: Pvec/np.sum(Pvec))

# ======================================================================
def test_vec_Nparam_nonlin(): 
    "Check that the merged model with a vector-form parameter has the right number of parameters"
    model1 = dl.dd_gauss
    model2 = model_vec

    model = merge(model1,model2)
    assert model.Nnonlin == model1.Nnonlin + model2.Nnonlin
# ======================================================================

# ======================================================================
def test_vec_Nparam_lin(): 
    "Check that the merged model with a vector-form parameter has the right number of parameters"
    model1 = dl.dd_gauss2
    model2 = model_vec

    model = merge(model1,model2)
    assert model.Nlin == model1.Nlin + model2.Nlin
# ======================================================================

# ======================================================================
def test_vec_Nparam(): 
    "Check that the merged model a vector-form parameter has the right number of parameters"
    model1 = dl.dd_gauss2
    model2 = model_vec

    model = merge(model1,model2)
    assert model.Nparam == model1.Nparam + model2.Nparam
# ======================================================================

# ======================================================================
def test_vec_param_names(): 
    "Check that the merged model has the adjusted parameter names"
    model1 = dl.dd_gauss
    model2 = model_vec

    model = merge(model1,model2)
    assert all([ str in sorted(model._params) for str in ['mean_1','std_1','Pvec_2'] ])
# ======================================================================

# ======================================================================
def test_vec_twomodels(): 
    "Check that that merge works correctly for two vector-based models"
    model1 = model_vec
    model2 = model_vec
    model = merge(model1,model2)
    x = np.linspace(0,10,100)
    ref1 = model1(r=x,Pvec=dl.dd_gauss(x,5,0.2))
    ref2 = model2(r=x,Pvec=dl.dd_gauss(x,4,0.3))

    response = model(x,x,dl.dd_gauss(x,5,0.2),dl.dd_gauss(x,4,0.3))

    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2])])
# ======================================================================

# ======================================================================
def test_vec_twomodels_mixed(): 
    "Check that that merge works correctly for two vector-based models"
    model1 = dl.dd_gauss
    model2 = model_vec
    model = merge(model1,model2)
    x = np.linspace(0,10,100)
    ref1 = model1(x,3,0.2)
    ref2 = model2(r=x,Pvec=dl.dd_gauss(x,4,0.3))

    response = model(x,x,3,0.2,1,dl.dd_gauss(x,4,0.3))

    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2])])
# ======================================================================

# ======================================================================
def test_vec_twomodels_mixed_normalized(): 
    "Check that that merge works correctly for mixed models"
    model1 = dl.dd_gauss
    model2 = model_vec_normalized
    model = merge(model1,model2)
    x = np.linspace(0,10,100)
    ref1 = model1(x,3,0.2)
    ref2 = model2(r=x,Pvec=dl.dd_gauss(x,4,0.3))

    response = model(x,x,3,0.2,1,dl.dd_gauss(x,4,0.3))

    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2])])
# ======================================================================

# ======================================================================
def test_twomodels_normalization(): 
    """Check that the normalization of linear parameter is maintained"""
    model1 = model_vec_normalized
    model2 = model_vec_normalized
    model = merge(model1,model2)

    x = np.linspace(0,10,100)
    ref1 = model1(r=x,Pvec=dl.dd_gauss(x,4,0.3))
    ref2 = model2(r=x,Pvec=dl.dd_gauss(x,4,0.3))

    results = fit(model,[ref1,ref2],x,x)

    assert hasattr(results,'Pvec_1_scale') and hasattr(results,'Pvec_2_scale')
# ======================================================================

# ======================================================================
def test_twomodels_normalization_values(): 
    """Check that the normalization of linear parameter is maintained"""
    model1 = model_vec_normalized
    model2 = model_vec_normalized
    model = merge(model1,model2)

    x = np.linspace(0,10,100)
    scale1,scale2 = 55,79
    dist = dl.dd_gauss(x,4,0.3)
    ref1 = scale1*model1(r=x,Pvec=dist/np.sum(dist))
    ref2 = scale2*model2(r=x,Pvec=dist/np.sum(dist))

    results = fit(model,[ref1,ref2],x,x)

    assert np.isclose(results.Pvec_1_scale,scale1) and np.isclose(results.Pvec_2_scale,scale2)
# ======================================================================

# ======================================================================
def test_merge_linked():
    "Check that that merge works correctly for models with linked parameters"
    submodel1 = dl.dd_gauss
    submodel2 = dl.dd_gauss2
    submodel2 = dl.link(submodel2, mean=['mean1','mean2'], std=['std1','std2'])

    x = np.linspace(0,10,100)
    ref1 = submodel1(x,3,0.2)
    ref2 = submodel1(x,4,0.3)

    # Create a global model
    model = dl.merge(submodel1,submodel2, addweights=True)

    response = model(x,x,mean_1=3,std_1=0.2,mean_2=4,std_2=0.3,amp1_2=1,amp2_2=1,scale_1=1, weight_1=1, weight_2=1)
    assert all([np.allclose(response[n],ref) for n,ref in enumerate([ref1,ref2])])
# ======================================================================

# ======================================================================
def test_twomodels_vec_equal_global(): 
    """Check that fitting two equal models results in the same fit as the local model"""
    model = model_vec
    globalmodel = merge(model,model)

    x = np.linspace(0,10,100)
    ref = model(r=x,Pvec=dl.dd_gauss(x,4,0.3))

    results = fit(model,ref,x)
    globalresults = fit(globalmodel,[ref,ref],x,x)

    assert np.allclose(results.model,globalresults.model) and np.allclose(results.Pvec,globalresults.Pvec_1,globalresults.Pvec_2)
# ======================================================================

# ======================================================================
def test_twomodels_equal_global(): 
    "Check that that merge works correctly for two models"
    model = dl.dd_gauss
    globalmodel = merge(model,model)
    x = np.linspace(0,10,400)
    truth = model(x,3,0.2)

    result = fit(model,truth,x)
    globalresult = fit(globalmodel,[truth,truth],x,x)

    assert np.allclose(result.model,truth,globalresult.model) and np.allclose(result.mean,globalresult.mean_1)
# ======================================================================

def test_pickle_merged_model():
# ======================================================================
    "Check that the model object can be pickled"
    model1 = dl.dd_gauss
    model2 = dl.dd_rice
    x = np.linspace(0,10,100)
    truth = [model1(x,3,0.2),
            model2(x,4,0.5)]
    model = merge(model1,model2)
    store_pickle(model,'pickled_model')
    try:
        pickled_model =read_pickle('pickled_model')
        result = fit(pickled_model,truth,x,x,weights=[1,1])

        os.remove("pickled_model.pkl") 
        assert np.allclose(result.model[0],truth[0]) and np.allclose(result.model[1],truth[1])
    except Exception as exception:
        os.remove("pickled_model.pkl") 
        raise exception
# ======================================================================

# ======================================================================
def _model_normalized_first():
    "Model whose normalized linear parameter comes first in the vector but last alphabetically"
    x = np.linspace(0,10,100)
    model = Model(lambda: np.stack([dl.dd_gauss(x,3,0.2),dl.dd_gauss(x,5,0.3)],axis=1))
    model.addlinear('b',lb=0,par0=1,normalization=lambda b: b/np.sum(b))
    model.addlinear('a',lb=0,par0=1)
    return model

def test_twomodels_normalization_order(): 
    "Check that each linear parameter keeps its own normalization"
    model = merge(_model_normalized_first(),_model_normalized_first())
    assert model.b_1.normalization is not None and model.b_2.normalization is not None
    assert model.a_1.normalization is None and model.a_2.normalization is None

    # Only the normalized parameters get a normalization factor in the fit
    y = _model_normalized_first()(b=2,a=1)
    results = fit(model,[y,y])
    assert hasattr(results,'b_1_scale') and hasattr(results,'b_2_scale')
    assert not hasattr(results,'a_1_scale') and not hasattr(results,'a_2_scale')
# ======================================================================

# ======================================================================
def test_twomodels_addweights_normalization():
    "Check that merging with weights keeps the normalization of each linear parameter"
    model = merge(_model_normalized_first(),_model_normalized_first(),addweights=True)
    assert model.b_1.normalization is not None and model.b_2.normalization is not None
    assert model.a_1.normalization is None and model.a_2.normalization is None

    y = _model_normalized_first()(b=2,a=1)
    results = fit(model,[y,y])
    assert hasattr(results,'b_1_scale') and hasattr(results,'b_2_scale')
# ======================================================================

# ======================================================================
def test_fit_constants_different_lengths():
    "Check that a merged model can be fitted to datasets whose constants have different lengths"
    x1 = np.linspace(0,10,80)
    x2 = np.linspace(0,10,120)
    y1 = dl.dd_gauss(x1,3,0.5)
    y2 = 2*dl.dd_gauss(x2,4,0.5)
    results = fit(merge(dl.dd_gauss,dl.dd_gauss),[y1,y2],x1,x2)
    assert np.allclose(results.model[0],y1,atol=1e-4) and np.allclose(results.model[1],y2,atol=1e-4)
# ======================================================================

# ======================================================================
def test_addweights_input_changed_later():
    "Check that a model merged with weights is not affected by later changes to the input model"
    model = Model(lambda x: np.stack([x,x**2],axis=1),constants='x')
    model.addlinear('u')
    model.addlinear('v')
    model = dl.link(model,w=['u','v'])
    x = np.linspace(0,1,5)
    mergedmodel = merge(model,model,addweights=True)
    expected = mergedmodel(x,x,1,1,2,2)
    model.addlinear('extra')
    assert np.allclose(mergedmodel(x,x,1,1,2,2),expected)
# ======================================================================

# ======================================================================
@pytest.mark.parametrize('combine',[merge,dl.lincombine],ids=['merge','lincombine'])
def test_parents_changed_later(combine):
    "Check that a combined model is not affected by later changes to its parent models"
    model = Model(lambda x: np.stack([x,x**2],axis=1),constants='x')
    model.addlinear('u')
    model.addlinear('v')
    model = dl.link(model,w=['u','v'])
    x = np.linspace(0,1,5)
    combinedmodel = combine(model,model)
    expected = combinedmodel(x,x,2,3)
    combinedmodel.parents[0].addlinear('extra')
    assert all(np.allclose(y,y0) for y,y0 in zip(np.atleast_2d(combinedmodel(x,x,2,3)),np.atleast_2d(expected)))
# ======================================================================
