import numpy as np
import deerlab as dl 
from deerlab.model import link,relate,merge,lincombine,Model
from deerlab.fit import fit
from deerlab.utils import store_pickle, read_pickle 
from copy import deepcopy
import os  
import pytest 

# Fixtures
# ----------------------------------------------------------------------
x = np.linspace(0,10,80)

@pytest.fixture(scope='module')
def gauss1():
    return deepcopy(dl.dd_gauss)

@pytest.fixture(scope='module')
def gauss2():
    return deepcopy(dl.dd_gauss2)

@pytest.fixture(scope='module')
def gauss3():
    return deepcopy(dl.dd_gauss3)

@pytest.fixture(scope='module')
def model_double_vec():
    model =  Model(lambda shift, scale: shift + scale*np.eye(80))
    model.addlinear('vec1',vec=40,lb=0,par0=0)
    model.addlinear('vec2',vec=40,lb=0,par0=0)
    return model 
# ----------------------------------------------------------------------


# ======================================================================
def test_link_name(gauss2): 
    "Check that the parameters are linked to the proper name"
    linkedmodel = link(gauss2,mean=['mean1','mean2'])
    assert hasattr(linkedmodel,'mean') and not hasattr(linkedmodel,'mean1') and not hasattr(linkedmodel,'mean2')
# ======================================================================

# ======================================================================
def test_link_identical_parameters():
    "Check that the requested parameters are linked when another parameter has identical attributes"
    model = Model(lambda a, b: np.array([a, b]))
    model.rename_parameter('a','x')
    model.addnonlinear('a')
    linkedmodel = link(model,y=['a','b'])
    assert linkedmodel._order() == ['x','y']
    assert linkedmodel.y.name == 'y'
# ======================================================================

# ======================================================================
def test_link_existing_name():
    "Check that parameters cannot be linked to the name of another parameter"
    model = Model(lambda a, b, c: np.array([a, b, c]))
    with pytest.raises(KeyError):
        link(model,c=['a','b'])
# ======================================================================

# ======================================================================
def test_link_missing_parameter():
    "Check that linking a parameter the model does not have raises a KeyError"
    model = Model(lambda a, b: np.array([a, b]))
    with pytest.raises(KeyError):
        link(model,x=['a','typo'])
# ======================================================================

# ======================================================================
def test_link_Nparam(gauss2):
    "Check that the parameters are linked resulting in proper number of parameters"
    linkedmodel = link(gauss2,mean=['mean1','mean2'])

    assert linkedmodel.Nparam == gauss2.Nparam - 1
# ======================================================================

# ======================================================================
def test_link_Nparam_list(gauss2): 
    "Check that the combined model has the right number of parameters"
    linkedmodel = link(gauss2,mean=['mean1','mean2'])
    assert linkedmodel.Nparam == len(sorted(linkedmodel._params))
# ======================================================================

# ======================================================================
def test_link_signature(gauss2): 
    "Check the model signature after linking"
    linkedmodel = link(gauss2,mean=['mean1','mean2'])
    assert linkedmodel.signature==['r', 'mean', 'std1', 'std2', 'amp1', 'amp2']
# ======================================================================

# ======================================================================
def test_link_signature_reused_name():
    "Check the model signature when the new name is one of the linked parameters"
    model = Model(lambda a, b, c: np.array([a, b, c]))
    assert link(model,a=['a','b']).signature == ['a','c']
    assert link(model,b=['a','b']).signature == ['b','c']
# ======================================================================

# ======================================================================
def test_link_signature_chained():
    "Check the model signature when a link refers to the name of a previous link"
    model = Model(lambda a, b, c: np.array([a, b, c]))
    linkedmodel = link(model,x=['a','b'],y=['x','c'])
    assert linkedmodel.signature == ['y']
    assert sorted(linkedmodel._params) == ['y']
# ======================================================================

# ======================================================================
def test_link_multiple(gauss3): 
    "Check that multiple links can be established"
    linkedmodel = link(gauss3,
            mean1=['mean1','mean2'],
            std2=['std2','std3'])
    assert linkedmodel.Nparam == gauss3.Nparam - 2
# ======================================================================

# ======================================================================
def test_link_call(gauss2): 
    "Check that linked parameter models return the correct responses"
    linkedmodel = link(gauss2,mean=['mean1','mean2'])
    ref = gauss2(x,4,0.5,4,0.2,1,1)
    response = linkedmodel(x,4,0.5,0.2,1,1)
    assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_link_fit(gauss2): 
    "Check that linked parameter models can be properly fitted"
    linkedmodel = link(gauss2,
                mean=['mean1','mean2'],
                std=['std1','std2'])
    linkedmodel.mean.par0 = 3
    linkedmodel.std.par0 = 0.5
    ref = gauss2(x,3,0.5,3,0.5,1,1)
    result = fit(gauss2,ref,x)
    assert np.allclose(result.model,ref,atol=1e-5)
# ======================================================================

# ======================================================================
def test_link_linear_name(gauss3): 
    "Check that the parameters are linked to the proper name"
    linkedmodel = link(gauss3,amp=['amp1','amp3'])
    assert hasattr(linkedmodel,'amp') and not hasattr(linkedmodel,'amp1') and not hasattr(linkedmodel,'amp3')
# ======================================================================

# ======================================================================
def test_link_linear_order(gauss3): 
    "Check that the parameters are linked to the proper name"
    linkedmodel1 = link(gauss3,amp=['amp1','amp3'])
    linkedmodel2 = link(gauss3,amp=['amp3','amp1'])
    for linkedmodel in [linkedmodel1,linkedmodel2]:
        assert hasattr(linkedmodel,'amp') and not hasattr(linkedmodel,'amp1') and not hasattr(linkedmodel,'amp3')
# ======================================================================

# ======================================================================
def test_link_linear_call(gauss2): 
    "Check that linked parameter models return the correct responses"
    linkedmodel = link(gauss2,amp=['amp1','amp2'])
    ref = gauss2(x,4,0.5,2,0.2,0.9,0.9)
    response = linkedmodel(x,4,0.5,2,0.2,0.9)
    assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_vec_link_name(model_double_vec): 
    "Check that the parameters are linked to the proper name"
    linkedmodel = link(model_double_vec,vec=['vec1','vec2'])
    assert hasattr(linkedmodel,'vec') and not hasattr(linkedmodel,'vec1') and not hasattr(linkedmodel,'vec2')
# ======================================================================

# ======================================================================
def test_vec_link_Nparam(model_double_vec): 
    "Check that the parameters are linked resulting in proper number of parameters"
    linkedmodel = link(model_double_vec,vec=['vec1','vec2'])
    assert linkedmodel.Nparam == model_double_vec.Nparam - 40
# ======================================================================

# ======================================================================
def test_vec_link_call(model_double_vec,gauss1): 
    "Check that linked parameter models return the correct responses"
    linkedmodel = link(model_double_vec,vec=['vec1','vec2'])
    x = np.linspace(0,10,40)
    ref = model_double_vec(1,2,gauss1(x,3,0.2),gauss1(x,3,0.2))
    response = linkedmodel(1,2,gauss1(x,3,0.2))
    assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_vec_link_fit(model_double_vec,gauss1): 
    "Check that linked parameter models can be properly fitted"
    linkedmodel = link(model_double_vec,vec=['vec1','vec2'])
    linkedmodel.shift.par0 = 1
    linkedmodel.scale.par0 = 2
    linkedmodel.shift.freeze(1)
    linkedmodel.scale.freeze(2)
    x = np.linspace(0,10,40)
    ref = model_double_vec(1,2,gauss1(x,3,0.6),gauss1(x,3,0.6))
    result = fit(linkedmodel,ref,ftol=1e-3)
    assert np.allclose(result.model,ref,atol=1e-2)
# ======================================================================

def test_pickle_linked_model(gauss2):
# ======================================================================
    "Check that the model object can be pickled"
    ref = gauss2(x,3,0.5,3,0.5,1,1)
    linkedmodel = link(gauss2,
                mean=['mean1','mean2'],
                std=['std1','std2'])
    linkedmodel.mean.par0 = 3
    linkedmodel.std.par0 = 0.5
    store_pickle(linkedmodel,'pickled_model')
    try:
        pickled_model = read_pickle('pickled_model')
        os.remove("pickled_model.pkl") 
        assert pickled_model.signature == ['r', 'mean', 'std', 'amp1', 'amp2']
    except Exception as exception:
        os.remove("pickled_model.pkl") 
        raise exception
# ======================================================================


# ======================================================================
def test_link_kept_parameter_after_removed(gauss2):
    "Check that linking works when the kept parameter comes after a removed one"
    r = np.linspace(2,6,100)
    ref = gauss2(r,4,0.3,4,0.5,1,1)
    for order in (['mean1','mean2'],['mean2','mean1']):
        linkedmodel = link(gauss2,mean=order)
        response = linkedmodel(r=r,mean=4,std1=0.3,std2=0.5,amp1=1,amp2=1)
        assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_link_linear_kept_after_removed():
    "Check that linear parameters are linked when the kept parameter comes after a removed one"
    model = Model(lambda: np.eye(3))
    model.addlinear('a')
    model.addlinear('b')
    model.addlinear('c')
    linkedmodel = link(model,x=['c','a'])
    assert linkedmodel.signature == ['b','x']
    assert np.allclose(linkedmodel(b=2,x=5), [5,2,5])
# ======================================================================

# ======================================================================
def test_link_mismatched_parameters():
    "Check that linear and non-linear parameters, or parameters of different sizes, cannot be linked"
    model = Model(lambda a: np.eye(3)*a)
    model.addlinear('b',vec=3)
    model.addlinear('c')
    with pytest.raises(TypeError):
        link(model,x=['a','c'])
    with pytest.raises(TypeError):
        link(model,x=['b','c'])
# ======================================================================

# ======================================================================
def test_link_merged_model_call():
    "Check that a merged model with linked non-linear parameters returns the responses of its submodels"
    r1 = np.linspace(2,6,50)
    r2 = np.linspace(1,7,70)
    linkedmodel = link(dl.merge(dl.dd_gauss,dl.dd_gauss),mean=['mean_1','mean_2'])
    y1,y2 = linkedmodel(r_1=r1,r_2=r2,mean=4,std_1=0.3,std_2=0.5,scale_1=1,scale_2=2)
    assert np.allclose(y1,dl.dd_gauss(r1,4,0.3))
    assert np.allclose(y2,2*dl.dd_gauss(r2,4,0.5))
# ======================================================================


# ======================================================================
def test_linked_names(gauss2):
    "Check that a linked parameter records the names of the parameters linked into it"
    linkedmodel = link(gauss2,mean=['mean1','mean2'])
    assert linkedmodel.mean.linked == ('mean1','mean2')
    assert linkedmodel.std1.linked == ()
    assert linkedmodel.mean.originals == ('mean1','mean2')
    assert linkedmodel.std1.originals == ('std1',)
# ======================================================================

# ======================================================================
def test_linked_names_nested(gauss2):
    "Check that linking linked parameters records all the original names"
    linkedmodel = link(link(gauss2,s=['std1','std2']),x=['mean1','s'])
    assert linkedmodel.x.linked == ('mean1','std1','std2')
# ======================================================================

# ======================================================================
def test_linked_names_reused_name(gauss2):
    "Check that the linked names are recorded when the new name is one of the linked parameters"
    linkedmodel = link(gauss2,mean1=['mean1','mean2'])
    assert linkedmodel.mean1.linked == ('mean1','mean2')
# ======================================================================

# ======================================================================
def test_linked_names_linear(gauss2):
    "Check that linked linear parameters record their names"
    linkedmodel = link(gauss2,amp=['amp2','amp1'])
    assert linkedmodel.amp.linked == ('amp2','amp1')
# ======================================================================

# ======================================================================
def test_rename_to_linked_name(gauss2):
    "Check that a parameter cannot be renamed to the name of a parameter linked into another one"
    linkedmodel = link(gauss2,std=['std1','std2'])
    with pytest.raises(KeyError):
        linkedmodel.rename_parameter('mean1','std1')
# ======================================================================

# ======================================================================
def test_rename_to_own_linked_name(gauss2):
    "Check that a linked parameter can be renamed to one of the names linked into it"
    linkedmodel = link(gauss2,std=['std1','std2'])
    linkedmodel.rename_parameter('std','std1')
    assert linkedmodel.std1.linked == ('std1','std2')
# ======================================================================

# ======================================================================
def test_add_linked_name(gauss2):
    "Check that a new parameter cannot take the name of a parameter linked into another one"
    linkedmodel = link(gauss2,std=['std1','std2'])
    with pytest.raises(KeyError):
        linkedmodel.addnonlinear('std1')
    with pytest.raises(KeyError):
        link(linkedmodel,std2=['mean1','mean2'])
# ======================================================================

# ======================================================================
def test_link_to_own_linked_name(gauss2):
    "Check that parameters can be linked under a name already linked into one of them"
    linkedmodel = link(link(gauss2,std=['std1','std2']),std1=['std','mean1'])
    assert linkedmodel.std1.linked == ('std1','std2','mean1')
# ======================================================================

# ======================================================================
def test_linked_names_input_unchanged(gauss2):
    "Check that linking does not change the parameters of the input model"
    link(gauss2,mean=['mean1','mean2'])
    assert gauss2.mean1.linked == () and gauss2.mean1.name == 'mean1' and 'mean2' in gauss2._params
# ======================================================================

# ======================================================================
def test_linked_names_after_rename(gauss2):
    "Check that a renamed linked parameter keeps the names of the parameters linked into it"
    linkedmodel = link(gauss2,mean=['mean1','mean2'])
    linkedmodel.rename_parameter('mean','mu')
    assert linkedmodel.mu.linked == ('mean1','mean2')
# ======================================================================

# ======================================================================
def test_linked_names_merge(gauss2):
    "Check that the linked names carry over to merged models with the suffix of their model"
    mergedmodel = merge(link(gauss2,std=['std1','std2']),gauss2)
    assert mergedmodel.std_1.linked == ('std1_1','std2_1')
    linkedmodel = link(mergedmodel,mean=['mean1_1','mean1_2'])
    assert linkedmodel.mean.linked == ('mean1_1','mean1_2')
# ======================================================================

# ======================================================================
def test_linked_names_printed(gauss2):
    "Check that the model's string representation lists the linked parameters"
    assert 'mean <- mean1, mean2' in str(link(gauss2,mean=['mean1','mean2']))
# ======================================================================

# ======================================================================
r = np.linspace(1,8,300)
t = np.linspace(-0.2,4,250)
_operations = {
    'link_nonlinear': (lambda: dl.dd_gauss2, lambda m: link(m,mean=['mean2','mean1']), [r]),
    'link_linear': (lambda: dl.dd_gauss2, lambda m: link(m,amp=['amp1','amp2']), [r]),
    'link_reused_name': (lambda: dl.dd_gauss2, lambda m: link(m,mean1=['mean1','mean2']), [r]),
    'link_nested': (lambda: dl.dd_gauss2, lambda m: link(link(m,s=['std1','std2']),x=['s','mean1']), [r]),
    'relate': (lambda: dl.dd_gauss2, lambda m: relate(m,std2=lambda std1: 2*std1), [r]),
    'relate_chain': (lambda: dl.dd_gauss2, lambda m: relate(m,std2=lambda std1: 2*std1,std1=lambda mean1: mean1/5), [r]),
    'link_then_relate': (lambda: dl.dd_gauss2, lambda m: relate(link(m,std=['std1','std2']),std=lambda mean1: mean1/5), [r]),
    'relate_then_link': (lambda: dl.dd_gauss2, lambda m: link(relate(m,std2=lambda std1: 2*std1),s=['std1','mean2']), [r]),
    'merge_link': (lambda: merge(dl.dd_gauss2,dl.dd_gauss2), lambda m: link(m,mean1=['mean1_1','mean1_2'],amp=['amp2_1','amp1_2']), [r,r]),
    'merge_weights_link': (lambda: merge(dl.dd_gauss2,dl.bg_exp,addweights=True), lambda m: link(m,w=['weight_1','weight_2']), [r,t]),
    'lincombine_link': (lambda: lincombine(dl.dd_gauss2,dl.dd_gauss2), lambda m: link(m,std=['std1_1','std2_2']), [r,r]),
}

@pytest.mark.parametrize('operation',_operations)
def test_original_values(operation):
    "Check that the original model, evaluated at the original values, gives the response of the linked/related model"
    make_original,operate,constants = _operations[operation]
    original = make_original()
    newmodel = operate(original)
    rng = np.random.default_rng(0)
    values = {name: rng.uniform(0.5,2.5) for name in newmodel._order()}
    originals = newmodel.original_values(**values)
    # Every parameter of the original model is recovered, and only those
    assert set(originals) == set(original._params)
    y_original = original(*constants,**originals)
    y_new = newmodel(*constants,**values)
    if isinstance(y_new,list):
        assert len(y_new)==len(y_original) and all(np.allclose(a,b) for a,b in zip(y_original,y_new))
    else:
        assert np.allclose(y_original,y_new)
# ======================================================================