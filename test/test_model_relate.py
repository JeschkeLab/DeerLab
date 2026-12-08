import numpy as np
from deerlab.dd_models import dd_gauss,dd_gauss2,dd_gauss3
from deerlab.model import Model,relate,merge,link
from deerlab.fit import fit
from deerlab.utils import store_pickle, read_pickle 
from copy import deepcopy
import os 
import pytest 

# Fixtures 
# ----------------------------------------------------------------------
x = np.linspace(0,10,400)

@pytest.fixture(scope='module')
def gauss():
    return deepcopy(dd_gauss)

@pytest.fixture(scope='module')
def gauss2():
    return deepcopy(dd_gauss2)

@pytest.fixture(scope='module')
def gauss3():
    return deepcopy(dd_gauss3)

# ----------------------------------------------------------------------

# ======================================================================
def test_type(gauss): 
    "Check that the function returns a valid model type"
    newmodel = relate(gauss, std = lambda mean: mean/2)
    assert isinstance(newmodel,Model)
# ======================================================================

# ======================================================================
def test_preserve_original(gauss): 
    "Check that the original input model is not changed by the function"
    _ = relate(gauss, std = lambda mean: mean/2)
    assert sorted(gauss._params) == ['mean','std']
# ======================================================================

# ======================================================================
def test_relate_signature(gauss2): 
    "Check the model signature after relate"
    newmodel = relate(gauss2,mean1= lambda mean2: mean2)
    assert newmodel.signature==['r', 'std1', 'mean2', 'std2', 'amp1', 'amp2']
# ======================================================================

# ======================================================================
def test_relate_signature_matches_parameters(gauss2):
    "Check that the signature lists the parameters of the related model"
    newmodel = relate(gauss2, mean1=lambda mean2: mean2, std1=lambda std2: std2)
    assert newmodel.signature==['r'] + newmodel._order()
# ======================================================================

# ======================================================================
def test_relate_merge_addweights(gauss2):
    "Check that a related model can be merged with weights"
    newmodel = relate(gauss2, mean1=lambda mean2: mean2-1)
    merged = merge(newmodel, gauss2, addweights=True)
    ref = newmodel(r=x,std1=0.2,mean2=5,std2=0.3,amp1=1,amp2=1)
    response = merged(r_1=x, r_2=x, std1_1=0.2, mean2_1=5, std2_1=0.3, weight_1=2,
                      mean1_2=3, std1_2=0.2, mean2_2=5, std2_2=0.3, weight_2=1,
                      amp1_1=1, amp2_1=1, amp1_2=1, amp2_2=1)
    assert np.allclose(response[0],2*ref)
# ======================================================================

# ======================================================================
def test_Nparam_nonlin(gauss): 
    "Check that the output model has the right number of parameters"
    newmodel = relate(gauss, std = lambda mean: mean/2)
    assert newmodel.Nnonlin == gauss.Nnonlin - 1
# ======================================================================

# ======================================================================
def test_Nparam_lin(gauss2): 
    "Check that the related model has the right number of parameters"
    newmodel = relate(gauss2, std1 = lambda mean1: mean1/2)
    assert newmodel.Nlin == gauss2.Nlin
# ======================================================================

# ======================================================================
def test_Nparam(gauss2): 
    "Check that the related model has the right number of parameters"
    newmodel = relate(gauss2, std1 = lambda mean1: mean1/2)
    assert newmodel.Nparam == gauss2.Nparam - 1
# ======================================================================

# ======================================================================
def test_Nparam_list(gauss3): 
    "Check that the related model has the right number of parameters"
    newmodel = relate(gauss3, std1 = lambda mean1: mean1/2)
    assert newmodel.Nparam == len(sorted(newmodel._params))
# ======================================================================

# ======================================================================
def test_param_names(gauss): 
    "Check that the related model has the adjusted parameter names"
    newmodel = relate(gauss, std = lambda mean: mean/2)
    assert all([ str in sorted(newmodel._params) for str in ['mean'] ])
# ======================================================================

# ======================================================================
def test_relate_one_nonlinear(gauss): 
    "Check that the method works correctly for one related parameter"
    ref = gauss(x,4,0.2)
    newmodel = relate(gauss, std = lambda mean: mean/20)
    response = newmodel(x,4)
    assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_relate_two_nonlinear(gauss2): 
    "Check that the method works correctly for two related parameters"
    ref = gauss2(x,3,0.2,6,0.1,1,1)
    newmodel = relate(gauss2, 
                        mean1 = lambda mean2: mean2/2,
                        std1 = lambda std2: std2*2)
    response = newmodel(r=x,mean2=6,std2=0.1,amp1=1,amp2=1)
    assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_relate_two_nonlinear_2(gauss2): 
    "Check that the method works correctly for two related parameters"
    ref = gauss2(x,3,0.2,3,0.1,1,1)
    newmodel = relate(gauss2, 
                        mean1 = lambda std2, std1: 10*(std1+std2),
                        mean2 = lambda std2, std1: 10*(std1+std2),)
    response = newmodel(r=x,std1=0.2,std2=0.1,amp1=1,amp2=1)
    assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_relate_fit(gauss): 
    "Check that the method works correctly for one related parameter"
    ref = gauss(x,4,0.2)
    newmodel = relate(gauss, std = lambda mean: mean/20)
    result = fit(newmodel,ref,x)
    assert np.allclose(result.model,ref)
# ======================================================================

# ======================================================================
def test_relate_addednonlinear(gauss): 
    "Check that a parameter can be related with an added nonlinear parameter"
    newgauss = deepcopy(gauss)
    newgauss.addlinear('amp')
    ref = newgauss(x,4,0.2,5)
    newgauss.addnonlinear('factor')
    newmodel = relate(newgauss, std = lambda factor: factor/5)
    response = newmodel(r=x,mean=4,factor=1,amp=5)

    assert np.allclose(response,ref)
# ======================================================================

# ======================================================================
def test_relate_conflict_order(gauss2): 
    "Check that even if the user specifies a conflicted order, it runs"
    ref = gauss2(x,4,0.2,5,0.4,1,1)
    # No conflict, there parameters are ordered correctly
    newmodel = relate(gauss2, 
                    std2=lambda std1: std1*2,
                    std1=lambda mean1: mean1/20,)
    # Conflict: std1 is deleted first, but std2 depends on it
    conflictmodel = relate(gauss2, 
                    std1=lambda mean1: mean1/20,
                    std2=lambda std1: std1*2)
    
    response1 = newmodel(r=x,mean1=4,mean2=5,amp1=1,amp2=1)
    response2 = conflictmodel(r=x,mean1=4,mean2=5,amp1=1,amp2=1)
    assert np.allclose(response1,ref) and np.allclose(response2,ref)
# ======================================================================


def test_pickle_linked_model(gauss):
# ======================================================================
    "Check that the model object can be pickled"
    ref = gauss(x,4,0.2)
    newmodel = relate(gauss, std = lambda mean: mean/20)
    store_pickle(newmodel,'pickled_model')
    try:
        pickled_model = read_pickle('pickled_model')
        result = fit(pickled_model,ref,x)

        os.remove("pickled_model.pkl") 
        assert np.allclose(result.model,ref)
    except Exception as exception:
        os.remove("pickled_model.pkl")
        raise exception
# ======================================================================

# ======================================================================
def test_relate_merged_model_call(gauss):
    "Check that a merged model with related non-linear parameters returns the responses of its submodels"
    r1 = np.linspace(2,6,50)
    r2 = np.linspace(1,7,70)
    relatedmodel = relate(merge(gauss,gauss),mean_1=lambda mean_2: mean_2-1)
    y1,y2 = relatedmodel(r_1=r1,r_2=r2,std_1=0.3,mean_2=4,std_2=0.5,scale_1=1,scale_2=2)
    assert np.allclose(y1,gauss(r1,3,0.3))
    assert np.allclose(y2,2*gauss(r2,4,0.5))
# ======================================================================


# ======================================================================
def test_relations(gauss2):
    "Check that a related parameter is recorded with its function and arguments"
    function = lambda std1: 2*std1
    newmodel = relate(gauss2,std2=function)
    assert newmodel.relations == {'std2': (function,('std1',))}
    assert 'std2' not in newmodel._params
    assert gauss2.relations == {}
# ======================================================================

# ======================================================================
def test_relations_rename_argument(gauss2):
    "Check that renaming a parameter renames it in the relations that take it"
    newmodel = relate(gauss2,std2=lambda std1: 2*std1)
    newmodel.rename_parameter('std1','sigma')
    assert newmodel.relations['std2'][1] == ('sigma',)
    assert np.allclose(newmodel(x,mean1=3,sigma=0.3,mean2=5,amp1=1,amp2=1), gauss2(x,3,0.3,5,0.6,1,1))
# ======================================================================

# ======================================================================
def test_relations_rename_to_related_name(gauss2):
    "Check that a parameter cannot be renamed to the name of a related parameter"
    newmodel = relate(gauss2,std2=lambda std1: 2*std1)
    with pytest.raises(KeyError):
        newmodel.rename_parameter('std1','std2')
# ======================================================================

# ======================================================================
def test_relations_add_related_name(gauss2):
    "Check that a new or linked parameter cannot take the name of a related parameter"
    newmodel = relate(gauss2,std2=lambda std1: 2*std1)
    with pytest.raises(KeyError):
        newmodel.addnonlinear('std2')
    with pytest.raises(KeyError):
        link(newmodel,std2=['mean1','mean2'])
# ======================================================================

# ======================================================================
def test_relations_rename_to_linked_related_name(gauss2):
    "Check that a parameter cannot take the name of a parameter linked into a related one"
    newmodel = relate(link(gauss2,std=['std1','std2']),std=lambda mean1: mean1/10)
    with pytest.raises(KeyError):
        newmodel.rename_parameter('mean2','std1')
# ======================================================================

# ======================================================================
def test_relations_merge(gauss2):
    "Check that the relations carry over to merged models with the suffix of their model"
    newmodel = merge(relate(gauss2,std2=lambda std1: 2*std1),gauss2)
    assert newmodel.relations['std2_1'][1] == ('std1_1',)
# ======================================================================

# ======================================================================
def test_relations_printed(gauss2):
    "Check that the model's string representation lists the related parameters"
    assert 'std2 = f(std1)' in str(relate(gauss2,std2=lambda std1: 2*std1))
# ======================================================================
