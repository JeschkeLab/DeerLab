import numpy as np
import pytest
from deerlab import sophegrid


# ======================================================================
# Test sophegrid function

def test_sophegrid():
    # Test that the function returns the values and weights summing to 1
    # Comparison taken from EasySpin 6.0
    phi, theta, weights = sophegrid(4,np.pi*2,3)

    assert np.allclose(weights.sum(),1)
    assert np.allclose(phi, np.array([0,0,1.57079632679490,3.14159265358979,4.71238898038469,0,0.785398163397448,1.57079632679490,2.35619449019235,3.14159265358979,3.92699081698724,4.71238898038469,5.49778714378214]))
    assert np.allclose(theta, np.array([0,0.785398163397448,0.785398163397448,0.785398163397448,0.785398163397448,1.57079632679490,1.57079632679490,1.57079632679490,1.57079632679490,1.57079632679490,1.57079632679490,1.57079632679490,1.57079632679490]))
    assert np.allclose(weights*4*np.pi, np.array([0.956558005801449,1.70021769237074,1.70021769237074,1.70021769237074,1.70021769237074,0.601117729884346,0.601117729884346,0.601117729884346,0.601117729884346,0.601117729884346,0.601117729884346,0.601117729884346,0.601117729884346]))

    phi, theta, weights = sophegrid(1,np.pi/2,5,closed_phi=True)
    
    assert np.allclose(weights.sum(),1)
    assert np.allclose(phi, np.array([0, 0, 1.5708, 0, 0.7854, 1.5708, 0, 0.5236, 1.0472, 1.5708, 0, 0.3927, 0.7854, 1.1781, 1.5708]),rtol=1e-4)
    assert np.allclose(theta, np.array([0, 0.3927, 0.3927, 0.7854, 0.7854, 0.7854, 1.1781, 1.1781, 1.1781, 1.1781, 1.5708, 1.5708, 1.5708, 1.5708, 1.5708]),rtol=1e-4)
    assert np.allclose(weights*4*np.pi, np.array([0.24146, 0.93818, 0.93818, 0.86676, 1.7335, 0.86676, 0.75499, 1.51, 1.51, 0.75499, 0.30645, 0.61289, 0.61289, 0.61289, 0.30645]),rtol=1e-4)


    phi, theta, weights = sophegrid(0,0,6)    
    assert np.allclose(weights.sum(),1)
    assert np.allclose(phi, np.array([0,	0,	0,	0,	0,	0]),rtol=1e-3)
    assert np.allclose(theta, np.array([0,	0.3142,	0.6283,	0.9425,	1.2566,	1.5708]),rtol=1e-3)
    assert np.allclose(weights*4*np.pi, np.array([0.1547,	1.2149,	2.3110,	3.1808,	3.7392,	1.9658]),rtol=1e-3)

    phi, theta, weights = sophegrid(-1,0,6)    

    assert np.allclose(weights.sum(),1)
    assert np.allclose(phi, np.array([0]),rtol=1e-4)
    assert np.allclose(theta, np.array([0]),rtol=1e-4)
    assert np.allclose(weights*4*np.pi, np.array([12.5664]),rtol=1e-4)

def test_config():
    from deerlab.utils import show_config

    config_dict = show_config(mode='dicts')

    assert 'python_version' in config_dict
    assert 'deerlab_version' in config_dict
    assert 'cpu_cores' in config_dict
    assert 'operating_system' in config_dict
    assert 'operating_system_version' in config_dict

    assert 'version' in config_dict['numpy']
    assert 'BLAS' in config_dict['numpy']
    assert 'LAPACK' in config_dict['numpy']
    assert 'version' in config_dict['scipy']
    assert 'BLAS' in config_dict['scipy']
    assert 'LAPACK' in config_dict['scipy']
    
    show_config()   

# ======================================================================
@pytest.mark.parametrize('mode', ['HC0','HC1','HC2','HC3','HC4','HC5'])
def test_hccm_matches_dense_formula(mode):
    "Check that hccm agrees with the dense sandwich estimator, and that its factor reproduces it"
    from deerlab.utils import hccm, _hccm_factor, nearest_psd
    rng = np.random.default_rng(0)
    J = rng.standard_normal((60,5))@np.diag([1,10,0.1,3,1e-2])
    res = 0.1*rng.standard_normal(60)

    # Reference: dense hat matrix and data covariance matrix
    n,k = J.shape
    JtJinv = np.linalg.pinv(J.T@J)
    h = np.diag(J@JtJinv@J.T)
    v = {'HC0': res**2, 'HC1': n/(n-k)*res**2, 'HC2': res**2/(1-h), 'HC3': (res/(1-h))**2,
         'HC4': res**2/(1-h)**np.minimum(4,n*h/k),
         'HC5': res**2/np.sqrt((1-h)**np.minimum(np.maximum(4,0.7*max(h)/np.mean(h)),h/np.mean(h)))}[mode]
    Cref = nearest_psd(JtJinv@J.T@np.diag(v)@J@JtJinv)

    F = _hccm_factor(J,res,mode)
    assert F.shape[0]==k
    assert np.allclose(F@F.T, Cref, rtol=1e-8, atol=1e-14*np.max(np.abs(Cref)))
    assert np.allclose(hccm(J,res,mode), Cref, rtol=1e-8, atol=1e-14*np.max(np.abs(Cref)))
# ======================================================================
