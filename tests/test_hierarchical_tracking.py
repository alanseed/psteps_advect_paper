"""Scientific direction, resampling and missing-support controls for Experiment 1."""
import numpy as np
import pytest
from scipy.ndimage import gaussian_filter
from pysteps_param_bom_cases.event_lk import research_lk_parameters
from pysteps_param.advection.kriged_lk import matern_ok_parameters
from psteps_advect.hierarchical_tracking import align_previous, lattice, pullback, track, reconstruct


def texture():
    z=gaussian_filter(np.random.default_rng(771).normal(size=(160,160)),1.3)
    return 30*(z-z.min())/(z.max()-z.min())


@pytest.mark.parametrize('g,local', [([3.,-2.],[0.,0.]),([2.4,-1.7],[1.2,-.8]),([-2.5,3.2],[-.7,1.1])])
def test_backward_hierarchical_known_translations(g,local):
    before=texture();g=np.array(g);local=np.array(local)
    after=align_previous(before,g+local)
    a,s=track(before,after,g,300,1000,research_lk_parameters(),compensated=True)
    good=a['accepted_mask'];assert good.sum()>15
    np.testing.assert_allclose(np.median(a['residual_backward_pixels'][good],axis=0),-local,atol=.13)
    np.testing.assert_allclose(np.median(a['total_backward_pixels'][good],axis=0),-(g+local),atol=.13)
    np.testing.assert_allclose(a['xy'][good]+a['total_backward_pixels'][good],
                               a['xy'][good]+a['native_backward_pixels'][good]-g,atol=1e-12)
    dense=reconstruct(a,before.shape,1000,300,g,matern_ok_parameters())
    np.testing.assert_allclose(dense['total_backward_pixels'],
        -dense['total_forward_equivalent_m_s']*.3,atol=1e-12)


def test_mask_and_no_wrap():
    a=np.ones((20,20));a[10,10]=np.nan
    out=align_previous(a,[2.5,0.])
    assert np.isnan(out[:,:3]).all()
    assert np.isnan(out[10,12:14]).all()
    assert out[0,4]==1.
    with pytest.raises(ValueError):align_previous(a,[np.nan,0])


def test_no_vectors_is_missing_not_zero():
    a=np.zeros((60,60));lk=research_lk_parameters()
    arrays,md=track(a,a,[0,0],300,1000,lk,compensated=True)
    assert md['status']=='no_supported_vectors'
    assert reconstruct(arrays,a.shape,1000,300,[0,0],matern_ok_parameters()) is None
    with pytest.raises(ValueError):track(a,a,[0,0],0,1000,lk,compensated=True)


def test_exact_departure_composition_and_physical_units():
    g=np.array([3.,-2.]);r=np.array([.7,-1.1]);x=np.array([40.,60.])
    velocity=(g-r)*1000/300
    np.testing.assert_allclose(x+r-g,x-velocity*300/1000,atol=1e-12)
    z=texture();identity=pullback(z,lattice(z.shape))
    np.testing.assert_array_equal(identity,z)
