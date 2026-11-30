"""Chronology, invariance and analytic path controls for the oracle experiment."""
import numpy as np
import pytest
from scipy.ndimage import gaussian_filter
from psteps_advect.hierarchical_tracking import lattice
from psteps_advect.oracle_background import forecast


def rain():
    return np.exp(gaussian_filter(np.random.default_rng(31).normal(size=(100,100)),2))


@pytest.mark.parametrize('residual',[[0.,0.],[1.,-.5]])
def test_constant_future_matches_frozen(residual):
    r=rain();w=np.broadcast_to(np.array(residual)[:,None,None],(2,*r.shape)).copy()
    bg=np.tile([2.,-1.],(13,1));f=forecast(r,w,bg)
    common=f['valid'].all(0)
    np.testing.assert_allclose(f['forecasts'][1][common],f['forecasts'][3][common],atol=1e-12)
    np.testing.assert_allclose(f['departure_coordinates'][1],f['departure_coordinates'][3],atol=1e-12)


def test_future_intervals_exclude_issue_vector_and_controls_are_invariant():
    r=rain();w=np.zeros((2,*r.shape));bg=np.zeros((13,2));bg[0]=[10,-10]
    bg[1:,0]=np.arange(1,13)
    f=forecast(r,w,bg);expected=lattice(r.shape)-bg[1:].sum(0)[:,None,None]*.3
    np.testing.assert_allclose(f['departure_coordinates'][2],expected,atol=1e-12)
    common=f['valid'].all(0)
    np.testing.assert_allclose(f['forecasts'][2][common],f['forecasts'][3][common],atol=1e-12)
    changed=bg.copy();changed[1:]*=-1;other=forecast(r,w,changed)
    np.testing.assert_array_equal(f['forecasts'][:2],other['forecasts'][:2])


def test_piecewise_affine_flow_orders_future_intervals_correctly():
    r=rain();xy=lattice(r.shape);a=5e-5;b=-.001
    w=np.stack([(a*xy[0]+b)*1000,np.zeros_like(xy[0])])
    bg=np.zeros((13,2));bg[1:7,0]=4;bg[7:,0]=-3
    f=forecast(r,w,bg);exact=xy.copy()
    for g in bg[1:][::-1]/1000:
        c=(b+g[0])/a;exact[0]=(exact[0]+c)*np.exp(-a*300)-c
    good=f['valid'][3]
    np.testing.assert_allclose(f['departure_coordinates'][3][:,good],exact[:,good],atol=.001)
    wrong=bg.copy();wrong[1:]=bg[:0:-1]
    other=forecast(r,w,wrong)
    assert np.max(abs(other['departure_coordinates'][3][0,good]-f['departure_coordinates'][3][0,good]))>.1


def test_invalid_path_cannot_become_valid_after_background_reversal():
    r=rain();w=np.zeros((2,*r.shape));bg=np.zeros((13,2));bg[1:7,0]=40;bg[7:,0]=-40
    f=forecast(r,w,bg)
    np.testing.assert_allclose(f['departure_coordinates'][2],lattice(r.shape),atol=1e-12)
    assert f['valid'][2,50,80] and not f['valid'][3,50,80]
    assert np.isnan(f['forecasts'][3,50,80])


def test_future_background_missing_is_rejected():
    r=rain();w=np.zeros((2,*r.shape));bg=np.zeros((13,2));bg[5,0]=np.nan
    with pytest.raises(ValueError):forecast(r,w,bg)
    with pytest.raises(ValueError):forecast(r,w,np.zeros((12,2)))
    with pytest.raises(ValueError):forecast(r,w,np.zeros((13,2)),step_seconds=70)
