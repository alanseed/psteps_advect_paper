"""Analytic transport and native numerical controls for Experiment 2."""
import numpy as np
import pytest
from scipy.ndimage import gaussian_filter
from pysteps.extrapolation.semilagrangian import extrapolate
from psteps_advect.hierarchical_tracking import lattice,pullback
from psteps_advect.residual_transport import forecast,integrate_backward,spatial_correlation


def rain(shape=(100,100)):
    return np.exp(gaussian_filter(np.random.default_rng(21).normal(size=shape),2)*3)


@pytest.mark.parametrize('g,w', [([3.,-2.],[0.,0.]),([0.,0.],[1.5,-.7]),([3.,-2.],[1.5,-.7])])
def test_constant_velocity_controls(g,w):
    r=rain();w=np.broadcast_to(np.array(w)[:,None,None],(2,*r.shape)).copy()
    f=forecast(r,w,g,lead_seconds=600)
    common=np.all(f['valid'],axis=0)
    np.testing.assert_allclose(f['forecasts'][1][common],f['forecasts'][2][common],atol=1e-12)
    expected=lattice(r.shape)-(np.array(g)[:,None,None]+w)*.6
    np.testing.assert_allclose(f['departure_coordinates'][1],expected,atol=1e-12)
    if np.all(w==0):np.testing.assert_allclose(f['forecasts'][0][common],f['forecasts'][2][common],atol=1e-12)


def test_nonuniform_zero_background():
    r=rain();xy=lattice(r.shape);w=np.stack([.03*xy[1],-.02*xy[0]])
    f=forecast(r,w,[0,0],lead_seconds=600)
    np.testing.assert_array_equal(f['forecasts'][1],f['forecasts'][2])


def test_affine_translated_residual_exact_departures_and_skill():
    r=rain();grid=lattice(r.shape);a=1e-4;b=-.002;g=.008;T=1800
    w=np.stack([(a*grid[0]+b)*1000,np.zeros_like(grid[0])])
    f=forecast(r,w,[g*1000,0],lead_seconds=T)
    exact_moving=grid.copy();exact_moving[0]=(grid[0]-g*T+b/a)*np.exp(-a*T)-b/a
    exact_frozen=grid.copy();exact_frozen[0]=(grid[0]+(g+b)/a)*np.exp(-a*T)-(g+b)/a
    common=np.all(f['valid'],axis=0)
    np.testing.assert_allclose(f['departure_coordinates'][2][:,common],exact_moving[:,common],atol=.001)
    np.testing.assert_allclose(f['departure_coordinates'][1][:,common],exact_frozen[:,common],atol=.001)
    truth=pullback(r,exact_moving)
    assert spatial_correlation(f['forecasts'][2],truth,common)['correlation']>.99999
    assert spatial_correlation(f['forecasts'][2],truth,common)['correlation']>spatial_correlation(f['forecasts'][1],truth,common)['correlation']


def test_frozen_integrator_agrees_with_native_midpoint():
    r=rain();xy=lattice(r.shape);v=np.stack([.004+.00003*xy[0],.002-.00001*xy[1]])
    p,valid=integrate_backward(v,xy,600,60)
    _,displacement=extrapolate(None,v,list(range(60,601,60)),vel_timestep=1,return_displacement=True)
    np.testing.assert_allclose(p[:,valid],(xy+displacement)[:,valid],atol=1e-12)


def test_missing_is_not_dry_and_correlation_undefined():
    r=rain();r[50,50]=np.nan
    f=forecast(r,np.zeros((2,*r.shape)),[10,0],lead_seconds=600)
    assert not f['valid'][0,:,:6].any()
    assert np.isnan(f['forecasts'][0,:,:6]).all()
    assert np.isnan(f['forecasts'][0,50,56])
    assert spatial_correlation(np.ones((5,5)),np.ones((5,5)),np.ones((5,5),bool))['reason']=='zero_forecast_or_observation_variance'
    assert spatial_correlation(np.zeros((5,5)),np.zeros((5,5)),np.zeros((5,5),bool))['correlation'] is None
    with pytest.raises(ValueError):forecast(r,np.zeros((2,*r.shape)),[np.nan,0])
