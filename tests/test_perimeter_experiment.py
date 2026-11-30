"""Physical and attribution controls for the perimeter experiment."""
import numpy as np
from pysteps import extrapolation

from psteps_advect.perimeter_experiment import (
    preprocess, perimeter_distance, idw, boxes, metrics,
)
from psteps_advect.e2_numerics import invert_map, power_law_motion


def test_threshold_contrast_and_missing_are_distinct():
    rain = np.array([[0., 1., 2., 5., 8., np.nan]])
    z = preprocess(rain, 2., 3.)
    np.testing.assert_allclose(z[0,:3], 10*np.log10(2.)-3.)
    np.testing.assert_allclose(z[0,3:5], 10*np.log10([5.,8.]))
    assert np.isnan(z[0,5])
    assert preprocess(np.array([0.]), 1., .1)[0] == -.1


def test_perimeter_is_threshold_contour_not_missing_boundary():
    rain = np.zeros((30,30)); rain[8:22,8:22] = 3.
    rain[:,0] = np.nan
    d = perimeter_distance(rain,2.)
    assert d[8,10] == 0
    assert d[15,15] == 6
    assert np.isinf(perimeter_distance(rain,5.)).all()


def test_idw_units_empty_and_exact_point():
    xy = np.array([[1.,1.],[5.,5.]])
    uv = np.array([[2.,-3.],[4.,1.]])
    np.testing.assert_allclose(idw(xy,uv,xy), uv, atol=1e-7)
    assert idw(xy,uv,np.empty((0,2))).shape == (0,2)
    assert np.isnan(idw(xy[:0],uv[:0],xy)).all()
    assert boxes(np.array([[0.,0.],[9.,9.],[10.,10.]])) == {(0,0),(1,1)}
    assert metrics(np.array([[3.,4.]]))['rmse_m_s'] == 5.


def test_known_translation_rain_rate_transport_and_map_truth():
    rng = np.random.default_rng(400)
    rain = rng.uniform(0, 10, (80,80))
    flow = np.zeros((2,80,80)); flow[0] = 2.; flow[1] = -1.
    out, backward = extrapolation.get_method('semilagrangian')(rain,flow,1,
        outval=np.nan, return_displacement=True, n_iter=1, interp_order=1,
        map_coordinates_mode='constant')
    np.testing.assert_allclose(out[0,5:70,5:70],rain[6:71,3:68],atol=1e-12)
    assert np.isnan(out[0,:,0]).all()
    xy = np.array([[20.,20.],[40.,40.]])
    truth, info = invert_map(backward,xy)
    np.testing.assert_allclose(truth,[[2.,-1.],[2.,-1.]],atol=1e-4)
    assert info['converged'].all()


def test_dense_motion_has_requested_component_moments():
    z = power_law_motion(2.5,[-5.2,6.1],[.63,.80],79)
    np.testing.assert_allclose(z.mean(axis=(1,2)),[-5.2,6.1],atol=1e-12)
    np.testing.assert_allclose(z.std(axis=(1,2)),[.63,.80],atol=1e-12)
