"""Power-law recovery with irregular separations and event-ratio uncertainty."""
import numpy as np
import pytest
from psteps_advect.lk_scaling import (
    distance_matrix,power_predictions,fit_power,local_slopes,bootstrap_curves,
)
from psteps_advect.spatial_structure import EDGES,FINE_MID,FINE_BIN


def test_bin_averaged_power_law_recovery_with_uneven_geometry():
    weights=np.exp(-FINE_MID/17)*(1+.8*np.sin(FINE_MID))
    matrix=distance_matrix(weights)
    expected=2.4*(matrix@(FINE_MID/30)**1.37)
    fit=fit_power(expected,matrix,(5,100))
    assert fit['exponent']==pytest.approx(1.37,abs=1e-6)
    assert fit['amplitude_at_30km']==pytest.approx(2.4,rel=1e-6)
    assert fit['max_relative_departure']<1e-6
    assert fit['r_squared_log']==pytest.approx(1)
    np.testing.assert_allclose(power_predictions(2.4,1.37,matrix),expected)


def test_missing_geometry_and_finite_difference_slope():
    weights=np.zeros(len(FINE_MID))
    for b in range(len(EDGES)-1):
        weights[np.flatnonzero(FINE_BIN==b)[0]]=1
    matrix=distance_matrix(weights)
    y=power_predictions(3.,.65,matrix)
    x,slope=local_slopes(y,matrix)
    np.testing.assert_allclose(slope,.65,atol=1e-13)
    assert np.all(np.diff(x)>0)
    empty=distance_matrix(np.zeros(len(FINE_MID)))
    assert np.isnan(empty).all()
    with pytest.raises(ValueError,match='four supported'):
        fit_power(y,empty,(5,100))


def test_bootstrap_preserves_time_ratios_and_component_weights():
    # Two times in storm A, one in B; components have different values.
    nbin=len(EDGES)-1
    sums=np.empty((2,2,nbin));sums[0]=[[2]*nbin,[4]*nbin];sums[1]=[[4]*nbin,[8]*nbin]
    counts=np.broadcast_to(np.array([2.,1.])[:,None,None],sums.shape)
    w=np.ones((2,2,len(FINE_MID)))
    curves,matrix=bootstrap_curves(sums,counts,w,np.array([[1,1],[2,0],[0,2]]))
    np.testing.assert_allclose(curves[:,0,0],[4.,2.,8.])
    np.testing.assert_allclose(curves[:,1,0],[8.,4.,16.])
    np.testing.assert_allclose(matrix.sum(-1),1)


def test_curvature_is_not_hidden_by_high_r_squared():
    matrix=distance_matrix(np.ones(len(FINE_MID)))
    y=power_predictions(1.,.6,matrix)+power_predictions(.2,1.7,matrix)
    fit=fit_power(y,matrix,(5,100))
    assert fit['r_squared_log']>.97
    assert fit['max_relative_departure']>.05
