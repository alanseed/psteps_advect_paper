import numpy as np
import pytest
from psteps_advect.robust_variograms import increment_estimators,field_variograms,MEDIAN_FACTOR
from psteps_advect.spatial_structure import EDGES


def test_gaussian_scale_calibration_and_orientation():
    x=np.random.default_rng(4901).normal(0,2,(200000,2))
    estimates=increment_estimators(x)
    np.testing.assert_allclose(estimates,2,rtol=.025)
    np.testing.assert_allclose(increment_estimators(-3*x),9*estimates,rtol=1e-12)
    assert 1.09<MEDIAN_FACTOR<1.11


def test_extreme_increment_response():
    x=np.linspace(-2,2,1001);baseline=increment_estimators(x)
    contaminated=x.copy();contaminated[0]=1e8
    result=increment_estimators(contaminated)
    assert result[0,0]>1e10*baseline[0,0]
    np.testing.assert_allclose(result[2],baseline[2],rtol=.01)
    assert result[1,0]>baseline[1,0] # CH attenuates extremes but is not bounded.
    assert result[1,0]<result[0,0]/1000


def test_geometry_support_and_tail_energy_with_known_spike():
    xy=np.column_stack([np.arange(8)*5.,np.zeros(8)]);r=np.zeros((8,2));r[-1]=[100,-50]
    z=field_variograms(xy,r,minimum_vectors=2,minimum_pairs=1)
    for k in range(len(EDGES)-1):
        deltas=[];touched=[]
        for i in range(8):
            for j in range(i+1,8):
                distance=abs(xy[j,0]-xy[i,0]);b=np.searchsorted(EDGES,distance,side='right')-1
                if b==k:deltas.append(r[j]-r[i]);touched.append(i==7 or j==7)
        assert z['pair_counts'][k]==len(deltas)
        if deltas:
            d=np.asarray(deltas);np.testing.assert_allclose(z['curves'][0,:,k],np.mean(d*d,axis=0)/2)
            np.testing.assert_allclose(z['tail_energy_fraction'][:,:,k],1)
            np.testing.assert_allclose(z['tail_pair_fraction'][:,k],np.mean(touched))
            if z['retained_pair_counts'][k]:np.testing.assert_allclose(z['curves'][3,:,k],0)
            else:assert np.isnan(z['curves'][3,:,k]).all()
    shifted=field_variograms(xy+12,r+[4,7],minimum_vectors=2,minimum_pairs=1)
    np.testing.assert_allclose(z['curves'][:3],shifted['curves'][:3],equal_nan=True)
    # Tail ranking is based on residual magnitude and intentionally need not be translation invariant.


def test_missing_and_sparse_support_are_explicit():
    xy=np.column_stack([np.arange(19)*5.,np.zeros(19)]);r=np.ones((19,2))
    z=field_variograms(xy,r);assert np.isnan(z['curves']).all()
    r[0,0]=np.nan
    with pytest.raises(ValueError):field_variograms(xy,r)


def test_last_bin_includes_125km_and_ignores_coincident_points():
    xy=np.array([[0.,0.],[0.,0.],[125.,0.]])
    z=field_variograms(xy,np.array([[1.,2.],[2.,3.],[4.,5.]]),minimum_vectors=2,minimum_pairs=1)
    assert z['pair_counts'].sum()==2 and z['pair_counts'][-1]==2
